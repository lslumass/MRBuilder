"""Phase 3: order of building, parallel workers, accept / rebuild."""

from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing
import random
import time
import zlib

from Bio.PDB.Atom import Atom as BioAtom
from Bio.PDB.Residue import Residue as BioResidue
from scipy.spatial import cKDTree
import numpy as np

from ._log import log, warn
from .constants import (
    AA3TO1, CROP_GROW_MARGIN, REACH_MARGIN, REACH_PER_RES, TAIL_CROP_MARGIN, TAIL_CROP_PER_RES,
)
from .segment import build_one_segment
from .structure_io import find_residue, is_polymer_residue, read_bio, sort_chain_residues, write_bio


class Background:
    """Every rigid heavy atom, indexed ONCE. The KD-tree is built once; atoms
    moved later (hinges) are updated in place and the tree is queried with a
    matching slack; newly built residues are kept in a small side list.
    Each segment gets only the atoms within its crop radius."""

    def __init__(self, structure, include_water=True):
        atoms = [a for a in structure.get_atoms() if a.element not in ('H', 'D') and
                 (include_water or a.get_parent().id[0] != 'W')]
        self.xyz = np.array([a.get_coord() for a in atoms], float).reshape(-1, 3)
        self.index = {id(a): i for i, a in enumerate(atoms)}
        self.tree = cKDTree(self.xyz) if len(self.xyz) else None
        self.slack = 0.0
        self.added = np.zeros((0, 3))
        self.added_keys = []

    def move(self, idx, new_xyz):
        idx = np.asarray(idx, int)
        if len(idx):
            self.slack = max(self.slack, float(np.linalg.norm(self.xyz[idx] - new_xyz, axis=1).max()))
            self.xyz[idx] = new_xyz

    def add(self, pts, keys):
        pts = np.asarray(pts, float).reshape(-1, 3)
        if len(pts):
            self.added = np.vstack([self.added, pts])
            self.added_keys += list(keys)

    def _near_idx(self, center, radius):
        if self.tree is None:
            return np.zeros(0, int)
        idx = np.array(self.tree.query_ball_point(center, radius + self.slack), int)
        if len(idx) and self.slack > 0:
            idx = idx[np.linalg.norm(self.xyz[idx] - center, axis=1) <= radius]
        return idx

    def crop_points(self, center, radius, exclude=(), exclude_keys=()):
        idx = self._near_idx(center, radius)
        if len(exclude):
            idx = np.setdiff1d(idx, np.asarray(list(exclude), int))
        pts = [self.xyz[idx]]
        if len(self.added):
            ex = set(exclude_keys)
            keep = (np.linalg.norm(self.added - center, axis=1) <= radius) & \
                np.array([k not in ex for k in self.added_keys])
            pts.append(self.added[keep])
        return np.vstack(pts)

    def crop(self, center, radius, exclude=(), exclude_keys=()):
        pts = self.crop_points(center, radius, exclude, exclude_keys)
        return cKDTree(pts) if len(pts) else None

    def clashes_beyond(self, pts, radius_clash, center, crop_radius, exclude=(), exclude_keys=()):
        """True if any of `pts` is within radius_clash of a background atom --
        deposited OR built earlier -- that lies OUTSIDE the crop sphere, i.e.
        an atom the builder never saw."""
        pts = np.asarray(pts, float).reshape(-1, 3)
        if not len(pts):
            return False
        cand = []
        if self.tree is not None:
            hits = set()
            for lst in self.tree.query_ball_point(pts, radius_clash + self.slack):
                hits.update(lst)
            hits -= set(exclude)
            if hits:
                h = np.array(sorted(hits), int)
                cand.append(self.xyz[h])
        if len(self.added):
            ex = set(exclude_keys)
            keep = np.array([k not in ex for k in self.added_keys])
            if keep.any():
                cand.append(self.added[keep])
        if not cand:
            return False
        C = np.vstack(cand)
        C = C[np.linalg.norm(C - center, axis=1) > crop_radius]
        if not len(C):
            return False
        d, _ = cKDTree(C).query(pts, k=1)
        return bool((d < radius_clash).any())


def _residue_atoms(res):
    atoms = {a.get_id(): a.get_coord().astype(float) for a in res if a.element not in ('H', 'D')}
    elem = {a.get_id(): (a.element.capitalize() if len(a.element) > 1 else a.element) for a in res
            if a.element not in ('H', 'D')}
    return atoms, elem


def make_segment_spec(model0, seg, hinge, bg):
    """Base / hinge / target residues of one gap, read from the current structure."""
    chain = model0[seg.chain_id]
    poly = [r for r in chain if is_polymer_residue(r) and all(k in r for k in ('N', 'CA', 'C'))]
    pos = {(r.id[1], r.id[2]): k for k, r in enumerate(poly)}
    bonded = [('C' in a and 'N' in b and (a['C'] - b['N']) < 2.0) for a, b in zip(poly, poly[1:])]

    def run_ok(k0, k1):   # poly[k0..k1] consecutive and peptide-bonded
        return 0 <= k0 <= k1 < len(poly) and all(bonded[k0:k1])

    def pack(r):
        atoms, elem = _residue_atoms(r)
        return {'aa': AA3TO1.get(r.get_resname(), 'A'), 'num': r.id[1], 'atoms': atoms, 'elem': elem}
    n = len(seg.aa1_list)
    nums = [seg.start_resnum + i for i in range(n)]
    spec = {'kind': seg.kind, 'label': seg.label(), 'chain_id': seg.chain_id, 'hinge_hi': [],
            'c_terminal': seg.kind == 'C-tail', 'target': None, 'blocks': list(getattr(seg, 'blocks', []))}
    if seg.kind in ('C-tail', 'loop'):
        a = pos[(seg.prev_id[1], seg.prev_id[2])]
        h = hinge
        while h > 0 and not run_ok(a - h, a):
            h -= 1
        base, lo = poly[a - h], poly[a - h + 1: a + 1]
        spec.update(dir='F', base=pack(base), hinge_lo=[pack(r) for r in lo],
                    new=list(zip(seg.aa1_list, nums)))
        touched = [base] + lo
        if seg.kind == 'loop':
            q = pos[(seg.next_id[1], seg.next_id[2])]
            h2 = hinge
            while h2 > 0 and not run_ok(q, q + h2):
                h2 -= 1
            hi, tgt = poly[q: q + h2], poly[q + h2]
            spec['hinge_hi'] = [pack(r) for r in hi]
            spec['target'] = pack(tgt)
            touched += hi + [tgt]
            c0, c1 = base['CA'].get_coord().astype(float), tgt['CA'].get_coord().astype(float)
            spec['center'] = (c0 + c1) / 2
            spec['reach'] = float(np.linalg.norm(c1 - c0)) / 2 + REACH_PER_RES * (n + len(lo) + len(hi)) / 2 + REACH_MARGIN
        else:
            spec['center'] = base['CA'].get_coord().astype(float)
            spec['reach'] = REACH_PER_RES * (n + len(lo)) + REACH_MARGIN
    else:   # N-tail: build towards the N-terminus
        a = pos[(seg.next_id[1], seg.next_id[2])]
        h = hinge
        while h > 0 and not run_ok(a, a + h):
            h -= 1
        base, lo = poly[a + h], list(reversed(poly[a: a + h]))
        spec.update(dir='R', base=pack(base), hinge_lo=[pack(r) for r in lo],
                    new=list(reversed(list(zip(seg.aa1_list, nums)))))
        touched = [base] + lo
        spec['center'] = base['CA'].get_coord().astype(float)
        spec['reach'] = REACH_PER_RES * (n + len(lo)) + REACH_MARGIN
    spec['exclude'] = [bg.index[id(at)] for r in touched for at in r if id(at) in bg.index]
    spec['touched'] = {(seg.chain_id, r.id[1]) for r in touched}
    return spec


def _seg_seed(seed, label, round_no):
    return zlib.crc32(f"{seed}:{label}:{round_no}".encode())


def _build_job(job):
    """Runs in a worker: gets the segment spec plus ONLY the background atoms
    inside its crop sphere (workers never hold the whole structure)."""
    spec, args, round_no, pts = job
    t0 = time.time()
    rng = random.Random(_seg_seed(args.seed, spec['label'], round_no))
    tree = cKDTree(pts) if len(pts) else None
    res = build_one_segment(spec, tree, args, rng)
    res['seconds'] = round(time.time() - t0, 2)
    res['line'] += f" [{res['seconds']:.1f} s]"
    return res


def _apply_result(model0, res, bg):
    """Put a finished segment into the structure and into the background."""
    chain = model0[res['chain_id']]
    for num, resname, atoms in res['new']:
        r = BioResidue((' ', num, ' '), resname, ' ')
        for name, xyz, el in atoms:
            r.add(BioAtom(name, np.asarray(xyz, 'f'), 0.0, 1.0, ' ', f' {name:<3}', 0, element=el))
        chain.add(r)
        bg.add([x for _, x, _ in atoms], [(res['chain_id'], num)] * len(atoms))
    for num, atoms in res['hinge']:
        r = find_residue(chain, (' ', num, ' '))
        for a in [a for a in r if a.element in ('H', 'D')]:
            r.detach_child(a.get_id())
        idx, new = [], []
        for name, xyz in atoms.items():
            if name in r:
                r[name].set_coord(np.asarray(xyz, 'f'))
                if id(r[name]) in bg.index:
                    idx.append(bg.index[id(r[name])])
                    new.append(xyz)
            else:
                r.add(BioAtom(name, np.asarray(xyz, 'f'), 0.0, 1.0, ' ', f' {name:<3}', 0, element=name[0]))
                bg.add([xyz], [(res['chain_id'], num)])
        bg.move(idx, np.array(new, float).reshape(-1, 3))
    if res['base_O'] is not None:
        r = find_residue(chain, (' ', res['base_num'], ' '))
        if r is not None and 'O' not in r:
            r.add(BioAtom('O', np.asarray(res['base_O'], 'f'), 0.0, 1.0, ' ', ' O  ', 0, element='O'))
            bg.add([res['base_O']], [(res['chain_id'], res['base_num'])])
            log(f"  placed missing O of {res['chain_id']}:{r.get_resname()}{r.id[1]} in the new peptide plane")


def _pool_context():
    methods = multiprocessing.get_all_start_methods()
    # forkserver/spawn workers start clean: they do not inherit the parent's
    # (possibly multi-GB) structure, unlike fork
    for m in ('forkserver', 'spawn'):
        if m in methods:
            return multiprocessing.get_context(m)
    return None


def build_segments(pdb_in, segments_by_chain, out_path, args):
    """All loops and tails, in three stages: loops, then tails of at least
    --long-tail residues, then the shorter tails; each stage is built against
    the deposited structure plus everything accepted in earlier stages. Within
    a stage, round 1 builds every segment independently in parallel; results
    are accepted in a fixed order, and any segment that collides with (or
    shares hinge residues with) an accepted one is rebuilt against the updated
    structure until none is left."""
    log("\n[Phase 3] Loops and tails: NeRF growth + CCD closure + MC (hinge on demand)")
    t_start = time.time()
    structure = read_bio(pdb_in, 'model')
    model0 = structure[0]
    segs = [s for v in segments_by_chain.values() for s in v if s.kind in ('loop', 'N-tail', 'C-tail')]
    ok = []
    for seg in segs:
        chain = model0[seg.chain_id]
        if seg.kind == 'loop' and seg.next_id[1] - seg.prev_id[1] - 1 != len(seg.aa1_list):
            warn(f"  SKIPPED {seg.label()}: residue-number gap {seg.next_id[1] - seg.prev_id[1] - 1} does not fit "
                 f"{len(seg.aa1_list)} residues; refusing to renumber")
            continue
        anchors = [x for x in (seg.prev_id, seg.next_id) if x is not None]
        if any(find_residue(chain, x) is None or not all(k in find_residue(chain, x) for k in ('N', 'CA', 'C'))
               for x in anchors):
            warn(f"  FAILED {seg.label()}: anchor residue missing N/CA/C")
            continue
        taken = [seg.start_resnum + i for i in range(len(seg.aa1_list))
                 if any(r.id[1] == seg.start_resnum + i and r.id[2] == ' ' and is_polymer_residue(r) for r in chain)]
        if taken:
            warn(f"  SKIPPED {seg.label()}: residue number(s) {taken} already used; refusing to renumber")
            continue
        if seg.prev_id is not None:
            r = find_residue(chain, seg.prev_id)
            for name in ('OXT', 'HXT'):
                if name in r:
                    r.detach_child(name)
        if seg.kind == 'N-tail':
            r = find_residue(chain, seg.next_id)
            for name in ('H1', 'H2', 'H3'):
                if name in r:
                    r.detach_child(name)
        ok.append(seg)
    def stage_of(s):
        if s.kind == 'loop':
            return 0
        return 1 if len(s.aa1_list) >= args.long_tail else 2
    # fixed acceptance order inside each stage: loops and short tails shortest
    # first; long tails longest first (of two that collide, the shorter one is rebuilt)
    order_key = lambda s: (stage_of(s), -len(s.aa1_list) if stage_of(s) == 1 else len(s.aa1_list),
                           s.chain_id, s.start_resnum)
    ok.sort(key=order_key)

    bg = Background(structure, include_water=not args.ignore_water)
    specs = {}
    n_jobs = max(1, min(args.jobs, len(ok)))
    log(f"  {len(ok)} segment(s) on {n_jobs} worker(s); background: {len(bg.xyz)} atoms")

    def first_crop(sp):
        """Crop radius of a first build: tails get one that scales with their
        length (a flat --crop-reach makes most of them reach past it)."""
        r = args.crop_reach
        if sp['kind'] != 'loop':
            r = max(r, TAIL_CROP_PER_RES * len(sp['new']) + TAIL_CROP_MARGIN)
        return min(sp['reach_full'], r)

    def respec(s, full_crop):
        """(Re-)read base / hinge / target from the current structure."""
        old = specs.get(s.label(), {})
        sp = make_segment_spec(model0, s, args.hinge, bg)
        sp['reach_full'] = sp['reach']
        if full_crop:
            sp['reach'] = sp['reach_full']
        else:
            sp['reach'] = old['crop_next'] if 'crop_next' in old else first_crop(sp)
        for k in ('crop_next', 'crop_grown'):
            if k in old:
                sp[k] = old[k]
        specs[s.label()] = sp
        return sp

    def job(sp, round_no):
        return (sp, args, round_no,
                bg.crop_points(sp['center'], sp['reach'], sp['exclude'], sp['touched']))

    def run_batch(pool, batch, round_no):
        """Build a batch of specs (in parallel when a pool is available)."""
        out = {}
        if pool is None or len(batch) == 1:
            for sp in batch:
                r = _build_job(job(sp, round_no))
                out[r['spec_label']] = r
            return out
        pending, it = set(), iter(sorted(batch, key=lambda sp: -len(sp['new'])))
        while True:
            while len(pending) < 3 * n_jobs:          # bounded: crops are built lazily
                sp = next(it, None)
                if sp is None:
                    break
                pending.add(pool.submit(_build_job, job(sp, round_no)))
            if not pending:
                break
            done = next(as_completed(pending))
            pending.discard(done)
            r = done.result()
            out[r['spec_label']] = r
        return out

    def wave_of(cands):
        """Greedy set of segments whose crop spheres (and residues) are disjoint;
        built together, then checked against each other like round 1."""
        wave, spheres, touched = [], [], set()
        for s in cands:
            sp = specs[s.label()]
            if sp['touched'] & touched:
                continue
            if any(np.linalg.norm(c - sp['center']) < rr + sp['reach'] for c, rr in spheres):
                continue
            wave.append(s)
            spheres.append((sp['center'], sp['reach']))
            touched |= sp['touched']
        return wave

    def accept_batch(batch, results, alone=False):
        """Accept a batch built independently, in its fixed order. A segment is
        refused if it collides with (or shares residues with) one accepted
        before it in the batch, or hits an atom outside its crop. On its 4th try
        such a segment is rebuilt alone instead (see run_stage); a segment
        built alone against everything is always accepted."""
        acc, acc_touched, rejected, n_beyond = [], set(), [], 0
        for s in batch:
            r, sp = results[s.label()], specs[s.label()]
            attempts[s.label()] += 1
            last = attempts[s.label()] >= 4
            clash = False
            # segments of one batch were built independently: check each other
            for c2, rr2, pts2 in acc:
                if len(pts2) and len(r['moved']) and np.linalg.norm(c2 - sp['center']) < rr2 + sp['reach_full']:
                    d, _ = cKDTree(pts2).query(r['moved'], k=1)
                    if (d < args.clash_radius).any():
                        clash = True
                        break
            if not clash and sp['reach'] < sp['reach_full'] and \
                    bg.clashes_beyond(r['moved'], args.clash_radius, sp['center'], sp['reach'], sp['exclude'],
                                      sp['touched']):
                clash = True
                # rebuild with a crop that covers where this build actually
                # went (plus margin); if it escapes again, use the full radius
                grown = sp.get('crop_grown', 0) + 1
                extent = float(np.linalg.norm(r['moved'] - sp['center'], axis=1).max())
                sp['crop_next'] = sp['reach_full'] if grown > 1 else \
                    min(sp['reach_full'], max(extent + CROP_GROW_MARGIN, 2 * sp['reach']))
                sp['crop_grown'] = grown
                n_beyond += 1
            if (clash or (r['touched'] & acc_touched)) and not alone:
                if last:
                    final.append(s)
                else:
                    rejected.append(s)
                continue
            acc.append((sp['center'], sp['reach_full'], r['moved']))
            acc_touched |= r['touched']
            accepted.append(r)
            log(r['line'])
            _apply_result(model0, r, bg)
        return rejected, n_beyond

    def run_stage(name, segs, full_crop):
        """Round 1: every segment of the stage in parallel against the current
        structure (all earlier stages included). Refused ones are rebuilt
        against the updated structure until none is left: all of them at once
        when crops are full-reach (long tails), else in waves of segments whose
        crops do not overlap."""
        if not segs:
            return
        t0 = time.time()
        crop = 'full reach' if full_crop else \
            f'{args.crop_reach:.0f} A (tails: max({args.crop_reach:.0f} A, {TAIL_CROP_PER_RES:g} A/residue + ' \
            f'{TAIL_CROP_MARGIN:.0f} A))'
        log(f"  stage {name}: {len(segs)} segment(s), crop radius {crop}")
        pending, round_no = list(segs), 1
        while pending:
            batch = pending if (round_no == 1 or full_crop) else wave_of(pending)
            for s in batch:
                respec(s, full_crop)
            results = run_batch(pool, [specs[s.label()] for s in batch], round_no)
            del final[:]
            rejected, n_beyond = accept_batch(batch, results)
            # still colliding on the 4th try: rebuild each alone, with its full
            # reach, against everything accepted -- it then sees every atom it can hit
            for s in list(final):
                respec(s, True)
                accept_batch([s], run_batch(pool, [specs[s.label()]], round_no + 100), alone=True)
                rebuilt_alone.append(s.label())
            pending = rejected + [s for s in pending if s not in batch]
            what = 'round 1' if round_no == 1 else (f'rebuild {round_no - 1}' if full_crop else f'wave {round_no - 1}')
            log(f"    {what}: {len(batch) - len(rejected)} accepted, {len(pending)} left"
                f"{f' ({n_beyond} need a larger crop)' if n_beyond else ''}"
                f"{f' ({len(final)} rebuilt alone after colliding on their 4th try)' if final else ''}")
            round_no += 1
        log(f"    stage {name} done in {time.time() - t0:.1f} s")

    accepted, attempts, final, rebuilt_alone = [], {s.label(): 0 for s in ok}, [], []
    ctx = _pool_context()
    pool = ProcessPoolExecutor(max_workers=n_jobs, mp_context=ctx) if (n_jobs > 1 and len(ok) > 1 and ctx) else None
    try:
        run_stage('1/3 (loops)', [s for s in ok if stage_of(s) == 0], False)
        run_stage(f'2/3 (tails >= {args.long_tail} aa)', [s for s in ok if stage_of(s) == 1], True)
        run_stage(f'3/3 (tails < {args.long_tail} aa)', [s for s in ok if stage_of(s) == 2], False)
    finally:
        if pool is not None:
            pool.shutdown()
    if rebuilt_alone:
        log(f"  {len(rebuilt_alone)} segment(s) collided on their 4th try and were rebuilt alone: "
            + ', '.join(rebuilt_alone[:10]) + (' ...' if len(rebuilt_alone) > 10 else ''))
    for chain in model0:
        sort_chain_residues(chain)
    write_bio(structure, out_path)
    log(f"  segments built in {time.time() - t_start:.1f} s")
    return [r['report'] for r in accepted], structure, ok
