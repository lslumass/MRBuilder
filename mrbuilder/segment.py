"""Phase 3: building one loop or tail (NeRF growth, CCD closure, Monte Carlo)."""

import math

from scipy.spatial import cKDTree
import numpy as np

from .constants import (
    ANG_CA_C_N, ANG_CA_C_O, ANG_C_N_CA, ANG_N_CA_C, BIG_SEGMENT_ATOMS, BOND_CA_C, BOND_C_N, BOND_C_O,
    BOND_N_CA, CB_BUFFER, CB_BUFFER_DEFAULT, GROW_REACH, RAMA_DEFAULT, RAMA_EXTENDED, RAMA_PRIOR_SIGMA,
    RAMA_SIGMA, REACH_PER_RES, REPORT_TOL, SIDECHAIN_REACH, aa3,
)
from .geometry import (
    _angle_deg, _frames, _place_py, _to_local, _unit, dihedral_deg, nerf, place_cb, rotation_matrix,
    wrap_deg,
)
from .rotamers import Environment, pack_sidechain


def rama_energy(phi, psi, basins):
    phi, psi = np.atleast_1d(phi), np.atleast_1d(psi)
    p = np.zeros(len(phi))
    wmax = max(b[2] for b in basins)
    for bphi, bpsi, w in basins:
        d2 = wrap_deg(phi - bphi) ** 2 + wrap_deg(psi - bpsi) ** 2
        p += (w / wmax) * np.exp(-0.5 * d2 / RAMA_PRIOR_SIGMA ** 2)
    return -np.log(p + 1e-4)


_IDEAL_BOND = {frozenset(('C', 'N')): BOND_C_N, frozenset(('N', 'CA')): BOND_N_CA, frozenset(('CA', 'C')): BOND_CA_C}
_IDEAL_ANGLE = {'N': ANG_C_N_CA, 'CA': ANG_N_CA_C, 'C': ANG_CA_C_N}   # keyed by the middle atom
_LOCAL = {}


def _ideal_locals():
    """Ideal positions of O / OXT (peptide frame CA, C, N+1) and CB (N, CA, C)."""
    if not _LOCAL:
        N0, CA0 = np.zeros(3), np.array([BOND_N_CA, 0.0, 0.0])
        C0 = nerf(np.array([0.0, 1.0, 0.0]), N0, CA0, BOND_CA_C, ANG_N_CA_C, 60.0)
        N1 = nerf(N0, CA0, C0, BOND_C_N, ANG_CA_C_N, 140.0)
        _LOCAL['O'] = _to_local(CA0, C0, N1, nerf(N0, CA0, C0, BOND_C_O, ANG_CA_C_O, 320.0))
        _LOCAL['OXT'] = _to_local(CA0, C0, N1, C0 + 1.25 * _unit(N1 - C0))
        _LOCAL['CB'] = _to_local(N0, CA0, C0, place_cb(N0, CA0, C0))
    return _LOCAL


# atom pairs between sequence neighbours (earlier, later) that are >= 4 bonds apart
_ADJ_PAIRS = {('O', 'O'), ('O', 'CB'), ('O', 'C'), ('CB', 'CB'), ('CB', 'CA'), ('N', 'CA'),
              ('N', 'C'), ('CA', 'C'), ('CA', 'CB'), ('N', 'CB')}


def _pairs_allowed(res_a, names_a, res_b, names_b, forward):
    """Which atom pairs are scored for clashes: residues >= 2 apart, plus the
    >= 4-bond pairs between sequence neighbours."""
    ra, rb = np.asarray(res_a)[:, None], np.asarray(res_b)[None, :]
    d = rb - ra if forward else ra - rb          # > 0: b is later in sequence
    ok = np.abs(d) >= 2
    adj = np.abs(d) == 1
    if adj.any():
        na, nb = np.asarray(names_a, object), np.asarray(names_b, object)
        for i, j in zip(*np.nonzero(adj)):
            pair = (na[i], nb[j]) if d[i, j] > 0 else (nb[j], na[i])
            ok[i, j] = pair in _ADJ_PAIRS
    return ok


class SegmentModel:
    """One loop or tail in internal coordinates.

    Backbone ("chain") atoms -- N, CA, C per residue, or C, CA, N when building
    towards the N-terminus -- are placed by NeRF from the three backbone atoms
    of a fixed BASE residue. Residues in build order::

        hinge (deposited, restrained) -> new -> far hinge (loops) ->
        virtual TARGET (loops: must land on the fixed residue after the gap)
        or virtual next N (C-terminal tail: defines the last psi, O and OXT).

    Bond lengths and angles are the deposited values wherever every atom
    involved is deposited, ideal otherwise. omega is fixed (trans for new
    bonds). phi/psi are DOFs: free for new residues, restrained to the
    deposited values for hinge residues (these only move when enabled).
    Other atoms (O, CB, side chains of hinge residues) ride on local frames.
    """

    def __init__(self, spec, env, rng, args):
        self.spec, self.env, self.rng, self.args = spec, env, rng, args
        self.nprng = np.random.default_rng(rng.randrange(2 ** 32))
        self.R = args.clash_radius
        self.is_loop = spec['kind'] == 'loop'
        self.F = spec['dir'] == 'F'
        self.basins = RAMA_DEFAULT if (self.is_loop or args.tail_mode != 'extended') else RAMA_EXTENDED
        self.cap = math.radians(args.hinge_cap)
        self.flat = math.radians(3.0)
        self.k_h = args.hinge_k
        loc = _ideal_locals()

        res = [dict(kind='hinge', **h) for h in spec['hinge_lo']]
        blk_of = {num: bi for bi, blk in enumerate(spec.get('blocks', ())) for num in blk['nums']}
        res += [dict(kind='new', aa=aa, num=num, atoms={}, elem={}, block=blk_of.get(num, -1))
                for aa, num in spec['new']]
        res += [dict(kind='hinge', **h) for h in spec['hinge_hi']]
        self.m = len(res)
        if self.is_loop:
            res.append(dict(kind='target', aa=spec['target']['aa'], num=None,
                            atoms=spec['target']['atoms'], elem=spec['target']['elem']))
        elif spec['c_terminal']:
            res.append(dict(kind='vnext', aa='G', num=None, atoms={}, elem={}))
        self.res = res
        base = spec['base']
        order = ('N', 'CA', 'C') if self.F else ('C', 'CA', 'N')

        ext = [(-1, n) for n in order]
        for ri, r in enumerate(res):
            for n in (('N',) if r['kind'] == 'vnext' else order):
                ext.append((ri, n))
        self.ext = ext
        self.row = {key: k for k, key in enumerate(ext)}
        self.L = len(ext) - 3

        # rigid blocks (template domains): their first residue in build order
        # ("entry") is placed by its torsions; every other atom of the block
        # rides rigidly on the entry's N/CA/C frame
        self.blocks = []
        for bi, blk in enumerate(spec.get('blocks', ())):
            ris = [ri for ri, r in enumerate(res) if r.get('block', -1) == bi]
            self.blocks.append({'res': ris, 'entry': ris[0], 'pack': set(blk['pack']),
                                'af': {res[ri]['num']: blk['atoms'][res[ri]['num']] for ri in ris},
                                'af_elem': {res[ri]['num']: blk['elem'][res[ri]['num']] for ri in ris}})

        def dep(ri, n):
            if ri == -1:
                return base['atoms'].get(n)
            if res[ri].get('block', -1) >= 0:          # template geometry inside a block
                return self.blocks[res[ri]['block']]['af'][res[ri]['num']].get(n)
            return res[ri]['atoms'].get(n) if res[ri]['kind'] in ('hinge', 'target') else None

        def aa_of(ri):
            return base['aa'] if ri == -1 else res[ri]['aa']
        self._dep, self._aa_of = dep, aa_of

        L = self.L
        self.bond, self.cosA, self.sinA = np.zeros(L), np.zeros(L), np.zeros(L)
        self.tors = np.zeros(L)
        self.kind = [''] * L
        self.ref = np.zeros(L)
        self.owner = np.full(L, -2)
        self.ttype = [''] * L
        self.phi_idx, self.psi_idx = {}, {}
        for j in range(L):
            k = j + 3
            (r0, n0), (r1, n1), (r2, n2), (r3, n3) = ext[k], ext[k - 1], ext[k - 2], ext[k - 3]
            d0, d1, d2, d3 = dep(r0, n0), dep(r1, n1), dep(r2, n2), dep(r3, n3)
            self.bond[j] = np.linalg.norm(d0 - d1) if d0 is not None and d1 is not None \
                else _IDEAL_BOND[frozenset((n1, n0))]
            ang = _angle_deg(d2, d1, d0) if all(x is not None for x in (d0, d1, d2)) else _IDEAL_ANGLE[n1]
            self.cosA[j], self.sinA[j] = math.cos(math.radians(ang)), math.sin(math.radians(ang))
            all4 = all(x is not None for x in (d0, d1, d2, d3))
            meas = dihedral_deg(d3, d2, d1, d0) if all4 else None
            if {n2, n1} == {'C', 'N'}:
                self.kind[j], self.tors[j], self.ttype[j] = 'omega', meas if all4 else 180.0, 'omega'
                continue
            typ = 'phi' if {n2, n1} == {'N', 'CA'} else 'psi'
            self.ttype[j], self.owner[j] = typ, r1
            (self.phi_idx if typ == 'phi' else self.psi_idx)[r1] = j
            if all4:
                self.kind[j], self.ref[j] = 'restr', meas
            else:
                self.kind[j] = 'free'
                own = base['atoms'] if r1 == -1 else res[r1]['atoms']
                if typ == 'psi' and (r1 == -1 or res[r1]['kind'] == 'hinge') and \
                        all(x in own for x in ('N', 'CA', 'C', 'O')):
                    # psi of a deposited residue whose next N is new: its own O fixes it
                    self.kind[j] = 'restr'
                    self.ref[j] = dihedral_deg(own['N'], own['CA'], own['C'], own['O']) - 180.0
            if r1 == -1 and self.kind[j] == 'restr':
                self.kind[j] = 'fixed'          # torsion of the fixed base: its atoms depend on it
            if typ == 'phi' and aa_of(r1) == 'P' and self.kind[j] == 'free':
                self.kind[j], self.ref[j] = 'pro', -65.0
            if self.kind[j] in ('restr', 'fixed', 'pro'):
                self.tors[j] = self.ref[j]
            else:
                self.tors[j] = -70.0 if typ == 'phi' else 140.0
        # rows of a block after its entry residue are not placed by torsions
        self.row_block = np.full(len(ext), -1, int)
        for bi, blk in enumerate(self.blocks):
            rows = sorted(self.row[(ri, n)] for ri in blk['res'][1:] for n in ('N', 'CA', 'C'))
            blk['entry_rows'] = tuple(self.row[(blk['entry'], n)] for n in ('N', 'CA', 'C'))
            blk['k0'], blk['k1'] = (rows[0], rows[-1] + 1) if rows else (0, 0)
            assert rows == list(range(blk['k0'], blk['k1'])) and blk['k0'] > max(blk['entry_rows'])
            e = blk['af'][res[blk['entry']]['num']]
            blk['frame_af'] = (e['N'], e['CA'], e['C'])
            blk['local_rows'] = np.array([_to_local(*blk['frame_af'], blk['af'][res[ext[k][0]]['num']][ext[k][1]])
                                          for k in range(blk['k0'], blk['k1'])]).reshape(-1, 3)
            self.row_block[blk['k0']:blk['k1']] = bi
            for k in range(blk['k0'], blk['k1']):
                self.kind[k - 3] = 'rigid'
        self.tors = np.array(wrap_deg(self.tors), float)
        self.ref = np.array(wrap_deg(self.ref), float)

        # ---- branch atoms (O, CB / side chains, OXT, missing base O)
        br = []   # (res index, name, element, (row a, row b, row c), local)
        for ri in range(self.m):
            r = res[ri]
            rN, rCA, rC = self.row[(ri, 'N')], self.row[(ri, 'CA')], self.row[(ri, 'C')]
            nxt = (ri + 1, 'N') if self.F else ((ri - 1, 'N') if ri > 0 else (-1, 'N'))
            nN = self.row.get(nxt)
            depN = dep(*nxt) if nN is not None else None
            bi = r.get('block', -1)
            if bi >= 0:
                blk = self.blocks[bi]
                af, el = blk['af'][r['num']], blk['af_elem'][r['num']]
                nxt_in = nxt[0] in blk['res']           # O is rigid only if the next residue is in the block
                rigid_names = [n for n in af if n not in ('N', 'CA', 'C', 'OXT') and
                               (n != 'O' or nxt_in) and r['num'] not in blk['pack']]
                if r['num'] in blk['pack']:
                    rigid_names = ['O'] if (nxt_in and 'O' in af) else []
                for n in rigid_names:
                    br.append((ri, n, el.get(n, n[0]), blk['entry_rows'], _to_local(*blk['frame_af'], af[n]),
                               'rigid'))
                if nN is not None and not ('O' in rigid_names):
                    br.append((ri, 'O', 'O', (rCA, rC, nN), loc['O']))
                if nN is not None and spec['c_terminal'] and ri == self.m - 1:
                    br.append((ri, 'OXT', 'O', (rCA, rC, nN), loc['OXT']))
                if r['num'] in blk['pack'] and r['aa'] != 'G':
                    br.append((ri, 'CB', 'C', (rN, rCA, rC), loc['CB']))
                continue
            if nN is not None:
                if r['kind'] == 'hinge' and 'O' in r['atoms'] and depN is not None:
                    lo = _to_local(r['atoms']['CA'], r['atoms']['C'], depN, r['atoms']['O'])
                else:
                    lo = loc['O']
                br.append((ri, 'O', 'O', (rCA, rC, nN), lo))
                if spec['c_terminal'] and ri == self.m - 1:
                    br.append((ri, 'OXT', 'O', (rCA, rC, nN), loc['OXT']))
            if r['kind'] == 'hinge':
                for name, xyz in r['atoms'].items():
                    if name not in ('N', 'CA', 'C', 'O', 'OXT'):
                        br.append((ri, name, r['elem'].get(name, name[0]), (rN, rCA, rC),
                                   _to_local(r['atoms']['N'], r['atoms']['CA'], r['atoms']['C'], xyz)))
            elif r['aa'] != 'G':
                br.append((ri, 'CB', 'C', (rN, rCA, rC), loc['CB']))
        self.base_O_missing = self.F and 'O' not in base['atoms']
        if self.base_O_missing:
            br.append((-1, 'O', 'O', (self.row[(-1, 'CA')], self.row[(-1, 'C')], self.row[(0, 'N')]), loc['O']))
        self.br = br
        self.br_rows = np.array([b[3] for b in br], int).reshape(-1, 3)
        self.br_local = np.array([b[4] for b in br], float).reshape(-1, 3)
        self.br_res = np.array([b[0] for b in br], int)

        # ---- atoms that are scored
        self.X = np.zeros((len(ext), 3))
        for i, n in enumerate(order):
            self.X[i] = base['atoms'][n]
        real_rows = [k for k, (ri, n) in enumerate(ext) if 0 <= ri < self.m]
        self.mob_rows = np.array(real_rows, int)
        self.mob_res = np.array([ext[k][0] for k in real_rows] + list(self.br_res), int)
        rigid_br = np.array([len(b) > 5 for b in br], bool)      # template atoms of a block
        self.mob_is_cb_new = np.array([False] * len(real_rows) +
                                      [b[1] == 'CB' and res[b[0]]['kind'] == 'new' and len(b) == 5 for b in br])
        self.mob_bulk = np.array([0.0] * len(real_rows) +
                                 [max(self.R, CB_BUFFER.get(res[b[0]]['aa'], CB_BUFFER_DEFAULT) * args.cb_scale)
                                  if b[1] == 'CB' and b[0] >= 0 and res[b[0]]['kind'] == 'new' and len(b) == 5
                                  else 0.0 for b in br])
        # block id per scored atom: pairs inside one rigid block are never scored
        row_blk = [res[ext[k][0]].get('block', -1) if 0 <= ext[k][0] < self.m else -1 for k in real_rows]
        self.mob_block = np.array(row_blk + [res[b[0]].get('block', -1) if rigid_br[i] else -1
                                             for i, b in enumerate(br)], int)
        fixed_pts, fixed_res = [], []
        for n, x in base['atoms'].items():
            fixed_pts.append(x)
            fixed_res.append(-1)
        if self.is_loop:
            for n, x in spec['target']['atoms'].items():
                fixed_pts.append(x)
                fixed_res.append(self.m)
        self.fixed_pts = np.array(fixed_pts, float).reshape(-1, 3)
        self.fixed_res = np.array(fixed_res, int)
        self.fixed_names = list(base['atoms']) + (list(spec['target']['atoms']) if self.is_loop else [])
        self.mob_names = [ext[k][1] for k in real_rows] + [b[1] for b in br]
        allres = np.concatenate([self.mob_res, self.fixed_res])
        nm = len(self.mob_res)
        self.big = nm > BIG_SEGMENT_ATOMS or bool(self.blocks)
        if self.big:
            # sparse pair rule (see _pairs_allowed): residue ids, sequence
            # positions and name codes per atom, plus the adjacent-pair table
            codes = {n: i for i, n in enumerate(sorted(set(self.mob_names + self.fixed_names)))}
            self.all_res = allres
            self.all_seq = allres if self.F else -allres
            self.all_code = np.array([codes[n] for n in self.mob_names + self.fixed_names], int)
            self.all_block = np.concatenate([self.mob_block, np.full(len(self.fixed_res), -1, int)])
            self.code_of = codes
            self.adj_table = np.zeros((len(codes), len(codes)), bool)
            for (a, b) in _ADJ_PAIRS:
                if a in codes and b in codes:
                    self.adj_table[codes[a], codes[b]] = True
        else:
            self.allowed = _pairs_allowed(self.mob_res, self.mob_names, allres, self.mob_names + self.fixed_names, self.F)
            self.allowed[np.arange(nm), np.arange(nm)] = False
        self.ext_res = np.array([ri for ri, _ in ext], int)
        self.ext_names = np.array([n for _, n in ext], object)
        self.br_names = np.array([b[1] for b in br], object)
        self.br_O_index = {}                     # first O branch of each residue
        for i, b in enumerate(br):
            if b[1] == 'O':
                self.br_O_index.setdefault(b[0], i)
        self.tgt_rows = [self.row[(self.m, n)] for n in ('N', 'CA', 'C')] if self.is_loop else []
        self.tgt_xyz = np.array([spec['target']['atoms'][n] for n in ('N', 'CA', 'C')]) if self.is_loop else None
        self.new_res = [ri for ri in range(self.m) if res[ri]['kind'] == 'new']
        # side chains packed from rotamers: flexible new residues and block
        # residues whose type differs from the template
        self.pack_res = [ri for ri in self.new_res if res[ri]['block'] < 0 or
                         res[ri]['num'] in self.blocks[res[ri]['block']]['pack']]
        # MC: a clash in a block is relieved by the torsions before its entry
        self.mc_res = np.array([self.blocks[res[ri]['block']]['entry'] if 0 <= ri < self.m and
                                res[ri].get('block', -1) >= 0 else ri for ri in range(self.m)] + [self.m], int)
        self.rama_pairs = [(self.phi_idx[ri], self.psi_idx[ri]) for ri in self.new_res
                           if ri in self.phi_idx and ri in self.psi_idx and res[ri]['block'] < 0]
        self.rama_phi = np.array([a for a, _ in self.rama_pairs], int)
        self.rama_psi = np.array([b for _, b in self.rama_pairs], int)
        self.restr =[j for j in range(L) if self.kind[j] == 'restr']
        self.tors0 = self.tors.copy()
        for bi, blk in enumerate(self.blocks):
            # atoms that move with the entry frame: rows after the entry, then template branch atoms
            bidx = [i for i, b in enumerate(br) if len(b) > 5 and res[b[0]].get('block', -1) == bi]
            blk['cand_local'] = np.vstack([blk['local_rows'], self.br_local[bidx].reshape(-1, 3)])
            rows = list(range(blk['k0'], blk['k1']))
            blk['cand_res'] = np.array([self.ext_res[blk['entry_rows'][0]]] * 3 + [ext[k][0] for k in rows] +
                                       [br[i][0] for i in bidx], int)
            names = ['N', 'CA', 'C'] + [ext[k][1] for k in rows] + [br[i][1] for i in bidx]
            blk['cand_code'] = np.array([self.code_of[n] for n in names], int)
            blk['extent'] = float(np.linalg.norm(blk['cand_local'], axis=1).max()) if len(blk['cand_local']) else 0.0
            exit_ri = blk['res'][-1]
            blk['exit_index'] = 3 + self.row[(exit_ri, 'C' if self.F else 'N')] - blk['k0'] if rows else 2

    # ------------------------------------------------------------ geometry
    def rebuild(self, upto=None):
        self.rebuild_range(0, self.L if upto is None else upto)

    def rebuild_range(self, j0, j1):
        """Re-place rows j0+3 .. j1+2 (torsions j0 .. j1-1) from the current
        rows j0 .. j0+2: NeRF, except the rows of a rigid block after its entry
        residue, which follow the entry's frame."""
        if j1 <= j0:
            return
        X = self.X
        P = [tuple(X[j0]), tuple(X[j0 + 1]), tuple(X[j0 + 2])]
        t = np.radians(self.tors[j0:j1])
        j = j0
        while j < j1:
            bi = self.row_block[j + 3] if self.blocks else -1
            if bi >= 0:
                blk = self.blocks[bi]
                e = [np.array(P[r - j0]) if r >= j0 else X[r] for r in blk['entry_rows']]
                pts = blk['local_rows'] @ _frames(e[0], e[1], e[2]) + e[1]
                end = min(blk['k1'], j1 + 3)
                P.extend(map(tuple, pts[j + 3 - blk['k0']:end - blk['k0']]))
                j = end - 3
                continue
            P.append(_place_py(P[-3], P[-2], P[-1], self.bond[j], self.cosA[j], self.sinA[j], t[j - j0]))
            j += 1
        X[j0 + 3:j1 + 3] = P[3:]

    def rotate_downstream(self, j, delta_deg):
        """Change torsion j by delta_deg on the coordinates directly: every row
        placed after it turns rigidly about the bond (row j+1 -> row j+2)."""
        X = self.X
        o = X[j + 2]
        u = o - X[j + 1]
        u = u / np.linalg.norm(u)
        X[j + 3:] = (X[j + 3:] - o) @ rotation_matrix(u, delta_deg).T + o

    def branch_xyz(self, rows_ok=None):
        X = self.X
        a, b, c = X[self.br_rows[:, 0]], X[self.br_rows[:, 1]], X[self.br_rows[:, 2]]
        R = _frames(a, b, c)
        return np.einsum('ni,nij->nj', self.br_local, R) + b

    def branch_xyz_rows(self, sel):
        """branch_xyz() for the branch atoms in index array sel only."""
        if not len(sel):
            return np.zeros((0, 3))
        X, rows = self.X, self.br_rows[sel]
        R = _frames(X[rows[:, 0]], X[rows[:, 1]], X[rows[:, 2]])
        return np.einsum('ni,nij->nj', self.br_local[sel], R) + X[rows[:, 1]]

    def mobile_xyz(self):
        return np.vstack([self.X[self.mob_rows], self.branch_xyz()])

    # -------------------------------------------------------------- energy
    def closure_rmsd(self):
        if not self.is_loop:
            return 0.0
        d = self.X[self.tgt_rows] - self.tgt_xyz
        return math.sqrt((d * d).sum() / 3)

    def energy(self, hinge_on, w_bulk=None, w_rama=None):
        w_bulk = self.args.w_bulk if w_bulk is None else w_bulk
        w_rama = self.args.w_rama if w_rama is None else w_rama
        M = self.mobile_xyz()
        bg = self.env.penetration(M, self.R, squared=True)
        allp = np.vstack([M, self.fixed_pts])
        nm = len(M)
        if self.big:
            self_e, self_pp, pen_max = self._self_clash_sparse(allp, nm)
            per_atom = bg + self_pp
        else:
            d = np.sqrt(((M[:, None, :] - allp[None, :, :]) ** 2).sum(axis=2))
            pen = np.where(self.allowed, np.clip(self.R - d, 0, None), 0.0)
            sq = pen ** 2
            self_e = sq[:, :nm].sum() / 2 + sq[:, nm:].sum()
            per_atom = bg + sq.sum(axis=1)
            pen_max = float(pen.max(initial=0.0))
        bulk = 0.0
        if self.mob_is_cb_new.any():
            idx = np.nonzero(self.mob_is_cb_new)[0]
            bulk = self.env.penetration(M[idx], self.mob_bulk[idx], squared=True).sum()
        if self.big and self.rama_pairs:
            rama = float(rama_energy(self.tors[self.rama_phi], self.tors[self.rama_psi], self.basins).sum())
        else:
            rama = sum(float(rama_energy(self.tors[a], self.tors[b], self.basins)[0]) for a, b in self.rama_pairs)
        restr = 0.0
        if self.restr:
            dev = np.abs(np.radians(wrap_deg(self.tors[self.restr] - self.ref[self.restr])))
            restr = self.k_h * float((np.clip(dev - self.flat, 0, None) ** 2).sum())
        close = 0.0
        if self.is_loop:
            dd = self.X[self.tgt_rows] - self.tgt_xyz
            close = 200.0 * float((dd * dd).sum())
        clash = 10.0 * (bg.sum() + self_e)
        worst = max(self.env.worst(M, self.R), pen_max)
        per_res = np.bincount(np.clip(self.mob_res, 0, None), weights=per_atom, minlength=self.m)
        E = clash + w_bulk * bulk + w_rama * rama + restr + close
        return E, clash, self.closure_rmsd(), per_res, worst

    def _self_clash_sparse(self, allp, nm):
        """Same terms as the dense self-clash block of energy(), from the
        pairs closer than the clash radius only (all others contribute 0).
        Returns (self_e, per-mobile-atom sum of p**2, max p)."""
        pairs = cKDTree(allp).query_pairs(self.R, output_type='ndarray')
        per = np.zeros(nm)
        if not len(pairs):
            return 0.0, per, 0.0
        i, j = pairs[:, 0], pairs[:, 1]
        swap = i > j
        i, j = np.where(swap, j, i), np.where(swap, i, j)
        keep = i < nm                           # at least one mobile atom (fixed-fixed pairs are not scored)
        i, j = i[keep], j[keep]
        sa, sb = self.all_seq[i], self.all_seq[j]
        gap = np.abs(sb - sa)
        lo = np.where(sa < sb, self.all_code[i], self.all_code[j])
        hi = np.where(sa < sb, self.all_code[j], self.all_code[i])
        ok = (gap >= 2) | ((gap == 1) & self.adj_table[lo, hi])
        if self.blocks:
            bi, bj = self.all_block[i], self.all_block[j]
            ok &= ~((bi >= 0) & (bi == bj))
        i, j = i[ok], j[ok]
        if not len(i):
            return 0.0, per, 0.0
        p = np.clip(self.R - np.linalg.norm(allp[i] - allp[j], axis=1), 0, None)
        sq = p * p
        np.add.at(per, i, sq)
        mm = j < nm
        np.add.at(per, j[mm], sq[mm])
        return float(sq.sum()), per, float(p.max())

    # --------------------------------------------------------------- growth
    def _rama(self, m, phi_given=None, psi_given=None):
        w = np.array([b[2] for b in self.basins], float)
        if psi_given is not None:
            w = w * np.exp(-0.5 * (wrap_deg(np.array([b[1] for b in self.basins]) - psi_given) / 30.0) ** 2) + 1e-12
        if phi_given is not None:
            w = w * np.exp(-0.5 * (wrap_deg(np.array([b[0] for b in self.basins]) - phi_given) / 30.0) ** 2) + 1e-12
        j = self.nprng.choice(len(self.basins), size=m, p=w / w.sum())
        b = np.array(self.basins, float)[j]
        return b[:, 0] + self.nprng.normal(0, RAMA_SIGMA, m), b[:, 1] + self.nprng.normal(0, RAMA_SIGMA, m)

    def _sample(self, j, m):
        """Candidate values for torsion j (m samples)."""
        kd = self.kind[j]
        if kd in ('fixed', 'restr', 'omega'):
            return np.full(m, self.tors[j])
        if kd == 'pro':
            return -65.0 + self.nprng.normal(0, 10, m)
        own = self.owner[j]
        if self.ttype[j] == 'phi':
            pj = self.psi_idx.get(own)
            given = self.tors[pj] if (pj is not None and pj < j) else None
            return self._rama(m, psi_given=given)[0]
        pj = self.phi_idx.get(own)
        given = self.tors[pj] if (pj is not None and pj < j) else None
        return self._rama(m, phi_given=given)[1]

    def grow(self, n_candidates=12, retries=40, max_backtrack=3, escape_radius=8.0):
        """Place new residues one at a time (vectorised candidates), keeping
        clash-free ones; on a dead end step back 1..max_backtrack residues."""
        self.rebuild()
        if not self.new_res:
            return True
        first_row = {ri: min(self.row[(ri, n)] for n in ('N', 'CA', 'C')) for ri in range(self.m)}
        # atoms that already exist while growing: fixed self + far-hinge deposited atoms
        static_pts, static_res, static_names = [self.fixed_pts], [self.fixed_res], list(self.fixed_names)
        for ri in range(self.new_res[-1] + 1, self.m):
            pts = np.array(list(self.res[ri]['atoms'].values()), float)
            static_pts.append(pts)
            static_res.append(np.full(len(pts), ri))
            static_names += list(self.res[ri]['atoms'])
        static_pts, static_res = np.vstack(static_pts), np.concatenate(static_res)
        goal = None
        if self.is_loop:
            nxt = self.new_res[-1] + 1
            goal = self.res[nxt]['atoms']['N'] if nxt < self.m else self.tgt_xyz[0]
        kpos, clean, backtracks = 0, True, 0
        budget = 3 * len(self.new_res) + 3
        kpos_of = {ri: k for k, ri in enumerate(self.new_res)}
        while kpos < len(self.new_res):
            ri = self.new_res[kpos]
            bi = self.res[ri]['block']
            if bi >= 0 and ri != self.blocks[bi]['entry']:     # a backtrack landed inside a block
                kpos = kpos_of[self.blocks[bi]['entry']]
                continue
            blk = self.blocks[bi] if bi >= 0 else None
            r0 = first_row[ri]
            js = [r0 - 3, r0 - 2, r0 - 1]          # torsion indices of the residue's 3 chain atoms
            # rows < r0 are current: earlier torsions never change after their
            # rows are placed (a backtrack only re-places later residues)
            best, soft, soft_pen = None, None, np.inf
            rounds = retries
            nb = None
            while rounds > 0 and best is None:
                m = n_candidates * min(8, rounds)
                rounds -= 8
                tv = [self._sample(j, m) for j in js]
                A = [self.X[r0 - 3], self.X[r0 - 2], self.X[r0 - 1]]
                pos = []
                for q, j in enumerate(js):
                    p = nerf(A[-3], A[-2], A[-1], self.bond[j],
                             math.degrees(math.atan2(self.sinA[j], self.cosA[j])), tv[q])
                    pos.append(p)
                    A.append(p)
                byname = dict(zip(('N', 'CA', 'C') if self.F else ('C', 'CA', 'N'), pos))
                if blk is not None:
                    if nb is None:
                        nb = self._grow_neighbours(ri, r0, static_pts, static_res, static_names,
                                                   cut=self.R + blk['extent'] + GROW_REACH)
                    pen, exit_pts, centre = self._block_candidates(blk, ri, byname, nb)
                    bulk = np.zeros(m)
                    feas = np.zeros(m)
                    if goal is not None:
                        remaining = len(self.new_res) - kpos - len(blk['res'])
                        feas = np.clip(np.linalg.norm(exit_pts - goal, axis=1) -
                                       REACH_PER_RES * (remaining + 1), 0, None)
                    okm = np.nonzero((pen <= 1e-12) & (feas <= 1e-9))[0]
                    if len(okm):
                        score = (0.002 * self.env.burial(centre[okm], escape_radius) if not self.is_loop
                                 else 0.3 * self.nprng.random(len(okm)))
                        best = [tv[q][okm[int(np.argmin(score))]] for q in range(3)]
                    else:
                        tot = pen + 5 * feas ** 2
                        q0 = int(np.argmin(tot))
                        if tot[q0] < soft_pen:
                            soft_pen, soft = tot[q0], [tv[q][q0] for q in range(3)]
                    continue
                cand = [byname['N'], byname['CA'], byname['C']]
                cres = [ri, ri, ri]
                cnames = ['N', 'CA', 'C']
                loc = _ideal_locals()
                if self.res[ri]['aa'] != 'G':
                    R = _frames(byname['N'], byname['CA'], byname['C'])
                    cand.append(np.einsum('i,nij->nj', loc['CB'], R) + byname['CA'])
                    cres.append(ri)
                    cnames.append('CB')
                if self.F and ri > 0:        # O of the previous residue now has its frame
                    pr = ri - 1
                    Rf = _frames(np.broadcast_to(self.X[self.row[(pr, 'CA')]], byname['N'].shape),
                                 np.broadcast_to(self.X[self.row[(pr, 'C')]], byname['N'].shape), byname['N'])
                    lo = self.br[self.br_O_index[pr]][4]
                    cand.append(np.einsum('i,nij->nj', lo, Rf) + self.X[self.row[(pr, 'C')]])
                    cres.append(pr)
                    cnames.append('O')
                if not self.F:               # O of this residue (frame uses the inner N)
                    nN = self.X[self.row[(ri - 1, 'N')] if ri > 0 else self.row[(-1, 'N')]]
                    Rf = _frames(byname['CA'], byname['C'], np.broadcast_to(nN, byname['C'].shape))
                    lo = self.br[self.br_O_index[ri]][4]
                    cand.append(np.einsum('i,nij->nj', lo, Rf) + byname['C'])
                    cres.append(ri)
                    cnames.append('O')
                C3 = np.stack(cand, axis=1)                         # (m, k, 3)
                cres = np.array(cres)
                flat = C3.reshape(-1, 3)
                pen = self.env.penetration(flat, self.R, squared=True).reshape(m, -1).sum(axis=1)
                if nb is None:          # placed atoms do not change between sampling rounds
                    nb = self._grow_neighbours(ri, r0, static_pts, static_res, static_names)
                O_, Or, onames = nb
                d = np.sqrt(((C3[:, :, None, :] - O_[None, None, :, :]) ** 2).sum(-1))
                ok_pair = _pairs_allowed(cres, cnames, Or, onames, self.F)
                # the candidate's own atoms vs each other (O of previous residue vs this residue)
                if len(set(cres.tolist())) > 1:
                    dd = np.sqrt(((C3[:, :, None, :] - C3[:, None, :, :]) ** 2).sum(-1))
                    okc = np.triu(_pairs_allowed(cres, cnames, cres, cnames, self.F), 1)
                    pen += (np.where(okc[None], np.clip(self.R - dd, 0, None), 0.0) ** 2).sum(axis=(1, 2))
                pen += (np.where(ok_pair[None], np.clip(self.R - d, 0, None), 0.0) ** 2).sum(axis=(1, 2))
                bulk = np.zeros(m)
                if self.res[ri]['aa'] != 'G':
                    bulk = self.env.penetration(C3[:, 3], max(self.R, CB_BUFFER.get(self.res[ri]['aa'],
                                                                                   CB_BUFFER_DEFAULT) * self.args.cb_scale),
                                                squared=True)
                feas = np.zeros(m)
                if goal is not None:
                    remaining = len(self.new_res) - kpos - 1
                    reach = REACH_PER_RES * (remaining + 1)   # CCD does the exact closure
                    feas = np.clip(np.linalg.norm(byname['C'] - goal, axis=1) - reach, 0, None)
                okm = np.nonzero((pen <= 1e-12) & (feas <= 1e-9))[0]
                if len(okm):
                    score = bulk[okm]
                    if not self.is_loop:
                        score = score + 0.002 * self.env.burial(byname['CA'][okm], escape_radius)
                    else:
                        score = score + 0.3 * self.nprng.random(len(okm))
                    best = [tv[q][okm[int(np.argmin(score))]] for q in range(3)]
                else:
                    tot = pen + 5 * feas ** 2
                    q0 = int(np.argmin(tot))
                    if tot[q0] < soft_pen:
                        soft_pen, soft = tot[q0], [tv[q][q0] for q in range(3)]
            if best is None and backtracks < budget and kpos > 0:
                backtracks += 1
                kpos = max(0, kpos - self.rng.randint(1, max_backtrack))
                continue
            if best is None:
                best, clean = soft, False
            for q, j in enumerate(js):
                self.tors[j] = wrap_deg(best[q])
            if blk is not None:
                self.rebuild_range(r0 - 3, blk['k1'] - 3 if blk['k1'] else r0)
                kpos += len(blk['res'])
            else:
                self.rebuild_range(r0 - 3, r0)
                kpos += 1
        self.rebuild()
        return clean

    def _pair_ok(self, ra, ca, rb, cb):
        """Vectorised _pairs_allowed on residue indices and name codes."""
        sa, sb = (ra, rb) if self.F else (-ra, -rb)
        gap = np.abs(sb - sa)
        lo, hi = np.where(sa < sb, ca, cb), np.where(sa < sb, cb, ca)
        return (gap >= 2) | ((gap == 1) & self.adj_table[lo, hi])

    def _block_candidates(self, blk, ri, byname, nb):
        """Clash penalty of each candidate placement of a whole block (entry
        N/CA/C from the sampled torsions), plus the O that bridges the block to
        the residue before it. Returns (penalty, exit chain atom, centre)."""
        R = _frames(byname['N'], byname['CA'], byname['C'])                    # (m, 3, 3)
        B = np.einsum('ki,mij->mkj', blk['cand_local'], R) + byname['CA'][:, None, :]
        A = np.concatenate([np.stack([byname['N'], byname['CA'], byname['C']], axis=1), B], axis=1)
        m, K = A.shape[:2]
        flat = A.reshape(-1, 3)
        pen = self.env.penetration(flat, self.R, squared=True).reshape(m, K).sum(axis=1)
        O_, Or, onames = nb
        ocode = np.array([self.code_of[n] for n in onames], int)
        if len(O_):
            sdm = cKDTree(flat).sparse_distance_matrix(cKDTree(O_), self.R, output_type='ndarray')
            if len(sdm):
                ci, oj = sdm['i'] % K, sdm['j']
                ok = self._pair_ok(blk['cand_res'][ci], blk['cand_code'][ci], Or[oj], ocode[oj])
                p = np.clip(self.R - sdm['v'], 0, None) ** 2
                pen += np.bincount(sdm['i'][ok] // K, weights=p[ok], minlength=m)
        # the O between the block and the chain before it
        if self.F and ri > 0:
            pr = ri - 1
            ca, c = self.X[self.row[(pr, 'CA')]], self.X[self.row[(pr, 'C')]]
            Rf = _frames(np.broadcast_to(ca, byname['N'].shape), np.broadcast_to(c, byname['N'].shape), byname['N'])
            Opos, ores = np.einsum('i,nij->nj', self.br[self.br_O_index[pr]][4], Rf) + c, pr
        elif not self.F:
            nN = self.X[self.row[(ri - 1, 'N')] if ri > 0 else self.row[(-1, 'N')]]
            Rf = _frames(byname['CA'], byname['C'], np.broadcast_to(nN, byname['C'].shape))
            Opos, ores = np.einsum('i,nij->nj', self.br[self.br_O_index[ri]][4], Rf) + byname['C'], ri
        else:
            Opos = None
        if Opos is not None:
            oc = self.code_of['O']
            pen += self.env.penetration(Opos, self.R, squared=True)
            if len(O_):
                d = np.linalg.norm(Opos[:, None, :] - O_[None, :, :], axis=2)
                ok = self._pair_ok(np.full(len(O_), ores), np.full(len(O_), oc), Or, ocode)
                pen += (np.where(ok[None], np.clip(self.R - d, 0, None), 0.0) ** 2).sum(axis=1)
            d = np.linalg.norm(Opos[:, None, :] - A, axis=2)
            ok = self._pair_ok(np.full(K, ores), np.full(K, oc), blk['cand_res'], blk['cand_code'])
            pen += (np.where(ok[None], np.clip(self.R - d, 0, None), 0.0) ** 2).sum(axis=1)
        return pen, A[:, blk['exit_index']], B.mean(axis=1) if B.shape[1] else byname['CA']

    def _grow_neighbours(self, ri, r0, static_pts, static_res, static_names, cut=None):
        """Atoms that exist while residue ri is placed: static ones plus the
        chain and branch atoms of residues before ri. Big segments keep only
        those within reach of a candidate atom (farther ones score 0)."""
        if not self.big:
            prev_rows = [k for k in range(3, r0) if 0 <= self.ext[k][0] < ri]
            others = [static_pts] + ([self.X[prev_rows]] if prev_rows else [])
            ores = [static_res] + ([np.array([self.ext[k][0] for k in prev_rows])] if prev_rows else [])
            onames = static_names + [self.ext[k][1] for k in prev_rows]
            B = self.branch_xyz()
            sel = (self.br_res >= 0) & (self.br_res < ri) & (self.br_rows.max(axis=1) < r0)
            if sel.any():
                others.append(B[sel])
                ores.append(self.br_res[sel])
                onames += [self.br[q][1] for q in np.nonzero(sel)[0]]
            return np.vstack(others), np.concatenate(ores), onames
        anchor = self.X[r0 - 1]
        cut = self.R + GROW_REACH if cut is None else cut
        er = self.ext_res[3:r0]
        prev_rows = np.nonzero((er >= 0) & (er < ri))[0] + 3
        sel = np.nonzero((self.br_res >= 0) & (self.br_res < ri) & (self.br_rows.max(axis=1) < r0))[0]
        B = self.branch_xyz_rows(sel)
        pts = np.vstack([static_pts, self.X[prev_rows], B])
        res = np.concatenate([static_res, self.ext_res[prev_rows], self.br_res[sel]])
        names = np.concatenate([np.array(static_names, object), self.ext_names[prev_rows], self.br_names[sel]])
        near = np.nonzero(((pts - anchor) ** 2).sum(axis=1) < cut * cut)[0]
        return pts[near], res[near], list(names[near])

    # ------------------------------------------------------------------ CCD
    def dofs(self, hinge_on):
        return [j for j in range(self.L) if self.kind[j] == 'free' or (hinge_on and self.kind[j] == 'restr')]

    def ccd(self, dofs, sweeps=300, tol=0.05, skip=None):
        """Cyclic coordinate descent: rotate one torsion at a time (from the
        target end backwards) to bring the virtual target N/CA/C onto the real
        one. Restrained (hinge) torsions stay within +/- hinge_cap."""
        if not self.is_loop or not dofs:
            return self.closure_rmsd()
        dofs = sorted(j for j in dofs if j != skip)
        T = self.tgt_xyz
        self.rebuild()
        for _ in range(sweeps):
            if self.closure_rmsd() < tol:
                break
            E = self.X[self.tgt_rows].copy()
            for j in reversed(dofs):
                o = self.X[j + 2]
                u = self.X[j + 2] - self.X[j + 1]
                u = u / np.linalg.norm(u)
                r = E - o
                rp = r - np.outer(r @ u, u)
                s = np.linalg.norm(rp, axis=1)
                keep = s > 1e-6
                if not keep.any():
                    continue
                rh = rp[keep] / s[keep, None]
                sh = np.cross(u, rh)
                f = (T - o)[keep]
                th = math.atan2(float((s[keep] * (f * sh).sum(1)).sum()), float((s[keep] * (f * rh).sum(1)).sum()))
                if self.kind[j] == 'restr':
                    new = self.ref[j] + np.clip(wrap_deg(self.tors[j] + math.degrees(th) - self.ref[j]),
                                                -self.args.hinge_cap, self.args.hinge_cap)
                    th = math.radians(float(wrap_deg(new - self.tors[j])))
                if abs(th) < 1e-9:
                    continue
                self.tors[j] = float(wrap_deg(self.tors[j] + math.degrees(th)))
                E = (E - o) @ rotation_matrix(u, math.degrees(th)).T + o
            self.rebuild()
        return self.closure_rmsd()

    def close_ls(self, dofs, iters=30, tol=0.01, skip=None):
        """Finish closure with Levenberg-Marquardt on the torsions: the
        derivative of a downstream atom x w.r.t. torsion j is u_j x (x - o_j),
        so the 9 x n Jacobian is exact. Small steps => torsions stay close to
        their current values; hinge torsions stay within +/- hinge_cap."""
        if not self.is_loop:
            return 0.0
        dofs = [j for j in dofs if j != skip]
        self.rebuild()
        cur = self.closure_rmsd()
        if not dofs:
            return cur
        lam = 1e-2
        wts = np.array([4.0 if self.kind[j] == 'restr' else 1.0 for j in dofs])
        for _ in range(iters):
            if cur < tol:
                break
            E = self.X[self.tgt_rows]
            J = np.zeros((9, len(dofs)))
            for c, j in enumerate(dofs):
                o = self.X[j + 2]
                u = o - self.X[j + 1]
                u = u / np.linalg.norm(u)
                J[:, c] = np.cross(u, E - o).ravel()
            r = (self.tgt_xyz - E).ravel()
            JTJ = J.T @ J
            scale = np.trace(JTJ) / len(dofs) + 1e-9
            step = np.degrees(np.linalg.solve(JTJ + np.diag(lam * scale * wts), J.T @ r))
            mx = np.abs(step).max()
            if mx > 20:
                step *= 20 / mx
            saved = self.tors.copy()
            for c, j in enumerate(dofs):
                new = self.tors[j] + step[c]
                if self.kind[j] == 'restr':
                    new = self.ref[j] + np.clip(wrap_deg(new - self.ref[j]), -self.args.hinge_cap, self.args.hinge_cap)
                self.tors[j] = float(wrap_deg(new))
            self.rebuild()
            nxt = self.closure_rmsd()
            if nxt < cur:
                cur, lam = nxt, max(lam / 3, 1e-6)
            else:
                self.tors = saved
                self.rebuild()
                lam *= 5
                if lam > 1e3:
                    break
        return cur

    def close(self, dofs, sweeps, tol):
        """CCD from far away, least squares to finish."""
        if not self.is_loop:
            return 0.0
        if self.closure_rmsd() > 0.5:
            self.ccd(dofs, sweeps, 0.3)
        return self.close_ls(dofs, 20, tol * 0.5)

    # ------------------------------------------------------------------- MC
    def mc(self, steps, hinge_on, t_start=1.0, t_end=0.01, sigma=15.0, w_bulk=None, until_clean=True):
        """Metropolis MC over phi/psi (and restrained hinge torsions when
        enabled). Loops are re-closed by a few CCD sweeps after every move."""
        dofs = self.dofs(hinge_on)
        if not dofs:
            return self.energy(hinge_on, w_bulk)[4], 0
        tol = self.args.closure_tol
        E, clash, cerr, per_res, worst = self.energy(hinge_on, w_bulk)
        key = lambda c, ce, e: (c > 1e-9 or ce > tol, c, e)
        best = (key(clash, cerr, E), self.tors.copy(), worst)
        if until_clean and clash <= 1e-9 and cerr <= tol:
            return worst, 0
        accepted = 0
        dofs_arr = np.array(dofs, int)
        dof_res_arr = self.owner[dofs_arr]
        # tails: a torsion move is applied as a rigid rotation of the rows after
        # it (big segments; the full NeRF rebuild is O(length) in Python)
        rotate = self.big and not self.is_loop
        for step in range(steps):
            T = t_start * (t_end / t_start) ** (step / max(1, steps - 1))
            bad = np.nonzero(per_res > 1e-12)[0]
            if len(bad) and self.rng.random() < 0.8:
                r = int(self.mc_res[bad[self.rng.randrange(len(bad))]])
                pool = dofs_arr[(dof_res_arr >= r - 4) & (dof_res_arr <= r)].tolist() or dofs
            else:
                pool = dofs
            j = pool[self.rng.randrange(len(pool))]
            if self.kind[j] == 'restr':
                delta = self.rng.gauss(0, sigma / 3)
                if abs(wrap_deg(self.tors[j] + delta - self.ref[j])) > self.args.hinge_cap:
                    continue
            else:
                delta = self.rng.uniform(-180, 180) if self.rng.random() < 0.1 else self.rng.gauss(0, sigma)
            saved = self.tors.copy()
            self.tors[j] = wrap_deg(self.tors[j] + delta)
            if self.is_loop:
                self.close_ls(dofs, iters=4, tol=tol / 2, skip=j)
            elif rotate:
                saved_X = self.X.copy()
                self.rotate_downstream(j, float(wrap_deg(self.tors[j] - saved[j])))
            else:
                self.rebuild()
            E2, clash2, cerr2, per2, worst2 = self.energy(hinge_on, w_bulk)
            if E2 <= E or self.rng.random() < math.exp(-(E2 - E) / T):
                E, clash, cerr, per_res, worst = E2, clash2, cerr2, per2, worst2
                accepted += 1
                k2 = key(clash, cerr, E)
                if k2 < best[0]:
                    best = (k2, self.tors.copy(), worst)
                    if until_clean and not k2[0]:
                        break
            else:
                self.tors = saved
                if rotate:
                    self.X = saved_X
        self.tors = best[1].copy()
        self.rebuild()
        return best[2], accepted

    # ----------------------------------------------------------- reporting
    def hinge_shift(self):
        if not self.restr:
            return 0.0, 0.0
        dt = float(np.abs(wrap_deg(self.tors[self.restr] - self.tors0[self.restr])).max())
        return dt, 0.0


def _pack_new_sidechains(model, env_tree, args):
    """Side chains of new residues, outward from the base, against everything."""
    M = model.mobile_xyz()
    packed, sc_worst = {}, 0.0
    names = {}
    for k, (ri, n) in enumerate(model.ext):
        names[k] = (ri, n)
    if model.big:
        # one tree of the scored atoms; each residue sees only what its side
        # chain can reach (everything farther than the clash radius scores 0)
        P = np.vstack([M, model.fixed_pts])
        P_res = np.concatenate([model.mob_res, np.full(len(model.fixed_pts), -10 ** 9)])
        P_tree = cKDTree(P)
        cut = SIDECHAIN_REACH + args.clash_radius
        packed_ca, packed_keys = [], []
    for ri in model.pack_res:
        X = model.X
        N, CA, C = X[model.row[(ri, 'N')]], X[model.row[(ri, 'CA')]], X[model.row[(ri, 'C')]]
        if model.big:
            idx = np.array(P_tree.query_ball_point(CA, cut), int)
            idx = idx[P_res[idx] != ri]
            extra = [P[idx]]
            if packed_ca:
                dca = np.linalg.norm(np.array(packed_ca) - CA, axis=1)
                extra += [np.array([a[1] for a in packed[packed_keys[q]]]).reshape(-1, 3)
                          for q in np.nonzero(dca < cut + SIDECHAIN_REACH)[0]]
            pts = np.vstack(extra)
            env = Environment(env_tree, cKDTree(pts) if len(pts) else None)
        else:
            own = model.mob_res == ri
            extra = [M[~own], model.fixed_pts] + [np.array([a[1] for a in packed[q]]).reshape(-1, 3) for q in packed]
            env = Environment(env_tree, cKDTree(np.vstack(extra)))
        Oi = model.br_O_index.get(ri)
        O = M[len(model.mob_rows) + Oi] if Oi is not None else C
        atoms, _ = pack_sidechain(aa3(model.res[ri]['aa']), N, CA, C, O, env, args.clash_radius, args.rotamer_budget)
        packed[ri] = atoms
        if model.big:
            packed_ca.append(CA)
            packed_keys.append(ri)
        side = [a[1] for a in atoms if a[0] != 'CB']
        if side:
            sc_worst = max(sc_worst, env.worst(side, args.clash_radius))
    return packed, sc_worst


def build_one_segment(spec, env_tree, args, rng):
    """Grow (+ close) + MC + pack one loop or tail. Returns a result dict."""
    env = Environment(env_tree)
    is_loop = spec['kind'] == 'loop'
    tol = args.closure_tol
    has_hinge = any(True for _ in spec['hinge_lo']) or any(True for _ in spec['hinge_hi'])
    way = 'loop NeRF+CCD' if is_loop else ('forward' if spec['dir'] == 'F' else 'backward')

    def attempt_model():
        m = SegmentModel(spec, env, rng, args)
        m.grow(args.candidates, args.retries, args.backtrack)
        if is_loop:
            if m.close(m.dofs(False), args.ccd_sweeps, tol) > tol and has_hinge:
                m.close(m.dofs(True), args.ccd_sweeps, tol)
        return m

    best_bb, best_packed, n_att = None, None, 0
    for attempt in range(max(1, args.attempts)):
        n_att = attempt + 1
        m = attempt_model()
        _, clash, cerr, _, worst = m.energy(True)
        if clash <= 1e-9 and cerr <= tol:
            packed, scw = _pack_new_sidechains(m, env_tree, args)
            if best_packed is None or scw < best_packed[2]:
                best_packed = (m, packed, scw)
            if scw <= REPORT_TOL:
                break
        elif best_bb is None or (cerr > tol, clash) < (best_bb[2] > tol, best_bb[1]):
            best_bb = (m, clash, cerr, worst)

    notes = []
    if best_packed is not None:
        model, packed, sc_worst = best_packed
    else:
        model = best_bb[0]
        w0 = best_bb[3]
        worst, _ = model.mc(args.mc_steps // 2 if has_hinge else args.mc_steps, False,
                            args.mc_t_start, args.mc_t_end, args.mc_sigma)
        stage = f"MC {w0:.2f} -> {worst:.2f} A"
        if (worst > 1e-9 or model.closure_rmsd() > tol) and has_hinge:
            worst, _ = model.mc(args.mc_steps // 2, True, args.mc_t_start, args.mc_t_end, args.mc_sigma)
            stage += f", with hinge -> {worst:.2f} A"
        notes.append(stage)
        packed, sc_worst = _pack_new_sidechains(model, env_tree, args)
    how = f"{way}, {n_att} attempt(s)"
    if sc_worst > REPORT_TOL:
        # backbone leaves no room for a side chain: wiggle with a strong
        # side-chain-room term (hinge allowed) and repack
        before = sc_worst
        trial = SegmentModel(spec, env, rng, args)
        trial.tors = model.tors.copy()
        trial.rebuild()
        _, bclash, _, _, _ = model.energy(True)
        bbw, _ = trial.mc(args.mc_steps // 2, has_hinge, args.mc_t_start, args.mc_t_end, args.mc_sigma,
                          w_bulk=10 * args.w_bulk, until_clean=False)
        p2, sc2 = _pack_new_sidechains(trial, env_tree, args)
        _, tclash, _, _, _ = trial.energy(True)
        if tclash <= bclash + 1e-9 and trial.closure_rmsd() <= max(tol, model.closure_rmsd()) and sc2 < sc_worst:
            model, packed, sc_worst = trial, p2, sc2
        notes.append(f"side-chain MC {before:.2f} -> {sc_worst:.2f} A")

    E, clash, cerr, _, worst = model.energy(True)
    # ---- collect coordinates
    M = model.mobile_xyz()
    nrow = len(model.mob_rows)
    per_res = {}
    for k, row in enumerate(model.mob_rows):
        ri, n = model.ext[row]
        per_res.setdefault(ri, {})[n] = (M[k], n[0])
    for i, b in enumerate(model.br):
        per_res.setdefault(b[0], {})[b[1]] = (M[nrow + i], b[2])
    new_records, hinge_records = [], []
    for ri in range(model.m):
        r = model.res[ri]
        atoms = per_res.get(ri, {})
        if r['kind'] == 'new':
            if r['block'] >= 0 and ri not in packed:      # template residue: every atom it carries
                lst = [(n, v[0], v[1]) for n, v in atoms.items() if n != 'OXT']
            else:
                lst = [(n, atoms[n][0], atoms[n][1]) for n in ('N', 'CA', 'C', 'O') if n in atoms]
            lst += [(n, np.asarray(x, float), el) for n, x, el in packed.get(ri, [])]
            if 'OXT' in atoms:
                lst.append(('OXT', atoms['OXT'][0], 'O'))
            new_records.append((r['num'], aa3(r['aa']), lst))
        else:
            hinge_records.append((r['num'], {n: v[0] for n, v in atoms.items()}))
    new_records.sort(key=lambda x: x[0])
    base_O = per_res.get(-1, {}).get('O', (None,))[0]
    moved = [x for _, _, lst in new_records for _, x, _ in lst] + \
            [x for _, d in hinge_records for x in d.values()] + ([base_O] if base_O is not None else [])
    dt, _ = model.hinge_shift()
    hinge_shift = 0.0
    for num, d in hinge_records:
        src = [h for h in spec['hinge_lo'] + spec['hinge_hi'] if h['num'] == num][0]['atoms']
        hinge_shift = max([hinge_shift] + [float(np.linalg.norm(d[n] - src[n])) for n in d if n in src])
    if hinge_shift > 0.01:
        notes.append(f"hinge moved {hinge_shift:.2f} A (max torsion change {dt:.0f} deg)")
    if is_loop:
        notes.append(f"closure {cerr:.3f} A")
    status = 'clean' if worst <= REPORT_TOL and sc_worst <= REPORT_TOL and (not is_loop or cerr <= tol) else \
        f"worst backbone overlap {worst:.2f} A, worst side-chain overlap {sc_worst:.2f} A" + \
        (f", CLOSURE GAP {cerr:.2f} A" if is_loop and cerr > tol else '')
    line = f"  {spec['label']}: {how}; {'; '.join(notes) + '; ' if notes else ''}{status}"
    report = {'segment': spec['label'], 'backbone_worst_A': round(worst, 3), 'sidechain_residual_A': round(sc_worst, 3),
              'closure_A': round(cerr, 3), 'hinge_shift_A': round(hinge_shift, 3)}
    return {'spec_label': spec['label'], 'chain_id': spec['chain_id'], 'new': new_records, 'hinge': hinge_records,
            'base_num': spec['base']['num'], 'base_O': base_O, 'moved': np.array(moved, float).reshape(-1, 3),
            'touched': spec['touched'], 'report': report, 'line': line}
