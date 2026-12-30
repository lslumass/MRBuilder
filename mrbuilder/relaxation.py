"""Phase 4: soft-core, geometry-preserving clash relaxation."""

import math
import time

from openmm import app
from openmm import unit
from pdbfixer import PDBFixer
from scipy.spatial import cKDTree
import numpy as np

from ._log import log, warn
from .complete import ideal_carbonyl_O
from .constants import AA1TO3
from .geometry import dihedral_deg, wrap_deg
from .rotamers import get_template
from .structure_io import _chain_segids, _restore_segids, is_cif, read_mm, write_mm


def _bond_graph(topology, pos_nm):
    """Covalent graph: OpenMM template/CONECT bonds + distance bonds inside
    residues without templates (ligands, modified residues)."""
    n = topology.getNumAtoms()
    adj = [set() for _ in range(n)]
    for a, b in topology.bonds():
        adj[a.index].add(b.index)
        adj[b.index].add(a.index)
    big = {'S', 'P', 'Se', 'Br', 'I', 'Cl'}
    for res in topology.residues():
        atoms = list(res.atoms())
        if len(atoms) < 2 or any(adj[a.index] for a in atoms):
            continue
        for i, a in enumerate(atoms):
            for b in atoms[i + 1:]:
                cut = 0.23 if ({getattr(a.element, 'symbol', ''), getattr(b.element, 'symbol', '')} & big) else 0.195
                if np.linalg.norm(pos_nm[a.index] - pos_nm[b.index]) < cut:
                    adj[a.index].add(b.index)
                    adj[b.index].add(a.index)
    return adj


def _within_three_bonds(adj):
    """Set of (i, j), i < j, separated by 1, 2 or 3 bonds."""
    pairs = set()
    for i in range(len(adj)):
        seen, frontier = {i}, {i}
        for _ in range(3):
            nxt = set()
            for u in frontier:
                nxt |= adj[u] - seen
            seen |= nxt
            frontier = nxt
        pairs.update((i, j) for j in seen if j > i)
    return pairs


METALS = {'Li', 'Na', 'K', 'Rb', 'Cs', 'Mg', 'Ca', 'Sr', 'Ba', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', 'Cd', 'Hg'}


def _close_contacts(pos_nm, excluded, cutoff_nm, subset=None, metal=None):
    tree = cKDTree(pos_nm)
    pairs = tree.query_pairs(cutoff_nm, output_type='ndarray')
    out = []
    for i, j in pairs:
        i, j = int(min(i, j)), int(max(i, j))
        if (i, j) in excluded or (metal is not None and (metal[i] or metal[j])):
            continue
        if subset is not None and i not in subset and j not in subset:
            continue
        out.append((i, j, float(np.linalg.norm(pos_nm[i] - pos_nm[j]))))
    return sorted(out, key=lambda x: x[2])


def _soft_forcefield_system(topology):
    """Bonded terms with ideal parameters from PDBFixer's heavy-atom soft force
    field (standard protein / nucleic residues; templates are generated for
    anything else). Returns an OpenMM System or None if unavailable."""
    import openmm as mm
    ff = PDBFixer._createForceField(None, topology, False)   # private PDBFixer helper
    system = ff.createSystem(topology)
    for i in reversed(range(system.getNumForces())):
        f = system.getForce(i)
        if isinstance(f, (mm.CustomNonbondedForce, mm.NonbondedForce, mm.CMMotionRemover, mm.PeriodicTorsionForce)):
            system.removeForce(i)
        # soft.xml is deliberately floppy (bonds k=1e4, angles k=10): keep its
        # ideal lengths/angles but give them realistic stiffness
        elif isinstance(f, mm.HarmonicBondForce):
            for b in range(f.getNumBonds()):
                a1, a2, r0, _ = f.getBondParameters(b)
                f.setBondParameters(b, a1, a2, r0, 2.0e5)
        elif isinstance(f, mm.HarmonicAngleForce):
            for b in range(f.getNumAngles()):
                a1, a2, a3, t0, _ = f.getAngleParameters(b)
                f.setAngleParameters(b, a1, a2, a3, t0, 400.0)
    return system


_CENTERS = {}


def _template_centers(resname):
    """{centre atom: ((n1, n2, n3), ideal improper (deg), planar?)} for every
    atom with >= 3 heavy neighbours in the ideal template of a standard residue."""
    if resname not in _CENTERS:
        out = {}
        if resname in AA1TO3.values():
            tpl = get_template(resname)
            for c, nbs in tpl.adj.items():
                if len(nbs) >= 3:
                    q = tuple(sorted(nbs))[:3]
                    t = dihedral_deg(tpl.coords[q[0]], tpl.coords[q[1]], tpl.coords[c], tpl.coords[q[2]])
                    planar = abs(t) > 160 or abs(t) < 20
                    out[c] = (q, (0.0 if abs(t) < 90 else 180.0) if planar else t, planar)
        _CENTERS[resname] = out
    return _CENTERS[resname]


MAX_GROUP_PAIRS = 2.0e9     # mobile atoms x atoms of the relaxed region handled by one force


def relax_clashes(pdb_in, pdb_out, built=frozenset(), scope='local', sigma=2.7, detect=2.5,
                  k_pos=1000.0, shell=1, max_iter=20000):
    """Remove close contacts with a soft-core minimisation that keeps covalent
    geometry. Heavy atoms only (hydrogens are removed).

    Energy::

      * bonds, angles, torsions with IDEAL parameters from PDBFixer's soft force
        field for standard protein/DNA/RNA residues (this also repairs
        distorted geometry, e.g. at a strained loop junction); bonds and angles
        of anything without a template are held at their current values,
      * impropers at every atom with >= 3 heavy neighbours (planar centres are
        kept planar, chiral centres keep their handedness), trans/cis peptide
        omega kept,
      * soft repulsion k (sigma - r)^2 between atoms more than 3 bonds apart --
        finite even for fully overlapping atoms, so it cannot produce NaN.

    Which atoms move (`scope`)::

      built : only residues built by this script.
      local : only residues in a contact < `detect` A (plus `shell` sequence
              neighbours) move: built ones freely, deposited ones under a
              positional restraint (k_pos, kJ/mol/nm^2); everything else fixed.
      all   : every deposited atom moves under the positional restraint.

    `built` is a set of (chain_id, residue_number_string)."""
    import openmm as mm
    log(f"\n[Phase 4] Relaxing close contacts (scope: {scope}, soft radius {sigma:.2f} A)")
    t0 = time.time()
    pdb = read_mm(pdb_in)
    modeller = app.Modeller(pdb.topology, pdb.positions)
    hyd = [a for a in modeller.topology.atoms() if a.element is not None and a.element.symbol in ('H', 'D')]
    if hyd:
        warn(f"  removing {len(hyd)} hydrogen(s) before relaxation (they would not follow their heavy atoms)")
        modeller.delete(hyd)
    top = modeller.topology
    pos = np.array(modeller.positions.value_in_unit(unit.nanometer), float)
    atoms = list(top.atoms())
    n = len(atoms)

    adj = _bond_graph(top, pos)
    excl = _within_three_bonds(adj)
    # a backbone O far from the peptide plane is a model error (e.g. a PDBFixer
    # placement): its O...N(i+1) pair is bonded-excluded, so no contact would
    # ever flag it. Put it back in the plane first.
    n_snap = 0
    for c in atoms:
        if c.name != 'C':
            continue
        own = {a.name: a.index for a in c.residue.atoms()}
        nxt = [j for j in adj[c.index] if atoms[j].name == 'N' and atoms[j].residue is not c.residue]
        if 'CA' in own and 'O' in own and nxt:
            ideal = ideal_carbonyl_O(pos[own['CA']] * 10, pos[c.index] * 10, pos[nxt[0]] * 10) / 10
            if np.linalg.norm(pos[own['O']] - ideal) > 0.1:
                pos[own['O']] = ideal
                n_snap += 1
    if n_snap:
        log(f"  moved {n_snap} misplaced backbone O (> 1 A off the peptide plane) back into place")
    sig, det = sigma / 10.0, detect / 10.0
    # metal ions coordinate at 2.0-2.4 A: never treated as clashes
    metal = np.array([a.element is not None and a.element.symbol in METALS for a in atoms])
    for x, y in top.bonds():   # OpenMM links any two Cys SG < 3 A: say so when a built Cys is involved
        if x.name == 'SG' and y.name == 'SG' and x.residue is not y.residue and \
                ((x.residue.chain.id, x.residue.id.strip()) in built or (y.residue.chain.id, y.residue.id.strip()) in built):
            log(f"  note: built residue in disulfide {x.residue.chain.id}:CYS{x.residue.id.strip()}-"
                f"{y.residue.chain.id}:CYS{y.residue.id.strip()} (SG-SG < 3 A); check it is intended")
    before = _close_contacts(pos, excl, det, metal=metal)

    res_key = [(a.residue.chain.id, a.residue.id.strip()) for a in atoms]
    is_built = np.array([k in built for k in res_key])
    free = is_built.copy() if scope in ('built', 'all') else np.zeros(n, bool)
    restrained = np.zeros(n, bool)
    if scope == 'all':
        restrained = ~is_built
    elif scope == 'local':
        chain_res = {c.index: list(c.residues()) for c in top.chains()}
        res_index = {r: k for c in chain_res.values() for k, r in enumerate(c)}
        hot = set()
        for i, j, _ in before:
            for k in (i, j):
                r = atoms[k].residue
                lst = chain_res[r.chain.index]
                idx = res_index[r]
                hot.update(lst[max(0, idx - shell): idx + shell + 1])
        in_hot = np.array([a.residue in hot for a in atoms])
        free = in_hot & is_built              # built residues near a clash move freely
        restrained = in_hot & ~is_built       # deposited ones move under restraint
    mobile = free | restrained
    log(f"  {len(before)} contact(s) < {detect:.1f} A; mobile atoms: {int(free.sum())} built + "
        f"{int(restrained.sum())} restrained deposited; {int((~mobile).sum())} fixed")
    if not mobile.any():
        write_mm(top, modeller.positions, pdb_out)
        if not is_cif(pdb_in) and not is_cif(pdb_out):
            _restore_segids(pdb_out, _chain_segids(pdb_in))
        log("  nothing to relax")
        return {'before': len(before), 'after': len(before)}

    # break exact overlaps (a zero distance has no direction)
    rng = np.random.default_rng(0)
    for i, j, d in before:
        if d < 1e-3:
            k = j if mobile[j] else i
            if mobile[k]:
                pos[k] += rng.normal(0, 0.005, 3)

    # Only atoms near the mobile ones matter: build the system on that subset.
    tree = cKDTree(pos)
    near = set(np.nonzero(mobile)[0].tolist())
    for lst in tree.query_ball_point(pos[mobile], sig + 0.35):   # reach + how far atoms may move
        near.update(lst)
    keep_res = {atoms[i].residue for i in near}           # whole residues for templates
    sub_atoms = [a for a in atoms if a.residue in keep_res]
    sub = app.Modeller(top, unit.Quantity([mm.Vec3(*map(float, p)) for p in pos], unit.nanometer))
    sub.delete([a for a in atoms if a.residue not in keep_res])
    stop = sub.topology
    g2s = {a.index: k for k, a in enumerate(sub_atoms)}  # Modeller keeps atom order
    s2g = np.array([a.index for a in sub_atoms])
    m = len(s2g)
    spos = pos[s2g]
    smob = mobile[s2g]
    sadj = [set(g2s[j] for j in adj[i] if j in g2s) for i in s2g]
    sexcl = {(g2s[i], g2s[j]) if g2s[i] < g2s[j] else (g2s[j], g2s[i])
             for i, j in excl if i in g2s and j in g2s}

    ideal = True
    try:
        system = _soft_forcefield_system(stop)
    except Exception as e:
        warn(f"  ideal-geometry force field unavailable ({e}); holding current geometry instead")
        system, ideal = mm.System(), False
        for _ in range(m):
            system.addParticle(12.0)
    for k in range(m):
        system.setParticleMass(k, system.getParticleMass(k) if smob[k] else 0.0)
        if smob[k] and system.getParticleMass(k).value_in_unit(unit.dalton) == 0:
            system.setParticleMass(k, 12.0)
    touches = lambda *ix: any(smob[i] for i in ix)

    covered_b, covered_a = set(), set()
    for f in system.getForces():
        if isinstance(f, mm.HarmonicBondForce):
            for b in range(f.getNumBonds()):
                i, j, _, _ = f.getBondParameters(b)
                covered_b.add((min(i, j), max(i, j)))
        elif isinstance(f, mm.HarmonicAngleForce):
            for b in range(f.getNumAngles()):
                i, j, k, _, _ = f.getAngleParameters(b)
                covered_a.add((min(i, k), j, max(i, k)))
    bonds, angles = mm.HarmonicBondForce(), mm.HarmonicAngleForce()
    for i in range(m):
        for j in sadj[i]:
            if i < j and touches(i, j) and (i, j) not in covered_b:
                bonds.addBond(i, j, float(np.linalg.norm(spos[i] - spos[j])), 2.0e5)
        nb = sorted(sadj[i])
        for x in range(len(nb)):
            for y in range(x + 1, len(nb)):
                a, c = nb[x], nb[y]
                if touches(a, i, c) and (a, i, c) not in covered_a:
                    v1, v2 = spos[a] - spos[i], spos[c] - spos[i]
                    th = math.acos(max(-1.0, min(1.0, v1.dot(v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))))
                    angles.addAngle(a, i, c, th, 400.0)
    system.addForce(bonds)
    system.addForce(angles)

    tors = mm.CustomTorsionForce("0.5*kt*d^2; d = dt - 6.283185307*floor((dt + 3.141592654)/6.283185307); dt = theta - t0")
    tors.addPerTorsionParameter('t0')
    tors.addPerTorsionParameter('kt')
    satoms = list(stop.atoms())

    def add_tors(a, b, c, d, target, k):
        if touches(a, b, c, d):
            tors.addTorsion(a, b, c, d, [math.radians(target), k])
    inverted = []
    for i in range(m):
        nb = sorted(sadj[i])
        if len(nb) < 3:
            continue
        a = satoms[i]
        tpl = _template_centers(a.residue.name)
        nbn = {satoms[x].name: x for x in nb}
        if a.name in tpl and all(q in nbn for q in tpl[a.name][0]):
            # standard residue: handedness / planarity from the ideal template
            (q1, q2, q3), target, planar = tpl[a.name]
            quad = (nbn[q1], nbn[q2], i, nbn[q3])
            t = dihedral_deg(*(spos[x] for x in quad))
            if not planar and abs(wrap_deg(t - target)) > 90:
                # inverted centre in the INPUT: a minimiser cannot carry an
                # inversion through, and forcing it jams everything else. Keep
                # the handedness, report it.
                target = -target
                if smob[i]:
                    inverted.append(f"{a.residue.chain.id}:{a.residue.name}{a.residue.id.strip()}.{a.name}")
            add_tors(*quad, target, 1000.0 if planar else 20000.0)
            continue
        t = dihedral_deg(spos[nb[0]], spos[nb[1]], spos[i], spos[nb[2]])
        if abs(t) > 160 or abs(t) < 20:          # other planar centre: keep it planar
            add_tors(nb[0], nb[1], i, nb[2], 0.0 if abs(t) < 90 else 180.0, 1000.0)
        else:                                    # other chiral centre: keep its handedness
            add_tors(nb[0], nb[1], i, nb[2], t, 20000.0)

    sbuilt = is_built[s2g]
    n_cis = 0
    for r in stop.residues():                           # peptide omega: trans (or cis) exactly
        names = {a.name: a.index for a in r.atoms()}
        if 'C' in names and 'CA' in names:
            for nbr in sadj[names['C']]:
                if satoms[nbr].name == 'N' and satoms[nbr].residue is not r:
                    other = {a.name: a.index for a in satoms[nbr].residue.atoms()}
                    if 'CA' in other:
                        w = dihedral_deg(spos[names['CA']], spos[names['C']], spos[nbr], spos[other['CA']])
                        target = 0.0 if abs(w) < 90 else 180.0
                        if target == 0.0 and (sbuilt[names['CA']] or sbuilt[other['CA']]):
                            target = 180.0              # built peptide bonds should be trans
                            n_cis += bool(smob[names['CA']] or smob[other['CA']])
                        add_tors(names['CA'], names['C'], nbr, other['CA'], target, 1000.0)
    system.addForce(tors)

    smetal = metal[s2g]
    mob_idx = [int(i) for i in np.nonzero(smob)[0]]
    fix_idx = [int(i) for i in np.nonzero(~smob)[0]]
    # OpenMM tabulates an interaction group by blocks of set 1 x set 2 and fails
    # when that table gets very large (tens of thousands of mobile atoms), so the
    # mobile atoms are then split over several forces. Each pair is counted once:
    # a part interacts with the fixed atoms, itself and the parts after it.
    n_part = max(1, int(np.ceil(len(mob_idx) * m / MAX_GROUP_PAIRS)))
    size = int(np.ceil(len(mob_idx) / n_part))
    for part in range(n_part):
        rep = mm.CustomNonbondedForce("on1*on2*krep*(sig - r)^2*step(sig - r)")
        rep.addGlobalParameter('krep', 1.0e4)
        rep.addGlobalParameter('sig', sig)
        rep.addPerParticleParameter('on')
        rep.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
        rep.setCutoffDistance(sig)
        for k in range(m):
            rep.addParticle([0.0 if smetal[k] else 1.0])
        for i, j in sexcl:
            rep.addExclusion(i, j)
        if n_part == 1:
            rep.addInteractionGroup(mob_idx, list(range(m)))
        else:
            rep.addInteractionGroup(mob_idx[part * size:(part + 1) * size], fix_idx + mob_idx[part * size:])
        system.addForce(rep)
    if n_part > 1:
        log(f"  large system: repulsion split over {n_part} forces")

    srest = restrained[s2g]
    if srest.any():
        posr = mm.CustomExternalForce("0.5*kpos*((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
        posr.addGlobalParameter('kpos', k_pos)
        for p in ('x0', 'y0', 'z0'):
            posr.addPerParticleParameter(p)
        for i in np.nonzero(srest)[0]:
            posr.addParticle(int(i), [float(v) for v in spos[i]])
        system.addForce(posr)

    ctx = mm.Context(system, mm.VerletIntegrator(0.001))
    ctx.setPositions([mm.Vec3(*map(float, p)) for p in spos])
    e0 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    mm.LocalEnergyMinimizer.minimize(ctx, 10.0, max_iter)
    st = ctx.getState(getPositions=True, getEnergy=True)
    e1 = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    snew = np.array(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer), float)
    if not np.isfinite(snew).all():
        raise RuntimeError("relaxation produced non-finite coordinates")
    newpos = pos.copy()
    newpos[s2g[smob]] = snew[smob]

    after = _close_contacts(newpos, excl, det, metal=metal)
    shift = np.linalg.norm(newpos - pos, axis=1) * 10
    write_mm(top, unit.Quantity([mm.Vec3(*map(float, p)) for p in newpos], unit.nanometer), pdb_out)
    if not is_cif(pdb_in) and not is_cif(pdb_out):
        _restore_segids(pdb_out, _chain_segids(pdb_in))

    def fmt(c):
        i, j, d = c
        a, b = atoms[i], atoms[j]
        return (f"{a.residue.chain.id}:{a.residue.name}{a.residue.id.strip()}.{a.name} - "
                f"{b.residue.chain.id}:{b.residue.name}{b.residue.id.strip()}.{b.name} {d * 10:.2f} A")
    log(f"  {'ideal' if ideal else 'current'} covalent geometry; {m} of {n} atoms in the relaxed region"
        f""
        f"{f'; {n_cis} built cis peptide(s) restrained to trans' if n_cis else ''}")
    if inverted:
        warn(f"  WARNING: {len(inverted)} inverted chiral centre(s) in the input were kept as they are "
             f"(minimisation cannot invert them; rebuild those residues): {', '.join(inverted[:12])}"
             f"{' ...' if len(inverted) > 12 else ''}")
    log(f"  energy {e0:.4g} -> {e1:.4g} kJ/mol in {time.time() - t0:.1f} s")
    log(f"  contacts < {detect:.1f} A: {len(before)} -> {len(after)}"
        f"{'  (closest before: ' + fmt(before[0]) + ')' if before else ''}")
    for c in after[:5]:
        log(f"    remaining: {fmt(c)}")
    if restrained.any():
        log(f"  deposited atoms moved: max {shift[restrained].max():.2f} A, "
            f"RMS {math.sqrt((shift[restrained] ** 2).mean()):.2f} A")
    if free.any():
        log(f"  built atoms moved: max {shift[free].max():.2f} A")
    return {'before': len(before), 'after': len(after)}
