"""Phase 2: missing atoms of deposited residues (PDBFixer, cropped)."""

import os
import tempfile
import time

from openmm import Vec3
from openmm import unit
from pdbfixer import PDBFixer
from scipy.spatial import cKDTree
import numpy as np
import pdbfixer

from ._log import log, warn
from .constants import AA1TO3, BOND_C_N, BOND_C_O
from .rotamers import get_template
from .structure_io import is_polymer_residue, read_bio, write_bio, write_mm


def _find_topology_residue(fixer, chain_id, bio_id):
    """(chain, index_in_chain) of the residue with the given Bio.PDB id."""
    num, icode = str(bio_id[1]), (bio_id[2] or ' ').strip()
    for chain in fixer.topology.chains():
        if chain.id != chain_id:
            continue
        for i, res in enumerate(chain.residues()):
            if res.id.strip() == num and (res.insertionCode or '').strip() == icode:
                return chain, i
    return None, None


def _positions_A(fixer):
    return np.array(fixer.positions.value_in_unit(unit.angstrom), float).reshape(-1, 3)


def _pdb_atom_line(serial, atom, resname, chain_id, resid, icode, xyz):
    name = atom.name
    el = atom.element.symbol if atom.element is not None else name[0]
    fname = name if len(name) >= 4 or len(el) == 2 else ' ' + name
    rec = 'ATOM  ' if resname in AA1TO3.values() else 'HETATM'
    return (f"{rec}{serial % 100000:5d} {fname:<4} {resname[:3]:>3} {chain_id[:1] or 'A'}"
            f"{resid[-4:]:>4}{(icode or ' ')[:1]}   {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
            f"  1.00  0.00          {el:>2}")


def _cluster_sites(sites):
    """Union-find over (center, radius) spheres that overlap."""
    parent = list(range(len(sites)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            if np.linalg.norm(sites[i][0] - sites[j][0]) < sites[i][1] + sites[j][1]:
                parent[find(i)] = find(j)
    groups = {}
    for i in range(len(sites)):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def _add_missing_cropped(fixer, seed, margin, workdir):
    """Equivalent of fixer.addMissingAtoms() for incomplete deposited residues,
    but PDBFixer only sees a cropped neighbourhood around each spatial cluster."""
    pos = _positions_A(fixer)
    chains = list(fixer.topology.chains())
    chain_res = [list(c.residues()) for c in chains]
    res_atoms = {r: [a.index for a in r.atoms()] for c in chain_res for r in c}
    sites = [(pos[res_atoms[r]].mean(axis=0), margin + 4.0, r)
             for r in set(fixer.missingAtoms) | set(fixer.missingTerminals)]
    if not sites:
        return 0
    tree = cKDTree(pos)
    atom_res = {i: r for c in chain_res for r in c for i in res_atoms[r]}
    res_pos = {r: (ci, k) for ci, c in enumerate(chain_res) for k, r in enumerate(c)}
    new_xyz = {}
    clusters = _cluster_sites([(c, rad) for c, rad, _ in sites])
    for cl in clusters:
        members = [sites[i][2] for i in cl]
        chosen = set(members)
        for i in cl:
            chosen.update(atom_res[a] for a in tree.query_ball_point(sites[i][0], sites[i][1]))
        frags = []
        for ci in range(len(chain_res)):
            ks = sorted(res_pos[r][1] for r in chosen if res_pos[r][0] == ci)
            run = []
            for k in ks:
                if run and k != run[-1] + 1:
                    frags.append((ci, run))
                    run = []
                run.append(k)
            if run:
                frags.append((ci, run))
        fd, crop_path = tempfile.mkstemp(suffix='.pdb', dir=workdir)
        os.close(fd)
        serial, lines = 0, []
        for ci, run in frags:
            for k in run:
                r = chain_res[ci][k]
                for a in r.atoms():
                    serial += 1
                    lines.append(_pdb_atom_line(serial, a, r.name, chains[ci].id, r.id, r.insertionCode, pos[a.index]))
            lines.append('TER')
        lines.append('END')
        with open(crop_path, 'w') as fh:
            fh.write('\n'.join(lines) + '\n')
        try:
            crop = PDBFixer(filename=crop_path)
        finally:
            os.remove(crop_path)
        crop_chains = list(crop.topology.chains())
        if len(crop_chains) != len(frags) or any(
                len(list(cc.residues())) != len(run) for cc, (_, run) in zip(crop_chains, frags)):
            raise RuntimeError("crop topology does not match the fragments written")
        crop_res = [list(cc.residues()) for cc in crop_chains]
        to_crop = {chain_res[ci][k]: crop_res[f][j] for f, (ci, run) in enumerate(frags) for j, k in enumerate(run)}
        crop.missingResidues = {}
        crop.findMissingAtoms()
        want = {to_crop[p] for p in members if p in fixer.missingAtoms}
        crop.missingAtoms = {r: v for r, v in crop.missingAtoms.items() if r in want}
        crop.missingTerminals = {to_crop[p]: list(fixer.missingTerminals[p]) for p in members
                                 if p in fixer.missingTerminals}
        crop.addMissingAtoms(seed=seed)
        cpos = _positions_A(crop)
        frag_chain = [ci for ci, _ in frags]
        for f, cc in enumerate(crop.topology.chains()):
            for r in cc.residues():
                for a in r.atoms():
                    new_xyz[(frag_chain[f], r.id.strip(), (r.insertionCode or '').strip(), a.name)] = cpos[a.index]

    new_top, new_pos, new_atoms, _ = fixer._addAtomsToTopology(False, False)
    positions = list(new_pos.value_in_unit(unit.nanometer))
    missing = 0
    for atom in new_atoms:
        key = (atom.residue.chain.index, atom.residue.id.strip(), (atom.residue.insertionCode or '').strip(), atom.name)
        if key not in new_xyz:
            missing += 1
            continue
        x = new_xyz[key]
        positions[atom.index] = Vec3(float(x[0]) / 10, float(x[1]) / 10, float(x[2]) / 10)
    if missing:
        raise RuntimeError(f"{missing} new atom(s) were not produced by the cropped runs")
    fixer.topology, fixer.positions = new_top, unit.Quantity(positions, unit.nanometer)
    return len(clusters)


def needs_completion(structure):
    """Quick template check: does any deposited residue miss heavy atoms, or
    is there a nonstandard residue PDBFixer would replace? (Skips PDBFixer,
    which is slow to load/write for multi-million-atom assemblies.)"""
    from pdbfixer.pdbfixer import substitutions
    tdir = os.path.join(os.path.dirname(pdbfixer.__file__), 'templates')
    known = {os.path.splitext(f)[0] for f in os.listdir(tdir)}
    optional = {'OXT', 'P', 'OP1', 'OP2', 'OP3'}      # termini / 5' phosphate
    need = {}
    for res in structure.get_residues():
        name = res.get_resname().strip()
        if name in substitutions:
            return True
        if name not in known or res.id[0] == 'W' or name == 'HOH':
            continue
        if name not in need:
            need[name] = set(get_template(name).coords) - optional
        have = {a.get_id() for a in res}
        if need[name] - have:
            return True
    return False


def complete_missing_atoms(pdb_in, segments_by_chain, out_path, seed=0, crop=True, margin=10.0):
    """PDBFixer only fills missing heavy atoms of DEPOSITED residues (and swaps
    nonstandard residues such as MSE -> MET). Loops and tails are built in
    Phase 3. Returns the set of residues whose backbone O PDBFixer created."""
    log("\n[Phase 2] PDBFixer: completing missing atoms of deposited residues")
    t0 = time.time()
    fixer = PDBFixer(filename=pdb_in)
    fixer.findNonstandardResidues()
    se_xyz = {}   # MSE -> MET: keep the deposited Se position for the new SD
    if fixer.nonstandardResidues:
        log(f"  replacing {len(fixer.nonstandardResidues)} nonstandard residue(s) "
            f"({', '.join(sorted({r.name for r, _ in fixer.nonstandardResidues}))})")
        pos0 = fixer.positions.value_in_unit(unit.nanometer)
        for r, _ in fixer.nonstandardResidues:
            if r.name == 'MSE':
                for a in r.atoms():
                    if a.name == 'SE':
                        se_xyz[(r.chain.index, r.id.strip(), (r.insertionCode or '').strip())] = pos0[a.index]
        fixer.replaceNonstandardResidues()

    # residues that will get a new neighbour in Phase 3 are not chain termini
    no_oxt = set()
    for cid, segs in segments_by_chain.items():
        for sg in segs:
            if sg.prev_id is not None:
                chain, idx = _find_topology_residue(fixer, cid, sg.prev_id)
                if chain is not None:
                    no_oxt.add((chain.index, idx))
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    for res in list(fixer.missingTerminals):
        if (res.chain.index, list(res.chain.residues()).index(res)) in no_oxt:
            fixer.missingTerminals[res] = [t for t in fixer.missingTerminals[res] if t != 'OXT']
            if not fixer.missingTerminals[res]:
                del fixer.missingTerminals[res]
    added_O = {(r.chain.id, r.id.strip()) for r, missing in fixer.missingAtoms.items()
               if any(a.name == 'O' for a in missing)}
    n_atoms = sum(len(v) for v in fixer.missingAtoms.values())
    if fixer.missingAtoms or fixer.missingTerminals:
        log(f"  completing {n_atoms} missing heavy atom(s) in {len(fixer.missingAtoms)} residue(s)")
        done = False
        if crop:
            try:
                n_cl = _add_missing_cropped(fixer, seed, margin, os.path.dirname(os.path.abspath(out_path)))
                log(f"  PDBFixer ran on {n_cl} cropped cluster(s)")
                done = True
            except Exception as e:  # never lose a run to the optimisation
                warn(f"  cropped PDBFixer failed ({e}); falling back to the full structure")
        if not done:
            fixer.addMissingAtoms(seed=seed)
    else:
        log("  no missing atoms in deposited residues")

    if se_xyz:
        positions = list(fixer.positions.value_in_unit(unit.nanometer))
        for r in fixer.topology.residues():
            key = (r.chain.index, r.id.strip(), (r.insertionCode or '').strip())
            if r.name == 'MET' and key in se_xyz:
                for a in r.atoms():
                    if a.name == 'SD':
                        positions[a.index] = se_xyz[key]
        fixer.positions = unit.Quantity(positions, unit.nanometer)

    write_mm(fixer.topology, fixer.positions, out_path)
    log(f"  done in {time.time() - t0:.1f} s")
    return added_O


def ideal_carbonyl_O(CA, C, N_next):
    """Backbone O in the peptide plane, pointing away from CA(i) and N(i+1)."""
    CA, C, N_next = (np.asarray(x, float) for x in (CA, C, N_next))
    u = (C - CA) / np.linalg.norm(C - CA) + (C - N_next) / np.linalg.norm(C - N_next)
    return C + BOND_C_O * u / np.linalg.norm(u)


def repair_backbone_oxygens(pdb_path, added_O):
    """PDBFixer places a missing carbonyl O by a single-residue template fit and
    a very soft minimisation, which can leave it on the wrong side of the
    peptide bond. Rebuild each such O exactly in the peptide plane. An O whose
    next residue is still missing is removed: Phase 3 places it together with
    the new peptide bond."""
    if not added_O:
        return 0, 0
    structure = read_bio(pdb_path)
    fixed = dropped = 0
    for chain in structure[0]:
        poly = [r for r in chain if is_polymer_residue(r)]
        for k, r in enumerate(poly):
            if (chain.id, str(r.id[1])) not in added_O or 'O' not in r or not all(a in r for a in ('CA', 'C')):
                continue
            nx = poly[k + 1] if k + 1 < len(poly) else None
            if nx is not None and 'N' in nx and (r['C'] - nx['N']) < 2.0:
                r['O'].set_coord(ideal_carbonyl_O(r['CA'].coord, r['C'].coord, nx['N'].coord).astype('f'))
                fixed += 1
            else:
                r.detach_child('O')
                dropped += 1
    write_bio(structure, pdb_path)
    return fixed, dropped


def report_loop_closure(structure, loops):
    """Peptide C-N distances across each built loop (ideal 1.33 A)."""
    bad = 0
    for seg in loops:
        chain = structure[0][seg.chain_id]
        polymer = [r for r in chain if is_polymer_residue(r)]
        nums = [(r.id[1], r.id[2]) for r in polymer]
        try:
            i0 = nums.index((seg.prev_id[1], seg.prev_id[2]))
            i1 = nums.index((seg.next_id[1], seg.next_id[2]))
        except ValueError:
            continue
        worst = 0.0
        for a, b in zip(polymer[i0:i1], polymer[i0 + 1:i1 + 1]):
            if 'C' in a and 'N' in b:
                worst = max(worst, abs((a['C'] - b['N']) - BOND_C_N))
        if worst > 0.15:
            bad += 1
            warn(f"  WARNING: loop {seg.label()}: peptide bond off ideal by {worst:.2f} A")
    return bad
