"""Small test systems made from barnase (chain A) and barstar (chain D) of PDB 1BRS."""
import json
import os

import gemmi
import numpy as np

DATA = os.path.join(os.path.dirname(__file__), 'data', 'barnase_barstar.pdb')
ONE = lambda r: gemmi.find_tabulated_residue(r.name).one_letter_code.upper()


def domain(chain):
    """[(one-letter, resname, {atom: xyz})] of a fixture chain."""
    st = gemmi.read_structure(DATA)
    ch = next(c for c in st[0] if c.name == chain)
    return [(ONE(r), r.name, {a.name: np.array(a.pos.tolist()) for a in r}) for r in ch]


def linker(n):
    return [('GS'[k % 2], None, None) for k in range(n)]


def moved(residues, angles=(40, 70, 110), shift=(35.0, -20.0, 15.0)):
    """The same residues rigidly rotated and translated."""
    R = np.eye(3)
    for ax, a in enumerate(np.radians(angles)):
        i, j = [(1, 2), (0, 2), (0, 1)][ax]
        r = np.eye(3)
        r[i, i] = r[j, j] = np.cos(a)
        r[i, j], r[j, i] = -np.sin(a), np.sin(a)
        R = r @ R
    return [(o, n, None if at is None else {k: R @ x + np.array(shift) for k, x in at.items()})
            for o, n, at in residues]


def pdb_line(k, name, resname, chain, num, x, b=20.0):
    return (f"ATOM  {k:5d}  {name:<3} {resname} {chain}{num:4d}    {x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}"
            f"{1.0:6.2f}{b:6.2f}          {name[0]:>2}\n")


def write_input(folder, residues, missing, chain='A', sequence=None):
    """PDB with the residues whose 1-based number is not in `missing`, and the .ali."""
    pdb, ali = os.path.join(folder, 'in.pdb'), os.path.join(folder, 'in.ali')
    k, tmpl = 0, ''
    with open(pdb, 'w') as fh:
        for num, (one, resname, atoms) in enumerate(residues, 1):
            if num in missing or atoms is None:
                tmpl += '-'
                continue
            tmpl += one
            for name, x in atoms.items():
                k += 1
                fh.write(pdb_line(k, name, resname, chain, num, x))
        fh.write('TER\nEND\n')
    seq = sequence or ''.join(r[0] for r in residues)
    with open(ali, 'w') as fh:
        fh.write(f">P1;t\nstructureX:t::::::::\n{tmpl}*\n\n>P1;s\nsequence:s::::::::\n{seq}*\n")
    return pdb, ali


def write_model(folder, residues, groups, name='model'):
    """A predicted model: residues in a rigid group get pLDDT 90 and low PAE to
    each other; everything else pLDDT 30. Residues without coordinates get a
    dummy backbone far away (a low-confidence linker)."""
    os.makedirs(folder, exist_ok=True)
    n = len(residues)
    grp = np.full(n, -1)
    for g, (a, b) in enumerate(groups):
        grp[a - 1:b] = g
    path, k = os.path.join(folder, name + '.pdb'), 0
    three = {'G': 'GLY', 'S': 'SER'}
    with open(path, 'w') as fh:
        for num, (one, resname, atoms) in enumerate(residues, 1):
            if atoms is None:
                c = np.array([300.0 + 3 * num, 300.0, 300.0])
                resname, atoms = three[one], {'N': c, 'CA': c + [1.4, 0, 0], 'C': c + [2, 1.4, 0], 'O': c + [2, 2.6, 0]}
            for nm, x in atoms.items():
                k += 1
                fh.write(pdb_line(k, nm, resname, 'A', num, x, 90.0 if grp[num - 1] >= 0 else 30.0))
        fh.write('TER\nEND\n')
    pae = np.where((grp[:, None] == grp[None]) & (grp[:, None] >= 0), 2.0, 28.0)
    with open(os.path.join(folder, name + '_pae.json'), 'w') as fh:
        json.dump([{'predicted_aligned_error': pae.tolist()}], fh)
    return path


def read_built(path):
    """{residue number: (resname, {atom: xyz})} of a one-chain result."""
    st = gemmi.read_structure(path)
    return {r.seqid.num: (r.name, {a.name: np.array(a.pos.tolist()) for a in r}) for r in st[0][0]}


def rmsd_after_fit(P, Q):
    from mrbuilder.geometry import _kabsch
    return _kabsch(np.asarray(P, float), np.asarray(Q, float))[2]
