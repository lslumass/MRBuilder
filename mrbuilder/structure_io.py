"""Reading and writing structures; chain IDs; final PDB output."""

import csv
import os
import string

from Bio.PDB import PDBIO
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from openmm import app
import gemmi


def is_polymer_residue(res):
    """Amino-acid residue of the polymer (standard or modified, e.g. MSE written
    as HETATM). Waters, ions and ligands are excluded."""
    if res.id[0] == 'W':
        return False
    if res.id[0] == ' ':
        return True
    return is_aa(res, standard=False) and 'CA' in res


def default_polymer_chain_ids(model):
    return [c.id for c in model if any(is_polymer_residue(r) for r in c)]


CHAIN_ID_POOL = list(string.ascii_uppercase + string.ascii_lowercase + string.digits)
PDB_MAX_ATOMS = 99999


def chain_ids_for(n):
    """n unique chain IDs: single characters first, then two characters."""
    ids = list(CHAIN_ID_POOL)
    ids += [a + b for a in CHAIN_ID_POOL for b in CHAIN_ID_POOL]
    if n > len(ids):
        raise ValueError(f"{n} chains is more than this script can label")
    return ids[:n]


def is_cif(path):
    return os.path.splitext(path)[1].lower() in ('.cif', '.mmcif', '.pdbx')


def read_bio(path, name='x'):
    from Bio.PDB import MMCIFParser
    parser = MMCIFParser(QUIET=True) if is_cif(path) else PDBParser(QUIET=True)
    return parser.get_structure(name, path)


def _unify_asym_ids(path):
    """label_asym_id := auth_asym_id, so every reader (OpenMM prefers the
    column with more distinct values) sees the same chain identities."""
    doc = gemmi.cif.read(path)
    block = doc.sole_block()
    t = block.find('_atom_site.', ['auth_asym_id', 'label_asym_id'])
    for row in t:
        row[1] = row[0]
    doc.write_file(path)


def write_bio(structure, path):
    from Bio.PDB import MMCIFIO
    io = MMCIFIO() if is_cif(path) else PDBIO()
    io.set_structure(structure)
    io.save(path)
    if is_cif(path):
        _unify_asym_ids(path)


def read_mm(path):
    return app.PDBxFile(path) if is_cif(path) else app.PDBFile(path)


def _chain_segids(pdb_path):
    """Segment IDs (cols 73-76) per chain, chains delimited by TER."""
    out, cur = [], None
    for line in open(pdb_path):
        if line.startswith(('ATOM', 'HETATM')) and cur is None:
            cur = line[72:76] if len(line) > 72 else '    '
        elif line.startswith('TER') and cur is not None:
            out.append(cur)
            cur = None
    if cur is not None:
        out.append(cur)
    return out


def _restore_segids(pdb_path, segids):
    if not segids or not any(x.strip() for x in segids):
        return
    lines, k = [], 0
    for line in open(pdb_path):
        if line.startswith(('ATOM', 'HETATM')) and k < len(segids):
            line = f"{line.rstrip(chr(10)):<80}"
            line = line[:72] + f"{segids[k]:<4}" + line[76:].rstrip() + '\n'
        elif line.startswith('TER'):
            k += 1
        lines.append(line)
    with open(pdb_path, 'w') as fh:
        fh.writelines(lines)


def write_mm(topology, positions, path):
    with open(path, 'w') as fh:
        (app.PDBxFile if is_cif(path) else app.PDBFile).writeFile(topology, positions, fh, keepIds=True)
    if is_cif(path):
        _unify_asym_ids(path)


def final_chain_letters(chain_ids, author_map):
    """PDB chain letter per chain (file order): the deposited (author) chain
    ID where possible. A substitute is used when the author ID is longer than
    one character or equals the previous chain's letter (e.g. every copy of a
    one-chain asymmetric unit is 'A'), so consecutive chains always differ."""
    letters, subs = [], []
    wanted = [author_map.get(c, c) for c in chain_ids]
    for k, cid in enumerate(chain_ids):
        want = wanted[k]
        prev = letters[-1] if letters else None
        if len(want) == 1 and want != prev:
            letters.append(want)
            continue
        nxt = wanted[k + 1] if k + 1 < len(chain_ids) else None
        pool = CHAIN_ID_POOL[k % len(CHAIN_ID_POOL):] + CHAIN_ID_POOL
        letters.append(next(c for c in pool if c != prev and c != nxt))
        subs.append((cid, want, letters[-1]))
    return letters, subs


def write_final_pdb(src, pdb_path, author_map, map_path=None):
    """Final PDB with the deposited chain IDs (substitutes only where a PDB
    chain column cannot hold them); every chain ends with TER; the segment-ID
    column is left empty for the MD setup (e.g. HyRes) to fill."""
    structure = read_bio(src)
    chains = list(structure[0])
    letters, subs = final_chain_letters([c.id for c in chains], author_map)
    lines, serial = [], 0
    for chain, letter in zip(chains, letters):
        last = None
        for res in chain:
            het = 'HETATM' if res.id[0] != ' ' else 'ATOM  '
            for a in res:
                serial += 1
                name = a.get_id()
                el = (a.element or name[0]).strip()
                fname = name if len(name) >= 4 or len(el) == 2 else ' ' + name
                x, y, z = a.get_coord()
                occ = a.get_occupancy()
                bf = a.get_bfactor()
                lines.append(f"{het}{serial % 100000:5d} {fname:<4}{a.get_altloc() or ' '}{res.get_resname():>3} "
                             f"{letter}{res.id[1] % 10000:4d}{res.id[2] or ' '}   {x:8.3f}{y:8.3f}{z:8.3f}"
                             f"{1.0 if occ is None else occ:6.2f}{0.0 if bf is None else bf:6.2f}          {el:>2}")
            last = res
        if last is not None:
            serial += 1
            lines.append(f"TER   {serial % 100000:5d}      {last.get_resname():>3} {letter}{last.id[1] % 10000:4d}")
    lines.append('END')
    with open(pdb_path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    if map_path:
        with open(map_path, 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(['order', 'unique_chain_id', 'author_chain_id', 'pdb_chain_id', 'substituted'])
            sub_ids = {c for c, _, _ in subs}
            for k, (chain, letter) in enumerate(zip(chains, letters)):
                w.writerow([k + 1, chain.id, author_map.get(chain.id, chain.id), letter,
                            'yes' if chain.id in sub_ids else ''])
    return subs


def find_residue(chain, bio_id):
    for r in chain:
        if r.id[1] == bio_id[1] and r.id[2] == bio_id[2] and is_polymer_residue(r):
            return r
    return None


def sort_chain_residues(chain):
    """Sequence order for output; residue numbers are never changed."""
    chain.child_list.sort(key=lambda r: (0 if is_polymer_residue(r) else 2 if r.id[0] == 'W' else 1,
                                         r.id[1], r.id[2]))
    chain.child_dict = {r.id: r for r in chain.child_list}
