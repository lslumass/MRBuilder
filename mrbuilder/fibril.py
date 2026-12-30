"""Amyloid fibrils: a long core by an exact helical screw, then the missing residues.

    from mrbuilder import build_fibril
    result = build_fibril("6CU7", layers=40, jobs=16)

One deposited layer (one chain per protofilament) is repeated `layers` times with
exactly the target twist and rise about the helical axis, so every layer is
identical and the fibril has the twist of the map, not of two neighbouring
deposited chains. The residues the deposit does not resolve (the "fuzzy coat"
and internal loops) are then built around the fixed core by build().

Conventions: the helical axis is along z (the cryo-EM map frame; other frames
are rotated first). Twist is the rotation, counter-clockwise seen from +z, on
going one layer up +z: negative for a left-handed fibril.
"""

import dataclasses
import json
import os
import urllib.request
from typing import Dict, List, Optional

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from ._log import log, progress, warn
from .alignment import _ali_chains
from .assembly import download_cif
from .config import Config
from .constants import AA1TO3, _ranges
from .rotamers import get_template
from .structure_io import chain_ids_for
from .templates import _align_map

EMDB_MAP_API = "https://www.ebi.ac.uk/emdb/api/entry/map/{emd}"
UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"
LAYER_STEP = (3.0, 7.0)        # centroid distance (A) of neighbouring layers of one protofilament
LAYER_RISE = 4.8               # typical cross-beta spacing (A): used to read n-start helical parameters
Z_TILT_MAX = 12.0              # measured axis within this angle (deg) of z: the frame is the map frame
AXIS_AGREE = 1.5               # axis estimates closer than this (A) confirm each other
LAYER_RANGE = (4.3, 5.3)       # accepted rise of one layer (A)
CHECK = dict(twist=0.10, rise=0.05, core_rmsd=1.5, spacing=1.0, ca_bond=4.3)


class FibrilError(ValueError):
    """The deposit cannot be turned into a fibril without more information."""


# --------------------------------------------------------------------------
# small geometry helpers
# --------------------------------------------------------------------------
def _fit(A, B):
    """Rotation R and shift t minimising |R a + t - b| (2-D or 3-D); returns (R, t, rmsd)."""
    a0, b0 = A.mean(0), B.mean(0)
    U, _, Vt = np.linalg.svd((A - a0).T @ (B - b0))
    D = np.eye(A.shape[1])
    D[-1, -1] = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ D @ U.T
    return R, b0 - R @ a0, float(np.sqrt((((A - a0) @ R.T + b0 - B) ** 2).sum(1).mean()))


def _rotz(deg):
    t = np.radians(deg)
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


def _angle2(R):
    return float(np.degrees(np.arctan2(R[1, 0], R[0, 0])))


def screw(xyz, k, twist, rise, axis_xy):
    """xyz moved k layers along the helix: rotation k*twist about the axis, shift k*rise along z."""
    out = np.array(xyz, float)
    out[:, :2] = (out[:, :2] - axis_xy) @ _rotz(k * twist).T + axis_xy
    out[:, 2] += k * rise
    return out


def _wrap180(a):
    return (a + 180.0) % 360.0 - 180.0


# --------------------------------------------------------------------------
# reading the deposit
# --------------------------------------------------------------------------
def _letter(resname):
    """(one-letter code of the residue or of its parent, is it a standard residue)"""
    info = gemmi.find_tabulated_residue(resname)
    code = info.one_letter_code.strip()
    if not code or not info.is_amino_acid() or code.upper() not in AA1TO3:
        return 'X', False
    return code.upper(), code.isupper()


def _ca(c):
    m = c['atom'] == 'CA'
    return c['pos'][m], c['xyz'][m]


def _common_ca(a, b):
    pa, xa = _ca(a)
    pb, xb = _ca(b)
    com = np.intersect1d(pa, pb)
    return xa[np.isin(pa, com)], xb[np.isin(pb, com)], len(com)


def _observed(c):
    """Sequence positions and one-letter codes of the residues a chain holds."""
    pos, first = np.unique(c['pos'], return_index=True)
    return pos, ''.join(c['letter'][i] for i in first)


def load_deposit(path, min_core=10):
    """Protein chains of the first model, assembly operators, helical header, notes.

    Each chain: dict(name, entity, sequence (of the entity, '' if the file has
    none), pos, letter, resname, atom, elem, xyz per heavy atom, op). `pos` is the
    position in the entity sequence (the residue number when there is none)."""
    st = gemmi.read_structure(path)
    st.setup_entities()
    try:
        st.assign_label_seq_id()
    except Exception:
        pass
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    notes, chains, modified, left_out = [], [], set(), set()
    for ch in st[0]:
        poly = ch.get_polymer()
        if not len(poly):
            continue
        ent = st.get_entity_of(poly)
        if ent is not None and ent.polymer_type not in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.Unknown):
            left_out.add(f"chain {ch.name} ({str(ent.polymer_type).split('.')[-1]})")
            continue
        full = ''.join(_letter(gemmi.Entity.first_mon(m))[0] for m in ent.full_sequence) if ent is not None else ''
        rows, unknown, shift = [], 0, set()
        for r in poly:
            one, standard = _letter(r.name)
            if one == 'X':
                unknown += 1
                continue
            name = AA1TO3[one]
            keep = None
            if not standard:
                modified.add(f"{r.name}{r.seqid.num}")
                keep = set(get_template(name).coords)
            p = r.label_seq if (full and r.label_seq is not None) else r.seqid.num
            shift.add(r.seqid.num - p)
            for a in r:
                if keep is None or a.name in keep:
                    rows.append((p, one, name, a.name, a.element.name.capitalize(), a.pos.x, a.pos.y, a.pos.z,
                                 r.seqid.num))
        n_res = len({x[0] for x in rows})
        if unknown and unknown >= n_res:
            left_out.add(f"chain {ch.name} (unidentified residues)")
            continue
        if n_res < min_core:
            left_out.add(f"chain {ch.name} ({n_res} residues)")
            continue
        if sum(1 for x in rows if x[3] == 'CA') != n_res:
            left_out.add(f"chain {ch.name} (residues without CA)")
            continue
        chains.append(dict(name=ch.name, entity=ent.name if ent is not None else '', sequence=full,
                           pos=np.array([x[0] for x in rows], int), letter=[x[1] for x in rows],
                           resname=np.array([x[2] for x in rows], object), atom=np.array([x[3] for x in rows], object),
                           elem=[x[4] for x in rows], xyz=np.array([x[5:8] for x in rows], float), op='1',
                           auth=np.array([x[8] for x in rows], int),
                           shift=shift.pop() if len(shift) == 1 else None))
    if modified:
        notes.append("modified residues built as the unmodified ones: " + ', '.join(sorted(modified)))
    if left_out:
        notes.append("left out: " + ', '.join(sorted(left_out)))
    ops = []
    for asm in st.assemblies:
        for gen in asm.generators:
            for op in gen.operators:
                M, t = np.array(op.transform.mat.tolist()), np.array(op.transform.vec.tolist())
                if not any(np.allclose(M, m2, atol=1e-5) and np.allclose(t, t2, atol=1e-3) for _, m2, t2 in ops):
                    ops.append((op.name or str(len(ops) + 1), M, t))
    header, emdb = {}, None
    if path.lower().endswith(('.cif', '.mmcif', '.cif.gz')):
        block = gemmi.cif.read(path).sole_block()
        for key in ('angular_rotation_per_subunit', 'axial_rise_per_subunit', 'axial_symmetry'):
            v = block.find_value(f'_em_helical_entity.{key}') or \
                next(iter(block.find_values(f'_em_helical_entity.{key}')), None)
            if v and v not in ('?', '.'):
                header[key] = gemmi.cif.as_string(v)
        for row in block.find('_pdbx_database_related.', ['db_name', 'db_id']):
            if row[0].upper() == 'EMDB':
                emdb = gemmi.cif.as_string(row[1])
                break
        if emdb is None:
            for row in block.find('_database_2.', ['database_id', 'database_code']):
                if row[0].upper() == 'EMDB':
                    emdb = gemmi.cif.as_string(row[1])
    return chains, ops, header, emdb, notes


def map_box_centre(emdb, workdir, offline=False):
    """x, y of the centre of the map box (where helical reconstruction puts the
    axis), from the EMDB entry; None if it cannot be had."""
    cache = os.path.join(workdir, f"{emdb.lower()}_map.json")
    try:
        if os.path.exists(cache):
            with open(cache) as fh:
                m = json.load(fh)
        elif offline:
            return None
        else:
            with urllib.request.urlopen(EMDB_MAP_API.format(emd=emdb), timeout=30) as fh:
                m = json.load(fh)['map']
            with open(cache, 'w') as fh:
                json.dump(m, fh)
        out = []
        for ax, n in (('x', 'col'), ('y', 'row')):
            px = float(m['pixel_spacing'][ax]['valueOf_'])
            out.append((float(m['origin'][n]) + float(m['dimensions'][n]) / 2.0) * px)
        return np.array(out)
    except Exception as e:
        warn(f"  map box of {emdb} not available ({e})")
        return None


def read_sequence(sequence=None, uniprot=None, workdir='.', offline=False):
    """One-letter sequence from a string, a FASTA file or a UniProt accession."""
    text = None
    if sequence:
        text = open(sequence).read() if os.path.isfile(sequence) else sequence
    elif uniprot:
        cache = os.path.join(workdir, f"{uniprot}.fasta")
        if not os.path.exists(cache):
            if offline:
                raise FibrilError(f"{cache} not found (offline)")
            urllib.request.urlretrieve(UNIPROT_FASTA.format(acc=uniprot), cache)
        text = open(cache).read()
    if text is None:
        return None
    seq = ''.join(ln.strip() for ln in text.splitlines() if not ln.startswith('>')).replace(' ', '').upper()
    bad = sorted(set(seq) - set(AA1TO3))
    if not seq or bad:
        raise FibrilError(f"sequence has no residues or unknown letters: {''.join(bad)}")
    return seq


# --------------------------------------------------------------------------
# the fibril in the deposit
# --------------------------------------------------------------------------
def _number_on(chains, given):
    """Put every chain on the sequence to be built; returns {entity: sequence}.
    Without `given`, that is the entity sequence of the file; residues the
    deposit has but the sequence has not (mutations) are kept, and noted."""
    out, notes, renumbered = {}, [], set()
    for c in chains:
        pos, obs = _observed(c)
        base = given or c['sequence']
        if not base:
            raise FibrilError("the file holds no sequence (SEQRES): give the full sequence")
        if given:
            # the residue numbers of the file, where they follow the given sequence; else an alignment
            first = np.unique(c['pos'], return_index=True)[1]
            auth = c['auth'][first]
            if len(set(auth.tolist())) == len(auth) and auth.min() >= 1 and auth.max() <= len(given) and \
                    sum(given[a - 1] == o for a, o in zip(auth, obs)) >= 0.9 * len(obs):
                new = {int(p): int(a) for p, a in zip(pos, auth)}
            else:
                amap = _align_map(obs, given)
                same = sum(obs[i] == given[j] for i, j in amap.items())
                if len(amap) < len(obs) or same < 0.9 * len(obs):
                    raise FibrilError(f"chain {c['name']} does not follow the given sequence "
                                      f"({same} of {len(obs)} residues identical, {len(obs) - len(amap)} not aligned)")
                new = {int(p): amap[i] + 1 for i, p in enumerate(pos)}
                renumbered.add(c['name'])
            c['pos'] = np.array([new[int(p)] for p in c['pos']], int)
            pos = np.array([new[int(p)] for p in pos], int)
        if pos.min() < 1 or pos.max() > len(base):
            raise FibrilError(f"chain {c['name']}: residue {pos.min()}..{pos.max()} outside the sequence (1..{len(base)})")
        seq = list(out.get(c['entity'], base))
        for p, a in zip(pos, obs):
            if seq[p - 1] != a:
                notes.append(f"{base[p - 1]}{p}{a}")
                seq[p - 1] = a
        out[c['entity']] = ''.join(seq)
    return out, sorted(set(notes), key=lambda s: int(s[1:-1])), sorted(renumbered)


def _protofilaments(chains):
    """Chains stacked a layer apart with the same fold form one protofilament.
    Returns lists of chain indices, each sorted along z, the largest first."""
    n = len(chains)
    cen = np.array([_ca(c)[1].mean(0) for c in chains])
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(n):
        for j in range(i + 1, n):
            if chains[i]['entity'] != chains[j]['entity'] or not LAYER_STEP[0] < np.linalg.norm(cen[i] - cen[j]) < LAYER_STEP[1]:
                continue
            A, B, m = _common_ca(chains[i], chains[j])
            if m < min(15, 0.5 * len(_ca(chains[i])[0])):
                continue
            R, _, rms = _fit(A, B)
            if np.degrees(np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))) < 10 and rms < 2.5:
                parent[find(i)] = find(j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    pfs = [sorted(g, key=lambda i: cen[i][2]) for g in groups.values()]
    pfs.sort(key=lambda g: (-len(g), min(chains[i]['name'] for i in g)))
    return pfs, cen


def _rotation_axis(A, B):
    """Axis of the rigid motion A -> B and how well it is defined:
    (unit vector, estimated error in rad, angle in deg)."""
    R, _, rms = _fit(A, B)
    ang = np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))
    val, vec = np.linalg.eig(R)
    n = np.real(vec[:, np.argmin(np.abs(val - 1))])
    size = np.sqrt(((A - A.mean(0)) ** 2).sum(1).mean())
    return n / np.linalg.norm(n), max(rms, 0.02) / (size * 2 * np.sin(ang / 2) + 1e-12), float(np.degrees(ang))


def _axis_direction(chains, notes):
    """Unit vector along the fibril in the frame of the file (+z for a deposit in
    the map frame). Taken from a symmetry of the deposit when one fixes it to
    better than a degree: the rotation between protofilaments, or between layers
    far apart. Otherwise the stacking direction, read as z when it is near z."""
    z = np.array([0.0, 0.0, 1.0])
    cen = np.array([_ca(c)[1].mean(0) for c in chains])
    comps, seen = [], set()
    for i in range(len(chains)):
        if i in seen:
            continue
        stack, grp = [i], {i}                       # chains connected by layer steps
        while stack:
            u = stack.pop()
            for v in range(len(chains)):
                if v not in grp and chains[u]['entity'] == chains[v]['entity'] and \
                        LAYER_STEP[0] < np.linalg.norm(cen[u] - cen[v]) < LAYER_STEP[1]:
                    grp.add(v)
                    stack.append(v)
        seen |= grp
        comps.append(sorted(grp))
    cands, steps = [], []
    for g in comps:
        if len(g) < 2:
            continue
        a, b = max(((u, v) for u in g for v in g if u < v), key=lambda p: np.linalg.norm(cen[p[0]] - cen[p[1]]))
        A, B, m = _common_ca(chains[a], chains[b])
        if m < 4:
            continue
        v = (B.mean(0) - A.mean(0)) / np.linalg.norm(B.mean(0) - A.mean(0))
        steps.append(v if not steps or v @ steps[0] > 0 else -v)
        cands.append(_rotation_axis(A, B))
    for p in range(len(comps)):
        for q in range(p + 1, len(comps)):
            i = comps[p][len(comps[p]) // 2]
            if chains[i]['entity'] != chains[comps[q][0]]['entity']:
                continue
            j = min(comps[q], key=lambda k: np.linalg.norm(cen[k] - cen[i]))
            A, B, m = _common_ca(chains[i], chains[j])
            if m >= 4:
                n, err, ang = _rotation_axis(A, B)
                if ang > 60:
                    cands.append((n, err, ang))
    stack_dir = None
    if steps:
        stack_dir = np.mean(steps, axis=0)
        stack_dir = stack_dir / np.linalg.norm(stack_dir)
        stack_dir = stack_dir if stack_dir[2] >= 0 else -stack_dir
    def off_z(v):
        return float(np.degrees(np.arccos(np.clip(abs(v[2]), -1, 1))))
    # symmetry axes of the deposit that are each well defined: trusted when two
    # or more agree, because deposited chains can carry an exact symmetry that is
    # not the one of the map
    good = [n if n[2] >= 0 else -n for n, err, _ in cands if err < np.radians(1.0)]
    if len(good) >= 2 and all(np.degrees(np.arccos(np.clip(abs(a @ b), -1, 1))) < 2.0 for a in good for b in good):
        w = np.mean(good, axis=0)
        w = w / np.linalg.norm(w)
        return z if off_z(w) < 1.0 else w
    # otherwise the map frame, unless the fibril is clearly not along z
    guess = good[0] if len(good) == 1 else stack_dir
    if guess is None or off_z(guess) <= Z_TILT_MAX:
        return z
    notes.append("axis direction taken from " + ("the symmetry of the deposit" if len(good) == 1 else
                                                 "the stacking of the layers") + ": check the result")
    return guess if guess[2] >= 0 else -guess


def _to_z(w):
    """Rotation matrix that takes unit vector w onto +z."""
    z = np.array([0.0, 0.0, 1.0])
    v, c = np.cross(w, z), float(w @ z)
    if np.linalg.norm(v) < 1e-12:
        return np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K / (1 + c)


def _coordinate_screw(chains, pfs):
    """Twist and rise per layer carried by the coordinates (None, None for one layer)."""
    tw, rs = [], []
    for g in pfs:
        steps = [_common_ca(chains[i], chains[j]) for i, j in zip(g[:-1], g[1:])]
        dz = [B[:, 2].mean() - A[:, 2].mean() for A, B, _ in steps]
        if not dz:
            continue
        unit = float(np.median(dz))
        for (A, B, _), d in zip(steps, dz):
            k = max(1, int(round(d / unit)))
            tw.append(_angle2(_fit(A[:, :2], B[:, :2])[0]) / k)
            rs.append(d / k)
    if not tw:
        return None, None
    return float(np.median(tw)), float(np.median(rs))


def _header_screw(header):
    """Deposited helical parameters as (twist, rise) per layer, plus a remark.
    An n-start description (e.g. 179.4 deg and 2.4 A for a pseudo-2_1 screw) is
    multiplied out to one cross-beta layer; entries with the two values in each
    other's place are read the right way round. (None, None, '') if unusable."""
    try:
        rot, rise = float(header['angular_rotation_per_subunit']), float(header['axial_rise_per_subunit'])
    except (KeyError, ValueError):
        return None, None, ''

    def per_layer(rot, rise):
        rise = abs(rise)
        if not 0.5 <= rise <= LAYER_RANGE[1]:
            return None
        m = max(1, int(round(LAYER_RISE / rise)))
        if m > 4 or not LAYER_RANGE[0] <= m * rise <= LAYER_RANGE[1]:
            return None
        twist = rot if (m == 1 and -180.0 < rot <= 180.0) else round(float(_wrap180(m * rot)), 6)
        return float(twist), round(m * rise, 6)
    out = per_layer(rot, rise)
    if out is not None:
        return out[0], out[1], ''
    out = per_layer(rise, rot)
    if out is not None:
        return out[0], out[1], "twist and rise of the entry are in each other's place: read the other way round"
    return None, None, f"helical parameters of the entry not usable (rotation {rot}, rise {rise})"


def _choose_screw(twist, rise, header, coord, notes):
    """Twist and rise to build with, and where each comes from. The deposited
    helical parameters are those of the map; the coordinates are often not an
    exact copy of them, so they are used only when the entry has none, and for
    the hand."""
    ct, cr = coord
    ht, hr, remark = _header_screw(header)
    if remark:
        notes.append(remark)
    src_t = src_r = 'given'
    if rise is None:
        if hr is not None:
            rise, src_r = hr, 'deposited helical parameters'
        elif cr is not None:
            rise, src_r = cr, 'coordinates'
            if not LAYER_RANGE[0] <= cr <= LAYER_RANGE[1]:
                notes.append(f"rise {cr:.2f} A from the coordinates is unusual for a cross-beta fibril: check it")
        else:
            raise FibrilError("one layer and no helical parameters in the file: give the rise (A per layer)")
    if twist is None:
        if ht is not None:
            twist, src_t = ht, 'deposited helical parameters'
            if ct is not None and abs(ct) > 0.2 and abs(ht) > 0.05 and np.sign(ht) != np.sign(ct):
                twist = -ht
                notes.append("deposited twist has the opposite sign to the coordinates: hand taken from the coordinates")
            if ct is not None and abs(abs(ht) - abs(ct)) > 0.1:
                notes.append(f"the coordinates carry a twist of {ct:+.3f} deg per layer; the deposited value is used")
        elif ct is not None:
            twist, src_t = ct, 'coordinates'
            notes.append("no helical parameters in the file: twist taken from the coordinates, which are often "
                         "not exact; give the twist if you know it from the map")
        else:
            raise FibrilError("one layer and no helical parameters in the file: give the twist (deg per layer)")
    elif ct is not None and abs(ct) > 0.2 and abs(twist) > 0.2 and np.sign(ct) != np.sign(twist):
        raise FibrilError(f"twist {twist:+.3f} has the opposite hand to the coordinates ({ct:+.3f} deg per layer)")
    return float(twist), float(rise), src_t, src_r, (ht, hr)


def _axis_position(chains, pfs, cen, used_ops, twist, rise, coord_twist, given, box, notes):
    """x, y of the helical axis: every estimate the deposit allows, and the one used."""
    est = {}
    rot_ops = [(o, M, t) for o, M, t in used_ops if abs(M[1, 0]) > 1e-4 or M[0, 0] < 0]
    if rot_ops:
        _, M, t = max(rot_ops, key=lambda o: np.linalg.norm(np.eye(2) - o[1][:2, :2]))
        est['operators'] = np.linalg.solve(np.eye(2) - M[:2, :2], t[:2])
    pp = []                         # protofilaments related by a large rotation (C_n or a screw of it)
    for q in range(1, len(pfs)):
        for i in pfs[0]:
            j = min(pfs[q], key=lambda k: abs(cen[k][2] - cen[i][2]))
            A, B, m = _common_ca(chains[i], chains[j])
            if m < 4:
                continue
            R, t, rms = _fit(A[:, :2], B[:, :2])
            if abs(_angle2(R)) > 60 and rms < 2.0:
                pp.append(np.linalg.solve(np.eye(2) - R, t))
    if pp and (len(pfs) == 2 or np.linalg.norm(np.std(np.array(pp), axis=0)) < AXIS_AGREE):
        est['protofilament symmetry'] = np.median(np.array(pp), axis=0)
    cs = []                         # screw axis of the deposited coordinates, whatever the target twist
    for g in pfs:
        far = sorted(((w - u, u, w) for u in range(len(g)) for w in range(u + 1, len(g))), reverse=True)[:3]
        for sep, u, w in far:
            if sep < 2:
                continue
            A, B, m = _common_ca(chains[g[u]], chains[g[w]])
            R, t, _ = _fit(A[:, :2], B[:, :2])
            if m >= 4 and abs(_angle2(R)) > 1.0:
                cs.append(np.linalg.solve(np.eye(2) - R, t))
    if len(cs) >= 2 and np.linalg.norm(np.std(np.array(cs), axis=0)) < 3.0:
        est['coordinate screw axis'] = np.median(np.array(cs), axis=0)
    Mx, bx = [], []                 # least squares over the layers with the target twist
    for g in pfs:
        for u in range(len(g)):
            for w in range(u + 1, len(g)):
                A, B, m = _common_ca(chains[g[u]], chains[g[w]])
                if m < 4:
                    continue
                R = _rotz(int(round((B[:, 2].mean() - A[:, 2].mean()) / rise)) * twist)
                Mx.append(np.eye(2) - R)
                bx.append(B[:, :2].mean(0) - R @ A[:, :2].mean(0))
    if Mx and abs(twist) > 0.05:
        est['layer fit'] = np.linalg.lstsq(np.vstack(Mx), np.concatenate(bx), rcond=None)[0]
    if box is not None:
        est['map box centre'] = np.asarray(box, float)
    if given is not None:
        return np.asarray(given, float), 'given', est
    # the layer fit is trusted only where the coordinates carry the target twist,
    # and the twist is large enough to fix the axis
    fit_ok = 'layer fit' in est and coord_twist is not None and abs(coord_twist - twist) < 0.05 and \
        abs(twist) > 0.3 and max(len(g) for g in pfs) >= 3

    def near(x, y, tol):
        return x in est and y in est and np.linalg.norm(est[x] - est[y]) < tol
    sym_ok = 'protofilament symmetry' in est and (
        near('protofilament symmetry', 'map box centre', AXIS_AGREE)
        or (fit_ok and near('protofilament symmetry', 'layer fit', AXIS_AGREE))
        or near('protofilament symmetry', 'coordinate screw axis', 2.0)
        or not ({'map box centre', 'coordinate screw axis'} & set(est) or fit_ok))
    order = ['operators'] + (['protofilament symmetry'] if sym_ok else []) + \
        (['layer fit', 'map box centre'] if fit_ok else ['map box centre', 'layer fit']) + \
        ['coordinate screw axis', 'protofilament symmetry']
    src = next((s for s in order if s in est), None)
    if src is None:
        if abs(twist) < 0.05:                       # no twist: any axis gives the same fibril
            return cen[[i for g in pfs for i in g]][:, :2].mean(0), 'not needed (no twist)', est
        raise FibrilError("the helical axis cannot be placed from this deposit: give its x, y position")
    spread = max((float(np.linalg.norm(e - est[src])) for k, e in est.items() if k != 'layer fit' or fit_ok),
                 default=0.0)
    if spread > AXIS_AGREE:
        notes.append(f"axis estimates differ by up to {spread:.1f} A")
    return est[src], src, est


# --------------------------------------------------------------------------
# the long core
# --------------------------------------------------------------------------
@dataclasses.dataclass
class FibrilCore:
    """A long fibril core and how it was derived.

    Attributes
    ----------
    name : str
        Prefix of the output files.
    structure : str
        mmCIF of the core: unique chain IDs, residue numbers of the full sequence.
    alignment : str
        ``.ali`` file for building the missing residues.
    layers, protofilaments : int
        Size of the core; it has ``layers * protofilaments`` chains.
    twist, rise : float
        Degrees and Angstrom per layer; twist is negative for a left-handed fibril.
    twist_source, rise_source : str
        Where the values came from (given, deposited helical parameters, coordinates).
    axis_xy : list of float
        Position of the helical axis, which is along z.
    axis_source : str
        How the axis position was found.
    sequences : list of str
        Full sequence per protofilament.
    core_ranges : list of str
        Resolved residues per protofilament, e.g. ``'37-97'``.
    info : dict
        Everything else: the estimates that were not used, the deposited
        values, residues missing per layer, notes and warnings.
    """
    name: str
    structure: str                    # mmCIF: unique chain IDs, residue numbers of the full sequence
    alignment: str
    layers: int
    protofilaments: int
    twist: float
    rise: float
    twist_source: str
    rise_source: str
    axis_xy: List[float]
    axis_source: str
    sequences: List[str]              # full sequence per protofilament
    core_ranges: List[str]            # resolved residues per protofilament, e.g. '37-97'
    info: Dict                        # everything else: estimates, deposited values, notes


def build_core(structure, *, twist=None, rise=None, layers=40, sequence=None, uniprot=None, axis_xy=None,
               name=None, workdir='.', offline=False, min_core=10):
    """Long core from a deposited fibril.

    One deposited layer (one chain per protofilament) is repeated ``layers``
    times with exactly the twist and rise about the helical axis. Writes
    ``<name>_core_<layers>layers.cif`` and ``.ali`` in ``workdir``.

    Parameters
    ----------
    structure : str
        PDB ID (the mmCIF is downloaded) or a file, mmCIF or PDB.
    twist : float, optional
        Degrees per layer, negative for a left-handed fibril. Default: the
        helical parameters of the entry, else the coordinates.
    rise : float, optional
        Angstrom per layer. Default: as for ``twist``.
    layers : int
        Layers to build.
    sequence : str, optional
        Full sequence to build, as letters or a FASTA file. Default: the
        sequence of the entry. Residues the deposit has differently are kept.
    uniprot : str, optional
        Take the full sequence from this UniProt entry.
    axis_xy : (float, float), optional
        Position of the helical axis. Default: from the deposit.
    name : str, optional
        Prefix of the output files. Default: the PDB ID or the file name.
    workdir : path
        Folder for the output and downloads.
    offline : bool
        Do not look up the map box (EMDB) or UniProt.
    min_core : int
        Chains with fewer residues are left out.

    Returns
    -------
    FibrilCore

    Raises
    ------
    FibrilError
        When the fibril cannot be set up from what was given, e.g. a
        single-layer entry without helical parameters and without ``twist``
        and ``rise``.
    """
    os.makedirs(workdir, exist_ok=True)
    path = structure if os.path.isfile(structure) else download_cif(structure.upper(), workdir)
    name = name or os.path.basename(path).split('.')[0].lower()
    if layers < 2:
        raise FibrilError("a fibril needs at least 2 layers")
    chains, ops, header, emdb, notes = load_deposit(path, min_core)
    if not chains:
        raise FibrilError(f"{path}: no protein chain of {min_core} or more residues")
    n_dep = len(chains)
    seqs, mutations, renumbered = _number_on(chains, read_sequence(sequence, uniprot, workdir, offline))
    if renumbered:
        notes.append("residue numbers of the file do not follow the given sequence: positions taken from a "
                     "sequence alignment")
    # residue numbers of the output: the author's where they are the sequence position plus a constant
    shifts = {c['shift'] for c in chains}
    offset = shifts.pop() if (len(shifts) == 1 and not (sequence or uniprot)) else 0
    offset = offset or 0
    if mutations:
        notes.append(("deposited residues differ from the given sequence (kept): " if (sequence or uniprot) else
                      "deposited residues differ from the sequence of the entry (kept): ") + ' '.join(mutations))

    # ---- frame: helical axis along z
    w = _axis_direction(chains, notes)
    tilt = float(np.degrees(np.arccos(np.clip(w[2], -1, 1))))
    in_map_frame = tilt == 0.0
    if not in_map_frame:
        Q = _to_z(w)
        for c in chains:
            c['xyz'] = c['xyz'] @ Q.T
        ops = [(o, Q @ M @ Q.T, Q @ t) for o, M, t in ops]
        notes.append(f"fibril axis is {tilt:.1f} deg off z in the file: coordinates rotated to put it on z, so the model is not in the frame of the file")

    # ---- the author's assembly from the deposited operators (single-layer entries)
    used_ops = []
    for o, M, t in ops:
        if np.allclose(M, np.eye(3), atol=1e-6) and np.allclose(t, 0, atol=1e-4):
            continue
        if abs(M[2, 2] - 1) > 1e-3 or abs(M[0, 2]) > 1e-3 or abs(M[1, 2]) > 1e-3:
            notes.append(f"operator {o} is not a rotation about the fibril axis: ignored")
            continue
        used_ops.append((o, M, t))
    for o, M, t in used_ops:
        for c in chains[:n_dep]:
            d = dict(c, xyz=c['xyz'] @ M.T + t, op=o, name=f"{c['name']}_{o}")
            if min(np.linalg.norm(d['xyz'].mean(0) - e['xyz'].mean(0)) for e in chains) > 0.5:
                chains.append(d)

    pfs, cen = _protofilaments(chains)
    coord = _coordinate_screw(chains, pfs)
    twist, rise, src_t, src_r, head = _choose_screw(twist, rise, header, coord, notes)
    box = map_box_centre(emdb, workdir, offline) if (emdb and axis_xy is None and in_map_frame) else None
    axis, src_a, est = _axis_position(chains, pfs, cen, used_ops, twist, rise, coord[0], axis_xy, box, notes)

    # ---- template layer: the middle deposited chain of the first protofilament, its neighbours in the others
    def middle(g):
        own = [i for i in g if chains[i]['op'] == '1'] or g
        return own[len(own) // 2]
    t0 = middle(pfs[0])
    tmpl = [t0] + [min(g, key=lambda k: (abs(cen[k][2] - cen[t0][2]), chains[k]['op'] != '1')) for g in pfs[1:]]

    # ---- how well does the exact screw reproduce the deposited chains?
    dev = []
    for q, g in enumerate(pfs):
        pt, xt = _ca(chains[tmpl[q]])
        for i in g:
            if chains[i]['op'] != '1' or i == tmpl[q]:
                continue
            k = int(round((cen[i][2] - cen[tmpl[q]][2]) / rise))
            pi, xi = _ca(chains[i])
            com = np.intersect1d(pt, pi)
            P = screw(xt[np.isin(pt, com)], k, twist, rise, axis)
            dev.append(float(np.sqrt(((P - xi[np.isin(pi, com)]) ** 2).sum(1).mean())))
    if dev and max(dev) > 1.5:
        notes.append(f"the exact screw is up to {max(dev):.1f} A (C-alpha rmsd) from the deposited chains")
    contact = None
    if len(pfs) > 1:                # closest approach of the protofilaments in the built fibril
        ref = cKDTree(_ca(chains[tmpl[0]])[1])
        contact = [round(min(float(ref.query(screw(_ca(chains[tmpl[q]])[1], k, twist, rise, axis))[0].min())
                             for k in (-1, 0, 1)), 1) for q in range(1, len(pfs))]
        if max(contact) > 12.0:
            notes.append(f"a protofilament is {max(contact):.0f} A from the first one: check that the chains "
                         f"of the deposit belong to one fibril")

    # ---- write the core (mmCIF) and the alignment
    npf, n_ch = len(pfs), layers * len(pfs)
    ids = chain_ids_for(n_ch)
    st = gemmi.Structure()
    st.name = name
    model = gemmi.Model('1')
    per_res = []
    for q in range(npf):
        T = chains[tmpl[q]]
        order = np.argsort(T['pos'], kind='stable')
        cuts = np.nonzero(np.diff(T['pos'][order]))[0] + 1
        per_res.append([order[a:b] for a, b in zip(np.r_[0, cuts], np.r_[cuts, len(order)])])
    for k in range(layers):
        for q in range(npf):
            T = chains[tmpl[q]]
            X = screw(T['xyz'], k, twist, rise, axis)
            ch = gemmi.Chain(ids[k * npf + q])
            for idx in per_res[q]:
                r = gemmi.Residue()
                r.name, r.seqid, r.subchain = T['resname'][idx[0]], gemmi.SeqId(int(T['pos'][idx[0]]) + offset, ' '), ch.name
                r.entity_type, r.het_flag = gemmi.EntityType.Polymer, 'A'
                for i in idx:
                    a = gemmi.Atom()
                    a.name, a.element, a.occ, a.b_iso = T['atom'][i], gemmi.Element(T['elem'][i]), 1.0, 0.0
                    a.pos = gemmi.Position(*X[i])
                    r.add_atom(a)
                ch.add_residue(r)
            model.add_chain(ch)
    st.add_model(model)
    core_path = os.path.join(workdir, f"{name}_core_{layers}layers.cif")
    st.make_mmcif_document().write_file(core_path)
    full = [seqs[chains[tmpl[q]]['entity']] for q in range(npf)]
    rows, ranges = [], []
    for q in range(npf):
        pos, obs = _observed(chains[tmpl[q]])
        have = dict(zip(pos.tolist(), obs))
        rows.append(''.join(have.get(i + 1, '-') for i in range(len(full[q]))))
        ranges.append(_ranges((pos + offset).tolist()))
    ali_path = os.path.join(workdir, f"{name}_core_{layers}layers.ali")
    with open(ali_path, 'w') as fh:
        fh.write(f">P1;{name}_core\nstructureX:{name}_core:FIRST:@:END:@::::\n")
        fh.write(_ali_chains([rows[q] for _ in range(layers) for q in range(npf)]) + "\n\n")
        fh.write(f">P1;{name}_full\nsequence:{name}_full::::::::\n")
        fh.write(_ali_chains([full[q] for _ in range(layers) for q in range(npf)]) + "\n")

    rnd = lambda v: None if v is None else round(float(v), 4)
    info = dict(deposit=os.path.abspath(path), deposited_chains=n_dep, assembly_chains=len(chains),
                operators_used=len(used_ops), layers_per_protofilament=[len(g) for g in pfs],
                template_chains=[chains[i]['name'] for i in tmpl],
                coordinate_twist=rnd(coord[0]), coordinate_rise=rnd(coord[1]),
                deposited_twist_per_layer=rnd(head[0]), deposited_rise_per_layer=rnd(head[1]),
                deposited_helical_parameters=header, emdb=emdb, axis_tilt_from_z_deg=rnd(tilt),
                axis_estimates={k: [round(float(x), 2) for x in v] for k, v in est.items()},
                deposit_vs_screw_rmsd_max=rnd(max(dev)) if dev else None, deposited_chains_compared=len(dev),
                protofilament_min_ca_distance=contact, mutations=mutations,
                missing_residues_per_layer=sum(r.count('-') for r in rows), residue_number_offset=int(offset),
                notes=notes)
    core = FibrilCore(name=name, structure=core_path, alignment=ali_path, layers=layers, protofilaments=npf,
                      twist=round(twist, 4), rise=round(rise, 4), twist_source=src_t, rise_source=src_r,
                      axis_xy=[round(float(x), 3) for x in axis], axis_source=src_a, sequences=full,
                      core_ranges=ranges, info=info)
    log(f"[Fibril] {name}: {npf} protofilament(s), {'/'.join(str(len(g)) for g in pfs)} deposited layer(s), "
        f"core {' | '.join(ranges)}")
    log(f"  twist {twist:+.3f} deg per layer ({src_t}), rise {rise:.3f} A ({src_r}); "
        f"coordinates: {'one layer' if coord[0] is None else f'{coord[0]:+.3f} deg, {coord[1]:.3f} A'}")
    log(f"  axis at x {axis[0]:.2f}, y {axis[1]:.2f} ({src_a})"
        + (f"; exact screw vs deposited chains: {max(dev):.2f} A" if dev else ''))
    for n in notes:
        warn(f"  note: {n}")
    if not info['missing_residues_per_layer']:
        acc = []
        try:
            from .templates import entity_accessions
            acc = sorted({a for _, a in entity_accessions(path)}) if path.endswith('.cif') else []
        except Exception:
            pass
        warn("  note: the entry's sequence has no residue beyond the resolved core, so there is nothing to add; "
             "for the full protein give its sequence (--sequence) or UniProt entry (--uniprot"
             + (f"; the entry refers to {', '.join(acc)})" if acc else ")"))
    log(f"  wrote {core_path} ({n_ch} chains) and {ali_path}")
    return core


# --------------------------------------------------------------------------
# check of a finished model
# --------------------------------------------------------------------------
def _model_ca(path):
    st = gemmi.read_structure(path)
    return [{r.seqid.num: np.array(r['CA'][0].pos.tolist()) for r in ch if r.find_atom('CA', '*')} for ch in st[0]]


def check_fibril(model, core):
    """Compare a finished model with the core it was built from.

    Measures the C-alpha deviation of the core residues, twist and rise per
    layer, the spacing of the protofilaments, the longest CA-CA bond and close
    CA pairs between chains.

    Parameters
    ----------
    model : path
        The finished model, with one unique ID per chain
        (``BuildResult.model_unique_ids``).
    core : FibrilCore

    Returns
    -------
    dict
        The measured values, ``problems`` (a list of sentences) and ``ok``.
    """
    M, T = _model_ca(model), _model_ca(core.structure)
    npf, nl, res, bad = core.protofilaments, core.layers, {}, []
    off = core.info.get('residue_number_offset', 0)
    res['chains'] = len(M)
    if len(M) != len(T):
        return dict(res, problems=[f"{len(M)} chains instead of {len(T)}"], ok=False)
    short = [k for k, (m, s) in enumerate(zip(M, [core.sequences[i % npf] for i in range(len(M))]))
             if sorted(m) != list(range(1 + off, len(s) + 1 + off))]
    if short:
        bad.append(f"{len(short)} chain(s) are not full length")
    P = [np.array([m[i] for i in sorted(t) if i in m]) for m, t in zip(M, T)]
    Q = [np.array([t[i] for i in sorted(t) if i in m]) for m, t in zip(M, T)]
    Pa, Qa = np.vstack(P), np.vstack(Q)
    res['core_rmsd'] = round(float(np.sqrt(((Pa - Qa) ** 2).sum(1).mean())), 3)
    res['core_max_ca_shift'] = round(float(np.sqrt(((Pa - Qa) ** 2).sum(1)).max()), 2)
    tw, rs = [], []
    for q in range(npf):
        for k in range(nl - 1):
            A, B = P[k * npf + q], P[(k + 1) * npf + q]
            tw.append(_angle2(_fit(A[:, :2], B[:, :2])[0]))
            rs.append(B[:, 2].mean() - A[:, 2].mean())
    res.update(twist=round(float(np.mean(tw)), 3), twist_sd=round(float(np.std(tw)), 3),
               rise=round(float(np.mean(rs)), 3), rise_sd=round(float(np.std(rs)), 3),
               target_twist=core.twist, target_rise=core.rise)
    if abs(res['twist'] - core.twist) > CHECK['twist']:
        bad.append(f"twist {res['twist']:.3f} instead of {core.twist:.3f}")
    if abs(res['rise'] - core.rise) > CHECK['rise']:
        bad.append(f"rise {res['rise']:.3f} instead of {core.rise:.3f}")
    if res['core_rmsd'] > CHECK['core_rmsd']:
        bad.append(f"core moved by {res['core_rmsd']:.2f} A (rmsd)")
    if npf > 1:
        d = [np.linalg.norm(P[k * npf].mean(0) - P[k * npf + q].mean(0))
             - np.linalg.norm(Q[k * npf].mean(0) - Q[k * npf + q].mean(0)) for k in range(nl) for q in range(1, npf)]
        res['protofilament_spacing_change_max'] = round(float(np.abs(d).max()), 2)
        if np.abs(d).max() > CHECK['spacing']:
            bad.append(f"protofilament spacing changed by {np.abs(d).max():.1f} A")
    bonds = [np.linalg.norm(m[i + 1] - m[i]) for m in M for i in m if i + 1 in m]
    res['max_ca_ca_bond'] = round(float(max(bonds)), 2) if bonds else None
    if bonds and max(bonds) > CHECK['ca_bond']:
        bad.append(f"chain break (CA-CA {max(bonds):.1f} A)")
    X = np.vstack([np.array(list(m.values())) for m in M])
    lab = np.concatenate([[k] * len(m) for k, m in enumerate(M)])
    pr = cKDTree(X).query_pairs(3.0, output_type='ndarray')
    res['ca_pairs_under_3A_between_chains'] = int((lab[pr[:, 0]] != lab[pr[:, 1]]).sum()) if len(pr) else 0
    res['coat_max_radius'] = round(float(np.linalg.norm(X[:, :2] - np.array(core.axis_xy), axis=1).max()), 1)
    res['problems'], res['ok'] = bad, not bad
    return res


# --------------------------------------------------------------------------
# the whole thing
# --------------------------------------------------------------------------
@dataclasses.dataclass
class FibrilResult:
    """What :func:`build_fibril` wrote and what it found.

    Attributes
    ----------
    core : FibrilCore
        The long core and its helical parameters.
    build : BuildResult or None
        The build of the missing residues; None with ``core_only``.
    check : dict or None
        :func:`check_fibril` of the finished model.
    report : str
        JSON file with all of the above.
    model : str or None
        Path of the finished fibril.
    """
    core: FibrilCore
    build: Optional[object]           # BuildResult; None with core_only
    check: Optional[Dict]             # check_fibril() of the finished model
    report: str                       # JSON file with all of the above

    @property
    def model(self):
        return self.build.model if self.build else None


def build_fibril(structure, *, twist=None, rise=None, layers=40, sequence=None, uniprot=None, axis_xy=None,
                 name=None, out=None, workdir='.', core_only=False, offline=False, min_core=10, config=None,
                 verbose=True, **options):
    """Full-length fibril from a deposited core.

    The core is made by :func:`build_core`; the residues the deposit does not
    resolve are then built around it, and the result is checked with
    :func:`check_fibril`. Relaxation is on (``relax='local'``) unless set
    otherwise: without it the crowded coat of a fibril usually keeps contacts
    that a simulation cannot start from.

    With ``jobs`` > 1 worker processes are started, so a script must call this
    under ``if __name__ == "__main__":``.

    Parameters
    ----------
    structure, twist, rise, layers, sequence, uniprot, axis_xy, name, workdir, offline, min_core
        As for :func:`build_core`.
    out : path, optional
        Output structure. Default ``<name>_fibril_<layers>layers.pdb`` in ``workdir``.
    core_only : bool
        Write the long core and the alignment, then stop.
    config : Config, optional
        Settings of the build; it is not modified.
    verbose : bool
        Print progress.
    **options
        Any field of :class:`~mrbuilder.config.Config`, e.g. ``jobs=16``.

    Returns
    -------
    FibrilResult
    """
    from .api import _run
    if config is None and 'relax' not in options:
        options['relax'] = 'local'
    cfg = dataclasses.replace(config or Config(), **options)
    workdir = os.fspath(workdir)
    with progress(verbose):
        core = build_core(os.fspath(structure), twist=twist, rise=rise, layers=layers, sequence=sequence,
                          uniprot=uniprot, axis_xy=axis_xy, name=name, workdir=workdir, offline=offline,
                          min_core=min_core)
        out = os.fspath(out) if out else os.path.join(workdir, f"{core.name}_fibril_{layers}layers.pdb")
        report = os.path.splitext(out)[0] + '_fibril.json'
        result = check = None
        if not core_only:
            dep = core.info['deposit']
            result = _run(None, core.structure, core.alignment, dep if dep.endswith('.cif') else None, None, out,
                          workdir, cfg)
            check = check_fibril(result.model_unique_ids, core)
            log(f"[Fibril] check: core rmsd {check.get('core_rmsd')} A, twist {check.get('twist')} "
                f"(target {core.twist}), rise {check.get('rise')} (target {core.rise}), "
                f"longest CA-CA {check.get('max_ca_ca_bond')} A, "
                f"{check.get('ca_pairs_under_3A_between_chains')} close CA pair(s) between chains")
            for p in check['problems']:
                warn(f"  PROBLEM: {p}")
        with open(report, 'w') as fh:
            json.dump(dict(core=dataclasses.asdict(core), check=check,
                           model=result.model if result else None,
                           flagged_segments=len(result.flagged) if result else None), fh, indent=1)
        log(f"Wrote {report}")
    return FibrilResult(core=core, build=result, check=check, report=report)
