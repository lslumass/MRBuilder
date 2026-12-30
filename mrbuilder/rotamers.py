"""Rotamer libraries, side-chain packing and the clash environment."""

import itertools
import os

from openmm import app
from openmm import unit
import numpy as np
import pdbfixer

from .constants import DEFAULT_ROTAMER_BUDGET, SELF_CLASH_CUTOFF
from .geometry import dihedral_deg, residue_frame, rotation_matrix


BACKBONE_NAMES = ('N', 'CA', 'C', 'O', 'OXT')
CHI_DEFS = {
    'ARG': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'CD'), ('CB', 'CG', 'CD', 'NE'), ('CG', 'CD', 'NE', 'CZ')],
    'ASN': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'OD1')],
    'ASP': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'OD1')],
    'CYS': [('N', 'CA', 'CB', 'SG')],
    'GLN': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'CD'), ('CB', 'CG', 'CD', 'OE1')],
    'GLU': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'CD'), ('CB', 'CG', 'CD', 'OE1')],
    'HIS': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'ND1')],
    'ILE': [('N', 'CA', 'CB', 'CG1'), ('CA', 'CB', 'CG1', 'CD1')],
    'LEU': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'CD1')],
    'LYS': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'CD'), ('CB', 'CG', 'CD', 'CE'), ('CG', 'CD', 'CE', 'NZ')],
    'MET': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'SD'), ('CB', 'CG', 'SD', 'CE')],
    'PHE': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'CD1')],
    'SER': [('N', 'CA', 'CB', 'OG')],
    'THR': [('N', 'CA', 'CB', 'OG1')],
    'TRP': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'CD1')],
    'TYR': [('N', 'CA', 'CB', 'CG'), ('CA', 'CB', 'CG', 'CD1')],
    'VAL': [('N', 'CA', 'CB', 'CG1')],
}
SP3 = (-65.0, -177.0, 62.0)
SP3_TER = (180.0, -60.0, 60.0)
PLANAR_SYM = (0.0, -30.0, 30.0, 60.0, -60.0, 90.0, -90.0)
PLANAR_ASYM = tuple(float(v) for v in range(-180, 180, 30))
GUANIDINIUM = (180.0, -90.0, 90.0, -120.0, 120.0, 0.0)
CHI_SAMPLES = {
    'ARG': (SP3, SP3, SP3, GUANIDINIUM), 'ASN': (SP3, PLANAR_ASYM), 'ASP': (SP3, PLANAR_SYM),
    'CYS': (SP3,), 'GLN': (SP3, SP3, PLANAR_ASYM), 'GLU': (SP3, SP3, PLANAR_SYM),
    'HIS': (SP3, PLANAR_ASYM), 'ILE': (SP3, SP3), 'LEU': (SP3, SP3),
    'LYS': (SP3, SP3, SP3, SP3_TER), 'MET': (SP3, SP3, SP3_TER), 'PHE': (SP3, PLANAR_SYM),
    'SER': (SP3,), 'THR': (SP3,), 'TRP': (SP3, PLANAR_ASYM), 'TYR': (SP3, PLANAR_SYM), 'VAL': (SP3,),
}


class ResidueTemplate:
    def __init__(self, resname, coords, elements, bonds):
        self.resname, self.coords, self.elements = resname, coords, elements
        self.adj = {n: set() for n in coords}
        for a, b in bonds:
            if a in self.adj and b in self.adj:
                self.adj[a].add(b)
                self.adj[b].add(a)
        self.order = [n for n in ('N', 'CA', 'C', 'O') if n in coords] + \
                     [n for n in coords if n not in BACKBONE_NAMES]
        self._distal = {}

    def distal(self, b, c):
        """Atoms on the c-side of bond b-c (moved by rotating that bond)."""
        if (b, c) not in self._distal:
            seen, stack = {c}, [c]
            while stack:
                cur = stack.pop()
                for nb in self.adj[cur]:
                    if (cur == c and nb == b) or nb in seen:
                        continue
                    seen.add(nb)
                    stack.append(nb)
            self._distal[(b, c)] = None if b in seen else sorted(seen - {c})
        return self._distal[(b, c)]

    def graph_distance(self, a):
        dist, queue = {a: 0}, [a]
        while queue:
            cur = queue.pop(0)
            for nb in self.adj[cur]:
                if nb not in dist:
                    dist[nb] = dist[cur] + 1
                    queue.append(nb)
        return dist


_TEMPLATES = {}


def get_template(resname):
    if resname not in _TEMPLATES:
        path = os.path.join(os.path.dirname(pdbfixer.__file__), 'templates', f'{resname}.pdb')
        pdb = app.PDBFile(path)
        coords, elements = {}, {}
        for atom, pos in zip(pdb.topology.atoms(), pdb.positions.value_in_unit(unit.angstrom)):
            if atom.element is None or atom.element.symbol in ('H', 'D') or atom.name == 'OXT':
                continue
            coords[atom.name] = np.array([pos[0], pos[1], pos[2]])
            elements[atom.name] = atom.element.symbol
        bonds = [(a.name, b.name) for a, b in pdb.topology.bonds()]
        _TEMPLATES[resname] = ResidueTemplate(resname, coords, elements, bonds)
    return _TEMPLATES[resname]


def _apply_chi(coords, quad, moving, value):
    a, b, c, d = quad
    delta = value - dihedral_deg(coords[a], coords[b], coords[c], coords[d])
    M = rotation_matrix(coords[c] - coords[b], delta)
    origin = coords[b]
    for name in moving:
        coords[name] = origin + M.dot(coords[name] - origin)


class RotamerLibrary:
    """All chi combinations of one residue type, precomputed ONCE in the
    residue's local N/CA/C frame. Placing every rotamer on a new backbone is a
    single matrix multiply."""

    def __init__(self, resname, budget=DEFAULT_ROTAMER_BUDGET, self_cut=SELF_CLASH_CUTOFF):
        tpl = get_template(resname)
        self.resname = resname
        self.side = [n for n in tpl.order if n not in BACKBONE_NAMES]
        self.elements = [tpl.elements[n] for n in self.side]
        if not self.side:
            self.local = np.zeros((1, 0, 3))
            self.static = np.zeros(1)
            return
        base = dict(tpl.coords)
        rotatable, samples = [], CHI_SAMPLES.get(resname, ())
        for k, quad in enumerate(CHI_DEFS.get(resname, [])):
            moving = tpl.distal(quad[1], quad[2])
            if moving and all(x in base for x in quad):
                vals = samples[k] if k < len(samples) else SP3
                if k < 2:   # +/-15 deg satellites around chi1/chi2 rotamers
                    vals = tuple(v + d for v in vals for d in (0.0, -15.0, 15.0))
                rotatable.append((quad, moving, vals))
        grids = [range(len(s)) for _, _, s in rotatable] or [range(1)]
        combos = list(itertools.islice(itertools.product(*grids), budget))

        R = residue_frame(base['N'], base['CA'], base['C'])
        ca = base['CA']
        local = np.empty((len(combos), len(self.side), 3))
        for ci, idxs in enumerate(combos):
            trial = dict(base)
            for (quad, moving, values), k in zip(rotatable, idxs):
                _apply_chi(trial, quad, moving, values[k])
            local[ci] = [(trial[n] - ca).dot(R.T) for n in self.side]
        self.local = local

        # intra-residue clashes: side-side and side-(N, CA, C) are backbone
        # independent -> precomputed; pairs with O depend on psi -> at pack time
        names = self.side
        bb_local = {n: (base[n] - ca).dot(R.T) for n in ('N', 'CA', 'C')}
        static = 0.02 * np.array([sum(c) for c in combos], float)
        self.o_pairs = []
        for i, a in enumerate(names):
            gd = tpl.graph_distance(a)
            for j in range(i + 1, len(names)):
                b = names[j]
                if gd.get(b, 99) >= 4 and np.linalg.norm(tpl.coords[a] - tpl.coords[b]) >= self_cut:
                    d = np.linalg.norm(local[:, i] - local[:, j], axis=1)
                    static += np.clip(self_cut - d, 0, None)
            for bn, bl in bb_local.items():
                if gd.get(bn, 99) >= 4:
                    d = np.linalg.norm(local[:, i] - bl, axis=1)
                    static += np.clip(self_cut - d, 0, None)
            if gd.get('O', 99) >= 4:
                self.o_pairs.append(i)
        self.static = static
        self.self_cut = self_cut

    def place(self, N, CA, C):
        R = residue_frame(N, CA, C)
        return self.local.dot(R) + CA


_ROTLIBS = {}


def rotamer_library(resname, budget):
    key = (resname, budget)
    if key not in _ROTLIBS:
        _ROTLIBS[key] = RotamerLibrary(resname, budget)
    return _ROTLIBS[key]


class Environment:
    """Rigid atoms for clash scoring: one or more KD-trees."""

    def __init__(self, *trees):
        self.trees = [t for t in trees if t is not None and t.n > 0]

    def penetration(self, pts, radius, k=12, squared=False):
        """Per point: sum over neighbours of p = max(0, radius - d) (or p**2)."""
        pts = np.asarray(pts, float).reshape(-1, 3)
        radius = np.broadcast_to(np.asarray(radius, float), (len(pts),))
        pen = np.zeros(len(pts))
        if not len(pts):
            return pen
        rmax = float(radius.max())
        for tree in self.trees:
            d, _ = tree.query(pts, k=min(k, tree.n), distance_upper_bound=rmax)
            p = np.clip(radius[:, None] - d.reshape(len(pts), -1), 0, None)
            pen += (p * p if squared else p).sum(axis=1)
        return pen

    def worst(self, pts, radius):
        pts = np.asarray(pts, float).reshape(-1, 3)
        w = 0.0
        for tree in self.trees:
            if len(pts):
                d, _ = tree.query(pts, k=1)
                w = max(w, float(np.clip(radius - d, 0, None).max()))
        return w

    def burial(self, pts, r):
        out = np.zeros(len(pts))
        for tree in self.trees:
            out += np.asarray(tree.query_ball_point(pts, r, return_length=True), float)
        return out


def pack_sidechain(resname, N, CA, C, O, env, radius, budget=DEFAULT_ROTAMER_BUDGET):
    """Best rotamer against the rigid environment, all rotamers scored at once.
    Returns ([(name, xyz, element)], residual_penetration)."""
    lib = rotamer_library(resname, budget)
    if not lib.side:
        return [], 0.0
    xyz = lib.place(N, CA, C)                                  # (n_rot, n_side, 3)
    raw = env.penetration(xyz.reshape(-1, 3), radius).reshape(len(xyz), -1).sum(axis=1)
    cost = raw + lib.static
    if lib.o_pairs:
        d = np.linalg.norm(xyz[:, lib.o_pairs] - O, axis=2)
        cost += np.clip(lib.self_cut - d, 0, None).sum(axis=1)
    j = int(np.argmin(cost))
    return [(n, xyz[j, i], lib.elements[i]) for i, n in enumerate(lib.side)], float(raw[j])
