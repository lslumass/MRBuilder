"""Predicted models (AlphaFold DB, ColabFold, AF3) for the missing parts."""

import csv
import json
import os
import re
import urllib.request

from Bio.PDB.Atom import Atom as BioAtom
from Bio.PDB.Residue import Residue as BioResidue
from scipy.spatial import cKDTree
import gemmi
import numpy as np

from ._log import log, warn
from .alignment import MissingSeg
from .constants import AA3TO1, BACKBONE, _ranges, aa3
from .geometry import _kabsch
from .structure_io import sort_chain_residues


AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
COPY_CLASH_BACKBONE = 1.7   # copied backbone atom closer than this (A) to the structure: not copied
COPY_CLASH_ANY = 1.0        # any copied atom closer than this: not copied (milder overlaps are relaxed later)
PEPTIDE_CN = 1.329
JUNCTION_TOL = 0.15         # |C-N - 1.33| (A) allowed where a copied residue meets an existing one
JUNCTION_FLANK = 6          # resolved residues each side of a copied run used for its local fit
JUNCTION_TRIM = 3           # residues left to the builder at an end that does not fit
BLOCK_FLANK = 2             # flexible residues kept between a block and an anchor of its segment


def load_pae(path):
    with open(path) as fh:
        d = json.load(fh)
    if isinstance(d, list):
        d = d[0]
    if 'predicted_aligned_error' in d:
        return np.array(d['predicted_aligned_error'], float)
    if 'pae' in d:                                   # ColabFold scores / AlphaFold 3 confidences
        return np.array(d['pae'], float)
    # pre-2022 AlphaFold DB format: flat residue1 / residue2 / distance lists
    n = int(max(d['residue1']))
    pae = np.zeros((n, n))
    pae[np.array(d['residue1']) - 1, np.array(d['residue2']) - 1] = d['distance']
    return pae


def rigid_groups(plddt, pae, args):
    """Rigid groups (0-based residue indices): residues with pLDDT >= --plddt-cut
    clustered by PAE (average linkage, cut at --pae-cut), short gaps inside a
    group filled (--gap-fill), groups shorter than --min-domain dropped."""
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    idx = np.nonzero(plddt >= args.plddt_cut)[0]
    if len(idx) < max(2, args.min_domain):
        return []
    if pae is None:            # no PAE: every run of confident residues is one group
        cut = np.nonzero(np.diff(idx) > 1)[0] + 1
        groups = [set(r.tolist()) for r in np.split(idx, cut)]
    else:
        D = 0.5 * (pae[np.ix_(idx, idx)] + pae[np.ix_(idx, idx)].T)
        np.fill_diagonal(D, 0.0)
        lab = fcluster(linkage(squareform(D, checks=False), 'average'), args.pae_cut, 'distance')
        groups = sorted((set(idx[lab == k].tolist()) for k in np.unique(lab)), key=min)
    groups = [g for g in groups if len(g) >= args.min_domain]      # residues of dropped groups are free
    taken = set().union(*groups) if groups else set()
    for g in groups:
        s = sorted(g)
        for a, b in zip(s, s[1:]):
            gap = range(a + 1, b)
            if 0 < len(gap) <= args.gap_fill and not taken.intersection(gap):
                g.update(gap)
                taken.update(gap)
    return [sorted(g) for g in groups if len(g) >= args.min_domain]


class Template:
    """One predicted model (PDB or mmCIF, first model, one chain): heavy atoms
    per residue, pLDDT (B-factor column), rigid groups. A multi-chain model
    uses `chain` (default: its first polymer chain) and that chain's block of
    the PAE matrix."""

    def __init__(self, acc, pdb_path, pae_path, source, args, chain=None):
        self.acc, self.source = acc, source
        st = gemmi.read_structure(pdb_path)
        st.setup_entities()
        chains = [ch for ch in st[0] if len(ch.get_polymer())]
        if not chains:
            raise ValueError(f"{pdb_path}: no polymer chain")
        pick = [ch for ch in chains if ch.name == chain] if chain else chains[:1]
        if not pick:
            raise ValueError(f"{pdb_path}: no chain {chain} (chains: {', '.join(ch.name for ch in chains)})")
        if len(chains) > 1 and not chain:
            warn(f"  {os.path.basename(pdb_path)} has {len(chains)} chains; using {chains[0].name} "
                 f"(select another with FILE#CHAIN)")
        offset = sum(len(ch.get_polymer()) for ch in chains[:chains.index(pick[0])])
        res = {}
        for r in pick[0].get_polymer():
            atoms = {a.name: np.array(a.pos.tolist()) for a in r if a.element.name not in ('H', 'D')}
            if not atoms:
                continue
            res[r.seqid.num] = {'aa': AA3TO1.get(r.name, 'X'), 'atoms': atoms,
                                'elem': {a.name: a.element.name.capitalize() for a in r
                                         if a.element.name not in ('H', 'D')},
                                'plddt': float(np.mean([a.b_iso for a in r]))}
        self.nums = sorted(res)
        self.res = res
        self.seq = ''.join(res[n]['aa'] for n in self.nums)
        plddt = np.array([res[n]['plddt'] for n in self.nums])
        if 0 < plddt.max() <= 1.0:                  # some tools write pLDDT as 0-1
            plddt *= 100.0
            for n in self.nums:
                res[n]['plddt'] *= 100.0
        self._plddt, self._pae_path, self._offset, self._chain = plddt, pae_path, offset, chain
        self._path, self._args, self._groups = pdb_path, args, None

    @property
    def groups(self):
        """Rigid groups (residue numbers); the PAE is read on first use."""
        if self._groups is None:
            pae = None
            if self._pae_path:
                pae = load_pae(self._pae_path)
                n, off = len(self.nums), self._offset
                if pae.shape[0] >= off + n and (self._chain or pae.shape[0] != n):
                    pae = pae[off:off + n, off:off + n]
                if pae.shape != (n, n):
                    raise ValueError(f"PAE {pae.shape} does not match the {n} residues of {self._path}")
            else:
                warn(f"  {os.path.basename(self._path)}: no PAE file; rigid groups from pLDDT alone "
                     f"(adjacent confident domains are not separated)")
            self._groups = [[self.nums[i] for i in g] for g in rigid_groups(self._plddt, pae, self._args)]
            self.group_plddt = [float(np.mean([self.res[n]['plddt'] for n in g])) for g in self._groups]
        return self._groups


def fetch_template(acc, tdir):
    """(pdb, pae, source) of the predicted model for a UniProt accession: files
    <tdir>/<acc>.pdb and <tdir>/<acc>_pae.json if present (e.g. your own
    ColabFold model), else downloaded from the AlphaFold DB into them. source
    names the model, e.g. 'AF-P10515-F1 v6 (AlphaFold DB, 2025-08-01)'; a
    download also writes <tdir>/<acc>_meta.json, which later runs read."""
    os.makedirs(tdir, exist_ok=True)
    pdb, pae = os.path.join(tdir, f"{acc}.pdb"), os.path.join(tdir, f"{acc}_pae.json")
    meta_path = os.path.join(tdir, f"{acc}_meta.json")
    if not (os.path.exists(pdb) and os.path.exists(pae)):
        with urllib.request.urlopen(AFDB_API.format(acc=acc), timeout=60) as fh:
            meta = json.load(fh)
        entry = next((e for e in meta if e.get('entryId', '').endswith('-F1')), meta[0])
        for url, path in ((entry['pdbUrl'], pdb), (entry['paeDocUrl'], pae)):
            tmp = f"{path}.{os.getpid()}.part"
            urllib.request.urlretrieve(url, tmp)
            os.replace(tmp, path)
        keep = ('entryId', 'latestVersion', 'modelCreatedDate', 'toolUsed', 'pdbUrl', 'paeDocUrl',
                'uniprotAccession', 'uniprotId', 'sequenceChecksum')
        tmp = f"{meta_path}.{os.getpid()}.part"
        with open(tmp, 'w') as fh:
            json.dump({k: entry.get(k) for k in keep}, fh, indent=1)
        os.replace(tmp, meta_path)
        log(f"  downloaded {entry['entryId']} v{entry.get('latestVersion', '?')} from the AlphaFold DB into {tdir}")
    if os.path.exists(meta_path):
        with open(meta_path) as fh:
            m = json.load(fh)
        date = (m.get('modelCreatedDate') or '')[:10]
        source = f"{m.get('entryId', acc)} v{m.get('latestVersion', '?')} (AlphaFold DB{', ' + date if date else ''})"
    else:
        source = f"{os.path.basename(pdb)} (user-supplied, {tdir})"
    return pdb, pae, source


def entity_accessions(cif_path):
    """[(one-letter sequence, UniProt accession)] for the polymer entities of an mmCIF."""
    block = gemmi.cif.read(cif_path).sole_block()
    seqs = {r[0]: gemmi.cif.as_string(r[1]).replace('\n', '').replace(' ', '').upper()
            for r in block.find('_entity_poly.', ['entity_id', 'pdbx_seq_one_letter_code_can'])}
    acc = {}
    for r in block.find('_struct_ref.', ['entity_id', 'db_name', 'pdbx_db_accession']):
        if r[1].upper() in ('UNP', 'UNIPROT') and r[0] not in acc:
            acc[r[0]] = r[2].strip()
    return [(seqs[e], acc[e]) for e in seqs if e in acc]


def _align_map(tseq, qseq):
    """target index -> query index for aligned positions (semi-global)."""
    from Bio.Align import PairwiseAligner
    al = PairwiseAligner()
    al.mode = 'global'
    al.match_score, al.mismatch_score = 2.0, -1.0
    al.open_gap_score, al.extend_gap_score = -4.0, -0.5
    try:                                  # free end gaps (Biopython >= 1.85 names, then the older ones)
        al.end_insertion_score = al.end_deletion_score = 0.0
    except (AttributeError, ValueError):
        al.target_end_gap_score = al.query_end_gap_score = 0.0
    aln = al.align(tseq, qseq)[0]
    out = {}
    for (t0, t1), (q0, q1) in zip(*aln.aligned):
        for k in range(t1 - t0):
            out[t0 + k] = q0 + k
    return out


TEMPLATE_MIN_IDENTITY = 0.9   # identity over the aligned residues needed to use a template for a chain
TEMPLATE_MIN_ALIGNED = 30     # and at least this many aligned residues
TEMPLATE_SHORTLIST = 3        # candidates aligned in full per sequence (after a 5-mer prefilter)
MODEL_SUFFIXES = ('.pdb', '.cif', '.ent', '.mmcif')


def _kmers(seq, k=5):
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def _pae_for(model_path):
    """PAE file that belongs to a model file, by naming convention: <stem>_pae.json
    (AlphaFold DB files saved by this script), ColabFold *_scores_*.json, AF3
    *_confidences.json; None if there is none."""
    d, base = os.path.split(model_path)
    stem = os.path.splitext(base)[0]
    names = [f"{stem}_pae.json"]
    if '_unrelaxed_' in stem or '_relaxed_' in stem:                          # ColabFold
        names.append(stem.replace('_unrelaxed_', '_scores_').replace('_relaxed_', '_scores_') + '.json')
    if stem.endswith('_model'):                                                # AlphaFold 3
        names.append(stem[:-len('_model')] + '_confidences.json')
    for n in names:
        if os.path.exists(os.path.join(d, n)):
            return os.path.join(d, n)
    return None


class TemplatePool:
    """Every template the run may use, matched to chains by sequence.

    Candidates: UniProt accessions of the mmCIF (PDB-ID mode or --cif), the
    entries of --template (accessions, fetched from the AlphaFold DB, or model
    files), and every model file in --template-dir (each chain of a multi-chain
    model is its own candidate). --template-map pins chains to a template."""

    def __init__(self, args, cif_path):
        self.args, self.tdir = args, args.template_dir
        self.cands = []            # dict(label, seq or None, load=callable, tpl=None)
        self.by_label = {}
        if cif_path and os.path.exists(cif_path):
            for seq, acc in entity_accessions(cif_path):
                self._add_acc(acc, seq)
        for spec in self._specs(args.template):
            self._add_spec(spec)
        if self.tdir and os.path.isdir(self.tdir):
            for f in sorted(os.listdir(self.tdir)):
                if f.lower().endswith(MODEL_SUFFIXES) and not f.endswith('.part'):
                    self._add_file(os.path.join(self.tdir, f))

    @staticmethod
    def _specs(values):
        """--template values: comma lists, or files listing one entry per line."""
        out = []
        for v in values or ():
            for item in v.split(','):
                item = item.strip()
                if item and os.path.isfile(item) and not item.lower().endswith(MODEL_SUFFIXES + ('.json',)):
                    with open(item) as fh:
                        out += [ln.split('#')[0].strip() for ln in fh if ln.split('#')[0].strip()]
                elif item:
                    out.append(item)
        return out

    def _register(self, label, seq, load):
        """A candidate keeps every sequence it is known by (one accession can
        cover several entities, e.g. the Nup98 and Nup96 parts of P52948)."""
        if label in self.by_label:
            c = self.by_label[label]
            if seq and seq not in c['seqs']:
                c['seqs'].append(seq)
            return c
        c = {'label': label, 'seqs': [seq] if seq else [], 'load': load, 'tpl': None, 'failed': False}
        self.cands.append(c)
        self.by_label[label] = c
        return c

    def _add_acc(self, acc, seq=None):
        acc = acc.upper()
        if os.path.exists(os.path.join(self.tdir, f"{acc}.pdb")):     # cached file: same candidate
            return self._add_file(os.path.join(self.tdir, f"{acc}.pdb"), label=acc)
        return self._register(acc, seq, lambda a=acc: Template(a, *fetch_template(a, self.tdir), self.args))

    def _add_file(self, path, chain=None, label=None):
        stem = os.path.splitext(os.path.basename(path))[0]
        meta = os.path.join(os.path.dirname(path), f"{stem}_meta.json")
        pae = _pae_for(path)
        if label is None and os.path.exists(meta):
            label = stem                                       # AlphaFold DB file saved by this script
        if label is not None and chain is None:
            return self._register(label, None, lambda: Template(label, *fetch_template(label, self.tdir), self.args))
        try:
            st = gemmi.read_structure(path)
            chains = [ch.name for ch in st[0] if len(ch.get_polymer())]
        except Exception as e:
            warn(f"  {path}: not readable as a model ({e}); ignored")
            return None
        src = f"{os.path.basename(path)} (user-supplied{'' if pae else ', no PAE'})"
        picks = [chain] if chain else chains
        last = None
        for ch in picks:
            lab = stem if len(chains) == 1 else f"{stem}#{ch}"
            last = self._register(lab, None, lambda p=path, c=ch, l=lab, s=src:
                                  Template(l, p, pae, s, self.args, chain=c))
        return last

    def _add_spec(self, spec):
        path, chain = (spec.split('#', 1) + [None])[:2] if '#' in spec else (spec, None)
        if os.path.exists(path):
            return self._add_file(path, chain=chain)
        if re.fullmatch(r'[A-Za-z0-9]{6,10}', spec):
            return self._add_acc(spec)
        warn(f"  --template {spec}: neither a file nor a UniProt accession; ignored")
        return None

    def get(self, c):
        """Load a candidate's template (once)."""
        if c['tpl'] is None and not c['failed']:
            try:
                c['tpl'] = c['load']()
                if c['tpl'].seq not in c['seqs']:
                    c['seqs'].append(c['tpl'].seq)
            except Exception as e:
                warn(f"  {c['label']}: no usable template ({e})")
                c['failed'] = True
        return c['tpl']

    def _score(self, seq, c):
        """(identical, aligned) residues against the best of the candidate's sequences."""
        best = (0, 0)
        for tseq in c['seqs']:
            m = _align_map(seq, tseq)
            best = max(best, (sum(seq[i] == tseq[j] for i, j in m.items()), len(m)))
        return best

    def assign(self, chain_seqs):
        """{chain: Template} and assignment rows (chain, template, source,
        identity, aligned, chain coverage), one match per unique sequence."""
        pinned = self._pins(chain_seqs)
        for c in self.cands:                                   # sequences are needed to match
            if not c['seqs']:
                self.get(c)
        usable = [c for c in self.cands if c['seqs']]
        km = {c['label']: set().union(*(_kmers(q) for q in c['seqs'])) for c in usable}
        result, rows, memo = {}, [], {}
        for cid, seq in chain_seqs.items():
            if cid in pinned:
                c = pinned[cid]
                tpl = self.get(c)
                if tpl is None:
                    continue
                same, n = self._score(seq, c)
                result[cid] = tpl
                rows.append((cid, c['label'], tpl.source, same / max(1, n), n, n / len(seq), 'pinned'))
                continue
            if seq not in memo:
                ks = _kmers(seq)
                short = sorted(usable, key=lambda c: -len(ks & km[c['label']]))[:TEMPLATE_SHORTLIST]
                scored = []
                for c in short:
                    if not ks & km[c['label']]:
                        continue
                    same, n = self._score(seq, c)
                    if n >= TEMPLATE_MIN_ALIGNED and same >= TEMPLATE_MIN_IDENTITY * n:
                        scored.append((same, n, c))
                scored.sort(key=lambda x: -x[0])
                note = ''
                if len(scored) > 1 and scored[1][0] >= 0.95 * scored[0][0] and \
                        scored[1][2]['label'] != scored[0][2]['label']:
                    note = f"ambiguous: {scored[1][2]['label']} matches almost as well"
                memo[seq] = (scored[0], note) if scored else (None, '')
            best, note = memo[seq]
            if best is None:
                rows.append((cid, '', '', 0.0, 0, 0.0, 'no template'))
                continue
            same, n, c = best
            tpl = self.get(c)
            if tpl is None:
                rows.append((cid, c['label'], '', 0.0, 0, 0.0, 'failed to load'))
                continue
            result[cid] = tpl
            rows.append((cid, c['label'], tpl.source, same / n, n, n / len(seq), note))
        self._log(rows)
        return result, rows

    def _pins(self, chain_seqs):
        """--template-map: lines 'CHAINS TEMPLATE'; CHAINS is a comma list of chain IDs or
        shell patterns (A*, ?1), TEMPLATE an accession or MODEL[#CHAIN]."""
        import fnmatch
        pins = {}
        if not self.args.template_map:
            return pins
        with open(self.args.template_map) as fh:
            for ln in fh:
                ln = re.sub(r'(^|\s)#.*$', '', ln).strip()        # comments; MODEL#CHAIN is kept
                if not ln:
                    continue
                parts = ln.split()
                if len(parts) != 2:
                    warn(f"  --template-map: cannot read '{ln}' (expected: CHAINS TEMPLATE)")
                    continue
                c = self._add_spec(parts[1])
                if c is None:
                    continue
                for pat in parts[0].split(','):
                    for cid in chain_seqs:
                        if fnmatch.fnmatchcase(cid, pat):
                            pins[cid] = c
        return pins

    def _log(self, rows):
        groups = {}
        for cid, lab, src, ident, n, cov, note in rows:
            groups.setdefault((lab, note), []).append((cid, ident, n, cov))
        log(f"  template assignment ({len(rows)} chain(s) with missing residues, {len(self.cands)} candidate(s)):")
        for (lab, note), v in sorted(groups.items(), key=lambda kv: kv[0][0]):
            ids = [x[0] for x in v]
            shown = ','.join(ids[:8]) + (f",... ({len(ids)} chains)" if len(ids) > 8 else '')
            if lab:
                log(f"    {lab:22s} <- {shown}: identity {min(x[1] for x in v):.0%}, "
                    f"{min(x[2] for x in v)} aligned, chain coverage {min(x[3] for x in v):.0%}"
                    f"{f'  [{note}]' if note else ''}")
            else:
                log(f"    {'(none: random coil)':22s} <- {shown}")
        for (lab, note), v in groups.items():
            if note and note.startswith('ambiguous'):
                warn(f"  {lab}: {note} (pin chains with --template-map if needed)")


ASSIGNMENT_FIELDS = ('chain', 'template', 'source', 'identity', 'aligned_residues', 'chain_coverage', 'note')


def write_assignment(rows, path):
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(ASSIGNMENT_FIELDS)
        for cid, lab, src, ident, n, cov, note in rows:
            w.writerow([cid, lab, src, f"{ident:.3f}", n, f"{cov:.3f}", note])


def apply_templates(structure, segments_by_chain, chain_info, cif_path, args):
    """Copy (A) and block (B) assignment; returns (segments_by_chain, rigid) where
    rigid lists every rigid group instance: (chain, domain id, residue numbers,
    source, mean pLDDT). The structure is modified in place (copied residues)."""
    log("\n[Templates] predicted models for the missing parts")
    model = structure[0]
    need = [cid for cid, segs in segments_by_chain.items() if segs and cid in chain_info]
    pool = TemplatePool(args, cif_path)
    assigned, assignment = pool.assign({cid: chain_info[cid]['seq'] for cid in need})
    if not assigned:
        warn("  no template for any chain with missing residues: building random coils")
        return segments_by_chain, [], assignment
    maps = {}
    for tpl in {id(t): t for t in assigned.values()}.values():
        try:
            log(f"  {tpl.acc}: template {tpl.source}")
            log(f"  {tpl.acc}: {len(tpl.nums)} residues, {len(tpl.groups)} rigid group(s): " +
                ('; '.join(f"D{k + 1} {_ranges(g)} (pLDDT {p:.0f})" for k, (g, p) in
                           enumerate(zip(tpl.groups, tpl.group_plddt))) or 'none'))
        except Exception as e:
            warn(f"  {tpl.acc}: unusable ({e}); its chains are built as random coils")
            assigned = {c: t for c, t in assigned.items() if t is not tpl}

    rigid = []
    copied = {}                       # cid -> {tidx: residue id}
    new_runs = []                     # (cid, first tidx, last tidx, atoms) copied so far
    xyz, res_serial, serial_of = [], [], {}
    for ch in model:
        for r in ch:
            serial_of[(ch.id, r.id)] = len(serial_of)
            for a in r:
                if a.element not in ('H', 'D'):
                    xyz.append(a.get_coord())
                    res_serial.append(serial_of[(ch.id, r.id)])
    bg_tree, res_serial = cKDTree(np.array(xyz, float)), np.array(res_serial, int)
    del xyz
    n_copied = n_rejected = 0
    for cid, segs in segments_by_chain.items():
        info = chain_info.get(cid)
        if info is None or not segs:
            continue
        tpl = assigned.get(cid)
        if tpl is None:
            continue
        key = (info['seq'], tpl.acc)
        if key not in maps:
            maps[key] = {t: tpl.nums[q] for t, q in _align_map(info['seq'], tpl.seq).items()}
        tmap = maps[key]
        info['template'], info['tmap'] = tpl, tmap
        inv = {v: k for k, v in tmap.items()}
        res_of = {t: rid for rid, t in info['res_tidx'].items()}
        chain = model[cid]
        missing = {}                  # tidx -> (segment, position)
        for sg in segs:
            if sg.tidx0 is not None:
                for k in range(len(sg.aa1_list)):
                    missing[sg.tidx0 + k] = (sg, k)
        info['copied'] = copied.setdefault(cid, {})
        info['anchored'] = set()
        for gi, group in enumerate(tpl.groups):
            gt = sorted(inv[n] for n in group if n in inv)
            anchors = [t for t in gt if t in res_of and 'CA' in chain[res_of[t]]
                       and info['seq'][t] == tpl.res[tmap[t]]['aa'] and 'CA' in tpl.res[tmap[t]]['atoms']]
            miss = [t for t in gt if t in missing]
            if len(anchors) >= args.min_anchor:
                info['anchored'].add(gi)          # never placed as a free block
            if not miss or len(anchors) < args.min_anchor:
                continue
            P = np.array([tpl.res[tmap[t]]['atoms']['CA'] for t in anchors])
            Q = np.array([chain[res_of[t]]['CA'].get_coord() for t in anchors], float)
            R, tr, rmsd = _kabsch(P, Q)
            if rmsd > args.template_rmsd:
                warn(f"  {cid}: D{gi + 1} fits its {len(anchors)} resolved residues with RMSD {rmsd:.1f} A "
                     f"> --template-rmsd: its missing residues are built as coil")
                continue
            # contiguous runs of missing residues of this group
            runs, cur = [], []
            for t in miss:
                if cur and t != cur[-1] + 1:
                    runs.append(cur)
                    cur = []
                cur.append(t)
            if cur:
                runs.append(cur)
            anchor_set = set(anchors)
            for run in runs:
                # the domain fit, and a local fit on the resolved flanks of this run:
                # whichever makes the peptide bonds at its ends fit
                fits = [(R, tr)]
                flank = [t for t in list(range(run[0] - JUNCTION_FLANK, run[0])) +
                         list(range(run[-1] + 1, run[-1] + 1 + JUNCTION_FLANK)) if t in anchor_set]
                fl = [(t, n) for t in flank for n in ('N', 'CA', 'C')
                      if n in tpl.res[tmap[t]]['atoms'] and n in chain[res_of[t]]]
                if len(fl) >= 9:
                    fits.append(_kabsch(np.array([tpl.res[tmap[t]]['atoms'][n] for t, n in fl]),
                                        np.array([chain[res_of[t]][n].get_coord() for t, n in fl], float))[:2])

                def place(Rf, tf):
                    out = {}
                    for t in run:
                        a = tpl.res[tmap[t]]
                        same = info['seq'][t] == a['aa']
                        names = list(a['atoms']) if same else [n for n in a['atoms'] if n in BACKBONE]
                        out[t] = {n: (a['atoms'][n] @ Rf.T + tf, a['elem'][n]) for n in names}
                    return out

                def atom_of(t, name):   # existing (resolved or already copied) or this run's atom
                    if t in atoms:
                        return atoms[t][name][0] if name in atoms[t] else None
                    rid = res_of.get(t, info['copied'].get(t))
                    if rid is None or rid not in chain or name not in chain[rid]:
                        return None
                    return chain[rid][name].get_coord()

                def cn(ta, tb):   # C(ta) - N(tb) distance, None if either is unknown
                    ca, nb = atom_of(ta, 'C'), atom_of(tb, 'N')
                    return None if ca is None or nb is None else float(np.linalg.norm(ca - nb))

                def junction_error():
                    e = [abs(d - PEPTIDE_CN) for d in (cn(run[0] - 1, run[0]), cn(run[-1], run[-1] + 1))
                         if d is not None]
                    return max(e) if e else 0.0
                best = None
                for Rf, tf in fits:
                    atoms = place(Rf, tf)
                    err = junction_error()
                    if best is None or err < best[0]:
                        best = (err, atoms)
                atoms = best[1]
                # an end that does not fit gives up JUNCTION_TRIM residues at once: the
                # builder needs that many to close the gap with sound geometry
                for end in (0, 1):
                    if not run:
                        break
                    d = cn(run[0] - 1, run[0]) if end == 0 else cn(run[-1], run[-1] + 1)
                    if d is not None and abs(d - PEPTIDE_CN) > JUNCTION_TOL:
                        cut, run = (run[:JUNCTION_TRIM], run[JUNCTION_TRIM:]) if end == 0 else \
                            (run[-JUNCTION_TRIM:], run[:-JUNCTION_TRIM])
                        for t in cut:
                            atoms.pop(t, None)
                if not run:
                    n_rejected += 1
                    continue
                pts = np.array([x for t in run for x, _ in atoms[t].values()])
                bb = np.array([n in BACKBONE for t in run for n in atoms[t]])
                own = {serial_of[(cid, res_of[t])] for t in (run[0] - 1, run[-1] + 1) if t in res_of}
                d, j = bg_tree.query(pts, k=8, distance_upper_bound=COPY_CLASH_BACKBONE)
                hit = np.isfinite(d)
                jj = np.where(hit, j, 0)
                hit &= ~np.isin(res_serial[jj], list(own))          # bonded neighbours at the junctions
                bad = bool((hit & (bb[:, None] | (d < COPY_CLASH_ANY))).any())
                for c2, a2, b2, pts2 in new_runs:
                    if bad:
                        break
                    if c2 == cid and (b2 + 1 == run[0] or run[-1] + 1 == a2):
                        continue                                    # bonded to this run
                    dn, _ = cKDTree(pts2).query(pts, k=1, distance_upper_bound=COPY_CLASH_BACKBONE)
                    bad = bool(((dn < COPY_CLASH_BACKBONE) & bb).any() or (dn < COPY_CLASH_ANY).any())
                if bad:
                    n_rejected += 1
                    continue
                for t in run:
                    sg, k = missing[t]
                    r = BioResidue((' ', sg.start_resnum + k, ' '), aa3(info['seq'][t]), ' ')
                    for n, (x, el) in atoms[t].items():
                        r.add(BioAtom(n, np.asarray(x, 'f'), 0.0, 1.0, ' ', f' {n:<3}' if len(n) < 4 else n, 0,
                                      element=el))
                    chain.add(r)
                    info['copied'][t] = r.id
                new_runs.append((cid, run[0], run[-1], pts))
                n_copied += len(run)
        sort_chain_residues(chain)
    if n_copied or n_rejected:
        log(f"  copied {n_copied} residue(s) from superposed templates; {n_rejected} run(s) left to the builder "
            f"(junction or clash)")

    # recompute segments around the copied residues, then mark the blocks (B)
    out = {}
    for cid, segs in segments_by_chain.items():
        info = chain_info.get(cid, {})
        done = info.get('copied', {})
        new = []
        for sg in segs:
            if not done or sg.tidx0 is None:
                new.append(sg)
                continue
            prev, run, start = sg.prev_id, [], None
            for k, aa in enumerate(sg.aa1_list):
                t = sg.tidx0 + k
                if t in done:
                    if run:
                        new.append(MissingSeg(cid, run, prev, done[t], start))
                        run = []
                    prev = done[t]
                else:
                    if not run:
                        start = t
                    run.append(aa)
            if run:
                new.append(MissingSeg(cid, run, prev, sg.next_id, start))
        out[cid] = new
        tpl = info.get('template')
        if tpl is None:
            continue
        tmap = info['tmap']
        inv = {v: k for k, v in tmap.items()}
        res_of = {t: rid for rid, t in info['res_tidx'].items()}
        for gi, group in enumerate(tpl.groups):
            gt = set(inv[n] for n in group if n in inv)
            present = sorted(res_of[t][1] for t in gt if t in res_of) + \
                sorted(done[t][1] for t in gt if t in done)
            if present:
                src = 'crystal+template' if any(t in done for t in gt) else 'crystal'
                rigid.append((cid, f"{tpl.acc}:D{gi + 1}", sorted(present), src, tpl.group_plddt[gi], tpl.source))
            if gi in info.get('anchored', ()):
                continue                 # belongs to a resolved domain: copied, or left as coil
            for sg in new:
                if sg.tidx0 is None:
                    continue
                n = len(sg.aa1_list)
                lo = BLOCK_FLANK if sg.prev_id is not None else 0
                hi = n - (BLOCK_FLANK if sg.next_id is not None else 0)
                ks = [k for k in range(max(lo, 0), hi) if sg.tidx0 + k in gt]
                runs, cur = [], []
                for k in ks:
                    if cur and k != cur[-1] + 1:
                        runs.append(cur)
                        cur = []
                    cur.append(k)
                if cur:
                    runs.append(cur)
                for run in runs:
                    if len(run) < args.min_domain:
                        continue
                    blk = {'domain': f"{tpl.acc}:D{gi + 1}", 'nums': [], 'atoms': {}, 'elem': {}, 'pack': set()}
                    for k in run:
                        t, num = sg.tidx0 + k, sg.start_resnum + k
                        a = tpl.res[tmap[t]]
                        same = sg.aa1_list[k] == a['aa']
                        names = [x for x in a['atoms'] if same or x in BACKBONE]
                        if not all(x in a['atoms'] for x in ('N', 'CA', 'C')):
                            blk = None
                            break
                        blk['nums'].append(num)
                        blk['atoms'][num] = {x: a['atoms'][x] for x in names}
                        blk['elem'][num] = {x: a['elem'][x] for x in names}
                        if not same:
                            blk['pack'].add(num)
                    if blk is None:
                        continue
                    sg.blocks.append(blk)
                    rigid.append((cid, blk['domain'], list(blk['nums']), 'template', tpl.group_plddt[gi], tpl.source))
    n_blocks = sum(len(sg.blocks) for v in out.values() for sg in v)
    if n_blocks:
        log(f"  {n_blocks} rigid block(s) to place inside missing segments")
    return out, rigid, assignment


def write_rigid_report(rigid, structure, path, unique_ids):
    """CSV + log of the rigid bodies per PSF-style segment P001, P002, ... (the
    chain order of the output file), in createRigidSegments syntax (HyresBuilder);
    returns the CSV rows as dicts."""
    order = {cid: k + 1 for k, cid in enumerate(unique_ids)}
    rows = sorted(((order.get(c, 0), c, dom, nums, src, pl, tp) for c, dom, nums, src, pl, tp in rigid),
                  key=lambda r: (r[0], r[2], min(r[3])))
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['segment', 'unique_chain_id', 'domain', 'residues', 'n_residues', 'source', 'mean_plddt',
                    'template'])
        for k, c, dom, nums, src, pl, tp in rows:
            w.writerow([f"P{k:03d}", c, dom, _ranges(nums), len(nums), src, f"{pl:.1f}", tp])
    groups = {}
    for k, c, dom, nums, src, pl, tp in rows:
        groups.setdefault((dom, _ranges(nums), src), []).append(k)
    log(f"  rigid bodies ({len(rows)}) per segment written to {path}; templates: "
        + '; '.join(sorted({f"{dom.split(':')[0]} = {tp}" for _, _, dom, _, _, _, tp in rows})))
    log("  as createRigidSegments arguments:")
    for (dom, rng, src), ks in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        segs = _ranges(ks).replace(',', ' ').split()
        seg_txt = ','.join('-'.join(f"P{int(x):03d}" for x in s.split('-')) for s in segs)
        log(f"    {dom:12s} [{src}] residues=\"{rng}\", segments=\"{seg_txt}\"")
    return [{'segment': f"P{k:03d}", 'unique_chain_id': c, 'domain': dom, 'residues': _ranges(nums),
             'n_residues': len(nums), 'source': src, 'mean_plddt': round(pl, 1), 'template': tp}
            for k, c, dom, nums, src, pl, tp in rows]
