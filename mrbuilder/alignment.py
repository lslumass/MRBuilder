"""MODELLER-style .ali files and the missing segments they describe."""

from ._log import warn
from .constants import AA3TO1
from .structure_io import default_polymer_chain_ids, is_polymer_residue


class AliRecord:
    def __init__(self, code, kind, seq):
        self.code, self.kind, self.seq = code, kind, seq


def parse_ali(path):
    records, lines = {}, open(path).read().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith('>P1;'):
            code = lines[i][4:].strip()
            kind = lines[i + 1].split(':')[0].strip() if i + 1 < len(lines) else ''
            i += 2
            chunks = []
            while i < len(lines) and not lines[i].startswith('>P1;'):
                chunks.append(lines[i].strip())
                i += 1
            records[code] = AliRecord(code, kind, ''.join(chunks).rstrip('*'))
        else:
            i += 1
    return records


def pick_template_and_target(records):
    template = target = None
    for rec in records.values():
        if rec.kind.lower().startswith('structure') and template is None:
            template = rec
        elif rec.kind.lower().startswith('sequence') and target is None:
            target = rec
    if template is None or target is None:
        vals = list(records.values())
        if len(vals) != 2:
            raise ValueError("Could not identify template/target in the .ali: expected one 'structure' "
                             "and one 'sequence' record.")
        template, target = vals
    return template, target


class MissingSeg:
    """A run of missing residues. prev_id / next_id are Bio.PDB residue ids
    (hetflag, number, icode) of the flanking resolved residues (None at a terminus)."""

    def __init__(self, chain_id, aa1_list, prev_id, next_id, tidx0=None):
        self.chain_id, self.aa1_list = chain_id, list(aa1_list)
        self.prev_id, self.next_id = prev_id, next_id
        self.tidx0 = tidx0      # index of the first residue in the full (target) sequence
        self.blocks = []        # rigid bodies from a template (--missing-model template)
        if prev_id is not None:
            self.start_resnum = prev_id[1] + 1
        elif next_id is not None:
            # N-terminal: count straight back from the anchor, never renumber
            # (0 / negative numbers are written as-is).
            self.start_resnum = next_id[1] - len(self.aa1_list)
        else:
            self.start_resnum = 1

    @property
    def kind(self):
        if self.prev_id is None and self.next_id is None:
            return 'unanchored'
        if self.prev_id is None:
            return 'N-tail'
        if self.next_id is None:
            return 'C-tail'
        return 'loop'

    def label(self):
        end = self.start_resnum + len(self.aa1_list) - 1
        return f"{self.chain_id}:{self.kind} {self.start_resnum}..{end} ({len(self.aa1_list)} aa)"


def build_missing_segments(structure, template_rec, target_rec, chain_ids=None, info=None):
    """Missing segments per chain. info (dict, optional) is filled per chain
    with the full target sequence and the target index of every resolved residue."""
    tmpl_chains = template_rec.seq.split('/')
    tgt_chains = target_rec.seq.split('/')
    if len(tmpl_chains) != len(tgt_chains):
        raise ValueError("Template and target have different chain counts in .ali")

    model = structure[0]
    chain_ids = chain_ids or default_polymer_chain_ids(model)
    out = {}
    for idx, cid in enumerate(chain_ids):
        if idx >= len(tmpl_chains):
            break
        tstr, gstr = tmpl_chains[idx], tgt_chains[idx]
        if len(tstr) != len(gstr):
            raise ValueError(f"Chain {cid}: template/target length mismatch in .ali")
        resolved = [r for r in model[cid] if is_polymer_residue(r)]
        it = iter(resolved)
        cur = next(it, None)
        segs, pending, prev_id, mismatches = [], [], None, 0
        tidx, t0, res_tidx = -1, None, {}
        for t_ch, g_ch in zip(tstr, gstr):
            if g_ch == '-':
                if t_ch != '-':          # residue present in PDB but not in target
                    cur = next(it, None)
                continue
            tidx += 1
            if t_ch != '-':
                if cur is None:
                    raise ValueError(f"Chain {cid}: .ali lists more resolved residues than the PDB has")
                if AA3TO1.get(cur.get_resname(), 'X') != t_ch.upper() and t_ch.upper() != 'X':
                    mismatches += 1
                if pending:
                    segs.append(MissingSeg(cid, pending, prev_id, cur.id, t0))
                    pending = []
                res_tidx[cur.id] = tidx
                prev_id = cur.id
                cur = next(it, None)
            else:
                if not pending:
                    t0 = tidx
                pending.append(g_ch)
        if pending:
            segs.append(MissingSeg(cid, pending, prev_id, None, t0))
        if info is not None:
            info[cid] = {'seq': gstr.replace('-', '').upper(), 'res_tidx': res_tidx}
        if mismatches:
            warn(f"  WARNING: chain {cid}: {mismatches} template residue(s) differ from the PDB residue names")
        out[cid] = segs
    return out


def _ali_chains(seqs):
    """Alignment record body: one chain per line ('/' ends each chain, '*' the record)."""
    return "/\n".join(seqs) + "*"
