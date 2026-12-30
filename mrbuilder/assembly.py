"""Phase 1: biological assembly and alignment from an mmCIF."""

import csv
import os
import urllib.request

import gemmi

from ._log import log, warn
from .alignment import _ali_chains
from .structure_io import CHAIN_ID_POOL, PDB_MAX_ATOMS, chain_ids_for


RCSB_CIF_URL = "https://files.rcsb.org/download/{pdb_id}.cif"


def download_cif(pdb_id, outdir):
    path = os.path.join(outdir, f"{pdb_id.lower()}.cif")
    if not os.path.exists(path):
        log(f"[Phase 1] downloading {pdb_id} from RCSB")
        urllib.request.urlretrieve(RCSB_CIF_URL.format(pdb_id=pdb_id.lower()), path)
    return path


def _gemmi_three_to_one(code):
    info = gemmi.find_tabulated_residue(code)
    if info is not None and info.one_letter_code.isalpha():
        return info.one_letter_code.upper()
    return 'X'


def list_assemblies(st):
    if not st.assemblies:
        log("No biological assemblies defined.")
    for a in st.assemblies:
        log(f"- assembly '{a.name}' ({a.oligomeric_details or 'n/a'})"
            f"{'  [author-defined]' if a.author_determined else ''}")


def collect_full_sequences(st):
    table = {}
    for chain in st[0]:
        polymer = chain.get_polymer()
        if not len(polymer):
            continue
        entity = st.get_entity_of(polymer)
        if entity is None or not entity.full_sequence:
            continue
        table[chain.name] = (list(entity.full_sequence), entity.polymer_type)
    return table


def assign_unique_labels(model):
    origin, counts = {}, {}
    for chain in model:
        original = chain.name
        n = counts.get(original, 0) + 1
        label = original if n == 1 else f"{original}-{n}"
        while label in origin:
            n += 1
            label = f"{original}-{n}"
        counts[original] = n
        chain.name = label
        origin[label] = original
    return origin


def load_structure_for_pdb_id(cif_path, assembly_id=None, use_assembly=True):
    st = gemmi.read_structure(cif_path)
    st.setup_entities()
    st.assign_label_seq_id()
    seq_table = collect_full_sequences(st)
    if not use_assembly or not st.assemblies:
        if use_assembly:
            warn("  no assemblies defined in the mmCIF; using the ASU")
        return st, seq_table, assign_unique_labels(st[0]), None

    available = [a.name for a in st.assemblies]
    if assembly_id is None:
        auth = [a.name for a in st.assemblies if a.author_determined]
        assembly_id = auth[0] if auth else available[0]
    elif assembly_id not in available:
        warn(f"  assembly '{assembly_id}' not found; using '{available[0]}'")
        assembly_id = available[0]
    st.transform_to_assembly(assembly_id, gemmi.HowToNameCopiedChain.Dup)
    return st, seq_table, assign_unique_labels(st[0]), assembly_id


def build_gapped_sequences(st, seq_table, origin, nucleic_mode='copy'):
    scoring = gemmi.AlignmentScoring()
    chain_order, observed, full, drop = [], {}, {}, []
    for chain in st[0]:
        key = origin.get(chain.name, chain.name)
        if key not in seq_table:
            continue
        full_sequence, ptype = seq_table[key]
        if ptype not in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD):
            if nucleic_mode == 'drop' and ptype in (gemmi.PolymerType.Dna, gemmi.PolymerType.Rna,
                                                    gemmi.PolymerType.DnaRnaHybrid):
                drop.append(chain.name)
            elif ptype in (gemmi.PolymerType.Dna, gemmi.PolymerType.Rna, gemmi.PolymerType.DnaRnaHybrid):
                n_missing = len(full_sequence) - len({r.label_seq for r in chain.get_polymer()} - {None})
                if n_missing > 0:
                    warn(f"  chain {chain.name}: {n_missing} missing nucleotide(s) NOT built "
                         f"(MRBuilder builds protein only; the resolved ones are kept)")
            continue
        polymer = chain.get_polymer()
        res = gemmi.align_sequence_to_polymer(full_sequence, polymer, ptype, scoring)
        fg = res.add_gaps("".join(_gemmi_three_to_one(c) for c in full_sequence), 1)
        og = res.add_gaps("".join(_gemmi_three_to_one(r.name) for r in polymer), 2)
        if len(fg) != len(og) or not og.replace('-', ''):
            continue
        chain_order.append(chain.name)
        observed[chain.name], full[chain.name] = og, fg
    return chain_order, observed, full, drop


def prepare_from_pdb_id(pdb_id, workdir, assembly_id=None, asu=False, nucleic_mode='copy',
                        cif_path=None, list_only=False):
    os.makedirs(workdir, exist_ok=True)
    cif_path = cif_path or download_cif(pdb_id, workdir)
    if list_only:
        list_assemblies(gemmi.read_structure(cif_path))
        return None, None, None, None

    st, seq_table, origin, used_asm = load_structure_for_pdb_id(cif_path, assembly_id, not asu)
    chain_order, obs, full, drop = build_gapped_sequences(st, seq_table, origin, nucleic_mode)
    for name in drop:
        st[0].remove_chain(name)
    if not chain_order:
        raise ValueError(f"{pdb_id}: no protein chain with a usable entity sequence.")

    model = st[0]
    n_atoms = sum(len(r) for ch in model for r in ch)
    big = len(model) > len(CHAIN_ID_POOL) or n_atoms > PDB_MAX_ATOMS
    id_map, rename = {}, {}
    for chain, new_id in zip(model, chain_ids_for(len(model))):
        id_map[new_id], rename[chain.name] = chain.name, new_id
        chain.name = new_id
    order = [rename[c] for c in chain_order]

    tag = f"{pdb_id}_{'asu' if asu else 'assembly'}"
    if big:
        # > 62 chains: work in mmCIF with unique IDs (label_asym_id = auth_asym_id
        # so every reader agrees on chain identity); the final PDB recycles IDs
        log(f"[Phase 1] {len(model)} chains / {n_atoms} atoms exceed what a PDB file can hold "
            f"(62 chain IDs, {PDB_MAX_ATOMS} atoms): writing the assembly as mmCIF")
        for chain in model:
            for res in chain:
                res.subchain = chain.name
        pdb_path = os.path.join(workdir, f"{tag}.cif")
        st.make_mmcif_document().write_file(pdb_path)
    else:
        pdb_path = os.path.join(workdir, f"{tag}.pdb")
        st.write_pdb(pdb_path)

    ali_path = os.path.join(workdir, f"{tag}_alignment.ali")
    with open(ali_path, 'w') as fh:
        fh.write(f">P1;{tag}_template\nstructureX:{tag}_template:FIRST:@:END:@::::\n")
        fh.write(_ali_chains([obs[c] for c in chain_order]) + "\n\n")
        fh.write(f">P1;{tag}_target\nsequence:{tag}_target::::::::\n")
        fh.write(_ali_chains([full[c] for c in chain_order]) + "\n\n")

    author_map = {new_id: origin.get(old, old) for new_id, old in id_map.items()}   # e.g. 'A-2' -> 'A'
    map_path = os.path.join(workdir, f"{pdb_id}_chain_map.csv")
    with open(map_path, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['pdb_chain_id', 'original_label', 'author_chain_id', 'role'])
        for new_id, old in sorted(id_map.items()):
            w.writerow([new_id, old, author_map[new_id], 'modeled (protein)' if new_id in order else 'passthrough'])

    log(f"[Phase 1] {'ASU' if asu or used_asm is None else 'assembly ' + used_asm}: "
        f"{len(model)} chain(s), {len(order)} protein chain(s) modeled")
    log(f"[Phase 1] wrote {pdb_path}\n[Phase 1] wrote {ali_path}\n[Phase 1] wrote {map_path}")
    return pdb_path, ali_path, order, author_map
