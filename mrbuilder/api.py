"""Python interface: build() runs the whole pipeline, relax() only Phase 4."""

import dataclasses
import os
import time
from typing import Dict, List, Optional

from ._log import log, one_blas_thread, progress
from .alignment import build_missing_segments, parse_ali, pick_template_and_target
from .assembly import prepare_from_pdb_id
from .complete import complete_missing_atoms, needs_completion, repair_backbone_oxygens, report_loop_closure
from .config import Config
from .constants import REPORT_TOL
from .relaxation import relax_clashes
from .schedule import build_segments
from .structure_io import is_cif, read_bio, write_bio, write_final_pdb
from .templates import ASSIGNMENT_FIELDS, apply_templates, write_assignment, write_rigid_report


@dataclasses.dataclass
class BuildResult:
    """What :func:`build` wrote and what it found.

    Attributes
    ----------
    model : str
        Path of the filled structure.
    model_unique_ids : str
        Path of the mmCIF with one unique ID per chain.
    chain_ids : str or None
        CSV file relating output order, unique chain ID and deposited chain ID.
    alignment : str
        The ``.ali`` file that was used.
    segments : list of dict
        One entry per built loop or tail: worst backbone overlap, side-chain
        overlap left and loop-closure error, in Angstrom, before relaxation.
    flagged : list of dict
        The entries of ``segments`` with an overlap or a closure gap left
        before relaxation.
    rigid_bodies : list of dict
        Template mode: the rigid domains per chain (``segment`` P001, P002, ...
        in output order, ``residues``, ``source``, ``mean_plddt``, ``template``).
    template_assignment : list of dict
        Template mode: which model was used for which chain.
    seconds : float
        Wall time of the build.
    """
    model: str                                 # the filled structure
    model_unique_ids: str                      # mmCIF with one unique ID per chain
    chain_ids: Optional[str]                   # CSV: output order, unique ID, author ID
    alignment: str                             # the .ali that was used
    segments: List[Dict]                       # per built segment: overlaps and closure
    flagged: List[Dict]                        # those with an overlap or closure gap left before relaxation
    rigid_bodies: List[Dict]                   # template mode: rigid bodies per segment P001, P002, ...
    template_assignment: List[Dict]            # template mode: which chain uses which model
    seconds: float


def build(pdb_id=None, *, pdb=None, ali=None, cif=None, chains=None, out=None, workdir='.', config=None,
          verbose=True, **options):
    """Build the missing residues of a structure.

    Give either a PDB ID, or your own ``pdb`` file with a matching ``ali`` and
    an output path ``out``.

    With ``jobs`` > 1 worker processes are started, so a script must call this
    under ``if __name__ == "__main__":``.

    Parameters
    ----------
    pdb_id : str, optional
        PDB ID. The mmCIF is downloaded (unless ``cif`` is given), the
        biological assembly is expanded and the alignment is written from the
        sequence of the entry.
    pdb : path, optional
        Your own structure (PDB or mmCIF), used as it is. Needs ``ali`` and ``out``.
    ali : path, optional
        MODELLER-style alignment for ``pdb``: a template record with ``-`` for
        each missing residue and a target record with the full sequence.
    cif : path, optional
        Local mmCIF of the entry, used instead of downloading. With your own
        ``pdb`` it is only read for the UniProt accessions (template mode).
    chains : list of str or str, optional
        Chain IDs in the order of the alignment (default: the protein chains
        in file order). A string is split at commas.
    out : path, optional
        Output structure. Default ``<pdbid>_assembly_filled.pdb`` (``_asu_``
        with ``asu=True``) in ``workdir``. An ``.cif`` name writes mmCIF only.
    workdir : path
        Folder for downloads, the assembly, the alignment and templates.
    config : Config, optional
        Settings; it is not modified.
    verbose : bool
        Print progress.
    **options
        Any field of :class:`~mrbuilder.config.Config`, overriding ``config``,
        e.g. ``build("6CT0", missing_model="template", jobs=16)``.

    Returns
    -------
    BuildResult
    """
    cfg = dataclasses.replace(config or Config(), **options)       # never modifies the caller's config
    pdb, ali, cif, out = (os.fspath(x) if x is not None else None for x in (pdb, ali, cif, out))
    workdir = os.fspath(workdir)
    if pdb_id and (pdb or ali):
        raise ValueError("give either a PDB ID, or both pdb and ali")
    if not pdb_id and not (pdb and ali):
        raise ValueError("provide a PDB ID, or both pdb and ali")
    if not pdb_id and not out:
        raise ValueError("out is required with your own pdb and ali")
    if isinstance(chains, str):
        chains = chains.split(',')
    with progress(verbose):
        return _run(pdb_id, pdb, ali, cif, chains, out, workdir, cfg)


def relax(structure, out, scope='local', sigma=2.7, detect=2.5, k=1000.0, shell=1, verbose=True):
    """Phase 4 alone: remove close contacts of an existing structure.

    A soft-core minimisation that keeps the covalent geometry; heavy atoms
    only. Every residue is treated as deposited, so the atoms that move are
    held near their positions.

    Parameters
    ----------
    structure : path
        Structure to relax (PDB or mmCIF).
    out : path
        Output file.
    scope : {'local', 'all'}
        ``local``: only residues in a close contact (and ``shell`` neighbours
        along the chain) move. ``all``: every atom moves.
    sigma : float
        Radius of the soft repulsion, Angstrom.
    detect : float
        Distance below which two atoms count as a close contact, Angstrom.
    k : float
        Positional restraint, kJ/mol/nm^2.
    shell : int
        Sequence neighbours of a residue in a contact that may also move.
    verbose : bool
        Print progress.

    Returns
    -------
    str
        The output path.
    """
    if scope not in ('local', 'all'):
        raise ValueError("scope must be 'local' or 'all'")
    with progress(verbose):
        relax_clashes(os.fspath(structure), os.fspath(out), scope=scope, sigma=sigma, detect=detect, k_pos=k,
                      shell=shell)
        log(f"Wrote {out}")
    return os.fspath(out)


def _run(pdb_id, pdb, ali, cif, chain_ids, out, workdir, args):
    t_all = time.time()

    # ---------------- Phase 1
    author_map = None
    if pdb_id:
        pdb_id = pdb_id.upper()
        log("[Phase 1] Building assembly and alignment")
        pdb_path, ali_path, chain_ids, author_map = prepare_from_pdb_id(
            pdb_id, workdir, args.assembly_id, args.asu, args.nucleic_mode, cif_path=cif)
        out_path = out or os.path.join(workdir, f"{pdb_id.lower()}_{'asu' if args.asu else 'assembly'}_filled.pdb")
        cif = cif or os.path.join(workdir, f"{pdb_id.lower()}.cif")
    else:
        pdb_path, ali_path, out_path = pdb, ali, out
        log("[Phase 1] Skipped (own structure and alignment)")

    structure = read_bio(pdb_path, 'input')
    template_rec, target_rec = pick_template_and_target(parse_ali(ali_path))
    chain_info = {}
    segments = build_missing_segments(structure, template_rec, target_rec, chain_ids, info=chain_info)
    counts = {k: sum(s.kind == k for v in segments.values() for s in v) for k in ('loop', 'N-tail', 'C-tail')}
    log(f"  gaps: {counts['loop']} internal loop(s), {counts['N-tail']} N-tail(s), {counts['C-tail']} C-tail(s)")

    out_dir = os.path.dirname(os.path.abspath(out_path))
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(out_path))[0]
    # Intermediate files are always mmCIF (no 62-chain / 99,999-atom limits);
    # the final PDB is written at the end by write_final_pdb.
    ext = '.cif'
    final_path = out_path
    if not is_cif(out_path):
        final_path = os.path.join(out_dir, stem + '_unique_ids' + ext)
        if author_map is None:
            author_map = {}          # own structure: keep the input chain IDs
    completed_pdb = os.path.join(out_dir, stem + '_completed' + ext)

    # ---------------- templates for the missing parts (optional)
    rigid, assignment, templated = [], [], None
    if args.missing_model == 'template':
        if args.template_dir is None:
            args.template_dir = os.path.join(workdir, 'templates')
        n_before = sum(1 for _ in structure.get_residues())
        segments, rigid, assignment = apply_templates(structure, segments, chain_info, cif, args)
        if assignment:
            write_assignment(assignment, os.path.join(out_dir, stem + '_template_assignment.csv'))
        if sum(1 for _ in structure.get_residues()) != n_before:
            templated = os.path.join(out_dir, stem + '_templated' + ext)
            write_bio(structure, templated)
            structure = read_bio(templated, 'input')
            pdb_path = templated

    # ---------------- Phase 2
    if needs_completion(structure):
        added_O = complete_missing_atoms(pdb_path, segments, completed_pdb, seed=args.seed,
                                         crop=not args.no_crop, margin=args.crop_margin)
        n_fix, n_drop = repair_backbone_oxygens(completed_pdb, added_O)
        if n_fix or n_drop:
            log(f"  rebuilt {n_fix} PDBFixer-placed backbone O in the peptide plane"
                f"{f'; {n_drop} O next to a gap left to Phase 3' if n_drop else ''}")
    else:
        log("\n[Phase 2] Skipped: no deposited residue is missing heavy atoms")
        completed_pdb = pdb_path          # Phase 3 reads the Phase-1 file directly

    # ---------------- Phase 3
    built_pdb = os.path.join(out_dir, stem + '_unrelaxed' + ext) if args.relax != 'none' else final_path
    with one_blas_thread():
        report, final, built_segs = build_segments(completed_pdb, segments, built_pdb, args)
    loops = [s for s in built_segs if s.kind == 'loop']
    bad_loops = report_loop_closure(final, loops)
    if not args.keep_intermediate:
        for tmp in {completed_pdb if completed_pdb != pdb_path else None, templated} - {None}:
            if os.path.exists(tmp):
                os.remove(tmp)
    rigid_rows = []
    if args.missing_model == 'template' and rigid:
        rigid_rows = write_rigid_report(rigid, final, os.path.join(out_dir, stem + '_rigid_bodies.csv'),
                                        [c.id for c in final[0]])

    # ---------------- Phase 4
    if args.relax != 'none':
        built = {(sg.chain_id, str(sg.start_resnum + i)) for sg in built_segs for i in range(len(sg.aa1_list))}
        relax_clashes(built_pdb, final_path, built, scope=args.relax, sigma=args.relax_sigma,
                      detect=args.relax_detect, k_pos=args.relax_k, shell=args.relax_shell)
        if not args.keep_intermediate:
            os.remove(built_pdb)

    flagged = [r for r in report if r['backbone_worst_A'] > REPORT_TOL or r['sidechain_residual_A'] > REPORT_TOL
               or r['closure_A'] > args.closure_tol]
    seconds = time.time() - t_all
    log(f"\nDone in {seconds:.1f} s: {len(loops)} loop(s) and {len(built_segs) - len(loops)} tail(s) built"
        f"{f', {len(flagged)} with residual overlap or closure gap before relaxation' if flagged else ''}"
        f"{f', {bad_loops} loop(s) with a distorted junction' if bad_loops else ''}")
    map_path = None
    if final_path != out_path:
        map_path = os.path.join(out_dir, stem + '_chain_ids.csv')
        subs = write_final_pdb(final_path, out_path, author_map, map_path)
        log(f"Wrote {final_path} (unique chain IDs, used internally)")
        log(f"Wrote {out_path} (deposited chain IDs; segment IDs left empty)")
        if subs:
            why = sorted({'multi-character author ID' if len(w) > 1 else 'same ID as the previous chain'
                          for _, w, _ in subs})
            log(f"  {len(subs)} chain(s) got a substitute letter ({', '.join(why)}): "
                + ', '.join(f"{w}->{l}" for _, w, l in subs[:10]) + (' ...' if len(subs) > 10 else ''))
        log(f"Wrote {map_path}")
    else:
        log(f"Wrote {out_path}")
    return BuildResult(model=out_path, model_unique_ids=final_path, chain_ids=map_path, alignment=ali_path,
                       segments=report, flagged=flagged, rigid_bodies=rigid_rows,
                       template_assignment=[dict(zip(ASSIGNMENT_FIELDS, r)) for r in assignment], seconds=seconds)
