"""Command line: mrbuilder PDB_ID | --pdb FILE --ali FILE --out FILE."""

import argparse
import dataclasses
import os

from . import __version__
from .config import Config

DESCRIPTION = """\
Build missing loops, tails and domains in protein structures, from single
chains to very large assemblies.

  mrbuilder 6CT0 --missing-model template --jobs 16
  mrbuilder --pdb model.pdb --ali model.ali --out filled.pdb
  mrbuilder --relax-only filled.pdb --out relaxed.pdb
"""


def parser():
    D = Config()
    ap = argparse.ArgumentParser(prog='mrbuilder', description=DESCRIPTION,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--version', action='version', version=f'%(prog)s {__version__}')
    ap.add_argument('pdb_id', nargs='?', help='PDB ID (Phase 1 builds assembly + .ali). Omit for --pdb/--ali mode.')

    p1 = ap.add_argument_group('Phase 1: assembly + alignment (pdb_id mode)')
    p1.add_argument('--cif', help='use this local mmCIF instead of downloading')
    p1.add_argument('--assembly-id', default=D.assembly_id,
                    help='biological assembly to build (default: the first author-defined one)')
    p1.add_argument('--asu', action='store_true', help='use the asymmetric unit instead of an assembly')
    p1.add_argument('--list-assemblies', action='store_true', help='list the assemblies of the entry and stop')
    p1.add_argument('--nucleic-mode', choices=['copy', 'drop'], default=D.nucleic_mode,
                    help='keep DNA/RNA chains as deposited, or leave them out')
    p1.add_argument('--workdir', default='.', help='folder for downloads, the assembly, the alignment and templates')

    man = ap.add_argument_group('manual mode')
    man.add_argument('--pdb', help='existing PDB file')
    man.add_argument('--ali', help='MODELLER-style .ali for --pdb')
    man.add_argument('--chains', help='comma-separated chain IDs in .ali order (default: protein chains in file order)')

    ap.add_argument('--out', help='output PDB (default <pdbid>_<assembly|asu>_filled.pdb)')
    p4 = add_build_options(ap, D)
    p4.add_argument('--relax-only', metavar='PDB',
                    help='only relax this existing PDB (needs --out; uses --relax, or local if --relax is none); '
                         'skips Phases 1-3')
    return ap


def add_build_options(ap, D, relax=None):
    """Options shared by mrbuilder and buildfibril; returns the relaxation group."""
    relax = relax or D.relax
    ap.add_argument('--seed', type=int, default=D.seed, help='random seed')
    ap.add_argument('--jobs', type=int, default=D.jobs,
                    help='parallel workers (default: all CPUs)')
    ap.add_argument('--keep-intermediate', action='store_true', help='keep intermediate structure files')

    p2 = ap.add_argument_group('Phase 2: missing atoms of deposited residues (PDBFixer)')
    p2.add_argument('--no-crop', action='store_true', help='run PDBFixer on the whole structure (slow)')
    p2.add_argument('--crop-margin', type=float, default=D.crop_margin, help='neighbourhood kept around each incomplete residue (A)')

    pt = ap.add_argument_group('Missing parts: random coil or template')
    pt.add_argument('--missing-model', choices=['coil', 'template'], default=D.missing_model,
                    help='coil: every missing residue is built as a random coil (default). template: a predicted '
                         'model per sequence (AlphaFold DB, by the UniProt accession in the mmCIF) supplies '
                         'folded domains: copied where the domain is partly resolved, placed as rigid bodies on '
                         'flexible linkers where it is not; the rest is built as coil')
    pt.add_argument('--template-dir', help='folder of predicted models: every .pdb/.cif in it is a candidate '
                                           '(PAE from <stem>_pae.json, ColabFold *_scores_*.json or AF3 '
                                           '*_confidences.json); AlphaFold DB downloads are saved here too '
                                           '(default <workdir>/templates)')
    pt.add_argument('--template', action='append', metavar='SPEC',
                    help='extra templates, matched to chains by sequence: UniProt accessions (fetched from the '
                         'AlphaFold DB), model files (FILE or FILE#CHAIN), comma-separated, or a text file listing '
                         'one per line; may be repeated. Implies --missing-model template')
    pt.add_argument('--template-map', metavar='FILE',
                    help='pin chains to a template: lines "CHAINS TEMPLATE", CHAINS = comma list of chain IDs or '
                         'patterns (A*, ?1), TEMPLATE = accession or FILE[#CHAIN]. Implies --missing-model template')
    pt.add_argument('--plddt-cut', type=float, default=D.plddt_cut, help='min pLDDT of a rigid-domain residue')
    pt.add_argument('--pae-cut', type=float, default=D.pae_cut,
                    help='PAE clustering cut (A): residues with lower mutual PAE form one rigid domain')
    pt.add_argument('--min-domain', type=int, default=D.min_domain, help='min residues of a rigid domain / block')
    pt.add_argument('--gap-fill', type=int, default=D.gap_fill,
                    help='low-pLDDT gaps up to this length inside a domain are kept in it')
    pt.add_argument('--min-anchor', type=int, default=D.min_anchor,
                    help='resolved residues of a domain needed to superpose it and copy its missing residues')
    pt.add_argument('--template-rmsd', type=float, default=D.template_rmsd,
                    help='max CA RMSD (A) of that superposition; worse fits are built as coil')

    p3 = ap.add_argument_group('Phase 3: loops and tails')
    p3.add_argument('--tail-mode', choices=['extended', 'default'], default=D.tail_mode,
                    help='backbone preference for tails (loops always use the default basins)')
    p3.add_argument('--hinge', type=int, default=D.hinge,
                    help='deposited residues next to each gap whose phi/psi the MC / closure may bend, '
                         'restrained to their deposited values (0 = strictly rigid anchors)')
    p3.add_argument('--hinge-cap', type=float, default=D.hinge_cap, help='max hinge torsion change (deg)')
    p3.add_argument('--hinge-k', type=float, default=D.hinge_k, help='hinge restraint strength (per rad^2)')
    p3.add_argument('--closure-tol', type=float, default=D.closure_tol, help='loop closure RMSD tolerance (A)')
    p3.add_argument('--ccd-sweeps', type=int, default=D.ccd_sweeps, help='max CCD sweeps per closure')
    p3.add_argument('--clash-radius', type=float, default=D.clash_radius, help='heavy-atom clash distance (A)')
    p3.add_argument('--cb-scale', type=float, default=D.cb_scale, help='scale for the CB side-chain room radii')
    p3.add_argument('--attempts', type=int, default=D.attempts, help='full growth restarts per loop/tail')
    p3.add_argument('--candidates', type=int, default=D.candidates, help='torsion candidates per sampling round')
    p3.add_argument('--retries', type=int, default=D.retries, help='sampling rounds per residue before backtracking')
    p3.add_argument('--backtrack', type=int, default=D.backtrack, help='max residues to step back on a dead end')
    p3.add_argument('--mc-steps', type=int, default=D.mc_steps, help='Monte Carlo steps per loop/tail')
    p3.add_argument('--mc-t-start', type=float, default=D.mc_t_start, help='MC temperature at the start')
    p3.add_argument('--mc-t-end', type=float, default=D.mc_t_end, help='MC temperature at the end')
    p3.add_argument('--mc-sigma', type=float, default=D.mc_sigma, help='torsion step size (deg)')
    p3.add_argument('--w-rama', type=float, default=D.w_rama, help='Ramachandran prior weight in the MC energy')
    p3.add_argument('--w-bulk', type=float, default=D.w_bulk, help='weight of the soft CB side-chain-room term')
    p3.add_argument('--ignore-water', action='store_true', help='do not treat waters as rigid background')
    p3.add_argument('--long-tail', type=int, default=D.long_tail,
                    help='tails at least this long (residues) are built after the loops and before the shorter '
                         'tails, with a crop covering their full reach')
    p3.add_argument('--crop-reach', type=float, default=D.crop_reach,
                    help='radius (A) of background sent to each loop build (tails: at least this, growing '
                         'with length; long tails: full reach); a segment that reaches further and hits '
                         'something outside it is rebuilt with a larger crop')
    p3.add_argument('--rotamer-budget', type=int, default=D.rotamer_budget,
                    help='max rotamers tried per side chain')

    p4 = ap.add_argument_group('Phase 4: clash relaxation')
    p4.add_argument('--relax', choices=['none', 'local', 'built', 'all'], default=relax,
                    help='none: no minimisation; local: only residues in close contacts move -- built '
                         'ones freely, deposited ones restrained; built: only built residues move; all: every '
                         'atom, deposited restrained (default: %(default)s)')
    p4.add_argument('--relax-sigma', type=float, default=D.relax_sigma, help='soft repulsion radius (A)')
    p4.add_argument('--relax-detect', type=float, default=D.relax_detect, help='contact distance that counts as a clash (A)')
    p4.add_argument('--relax-k', type=float, default=D.relax_k,
                    help='positional restraint on deposited atoms (kJ/mol/nm^2)')
    p4.add_argument('--relax-shell', type=int, default=D.relax_shell,
                    help='sequence neighbours of a clashing residue that may also move')
    return p4


def main(argv=None):
    ap = parser()
    args = ap.parse_args(argv)
    # One BLAS thread per process; read by numpy when it is imported below.
    from ._log import BLAS_VARS, progress
    for v in BLAS_VARS:
        os.environ.setdefault(v, '1')

    if args.list_assemblies:
        if not args.pdb_id:
            ap.error("--list-assemblies needs a PDB ID")
        from .assembly import prepare_from_pdb_id
        with progress():
            prepare_from_pdb_id(args.pdb_id.upper(), args.workdir, cif_path=args.cif, list_only=True)
        return
    if args.relax_only:
        if not args.out:
            ap.error("--relax-only needs --out")
        from .api import relax
        relax(args.relax_only, args.out, scope='all' if args.relax == 'all' else 'local', sigma=args.relax_sigma,
              detect=args.relax_detect, k=args.relax_k, shell=args.relax_shell)
        return
    if bool(args.pdb_id) == bool(args.pdb or args.ali) or bool(args.pdb) != bool(args.ali):
        ap.error("provide a PDB ID, or both --pdb and --ali")
    if args.pdb and not args.out:
        ap.error("--out is required with --pdb/--ali")
    try:
        config = Config(**{f.name: getattr(args, f.name) for f in dataclasses.fields(Config)})
    except ValueError as e:
        ap.error(str(e))
    from .api import build
    build(args.pdb_id, pdb=args.pdb, ali=args.ali, cif=args.cif, chains=args.chains, out=args.out,
          workdir=args.workdir, config=config)


FIBRIL_DESCRIPTION = """\
Full-length amyloid fibril from a deposited core: one deposited layer is repeated
with an exact twist and rise, then the residues the deposit does not resolve
(the fuzzy coat, internal loops) are built around it.

  buildfibril 6CU7 --layers 40 --jobs 16
  buildfibril my_core.cif --twist -1.05 --rise 4.81 --sequence full.fasta
  buildfibril 6CU7 --core-only
"""


def fibril_parser():
    D = Config()
    ap = argparse.ArgumentParser(prog='buildfibril', description=FIBRIL_DESCRIPTION,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--version', action='version', version=f'%(prog)s {__version__}')
    ap.add_argument('structure', help='PDB ID (downloaded) or a file, mmCIF or PDB, with the deposited fibril')
    f = ap.add_argument_group('Fibril')
    f.add_argument('--layers', type=int, default=40, help='layers to build (default 40)')
    f.add_argument('--twist', type=float, help='degrees per layer, negative = left-handed (default: deposited '
                                               'helical parameters if they agree with the coordinates, else '
                                               'the coordinates)')
    f.add_argument('--rise', type=float, help='A per layer (default: as for --twist)')
    f.add_argument('--sequence', help='full sequence to build, as letters or a FASTA file (default: the '
                                      'sequence of the entry); residues the deposit has differently are kept')
    f.add_argument('--uniprot', metavar='ACC', help='take the full sequence from this UniProt entry')
    f.add_argument('--axis-xy', nargs=2, type=float, metavar=('X', 'Y'),
                   help='position of the helical axis (default: from the deposit, see the report)')
    f.add_argument('--core-only', action='store_true', help='write the long core and the alignment, then stop')
    f.add_argument('--min-core', type=int, default=10, help='chains with fewer residues are left out (default 10)')
    f.add_argument('--offline', action='store_true', help='do not look up the map box (EMDB) or UniProt')
    f.add_argument('--name', help='prefix of the output files (default: the PDB ID or file name)')
    f.add_argument('--out', help='output PDB (default <name>_fibril_<layers>layers.pdb)')
    f.add_argument('--workdir', default='.', help='folder for the output and downloads')
    add_build_options(ap, D, relax='local')
    return ap


def fibril_main(argv=None):
    ap = fibril_parser()
    args = ap.parse_args(argv)
    from ._log import BLAS_VARS
    for v in BLAS_VARS:
        os.environ.setdefault(v, '1')
    try:
        config = Config(**{f.name: getattr(args, f.name) for f in dataclasses.fields(Config) if hasattr(args, f.name)})
    except ValueError as e:
        ap.error(str(e))
    from .fibril import FibrilError, build_fibril
    try:
        build_fibril(args.structure, twist=args.twist, rise=args.rise, layers=args.layers, sequence=args.sequence,
                     uniprot=args.uniprot, axis_xy=args.axis_xy, name=args.name, out=args.out,
                     workdir=args.workdir, core_only=args.core_only, offline=args.offline,
                     min_core=args.min_core, config=config)
    except FibrilError as e:
        ap.exit(1, f"buildfibril: {e}\n")
