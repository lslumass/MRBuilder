Options
=======

All options of the two commands, with their defaults. In Python each one is a
keyword of :func:`~mrbuilder.api.build` or :func:`~mrbuilder.fibril.build_fibril`
with the same name: ``--long-tail 200`` is ``long_tail=200``. The defaults are
the fields of :class:`~mrbuilder.config.Config`.

.. contents::
   :local:
   :depth: 2

----

mrbuilder
---------

.. code-block:: text

   mrbuilder PDB_ID [options]
   mrbuilder --pdb FILE --ali FILE --out FILE [options]
   mrbuilder --relax-only FILE --out FILE

General
~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--out OUT``
     - 
     - Output PDB (default <pdbid>_<assembly\|asu>_filled.pdb)
   * - ``--seed SEED``
     - ``0``
     - Random seed
   * - ``--jobs JOBS``
     - all CPUs
     - Parallel workers (default: all CPUs)
   * - ``--keep-intermediate``
     - 
     - Keep intermediate structure files

Phase 1: assembly and alignment (PDB ID)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--cif CIF``
     - 
     - Use this local mmCIF instead of downloading
   * - ``--assembly-id ASSEMBLY_ID``
     - 
     - Biological assembly to build (default: the first author-defined one)
   * - ``--asu``
     - 
     - Use the asymmetric unit instead of an assembly
   * - ``--list-assemblies``
     - 
     - List the assemblies of the entry and stop
   * - ``--nucleic-mode NUCLEIC_MODE``
     - ``copy``
     - Keep DNA/RNA chains as deposited, or leave them out (``copy``, ``drop``)
   * - ``--workdir WORKDIR``
     - ``.``
     - Folder for downloads, the assembly, the alignment and templates

Your own structure
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--pdb PDB``
     - 
     - Existing PDB file
   * - ``--ali ALI``
     - 
     - MODELLER-style .ali for --pdb
   * - ``--chains CHAINS``
     - 
     - Comma-separated chain IDs in .ali order (default: protein chains in file order)

Templates
~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--missing-model MISSING_MODEL``
     - ``coil``
     - Coil: every missing residue is built as a random coil (default). template: a predicted model per sequence (AlphaFold DB, by the UniProt accession in the mmCIF) supplies folded domains: copied where the domain is partly resolved, placed as rigid bodies on flexible linkers where it is not; the rest is built as coil (``coil``, ``template``)
   * - ``--template-dir TEMPLATE_DIR``
     - 
     - Folder of predicted models: every .pdb/.cif in it is a candidate (PAE from <stem>_pae.json, ColabFold \*_scores_\*.json or AF3 \*_confidences.json); AlphaFold DB downloads are saved here too (default <workdir>/templates)
   * - ``--template SPEC``
     - 
     - Extra templates, matched to chains by sequence: UniProt accessions (fetched from the AlphaFold DB), model files (FILE or FILE#CHAIN), comma-separated, or a text file listing one per line; may be repeated. Implies --missing-model template
   * - ``--template-map FILE``
     - 
     - Pin chains to a template: lines "CHAINS TEMPLATE", CHAINS = comma list of chain IDs or patterns (A\*, ?1), TEMPLATE = accession or FILE[#CHAIN]. Implies --missing-model template
   * - ``--plddt-cut PLDDT_CUT``
     - ``70.0``
     - Min pLDDT of a rigid-domain residue
   * - ``--pae-cut PAE_CUT``
     - ``8.0``
     - PAE clustering cut (A): residues with lower mutual PAE form one rigid domain
   * - ``--min-domain MIN_DOMAIN``
     - ``20``
     - Min residues of a rigid domain / block
   * - ``--gap-fill GAP_FILL``
     - ``8``
     - Low-pLDDT gaps up to this length inside a domain are kept in it
   * - ``--min-anchor MIN_ANCHOR``
     - ``10``
     - Resolved residues of a domain needed to superpose it and copy its missing residues
   * - ``--template-rmsd TEMPLATE_RMSD``
     - ``3.0``
     - Max CA RMSD (A) of that superposition; worse fits are built as coil

Phase 2: missing atoms of deposited residues
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--no-crop``
     - 
     - Run PDBFixer on the whole structure (slow)
   * - ``--crop-margin CROP_MARGIN``
     - ``10.0``
     - Neighbourhood kept around each incomplete residue (A)

Phase 3: loops and tails
~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--tail-mode TAIL_MODE``
     - ``extended``
     - Backbone preference for tails (loops always use the default basins) (``extended``, ``default``)
   * - ``--hinge HINGE``
     - ``1``
     - Deposited residues next to each gap whose phi/psi the MC / closure may bend, restrained to their deposited values (0 = strictly rigid anchors)
   * - ``--hinge-cap HINGE_CAP``
     - ``30.0``
     - Max hinge torsion change (deg)
   * - ``--hinge-k HINGE_K``
     - ``40.0``
     - Hinge restraint strength (per rad^2)
   * - ``--closure-tol CLOSURE_TOL``
     - ``0.08``
     - Loop closure RMSD tolerance (A)
   * - ``--ccd-sweeps CCD_SWEEPS``
     - ``300``
     - Max CCD sweeps per closure
   * - ``--clash-radius CLASH_RADIUS``
     - ``2.2``
     - Heavy-atom clash distance (A)
   * - ``--cb-scale CB_SCALE``
     - ``1.0``
     - Scale for the CB side-chain room radii
   * - ``--attempts ATTEMPTS``
     - ``8``
     - Full growth restarts per loop/tail
   * - ``--candidates CANDIDATES``
     - ``12``
     - Torsion candidates per sampling round
   * - ``--retries RETRIES``
     - ``40``
     - Sampling rounds per residue before backtracking
   * - ``--backtrack BACKTRACK``
     - ``3``
     - Max residues to step back on a dead end
   * - ``--mc-steps MC_STEPS``
     - ``5000``
     - Monte Carlo steps per loop/tail
   * - ``--mc-t-start MC_T_START``
     - ``1.0``
     - MC temperature at the start
   * - ``--mc-t-end MC_T_END``
     - ``0.01``
     - MC temperature at the end
   * - ``--mc-sigma MC_SIGMA``
     - ``15.0``
     - Torsion step size (deg)
   * - ``--w-rama W_RAMA``
     - ``0.1``
     - Ramachandran prior weight in the MC energy
   * - ``--w-bulk W_BULK``
     - ``1.0``
     - Weight of the soft CB side-chain-room term
   * - ``--ignore-water``
     - 
     - Do not treat waters as rigid background
   * - ``--long-tail LONG_TAIL``
     - ``150``
     - Tails at least this long (residues) are built after the loops and before the shorter tails, with a crop covering their full reach
   * - ``--crop-reach CROP_REACH``
     - ``60.0``
     - Radius (A) of background sent to each loop build (tails: at least this, growing with length; long tails: full reach); a segment that reaches further and hits something outside it is rebuilt with a larger crop
   * - ``--rotamer-budget ROTAMER_BUDGET``
     - ``4000``
     - Max rotamers tried per side chain

Phase 4: relaxation
~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--relax RELAX``
     - ``none``
     - None: no minimisation; local: only residues in close contacts move -- built ones freely, deposited ones restrained; built: only built residues move; all: every atom, deposited restrained (default: none) (``none``, ``local``, ``built``, ``all``)
   * - ``--relax-sigma RELAX_SIGMA``
     - ``2.7``
     - Soft repulsion radius (A)
   * - ``--relax-detect RELAX_DETECT``
     - ``2.5``
     - Contact distance that counts as a clash (A)
   * - ``--relax-k RELAX_K``
     - ``1000.0``
     - Positional restraint on deposited atoms (kJ/mol/nm^2)
   * - ``--relax-shell RELAX_SHELL``
     - ``1``
     - Sequence neighbours of a clashing residue that may also move
   * - ``--relax-only PDB``
     - 
     - Only relax this existing PDB (needs --out; uses --relax, or local if --relax is none); skips Phases 1-3

----

buildfibril
-----------

.. code-block:: text

   buildfibril STRUCTURE [options]

``STRUCTURE`` is a PDB ID, which is downloaded, or a file (mmCIF or PDB) with the
deposited fibril.

Fibril
~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--layers LAYERS``
     - ``40``
     - Layers to build (default 40)
   * - ``--twist TWIST``
     - 
     - Degrees per layer, negative = left-handed (default: deposited helical parameters if they agree with the coordinates, else the coordinates)
   * - ``--rise RISE``
     - 
     - A per layer (default: as for --twist)
   * - ``--sequence SEQUENCE``
     - 
     - Full sequence to build, as letters or a FASTA file (default: the sequence of the entry); residues the deposit has differently are kept
   * - ``--uniprot ACC``
     - 
     - Take the full sequence from this UniProt entry
   * - ``--axis-xy X Y``
     - 
     - Position of the helical axis (default: from the deposit, see the report)
   * - ``--core-only``
     - 
     - Write the long core and the alignment, then stop
   * - ``--min-core MIN_CORE``
     - ``10``
     - Chains with fewer residues are left out (default 10)
   * - ``--offline``
     - 
     - Do not look up the map box (EMDB) or UniProt
   * - ``--name NAME``
     - 
     - Prefix of the output files (default: the PDB ID or file name)
   * - ``--out OUT``
     - 
     - Output PDB (default <name>_fibril_<layers>layers.pdb)
   * - ``--workdir WORKDIR``
     - ``.``
     - Folder for the output and downloads

The options of ``mrbuilder`` under General, Templates, Phase 2, Phase 3 and Phase 4
apply as well, with one difference: ``--relax`` is ``local`` by default.
