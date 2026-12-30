Folded Domains from Templates
=============================

Some missing parts are not disordered: a whole domain can be absent from a
structure because it sits on a flexible linker. Building it as a random coil
would be wrong. With ``--missing-model template`` MRBuilder takes the fold of
such parts from a predicted model and builds only the flexible residues as
coil.

.. contents::
   :local:
   :depth: 1

----

How a Model Is Used
-------------------

The confident residues of the model (pLDDT of at least 70) are grouped into
**rigid domains**: residues whose predicted aligned error (PAE) to each other
is low belong to one domain. Each missing stretch then falls into one of three
cases:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Case
     - What is built
   * - The domain is partly resolved
     - The model domain is superposed on its resolved residues and the missing
       ones are **copied**. The fit must be good (C-alpha RMSD of at most 3 Å
       on at least 10 residues), and the copied piece must join the deposited
       chain with a normal peptide bond.
   * - The domain is not resolved at all
     - The domain is placed as one **rigid block**. The flexible residues on
       both sides are grown as coil, so the block is moved to a place where
       it fits without overlaps.
   * - Low confidence
     - Random **coil**, as without a template.

A copy that does not fit is not forced: a few residues at the junction are
given up and closed as a loop, and if the superposition is poor the stretch is
built as coil.

.. note::

   Where a rigid block ends up relative to the rest of the structure is not
   predicted. It is one clash-free position that its linkers allow.

----

Where the Models Come From
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Input
     - Templates
   * - A PDB ID
     - The UniProt accession of every chain is read from the entry and the
       model is downloaded from the `AlphaFold DB <https://alphafold.ebi.ac.uk>`_.
   * - ``--template P10515,P52948``
     - These UniProt accessions, downloaded from the AlphaFold DB.
   * - ``--template model.cif`` or ``model.pdb#B``
     - Your own model file, or one chain of it.
   * - ``--template list.txt``
     - A text file with one accession or file per line.
   * - ``--template-dir models/``
     - Every ``.pdb`` and ``.cif`` file in the folder is a candidate.

Giving ``--template`` or ``--template-map`` switches template mode on.

Models are matched to chains **by sequence** (at least 90% identity), so the
names of the files do not matter and one list of models serves a structure
with many different proteins. A chain without a matching model is built as
coil.

.. code-block:: bash

   # your own structure, models from the AlphaFold DB
   mrbuilder --pdb my.pdb --ali my.ali --out filled.pdb --template P10515,P52948

   # your own structure, your own models (ColabFold, AlphaFold 3, ...)
   mrbuilder --pdb my.pdb --ali my.ali --out filled.pdb --missing-model template --template-dir models/

The PAE of a model file is found by name next to it:

- ``<model>_pae.json``
- ColabFold ``*_scores_*.json``
- AlphaFold 3 ``*_confidences.json``

Without a PAE file the domains are split by pLDDT alone, which cannot tell two
confident domains apart when the linker between them is also confident.

----

Pinning a Template to a Chain
-----------------------------

Sequence matching can be overruled with ``--template-map FILE``. Each line
names chains and the template for them:

.. code-block:: text

   A,B     P10515
   C       models/complex_model.cif#B
   D*      Q9Y6K9

Chains are IDs or patterns (``A*``, ``?1``); the template is an accession or
a file, optionally with ``#CHAIN``.

----

Reports
-------

``<out>_rigid_bodies.csv`` lists the rigid domains of every chain:

.. code-block:: text

   segment,unique_chain_id,domain,residues,n_residues,source,mean_plddt,template
   P001,A,P10515:D1,90-170,81,template,83.0,"AF-P10515-F1 v6 (AlphaFold DB, 2025-08-01)"
   P001,A,P10515:D4,"420-518,521-647",226,crystal,91.1,"AF-P10515-F1 v6 (AlphaFold DB, 2025-08-01)"

``segment`` numbers the chains in the order of the output file (``P001``,
``P002``, ...), which is how
`HyresBuilder <https://hyresbuilder.readthedocs.io>`_ names them, so the
residue ranges can be used directly to define rigid bodies in a HyRes
simulation. ``source`` says whether the residues of the domain come from the
template or were already in the deposited structure.

``<out>_template_assignment.csv`` records which model was used for which
chain, with the sequence identity and the coverage of the chain.

----

Settings
--------

.. list-table::
   :header-rows: 1
   :widths: 28 12 60

   * - Option
     - Default
     - Meaning
   * - ``--plddt-cut``
     - 70
     - lowest pLDDT of a residue in a rigid domain
   * - ``--pae-cut``
     - 8
     - PAE (Å) below which residues are clustered into one domain
   * - ``--min-domain``
     - 20
     - smallest rigid domain or block, in residues
   * - ``--gap-fill``
     - 8
     - low-pLDDT stretches up to this length inside a domain stay in it
   * - ``--min-anchor``
     - 10
     - resolved residues needed to superpose a domain and copy the rest
   * - ``--template-rmsd``
     - 3.0
     - largest C-alpha RMSD (Å) of that superposition

----

Limits
------

- One template per chain. A fusion of two proteins needs a model of the whole chain.
- The AlphaFold DB has no single model for some very long proteins; supply your own.
- AlphaFold DB models are CC BY 4.0. Cite AlphaFold when you use them (see :doc:`citation`).
