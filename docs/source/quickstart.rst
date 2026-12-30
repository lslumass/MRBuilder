Quickstart
==========

MRBuilder takes a structure with missing residues and returns the complete
structure. The deposited atoms are not moved; the missing loops, tails and
domains are built around them.

.. contents::
   :local:
   :depth: 1

----

Installation
------------

.. code-block:: bash

   git clone https://github.com/lslumass/MRBuilder.git
   cd MRBuilder
   pip install .

**Dependencies** (Python 3.9 or newer): numpy, scipy, biopython, gemmi,
`OpenMM <https://openmm.org/>`_ and `PDBFixer <https://github.com/openmm/pdbfixer>`_.
OpenMM and PDBFixer are easiest to install with conda:

.. code-block:: bash

   conda install -c conda-forge openmm pdbfixer

A GPU is not needed. The relaxation (Phase 4) uses one when OpenMM finds it.

Installing the package provides these commands:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Command
     - Purpose
   * - ``mrbuilder``
     - build the missing residues of a PDB entry or of your own structure
   * - ``buildfibril``
     - build a full-length amyloid fibril from a deposited core (see :doc:`fibril`)

Each command prints its options with ``-h``; they are listed in :doc:`options`.

----

Step 1: Choose Your Input
-------------------------

A. A PDB entry
~~~~~~~~~~~~~~

Give the PDB ID. MRBuilder downloads the mmCIF, expands the biological
assembly, and reads the full sequence of every chain from the entry, so it
knows which residues are missing:

.. code-block:: bash

   mrbuilder 6CT0 --jobs 16

This writes ``6ct0_assembly_filled.pdb``. Useful options:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Meaning
   * - ``--list-assemblies``
     - list the assemblies of the entry and stop
   * - ``--assembly-id 2``
     - build this assembly (default: the first author-defined one)
   * - ``--asu``
     - build the asymmetric unit instead of an assembly
   * - ``--cif my.cif``
     - use a local mmCIF of the entry instead of downloading
   * - ``--workdir DIR``
     - folder for the downloads and the output

----

B. Your own structure
~~~~~~~~~~~~~~~~~~~~~

Give the structure, an alignment that says which residues are missing, and
the output name:

.. code-block:: bash

   mrbuilder --pdb my.pdb --ali my.ali --out filled.pdb

The alignment is MODELLER style: a template record (``structureX``) with
``-`` for each missing residue, and a target record (``sequence``) with the
full sequence. Chains are in file order, each ended by ``/``, and the record
ends with ``*``. One chain per line is easiest to read; line breaks are free.

.. code-block:: text

   >P1;my_template
   structureX:my_template::::::::
   ---KADVERY--ASVQ/
   MKTAYIAKQR*

   >P1;my_target
   sequence:my_target::::::::
   MSSKADVERYIGASVQ/
   MKTAYIAKQR*

Here chain 1 gets an N-terminal tail of 3 residues and a loop of 2 residues;
chain 2 is complete. If the chains of the alignment are not the protein chains
in file order, name them with ``--chains A,B,...``.

.. tip::

   Running a PDB entry once (option A) writes ``<ID>_assembly_alignment.ali``.
   It is a convenient starting point for an edited alignment, for example one
   that leaves a long tail out.

----

Step 2: Choose How the Missing Parts Are Built
----------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Missing residues are built as
   * - ``--missing-model coil`` (default)
     - a clash-free random coil
   * - ``--missing-model template``
     - folded domains from a predicted model where it is confident, random
       coil elsewhere (see :doc:`templates`)

.. code-block:: bash

   mrbuilder 6CT0 --missing-model template --jobs 16

A random coil is a starting conformation without overlaps, not a prediction
of the structure.

----

Step 3: Remove Remaining Contacts (Optional)
--------------------------------------------

Where the structure is crowded a few close contacts can remain. ``--relax``
removes them with a short minimisation that keeps the covalent geometry:

.. code-block:: bash

   mrbuilder 6CT0 --jobs 16 --relax local

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - ``--relax``
     - Which atoms move
   * - ``none`` (default)
     - no minimisation
   * - ``local``
     - only residues in a close contact: built ones freely, deposited ones
       under a positional restraint
   * - ``built``
     - only the built residues
   * - ``all``
     - every atom; deposited ones under a positional restraint

An existing structure can be relaxed on its own:

.. code-block:: bash

   mrbuilder --relax-only filled.pdb --out relaxed.pdb

----

Output
------

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - File
     - Contents
   * - ``<out>.pdb``
     - the filled structure with the deposited chain IDs
   * - ``<out>_unique_ids.cif``
     - the same with one unique ID per chain
   * - ``<out>_chain_ids.csv``
     - how the two sets of chain IDs correspond
   * - ``<out>_rigid_bodies.csv``
     - template mode: the rigid domains of each chain
   * - ``<out>_template_assignment.csv``
     - template mode: which model was used for which chain

The PDB format has one character for the chain ID, so in a large assembly
several chains share an ID; the mmCIF file names each chain uniquely and has
no limit on the number of atoms. Give ``--out`` a name ending in ``.cif`` to
write mmCIF only.

At the end, the log lists the segments that were left with an overlap or a
closure gap. Those are the ones ``--relax`` is for.

----

From Python
-----------

.. code-block:: python

   from mrbuilder import build

   if __name__ == "__main__":
       result = build("6CT0", missing_model="template", jobs=16)
       print(result.model)              # path of the filled PDB
       print(result.flagged)            # segments with an overlap left
       print(result.rigid_bodies[0])    # {'segment': 'P001', 'residues': '90-170', ...}

   # your own structure
   # build(pdb="my.pdb", ali="my.ali", out="filled.pdb", jobs=8)

Every command-line option is a keyword: ``--long-tail 200`` is
``long_tail=200``. Pass ``verbose=False`` to silence the progress messages,
which go through the standard logger ``mrbuilder``.

.. important::

   The build starts worker processes, so a script must call
   :func:`~mrbuilder.api.build` under ``if __name__ == "__main__":``.

See :doc:`api` for the full interface.

----

.. _limitations:

Limitations
-----------

- **Protein only.** DNA and RNA are kept as deposited; their missing
  nucleotides are reported, not built.
- **Coil is not a prediction.** Residues without a template are one
  clash-free random conformation. For a disordered region this is a starting
  point for a simulation, not its structure.
- **Deposited atoms are not moved.** Errors of the deposited structure stay.
  Only the residues next to a gap may bend slightly (``--hinge``), and
  ``--relax`` moves atoms that are in a close contact.
- **Contacts can remain without relaxation.** In crowded places a few
  segments keep an overlap; the log lists them, and ``--relax`` removes them.
- **Relaxation works on heavy atoms.** Hydrogens are removed, and two runs
  differ in the last digits.
- **One template per chain.** A fusion of two proteins needs a model of the
  whole chain, and the AlphaFold DB has no single model for some very long
  proteins.
- **Domain positions are not predicted.** Template domains are placed without
  overlaps, but where they sit relative to each other and to the rest of the
  structure is one of many possibilities.
- **PDB format.** Chain IDs have one character, so chains of a large assembly
  share IDs in the ``.pdb`` file; use the ``_unique_ids.cif`` file to tell
  them apart.
- **Very long tails are slow.** Tails of thousands of residues dominate the
  run time (see :doc:`method`).

The limitations of ``buildfibril`` are listed in :doc:`fibril`.
