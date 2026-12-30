Amyloid Fibrils
===============

A deposited amyloid fibril is usually a few layers of the ordered core. A
simulation needs a long fibril of the full-length protein: many layers, and
the residues outside the core (the "fuzzy coat") that the map does not show.
``buildfibril`` makes that model from the deposited entry.

.. contents::
   :local:
   :depth: 1

----

Usage
-----

.. code-block:: bash

   buildfibril 6CU7 --layers 40 --jobs 16                 # twist, rise and axis from the entry
   buildfibril 9W1T --uniprot P37840 --layers 40          # full protein from UniProt
   buildfibril core.cif --twist -1.05 --rise 4.81 --sequence full.fasta
   buildfibril 6CU7 --core-only                           # long core and alignment only

.. code-block:: python

   from mrbuilder import build_fibril

   if __name__ == "__main__":
       r = build_fibril("6CU7", layers=40, jobs=16)
       print(r.model, r.core.twist, r.core.core_ranges, r.check["ok"])

The structure is a PDB ID, which is downloaded, or a file (mmCIF or PDB). All
options of ``mrbuilder`` for the build itself (``--jobs``, ``--long-tail``,
templates, relaxation, ...) apply here too.

----

What It Does
------------

1. **Reads the deposit** and groups its chains into protofilaments.
2. **Builds the long core.** One deposited layer (one chain per protofilament)
   is repeated ``--layers`` times with exactly the twist and rise about the
   helical axis. Every layer is therefore identical, and the fibril has the
   twist of the map, not that of two neighbouring deposited chains.
3. **Builds the missing residues** around the fixed core: the fuzzy coat and
   any internal loops, as for any other structure.
4. **Relaxes** the close contacts. This is on by default (``--relax local``),
   because the crowded coat of a fibril usually keeps contacts that a
   simulation cannot start from.
5. **Checks** the finished model against the core and reports problems.

----

How the Fibril Is Set Up
------------------------

Everything below is written to ``<out>_fibril.json``, with its source.

Twist and rise
~~~~~~~~~~~~~~

Twist (degrees) and rise (Å) are **per layer**, and the twist is negative for
a left-handed fibril. They are taken, in this order, from:

1. ``--twist`` and ``--rise``;
2. the helical parameters of the entry, which are those of the map.
   Parameters given per half layer, such as 179.4° and 2.4 Å for two
   protofilaments related by a screw, are converted to one full layer;
3. the coordinates, when the entry has no helical parameters.

The hand is taken from the coordinates when they show it clearly.

.. note::

   A single-layer entry without helical parameters has no information on
   twist and rise; ``buildfibril`` stops and asks for ``--twist`` and ``--rise``.

Helical axis
~~~~~~~~~~~~

The axis is along z, as in cryo-EM maps. A file in another frame is rotated
first. The position of the axis comes from the symmetry operators of the
entry, the symmetry between the protofilaments, a fit over the deposited
layers, or the centre of the map box (looked up at EMDB). ``--axis-xy X Y``
sets it by hand.

Sequence
~~~~~~~~

By default the sequence of the entry is built. Many entries list only the
resolved core; in that case give the full protein with ``--uniprot ACC`` or
``--sequence`` (letters or a FASTA file). Residues that the deposit has
differently, such as mutations, are kept as deposited. Modified residues are
built as the unmodified ones.

----

Output
------

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - File
     - Contents
   * - ``<name>_core_<N>layers.cif``
     - the long core, one unique ID per chain
   * - ``<name>_core_<N>layers.ali``
     - the alignment used to build the missing residues
   * - ``<name>_fibril_<N>layers.pdb``
     - the full-length fibril (and ``_unique_ids.cif``, ``_chain_ids.csv``)
   * - ``<name>_fibril_<N>layers_fibril.json``
     - twist, rise, axis and sequence with their sources, notes, and the check

The check compares the finished model with the core:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Quantity
     - Reported as a problem when
   * - core C-alpha RMSD
     - above 1.5 Å
   * - twist per layer
     - more than 0.10° from the target
   * - rise per layer
     - more than 0.05 Å from the target
   * - protofilament spacing
     - changed by more than 1.0 Å
   * - longest CA–CA distance along a chain
     - above 4.3 Å (a chain break)

----

Offline Use
-----------

On a node without internet, give a local file and add ``--offline``: the map
box and UniProt are then not looked up. Supply ``--sequence`` instead of
``--uniprot``, and ``--axis-xy`` if the report of an earlier run used the map
box centre.

----

Next Step: a HyRes Simulation
-----------------------------

The output is an all-atom model. To simulate it with the HyRes model, convert
it with ``convert2cg`` of `HyresBuilder <https://hyresbuilder.readthedocs.io>`_.
The alignment file tells which residues belong to the deposited core, for
restraining or fixing them.

----

Limitations
-----------

- **One chain per layer.** Each protofilament must be a stack of one chain per
  layer. A repeat along the axis of more than one chain per protofilament is
  not handled.
- **Ideal helix.** Every layer is an exact copy of one deposited layer, so the
  fibril is straight and uniform: no variation between layers, no bending, and
  the two ends are like the middle.
- **Single-layer entries.** An entry with one layer and no helical parameters
  needs ``--twist`` and ``--rise``.
- **Core-only entries.** Many entries list only the resolved core as their
  sequence; the full protein then has to be given with ``--uniprot`` or
  ``--sequence``.
- **NMR models.** Entries whose layers are not related by an exact screw are
  built with a warning; check the report.
- **Protein only.** Ligands, cofactors, lipids, nucleic acids and other non-
  protein parts of the deposit are left out, and chains shorter than ``--min-
  core`` residues too. Modified residues are built as the unmodified ones.
- **The coat is not a prediction.** It is a clash-free random conformation,
  and the same holds for internal loops.
- **Internet.** The map box centre (EMDB) and ``--uniprot`` need a connection;
  use ``--offline`` with ``--sequence`` and, if needed, ``--axis-xy`` on a
  node without one.
- **Testing.** The set-up of twist, rise and axis was checked on 77 alpha-
  synuclein fibrils and on a few tau and amyloid-beta entries. Other proteins
  should be checked with the report.

Protofilaments may be of the same or of different proteins.
