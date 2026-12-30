How It Works
============

A build runs in four phases. The deposited atoms are the fixed background of
every phase before the relaxation.

.. figure:: _static/building_scheme.png
   :width: 100%
   :align: center

.. contents::
   :local:
   :depth: 1

----

Phase 1: Assembly and Alignment
-------------------------------

For a PDB ID the mmCIF is downloaded and the biological assembly is expanded
with the symmetry operators of the entry. The full sequence of each chain is
compared with its resolved residues, which gives the alignment
``<ID>_assembly_alignment.ali`` and the list of gaps: internal loops, N-tails
and C-tails. With your own structure and alignment this phase is skipped.

In template mode the predicted models are applied here (see :doc:`templates`):
domains are copied or set aside as rigid blocks, and what is left of each gap
goes on to Phase 3.

----

Phase 2: Missing Atoms of Deposited Residues
--------------------------------------------

Deposited residues with missing side-chain or backbone atoms are completed
with PDBFixer. Only the neighbourhood of each incomplete residue is sent to
PDBFixer, which keeps this phase fast for large assemblies.

----

Phase 3: Loops and Tails
------------------------

One segment
~~~~~~~~~~~

Each loop or tail is built by the same steps:

1. **Growth.** The backbone is grown residue by residue from the anchor, with
   torsion angles drawn from the allowed regions of the Ramachandran map.
   Positions that overlap the surroundings are rejected, and the growth steps
   back when it reaches a dead end.
2. **Closure** (loops only). The end of the loop is joined to the residue
   after the gap by cyclic coordinate descent, so that the last peptide bond
   has normal geometry.
3. **Monte Carlo.** The backbone torsions are refined to remove remaining
   overlaps. A tail moves as a rigid body beyond the changed torsion; a loop
   is closed again after every move.
4. **Side chains.** For each residue the rotamer that fits best into its
   surroundings is chosen.

The residues next to a gap (``--hinge``, default 1 on each side) may bend
slightly, restrained to their deposited torsions. This is what makes short,
tight loops closable.

Order of building
~~~~~~~~~~~~~~~~~

The segments are built in three stages, each against the deposited structure
plus everything accepted before:

.. list-table::
   :header-rows: 1
   :widths: 8 30 62

   * - Stage
     - Segments
     - Why in this order
   * - 1
     - loops
     - Both ends are fixed, so they have the least freedom.
   * - 2
     - long tails (``--long-tail``, 150 residues or more)
     - They reach far and collide with each other most often; later segments
       can avoid them easily.
   * - 3
     - shorter tails
     - They are quick to build and fit into the space that is left.

Within a stage all segments are first built independently, in parallel. The
results are then accepted one by one in a fixed order. A segment that overlaps
one accepted before it is refused and built again against the updated
structure, until none is left. A segment that is still refused on its fourth
try is built alone against everything.

Each worker receives only the part of the structure that its segment can
reach (``--crop-reach``), not the whole assembly.

Reproducibility
~~~~~~~~~~~~~~~

Because the results are accepted in a fixed order, Phase 3 gives the same
structure for the same ``--seed``, whatever the number of workers.

----

Phase 4: Relaxation
-------------------

With ``--relax`` a short energy minimisation in OpenMM removes the close
contacts that are left. The energy has

- bonds, angles and torsions with ideal values, which also repairs strained
  geometry at a loop junction;
- improper terms that keep planar groups planar and chiral centres as they are;
- a soft repulsion between non-bonded atoms that stays finite even for fully
  overlapping atoms.

Heavy atoms only. Deposited atoms that are allowed to move are held near their
positions by a restraint (``--relax-k``).

.. note::

   The minimisation is not bit-reproducible: two runs give results that differ
   in the last digits.

----

Performance
-----------

The time is set by the number and the length of the segments, and it scales
with the number of workers (``--jobs``). Two examples:

.. list-table::
   :header-rows: 1
   :widths: 14 40 14 14 18

   * - Entry
     - System
     - Gaps
     - Workers
     - Wall time
   * - 6CT0
     - 60 chains, template mode
     - 120
     - 10
     - 56 min
   * - 7R5K
     - 808 chains, 4.9 million atoms, tails up to 2,465 residues
     - 1,312
     - 40
     - 3.6 h

Very long tails dominate: in 7R5K the long-tail stage took 2.8 of the 3.6 hours.

----

Limits
------

- Protein only. DNA and RNA are kept as they are; their missing nucleotides
  are reported, not built.
- Residues without a template are a clash-free random conformation, not a
  prediction.
- Template domains are placed without overlaps, but where they sit relative
  to each other is not predicted.
