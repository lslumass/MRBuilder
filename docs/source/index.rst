MRBuilder documentation
=======================

**MRBuilder** (Missing Residue Builder) builds the residues that a deposited
protein structure does not resolve: internal loops, N- and C-terminal tails of
any length, and folded domains. It works on single chains and on very large
assemblies, and it builds everything around what is already in the structure,
so the deposited coordinates stay where they are.

- Loops and tails as clash-free random coil, built in parallel
- Folded domains from predicted models (AlphaFold DB, ColabFold, AlphaFold 3):
  copied where a domain is partly resolved, placed as rigid bodies on flexible
  linkers where it is not
- Biological assemblies straight from a PDB ID, or your own structure and alignment
- Full-length amyloid fibrils from a deposited core, with ``buildfibril``

Proteins only: DNA and RNA are kept as deposited.

----

.. figure:: _static/building_scheme.png
   :width: 100%
   :align: center

   **The four phases of a build**

----

.. toctree::
   :caption: Contents:
   :maxdepth: 2

   quickstart
   templates
   fibril
   method
   options
   citation
   api
