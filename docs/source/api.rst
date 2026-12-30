API Reference
=============

The functions most scripts need are available from the package itself:

.. code-block:: python

   from mrbuilder import build, relax, build_fibril, build_core, Config

Main interface
--------------

.. toctree::
   :maxdepth: 1

   api/api
   api/config
   api/fibril

The phases of a build
---------------------

These modules do the work behind :func:`mrbuilder.api.build`. They are
documented for those who want to read or extend the code; their functions may
change between versions.

.. toctree::
   :maxdepth: 1

   api/assembly
   api/alignment
   api/templates
   api/complete
   api/segment
   api/schedule
   api/relaxation

Helpers
-------

.. toctree::
   :maxdepth: 1

   api/geometry
   api/rotamers
   api/structure_io
