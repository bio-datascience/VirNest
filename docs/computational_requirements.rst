Computational requirements
==========================

Measured run times
------------------

The manuscript measured VirNest 0.1.0 (without reference genomes) on a machine
with 8 logical cores and 54.8 GB of RAM, on 12,429 contigs:

.. list-table::
   :header-rows: 1

   * - Method
     - Run time
   * - VirNest
     - 134.8 min
   * - VirNest-MG
     - 146.7 min

Most of the time was spent in the nSBM of the protein network (87.7 min). Memory
stayed below 12 GB. The run time grows faster than linearly with the number of
proteins, so the protein nSBM dominates for large data sets.

The examples of this documentation, on an Apple M1 Pro laptop (macOS, osx-64
environment under Rosetta):

.. list-table::
   :header-rows: 1

   * - Example
     - Input
     - Run time
   * - 1 (:doc:`quickstart`)
     - 529 proteins, 48 contigs, ``run-network``
     - 10-20 s per run
   * - 2 (:doc:`tutorial_virnest_mg`)
     - 10,087 proteins (502 clustered), 405 contigs, ``run-network``
     - 6-8 s per run
   * - 3 (:doc:`real_data`)
     - 425 contigs, 3,652 proteins, ``run-pipeline``
     - 64 s
   * - test suite (``pytest tests``)
     -
     - about 2.5 min

Practical advice
----------------

* Run small subsets first (one sample, or a few hundred contigs) to check inputs
  and parameters, then the full data set.
* For tens of thousands of contigs, plan for hours and run on a server or
  cluster node; keep several GB of free memory.
* MMseqs2 is called with ``--split-memory-limit 10G`` and uses all available
  cores (its default).
* ``--use-reference`` adds the proteins of the NCBI viral RefSeq v211 reference
  set to the protein network, which increases the run time and memory
  accordingly.
* Disk use is dominated by the MMseqs2 hit table in ``intermediate/`` and by the
  distance matrices (one dense matrix per protein component in VirNest-MG).
