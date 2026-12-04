Quickstart
==========

This page runs Example 1 of the repository: VirNest-MG and VirNest on a small
synthetic protein network with four planted groups of contigs. It takes about
30 seconds and needs only the installed environment (no MMseqs2, no Prodigal).

1. Run the example
------------------

From the repository root, with the environment activated:

.. code-block:: bash

   conda activate virnest
   bash examples/01_minimal/run.sh

The script writes the input to ``examples/01_minimal/data/`` (a protein hit table
``network.m8`` and a protein-to-contig mapping ``mapping.csv``; 529 proteins on
48 contigs in 4 groups of 12), runs ``virnest run-network`` twice and compares
the vOTUs with the planted groups. The VirNest-MG run is:

.. code-block:: bash

   virnest run-network examples/01_minimal/data/network.m8 examples/01_minimal/data/mapping.csv \
       examples/01_minimal/output/virnest_mg \
       --multigraph --distance-type unifrac_unweighted --votu-thresholds 0.1 \
       --min-protein-component-size 5 --seed 42

``--min-protein-component-size 5`` is needed only because the synthetic protein
families are tiny; keep the default (60) for real data.

2. Read the result
------------------

The main output is the vOTU hierarchy, one row per contig:

.. code-block:: python

   import pandas as pd

   votu = pd.read_csv("examples/01_minimal/output/virnest_mg/vOTU/hierarchy/"
                      "vOTU_DF_treshold_0.1.csv.gz", index_col=0)
   print(votu.head())
   print(votu.nunique())          # number of groups per VirNest rank level

.. code-block:: text

                      lev0         lev1  ...         lev4         lev_root
   g0_contig00  vOTU_lev0_0  vOTU_lev1_0  ...  vOTU_lev4_0  vOTU_lev_root_0
   g0_contig01  vOTU_lev0_1  vOTU_lev1_1  ...  vOTU_lev4_0  vOTU_lev_root_0

``lev0`` (V-R 0) holds the vOTUs; each further column groups the groups of the
column before, up to one root. Labels are arbitrary.

3. Expected numbers
-------------------

Measured on macOS (Apple M1 Pro, osx-64 environment):

.. list-table::
   :header-rows: 1

   * - Run
     - vOTUs at lev0
     - ARI with planted groups at lev0
   * - VirNest-MG (t = 0.1)
     - 7
     - 0.705 (no vOTU mixes groups; three groups are split in two)
   * - VirNest (t = 0.8)
     - 4
     - 1.000 (exact recovery)

On Linux the partitions can differ slightly: graph-tool gives different, equally
valid results on the two platforms for the same seed (see
:doc:`reproducibility`). The reason VirNest-MG splits groups in this toy data is
explained in ``examples/01_minimal/README.md``: every synthetic protein component
contains a single protein family, which does not happen in real data.

Next steps
----------

* Run on a real protein network: :doc:`tutorial_virnest_mg` (Example 2).
* Run from contig sequences, with abundances: :doc:`real_data` (Example 3).
* Prepare your own input: :doc:`inputs`.
