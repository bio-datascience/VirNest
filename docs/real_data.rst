Real data: from contigs to vOTU abundances (Example 3)
======================================================

This page runs the complete pipeline from contig sequences on 425 real virome
contigs, with a contig abundance table, as you would on your own data. It is
Example 3 of the repository (``examples/03_real_virome``) and takes about one
minute on a laptop.

Data
----

The inflammatory bowel disease (IBD) virome of Norman et al. (2015), public data
ENA PRJEB7772, with contigs assembled and classified as viral with ViroProfiler:

``examples/03_real_virome/data/contigs.fasta.gz``
   425 viral contigs (2.59 Mb, median length 6.0 kb).

``examples/03_real_virome/data/abundance.tsv.gz``
   Abundances of the 425 contigs (rows, first column ``contig_id``) in 20
   samples (columns, ENA run accessions).

The contigs are all contigs of two groups of an earlier VirNest-MG run on all
4,769 IBD contigs (``data/source_groups.csv``; selection script
``make_input.py``). The example needs more than a few dozen contigs because only
protein-network components with at least 60 proteins are clustered, and a
protein family has at most about one protein per contig: with a first selection
of 55 contigs, no component reached 60 proteins and nothing could be clustered.

.. note::

   On Apple Silicon Macs, the Intel build of MMseqs2 fails under Rosetta; install
   a native MMseqs2 first (:doc:`installation`).

Run it
------

.. code-block:: bash

   bash examples/03_real_virome/run.sh

The script removes ``examples/03_real_virome/output/`` from a previous run and
runs:

.. code-block:: bash

   virnest run-pipeline examples/03_real_virome/data/contigs.fasta.gz examples/03_real_virome/output \
       --multigraph \
       --distance-type unifrac_unweighted \
       --votu-thresholds 0.1 \
       --abundance-matrix examples/03_real_virome/data/abundance.tsv.gz \
       --seed 42

followed by ``examples/03_real_virome/summarize.py``. Apart from
``--abundance-matrix``, all options are the defaults.

What the log shows
------------------

.. code-block:: text

   Processed 425 contigs → 3,652 proteins                         (Prodigal)
   Processed 3,652 proteins → 381,842 similarity pairs            (MMseqs2)
   Number of components with greater than 60 nodes:  11  with a total of 2362 nodes
   Note: 1080 of 3442 proteins are in protein-network components with fewer than 60
   proteins and are not clustered (11 components kept).
   Note: 1 of 11 presence/absence matrices have fewer than 3 rows or columns; their
   distances were computed as Jaccard instead of UniFrac ...

Without ``--use-reference`` no reference annotation is made; the abundance
tables are written.

Results
-------

Measured on macOS (Apple M1 Pro, osx-64 environment, native MMseqs2 20.ae60e);
64 seconds for ``run-pipeline``:

* every contig has protein clusters and all 425 contigs are in a vOTU;
* 36 vOTUs at V-R 0 (``lev0``), 12 groups at V-R 1, 3 at V-R 2, then a single
  group up to the root;
* vOTU abundance tables for ``lev0`` to ``lev4``, each with 20 rows (samples).

The vOTU hierarchy (first rows):

.. code-block:: text

                                                     lev0         lev1         lev2  ...     lev_root
   ERR843913__NODE_13_length_11379_cov_504.614271  vOTU_lev0_0  vOTU_lev1_0  vOTU_lev2_0  ...  vOTU_lev_root_0
   ERR843913__NODE_26_length_6091_cov_552.781975   vOTU_lev0_1  vOTU_lev1_1  vOTU_lev2_0  ...  vOTU_lev_root_0
   ERR843913__NODE_31_length_5646_cov_83.417099    vOTU_lev0_2  vOTU_lev1_2  vOTU_lev2_1  ...  vOTU_lev_root_0

The V-R 1 groups with their size, the number of samples in which they are
detected and their total abundance (from ``vOTU_abundance_lev1_treshold_0.1.csv.gz``):

.. code-block:: text

                 contigs  samples_detected  total_abundance
   vOTU_lev1_4        69                15          94285.3
   vOTU_lev1_0        60                 9          78182.8
   vOTU_lev1_2        44                11          83123.4
   vOTU_lev1_5        40                10          72185.3
   ...
   vOTU_lev1_8        16                10          52389.5

Comparison with the source groups: all 147 contigs of one source group are in
one V-R 2 group (together with 26 contigs of the other source group); the other
source group is split into two V-R 2 groups. The adjusted Rand index with the
earlier run is 0.51 at ``lev0`` and 0.44 at ``lev1`` and ``lev2``. Exact
agreement is not expected: the earlier run used vConTACT2's protein network on all
4,769 contigs, this run an MMseqs2 network of 425 contigs.

Platform: the numbers are for macOS. graph-tool gives different, equally valid
partitions on Linux and macOS for the same seed, and the MMseqs2 version also
affects the protein network (see :doc:`reproducibility`). Two runs on the same
machine gave identical results.

Using the results
-----------------

.. code-block:: python

   import pandas as pd

   hier = "examples/03_real_virome/output/vOTU/hierarchy"
   votu = pd.read_csv(f"{hier}/vOTU_DF_treshold_0.1.csv.gz", index_col=0)
   abundance = pd.read_csv(f"{hier}/vOTU_abundance_lev1_treshold_0.1.csv.gz", index_col=0)

   # contigs of the largest V-R 1 group
   largest = votu["lev1"].value_counts().index[0]
   print(votu.index[votu["lev1"] == largest].tolist()[:5])

   # relative abundance of the V-R 1 groups per sample
   relative = abundance.div(abundance.sum(axis=1), axis=0)

For your own data, replace the two input files, keep the defaults, and check the
``Note:`` lines of the log, ``contigs_without_protein_clusters.txt`` and
``unassigned_contigs_treshold_0.1.txt`` (see :doc:`outputs`).
