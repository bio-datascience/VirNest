Tutorial: VirNest-MG (Example 2)
================================

This tutorial runs **VirNest-MG**, the default method, and compares it with
VirNest and with Jaccard distances. It is Example 2 of the repository
(``examples/02_virnest_vs_mg``) and takes about 30 seconds.

.. figure:: _static/img/virnest_pipeline.png
   :alt: VirNest and VirNest-MG
   :align: center
   :width: 100%

   VirNest (left of each panel) and VirNest-MG (right): VirNest-MG keeps one
   protein hierarchy, presence/absence matrix and distance matrix per protein
   component (e, f, g) and joins the components in a multigraph (h).

How VirNest-MG differs from VirNest
-----------------------------------

The protein similarity network usually has several connected components, and
different components can carry different signals (for example conserved
structural genes in one component, lineage-specific genes in another).
VirNest joins all component hierarchies into one tree and computes one distance
per pair of contigs. VirNest-MG keeps the components apart:

1. one protein hierarchy per component (``procs_results/df_results/DF_<k>.csv.gz``,
   ``procs_results/tree_results/TreeOF_DF_<k>.nwk``);
2. one presence/absence matrix per component
   (``presence_absence_matrices/DF_Presence_Absence_MG_DF_<k>.csv.gz``);
3. one UniFrac distance matrix per component, between the contigs that have
   protein clusters in that component;
4. in every component, an edge between two contigs whose distance is below
   :math:`t` (default 0.1); the edges of all components together form a
   **multigraph**: two contigs that are close in three components are linked by
   three edges;
5. an nSBM on the multigraph gives the vOTU hierarchy.

The threshold scales of the two methods differ (0.1 and 0.8 by default): in
VirNest-MG each distance is computed within one component, where related contigs
share most of their protein clusters.

Data
----

The protein network of 405 contigs of the IBD virome (Norman et al. 2015, ENA
PRJEB7772; contigs assembled with ViroProfiler; network computed with vConTACT2
on the full data set and restricted to these contigs):
``tests/regression/data/ibd_subset/protein_network.tab.gz`` (37,799 hits) and
``protein_mapping.csv.gz`` (10,087 proteins).

Run it
------

.. code-block:: bash

   bash examples/02_virnest_vs_mg/run.sh

which runs (``NET`` and ``MAP`` are the two files above,
``OUT=examples/02_virnest_vs_mg/output``):

.. code-block:: bash

   virnest run-network $NET $MAP $OUT/virnest_unifrac   --no-multigraph --distance-type unifrac_unweighted --votu-thresholds 0.8 --seed 42
   virnest run-network $NET $MAP $OUT/virnest_jaccard   --no-multigraph --distance-type jaccard            --votu-thresholds 0.8 --seed 42
   virnest run-network $NET $MAP $OUT/virnestmg_unifrac --multigraph    --distance-type unifrac_unweighted --votu-thresholds 0.1 --seed 42
   virnest run-network $NET $MAP $OUT/virnestmg_jaccard --multigraph    --distance-type jaccard            --votu-thresholds 0.1 --seed 42
   python examples/02_virnest_vs_mg/compare.py $OUT $MAP

``compare.py`` reads each vOTU table, ``distance_report.json``,
``contigs_without_protein_clusters.txt`` and ``unassigned_contigs_treshold_<t>.txt``,
and computes the adjusted Rand index (ARI) between the runs.

Results
-------

Measured on macOS (Apple M1 Pro; Linux can differ, see :doc:`reproducibility`):

.. list-table::
   :header-rows: 1

   * - Run
     - contigs in a vOTU
     - no protein cluster
     - unassigned at t
     - groups per level (lev0, lev1, lev2, ...)
   * - VirNest, UniFrac, t = 0.8
     - 232
     - 173
     - 0
     - 37, 11, 4, 1, 1, root
   * - VirNest, Jaccard, t = 0.8
     - 232
     - 173
     - 0
     - 28, 8, 1, root
   * - VirNest-MG, UniFrac, t = 0.1
     - 231
     - 173
     - 1
     - 32, 13, 4, 1, 1, root
   * - VirNest-MG, Jaccard, t = 0.1
     - 231
     - 173
     - 1
     - 32, 13, 4, 1, 1, root

ARI between the ``lev0`` partitions (on the contigs that both runs assign):

.. list-table::
   :header-rows: 1

   * -
     - VirNest Jaccard
     - VirNest-MG UniFrac
     - VirNest-MG Jaccard
   * - VirNest UniFrac
     - 0.437
     - 0.456
     - 0.456
   * - VirNest Jaccard
     -
     - 0.624
     - 0.624
   * - VirNest-MG UniFrac
     -
     -
     - 1.000

Reading the results
-------------------

**Contigs without protein clusters.** 173 of 405 contigs have no protein in a
protein cluster in every run. Only 5 protein components (502 of 6,600 proteins)
reach the minimum of 60 proteins, because the subset keeps only the hits among
405 of the 4,769 contigs of the full data set and so cuts most components. This
is a property of the subset; on the full network many more proteins are
clustered. On your own data, look at the ``Note:`` lines of the log and at
``contigs_without_protein_clusters.txt``.

**Unassigned contigs.** In VirNest-MG one contig has protein clusters but no
distance below 0.1 to any other contig, so it is in no vOTU
(``unassigned_contigs_treshold_0.1.txt``).

**Small matrices.** One of the five VirNest-MG presence/absence matrices has
fewer than 3 rows or columns, too small for UniFrac; its distances were computed
as Jaccard, as recorded in ``distance_report.json``.

**VirNest vs VirNest-MG.** The two methods give clearly different partitions
(ARI 0.44 to 0.62). **UniFrac vs Jaccard.** Within VirNest they differ (ARI
0.437); within VirNest-MG they give the same partition on this subset. This is an
observation on a small subset without known taxonomy; it shows that the choice
matters, not which choice is better. For a benchmark against known taxonomy, see
:doc:`choosing_mode`.

From contig sequences
---------------------

VirNest-MG is the default of ``run-pipeline``:

.. code-block:: bash

   virnest run-pipeline contigs.fasta results/my_virnest_mg

See :doc:`real_data` for a complete run from sequences with abundances.
