Tutorial: VirNest
=================

This tutorial runs **VirNest** (one protein hierarchy, one gene-sharing network)
step by step on the protein network of 405 real virome contigs that ships with
the repository (``tests/regression/data/ibd_subset``; IBD virome of Norman et al.
2015, ENA PRJEB7772, protein network from vConTACT2). It takes about 10 seconds.
:doc:`tutorial_virnest_mg` runs VirNest-MG on the same data and compares the two.

Run it
------

From the repository root:

.. code-block:: bash

   DATA=tests/regression/data/ibd_subset
   virnest run-network $DATA/protein_network.tab.gz $DATA/protein_mapping.csv.gz \
       results/ibd_virnest_unifrac \
       --no-multigraph --distance-type unifrac_unweighted --votu-thresholds 0.8 --seed 42

``--no-multigraph`` selects VirNest; 0.8 is its default threshold. The output
folder must be new or empty.

What happens, step by step
--------------------------

The log shows the four steps; each writes a folder of the output.

**1. Protein clusters** (``procs_results/``). Hits with E-value
:math:`\le 10^{-5}` and bit score :math:`\ge 50` form the protein network. Its
connected components with at least 60 proteins are clustered with an nSBM, one
component at a time. On this subset only 5 components (502 of 6,600 proteins)
are large enough; the log says so:

.. code-block:: text

   Note: 6098 of 6600 proteins are in protein-network components with fewer than 60
   proteins and are not clustered (5 components kept).

VirNest joins the component hierarchies under one root into a single protein
hierarchy, written as a table (``df_results/DF_result_PCs.csv.gz``: one row per
protein, columns ``lev0`` = ProC, ``lev1``, ..., ``lev_root``) and as a Newick tree
whose leaves are ProCs (``tree_results/Tree_result_PCs.nwk``).

**2. Presence/absence matrix** (``presence_absence_matrices/``). One matrix,
ProCs x contigs, 1 if the contig has a protein in the ProC. Contigs with no
protein in any ProC are listed in ``contigs_without_protein_clusters.txt`` (173
contigs here; they cannot be in a vOTU).

**3. Distances** (``unifrac_unweighted_results/``). Unweighted UniFrac between
all pairs of contigs over the protein hierarchy (all branch lengths 1; see
:doc:`method`). ``distance_report.json`` records how many matrices were computed
and whether any fell back to Jaccard or failed.

**4. vOTUs** (``vOTU/``). Contigs at distance below 0.8 are linked in the
gene-sharing network, and an nSBM on this network gives the vOTU hierarchy:
``vOTU/hierarchy/vOTU_DF_treshold_0.8.csv.gz`` and the tree
``vOTU/virus_tree/vOTU_Tree_treshold_0.8.nwk``. Contigs with protein clusters but
no distance below 0.8 are listed in ``unassigned_contigs_treshold_0.8.txt``.

Look at the result
------------------

.. code-block:: python

   import pandas as pd

   votu = pd.read_csv("results/ibd_virnest_unifrac/vOTU/hierarchy/vOTU_DF_treshold_0.8.csv.gz",
                      index_col=0)
   print(len(votu), "contigs in a vOTU")
   print(votu.nunique())
   print(votu["lev0"].value_counts().head())     # largest vOTUs

Expected on macOS (seed 42): 232 contigs in a vOTU; 37 groups at ``lev0``, 11 at
``lev1``, 4 at ``lev2``, then 1. Linux can give a slightly different partition
(:doc:`reproducibility`).

VirNest with Jaccard
--------------------

The same with Jaccard distances between ProC profiles (no protein hierarchy is
used):

.. code-block:: bash

   virnest run-network $DATA/protein_network.tab.gz $DATA/protein_mapping.csv.gz \
       results/ibd_virnest_jaccard --no-multigraph --distance-type jaccard --votu-thresholds 0.8

Expected on macOS: 232 contigs in a vOTU, 28 groups at ``lev0``, 8 at ``lev1``.
The partition differs from the UniFrac one (adjusted Rand index 0.437 at
``lev0``); see :doc:`choosing_mode`.

From contig sequences
---------------------

With your own contigs, ``run-pipeline`` computes the protein network first:

.. code-block:: bash

   virnest run-pipeline contigs.fasta results/my_virnest --no-multigraph

VirNest-only options of ``run-pipeline``: ``--weighted-votu`` (gene-sharing edges
weighted by 1 - distance) and ``--weighted-tree`` (see :doc:`parameters`).

From Python
-----------

The command-line steps are Python functions (see :doc:`api`). This is what
``run-network`` does:

.. code-block:: python

   from virnest.utils.config import set_output_dir
   from virnest.utils.virnest_shared_utils import should_use_count_matrix, should_use_weighted_unifrac
   from virnest.run_virnest import (compute_protein_clusters, compute_presence_absence,
                                    compute_distance, compute_votu)

   network = "tests/regression/data/ibd_subset/protein_network.tab.gz"
   mapping = "tests/regression/data/ibd_subset/protein_mapping.csv.gz"
   multigraph, distance, seed = False, "unifrac_unweighted", 42

   set_output_dir("results/ibd_virnest_python")       # a new, empty folder
   pc_df, pc_tree = compute_protein_clusters(network, multigraph, 1e-5, 50, 2, 60, seed, distance)
   pa = compute_presence_absence(mapping, multigraph, pc_df, 2, distance, [2])
   dist = compute_distance(mapping, multigraph, pa, pc_tree, 2, distance,
                           should_use_weighted_unifrac(distance), should_use_count_matrix(distance))
   compute_votu([0.8], multigraph, dist, distance, random_seed=seed)

The arguments ``2`` and ``[2]`` are the no-effect parameters described in
:doc:`parameters`; ``60`` is the minimum protein-component size. For contig
sequences, use :func:`virnest.run_virnest.run_virnest`:

.. code-block:: python

   from virnest.run_virnest import run_virnest

   run_virnest(genome_file="contigs.fasta", output_dir="results/my_virnest",
               multigraph=False, distance_type="unifrac_unweighted",
               threshold_values=[0.8], random_seed=42)
