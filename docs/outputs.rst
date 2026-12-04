Outputs
=======

Every run writes one output folder. The layout below is what VirNest |release|
writes; ``<t>`` is a vOTU threshold (one set of vOTU files per threshold) and
``<k>`` the index of a protein component (0, 1, ...). Folders that depend on the
distance are shown for the default, ``unifrac_unweighted``.

.. code-block:: text

   OUTPUT/
   ├── virnest_run_log.json                         run-pipeline only
   ├── intermediate/                                run-pipeline only
   │   ├── gene_prediction/
   │   │   ├── input_contigs.fasta                  copy of the input read by Prodigal
   │   │   ├── coords.gbk                           Prodigal gene coordinates
   │   │   └── prodigal_400_genus_s_ibd_contigs.fasta   predicted proteins
   │   └── virnest_input/
   │       ├── protein_similarity/net_only_genome_400_genus_virn.m8   MMseqs2 hits
   │       └── presence_absence_matrix/presence_absence_proteins_contigs.csv.gz
   ├── procs_results/
   │   ├── df_results/          protein clusters and protein hierarchy (tables)
   │   └── tree_results/        protein hierarchy (Newick; UniFrac only)
   ├── presence_absence_matrices/                   count_matrices/ for unifrac_weighted, cosine
   │   ├── DF_Presence_absence_treshold_2.csv.gz    VirNest
   │   ├── DF_Presence_Absence_MG_DF_<k>.csv.gz     VirNest-MG, one per component
   │   └── contigs_without_protein_clusters.txt
   ├── unifrac_unweighted_results/                  or jaccard_results/, cosine_results/,
   │   ├── Unifrac_<matrix file name>               unifrac_weighted_results/
   │   └── distance_report.json
   ├── temp/biom/                                   UniFrac input files (temporary)
   └── vOTU/
       ├── hierarchy/
       │   ├── vOTU_DF_treshold_<t>.csv.gz          the vOTU hierarchy
       │   ├── unassigned_contigs_treshold_<t>.txt
       │   └── vOTU_abundance_lev<l>_treshold_<t>.csv.gz   with --abundance-matrix
       └── virus_tree/
           └── vOTU_Tree_treshold_<t>.nwk

The file names keep the historical spelling ``treshold`` and some historical
names (``prodigal_400_genus_s_ibd_contigs.fasta``,
``net_only_genome_400_genus_virn.m8``); they do not depend on your data.

The vOTU hierarchy
------------------

``vOTU/hierarchy/vOTU_DF_treshold_<t>.csv.gz``
   The main result. Gzipped CSV, one row per contig that is in a vOTU; the index
   (first column, unnamed) is the contig identifier. Columns ``lev0``, ``lev1``,
   ..., ``levN`` and ``lev_root``: the group of the contig at each VirNest rank
   level. ``lev0`` (V-R 0) is the vOTU; each next level groups the groups of the
   previous one; ``lev_root`` is a single group. Values are labels such as
   ``vOTU_lev0_12``, ``vOTU_lev1_3``.

   .. code-block:: text

      ,lev0,lev1,lev2,lev3,lev4,lev_root
      ERR843913__NODE_13_length_11379_cov_504.614271,vOTU_lev0_0,vOTU_lev1_0,vOTU_lev2_0,vOTU_lev3_0,vOTU_lev4_0,vOTU_lev_root_0

   Labels are arbitrary: two runs can give the same groups with different labels.
   Compare partitions (for example with the adjusted Rand index), not labels.
   The number of levels depends on the data.

``vOTU/hierarchy/unassigned_contigs_treshold_<t>.txt``
   One contig identifier per line: contigs that have protein clusters (they are
   in a distance matrix) but are in no vOTU, because no distance to another
   contig is below :math:`t` or because ``--min-votu-size`` removed their
   gene-sharing component. Empty if every such contig is assigned.

``vOTU/virus_tree/vOTU_Tree_treshold_<t>.nwk``
   The vOTU hierarchy as a Newick tree. Leaves are vOTUs (``vOTU_lev0_<i>``),
   inner nodes are the groups of the higher levels; branch lengths 1 (see
   ``--weighted-tree`` in :doc:`parameters`). Contigs are not in the tree; use
   the table to map contigs to vOTUs.

``vOTU/hierarchy/vOTU_abundance_lev<l>_treshold_<t>.csv.gz``
   With ``--abundance-matrix``: one table per level ``lev0`` ... ``levN`` (no
   table for ``lev_root``). Rows: samples; columns: the groups of that level;
   values: the sum of the abundances of the contigs of the group in that sample.
   Contigs in no vOTU are not counted.

Annotated tables (``--use-reference``)
   ``vOTU_DF_treshold_<t>.annotated.csv.gz`` (all members of every vOTU,
   reference genomes with their RefSeq taxonomy) and
   ``vOTU_DF_treshold_<t>.taxonomy_annotated.csv.gz`` (your contigs with the
   majority taxonomy of the reference genomes in their group). When an abundance
   matrix is also given and the reference taxonomy is available, the run
   additionally writes ``vOTU_annotated_treshold_<t>.csv`` and
   ``vOTU_abundance_treshold_<t>_<level>.csv``. These files are not produced by
   the examples of this documentation.

Bookkeeping files
-----------------

``presence_absence_matrices/contigs_without_protein_clusters.txt``
   Contigs of the protein mapping with no protein in any protein cluster (all
   their proteins are without hits or in protein components smaller than the
   minimum size). They cannot be in a vOTU. The log also prints how many
   proteins were left out by the component-size filter (``Note: ... proteins are
   in protein-network components with fewer than 60 proteins``).

``<distance>_results/distance_report.json``
   .. code-block:: json

      {"distance_type": "unifrac_unweighted", "matrices": 11,
       "fallback_to_jaccard_or_cosine": ["DF_Presence_Absence_MG_DF_3.csv.gz"],
       "failed": []}

   ``matrices``: number of presence/absence (or count) matrices;
   ``fallback_to_jaccard_or_cosine``: matrices with fewer than 3 rows or columns,
   whose distances were computed as Jaccard (cosine for weighted UniFrac) instead
   of UniFrac (their result files keep the ``Unifrac_`` prefix); ``failed``:
   matrices whose distance computation raised an error (their contigs are missing
   from the vOTU step; the error message is included).

``virnest_run_log.json`` (``run-pipeline``)
   Time stamp, ``virnest_version``, all parameters (distance, multigraph, seeds,
   thresholds, filters) and the paths of the protein network and mapping used.
   Keep it with your results.

Intermediate results
--------------------

``procs_results/df_results/``
   Protein clusters and protein hierarchy as gzipped CSV tables: index = protein
   identifier, columns ``lev0`` (the ProC), ``lev1``, ... (higher groups).

   * VirNest with UniFrac: one table ``DF_result_PCs.csv.gz`` for the joined
     hierarchy, with labels ``ProC_lev0_<i>``, ... and a ``lev_root`` column.
   * VirNest-MG, and VirNest with Jaccard or cosine: one table per protein
     component, ``DF_<k>.csv.gz``, with integer labels that restart in every
     component (``ProC 5`` of component 0 and ``ProC 5`` of component 1 are
     different clusters).

``procs_results/tree_results/`` (UniFrac only)
   The protein hierarchy as Newick: ``Tree_result_PCs.nwk`` (VirNest) or
   ``TreeOF_DF_<k>.nwk`` (VirNest-MG, one per component). Leaves are ProCs.

``presence_absence_matrices/`` (``count_matrices/`` for count-based distances)
   Gzipped CSV, rows = ProCs, columns = contigs, values 0/1 (or counts). VirNest:
   one matrix ``DF_Presence_absence_treshold_2.csv.gz`` (the ``2`` is a historical
   name part, not a parameter); VirNest-MG: one matrix per protein component,
   containing only the contigs with a protein in that component.

``<distance>_results/`` (``unifrac_unweighted_results/``, ``jaccard_results/``, ...)
   One distance matrix per presence/absence matrix (``Unifrac_<matrix file>`` or
   ``Distance_<distance>_<matrix file>``), gzipped CSV, rows and columns =
   contigs. Only the part below the diagonal holds distances; the diagonal and the
   part above it are set to 1. To get a full symmetric matrix:

   .. code-block:: python

      import numpy as np, pandas as pd

      d = pd.read_csv("Unifrac_DF_Presence_Absence_MG_DF_0.csv.gz", index_col=0)
      low = np.tril(d.to_numpy(), k=-1)
      full = pd.DataFrame(low + low.T, index=d.index, columns=d.columns)

``intermediate/`` (``run-pipeline``)
   Prodigal and MMseqs2 results and the protein-to-contig mapping (columns
   ``protein_id,contig_id``). With ``--use-reference`` it also holds the merged
   query and reference files.

``temp/biom/``
   Temporary UniFrac input files of the last matrix; they can be deleted.

Reading the outputs in Python
-----------------------------

.. code-block:: python

   import pandas as pd

   out = "examples/03_real_virome/output"
   votu = pd.read_csv(f"{out}/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz", index_col=0)
   print(votu.nunique())                              # groups per level
   print(votu.groupby("lev1").size().describe())      # sizes of the V-R 1 groups

   abundance = pd.read_csv(f"{out}/vOTU/hierarchy/vOTU_abundance_lev1_treshold_0.1.csv.gz",
                           index_col=0)               # samples x V-R 1 groups
   relative = abundance.div(abundance.sum(axis=1), axis=0)
