FAQ
===

What is the difference between VirNest and VirNest-MG?
------------------------------------------------------

VirNest joins the protein hierarchies of all protein-network components into one
tree, computes one distance per pair of contigs and builds one gene-sharing
network. VirNest-MG keeps the components apart: one distance matrix per
component, and one edge per component in which two contigs are close, combined
in a multigraph. See :doc:`method` and :doc:`choosing_mode`.

Which mode should I use?
------------------------

Start with the default, VirNest-MG with unweighted UniFrac. In the manuscript
benchmark it had the highest agreement with known genera and families. See
:doc:`choosing_mode` for what the benchmark showed for the other combinations.

Are the vOTU levels taxonomic ranks?
------------------------------------

No. The VirNest rank levels (V-R 0 = ``lev0``, V-R 1, ...) are the levels of the
fitted nested block model. In the manuscript V-R 0 was compared with genera and
V-R 3 with families, based on group sizes; this is a heuristic, not an
equivalence with ICTV ranks.

Why are some of my contigs in no vOTU?
--------------------------------------

Either none of their proteins is in a protein cluster (listed in
``contigs_without_protein_clusters.txt``: their proteins have no hits or are in
protein components smaller than 60 proteins) or they have protein clusters but no
distance below the threshold to any other contig (listed in
``unassigned_contigs_treshold_<t>.txt``). See :doc:`outputs`.

Why do I get no vOTUs at all on a small data set?
-------------------------------------------------

Only protein-network components with at least 60 proteins are clustered. A
protein family has at most about one protein per contig, so a data set needs
groups of more than about 60 related contigs. See :doc:`troubleshooting`.

Why do I get different vOTUs on Linux and macOS, or with another seed?
----------------------------------------------------------------------

The nSBM fits are stochastic optimisations, and graph-tool gives different,
equally valid results on the two platforms for the same seed. Results are
deterministic for a seed on a platform. See :doc:`reproducibility`.

Can I use the protein network of vConTACT2?
-------------------------------------------

Yes, with ``virnest run-network`` and a protein-to-contig mapping (comma- or tab-separated)
with the columns ``protein_id`` and ``contig_id``. This is how the manuscript
runs were made. See :doc:`inputs` and :doc:`tutorial_virnest_mg`.

Do ``run-network`` and ``run-pipeline`` give the same result on the same data?
------------------------------------------------------------------------------

Not in general: they use different protein networks (for example vConTACT2's
versus MMseqs2's), and the protein network determines everything downstream.

How do I get vOTU abundances?
-----------------------------

Give a contig abundance table with ``--abundance-matrix`` to ``run-pipeline``.
VirNest sums contig abundances per group at every level
(``vOTU_abundance_lev<l>_treshold_<t>.csv.gz``). See :doc:`real_data`.

What does ``--use-reference`` do?
---------------------------------

It adds the proteins of the NCBI viral RefSeq v211 prokaryotic virus genomes
(the reference set distributed with vConTACT2) to your proteins, so that
reference genomes can share vOTUs with your contigs, and writes annotated vOTU
tables. A vOTU that contains reference genomes is a hint, not a taxonomic
assignment: check whether the references in it agree. For a de novo analysis
(and for benchmarking), leave it off. See :doc:`inputs`.

Can I run several thresholds at once?
-------------------------------------

Yes: ``--votu-thresholds 0.6 --votu-thresholds 0.8``. Every threshold gets its
own vOTU files; the protein clusters and distances are computed once.

How do I reproduce the manuscript?
----------------------------------

Use the repository bio-datascience/VirNest-analysis, which pins VirNest 0.1.0;
see :doc:`reproducibility`.
