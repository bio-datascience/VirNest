Overview
========

What VirNest does
-----------------

Viral metagenomics produces many contigs (assembled DNA fragments) of viruses,
most of which have no close relative in reference databases. VirNest groups such
contigs into **vOTUs** and nests the vOTUs into larger groups, without needing a
reference taxonomy. Two contigs end up in the same group when they share
**related proteins**; the protein relationships themselves are learned from the
data as a hierarchy of protein clusters.

Starting from contig sequences (or from an existing protein similarity network),
VirNest produces:

* a **protein hierarchy**: protein clusters (ProCs) and the larger groups they
  belong to;
* a **contig x protein-cluster presence/absence matrix**;
* **distances between contigs** (unweighted UniFrac over the protein hierarchy
  by default, or Jaccard / cosine);
* a **vOTU hierarchy**: for every contig its vOTU at the finest level and the
  groups it belongs to at every coarser level, plus a Newick tree of the vOTUs;
* optionally, **vOTU abundance tables**: contig abundances summed per vOTU at
  every level.

Concepts
--------

Viral contigs
   The input sequences: assembled viral contigs or complete viral genomes, in a
   FASTA file. Each contig is identified by the first word of its FASTA header.

Proteins
   Genes are predicted on every contig with Prodigal (metagenomic mode) and
   translated into proteins. Each protein belongs to exactly one contig.

Protein similarity network :math:`G_p`
   Proteins are nodes; two proteins are linked when an all-vs-all search
   (MMseqs2) finds a significant hit (E-value :math:`\le 10^{-5}` and bit score
   :math:`\ge 50` by default). The bit score is the edge weight. The network
   falls apart into connected components; only components with at least 60
   proteins are clustered.

Protein clusters (ProCs) and protein hierarchy
   A nested stochastic block model (nSBM) is fitted to every protein component.
   Its finest level groups the proteins into protein clusters (ProCs, groups of
   related proteins); its coarser levels group ProCs into larger and larger
   groups. This nested grouping is the protein hierarchy, a tree whose leaves are
   ProCs.

Presence/absence matrix
   For every contig and every ProC: 1 if the contig has a protein in that ProC,
   0 otherwise.

Distances between contigs
   Two contigs are close when they have the same or related ProCs. The default,
   unweighted UniFrac, measures the fraction of the protein hierarchy that is
   *not* shared by the two contigs, so two contigs with different but related
   ProCs (close in the hierarchy) are closer than two contigs with unrelated
   ProCs. Jaccard only counts identical ProCs.

Gene-sharing network
   Contigs are nodes; two contigs are linked when their distance is below a
   threshold :math:`t` (0.8 for VirNest, 0.1 for VirNest-MG). In VirNest-MG the
   links of all protein components are combined in a **multigraph**: two contigs
   that are close in several protein components are linked by several edges.

vOTUs and VirNest rank levels
   An nSBM fitted to the gene-sharing network gives the vOTU hierarchy. Its levels
   are called VirNest rank levels **V-R 0, V-R 1, ...** (columns ``lev0``,
   ``lev1``, ... in the output). ``lev0`` is the finest level: its groups are the
   vOTUs. Every level groups the groups of the level below, up to a single root
   (``lev_root``). These levels are data-driven; they are **not** ICTV ranks. In
   the manuscript, V-R 0 was compared with genera and V-R 3 with families, a
   heuristic based on group sizes.

vOTU abundance
   If you give a table of contig abundances per sample, VirNest sums the
   abundances of the contigs of every vOTU, at every level, giving
   sample x vOTU tables for downstream ecology.

Workflow
--------

.. figure:: _static/img/virnest_pipeline.png
   :alt: VirNest and VirNest-MG pipelines, panels a to i
   :align: center
   :width: 100%

   VirNest and VirNest-MG. (a) Viral contigs. (b) Proteins predicted from the
   contigs. (c) Protein similarity network with connected components
   :math:`g_p^{(k)}`. (d) An nSBM clusters the proteins of every component into
   ProCs. (e) VirNest joins all component hierarchies into one protein hierarchy;
   VirNest-MG keeps one hierarchy per component. (f) Contig x ProC
   presence/absence matrix. (g) Distances between contigs: one matrix for
   VirNest, one per protein component for VirNest-MG. (h) Thresholding gives a
   gene-sharing network, or a multigraph for VirNest-MG; an nSBM clusters it.
   (i) The vOTUs with their hierarchy, and the vOTU abundance matrix.

The same steps as text:

.. code-block:: text

   contigs (FASTA)
     -> Prodigal (-p meta)                    proteins
     -> MMseqs2 easy-search, all vs all       protein similarity network G_p
        (E-value <= 1e-5, bit score >= 50)
     -> components with >= 60 proteins
     -> nSBM per component                    ProCs + protein hierarchy per component
   VirNest:                                   VirNest-MG:
     join hierarchies under one root            keep hierarchies separate
     one presence/absence matrix                one matrix per component
     one UniFrac distance matrix                one UniFrac matrix per component
     edges where distance < 0.8                 edges where distance < 0.1, all
                                                components combined in a multigraph
     -> nSBM on the gene-sharing network      vOTU hierarchy (lev0 = vOTUs, ..., lev_root)
     -> optional: sum contig abundances per vOTU

``virnest run-pipeline`` runs all steps from contig sequences. ``virnest
run-network`` starts from an existing protein similarity network and a
protein-to-contig mapping (for example the protein network of vConTACT2, as in
the manuscript).

What VirNest does not do
------------------------

* It does not identify viral contigs: give it contigs that are already
  classified as viral (e.g. by geNomad, VirSorter2 or VIBRANT).
* It does not assign ICTV taxonomy. With ``--use-reference`` it can add NCBI
  viral RefSeq genomes to the analysis and report which reference genomes share
  a vOTU with your contigs (see :doc:`parameters`).
* It does not estimate abundances: the abundance table is an input.
