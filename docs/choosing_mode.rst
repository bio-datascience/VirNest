Choosing a mode
===============

Two choices define a VirNest run: the method (VirNest or VirNest-MG) and the
distance between contigs (unweighted UniFrac, Jaccard; weighted UniFrac and
cosine are also available).

Summary
-------

* **Default: VirNest-MG with unweighted UniFrac** (``--multigraph``,
  ``--distance-type unifrac_unweighted``, t = 0.1). In the manuscript benchmark it
  had the highest agreement with known genera and families.
* **VirNest** (``--no-multigraph``, t = 0.8) is the simpler model with a single
  protein hierarchy and a single gene-sharing network; useful as a comparison and
  when one global protein hierarchy is wanted.
* **Jaccard** instead of UniFrac when you want contigs compared only by identical
  protein clusters, without the protein hierarchy.

What the manuscript benchmark showed
------------------------------------

The manuscript compared the methods on simulated metagenomes (CAMISIM, 4,769
contigs from genomes of known taxonomy), measuring the agreement between the
VirNest groups and the known genera (at V-R 0) and families (at V-R 3) with the
adjusted mutual information (AMI):

* VirNest-MG with UniFrac had the highest agreement at both ranks.
* For VirNest, Jaccard agreed better with genera and UniFrac agreed better with
  families.

.. figure:: _static/img/benchmark_camisim.png
   :alt: Agreement with known genera and families against contig length
   :align: center
   :width: 100%

   Agreement (AMI) of the vOTU levels with the known genera (a) and families (b)
   of the simulated contigs, keeping contigs of at least 5 to 25 kb
   (Fig. 4 of the manuscript).

This is one benchmark on simulated data; results on other data sets can differ.
The comparison of V-R levels with genera and families is a heuristic based on
group sizes: VirNest rank levels are not ICTV ranks.

Methods
-------

.. list-table::
   :header-rows: 1
   :widths: 18 41 41

   * -
     - VirNest
     - VirNest-MG
   * - Protein hierarchy
     - one, joining all protein components under a common root
     - one per protein component
   * - Distances
     - one matrix over all contigs
     - one matrix per protein component
   * - Gene-sharing graph
     - simple graph, edge if distance < t
     - multigraph: one edge per component in which the distance is < t
   * - Default threshold t
     - 0.8
     - 0.1
   * - Options only for this method
     - ``--weighted-votu``, ``--weighted-tree``
     -

Distances
---------

.. list-table::
   :header-rows: 1
   :widths: 22 22 56

   * - ``--distance-type``
     - matrix
     - compares contigs by
   * - ``unifrac_unweighted`` (default)
     - presence/absence
     - shared branches of the protein hierarchy: related (not only identical)
       protein clusters count as shared evidence
   * - ``jaccard``
     - presence/absence
     - identical protein clusters only
   * - ``unifrac_weighted``
     - counts
     - protein hierarchy, weighted by the number of proteins per cluster
   * - ``cosine``
     - counts
     - angle between protein-cluster count profiles

Weighted UniFrac and cosine were not part of the manuscript benchmark.

Thresholds
----------

The threshold :math:`t` decides which contig pairs are linked in the gene-sharing
network. Keep the defaults (0.8 for VirNest, 0.1 for VirNest-MG, the values of
the manuscript) unless you have a reason to change them. Several thresholds can
be run at once (``--votu-thresholds 0.6 --votu-thresholds 0.8``); comparing the
partitions of nearby thresholds (for example with the adjusted Rand index) is a
simple check of robustness. A lower threshold links fewer contigs and leaves
more contigs unassigned.

Reference genomes
-----------------

``--use-reference`` (``run-pipeline`` only) adds NCBI viral RefSeq proteins, so
that reference genomes can fall into the same vOTUs as your contigs. A vOTU that
contains reference genomes suggests a relationship with known viruses, but it is
not a taxonomic assignment: check whether the references in a vOTU agree with
each other and whether the assignment is stable across nearby thresholds. The
reference mode was not used in the manuscript benchmark; for a de novo analysis
of your contigs leave it off.
