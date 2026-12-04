Method
======

This page describes the computations of VirNest and VirNest-MG. Notation:
:math:`C` is the set of contigs, :math:`P` the set of predicted proteins, and
:math:`c(p)` the contig of protein :math:`p`.

1. Proteins and the protein similarity network
----------------------------------------------

Genes are predicted on every contig with Prodigal in metagenomic mode
(``prodigal -p meta``) and translated. All proteins are compared with all
proteins with MMseqs2 (``mmseqs easy-search``, default sensitivity). A hit
:math:`(p, q)` is kept if its E-value is at most :math:`10^{-5}` and its bit score
:math:`s_{pq}` is at least 50.

The protein similarity network :math:`G_p = (P, E_p)` has an edge between
:math:`p` and :math:`q` for every kept hit, with weight :math:`s_{pq}`. Its
connected components :math:`g_p^{(1)}, \dots, g_p^{(K)}` with at least 60
proteins are clustered; proteins of smaller components get no protein cluster.

``run-network`` starts here, with a network computed elsewhere (in the
manuscript: the protein network of vConTACT2).

2. Nested stochastic block model (nSBM)
---------------------------------------

A stochastic block model (SBM) explains a network by a partition of its nodes
into groups such that the number of edges between two nodes depends on their
groups. VirNest uses the **degree-corrected** SBM, which also accounts for the
number of edges of each node, so that groups are not formed by node degree
alone. The **nested** SBM (Peixoto, 2014) treats the groups of one level as the
nodes of a network at the next level and partitions them again, which gives a
hierarchy of partitions

.. math::

   b^{(0)}: \text{nodes} \to \text{groups at level 0}, \quad
   b^{(1)}: \text{groups at level 0} \to \text{groups at level 1}, \quad \dots

up to a single group. The number of groups and of levels is inferred, by
minimising the description length of the network (the amount of information
needed to describe the model and the network given the model). The fit is done
with graph-tool (``minimize_nested_blockmodel_dl``); it is a stochastic
optimisation whose result depends on the random seed (``--seed``).

For the protein network, the bit scores are included as edge covariates with a
real-exponential distribution, so that groups also reflect the strength of the
similarities (``--no-weighted-proteins`` in ``run-pipeline`` switches this off).

3. Protein clusters and protein hierarchies
-------------------------------------------

The nSBM is fitted to every protein component :math:`g_p^{(k)}`. Level 0 of the
fit defines the **protein clusters (ProCs)** of the component; the higher
levels group ProCs into larger groups. Written as a tree (leaves: ProCs; inner
nodes: groups of the higher levels), this is the protein hierarchy
:math:`T^{(k)}` of component :math:`k`.

* **VirNest** joins the trees :math:`T^{(1)}, \dots, T^{(K)}` under a common root
  into one protein hierarchy :math:`T`.
* **VirNest-MG** keeps the :math:`K` trees separate.

All branches have length 1 (unit branch lengths).

4. Presence/absence matrix
--------------------------

For a contig :math:`v` and a ProC :math:`j`,

.. math::

   X_{jv} = \begin{cases} 1 & \text{if } c(p) = v \text{ for some protein } p \in j,\\
                         0 & \text{otherwise.} \end{cases}

VirNest builds one matrix over all ProCs; VirNest-MG builds one matrix
:math:`X^{(k)}` per component, with the ProCs of component :math:`k` and the
contigs that have at least one of them. For ``unifrac_weighted`` and ``cosine``,
:math:`X_{jv}` is the number of proteins of :math:`v` in :math:`j` instead.

5. Distances between contigs
----------------------------

**Unweighted UniFrac** (default). For a tree with branches :math:`i` of length
:math:`\ell_i`, let :math:`a_i = 1` if contig :math:`u` has a ProC below branch
:math:`i` and :math:`a_i = 0` otherwise, and :math:`b_i` the same for contig
:math:`v`. Then

.. math::

   d_U(u, v) = \frac{\sum_i \ell_i \, |a_i - b_i|}{\sum_i \ell_i \, \max(a_i, b_i)} ,

the fraction of the branches leading to the ProCs of either contig that lead to
the ProCs of only one of them. Two contigs with different but related ProCs
(sharing a parent group in the protein hierarchy) share the branches above those
ProCs and are therefore closer than two contigs with unrelated ProCs. VirNest
computes :math:`d_U` over :math:`T`; VirNest-MG computes
:math:`d_U^{(k)}` over every :math:`T^{(k)}` with :math:`X^{(k)}`. Distances are
computed with the ``unifrac`` package.

**Jaccard.** With :math:`J_u` the set of ProCs of contig :math:`u`,

.. math::

   d_J(u, v) = 1 - \frac{|J_u \cap J_v|}{|J_u \cup J_v|} .

Only identical ProCs count; the protein hierarchy is not used.

**Cosine** (on count profiles :math:`x_u`):
:math:`d_C(u, v) = 1 - x_u \cdot x_v / (\lVert x_u \rVert \lVert x_v \rVert)`.
**Weighted UniFrac** uses the count matrix and the protein hierarchy, as
implemented in the ``unifrac`` package.

**Small matrices.** UniFrac is not computed for a presence/absence matrix with
fewer than 3 ProCs or fewer than 3 contigs; its distances are computed with
Jaccard (cosine for weighted UniFrac) instead, and the file is listed in
``distance_report.json``. This happens mainly in VirNest-MG, for small
components.

6. Gene-sharing network and multigraph
--------------------------------------

**VirNest.** The gene-sharing network :math:`G_v = (C', E_v)` has the edges

.. math::

   E_v = \{\, (u, v) : d(u, v) < t \,\}, \qquad t = 0.8 \text{ by default.}

**VirNest-MG.** Every component contributes its own edges, and the edges of all
components are combined in a multigraph :math:`G_{mg}`:

.. math::

   E_{mg} = \biguplus_{k=1}^{K} \{\, (u, v) : d^{(k)}(u, v) < t \,\}, \qquad
   t = 0.1 \text{ by default,}

where :math:`\biguplus` keeps repeated pairs: two contigs close in three
components are linked by three edges, so the multigraph records in how many
protein components two contigs are similar.

:math:`C'` contains the contigs with at least one edge. Contigs with protein
clusters but no distance below :math:`t` are in no vOTU and are listed in
``unassigned_contigs_treshold_<t>.txt``; contigs without protein clusters are
listed in ``contigs_without_protein_clusters.txt``.

7. vOTU hierarchy
-----------------

An nSBM (degree-corrected, unweighted by default) is fitted to :math:`G_v` or
:math:`G_{mg}`. Level 0 of the fit defines the **vOTUs**; the higher levels group
vOTUs into larger groups. The levels are called VirNest rank levels V-R 0,
V-R 1, ... (columns ``lev0``, ``lev1``, ...); a final column ``lev_root`` holds
the common root. If the gene-sharing network has several connected components,
the components are clustered separately and joined under the common root.

The levels are defined by the model, not by taxonomy. In the manuscript, V-R 0
was compared with viral genera and V-R 3 with families, a heuristic based on the
sizes of the groups; V-R levels are not ICTV ranks.

8. vOTU abundance
-----------------

Given contig abundances :math:`A_{sv}` (sample :math:`s`, contig :math:`v`), the
abundance of a group :math:`g` of level :math:`\ell` in sample :math:`s` is

.. math::

   A^{(\ell)}_{sg} = \sum_{v \in g} A_{sv} ,

for every level except the root. Contigs in no vOTU are not counted.

References
----------

* Hyatt D. et al. (2010) Prodigal: prokaryotic gene recognition and translation
  initiation site identification. *BMC Bioinformatics* 11:119.
* Steinegger M., Söding J. (2017) MMseqs2 enables sensitive protein sequence
  searching for the analysis of massive data sets. *Nature Biotechnology*
  35:1026-1028.
* Peixoto T. P. (2014) Hierarchical block structures and high-resolution model
  selection in large networks. *Physical Review X* 4:011047.
* Peixoto T. P. (2018) Nonparametric weighted stochastic block models.
  *Physical Review E* 97:012306.
* Lozupone C., Knight R. (2005) UniFrac: a new phylogenetic method for comparing
  microbial communities. *Applied and Environmental Microbiology* 71:8228-8235.
* Bin Jang H. et al. (2019) Taxonomic assignment of uncultivated prokaryotic
  virus genomes is enabled by gene-sharing networks (vConTACT2). *Nature
  Biotechnology* 37:632-639.
