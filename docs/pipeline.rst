VirNest overview
====================

The VirNest pipeline infers viral operational taxonomic units (vOTUs) and their hierarchical relationships by constructing a gene-sharing network based on protein content overlap. Protein clusters (ProCs) are defined via a nested stochastic block model (nSBM) applied to a protein‐similarity network, and these hierarchies inform downstream multiscale analyses—either by aggregating vOTUs at different levels or by incorporating the tree structure directly into predictive models. We propose two variants, VirNest, and VirNest-MG.

.. image:: _static/images/Pipeline_virnest_virnest_mg_27.png
   :alt: VirNest pipeline
   :align: center


1. **Collect contigs**  
   Input set of viral contigs  
   :math:`C = \{c_1, c_2, \dots, c_M\}`, where :math:`M` is the number of contigs.

2. **Extract proteins**  
   For each :math:`c_m`, predict open reading frames with Prodigal and collect proteins  
   :math:`P = \{p_1, p_2, \dots, p_O\}`.

3. **Compute protein–protein network**  
   Build a similarity network :math:`G_p` over :math:`P` using MMseqs2 (sequence) or Foldseek (structure).  
   Adjacency matrix: :math:`A_p`.

4. **Cluster proteins (ProCs)**  
   For each connected component of :math:`G_p`, apply nSBM to infer clusters and a hierarchy  
   :math:`\tau_p^{(k)}`.

5. **Merge protein hierarchies**  
   Unite all component hierarchies into a global tree  
   :math:`\tau_p = \bigcup_k \tau_p^{(k)}`.

6. **Build presence–absence matrix**  
   Create :math:`P_A \in \{0,1\}^{M \times F}`, where :math:`F` is the number of ProCs; entry  
   :math:`(m,f)=1` if :math:`c_m` contains a protein in cluster :math:`f`.

7. **Compute UniFrac distances**  
   Treat :math:`Tau_p` as a hierarchy and :math:`P_A` as presence/absence for UniFrac,  
   yielding a distance matrix :math:`D_U \in \mathbb{R}^{M \times M}`.

8. **Construct gene-sharing network**  
   Threshold :math:`D_U` at :math:`t` to form :math:`G_v` over contigs; adjacency matrix :math:`A_v`.

9. **Cluster contigs (vOTUs)**  
   Apply nSBM to each connected component of :math:`G_v` to infer vOTUs and their hierarchy  
   :math:`\Tau_v`. Aggregate contigs within each vOTU to produce an abundance matrix  
   :math:`X \in \mathbb{N}^{n \times p}` for downstream analyses.

VirNest-MG
^^^^^^^^^^

VirNest-MG extends VirNest by retaining separate ProC hierarchies per protein–network component and constructing a **multigraph**:

- Steps 1–4 are identical to VirNest (protein extraction through ProC clustering).  
- For each component :math:`k`, compute a presence–absence matrix :math:`P_A^{(k)}` and its UniFrac distances :math:`D_U^{(k)}`.  
- Build a multigraph :math:`G_{mg}` where multiple edges link contigs below thresholds in different :math:`D_U^{(k)}`.  
- Cluster :math:`G_{mg}` with nSBM to obtain vOTUs :math:`\tau_{mg}` and aggregate contigs per vOTU.  


References
----------

.. bibliography::
   :cited:
   :style: unsrt

