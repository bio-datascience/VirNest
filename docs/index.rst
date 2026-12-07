VirNest documentation
=====================

VirNest groups viral contigs from metagenomes into **viral operational taxonomic
units (vOTUs)** and arranges the vOTUs in a **hierarchy** of nested groups. It
works on the proteins encoded by the contigs: proteins are grouped into protein
clusters with a nested stochastic block model (nSBM), contigs are compared by the
protein clusters they share, and a second nSBM groups the contigs.

The package provides two methods:

**VirNest**
   Builds one protein hierarchy for the whole protein network and one distance
   between each pair of contigs. Contigs closer than a threshold are linked, and
   the resulting gene-sharing network is clustered into a vOTU hierarchy.

**VirNest-MG** (default)
   Builds one protein hierarchy and one distance matrix for each component of
   the protein network. Each component links the contigs that are close in it,
   and all these links together form a multigraph, which is clustered into a
   vOTU hierarchy.

.. figure:: _static/img/virnest_pipeline.png
   :alt: The VirNest and VirNest-MG pipeline
   :align: center
   :width: 100%

   From contigs to a vOTU hierarchy. (a, b, c) Proteins of the viral contigs and
   their sequence-similarity network. (d, e) Protein clusters (ProCs) and their
   hierarchy, from a nested stochastic block model. (f, g) ProC presence/absence
   per contig and UniFrac distances between contigs. (h) Gene-sharing network:
   one graph (VirNest) or a multigraph with one edge type per protein component
   (VirNest-MG). (i) vOTU hierarchy and vOTU abundances.

Quick start
-----------

.. code-block:: bash

   # install (Linux; macOS: see Installation)
   conda env create -f environment.yml
   conda activate virnest
   pip install --no-deps .

   # from contigs and read counts to a vOTU hierarchy and vOTU abundances
   virnest run-pipeline contigs.fasta output/ --abundance-matrix abundance.tsv

   # or from an existing protein network (e.g. vConTACT2's)
   virnest run-network network.m8 mapping.csv output/

Each command runs VirNest-MG with UniFrac, the default. :doc:`quickstart` runs a
complete example in about 30 seconds.

Where to start
--------------

* New users: :doc:`overview` (concepts), :doc:`installation`, then
  :doc:`quickstart` (an example that runs in about 30 seconds).
* Running your own data: :doc:`inputs`, :doc:`tutorial_virnest_mg`,
  :doc:`real_data`, :doc:`parameters` and :doc:`outputs`.
* Choosing between VirNest, VirNest-MG and the distances: :doc:`choosing_mode`.
* How the method works: :doc:`method`.
* Reproducing results and the manuscript: :doc:`reproducibility`.

The three examples in the ``examples/`` folder of the repository are described in
:doc:`quickstart` (Example 1), :doc:`tutorial_virnest_mg` (Example 2) and
:doc:`real_data` (Example 3).

.. toctree::
   :maxdepth: 2
   :caption: User guide
   :hidden:

   overview
   installation
   quickstart
   inputs
   tutorial_virnest
   tutorial_virnest_mg
   choosing_mode
   parameters
   method
   outputs
   real_data

.. toctree::
   :maxdepth: 2
   :caption: Reference
   :hidden:

   api
   computational_requirements
   reproducibility
   troubleshooting
   citation_license
   faq
