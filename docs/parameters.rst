Parameters
==========

All options of the command-line interface, with their defaults and effects.
``virnest <command> --help`` prints the same list. Invalid values are rejected
before anything is written (see :doc:`inputs`).

Commands
--------

``virnest run-pipeline GENOME_FILE OUTPUT [OPTIONS]``
   From contig sequences: Prodigal, MMseqs2, protein clustering, distances,
   vOTUs, and optionally vOTU abundances and reference annotation.

``virnest run-network PROTEIN_NETWORK PROTEIN_MAPPING OUTPUT [OPTIONS]``
   From an existing protein similarity network and protein-to-contig mapping
   (see :doc:`inputs`). The output folder must be new or empty. This is how the
   manuscript runs were made, on vConTACT2's protein network. It is not expected
   to give the same result as ``run-pipeline``, whose network is computed with
   MMseqs2.

``virnest version``
   Prints the installed VirNest version and the Python version. Report this
   version with your results.

Options of both commands
------------------------

.. list-table::
   :header-rows: 1
   :widths: 28 18 54

   * - Option
     - Default
     - Effect
   * - ``--multigraph`` / ``--no-multigraph``
     - ``--multigraph``
     - VirNest-MG (one hierarchy, distance matrix and set of edges per protein
       component, combined in a multigraph) or VirNest (one hierarchy, one
       distance matrix, one gene-sharing network). See :doc:`choosing_mode`.
   * - ``--distance-type``
     - ``unifrac_unweighted``
     - Distance between contigs: ``unifrac_unweighted`` and ``jaccard`` use the
       presence/absence matrix; ``unifrac_weighted`` and ``cosine`` use a count
       matrix (number of proteins of a contig in each ProC). UniFrac uses the
       protein hierarchy; Jaccard and cosine do not.
   * - ``--votu-thresholds``
     - 0.1 (VirNest-MG), 0.8 (VirNest)
     - Distance threshold :math:`t` in (0, 1]: two contigs are linked in the
       gene-sharing network if their distance is below :math:`t`. Repeat the
       option for several thresholds (``--votu-thresholds 0.6 --votu-thresholds
       0.8``); every threshold gives its own vOTU files.
   * - ``--e-value``
     - 1e-05
     - Keep protein hits with E-value at most this value.
   * - ``--bit-score``
     - 50
     - Keep protein hits with bit score at least this value.
   * - ``--seed``
     - 42
     - Random seed of the nSBM fits, for the protein network and the
       gene-sharing network. Results are deterministic for a seed on a platform;
       another seed can give a different, equally valid partition (see
       :doc:`reproducibility`).

Option of ``run-network`` only
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 28 18 54

   * - Option
     - Default
     - Effect
   * - ``--min-protein-component-size``
     - 60
     - Cluster only connected components of the protein network with at least
       this many proteins. Proteins of smaller components get no protein cluster.
       Lower it only for tiny test data (Example 1 uses 5).

``run-pipeline`` always uses 60 (the Python function ``run_virnest`` has the
argument ``min_protein_component_size``).

Options of ``run-pipeline`` only
--------------------------------

.. list-table::
   :header-rows: 1
   :widths: 28 18 54

   * - Option
     - Default
     - Effect
   * - ``--abundance-matrix``
     - none
     - Contig abundance table (see :doc:`inputs`); written as vOTU abundance
       tables, one per level and threshold.
   * - ``--min-votu-size``
     - 0
     - Drop connected components of the gene-sharing network with fewer contigs
       than this; their contigs are listed as unassigned.
   * - ``--weighted-votu`` / ``--no-weighted-votu``
     - off
     - VirNest only: weight the gene-sharing edges by 1 - distance in the vOTU
       nSBM. Rejected together with ``--multigraph``.
   * - ``--weighted-proteins`` / ``--no-weighted-proteins``
     - on
     - Use the bit scores as edge covariates (real-exponential distribution) in
       the protein nSBM. ``--no-weighted-proteins`` fits the protein network
       without edge weights. ``run-network`` always uses the bit scores.
   * - ``--weighted-tree`` / ``--no-weighted-tree``
     - on
     - Branch lengths of the vOTU tree (``vOTU/virus_tree/*.nwk``): on, padding
       nodes that the tree construction inserts get zero-length branches; off,
       all branches have length 1. In VirNest |release| the option is passed
       only to the vOTU step: it does not change the protein tree used for
       UniFrac (which always uses the default) nor the vOTU table.
   * - ``--use-reference`` / ``--no-use-reference``
     - off
     - Add the proteins of NCBI viral RefSeq v211 (prokaryotic viruses) before
       MMseqs2 and write annotated vOTU tables (see :doc:`inputs`). Needs
       internet access on the first use, or ``VIRNEST_REFERENCE_DIR``.
   * - ``--reference-prefix``
     - ``REFSEQ|``
     - Prefix added to the identifiers of reference proteins and genomes, to
       tell them apart from your contigs.

Options without effect (deprecated)
-----------------------------------

``run-pipeline`` still accepts two hidden options so that old command lines keep
working. They have no effect and will be removed:

* ``--protein-network-threshold`` (default 2),
* ``--min-protein-thresholds`` (default 2).

The Python functions keep the matching arguments (``protein_threshold`` /
``protein_network_threshold`` and ``min_protein_thresholds``); their values do
not change results.

Environment variables
---------------------

``VIRNEST_REFERENCE_DIR``
   Folder with the three reference files of ``--use-reference``; downloaded files
   are stored there.

``MPLBACKEND``
   Set to ``Agg`` if VirNest is started from a notebook (see
   :doc:`troubleshooting`).
