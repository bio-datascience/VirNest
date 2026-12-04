Troubleshooting
===============

Installation
------------

``graph-tool`` cannot be installed with pip
   graph-tool is only distributed through conda-forge. Create the environment
   from ``environment.yml`` / ``environment-osx-64.yml`` (:doc:`installation`).

``conda`` fails with ``403`` from ``repo.anaconda.com``
   The environment files use only conda-forge and bioconda (``nodefaults``). If
   your conda configuration adds the ``defaults`` channel anyway, add
   ``--override-channels -c conda-forge -c bioconda`` to the ``conda`` command.

Apple Silicon: no ``unifrac`` 1.3 for ``osx-arm64``
   Create the environment with ``CONDA_SUBDIR=osx-64`` (Intel builds under
   Rosetta) and keep it on osx-64 with ``conda config --env --set subdir osx-64``.

``ModuleNotFoundError: No module named 'pkg_resources'``
   unifrac 1.3 imports ``pkg_resources``, which setuptools 82 removed. Keep
   ``setuptools<82`` (``conda install "setuptools<82"``). The warning
   ``pkg_resources is deprecated`` printed at every run is harmless.

``Symbol not found ... __basic_string_common ... throw_length_error`` (macOS)
   libcxx 23 breaks unifrac 1.3. Keep ``libcxx=17.0.6``
   (``conda install libcxx=17.0.6``), as pinned in ``environment-osx-64.yml``.

``pip install .`` replaced scikit-bio or numpy
   Install VirNest with ``pip install --no-deps .``; if pip already replaced
   packages, recreate the environment.

``pip check`` reports conflicts
   Metadata conflicts of the conda packages (unifrac wants cython, scikit-bio
   0.7.3 declares numpy >= 2, ...) are expected and harmless; the same
   combination was used for the manuscript and is tested.

``virnest: command not found``
   Activate the environment (``conda activate virnest``) and install the package
   from the repository root (``pip install --no-deps .``).

Running
-------

``died with <Signals.SIGILL: 4>`` in the protein similarity step / ``mmseqs version`` exits with code 132
   The Intel build of MMseqs2 does not run under Rosetta on Apple Silicon. Use a
   native MMseqs2 (:doc:`installation`, Apple Silicon), Linux, or ``run-network``
   with a protein network computed elsewhere.

Matplotlib backend errors (Google Colab, Jupyter)
   Notebooks set ``MPLBACKEND`` to an inline backend that the ``virnest``
   subprocess cannot load. Set ``MPLBACKEND=Agg`` (``%env MPLBACKEND=Agg``).

``Invalid value: ...`` before the run starts
   A parameter is out of range or two options are incompatible; the message says
   which (see :doc:`parameters`). Nothing has been written.

``output directory ... is not empty`` (``run-network``)
   Use a new output folder for every run.

``run-pipeline`` finishes in seconds and reports steps as ``skipped (cached)``
   ``run-pipeline`` re-uses the results it finds in the output folder, even if
   the input or parameters changed. Use a new output folder for every run (or
   delete the old one).

``ValueError: Unsupported protein-network file`` (``run-network``)
   Protein networks must be ``.m8``, ``.tab``, ``.tsv``, ``.txt`` (tab-separated) or
   ``.csv``, optionally gzipped (:doc:`inputs`). Rename the file.

``ValueError: protein mapping ...: missing column(s) protein_id`` (``run-network``)
   The mapping needs a header with the columns ``protein_id`` and ``contig_id``
   (comma- or tab-separated; :doc:`inputs`).

``ValueError: no protein-network component has at least 60 proteins``
   No protein-network component reached the minimum size, so nothing can be
   clustered. This happens with small or very diverse data sets. Use more
   contigs; with ``run-network`` you can lower ``--min-protein-component-size``
   for exploration.

Many contigs are not in a vOTU
   Check ``contigs_without_protein_clusters.txt`` (contigs whose proteins are all
   in small protein components or without hits) and
   ``unassigned_contigs_treshold_<t>.txt`` (contigs with protein clusters but no
   distance below the threshold). See :doc:`outputs`.

``Reference taxonomy not found ... skipping annotation``
   Printed with ``--use-reference`` when the RefSeq taxonomy file is missing
   (set ``VIRNEST_REFERENCE_DIR``). The vOTU abundance tables are written anyway.

The vOTU labels differ between two runs
   Labels are arbitrary; compare partitions, not labels. If the partitions
   differ, check seed, platform and tool versions (:doc:`reproducibility`).
