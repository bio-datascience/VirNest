Installation
============

VirNest is a Python package, but it depends on compiled libraries and tools that
are distributed through conda-forge and bioconda, not PyPI: ``graph-tool``
(stochastic block models), ``unifrac``, ``mmseqs2`` and ``prodigal``. Install the
environment with conda (or mamba), then install VirNest into it with
``pip install --no-deps``.

The repository has two environment files, both pinned to the versions used for
the manuscript (Python 3.10, graph-tool 2.67, unifrac 1.3, numpy 1.26.4,
scipy 1.13.1, scikit-bio 0.7.3, setuptools < 82):

``environment.yml``
   Linux (linux-64). Linux is the reference platform.

``environment-osx-64.yml``
   macOS. The same packages built for Intel Macs (osx-64); on Apple Silicon they
   run under Rosetta 2. It additionally pins ``libcxx=17.0.6``.

Linux
-----

.. code-block:: bash

   git clone https://github.com/bio-datascience/VirNest.git
   cd VirNest
   conda env create -f environment.yml        # or: mamba env create -f environment.yml
   conda activate virnest
   pip install --no-deps .

macOS (Intel)
-------------

.. code-block:: bash

   git clone https://github.com/bio-datascience/VirNest.git
   cd VirNest
   CONDA_SUBDIR=osx-64 conda env create -f environment-osx-64.yml
   conda activate virnest
   conda config --env --set subdir osx-64     # keeps later installs on Intel builds
   pip install --no-deps .

macOS (Apple Silicon, M1 to M4)
-------------------------------

``unifrac`` 1.3 has no native ``osx-arm64`` build, so the Intel environment is
used under Rosetta 2. Install Rosetta once (``softwareupdate --install-rosetta``)
and follow the macOS (Intel) instructions above; ``CONDA_SUBDIR=osx-64`` is
required.

.. warning::

   **MMseqs2 under Rosetta.** On the Apple M1 Pro used to test this
   documentation, the Intel (osx-64) build of MMseqs2 that conda installs
   (bioconda ``mmseqs2`` 16.747c6) stops immediately with *illegal instruction*
   (``SIGILL``, exit code 132): ``mmseqs version`` fails, and
   ``virnest run-pipeline`` fails in the protein-similarity step with
   ``died with <Signals.SIGILL: 4>``. ``virnest run-network`` does not use
   MMseqs2 and is not affected.

   A native Apple Silicon build of MMseqs2 works. Install it in a separate
   environment and make VirNest use it. VirNest looks for ``mmseqs`` first in the
   ``bin`` folder of the active environment and then on ``PATH``, so remove the
   Intel build from the VirNest environment:

   .. code-block:: bash

      CONDA_SUBDIR=osx-arm64 conda create -p ~/mmseqs-arm64 \
          --override-channels -c conda-forge -c bioconda mmseqs2
      ~/mmseqs-arm64/bin/mmseqs version               # must print a version
      conda remove -n virnest --force mmseqs2         # removes the Intel build only
      export PATH="$HOME/mmseqs-arm64/bin:$PATH"       # add this to your shell profile

   We verified that ``virnest run-pipeline`` runs with the native MMseqs2 binary
   (version 20.ae60e) on this machine (Example 3, :doc:`real_data`).
   Alternatively, run VirNest on Linux, in a Linux container, or on Google Colab.

Why ``pip install --no-deps``
-----------------------------

All dependencies come from conda. Without ``--no-deps``, pip may replace conda's
``scikit-bio`` (and other compiled packages) with PyPI wheels that do not work
with the pinned numpy. For development, ``pip install --no-deps -e .`` installs
VirNest in editable mode.

``pip check`` reports version conflicts in the metadata of some conda packages
(for example unifrac requests cython, scikit-bio 0.7.3 declares numpy >= 2). They
are harmless: the same combination was used for the manuscript and is tested.

Verify the installation
-----------------------

.. code-block:: bash

   virnest version                 # prints the installed VirNest version
   virnest --help
   mmseqs version                  # needed only by run-pipeline
   prodigal -v                     # needed only by run-pipeline
   python -c "import graph_tool.all, unifrac; print('graph-tool and unifrac OK')"

From the repository root, run the test suite. It takes about 2.5 minutes on an
Apple M1 Pro laptop; the regression tests compare results with frozen outputs of
your platform (see :doc:`reproducibility`):

.. code-block:: bash

   MPLBACKEND=Agg pytest -q tests

All tests should pass (46 at the time of writing). Then run the example
of :doc:`quickstart` (about 30 seconds).

Google Colab
------------

In Colab, install ``condacolab`` (``pip install -q condacolab``, then
``condacolab.install()``, which restarts the kernel). Then create a separate
environment from the repository's ``environment.yml``
(``mamba env create -p /usr/local/envs/virnest -f environment.yml``), install VirNest
into it (``/usr/local/envs/virnest/bin/python -m pip install --no-deps .``) and run
``/usr/local/envs/virnest/bin/virnest``. Colab sets ``MPLBACKEND`` to a notebook backend that subprocesses
cannot use; set ``MPLBACKEND=Agg`` before calling ``virnest`` from a cell
(``%env MPLBACKEND=Agg``).

Optional packages
-----------------

``toytree`` (the ``viz`` extra in ``pyproject.toml``) is only used for plotting
trees in notebooks; the pipeline does not need it.

If an installation step fails, see :doc:`troubleshooting`.
