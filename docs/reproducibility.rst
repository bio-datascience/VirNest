Reproducibility
===============

Determinism
-----------

VirNest results are **deterministic for a given seed on a given platform**:
running the same command twice on the same machine gives identical protein
clusters, distances and vOTU hierarchies. Results do not depend on Python's hash
seed (``PYTHONHASHSEED``) or on the order in which the file system lists files.
(VirNest 0.1.0 did depend on the hash seed; this was fixed in 0.1.2, see
``CHANGELOG.md``.)

The nSBM fits are stochastic optimisations. ``--seed`` (default 42) sets the
random seed of both nSBM steps (protein network and gene-sharing network).
Another seed can give a different partition that describes the network equally
well. To report the
robustness of a result, compare the partitions of a few seeds (for example with
the adjusted Rand index).

Platforms
---------

graph-tool gives **different, equally valid partitions on Linux and macOS** for
the same seed and the same input. Linux is the reference platform: the
manuscript results and the reference outputs of the regression tests were
produced on Linux. The regression tests keep frozen outputs per platform
(``tests/regression/expected/<platform>/``). The numbers in the examples of this
documentation were measured on macOS.

With ``run-pipeline``, the protein network also depends on the versions of
Prodigal and MMseqs2. ``environment.yml`` pins the Python packages but not these
two tools; record their versions (``prodigal -v``, ``mmseqs version``) with your
results.

What to report
--------------

* the VirNest version (``virnest version``; also in ``virnest_run_log.json``);
* the command and all parameters (``virnest_run_log.json`` for ``run-pipeline``);
* the seed and the operating system;
* the Prodigal and MMseqs2 versions (``run-pipeline``) or the source of the
  protein network (``run-network``).

Reproducing the manuscript
--------------------------

The manuscript results were produced with **VirNest 0.1.0** (git tag
``v0.1.0``), with ``run-network``-style runs on the protein network of vConTACT2.
The analysis code, data preparation and figure scripts are in the separate
repository `bio-datascience/VirNest-analysis
<https://github.com/bio-datascience/VirNest-analysis>`_, which pins VirNest 0.1.0.
Use that repository to reproduce the manuscript; this package documentation
describes the current version.

Later versions fixed bugs that change some results; ``CHANGELOG.md`` marks every
change of results with **[results]**. In particular, VirNest with Jaccard or
cosine distances merged protein clusters of different protein components in
0.1.0; this was fixed, and the manuscript's VirNest + Jaccard benchmark values
were regenerated with the fix (documented in the VirNest-analysis repository).
VirNest with UniFrac and VirNest-MG were not affected.

``run-network`` on vConTACT2's network and ``run-pipeline`` on the contig
sequences of the same data are different analyses (different protein networks)
and are not expected to give the same vOTUs.
