Inputs
======

VirNest has two entry points with different inputs:

.. list-table::
   :header-rows: 1
   :widths: 22 39 39

   * -
     - ``virnest run-pipeline``
     - ``virnest run-network``
   * - Starts from
     - contig sequences (FASTA)
     - a protein similarity network and a protein-to-contig mapping
   * - External tools
     - Prodigal and MMseqs2 (in the conda environment)
     - none
   * - Optional inputs
     - contig abundance table; NCBI viral RefSeq reference genomes
     - none
   * - Typical use
     - new data sets
     - re-using an existing network (e.g. vConTACT2's), as in the manuscript

Both use graph-tool (nSBM) and, for UniFrac distances, unifrac.

Contig sequences (``run-pipeline``)
-----------------------------------

A nucleotide FASTA file with extension ``.fa``, ``.fasta`` or ``.fna``,
optionally gzipped (``.fa.gz``, ``.fasta.gz``, ``.fna.gz``). The input file is
not modified; Prodigal reads a copy written to ``intermediate/gene_prediction/``
in the output folder.

* **Contig identifier** = first word of the FASTA header (text up to the first
  space). ``>contig_17 length=5120 circular`` gives the contig ``contig_17``.
* **Protein identifiers** are created by Prodigal as ``<contig_id>_<n>``
  (``contig_17_1``, ``contig_17_2``, ...), and VirNest recovers the contig of a
  protein by removing the last ``_<n>``. Contig identifiers may contain
  underscores.
* **Identifiers must be unique.** VirNest does not check this: a FASTA file with
  a repeated identifier runs without warning, and the proteins of the two records
  get the same identifiers. Check with, for example,
  ``grep '>' contigs.fasta | cut -d' ' -f1 | sort | uniq -d`` (no output = unique).
* Give contigs that are already classified as viral. Very short contigs carry
  few proteins and are likely to end up without protein clusters.
* Protein components are clustered only if they have at least 60 proteins (not
  adjustable in ``run-pipeline``). Small data sets (fewer than roughly 100
  related contigs) may have no component that large; then no contig can be
  clustered and the run ends without a vOTU table (see :doc:`troubleshooting`).

Contig abundance table (optional, ``run-pipeline --abundance-matrix``)
----------------------------------------------------------------------

A table of contig abundances per sample (for example coverage, read counts or
normalised abundances; VirNest only sums them):

* comma-separated (``.csv``) or tab-separated; a file is read as tab-separated if
  ``.tsv`` occurs in its name (``.tsv``, ``.tsv.gz``), otherwise as
  comma-separated (``.csv``, ``.txt``, ``.csv.gz``); ``.gz`` is decompressed;
* first column: identifiers, used as row names; first row: column names;
* either orientation: contigs x samples or samples x contigs (VirNest uses the
  orientation in which more contig identifiers match);
* contig identifiers must match the FASTA identifiers. A trailing ``-cat_<n>``
  (added by some viral prediction tools) is ignored if no identifier matches
  directly.

Contigs of the table that are in no vOTU are ignored; contigs of the vOTU
hierarchy that are missing from the table are not counted. Example:
``examples/03_real_virome/data/abundance.tsv.gz``.

.. code-block:: text

   contig_id                                       ERR843915  ERR843921  ...
   ERR843913__NODE_13_length_11379_cov_504.614271  0.0        12.7       ...

Protein similarity network (``run-network``)
--------------------------------------------

Protein-protein hits in BLAST tabular format (``-outfmt 6``; MMseqs2
``easy-search`` writes the same format): 12 columns without header,

``query, target, identity, alignment length, mismatches, gap openings,
query start, query end, target start, target end, E-value, bit score``.

Only query, target, E-value and bit score are used. Hits are kept if
E-value :math:`\le` ``--e-value`` (default :math:`10^{-5}`) and bit score
:math:`\ge` ``--bit-score`` (default 50). vConTACT2's ``protein_network.tab``
can be used directly.

Accepted files (verified with VirNest |release|):

* tab-separated: ``.m8``, ``.tab``, ``.tsv``, ``.txt``;
* comma-separated: ``.csv``;

each optionally gzipped (``.gz``). Other extensions are rejected with a message.

Protein-to-contig mapping (``run-network``)
-------------------------------------------

A comma- or tab-separated table (optionally gzipped; the separator is detected from the header line) with a header and
at least the columns ``protein_id`` and ``contig_id``; other columns are ignored
(vConTACT2's ``gene_to_genome`` style tables with extra columns work).

.. code-block:: text

   protein_id,contig_id
   g0_contig00_1,g0_contig00
   g0_contig00_2,g0_contig00

* ``protein_id`` must match the query/target identifiers of the network.
* Each protein must map to one contig; duplicated ``protein_id`` rows are
  reported with a note. A mapping without the columns ``protein_id`` and
  ``contig_id`` is rejected with a message naming the columns found.
* Proteins of the network that are missing from the mapping are ignored without
  warning; their contigs are then not listed anywhere. Proteins of the mapping
  without hits are simply not in the network.

Reference genomes (optional, ``run-pipeline --use-reference``)
--------------------------------------------------------------

With ``--use-reference`` the proteins of NCBI viral RefSeq (prokaryotic viruses,
release v211, as distributed with vConTACT2) are added to your proteins before
MMseqs2, and the vOTU tables are annotated with the reference genomes they
contain. The three reference files are downloaded from the vConTACT2 repository
(`bitbucket.org/MAVERICLab/vcontact2
<https://bitbucket.org/MAVERICLab/vcontact2/src/master/vcontact2/data/>`_) on the
first use:

* ``ViralRefSeq-prokaryotes-v211.faa.gz`` (proteins),
* ``ViralRefSeq-prokaryotes-v211.protein2contig.csv`` (protein-to-genome mapping),
* ``ViralRefSeq-prokaryotes-v211.Merged-reference.csv`` (taxonomy).

To use files that you downloaded yourself (or a machine without internet), put
them in one folder and set ``VIRNEST_REFERENCE_DIR`` to that folder. Reference
identifiers get the prefix ``REFSEQ|`` (``--reference-prefix``). The reference
mode adds tens of thousands of proteins and increases the run time accordingly.
It was not used for the benchmarks of the manuscript and is not exercised by the
examples of this documentation.

Invalid parameters
------------------

Both commands check the options before anything is written: an unknown
``--distance-type``, a threshold outside (0, 1], a negative ``--seed``,
``--min-votu-size`` or ``--min-protein-component-size`` below 1, and
``--weighted-votu`` together with ``--multigraph`` are rejected with a message,
for example:

.. code-block:: text

   Invalid value: --votu-thresholds must be in (0, 1] (got 1.5)

``run-network`` also refuses an output folder that is not empty.
``run-pipeline`` accepts an existing output folder and **re-uses** the steps whose
results it finds there (see :doc:`troubleshooting`); use a new output folder for
every run with different inputs or parameters.
