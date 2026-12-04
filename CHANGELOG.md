# Changelog

Changes that alter computed results are marked **[results]**. Everything else leaves the protein
clusters, distances and vOTU hierarchies unchanged (checked by the regression tests in
`tests/regression`).

## 0.2.0 — 2026-12-04

### Fixed
- **[results]** VirNest (`--no-multigraph`) with `--distance-type jaccard` or `cosine` merged protein
  clusters of different protein-network components (their labels restart in every component).
  Labels are now prefixed with the component index. VirNest with UniFrac and VirNest-MG are not
  affected. The manuscript's VirNest + Jaccard benchmark values (computed with 0.1.0) were
  regenerated with the fix (see the VirNest-analysis repository, SCIENTIFIC_PROVENANCE.md).
- `--seed` now also reaches the gene-sharing-network nSBM fits (before, they always used 42).
  Results at the default seed are unchanged.
- The input FASTA is no longer rewritten in place; Prodigal reads a copy in the output folder.
- Temporary files stay inside the output folder (no `./temporary_store/`, MMseqs2 temporary files
  no longer in `/tmp`).
- `--weighted-votu --multigraph` is rejected with a message (it used to fail with a `KeyError`).
- Intermediate files are read in natural sorted order, independent of the file system.

### Added
- `virnest run-network`: run VirNest or VirNest-MG from an existing protein similarity network and a
  protein-to-contig mapping (e.g. vConTACT2's network, as in the manuscript).
- Parameter validation before anything is written; help text for every option; gzipped FASTA input.
- Reports of what used to be silent: proteins in protein components below the size cut-off,
  contigs without protein clusters (`contigs_without_protein_clusters.txt`), UniFrac matrices
  computed as Jaccard because they are too small, failed distance matrices
  (`distance_report.json`), contigs in no vOTU (`unassigned_contigs_treshold_<t>.txt`).
- Scientific regression tests against frozen outputs (per platform), CI workflows, pinned and
  tested conda environments (`environment.yml`, `environment-osx-64.yml`).

### Changed
- `virnest --help` and `virnest version` work without graph-tool; `virnest version` prints the
  version; the run log records the installed version (was a fixed "1.0.0").
- Unused dependencies removed (pyyaml, seaborn, scikit-learn, toyplot); toytree is optional
  (`virnest[viz]`).
- `--protein-network-threshold` and `--min-protein-thresholds` are hidden: they have no effect.
- License stated consistently as GPL-3.0 (the README said MIT).

## 0.1.2 — 2026-10-24

- **[results]** Protein-network hits and graph nodes are processed in sorted order, so that results no
  longer depend on Python's hash seed (0.1.0 gave different partitions in different processes).
- VirNest-MG default vOTU threshold through the CLI/API is 0.1 (VirNest: 0.8).
- Majority-vote taxonomy for reference-annotated vOTUs rewritten (annotation files only).
- Test suite added.

## 0.1.0 — 2026-09-07

First version. **The manuscript results were produced with this version** (git tag `v0.1.0`,
commit d09df08), on vConTACT2's protein networks, on Linux (Google Colab) with graph-tool 2.67.
