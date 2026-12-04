# Example 1: minimal run on a synthetic protein network

A 20-second run of `virnest run-network` on a small synthetic protein network with
a known (planted) group structure. Use it to check an installation and to see the
outputs of VirNest-MG and VirNest.

## Inputs

`data/` (committed; `make_input.py` regenerates the same files with a fixed seed,
using the generator of the test suite, `tests/synthetic.py`):

| File | Content |
|------|---------|
| `data/network.m8` | protein hits, BLAST tabular, 12 tab-separated columns without header (query, target, identity, length, mismatches, gap openings, qstart, qend, tstart, tend, E-value, bit score); 4,717 hits |
| `data/mapping.csv` | protein-to-contig mapping, columns `protein_id,contig_id`; 529 proteins on 48 contigs |

The data: 4 planted groups (`g0` ... `g3`) of 12 contigs each. Every group has 15
protein families of its own; each contig carries each family of its group with
probability 0.7. Four further families are shared by all groups (probability 0.3
each). Proteins of the same family hit each other (bit score 80-400), proteins of
different families never do. The planted group of a contig is the prefix of its
name (`g2_contig05` belongs to `g2`).

## Commands

From the repository root, with the VirNest environment activated:

```bash
bash examples/01_minimal/run.sh
```

`run.sh` runs:

```bash
virnest run-network examples/01_minimal/data/network.m8 examples/01_minimal/data/mapping.csv \
    examples/01_minimal/output/virnest_mg \
    --multigraph --distance-type unifrac_unweighted --votu-thresholds 0.1 \
    --min-protein-component-size 5 --seed 42

virnest run-network examples/01_minimal/data/network.m8 examples/01_minimal/data/mapping.csv \
    examples/01_minimal/output/virnest \
    --no-multigraph --distance-type unifrac_unweighted --votu-thresholds 0.8 \
    --min-protein-component-size 5 --seed 42

python examples/01_minimal/check_recovery.py examples/01_minimal/output/virnest_mg
python examples/01_minimal/check_recovery.py examples/01_minimal/output/virnest
```

`run.sh` first deletes `examples/01_minimal/output/` (results of a previous run of
this example), because `run-network` refuses a non-empty output directory.

### Parameter choices

* `--min-protein-component-size 5`: every synthetic protein family is a separate
  component of the protein network with only 5-12 proteins, below the default
  minimum of 60. Keep the default (60) for real data.
* `--votu-thresholds 0.1` (VirNest-MG) and `0.8` (VirNest) are the defaults of the
  two methods; they are given explicitly for clarity.
* `--seed 42` is the default seed.

## Expected output

Measured on an Apple M1 Pro laptop (macOS 12, osx-64 environment under Rosetta):
about 10-20 s per run, about 30 s for the whole script including Python start-up.

```text
examples/01_minimal/output/virnest_mg (t = 0.1)
Contigs in a vOTU: 48; unassigned: 0
level     vOTUs  ARI vs planted
lev0          7           0.705
lev1          3           0.248
lev2          2           0.319
lev3          1           0.000
lev4          1           0.000
lev_root      1           0.000

Planted groups (rows) vs lev0 vOTUs (columns):
lev0           vOTU_lev0_0  vOTU_lev0_1  vOTU_lev0_2  vOTU_lev0_3  vOTU_lev0_4  vOTU_lev0_5  vOTU_lev0_6
g0                       8            4            0            0            0            0            0
g1                       0            0            6            6            0            0            0
g2                       0            0            0            0            7            5            0
g3                       0            0            0            0            0            0           12

examples/01_minimal/output/virnest (t = 0.8)
Contigs in a vOTU: 48; unassigned: 0
level     vOTUs  ARI vs planted
lev0          4           1.000
lev1          4           1.000
lev_root      1           0.000
```

The numbers above are for macOS. graph-tool gives different, equally valid
partitions on Linux and macOS for the same seed (Linux is the reference platform),
and another seed can give a different partition, so your numbers may differ
slightly on Linux. On one platform and seed, the result is the same in every run.

The output folders contain the files described in the documentation page
"Outputs"; the main result is `output/<run>/vOTU/hierarchy/vOTU_DF_treshold_<t>.csv.gz`
(rows: contigs; columns `lev0` ... `lev_root`; values: vOTU labels).

## Interpretation

* **VirNest** recovers the four planted groups exactly at V-R 0 (`lev0`,
  adjusted Rand index ARI = 1). All synthetic protein families are joined under
  one root, so UniFrac sees which families belong to the same group.
* **VirNest-MG** never mixes planted groups: every `lev0` vOTU contains contigs of
  one group only, but three groups are split in two. In this toy data every
  protein component is a single family with a single protein cluster, so each
  per-component presence/absence matrix has one row; such matrices (fewer than 3
  rows or columns) are compared with Jaccard instead of UniFrac, which the run
  reports in `unifrac_unweighted_results/distance_report.json` (62 of 62 matrices
  here). A contig pair then gets one multigraph edge per shared family, and the
  nSBM splits groups by their family content. Real protein components contain many
  protein clusters (see Examples 2 and 3), where this does not happen.
* The coarser levels (`lev1` and above) merge planted groups; with four groups,
  there is no further true structure to recover above them.
* vOTU labels such as `vOTU_lev0_3` are arbitrary: compare partitions (for
  example with the ARI), not labels.
