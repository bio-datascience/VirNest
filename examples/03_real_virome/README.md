# Example 3: VirNest-MG from contig sequences, with vOTU abundances

The full pipeline from sequences: `virnest run-pipeline` predicts proteins with
Prodigal, compares them all-vs-all with MMseqs2, clusters proteins and contigs
with VirNest-MG, and sums contig abundances per vOTU. About 65 s on a laptop.

## Inputs

`data/` (committed, 0.8 MB):

| File | Content |
|------|---------|
| `data/contigs.fasta.gz` | 425 viral contigs (gzipped FASTA; 2.59 Mb in total, median length 6.0 kb). The contig identifier is the first word of the header, e.g. `ERR843913__NODE_13_length_11379_cov_504.614271` |
| `data/abundance.tsv.gz` | contig abundances, tab-separated: first column `contig_id`, then one column per sample (20 sequencing runs, e.g. `ERR843926`); 425 rows |
| `data/source_groups.csv` | for reference only (not a VirNest input): the groups (`lev0` to `lev3`) of these contigs in an archived VirNest-MG run on the full data set |

Source: the inflammatory bowel disease (IBD) virome of Norman et al. (2015),
public data ENA PRJEB7772; contigs assembled and classified as viral with
ViroProfiler. The 425 contigs are all contigs of two V-R 2 groups (`lev2`) of an
archived VirNest-MG run on all 4,769 IBD contigs (vConTACT2 protein network,
t = 0.1); the 20 samples are those with the largest total abundance of these
contigs. `make_input.py` documents the selection; it needs the full data set,
which is not part of this repository, and you do not need to run it.

Why 425 contigs and not fewer: protein-network components are clustered only if
they have at least 60 proteins (`run-pipeline` has no option to change this). A
protein family has at most about one protein per contig, so components of 60
proteins need groups of more than 60 related contigs. With a first selection of
55 contigs, no component reached 60 proteins and no contig could be clustered.

## Commands

From the repository root, with the VirNest environment activated:

```bash
bash examples/03_real_virome/run.sh
```

`run.sh` deletes `examples/03_real_virome/output/` (results of a previous run of
this example: `run-pipeline` re-uses steps whose outputs already exist in the
output folder) and runs:

```bash
virnest run-pipeline examples/03_real_virome/data/contigs.fasta.gz examples/03_real_virome/output \
    --multigraph \
    --distance-type unifrac_unweighted \
    --votu-thresholds 0.1 \
    --abundance-matrix examples/03_real_virome/data/abundance.tsv.gz \
    --seed 42
python examples/03_real_virome/summarize.py examples/03_real_virome/output \
    examples/03_real_virome/data/source_groups.csv
```

All options shown are the defaults except `--abundance-matrix`; they are written
out for clarity.

**Apple Silicon:** the Intel build of MMseqs2 in the osx-64 environment stops
with "illegal instruction" (SIGILL) under Rosetta. Use a native MMseqs2 as
described in the documentation (Installation, "macOS (Apple Silicon)") before
running this example. Examples 1 and 2 do not use MMseqs2.

## Expected output

Measured on an Apple M1 Pro laptop (macOS 12, osx-64 environment under Rosetta,
native arm64 MMseqs2 20.ae60e): 64 s for `run-pipeline`, 66 s for the script.
Output of `summarize.py` (abridged):

```text
Contigs in the FASTA file:          425
Proteins predicted by Prodigal:     3652
Protein components clustered:       11 (1 computed as Jaccard, < 3 rows/columns)
Contigs without protein cluster:    0
Contigs unassigned at t = 0.1:      0
Contigs in a vOTU:                  425
vOTUs per level:                    lev0=36, lev1=12, lev2=3, lev3=1, lev4=1, lev_root=1

ARI with the archived VirNest-MG groups (vConTACT2 network, all 4,769 IBD contigs):
  this run lev0 vs archived lev0: 0.512
  this run lev1 vs archived lev1: 0.440
  this run lev2 vs archived lev2: 0.436

Archived lev2 groups (rows) vs lev2 groups of this run (columns):
lev2           vOTU_lev2_0  vOTU_lev2_1  vOTU_lev2_2
vOTU_lev2_159            0          147            0
vOTU_lev2_96           117           26          135

vOTU abundance at lev1: 20 samples x 12 vOTUs
              contigs  samples_detected  total_abundance
vOTU_lev1_4        69                15          94285.3
vOTU_lev1_0        60                 9          78182.8
vOTU_lev1_2        44                11          83123.4
...
vOTU_lev1_8        16                10          52389.5
```

These numbers are for macOS; graph-tool gives different, equally valid partitions
on Linux and macOS for the same seed (Linux is the reference platform). The
protein network also depends on the MMseqs2 version. On one platform, seed and
tool versions, every run gives the same result (checked by running twice).

Main files in `output/`:

* `vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz`: the vOTU hierarchy (rows: contigs,
  columns `lev0` ... `lev4`, `lev_root`).
* `vOTU/hierarchy/vOTU_abundance_lev<k>_treshold_0.1.csv.gz`, k = 0 ... 4: vOTU
  abundance tables (rows: the 20 samples; columns: the vOTUs of level k; values:
  sum of the abundances of the contigs of the vOTU).
* `vOTU/virus_tree/vOTU_Tree_treshold_0.1.nwk`: the vOTU hierarchy as a Newick tree.
* `intermediate/`: Prodigal proteins, the MMseqs2 hits and the protein-to-contig
  mapping.
* `virnest_run_log.json`: parameters and VirNest version.

The log contains a warning "Reference taxonomy not found ... skipping
annotation": without `--use-reference` there is nothing to annotate, and the
abundance tables are written anyway.

## Interpretation

* Prodigal predicts 3,652 proteins; 11 protein-network components with at least
  60 proteins are clustered, and every contig has at least one protein in a
  protein cluster. All 425 contigs are in a vOTU: 36 vOTUs at V-R 0, nested into
  12 groups at V-R 1 and 3 at V-R 2.
* The two source groups are recovered in part: all 147 contigs of the archived
  group `vOTU_lev2_159` are in one V-R 2 group, which also takes 26 contigs of the
  other source group; the other source group is split into two V-R 2 groups.
  The agreement with the archived partition is moderate (ARI 0.44-0.51). Exact
  agreement is not expected: the archived run used vConTACT2's protein network and
  all 4,769 contigs, this run uses an MMseqs2 network of 425 contigs, and the nSBM
  is fitted to different data.
* The abundance tables are ready for ecological analysis, for example
  differential abundance of V-R 1 groups between patient groups. Contigs that are
  in no vOTU are not counted in these tables.
