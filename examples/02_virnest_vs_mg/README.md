# Example 2: VirNest vs VirNest-MG, UniFrac vs Jaccard, on a real protein network

Four runs of `virnest run-network` on the same protein network of 405 real
virome contigs, to compare VirNest with VirNest-MG and UniFrac with Jaccard.
The whole script takes about 30 s.

## Inputs

`tests/regression/data/ibd_subset/` (part of the repository, also used by the
regression tests):

| File | Content |
|------|---------|
| `protein_network.tab.gz` | protein hits from vConTACT2's protein network (`protein_network.tab`), BLAST tabular, 12 tab-separated columns without header; 37,799 hits |
| `protein_mapping.csv.gz` | protein-to-contig mapping (CSV); VirNest uses the columns `protein_id` and `contig_id` (other columns are ignored); 10,087 proteins on 405 contigs |

Source: a subset of the inflammatory bowel disease (IBD) virome of Norman et al.
(2015), public data ENA PRJEB7772, contigs assembled with ViroProfiler; the
protein network was computed with vConTACT2 for the full data set and then
restricted to the proteins of these 405 contigs.

## Commands

From the repository root, with the VirNest environment activated:

```bash
bash examples/02_virnest_vs_mg/run.sh
```

`run.sh` deletes `examples/02_virnest_vs_mg/output/` (results of a previous run of
this example) and runs, with `NET=tests/regression/data/ibd_subset/protein_network.tab.gz`
and `MAP=tests/regression/data/ibd_subset/protein_mapping.csv.gz`:

```bash
OUT=examples/02_virnest_vs_mg/output
virnest run-network $NET $MAP $OUT/virnest_unifrac   --no-multigraph --distance-type unifrac_unweighted --votu-thresholds 0.8 --seed 42
virnest run-network $NET $MAP $OUT/virnest_jaccard   --no-multigraph --distance-type jaccard            --votu-thresholds 0.8 --seed 42
virnest run-network $NET $MAP $OUT/virnestmg_unifrac --multigraph    --distance-type unifrac_unweighted --votu-thresholds 0.1 --seed 42
virnest run-network $NET $MAP $OUT/virnestmg_jaccard --multigraph    --distance-type jaccard            --votu-thresholds 0.1 --seed 42
python examples/02_virnest_vs_mg/compare.py $OUT $MAP
```

### Parameter choices

* Thresholds: 0.8 for VirNest and 0.1 for VirNest-MG, the defaults (and the values
  of the manuscript). The threshold scales differ because VirNest-MG compares
  contigs within one protein component at a time.
* All other options are defaults: E-value <= 1e-5, bit score >= 50, protein
  components with >= 60 proteins, seed 42.

## Expected output

Measured on an Apple M1 Pro laptop (macOS 12, osx-64 environment under Rosetta):
6-8 s per run, 32 s for the whole script. Output of `compare.py`:

```text
Contigs in the protein mapping: 405

virnest_unifrac (t = 0.8)
  contigs in a vOTU:               232 of 405
  contigs without protein cluster: 173
  contigs unassigned at t:         0
  vOTUs per level:                 lev0=37, lev1=11, lev2=4, lev3=1, lev4=1, lev_root=1
  distance matrices: 1, computed as Jaccard because < 3 rows/columns: 0, failed: 0

virnest_jaccard (t = 0.8)
  contigs in a vOTU:               232 of 405
  contigs without protein cluster: 173
  contigs unassigned at t:         0
  vOTUs per level:                 lev0=28, lev1=8, lev2=1, lev3=1, lev_root=1
  distance matrices: 1, computed as Jaccard because < 3 rows/columns: 0, failed: 0

virnestmg_unifrac (t = 0.1)
  contigs in a vOTU:               231 of 405
  contigs without protein cluster: 173
  contigs unassigned at t:         1
  vOTUs per level:                 lev0=32, lev1=13, lev2=4, lev3=1, lev4=1, lev_root=1
  distance matrices: 5, computed as Jaccard because < 3 rows/columns: 1, failed: 0

virnestmg_jaccard (t = 0.1)
  contigs in a vOTU:               231 of 405
  contigs without protein cluster: 173
  contigs unassigned at t:         1
  vOTUs per level:                 lev0=32, lev1=13, lev2=4, lev3=1, lev4=1, lev_root=1
  distance matrices: 5, computed as Jaccard because < 3 rows/columns: 0, failed: 0

Adjusted Rand index between runs (contigs assigned by both runs)
  lev0:
    virnest_unifrac    vs virnest_jaccard     ARI = 0.437  (n = 232)
    virnest_unifrac    vs virnestmg_unifrac   ARI = 0.456  (n = 231)
    virnest_unifrac    vs virnestmg_jaccard   ARI = 0.456  (n = 231)
    virnest_jaccard    vs virnestmg_unifrac   ARI = 0.624  (n = 231)
    virnest_jaccard    vs virnestmg_jaccard   ARI = 0.624  (n = 231)
    virnestmg_unifrac  vs virnestmg_jaccard   ARI = 1.000  (n = 231)
  lev1:
    virnest_unifrac    vs virnest_jaccard     ARI = 0.264  (n = 232)
    virnest_unifrac    vs virnestmg_unifrac   ARI = 0.322  (n = 231)
    virnest_unifrac    vs virnestmg_jaccard   ARI = 0.322  (n = 231)
    virnest_jaccard    vs virnestmg_unifrac   ARI = 0.431  (n = 231)
    virnest_jaccard    vs virnestmg_jaccard   ARI = 0.431  (n = 231)
    virnestmg_unifrac  vs virnestmg_jaccard   ARI = 1.000  (n = 231)
```

These numbers are for macOS. graph-tool gives different, equally valid partitions
on Linux and macOS for the same seed (Linux is the reference platform), and
another seed can give a different partition. On one platform and seed, every run
gives the same result.

## Interpretation

* **Many contigs have no protein cluster.** Only 502 of the 6,600 proteins with
  hits are in protein-network components with at least 60 proteins (5
  components); the others are in smaller components and are not clustered (the
  log says `Note: 6098 of 6600 proteins are in protein-network components with
  fewer than 60 proteins`). As a result, 173 of the 405 contigs have no protein in
  any protein cluster and are listed in
  `presence_absence_matrices/contigs_without_protein_clusters.txt`; they cannot be
  in a vOTU. This is a property of the subset: it keeps only the hits among 405
  of the 4,769 contigs of the full data set, which cuts most protein components
  below 60 proteins. On the full network, many more proteins are clustered. Check
  this file (and the log note) on your own data.
* **Unassigned contigs.** In VirNest-MG one contig has a protein cluster but no
  distance below 0.1 to any other contig; it is listed in
  `vOTU/hierarchy/unassigned_contigs_treshold_0.1.txt`.
* **Small matrices.** One of the five VirNest-MG presence/absence matrices has
  fewer than 3 rows or columns, so its distances were computed as Jaccard instead
  of UniFrac (`unifrac_unweighted_results/distance_report.json`).
* **VirNest vs VirNest-MG.** The methods give different partitions (ARI 0.44-0.62
  at `lev0`). VirNest compares contigs over one hierarchy that joins all protein
  components; VirNest-MG compares them within each component and links two
  contigs once for every component in which they are close.
* **UniFrac vs Jaccard.** For VirNest the two distances give different partitions
  (ARI 0.437 at `lev0`; Jaccard gives fewer, larger groups here). For VirNest-MG
  they give the same partition on this subset (ARI 1, and the same number of
  multigraph edges, 5,401): with the low threshold of 0.1, an edge needs almost identical protein
  cluster content within a component, which both distances agree on here. This is
  an observation on this small subset, not a general rule.
* This example shows how the methods differ; it does not tell which is better,
  because the subset has no reference taxonomy. The manuscript benchmark on
  simulated data with known taxonomy is summarised in the documentation page
  "Choosing a mode".
