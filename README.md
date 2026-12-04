# VirNest

**Documentation: [bio-datascience.github.io/VirNest](https://bio-datascience.github.io/VirNest)**, with a detailed
overview, installation, tutorials, all parameters and the API.

<p align="center">
  <img src="docs/_static/img/virnest_pipeline.png" alt="VirNest pipeline" width="700"/>
</p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-GPL--3.0-blue.svg" alt="License: GPL-3.0"/></a>
  <img src="https://img.shields.io/badge/python-%3E%3D3.10-brightgreen" alt="Python ≥3.10"/>
  <img src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20(Intel)-lightgrey" alt="Platform"/>
</p>

> **Hierarchical virus clustering for metagenomic data.** VirNest estimates Virus Clusters (vOTUs) and their taxonomic hierarchy from viral contigs using protein-similarity networks, UniFrac distances, and nested Stochastic Block Models (nSBM).

---

## Table of Contents

- [Overview](#overview)
- [Method](#method)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Reproducing the Paper](#reproducing-the-paper)
- [Data](#data)
- [Citation](#citation)
- [References](#references)
- [License](#license)

---

## Overview

VirNest provides a principled, graph-based framework for clustering viral metagenomic contigs into **Virus Operational Taxonomic Units (vOTUs)** and inferring a multi-level taxonomic hierarchy. It was applied to three independent cohort studies:

| Study | Disease | Samples |
|-------|---------|---------|
| IBD   | Inflammatory Bowel Disease | n = see paper |
| CRC   | Colorectal Cancer | n = see paper |
| GvHD  | Graft-versus-Host Disease | n = see paper |

Two variants of the pipeline are provided:

| Variant | Description |
|---------|-------------|
| **VirNest** | Single unified hierarchy across all protein components |
| **VirNestMG** | Per-component multigraph — preserves component-level resolution |

---

## Method

### Step-by-step pipeline

```
Viral contigs (FASTA) + Abundance matrix
          │
          ▼
  Step 0 ─ Gene prediction   (Prodigal)
          │
          ▼
  Step 0 ─ Protein similarity (MMseqs2) → Protein network
          │
          ▼
  Step 1 ─ nSBM per protein component → Protein Clusters (ProCs)
          │
          ▼
  Step 2 ─ ProC–contig overlap → Presence/Absence matrix
          │
          ▼
  Step 3 ─ UniFrac distance between contigs
          │
          ▼
  Step 4 ─ Threshold + nSBM per contig component → vOTUs
          │
          ▼
  Step 5 ─ Annotation via ViralRefSeq
```

<p align="center">
  <img src="img/virnest_method.png" alt="VirNest method" width="600"/>
</p>

### VirNestMG variant

VirNestMG constructs a **multigraph** over protein components, running separate nSBM hierarchies per component before merging them into a unified vOTU table.

<p align="center">
  <img src="img/virnest_mg_method.png" alt="VirNestMG method" width="600"/>
</p>

---

## Installation

VirNest requires **conda** because two key dependencies (`graph-tool`, `unifrac`) are only available via conda-forge.

```bash
# 1. Clone the repository
git clone https://github.com/bio-datascience/VirNest.git
cd VirNest

# 2. Create and activate the conda environment (≈10–20 min first time)
conda env create -f environment.yml
conda activate virnest

# 3. Install the VirNest package in editable mode
pip install -e .
```

**Apple Silicon (M1–M4)?** The pinned environment cannot be installed natively: conda-forge offers only
unifrac builds that need numpy ≥ 2 for that platform, and the pipeline needs numpy < 2. Use Linux,
an Intel Mac, a Linux container, or Colab.

**Running on Google Colab?** Use the notebooks in [`notebooks/`](notebooks/) — they bootstrap the conda environment automatically via `condacolab`.

---

## Quick Start

### Command-line interface

```bash
# VirNest-MG (multigraph), threshold 0.1 as in the paper
virnest run-pipeline path/to/contigs.fasta path/to/output/ \
  --multigraph --votu-thresholds 0.1 \
  --distance-type unifrac_unweighted \
  --abundance-matrix path/to/abundance.tsv     # optional

# VirNest (single graph), threshold 0.8 as in the paper
virnest run-pipeline path/to/contigs.fasta path/to/output/ \
  --no-multigraph --votu-thresholds 0.8

virnest run-pipeline --help                     # all options
```

### Python API

```python
from virnest.run_virnest import run_virnest

run_virnest(
    genome_file      = "contigs.fasta",
    abundance_matrix = "abundance.tsv",
    output_dir       = "output/",
    distance_type    = "unifrac_unweighted",
    multigraph       = True,          # False for VirNest single-tree
    threshold_values = [0.1],         # paper: 0.1 for VirNest-MG, 0.8 for VirNest
    use_reference    = False,         # True: co-cluster with Viral RefSeq and transfer taxonomy
    random_seed      = 42,
)
```

### Key parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `multigraph` | `True` | `True` = VirNestMG, `False` = VirNest |
| `distance_type` | `unifrac_unweighted` | Distance metric for contig–contig graph |
| `threshold_values` | `[0.1]` for VirNestMG, `[0.8]` for VirNest | UniFrac threshold(s) for graph construction; the defaults are the values used in the paper |
| `min_protein_component_size` | `60` | Minimum proteins per protein-network component to process |
| `use_reference` | `False` | Co-cluster with Viral RefSeq and transfer taxonomy (genus from the finest level only, family up to level 3, with agreement scores) |
| `random_seed` | `42` | Seed for the nSBM fit; with the same input and seed, results are identical |

---

## Reproducing the Paper

All analyses from the paper can be reproduced using the Colab notebooks in [`notebooks/`](notebooks/). Each notebook mounts your Google Drive, installs the environment, and runs the full pipeline end-to-end.

| Notebook | Study | Variant |
|----------|-------|---------|
| [`IBD_VirNestMG.ipynb`](notebooks/IBD_VirNestMG.ipynb) | IBD | VirNestMG |
| [`CRC_VirNestMG.ipynb`](notebooks/CRC_VirNestMG.ipynb) | CRC | VirNestMG |
| [`GvHD_VirNestMG.ipynb`](notebooks/GvHD_VirNestMG.ipynb) | GvHD | VirNestMG |
| [`IBD_VirNest.ipynb`](notebooks/IBD_VirNest.ipynb) | IBD | VirNest |
| [`CRC_VirNest.ipynb`](notebooks/CRC_VirNest.ipynb) | CRC | VirNest |
| [`GvHD_VirNest.ipynb`](notebooks/GvHD_VirNest.ipynb) | GvHD | VirNest |

**To run:**
1. Open any notebook in Google Colab.
2. Run **Cell 0** once (bootstraps conda, triggers kernel restart).
3. Run **Cells 1–5** top-to-bottom. The pipeline checkpoints each step — interrupted runs can be safely resumed.

> The `VirNest` notebooks reuse Prodigal + MMseqs2 outputs from the corresponding `VirNestMG` run via symlink — run the MG variant first.

---

## Data

All input data and processed outputs are deposited at Zenodo:

> **Zenodo record: [TODO — link after upload]**

Expected Drive layout for the Colab notebooks:
```
MyDrive/Colab_Notebooks/Zenodo1/
  data/
    Virus/
      IBD/Contigs/{Sequence,Abundance}/
      CRC/Contigs/{Sequence,Abundance}/
      GvHD/Contigs/{Sequence,Abundance}/
    Bacteria/
      IBD/   (16S abundance table)
      CRC/
      GvHD/
  package/
    Virnest_package.zip
```

---

## Citation

If you use VirNest in your research, please cite:

```bibtex
@article{virnest2025,
  title   = {VirNest: Hierarchical virus clustering for metagenomic data},
  author  = {Pugno, Daniele and others},
  journal = {TODO},
  year    = {2025},
  doi     = {TODO}
}
```

---

## References

- Whole-Virome Analysis Sheds Light on Viral Dark Matter in Inflammatory Bowel Disease — [DOI:10.1016/j.chom.2019.10.009](https://doi.org/10.1016/j.chom.2019.10.009)
- vConTACT2: Virus clustering with network-based methods — [DOI:10.1038/s41587-019-0100-8](https://doi.org/10.1038/s41587-019-0100-8)
- CAMISIM: Simulating metagenomes and microbial communities — [DOI:10.1186/s40168-019-0633-6](https://doi.org/10.1186/s40168-019-0633-6)

---

## License

VirNest is licensed under the [GNU General Public License v3.0](LICENSE).

---

## Running without the reference taxonomy

`compute_votu` annotates the inferred vOTUs against the RefSeq taxonomy table
(`ViralRefSeq-prokaryotes-v211.Merged-reference.csv`). That file is **not shipped with
the package**, so a plain install has nothing to annotate against and the step fails at
the very end of the pipeline. Two ways to proceed:

**Point at a directory that has it**

```bash
export VIRNEST_REFERENCE_DIR=/path/to/reference_viral_genome
```

**Or skip the annotation entirely**

```python
from virnest.utils.config import get_global_config
get_global_config().params.use_reference = False
```

The plain vOTU hierarchy (`vOTU_DF_treshold_<t>.csv.gz`) is written either way; only the
extra `*.annotated.csv.gz` table is skipped.

Skipping is the right choice when clustering a protein network that **already contains
the reference genomes** — for example a vConTACT2 network built with
`--db ProkaryoticViralRefSeq<version>-Merged`. In that case the annotation merge adds
nothing: it keys on a `REFSEQ|` prefix on the contig id, which vConTACT2 identifiers do
not carry, so every row comes back with `is_reference = False` and empty taxonomy.
