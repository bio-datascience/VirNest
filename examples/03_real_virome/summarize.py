"""Summarise the VirNest-MG run of Example 3.

Usage (from the repository root, after run.sh):

    python examples/03_real_virome/summarize.py examples/03_real_virome/output \
        examples/03_real_virome/data/source_groups.csv

Prints the bookkeeping of the run (proteins, contigs without protein clusters,
unassigned contigs, distance report), the number of vOTUs per VirNest rank level,
the agreement (ARI) with the archived groups the contigs were selected from, and
the vOTU abundance table at V-R 1 (lev1).
"""
import json
import sys
from pathlib import Path

import pandas as pd
from sklearn.metrics import adjusted_rand_score

THRESHOLD = "0.1"
SHOWN_LEVEL = "lev1"


def read_lines(path: Path) -> list[str]:
    return [line for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


def main(out_dir: str, source_groups_csv: str) -> None:
    out = Path(out_dir)
    hierarchy = out / "vOTU" / "hierarchy"
    votu = pd.read_csv(hierarchy / f"vOTU_DF_treshold_{THRESHOLD}.csv.gz", index_col=0)
    source = pd.read_csv(source_groups_csv, index_col=0)
    mapping = pd.read_csv(out / "intermediate" / "virnest_input" / "presence_absence_matrix"
                          / "presence_absence_proteins_contigs.csv.gz")
    report = json.loads((out / "unifrac_unweighted_results" / "distance_report.json").read_text())

    print(f"Contigs in the FASTA file:          {len(source)}")
    print(f"Proteins predicted by Prodigal:     {len(mapping)}")
    print(f"Protein components clustered:       {report['matrices']} "
          f"({len(report['fallback_to_jaccard_or_cosine'])} computed as Jaccard, < 3 rows/columns)")
    print(f"Contigs without protein cluster:    "
          f"{len(read_lines(out / 'presence_absence_matrices' / 'contigs_without_protein_clusters.txt'))}")
    print(f"Contigs unassigned at t = {THRESHOLD}:      "
          f"{len(read_lines(hierarchy / f'unassigned_contigs_treshold_{THRESHOLD}.txt'))}")
    print(f"Contigs in a vOTU:                  {len(votu)}")
    print("vOTUs per level:                    "
          + ", ".join(f"{lev}={votu[lev].nunique()}" for lev in votu.columns))

    common = votu.index.intersection(source.index)
    print("\nARI with the archived VirNest-MG groups (vConTACT2 network, all 4,769 IBD contigs):")
    for level in ("lev0", "lev1", "lev2"):
        print(f"  this run {level} vs archived {level}: "
              f"{adjusted_rand_score(source.loc[common, level], votu.loc[common, level]):.3f}")
    print("\nArchived lev2 groups (rows) vs lev2 groups of this run (columns):")
    print(pd.crosstab(source.loc[common, "lev2"], votu.loc[common, "lev2"]).to_string())

    print("\nFirst rows of the vOTU hierarchy:")
    print(votu.head().to_string())

    abundance = pd.read_csv(hierarchy / f"vOTU_abundance_{SHOWN_LEVEL}_treshold_{THRESHOLD}.csv.gz",
                            index_col=0)
    print(f"\nvOTU abundance at {SHOWN_LEVEL}: {abundance.shape[0]} samples x {abundance.shape[1]} vOTUs")
    summary = pd.DataFrame({
        "contigs": votu[SHOWN_LEVEL].value_counts(),
        "samples_detected": (abundance > 0).sum(axis=0),
        "total_abundance": abundance.sum(axis=0).round(1),
    }).sort_values("contigs", ascending=False)
    print(summary.to_string())


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
