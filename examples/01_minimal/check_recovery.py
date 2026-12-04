"""Compare the vOTUs of Example 1 with the planted groups of the synthetic data.

Usage (from the repository root, after run.sh):

    python examples/01_minimal/check_recovery.py examples/01_minimal/output/virnest_mg

The planted group of a contig is the prefix of its name (g0_contig00 -> g0).
For every VirNest rank level the script prints the number of vOTUs and the
adjusted Rand index (ARI) between the vOTUs and the planted groups
(1 = identical partitions, about 0 = no better than chance), then the
contingency table at lev0. vOTU labels are arbitrary.
"""
import sys
from pathlib import Path

import pandas as pd
from sklearn.metrics import adjusted_rand_score


def main(out_dir: str) -> None:
    hierarchy = Path(out_dir) / "vOTU" / "hierarchy"
    table = sorted(hierarchy.glob("vOTU_DF_treshold_*.csv.gz"))[0]
    threshold = table.name.removeprefix("vOTU_DF_treshold_").removesuffix(".csv.gz")
    votu = pd.read_csv(table, index_col=0)
    planted = pd.Series(votu.index.str.split("_").str[0], index=votu.index, name="planted group")
    unassigned = (hierarchy / f"unassigned_contigs_treshold_{threshold}.txt").read_text().split()

    print(f"{out_dir} (t = {threshold})")
    print(f"Contigs in a vOTU: {len(votu)}; unassigned: {len(unassigned)}")
    print(f"{'level':9s} {'vOTUs':>5s} {'ARI vs planted':>15s}")
    for level in votu.columns:
        ari = adjusted_rand_score(planted, votu[level])
        print(f"{level:9s} {votu[level].nunique():5d} {ari:15.3f}")
    print("\nPlanted groups (rows) vs lev0 vOTUs (columns):")
    print(pd.crosstab(planted, votu["lev0"]).to_string())


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
