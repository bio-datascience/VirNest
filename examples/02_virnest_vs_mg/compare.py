"""Compare the four runs of Example 2 (VirNest / VirNest-MG, UniFrac / Jaccard).

Usage (from the repository root, after run.sh has produced the outputs):

    python examples/02_virnest_vs_mg/compare.py examples/02_virnest_vs_mg/output \
        tests/regression/data/ibd_subset/protein_mapping.csv.gz

For every run it prints the number of vOTUs per VirNest rank level, how many contigs
are in a vOTU, how many have no protein cluster, how many are unassigned, and the
content of distance_report.json. It then prints the adjusted Rand index (ARI) between
the runs at level lev0 and lev1, computed on the contigs that both runs assign to a vOTU.
vOTU labels are arbitrary: only the partitions are compared.
"""
import itertools
import json
import sys
from pathlib import Path

import pandas as pd
from sklearn.metrics import adjusted_rand_score

RUNS = ["virnest_unifrac", "virnest_jaccard", "virnestmg_unifrac", "virnestmg_jaccard"]
COMPARED_LEVELS = ["lev0", "lev1"]


def read_lines(path: Path) -> list[str]:
    """Contig identifiers listed one per line (empty list if the file is missing)."""
    if not path.exists():
        return []
    return [line for line in path.read_text().splitlines() if line.strip()]


def load_run(run_dir: Path) -> dict:
    """Read the vOTU hierarchy and the bookkeeping files of one run."""
    hierarchy_dir = run_dir / "vOTU" / "hierarchy"
    tables = sorted(hierarchy_dir.glob("vOTU_DF_treshold_*.csv.gz"))
    if len(tables) != 1:
        raise FileNotFoundError(f"expected one vOTU table in {hierarchy_dir}, found {len(tables)}")
    threshold = tables[0].name.removeprefix("vOTU_DF_treshold_").removesuffix(".csv.gz")
    report_files = list(run_dir.glob("*_results/distance_report.json"))
    report = json.loads(report_files[0].read_text()) if report_files else {}
    return {
        "votu": pd.read_csv(tables[0], index_col=0),
        "threshold": threshold,
        "unassigned": read_lines(hierarchy_dir / f"unassigned_contigs_treshold_{threshold}.txt"),
        "no_protein_cluster": read_lines(run_dir / "presence_absence_matrices"
                                         / "contigs_without_protein_clusters.txt"),
        "report": report,
    }


def summarise(name: str, run: dict, n_contigs: int) -> None:
    votu, report = run["votu"], run["report"]
    counts = ", ".join(f"{lev}={votu[lev].nunique()}" for lev in votu.columns)
    print(f"\n{name} (t = {run['threshold']})")
    print(f"  contigs in a vOTU:               {len(votu)} of {n_contigs}")
    print(f"  contigs without protein cluster: {len(run['no_protein_cluster'])}")
    print(f"  contigs unassigned at t:         {len(run['unassigned'])}")
    print(f"  vOTUs per level:                 {counts}")
    if report:
        print(f"  distance matrices: {report['matrices']}, "
              f"computed as Jaccard because < 3 rows/columns: {len(report['fallback_to_jaccard_or_cosine'])}, "
              f"failed: {len(report['failed'])}")


def compare(runs: dict) -> None:
    print("\nAdjusted Rand index between runs (contigs assigned by both runs)")
    for level in COMPARED_LEVELS:
        print(f"  {level}:")
        for a, b in itertools.combinations(runs, 2):
            va, vb = runs[a]["votu"], runs[b]["votu"]
            if level not in va.columns or level not in vb.columns:
                continue
            common = va.index.intersection(vb.index)
            ari = adjusted_rand_score(va.loc[common, level], vb.loc[common, level])
            print(f"    {a:18s} vs {b:18s}  ARI = {ari:5.3f}  (n = {len(common)})")


def main(out_dir: str, mapping: str) -> None:
    n_contigs = pd.read_csv(mapping)["contig_id"].nunique()
    print(f"Contigs in the protein mapping: {n_contigs}")
    runs = {name: load_run(Path(out_dir) / name) for name in RUNS if (Path(out_dir) / name).is_dir()}
    if not runs:
        sys.exit(f"no run directories found in {out_dir}")
    for name, run in runs.items():
        summarise(name, run, n_contigs)
    compare(runs)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
