"""Scientific regression cases: the four pipeline steps on small, fixed inputs.

Each case runs compute_protein_clusters -> compute_presence_absence -> compute_distance ->
compute_votu in a fresh output directory, in its own Python process, and collects its outputs:
protein-cluster tables, presence/absence matrices, distance matrices and the vOTU hierarchy.

The nSBM fits of graph-tool give different (each deterministic) results on Linux and macOS for the
same seed, so expected outputs are stored per platform: tests/regression/expected/<platform>/.
Linux (linux-64) is the reference platform.

    python -m tests.regression.cases freeze [case ...]   # write expected outputs for this platform

Freeze only after a deliberate, documented change of results.
"""
from __future__ import annotations

import glob
import os
import platform
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"


def platform_tag() -> str:
    system = {"Linux": "linux", "Darwin": "osx"}.get(platform.system(), platform.system().lower())
    machine = {"x86_64": "64", "AMD64": "64", "arm64": "arm64", "aarch64": "aarch64"}.get(platform.machine(),
                                                                                         platform.machine())
    return f"{system}-{machine}"


EXPECTED = HERE / "expected" / platform_tag()


@dataclass(frozen=True)
class Case:
    name: str
    network: str          # protein similarity file relative to DATA, or "synthetic"
    mapping: str
    multigraph: bool
    distance: str
    threshold: float
    min_component_size: int


IBD_NET, IBD_MAP = "ibd_subset/protein_network.tab.gz", "ibd_subset/protein_mapping.csv.gz"
CASES = [
    Case("ibd_subset_virnest_unifrac", IBD_NET, IBD_MAP, False, "unifrac_unweighted", 0.8, 60),
    Case("ibd_subset_virnestmg_unifrac", IBD_NET, IBD_MAP, True, "unifrac_unweighted", 0.1, 60),
    Case("ibd_subset_virnestmg_jaccard", IBD_NET, IBD_MAP, True, "jaccard", 0.1, 60),
    Case("ibd_subset_virnest_jaccard", IBD_NET, IBD_MAP, False, "jaccard", 0.8, 60),
    Case("synthetic_virnest_unifrac", "synthetic", "synthetic", False, "unifrac_unweighted", 0.8, 10),
    Case("synthetic_virnestmg_unifrac", "synthetic", "synthetic", True, "unifrac_unweighted", 0.1, 10),
]


def _inputs(case: Case, work: Path) -> tuple[str, str]:
    if case.network == "synthetic":
        sys.path.insert(0, str(HERE.parent))
        from synthetic import make_network
        network, mapping = make_network(work / "synthetic_input", seed=0)
        return str(network), str(mapping)
    return str(DATA / case.network), str(DATA / case.mapping)


def run_case(case: Case, work: Path, hashseed: str = "0") -> Path:
    """Run one case in a separate Python process; return its output directory."""
    out = work / f"{case.name}_h{hashseed}"
    network, mapping = _inputs(case, work)
    code = (
        "from virnest.run_virnest import compute_protein_clusters, compute_presence_absence, "
        "compute_distance, compute_votu\n"
        "from virnest.utils.config import set_output_dir\n"
        "from virnest.utils.virnest_shared_utils import should_use_weighted_unifrac, should_use_count_matrix\n"
        f"set_output_dir({str(out)!r})\n"
        f"d = {case.distance!r}; mg = {case.multigraph!r}\n"
        f"pc_df, pc_tree = compute_protein_clusters({network!r}, mg, 1e-5, 50, 2, {case.min_component_size}, 42, d)\n"
        f"pa = compute_presence_absence({mapping!r}, mg, pc_df, 2, d, [2])\n"
        f"dist = compute_distance({mapping!r}, mg, pa, pc_tree, 2, d, should_use_weighted_unifrac(d), "
        "should_use_count_matrix(d))\n"
        f"compute_votu([{case.threshold}], mg, dist, d)\n"
    )
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONHASHSEED=hashseed)
    proc = subprocess.run([sys.executable, "-c", code], cwd=work, env=env,
                          stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"case {case.name} failed:\n{proc.stderr[-3000:]}")
    return out


def collect(out: Path, case: Case) -> dict[str, pd.DataFrame]:
    """The case's outputs, keyed by a stable name."""
    res: dict[str, pd.DataFrame] = {}
    for f in sorted(glob.glob(str(out / "procs_results/df_results/*.csv.gz"))):
        res[f"procs__{Path(f).name}"] = pd.read_csv(f, index_col=0)
    for f in sorted(glob.glob(str(out / "*matrices/*.csv.gz"))):
        res[f"presence_absence__{Path(f).name}"] = pd.read_csv(f, index_col=0)
    for f in sorted(glob.glob(str(out / "*_results/*.csv.gz"))):
        if "procs_results" not in f:
            res[f"distance__{Path(f).name}"] = pd.read_csv(f, index_col=0)
    res["votu__hierarchy.csv.gz"] = pd.read_csv(
        out / f"vOTU/hierarchy/vOTU_DF_treshold_{case.threshold}.csv.gz", index_col=0)
    return res


def freeze(work: Path, names: list[str] | None = None) -> None:
    for case in CASES:
        if names and case.name not in names:
            continue
        target = EXPECTED / case.name
        target.mkdir(parents=True, exist_ok=True)
        outputs = collect(run_case(case, work), case)
        for key, df in outputs.items():
            df.to_csv(target / key)
        print(f"froze {platform_tag()}/{case.name}: {len(outputs)} files")


if __name__ == "__main__" and sys.argv[1:2] == ["freeze"]:
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        freeze(Path(tmp), sys.argv[2:] or None)   # optional: names of the cases to freeze
