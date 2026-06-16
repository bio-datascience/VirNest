"""
Tests that validate pre-computed benchmark outputs against the golden reference.

These tests do NOT re-run the pipeline — they check that the files produced during
the benchmark run (benchmark/benchmark_results/) match the expected statistics stored
in benchmark_summary.csv. They run in seconds.

Run with:
    pytest tests/test_benchmark_outputs.py -v
"""
from pathlib import Path
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).parent.parent
BENCHMARK_DIR = REPO_ROOT / "benchmark" / "benchmark_results"

# Configs that produced a vOTU hierarchy file (unifrac_weighted ran but hierarchy dir empty)
CONFIGS_WITH_HIERARCHY = [
    "unifrac_unweighted_multigraph",
    "unifrac_unweighted_single_tree",
    "jaccard_multigraph",
    "jaccard_single_tree",
    "cosine_multigraph",
    "cosine_single_tree",
]

ALL_CONFIGS = [
    "unifrac_weighted_multigraph",
    "unifrac_weighted_single_tree",
    "unifrac_unweighted_multigraph",
    "unifrac_unweighted_single_tree",
    "jaccard_multigraph",
    "jaccard_single_tree",
    "cosine_multigraph",
    "cosine_single_tree",
]


# ---------------------------------------------------------------------------
# Benchmark summary sanity checks
# ---------------------------------------------------------------------------

class TestBenchmarkSummary:
    def test_summary_exists(self):
        assert (BENCHMARK_DIR / "benchmark_summary.csv").exists()

    def test_all_configs_present(self, benchmark_summary):
        assert set(benchmark_summary["config"]) == set(ALL_CONFIGS)

    def test_all_configs_succeeded(self, benchmark_summary):
        failed = benchmark_summary[benchmark_summary["status"] != "success"]["config"].tolist()
        assert failed == [], f"Failed configs: {failed}"

    def test_summary_has_required_columns(self, benchmark_summary):
        required = {
            "config", "distance_type", "multigraph",
            "num_viral_genomes", "num_hierarchy_levels",
            "clusters_lev0", "clusters_lev1", "runtime", "status",
        }
        assert required.issubset(set(benchmark_summary.columns))


# ---------------------------------------------------------------------------
# Input data checks
# ---------------------------------------------------------------------------

class TestInputData:
    def test_protein_network_exists(self, protein_network_path):
        assert protein_network_path.exists(), f"Missing: {protein_network_path}"

    def test_protein_network_nonempty(self, protein_network_path):
        lines = sum(1 for _ in open(protein_network_path))
        assert lines > 1000, f"Protein network too small: {lines} lines"

    def test_protein_mapping_exists(self, protein_mapping_path):
        assert protein_mapping_path.exists(), f"Missing: {protein_mapping_path}"

    def test_protein_mapping_has_required_columns(self, protein_mapping_path):
        df = pd.read_csv(protein_mapping_path, compression="gzip", nrows=5)
        assert "contig_id" in df.columns


# ---------------------------------------------------------------------------
# vOTU hierarchy output validation
# ---------------------------------------------------------------------------

def _load_hierarchy(config: str) -> pd.DataFrame:
    path = BENCHMARK_DIR / config / "vOTU" / "hierarchy" / "vOTU_DF_treshold_0.8.csv.gz"
    return pd.read_csv(path, compression="gzip", index_col=0)


def _golden(benchmark_summary: pd.DataFrame, config: str) -> pd.Series:
    return benchmark_summary[benchmark_summary["config"] == config].iloc[0]


@pytest.mark.parametrize("config", CONFIGS_WITH_HIERARCHY)
class TestHierarchyOutputs:

    def test_hierarchy_file_exists(self, config, benchmark_summary):
        path = BENCHMARK_DIR / config / "vOTU" / "hierarchy" / "vOTU_DF_treshold_0.8.csv.gz"
        assert path.exists(), f"Missing hierarchy file for {config}"

    def test_hierarchy_genome_count(self, config, benchmark_summary):
        df = _load_hierarchy(config)
        expected = int(_golden(benchmark_summary, config)["num_viral_genomes"])
        assert df.shape[0] == expected, (
            f"{config}: got {df.shape[0]} genomes, expected {expected}"
        )

    def test_hierarchy_level_count(self, config, benchmark_summary):
        df = _load_hierarchy(config)
        expected = int(_golden(benchmark_summary, config)["num_hierarchy_levels"])
        assert df.shape[1] == expected, (
            f"{config}: got {df.shape[1]} levels, expected {expected}"
        )

    def test_hierarchy_lev0_cluster_count(self, config, benchmark_summary):
        df = _load_hierarchy(config)
        expected = int(_golden(benchmark_summary, config)["clusters_lev0"])
        actual = df["lev0"].nunique()
        assert actual == expected, (
            f"{config}: lev0 has {actual} clusters, expected {expected}"
        )

    def test_hierarchy_lev1_cluster_count(self, config, benchmark_summary):
        df = _load_hierarchy(config)
        expected_raw = _golden(benchmark_summary, config)["clusters_lev1"]
        if pd.isna(expected_raw):
            pytest.skip(f"{config}: no lev1 reference value")
        expected = int(expected_raw)
        actual = df["lev1"].nunique()
        assert actual == expected, (
            f"{config}: lev1 has {actual} clusters, expected {expected}"
        )

    def test_hierarchy_values_have_votu_prefix(self, config, benchmark_summary):
        df = _load_hierarchy(config)
        sample = df["lev0"].dropna().unique()[:10]
        for val in sample:
            assert str(val).startswith("vOTU_"), (
                f"{config}: unexpected lev0 value '{val}' — expected 'vOTU_*' prefix"
            )

    def test_hierarchy_monotonic_coarsening(self, config, benchmark_summary):
        """Each level must have fewer or equal clusters than the level below it."""
        df = _load_hierarchy(config)
        level_cols = [c for c in df.columns if c.startswith("lev") and c != "lev_root"]
        counts = [df[c].nunique() for c in level_cols]
        for i in range(len(counts) - 1):
            assert counts[i] >= counts[i + 1], (
                f"{config}: level {level_cols[i]} ({counts[i]} clusters) is not >= "
                f"level {level_cols[i+1]} ({counts[i+1]} clusters)"
            )

    def test_hierarchy_no_missing_values(self, config, benchmark_summary):
        """Every genome must have an assignment at every level."""
        df = _load_hierarchy(config)
        for col in df.columns:
            nulls = df[col].isna().sum()
            assert nulls == 0, f"{config}: {nulls} NaN values in column '{col}'"


# ---------------------------------------------------------------------------
# Distance matrix file counts (multigraph configs only)
# ---------------------------------------------------------------------------

DISTANCE_DIR_MAP = {
    "unifrac_weighted_multigraph":    "unifrac_weighted_results",
    "unifrac_weighted_single_tree":   "unifrac_weighted_results",
    "unifrac_unweighted_multigraph":  "unifrac_unweighted_results",
    "unifrac_unweighted_single_tree": "unifrac_unweighted_results",
    "jaccard_multigraph":             "jaccard_results",
    "jaccard_single_tree":            "jaccard_results",
    "cosine_multigraph":              "cosine_results",
    "cosine_single_tree":             "cosine_results",
}

DISTANCE_COUNT_COL = {
    "unifrac_unweighted_multigraph": "num_unifrac_unweighted_results",
    "jaccard_multigraph":            "num_jaccard_results",
    "cosine_multigraph":             "num_cosine_results",
}


# ---------------------------------------------------------------------------
# Reference-enlargement output validation
# ---------------------------------------------------------------------------

REFERENCE_OUTPUT_DIR = REPO_ROOT / "data" / "virnest_output"

# Pre-computed golden values (unifrac_unweighted + multigraph + use_reference=True)
REFERENCE_GOLDEN = {
    "plain":      {"rows": 1083, "cols": 6,  "lev0": 184, "lev1": 53},
    "annotated":  {"rows": 1083, "cols": 15, "n_refseq": 97, "n_query": 986},
    "taxonomy":   {"rows": 977,  "cols": 14},
}

REF_TAXONOMY_COLS = ("organism_name", "kingdom", "phylum", "class", "order", "family", "genus",
                     "origin", "is_reference")
TAX_ANN_COLS = ("kingdom", "phylum", "family", "genus", "is_reference")


class TestReferenceOutputs:
    """Validate the pre-computed reference-enlargement run in data/virnest_output/."""

    def _hier(self, name: str) -> pd.DataFrame:
        path = REFERENCE_OUTPUT_DIR / "vOTU" / "hierarchy" / name
        assert path.exists(), f"Missing reference output file: {path}"
        return pd.read_csv(path, compression="gzip", index_col=0)

    # --- plain hierarchy ---

    def test_plain_exists(self):
        assert (REFERENCE_OUTPUT_DIR / "vOTU" / "hierarchy" / "vOTU_DF_treshold_0.8.csv.gz").exists()

    def test_plain_shape(self):
        df = self._hier("vOTU_DF_treshold_0.8.csv.gz")
        g = REFERENCE_GOLDEN["plain"]
        assert df.shape == (g["rows"], g["cols"]), f"Plain shape {df.shape} != ({g['rows']}, {g['cols']})"

    def test_plain_lev0_clusters(self):
        df = self._hier("vOTU_DF_treshold_0.8.csv.gz")
        actual = df["lev0"].nunique()
        assert actual == REFERENCE_GOLDEN["plain"]["lev0"], (
            f"Plain lev0 clusters: {actual} != {REFERENCE_GOLDEN['plain']['lev0']}"
        )

    def test_plain_lev1_clusters(self):
        df = self._hier("vOTU_DF_treshold_0.8.csv.gz")
        actual = df["lev1"].nunique()
        assert actual == REFERENCE_GOLDEN["plain"]["lev1"], (
            f"Plain lev1 clusters: {actual} != {REFERENCE_GOLDEN['plain']['lev1']}"
        )

    def test_plain_monotonic_coarsening(self):
        df = self._hier("vOTU_DF_treshold_0.8.csv.gz")
        level_cols = [c for c in df.columns if c.startswith("lev") and c != "lev_root"]
        counts = [df[c].nunique() for c in level_cols]
        for i in range(len(counts) - 1):
            assert counts[i] >= counts[i + 1], (
                f"Non-monotonic: {level_cols[i]}={counts[i]} < {level_cols[i+1]}={counts[i+1]}"
            )

    def test_plain_no_missing_values(self):
        df = self._hier("vOTU_DF_treshold_0.8.csv.gz")
        assert df.isna().sum().sum() == 0, "NaN values in plain hierarchy"

    # --- annotated hierarchy ---

    def test_annotated_exists(self):
        assert (REFERENCE_OUTPUT_DIR / "vOTU" / "hierarchy" /
                "vOTU_DF_treshold_0.8.annotated.csv.gz").exists()

    def test_annotated_shape(self):
        df = self._hier("vOTU_DF_treshold_0.8.annotated.csv.gz")
        g = REFERENCE_GOLDEN["annotated"]
        assert df.shape == (g["rows"], g["cols"]), f"Annotated shape {df.shape} != ({g['rows']}, {g['cols']})"

    def test_annotated_has_taxonomy_columns(self):
        df = self._hier("vOTU_DF_treshold_0.8.annotated.csv.gz")
        for col in REF_TAXONOMY_COLS:
            assert col in df.columns, f"Annotated hierarchy missing column '{col}'"

    def test_annotated_refseq_count(self):
        df = self._hier("vOTU_DF_treshold_0.8.annotated.csv.gz")
        n = int(df["is_reference"].sum())
        assert n == REFERENCE_GOLDEN["annotated"]["n_refseq"], (
            f"RefSeq entry count: {n} != {REFERENCE_GOLDEN['annotated']['n_refseq']}"
        )

    def test_annotated_query_count(self):
        df = self._hier("vOTU_DF_treshold_0.8.annotated.csv.gz")
        n = int((~df["is_reference"]).sum())
        assert n == REFERENCE_GOLDEN["annotated"]["n_query"], (
            f"Query entry count: {n} != {REFERENCE_GOLDEN['annotated']['n_query']}"
        )

    def test_annotated_refseq_have_organism_name(self):
        df = self._hier("vOTU_DF_treshold_0.8.annotated.csv.gz")
        ref = df[df["is_reference"] == True]
        missing = ref["organism_name"].isna().sum()
        assert missing == 0, f"{missing} RefSeq entries lack organism_name"

    def test_annotated_refseq_index_has_prefix(self):
        df = self._hier("vOTU_DF_treshold_0.8.annotated.csv.gz")
        ref = df[df["is_reference"] == True]
        non_prefixed = [i for i in ref.index if not str(i).startswith("REFSEQ|")]
        assert len(non_prefixed) == 0, (
            f"{len(non_prefixed)} RefSeq entries lack 'REFSEQ|' index prefix"
        )

    # --- taxonomy-annotated hierarchy ---

    def test_taxonomy_annotated_exists(self):
        assert (REFERENCE_OUTPUT_DIR / "vOTU" / "hierarchy" /
                "vOTU_DF_treshold_0.8.taxonomy_annotated.csv.gz").exists()

    def test_taxonomy_annotated_shape(self):
        df = self._hier("vOTU_DF_treshold_0.8.taxonomy_annotated.csv.gz")
        g = REFERENCE_GOLDEN["taxonomy"]
        assert df.shape == (g["rows"], g["cols"]), (
            f"Taxonomy-annotated shape {df.shape} != ({g['rows']}, {g['cols']})"
        )

    def test_taxonomy_annotated_has_taxonomy_columns(self):
        df = self._hier("vOTU_DF_treshold_0.8.taxonomy_annotated.csv.gz")
        for col in TAX_ANN_COLS:
            assert col in df.columns, f"Taxonomy-annotated missing column '{col}'"

    def test_taxonomy_annotated_query_only(self):
        """taxonomy_annotated must contain only query contigs, no RefSeq entries."""
        df = self._hier("vOTU_DF_treshold_0.8.taxonomy_annotated.csv.gz")
        refseq = [i for i in df.index if str(i).startswith("REFSEQ|")]
        assert len(refseq) == 0, (
            f"taxonomy_annotated contains {len(refseq)} RefSeq entries (should be 0)"
        )

    def test_taxonomy_annotated_all_false_is_reference(self):
        df = self._hier("vOTU_DF_treshold_0.8.taxonomy_annotated.csv.gz")
        assert (df["is_reference"] == False).all(), (
            "taxonomy_annotated contains is_reference=True entries"
        )

    # --- run log ---

    def test_run_log_exists(self):
        assert (REFERENCE_OUTPUT_DIR / "virnest_run_log.json").exists()

    def test_run_log_distance_type(self):
        import json
        log = json.loads((REFERENCE_OUTPUT_DIR / "virnest_run_log.json").read_text())
        assert log["parameters"]["algorithm"]["distance_type"] == "unifrac_unweighted"

    def test_run_log_multigraph(self):
        import json
        log = json.loads((REFERENCE_OUTPUT_DIR / "virnest_run_log.json").read_text())
        assert log["parameters"]["algorithm"]["multigraph"] is True


# ---------------------------------------------------------------------------
# Distance matrix file counts (multigraph configs only)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("config", list(DISTANCE_COUNT_COL.keys()))
def test_distance_matrix_file_count(config, benchmark_summary):
    """Multigraph configs produce one distance file per protein cluster."""
    dist_dir = BENCHMARK_DIR / config / DISTANCE_DIR_MAP[config]
    if not dist_dir.exists():
        pytest.skip(f"Distance dir missing for {config}")

    actual = len(list(dist_dir.glob("*.csv.gz")))
    col = DISTANCE_COUNT_COL[config]
    expected = int(_golden(benchmark_summary, config)[col])
    assert actual == expected, (
        f"{config}: {actual} distance files, expected {expected}"
    )
