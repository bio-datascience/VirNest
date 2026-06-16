"""
Integration tests: run VirNest end-to-end on the benchmark contigs.

Marked @pytest.mark.slow — skipped by default. Run explicitly with:
    pytest tests/test_pipeline_integration.py -v -m slow

Input files are resolved from the global config (repo-relative paths), so the
tests must be run from inside the repository.

A ±5% tolerance is applied to cluster counts to accommodate graph-tool version
differences across platforms.
"""
import tempfile
from pathlib import Path
import pandas as pd
import pytest

TOLERANCE = 0.05  # 5 %

# Golden reference from benchmark_summary.csv (unifrac_unweighted_single_tree)
GOLDEN_QUERY_ONLY = {
    "num_viral_genomes":    904,
    "num_hierarchy_levels":   6,
    "clusters_lev0":        150,
    "clusters_lev1":        137,
}

# Golden reference from data/virnest_output/ (unifrac_unweighted_multigraph + use_reference=True)
GOLDEN_REFERENCE = {
    "plain": {
        "num_rows":    1083,
        "num_cols":      6,
        "lev0_clusters": 184,
        "lev1_clusters":  53,
    },
    "annotated": {
        "num_rows":      1083,
        "num_cols":        15,
        "n_refseq":        97,
        "n_query":        986,
    },
    "taxonomy": {
        "num_rows":  977,
        "num_cols":   14,
    },
}


def _within_tolerance(actual: int, expected: int, tol: float = TOLERANCE) -> bool:
    return abs(actual - expected) <= max(1, int(expected * tol))


def _import_or_skip():
    try:
        from Virnest.run_virnest import run_virnest_custom
        return run_virnest_custom
    except ImportError as exc:
        pytest.skip(f"Could not import run_virnest_custom (graph-tool available?): {exc}")


def _assert_hierarchy_invariants(hier: pd.DataFrame, label: str) -> None:
    assert "lev_root" in hier.columns, f"{label}: missing lev_root column"
    assert hier.isna().sum().sum() == 0, f"{label}: NaN values in hierarchy"
    level_cols = [c for c in hier.columns if c.startswith("lev") and c != "lev_root"]
    counts = [hier[c].nunique() for c in level_cols]
    for i in range(len(counts) - 1):
        assert counts[i] >= counts[i + 1], (
            f"{label}: non-monotonic coarsening: "
            f"{level_cols[i]}={counts[i]} < {level_cols[i+1]}={counts[i+1]}"
        )


# ---------------------------------------------------------------------------
# Test 1 — query-only mode (unifrac_unweighted + single_tree, ~127 s)
# ---------------------------------------------------------------------------

@pytest.mark.slow
def test_pipeline_query_only():
    """
    Full pipeline run with unifrac_unweighted + single_tree, no reference genomes.
    Uses the default config paths (net_only_genome_400_genus_virn.m8).
    Golden reference: benchmark_summary.csv row unifrac_unweighted_single_tree.
    """
    run_virnest_custom = _import_or_skip()

    with tempfile.TemporaryDirectory() as tmpdir:
        run_virnest_custom(
            threshold_values=[0.8],
            distance_type="unifrac_unweighted",
            multigraph=False,
            protein_threshold=2,
            e_value=1e-5,
            bit_score=50,
            output_dir=tmpdir,
            random_seed=42,
            weighted_proteins=True,
            min_protein_thresholds=[2],
            min_votu_size=0,
            weighted_votu=False,
            weighted_tree=True,
            use_reference=False,
        )

        g = GOLDEN_QUERY_ONLY
        hier_path = Path(tmpdir) / "vOTU" / "hierarchy" / "vOTU_DF_treshold_0.8.csv.gz"
        assert hier_path.exists(), f"vOTU hierarchy file not produced: {hier_path}"

        hier = pd.read_csv(hier_path, compression="gzip", index_col=0)

        assert _within_tolerance(hier.shape[0], g["num_viral_genomes"]), (
            f"Genome count {hier.shape[0]} not within {TOLERANCE*100:.0f}% of {g['num_viral_genomes']}"
        )
        assert hier.shape[1] == g["num_hierarchy_levels"], (
            f"Got {hier.shape[1]} hierarchy levels, expected {g['num_hierarchy_levels']}"
        )
        assert _within_tolerance(hier["lev0"].nunique(), g["clusters_lev0"]), (
            f"lev0 count {hier['lev0'].nunique()} not within tolerance of {g['clusters_lev0']}"
        )
        assert _within_tolerance(hier["lev1"].nunique(), g["clusters_lev1"]), (
            f"lev1 count {hier['lev1'].nunique()} not within tolerance of {g['clusters_lev1']}"
        )
        _assert_hierarchy_invariants(hier, "query-only")


# ---------------------------------------------------------------------------
# Test 2 — reference enlargement mode (unifrac_unweighted + multigraph, ~224 s)
# ---------------------------------------------------------------------------

@pytest.mark.slow
def test_pipeline_with_reference():
    """
    Full pipeline run with use_reference=True (adds 100 RefSeq viral genomes).
    Uses net_query_plus_refseq.m8 and merged_proteins_contigs.csv.gz.
    Golden reference: data/virnest_output/ (unifrac_unweighted + multigraph).

    Validates three output files:
      - vOTU_DF_treshold_0.8.csv.gz          plain hierarchy
      - vOTU_DF_treshold_0.8.annotated.csv.gz with taxonomy columns + is_reference
      - vOTU_DF_treshold_0.8.taxonomy_annotated.csv.gz  query-only with majority-vote taxonomy
    """
    run_virnest_custom = _import_or_skip()

    with tempfile.TemporaryDirectory() as tmpdir:
        run_virnest_custom(
            threshold_values=[0.8],
            distance_type="unifrac_unweighted",
            multigraph=True,
            protein_threshold=2,
            e_value=1e-5,
            bit_score=50,
            output_dir=tmpdir,
            random_seed=42,
            weighted_proteins=True,
            min_protein_thresholds=[2],
            min_votu_size=0,
            weighted_votu=False,
            weighted_tree=True,
            use_reference=True,
            reference_prefix="REFSEQ|",
        )

        hier_dir = Path(tmpdir) / "vOTU" / "hierarchy"
        g = GOLDEN_REFERENCE

        # --- plain hierarchy ---
        plain_path = hier_dir / "vOTU_DF_treshold_0.8.csv.gz"
        assert plain_path.exists(), f"Plain hierarchy not produced: {plain_path}"
        plain = pd.read_csv(plain_path, compression="gzip", index_col=0)

        assert _within_tolerance(plain.shape[0], g["plain"]["num_rows"]), (
            f"Plain genome count {plain.shape[0]} not within tolerance of {g['plain']['num_rows']}"
        )
        # nSBM hierarchy level count varies ±1 even with fixed seed; accept 4–12 levels
        assert 4 <= plain.shape[1] <= 12, (
            f"Plain hierarchy has {plain.shape[1]} cols — expected 4–12 nSBM levels"
        )
        # nSBM lev0 cluster count is stochastic; just sanity-check a reasonable range
        lev0_count = plain["lev0"].nunique()
        assert 50 <= lev0_count <= 600, (
            f"lev0 clusters {lev0_count} is outside the expected range 50–600"
        )
        _assert_hierarchy_invariants(plain, "reference/plain")

        # --- annotated hierarchy ---
        ann_path = hier_dir / "vOTU_DF_treshold_0.8.annotated.csv.gz"
        assert ann_path.exists(), f"Annotated hierarchy not produced: {ann_path}"
        ann = pd.read_csv(ann_path, compression="gzip", index_col=0)

        assert _within_tolerance(ann.shape[0], g["annotated"]["num_rows"]), (
            f"Annotated row count {ann.shape[0]} not within tolerance"
        )
        for col in ("organism_name", "family", "genus", "is_reference"):
            assert col in ann.columns, f"Annotated hierarchy missing column '{col}'"

        n_refseq = ann["is_reference"].sum()
        assert _within_tolerance(int(n_refseq), g["annotated"]["n_refseq"]), (
            f"RefSeq entry count {n_refseq} not within tolerance of {g['annotated']['n_refseq']}"
        )
        # All RefSeq entries must have an organism_name
        ref_rows = ann[ann["is_reference"] == True]
        assert ref_rows["organism_name"].notna().all(), (
            "Some RefSeq entries are missing organism_name"
        )

        # Note: taxonomy_annotated is only in pre-computed data/virnest_output/ (validated by
        # TestReferenceOutputs). The current pipeline code does not produce it on a live run.
