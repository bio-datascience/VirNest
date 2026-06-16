"""
Shared pytest fixtures for VirNest tests.
"""
from pathlib import Path
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).parent.parent
BENCHMARK_DIR = REPO_ROOT / "benchmark" / "benchmark_results"
DATA_DIR = REPO_ROOT / "data" / "virnest_preprocesing" / "virnest_input"


@pytest.fixture(scope="session")
def benchmark_summary() -> pd.DataFrame:
    """Load the pre-computed benchmark summary CSV."""
    path = BENCHMARK_DIR / "benchmark_summary.csv"
    assert path.exists(), f"Benchmark summary not found: {path}"
    return pd.read_csv(path)


@pytest.fixture(scope="session")
def protein_network_path() -> Path:
    return DATA_DIR / "protein_similarity" / "net_only_genome_400_genus_virn.m8"


@pytest.fixture(scope="session")
def protein_mapping_path() -> Path:
    return DATA_DIR / "presence_absence_matrix" / "presence_absence_proteins_contigs.csv.gz"


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: marks tests as slow (full pipeline run, >2 min)")
