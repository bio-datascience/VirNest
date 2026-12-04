"""Scientific regression tests: the pipeline must reproduce the frozen outputs of
tests/regression/expected/<platform>/ (see cases.py).

Comparisons do not depend on arbitrary labels:
- protein clusters and vOTU hierarchies: identical partitions at every level (adjusted Rand index 1);
- presence/absence matrices: identical up to the order and names of the protein-cluster columns;
- distance matrices: equal within ATOL (UniFrac is computed in single precision).
Each case is also rerun under a second PYTHONHASHSEED: results must not depend on it.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import adjusted_rand_score

from tests.regression.cases import CASES, EXPECTED, collect, platform_tag, run_case

ATOL = 1e-6

pytestmark = pytest.mark.regression


def assert_same_partitions(a: pd.DataFrame, b: pd.DataFrame, what: str) -> None:
    assert set(a.index) == set(b.index), f"{what}: different members"
    b = b.loc[a.index]
    assert list(a.columns) == list(b.columns), f"{what}: different levels {list(a.columns)} vs {list(b.columns)}"
    for level in a.columns:
        ari = adjusted_rand_score(a[level].astype(str), b[level].astype(str))
        assert ari == pytest.approx(1.0), f"{what}, {level}: ARI {ari:.4f}"


def assert_same_columns_up_to_labels(a: pd.DataFrame, b: pd.DataFrame, what: str) -> None:
    assert set(a.index) == set(b.index), f"{what}: different rows"
    b = b.loc[a.index]
    cols_a = sorted(tuple(a[c].to_numpy()) for c in a.columns)
    cols_b = sorted(tuple(b[c].to_numpy()) for c in b.columns)
    assert cols_a == cols_b, f"{what}: columns differ"


def assert_close_matrix(a: pd.DataFrame, b: pd.DataFrame, what: str) -> None:
    assert set(a.index) == set(b.index) and set(a.columns) == set(b.columns), f"{what}: different labels"
    b = b.loc[a.index, a.columns]
    np.testing.assert_allclose(a.to_numpy(float), b.to_numpy(float), atol=ATOL, err_msg=what)


def compare(expected: dict[str, pd.DataFrame], got: dict[str, pd.DataFrame], case_name: str) -> None:
    assert sorted(expected) == sorted(got), f"{case_name}: output files {sorted(got)} vs {sorted(expected)}"
    for key, exp in expected.items():
        what = f"{case_name}/{key}"
        if key.startswith(("procs__", "votu__")):
            assert_same_partitions(exp, got[key], what)
        elif key.startswith("presence_absence__"):
            assert_same_columns_up_to_labels(exp, got[key], what)
        else:
            assert_close_matrix(exp, got[key], what)


def load_expected(case_name: str) -> dict[str, pd.DataFrame]:
    folder = EXPECTED / case_name
    if not folder.is_dir():
        pytest.skip(f"no expected outputs for platform {platform_tag()}")
    return {f.name: pd.read_csv(f, index_col=0) for f in sorted(folder.iterdir())}


@pytest.mark.parametrize("case", CASES, ids=[c.name for c in CASES])
def test_reproduces_frozen_outputs(case, tmp_path):
    expected = load_expected(case.name)
    compare(expected, collect(run_case(case, tmp_path, hashseed="0"), case), case.name)


@pytest.mark.parametrize("case", CASES, ids=[c.name for c in CASES])
def test_independent_of_hash_seed(case, tmp_path):
    a = collect(run_case(case, tmp_path, hashseed="0"), case)
    b = collect(run_case(case, tmp_path, hashseed="123"), case)
    compare(a, b, f"{case.name} (hash seed 0 vs 123)")
