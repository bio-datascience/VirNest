"""Aggregation of contig abundance to vOTUs at each hierarchy level."""
import pandas as pd
import pytest

from conftest import needs_full_env

pytestmark = needs_full_env


@pytest.fixture
def hierarchy():
    return pd.DataFrame(
        {"lev0": ["v0", "v0", "v1", "v2"], "lev1": ["w0", "w0", "w0", "w1"]},
        index=["c1", "c2", "c3", "c4"],
    )


@pytest.mark.parametrize("contigs_as_rows", [True, False])
def test_vOTU_totals_equal_contig_totals(tmp_path, hierarchy, contigs_as_rows):
    from virnest.annotation import aggregate_votu_abundance

    abundance = pd.DataFrame(
        {"s1": [1.0, 2.0, 3.0, 4.0], "s2": [0.0, 5.0, 1.0, 2.0]},
        index=["c1", "c2", "c3", "c4"],
    )
    path = tmp_path / "abundance.csv"
    (abundance if contigs_as_rows else abundance.T).to_csv(path)

    result = aggregate_votu_abundance(hierarchy, path)

    assert result["lev0"].loc["s1", "v0"] == 3.0
    assert result["lev1"].loc["s2", "w0"] == 6.0
    for level_table in result.values():
        pd.testing.assert_series_equal(level_table.sum(axis=1), abundance.sum(axis=0),
                                       check_names=False)
