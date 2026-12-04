"""The run's random seed reaches the vOTU (gene-sharing network) nSBM fits, not only the protein step."""
from pathlib import Path

import pandas as pd
import pytest

from virnest import VirNest, run_virnest
from virnest.utils.config import set_output_dir


class _Captured(Exception):
    pass


@pytest.mark.parametrize("multigraph", [False, True])
@pytest.mark.parametrize("seed, expected", [(None, 42), (7, 7)])
def test_compute_votu_passes_the_seed(tmp_path: Path, monkeypatch, multigraph, seed, expected):
    dist_dir = tmp_path / "dist"
    dist_dir.mkdir()
    names = ["a", "b", "c"]
    d = pd.DataFrame([[1.0, 1.0, 1.0], [0.05, 1.0, 1.0], [0.9, 0.05, 1.0]], index=names, columns=names)
    d.to_csv(dist_dir / "Unifrac_test.csv.gz", compression="gzip")
    set_output_dir(str(tmp_path / "out"))
    # random_seed=None means "the run's --seed"; set it explicitly (the configuration is process-global)
    from virnest.utils.config import get_global_config
    monkeypatch.setattr(get_global_config().params, "seed_", 42)

    seen = {}

    def capture(*args, **kwargs):
        seen["seed_"] = kwargs.get("seed_")
        raise _Captured

    monkeypatch.setattr(VirNest, "Construct_VC", capture)
    with pytest.raises(_Captured):
        run_virnest.compute_votu([0.1], multigraph, str(dist_dir), "unifrac_unweighted", random_seed=seed)
    assert seen["seed_"] == expected
