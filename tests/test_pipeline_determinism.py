"""
End-to-end steps 1-4 on the synthetic network, as the paper's script runs them.

Each run is a separate Python process with its own hash seed, and the second run
reads the hits in reverse order: with the same random seed, the vOTUs must be
byte-identical.
"""
import gzip
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from sklearn.metrics import adjusted_rand_score

from conftest import TESTS_DIR, needs_full_env

pytestmark = needs_full_env

MODES = {"mg": ("0.1", 0.6), "vn": ("0.8", 0.9)}  # threshold, minimum ARI at lev0


def _run(network, mapping, out_dir, mode, hash_seed):
    env = {**os.environ, "PYTHONHASHSEED": str(hash_seed)}
    subprocess.run([sys.executable, str(TESTS_DIR / "run_chain.py"),
                    str(network), str(mapping), str(out_dir), mode],
                   env=env, check=True, capture_output=True)
    threshold = MODES[mode][0]
    return Path(out_dir) / "vOTU" / "hierarchy" / f"vOTU_DF_treshold_{threshold}.csv.gz"


@pytest.mark.parametrize("mode", sorted(MODES))
def test_same_vOTUs_across_processes_and_hit_order(tmp_path, synthetic_network, mode):
    network, mapping = synthetic_network
    reversed_network = tmp_path / "reversed.m8"
    lines = Path(network).read_text().splitlines(keepends=True)
    reversed_network.write_text("".join(lines[::-1]))

    first = _run(network, mapping, tmp_path / "run1", mode, hash_seed=1)
    second = _run(reversed_network, mapping, tmp_path / "run2", mode, hash_seed=2)

    assert gzip.open(first).read() == gzip.open(second).read()


@pytest.mark.parametrize("mode", sorted(MODES))
def test_recovers_planted_groups(tmp_path, synthetic_network, mode):
    network, mapping = synthetic_network

    table = pd.read_csv(_run(network, mapping, tmp_path / "run", mode, hash_seed=0), index_col=0)
    planted = table.index.str.split("_").str[0]

    assert len(table) == pd.read_csv(mapping)["contig_id"].nunique()
    assert adjusted_rand_score(planted, table["lev0"]) >= MODES[mode][1]
