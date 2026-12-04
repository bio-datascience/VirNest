"""Without explicit thresholds, each mode uses the one from the paper: 0.1 for VirNest-MG, 0.8 for VirNest."""
import pytest

from conftest import needs_full_env

pytestmark = needs_full_env


class _StopAfterSetup(Exception):
    pass


def _stop(*args, **kwargs):
    raise _StopAfterSetup


@pytest.fixture
def contigs(tmp_path):
    fasta = tmp_path / "contigs.fasta"
    fasta.write_text(">c1\nACGT\n")
    return fasta


def _thresholds_used(runner, tmp_path, monkeypatch, **kwargs):
    import virnest.run_virnest as rv
    from virnest.utils.config import get_global_config

    monkeypatch.setattr(rv, "show_welcome_banner", _stop)
    with pytest.raises((_StopAfterSetup, SystemExit)):
        getattr(rv, runner)(output_dir=str(tmp_path / "out"), **kwargs)
    return get_global_config().params.vOTU_thresholds


@pytest.mark.parametrize("multigraph, expected", [(True, [0.1]), (False, [0.8])])
def test_default_follows_mode(multigraph, expected):
    from virnest.utils.virnest_shared_utils import default_votu_thresholds

    assert default_votu_thresholds(multigraph) == expected


@pytest.mark.parametrize("multigraph, expected", [(True, [0.1]), (False, [0.8])])
def test_run_virnest_uses_mode_default(tmp_path, monkeypatch, contigs, multigraph, expected):
    used = _thresholds_used("run_virnest", tmp_path, monkeypatch,
                            genome_file=str(contigs), multigraph=multigraph)

    assert used == expected


@pytest.mark.parametrize("multigraph, expected", [(True, [0.1]), (False, [0.8])])
def test_run_virnest_custom_uses_mode_default(tmp_path, monkeypatch, multigraph, expected):
    used = _thresholds_used("run_virnest_custom", tmp_path, monkeypatch, multigraph=multigraph)

    assert used == expected


def test_explicit_thresholds_are_kept(tmp_path, monkeypatch, contigs):
    used = _thresholds_used("run_virnest", tmp_path, monkeypatch,
                            genome_file=str(contigs), multigraph=True, threshold_values=[0.3])

    assert used == [0.3]


@pytest.mark.parametrize("args, expected", [([], None), (["--votu-thresholds", "0.3"], [0.3])])
def test_cli_leaves_the_choice_to_run_virnest(monkeypatch, contigs, tmp_path, args, expected):
    from typer.testing import CliRunner

    import virnest.run_virnest as rv
    from virnest.cli import app

    seen = {}
    monkeypatch.setattr(rv, "run_virnest", lambda **kwargs: seen.update(kwargs))

    result = CliRunner().invoke(app, ["run-pipeline", str(contigs), str(tmp_path / "out"), *args])

    assert result.exit_code == 0, result.output
    assert seen["threshold_values"] == expected
