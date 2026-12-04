"""Defaults that decide whether optional pipeline steps run, and the logger."""
from pathlib import Path

import pytest

from conftest import needs_full_env

pytestmark = needs_full_env


def test_abundance_matrix_defaults_to_none():
    from virnest.utils.config import InputPaths

    paths = InputPaths(Path("/nonexistent/root"))

    assert paths.ABUNDANCE_MATRIX_RAW is None


def test_validate_ignores_missing_optional_abundance(tmp_path):
    from virnest.utils.config import InputPaths

    genome = tmp_path / "contigs.fasta"
    genome.write_text(">c1\nACGT\n")
    paths = InputPaths(tmp_path)
    paths.GENOME_FILE = genome

    assert paths.validate()


def test_reference_mode_is_off_by_default():
    from virnest.utils.config import PipelineParameters

    assert PipelineParameters().use_reference is False


def test_logger_warning_continues(capsys):
    from virnest.run_virnest import VirNestLogger

    VirNestLogger().warning("reference taxonomy missing")

    assert "reference taxonomy missing" in capsys.readouterr().out


def test_logger_error_exits():
    from virnest.run_virnest import VirNestLogger

    with pytest.raises(SystemExit):
        VirNestLogger().error("fatal")
