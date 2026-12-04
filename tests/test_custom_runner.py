"""run_virnest_custom must pass the user's settings on to the pipeline steps."""
from conftest import needs_full_env

pytestmark = needs_full_env


def test_seed_and_protein_thresholds_reach_the_steps(tmp_path, monkeypatch):
    import virnest.run_virnest as rv
    from virnest.utils.config import get_global_config, set_output_dir

    set_output_dir(tmp_path)
    paths = get_global_config().intermediate_paths
    for required in (paths.MMSEQS2_OUTPUT, paths.PA_MATRIX):
        required.parent.mkdir(parents=True, exist_ok=True)
        required.touch()

    calls = {}

    def record(name, result):
        def step(*args, **kwargs):
            calls[name] = args
            return result
        return step

    monkeypatch.setattr(rv, "compute_protein_clusters", record("clusters", ("df", "tree")))
    monkeypatch.setattr(rv, "compute_presence_absence", record("matrix", "pa"))
    monkeypatch.setattr(rv, "compute_distance", record("distance", "dist"))
    monkeypatch.setattr(rv, "compute_votu", record("votu", None))

    rv.run_virnest_custom(output_dir=str(tmp_path), random_seed=7, min_protein_thresholds=[3, 5])

    assert calls["clusters"][6] == 7
    assert calls["matrix"][5] == [3, 5]
