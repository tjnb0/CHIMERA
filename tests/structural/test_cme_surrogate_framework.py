import hashlib
import json
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest

from scripts import cme_surrogate, run_cme_surrogate_ensemble


REPO_ROOT = Path(__file__).resolve().parents[2]


def _config_with_resolution(resolution=192, nt=768):
    config = cme_surrogate._deep_merge(cme_surrogate.DEFAULT_DESIGN_CONFIG, {})  # type: ignore[attr-defined]
    config["production_resolution"] = resolution
    config["fixed"]["Nt"] = nt
    return config


def _sample_time_axis(final_time: float = 10.0) -> np.ndarray:
    return np.array([0.0, 0.5 * final_time, final_time], dtype=np.float64)


def _completion_log_line(final_time: float) -> str:
    return f" 100%:  t =  {final_time:0.3f}  , avg(|divB|) =  2.5000E-03\n"


def _write_fake_probe_h5(path: Path, offset: float, final_time: float = 10.0, x_center: float = 2.0, y_center: float = 0.0) -> None:
    sensor_x, sensor_y = cme_surrogate.sensor_layout(0.30, x_center=x_center, y_center=y_center)
    time_axis = _sample_time_axis(final_time)
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as handle:
        handle.create_group("time")
        handle["time"].create_dataset("sim_time", data=time_axis)
        handle.create_group("signals")
        handle.create_group("metadata")
        handle["metadata"].create_dataset("probe_preset", data=np.array([b"cme_surrogate_v1"]))
        handle.create_dataset("sensor_x", data=sensor_x)
        handle.create_dataset("sensor_y", data=sensor_y)
        yy, xx = np.indices((5, 5), dtype=np.float64)
        base = xx + yy + offset
        tracer = np.zeros((3, 5, 5), dtype=np.float64)
        tracer[1, 2, 2] = 0.2 + offset
        tracer[2, 2, 2] = 0.4 + offset
        signals = {
            "rho": np.stack([1.0 + 0.1 * base, 1.2 + 0.1 * base, 1.1 + 0.1 * base]),
            "P": np.stack([1.0 + 0.05 * base, 1.1 + 0.05 * base, 1.05 + 0.05 * base]),
            "Vx": np.stack([0.6 + 0.01 * base, 0.9 + 0.01 * base, 0.7 + 0.01 * base]),
            "Vy": np.stack([0.0 * base, 0.01 * base, 0.0 * base]),
            "Bx": np.stack([1.0 + 0.02 * base, 1.0 + 0.02 * base, 1.0 + 0.02 * base]),
            "By": np.stack([0.0 * base, 0.0 * base, 0.0 * base]),
            "cme_fraction": tracer,
        }
        for name, values in signals.items():
            handle["signals"].create_dataset(name, data=values)


def _write_fake_field_h5(path: Path, final_time: float = 10.0) -> None:
    time_axis = _sample_time_axis(final_time)
    rho0 = np.ones((8, 8), dtype=np.float64)
    rho1 = 1.0 + 0.4 * np.exp(-(((np.arange(8)[:, None] - 4.0) ** 2 + (np.arange(8)[None, :] - 4.0) ** 2) / 4.0))
    rho2 = 1.0 + 0.2 * np.exp(-(((np.arange(8)[:, None] - 6.0) ** 2 + (np.arange(8)[None, :] - 4.0) ** 2) / 4.0))
    p0 = np.ones((8, 8), dtype=np.float64)
    p1 = 1.0 + 0.1 * (rho1 - 1.0)
    p2 = 1.0 + 0.1 * (rho2 - 1.0)
    c0 = np.zeros((8, 8), dtype=np.float64)
    c1 = np.clip(rho1 - 1.0, 0.0, 1.0)
    c2 = np.clip(rho2 - 1.0, 0.0, 1.0)
    dx = 0.75
    final_mass = float(np.maximum(rho2 * c2, 0.0).sum() * dx * dx)

    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as handle:
        for group_name, snapshots in {
            "rho": [rho0, rho1, rho2],
            "P": [p0, p1, p2],
            "Bx": [np.ones((8, 8), dtype=np.float64)] * 3,
            "By": [np.zeros((8, 8), dtype=np.float64)] * 3,
            "Vx": [0.6 * np.ones((8, 8), dtype=np.float64)] * 3,
            "Vy": [np.zeros((8, 8), dtype=np.float64)] * 3,
            "cme_fraction": [c0, c1, c2],
        }.items():
            group = handle.create_group(group_name)
            for index, values in enumerate(snapshots):
                group.create_dataset(f"SNAPSHOT{index}", data=values)

        handle.create_group("time")
        handle["time"].create_dataset("sim_time", data=time_axis)
        handle.create_group("parameters")
        handle.create_group("domain_metadata")
        handle["domain_metadata"].create_dataset("domain_min", data=np.array([-3.0]))
        handle["domain_metadata"].create_dataset("domain_max", data=np.array([3.0]))
        handle["domain_metadata"].create_dataset("dx", data=np.array([dx]))
        handle.create_group("wind_tunnel_metadata")
        handle.create_group("cme_fraction_metadata")
        handle["cme_fraction_metadata"].create_dataset("initial_tracer_mass", data=np.array([0.0]))
        handle.create_group("cme_fraction_budget")
        handle["cme_fraction_budget"].create_dataset("net_domain_mass_change", data=np.array([0.0, 0.5 * final_mass, final_mass]))


def _manifest_row():
    config = _config_with_resolution()
    manifest, _ = cme_surrogate.build_manifest_tables(config)
    return manifest.iloc[0].to_dict()


TEST_SOLVER = hashlib.sha256(Path(sys.executable).read_bytes()).hexdigest()


def _write_parameters(experiment_dir, row):
    paths = cme_surrogate.case_run_paths(experiment_dir, row["case_id"])
    cme_surrogate.write_text_atomic(experiment_dir / "solver.sha256", TEST_SOLVER + "\n")
    payload = {**cme_surrogate.build_parameter_payload(row), "solver_sha256": TEST_SOLVER}
    cme_surrogate.write_json_atomic(paths["parameters_file"], payload)


@pytest.mark.parametrize("changed", ["legacy", "solver", "parameters", "inputs", "index", "orphan"])
def test_resume_checks_whole_experiment_before_launch(tmp_path, monkeypatch, capsys, changed):
    manifest, _ = cme_surrogate.build_manifest_tables(_config_with_resolution())
    manifest = manifest.iloc[:2]
    manifest.to_csv(tmp_path / "manifest.csv", index=False)
    experiment = tmp_path / "experiment"
    index = cme_surrogate.initialize_run_index(manifest, experiment)
    row = manifest.iloc[0].to_dict()
    paths = cme_surrogate.case_run_paths(experiment, row["case_id"])
    _write_parameters(experiment, row)
    _write_fake_probe_h5(paths["probe_h5"], offset=0.0)
    index.loc[0, "status"] = "completed"
    index.loc[0, "solver_sha256"] = TEST_SOLVER
    (tmp_path / "chimera").write_bytes(Path(sys.executable).read_bytes())
    if changed == "legacy":
        (experiment / "solver.sha256").unlink()
        cme_surrogate.write_json_atomic(paths["parameters_file"], cme_surrogate.build_parameter_payload(row))
        index = index.drop(columns="solver_sha256")
    elif changed == "solver":
        (tmp_path / "chimera").write_bytes(b"different build")
    elif changed in ("parameters", "inputs"):
        payload = json.loads(paths["parameters_file"].read_text())
        if changed == "parameters":
            payload["solver_sha256"] = "0" * 64
        else:
            payload["U_sw"] += 0.1
        cme_surrogate.write_json_atomic(paths["parameters_file"], payload)
    elif changed == "index":
        index.loc[1, "parameter_hash"] = "old design"
    elif changed == "orphan":
        paths["parameters_file"].unlink()
    index.to_csv(experiment / "run_index.csv", index=False)
    before = {p: p.read_bytes() for p in experiment.rglob("*") if p.is_file()}
    monkeypatch.setattr(run_cme_surrogate_ensemble, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(cme_surrogate, "execute_case_worker", lambda *a, **kw: pytest.fail("launched a case"))
    monkeypatch.setattr(sys, "argv", ["runner", "--manifest", str(tmp_path / "manifest.csv"),
                                     "--experiment", str(experiment), "--resume", "--limit", "1"])
    with pytest.raises(SystemExit):
        run_cme_surrogate_ensemble.main()
    assert "fresh" in capsys.readouterr().err
    if changed == "legacy":
        monkeypatch.setattr(sys, "argv", [*sys.argv, "--verify"])
        with pytest.raises(SystemExit):
            run_cme_surrogate_ensemble.main()
        assert "fresh" in capsys.readouterr().err
    assert before == {p: p.read_bytes() for p in experiment.rglob("*") if p.is_file()}


def test_pilot_rejects_incompatible_build_before_reusing_cache(tmp_path, monkeypatch):
    (tmp_path / "chimera").write_bytes(b"different build")
    config = _config_with_resolution()
    row = cme_surrogate.build_pilot_cases_table(config).iloc[0].to_dict()
    _write_parameters(tmp_path / "pilot", row)
    monkeypatch.setattr(cme_surrogate, "execute_case_worker", lambda *a, **kw: pytest.fail("launched a case"))
    with pytest.raises(ValueError, match="fresh"):
        cme_surrogate.run_resolution_pilot(config, tmp_path, tmp_path)


def test_verify_cannot_relabel_old_completed_outputs(tmp_path):
    row = _manifest_row()
    paths = cme_surrogate.case_run_paths(tmp_path, row["case_id"])
    _write_parameters(tmp_path, row)
    (tmp_path / "solver.sha256").write_text("0" * 64)
    cme_surrogate.write_json_atomic(paths["status_file"], {
        "status": "completed", "quality_pass": True, "field_h5_deleted_after_postprocess": True,
    })
    _write_fake_probe_h5(paths["probe_h5"], offset=0.0)
    record = cme_surrogate.validate_run(row, tmp_path, stale_after_hours=6.0)
    assert record["status"] == "stale"
    assert record["failure_reason"] == "solver_sha256_mismatch"
    assert not record["quality_pass"]


def test_manifest_generation_is_deterministic_and_single_cohort():
    config = _config_with_resolution()
    manifest_a, derived_a = cme_surrogate.build_manifest_tables(config)
    manifest_b, derived_b = cme_surrogate.build_manifest_tables(config)

    pd.testing.assert_frame_equal(manifest_a, manifest_b)
    pd.testing.assert_frame_equal(derived_a, derived_b)

    assert len(manifest_a) == 512
    assert manifest_a["split"].nunique() == 1
    assert manifest_a["split"].iloc[0] == cme_surrogate.COHORT_LABEL
    assert manifest_a["chi"].between(2.0, 5.0).all()
    assert manifest_a["beta_w"].between(0.5, 8.0).all()
    assert np.allclose(manifest_a["U_cme"], manifest_a["U_sw"] + manifest_a["DeltaU"])
    assert derived_a["cells_per_radius"].nunique() == 1
    assert derived_a["cells_per_radius"].iloc[0] == pytest.approx(5.76)


def test_parameter_hash_changes_when_domain_changes():
    config = _config_with_resolution()
    manifest, _ = cme_surrogate.build_manifest_tables(config)
    row = manifest.iloc[0].to_dict()

    wider_domain_row = dict(row)
    wider_domain_row["domain_min"] = -5.0
    wider_domain_row["domain_max"] = 5.0

    narrower_domain_row = dict(row)
    narrower_domain_row["domain_min"] = -3.0
    narrower_domain_row["domain_max"] = 3.0

    assert cme_surrogate.parameter_hash(wider_domain_row) != cme_surrogate.parameter_hash(narrower_domain_row)


def test_sensor_layout_and_command_generation(tmp_path):
    sensor_x, sensor_y = cme_surrogate.sensor_layout(0.30)
    assert np.allclose(sensor_x[0], [1.70, 1.85, 2.00, 2.15, 2.30], atol=1.0e-12)
    assert np.allclose(sensor_y[:, 0], [-0.30, -0.15, 0.00, 0.15, 0.30], atol=1.0e-12)

    config = _config_with_resolution()
    manifest, _ = cme_surrogate.build_manifest_tables(config)
    row = manifest.iloc[0].to_dict()
    command = cme_surrogate.build_chimera_command(REPO_ROOT, row, tmp_path / row["case_id"])
    command_text = " ".join(command)

    assert command[0].endswith("chimera")
    assert "wind_case=cme_surrogate_v1" in command_text
    assert "probe_preset=cme_surrogate_v1" in command_text
    assert any(token.startswith("wind_u_sw=") for token in command)
    assert any(token.startswith("wind_beta=") for token in command)
    assert any(token.startswith("wind_domain_min=") for token in command)
    assert any(token.startswith("wind_domain_max=") for token in command)
    assert any(token.startswith("wind_x_cme0=") for token in command)
    assert any(token.startswith("probe_x_center=") for token in command)
    assert any(token.startswith("probe_y_center=") for token in command)
    assert any(token.startswith("wind_t_final=") for token in command)


def test_probe_summary_uses_sensor_grid_center_for_central_probe(tmp_path):
    probe_h5 = tmp_path / "shifted_probes.h5"
    _write_fake_probe_h5(probe_h5, offset=0.0, x_center=5.0, y_center=0.0)

    summary = cme_surrogate.summarize_probe_file(probe_h5, arrival_threshold=1.0e-3)
    assert summary["central_probe_detects_tracer"] is True
    assert summary["central_probe_arrival_time"] == pytest.approx(5.0)


def test_pilot_tracer_centroid_uses_hdf5_yx_order():
    rho = np.full((4, 4), 2.0)
    tracer = np.zeros_like(rho)
    tracer[1, 3] = 0.5
    result = cme_surrogate._tracer_mass_and_centroid(rho, tracer, domain_min=-1.0, dx=0.5)
    assert result == pytest.approx((0.25, 0.75, -0.25))


@pytest.mark.parametrize(
    "times",
    [[0.0, 5.0, np.inf], [0.0, np.nan, 10.0], [0.0, 0.0, 10.0], [0.0, 7.0, 6.0], [[0.0], [5.0], [10.0]]],
)
def test_read_probe_file_rejects_invalid_time_axis(tmp_path, times):
    path = tmp_path / "probes.h5"
    _write_fake_probe_h5(path, offset=0.0)
    with h5py.File(path, "r+") as handle:
        del handle["time/sim_time"]
        handle["time/sim_time"] = times
    with pytest.raises(ValueError, match="time"):
        cme_surrogate.read_probe_file(path)


def test_read_probe_file_preserves_native_time_last_samples(tmp_path):
    path = tmp_path / "probes.h5"
    _write_fake_probe_h5(path, offset=0.0)
    values = np.arange(75).reshape(5, 5, 3)
    with h5py.File(path, "r+") as handle:
        del handle["signals/By"]
        handle["signals/By"] = values
    probe = cme_surrogate.read_probe_file(path)
    np.testing.assert_array_equal(probe["signals"]["By"], values.transpose(2, 0, 1))


def test_native_probe_cube_with_five_samples_uses_writer_order(tmp_path):
    path = tmp_path / "probes.h5"
    _write_fake_probe_h5(path, offset=0.0)
    values = np.arange(125).reshape(5, 5, 5)
    with h5py.File(path, "r+") as handle:
        handle["metadata/sampling_mode"] = np.bytes_("native_timestep")
        del handle["time/sim_time"]
        handle["time/sim_time"] = np.arange(5)
        for channel in cme_surrogate.DATASET_SIGNAL_ORDER:
            del handle["signals"][channel]
            handle["signals"][channel] = values
    probe = cme_surrogate.read_probe_file(path)
    np.testing.assert_array_equal(probe["signals"]["By"], np.moveaxis(values, -1, 0))


@pytest.mark.parametrize("problem", ["truncated", "shifted", "nonfinite"])
def test_probe_grid_matches_the_requested_case(tmp_path, problem):
    path = tmp_path / "probes.h5"
    _write_fake_probe_h5(path, offset=0.0)
    with h5py.File(path, "r+") as handle:
        if problem == "truncated":
            handle["time/sim_time"][-1] = 9.5
        else:
            handle["sensor_x"][0, 0] = np.inf if problem == "nonfinite" else 1.0
    with pytest.raises(ValueError, match="sensor|times"):
        cme_surrogate.load_completed_case_signals({**_manifest_row(), "probe_h5": str(path)})


@pytest.mark.parametrize("shape", [(3, 5), (3, 4, 5), (5, 4, 3), (5, 5, 4)])
def test_read_probe_file_rejects_malformed_channel(tmp_path, shape):
    path = tmp_path / "probes.h5"
    _write_fake_probe_h5(path, offset=0.0)
    with h5py.File(path, "r+") as handle:
        del handle["signals/By"]
        handle["signals/By"] = np.zeros(shape)
    with pytest.raises(ValueError, match="By"):
        cme_surrogate.read_probe_file(path)


def test_validate_run_rejects_nonfinite_off_center_signal(tmp_path):
    row = _manifest_row()
    _write_parameters(tmp_path, row)
    paths = cme_surrogate.case_run_paths(tmp_path, row["case_id"])
    _write_fake_field_h5(paths["field_h5"])
    _write_fake_probe_h5(paths["probe_h5"], offset=0.0)
    with h5py.File(paths["probe_h5"], "r+") as handle:
        handle["signals/By"][1, 0, 4] = np.nan
    record = cme_surrogate.validate_run(row, tmp_path, stale_after_hours=6.0)
    assert record["status"] == "corrupted"
    assert record["failure_reason"].startswith("probe_validation_failed")
    assert "By" in record["failure_reason"]


def test_stale_running_incomplete_and_failed_detection(tmp_path):
    config = _config_with_resolution()
    manifest, _ = cme_surrogate.build_manifest_tables(config)
    row = manifest.iloc[0].to_dict()

    experiment_dir = tmp_path / "experiment"
    paths = cme_surrogate.case_run_paths(experiment_dir, row["case_id"])
    paths["run_dir"].mkdir(parents=True, exist_ok=True)
    bad_payload = dict(cme_surrogate.build_parameter_payload(row))
    bad_payload["parameter_hash"] = "mismatch"
    cme_surrogate.write_json_atomic(paths["parameters_file"], bad_payload)
    stale = cme_surrogate.validate_run(row, experiment_dir, stale_after_hours=6.0)
    assert stale["status"] == "stale"

    running_row = dict(row)
    running_row["case_id"] = "case_running"
    running_row["parameter_hash"] = cme_surrogate.parameter_hash(running_row)
    running_paths = cme_surrogate.case_run_paths(experiment_dir, running_row["case_id"])
    running_paths["run_dir"].mkdir(parents=True, exist_ok=True)
    _write_parameters(experiment_dir, running_row)
    running_paths["field_h5"].touch()
    cme_surrogate.write_text_atomic(
        running_paths["log_file"],
        " 50%:  t =  3.000  , avg(|divB|) =  1.2500E-03\n",
    )
    cme_surrogate.write_json_atomic(
        running_paths["status_file"],
        {
            **cme_surrogate.build_pending_record(running_row, experiment_dir),
            "status": "running",
            "started_at": cme_surrogate.utc_now_iso(),
        },
    )
    running = cme_surrogate.validate_run(running_row, experiment_dir, stale_after_hours=6.0)
    assert running["status"] == "running"
    assert running["failure_reason"] == ""
    assert running["completion_fraction"] == 0.3
    assert running["max_avg_abs_divB"] == 1.25e-03

    incomplete_row = dict(row)
    incomplete_row["case_id"] = "case_incomplete"
    incomplete_row["parameter_hash"] = cme_surrogate.parameter_hash(incomplete_row)
    incomplete_paths = cme_surrogate.case_run_paths(experiment_dir, incomplete_row["case_id"])
    incomplete_paths["run_dir"].mkdir(parents=True, exist_ok=True)
    _write_parameters(experiment_dir, incomplete_row)
    cme_surrogate.write_json_atomic(
        incomplete_paths["status_file"],
        {
            **cme_surrogate.build_pending_record(incomplete_row, experiment_dir),
            "status": "running",
            "started_at": cme_surrogate.utc_now_iso(),
            "finished_at": cme_surrogate.utc_now_iso(),
            "exit_code": 0,
        },
    )
    incomplete = cme_surrogate.validate_run(incomplete_row, experiment_dir, stale_after_hours=6.0)
    assert incomplete["status"] == "incomplete"
    assert incomplete["failure_reason"] == "missing_outputs"

    failed_row = dict(row)
    failed_row["case_id"] = "case_failed"
    failed_row["parameter_hash"] = cme_surrogate.parameter_hash(failed_row)
    failed_paths = cme_surrogate.case_run_paths(experiment_dir, failed_row["case_id"])
    failed_paths["run_dir"].mkdir(parents=True, exist_ok=True)
    _write_parameters(experiment_dir, failed_row)
    cme_surrogate.write_json_atomic(
        failed_paths["status_file"],
        {
            **cme_surrogate.build_pending_record(failed_row, experiment_dir),
            "status": "running",
            "started_at": cme_surrogate.utc_now_iso(),
            "finished_at": cme_surrogate.utc_now_iso(),
            "exit_code": 3,
        },
    )
    failed = cme_surrogate.validate_run(failed_row, experiment_dir, stale_after_hours=6.0)
    assert failed["status"] == "failed"
    assert failed["failure_reason"] == "exit_code_3"


def test_restart_selection_logic():
    run_index = pd.DataFrame(
        [
            {"case_id": "a", "split": cme_surrogate.COHORT_LABEL, "status": "pending"},
            {"case_id": "b", "split": cme_surrogate.COHORT_LABEL, "status": "completed"},
            {"case_id": "c", "split": cme_surrogate.COHORT_LABEL, "status": "failed"},
            {"case_id": "d", "split": cme_surrogate.COHORT_LABEL, "status": "terminated"},
            {"case_id": "e", "split": cme_surrogate.COHORT_LABEL, "status": "stalled"},
            {"case_id": "f", "split": cme_surrogate.COHORT_LABEL, "status": "timeout"},
            {"case_id": "g", "split": cme_surrogate.COHORT_LABEL, "status": "incomplete"},
            {"case_id": "h", "split": cme_surrogate.COHORT_LABEL, "status": "corrupted"},
            {"case_id": "i", "split": cme_surrogate.COHORT_LABEL, "status": "stale"},
        ]
    )

    resume = cme_surrogate.select_cases_for_execution(run_index, resume=True)
    assert set(resume["case_id"]) == {"a", "c", "d", "e", "f", "g", "h"}

    restart_failed = cme_surrogate.select_cases_for_execution(run_index, restart_failed=True)
    assert set(restart_failed["case_id"]) == {"c"}

    restart_terminated = cme_surrogate.select_cases_for_execution(run_index, restart_terminated=True)
    assert set(restart_terminated["case_id"]) == {"d"}

    restart_stalled = cme_surrogate.select_cases_for_execution(run_index, restart_stalled=True)
    assert set(restart_stalled["case_id"]) == {"e"}

    restart_timeout = cme_surrogate.select_cases_for_execution(run_index, restart_timeout=True)
    assert set(restart_timeout["case_id"]) == {"f"}

    restart_incomplete = cme_surrogate.select_cases_for_execution(run_index, restart_incomplete=True)
    assert set(restart_incomplete["case_id"]) == {"g"}

    restart_stale = cme_surrogate.select_cases_for_execution(run_index, restart_stale=True)
    assert set(restart_stale["case_id"]) == {"i"}


def test_execute_case_worker_creates_and_updates_heartbeat(tmp_path, monkeypatch):
    row = _manifest_row()
    experiment_dir = tmp_path / "experiment"
    fake_child = tmp_path / "fake_child.py"
    heartbeat_payloads: list[dict[str, object]] = []
    fake_child.write_text(
        "\n".join(
            [
                "import time",
                "print(' 10%:  t =  0.600  , avg(|divB|) =  1.0000E-03', flush=True)",
                "time.sleep(0.15)",
                "print(' 20%:  t =  1.200  , avg(|divB|) =  2.0000E-03', flush=True)",
                "time.sleep(0.15)",
            ]
        )
        + "\n"
    )
    monkeypatch.setattr(
        cme_surrogate,
        "build_chimera_command",
        lambda repo_path, manifest_row, run_dir: [sys.executable, str(fake_child)],
    )
    original_write_heartbeat_file = cme_surrogate.write_heartbeat_file

    def capture_heartbeat(path, payload):
        heartbeat_payloads.append(dict(payload))
        original_write_heartbeat_file(path, payload)

    monkeypatch.setattr(cme_surrogate, "write_heartbeat_file", capture_heartbeat)

    result = cme_surrogate.execute_case_worker(
        REPO_ROOT,
        experiment_dir,
        row,
        stale_after_hours=6.0,
        monitor_options={
            "heartbeat_interval_s": 0.1,
            "hdf5_check_interval_s": 0.2,
            "stall_timeout_s": 5.0,
            "live_log": False,
        },
    )

    paths = cme_surrogate.case_run_paths(experiment_dir, row["case_id"])
    heartbeat = json.loads(paths["heartbeat_file"].read_text())
    assert (experiment_dir / "solver.sha256").read_text().strip() == TEST_SOLVER
    assert json.loads(paths["parameters_file"].read_text())["solver_sha256"] == TEST_SOLVER
    assert result["solver_sha256"] == TEST_SOLVER
    assert paths["heartbeat_file"].exists()
    assert heartbeat["case_id"] == row["case_id"]
    assert heartbeat["command"].endswith(str(fake_child))
    assert heartbeat["run_log_size_bytes"] > 0
    assert heartbeat["elapsed_wall_time_s"] >= 0.2
    assert heartbeat["inferred_latest_time"] == pytest.approx(1.2)
    assert heartbeat["last_log_line"].startswith("20%:")
    assert heartbeat["status"] == result["status"]
    assert len(heartbeat_payloads) >= 2
    assert any(payload["status"] == "running" for payload in heartbeat_payloads)
    assert heartbeat_payloads[-1]["status"] == result["status"]


def test_execute_case_worker_marks_stalled_case_and_updates_run_index(tmp_path, monkeypatch):
    row = _manifest_row()
    experiment_dir = tmp_path / "experiment"
    fake_child = tmp_path / "fake_stall.py"
    fake_child.write_text(
        "\n".join(
            [
                "import time",
                "print(' 10%:  t =  0.600  , avg(|divB|) =  1.0000E-03', flush=True)",
                "time.sleep(1.2)",
            ]
        )
        + "\n"
    )
    monkeypatch.setattr(
        cme_surrogate,
        "build_chimera_command",
        lambda repo_path, manifest_row, run_dir: [sys.executable, str(fake_child)],
    )

    result = cme_surrogate.execute_case_worker(
        REPO_ROOT,
        experiment_dir,
        row,
        stale_after_hours=6.0,
        monitor_options={
            "heartbeat_interval_s": 0.1,
            "hdf5_check_interval_s": 0.2,
            "stall_timeout_s": 0.25,
            "live_log": False,
        },
    )

    paths = cme_surrogate.case_run_paths(experiment_dir, row["case_id"])
    heartbeat = json.loads(paths["heartbeat_file"].read_text())
    status_payload = json.loads(paths["status_file"].read_text())
    run_index = pd.read_csv(experiment_dir / "run_index.csv")

    assert result["status"] == "stalled"
    assert heartbeat["status"] == "stalled"
    assert status_payload["status"] == "stalled"
    assert "no_progress_for" in status_payload["failure_reason"]
    assert run_index.loc[run_index["case_id"] == row["case_id"], "status"].iloc[0] == "stalled"


def test_progress_signature_detects_unchanged_state_as_stalled():
    started_at = "2026-06-23T21:22:13Z"
    base = cme_surrogate.build_heartbeat_payload(
        case_id="case_000012",
        pid=123,
        started_at=started_at,
        command="chimera ...",
        log_file=Path("run.log"),
        field_h5=Path("fields.h5"),
        probe_h5=Path("probes.h5"),
        final_time_target=6.0,
        status="running",
        elapsed_wall_time_s=600.0,
        last_heartbeat_at="2026-06-23T21:32:13Z",
        run_log_size_bytes=1024,
        last_log_line=" 10%:  t =  0.600  , avg(|divB|) =  1.0000E-03",
        inferred_latest_time=0.6,
        inferred_n_field_snapshots=0,
        inferred_n_probe_samples=0,
        field_h5_size_bytes=0,
        probe_h5_size_bytes=0,
        last_progress_at=started_at,
    )
    signature, last_progress_at, changed = cme_surrogate.advance_progress_state(None, started_at, base, started_at)
    assert changed is True

    unchanged = dict(base)
    unchanged["last_heartbeat_at"] = "2026-06-23T21:47:14Z"
    signature_2, last_progress_at_2, changed_2 = cme_surrogate.advance_progress_state(
        signature,
        last_progress_at,
        unchanged,
        unchanged["last_heartbeat_at"],
    )
    assert signature_2 == signature
    assert changed_2 is False
    assert last_progress_at_2 == started_at

    stalled = dict(unchanged)
    stalled["last_progress_at"] = started_at
    progress_state = cme_surrogate._heartbeat_progress_state(  # type: ignore[attr-defined]
        stalled,
        stall_timeout_s=900.0,
        now=pd.Timestamp("2026-06-23T21:47:14Z").to_pydatetime(),
    )
    assert progress_state == "stalled"


def test_progress_signature_updates_when_hdf5_size_changes():
    base = {
        "run_log_size_bytes": 1024,
        "field_h5_size_bytes": 0,
        "probe_h5_size_bytes": 0,
        "inferred_latest_time": 0.6,
        "inferred_n_field_snapshots": 0,
        "inferred_n_probe_samples": 0,
    }
    signature, last_progress_at, changed = cme_surrogate.advance_progress_state(None, "2026-06-23T21:22:13Z", base, "2026-06-23T21:22:13Z")
    assert changed is True

    updated = dict(base)
    updated["field_h5_size_bytes"] = 2048
    signature_2, last_progress_at_2, changed_2 = cme_surrogate.advance_progress_state(
        signature,
        last_progress_at,
        updated,
        "2026-06-23T21:25:00Z",
    )
    assert changed_2 is True
    assert signature_2 != signature
    assert last_progress_at_2 == "2026-06-23T21:25:00Z"


def test_progress_signature_updates_when_latest_time_changes():
    base = {
        "run_log_size_bytes": 1024,
        "field_h5_size_bytes": 0,
        "probe_h5_size_bytes": 0,
        "inferred_latest_time": 0.6,
        "inferred_n_field_snapshots": 0,
        "inferred_n_probe_samples": 0,
    }
    signature, last_progress_at, changed = cme_surrogate.advance_progress_state(None, "2026-06-23T21:22:13Z", base, "2026-06-23T21:22:13Z")
    assert changed is True

    updated = dict(base)
    updated["inferred_latest_time"] = 1.2
    signature_2, last_progress_at_2, changed_2 = cme_surrogate.advance_progress_state(
        signature,
        last_progress_at,
        updated,
        "2026-06-23T21:23:00Z",
    )
    assert changed_2 is True
    assert signature_2 != signature
    assert last_progress_at_2 == "2026-06-23T21:23:00Z"


def test_infer_partial_hdf5_progress_reads_sizes_and_latest_time(tmp_path):
    field_h5 = tmp_path / "fields.h5"
    probe_h5 = tmp_path / "probes.h5"
    _write_fake_field_h5(field_h5)
    _write_fake_probe_h5(probe_h5, offset=0.0)

    summary = cme_surrogate.infer_partial_hdf5_progress(field_h5, probe_h5)
    assert summary["field_h5_size_bytes"] > 0
    assert summary["probe_h5_size_bytes"] > 0
    assert summary["inferred_n_field_snapshots"] == 3
    assert summary["inferred_n_probe_samples"] == 3
    assert summary["inferred_latest_time"] == pytest.approx(10.0)


def test_update_run_index_record_persists_stalled_status(tmp_path):
    row = _manifest_row()
    experiment_dir = tmp_path / "experiment"
    initial = pd.DataFrame([cme_surrogate.build_pending_record(row, experiment_dir)], columns=cme_surrogate.RUN_INDEX_COLUMNS)
    cme_surrogate.write_dataframe_atomic(initial, experiment_dir / "run_index.csv")

    record = cme_surrogate.build_pending_record(row, experiment_dir)
    record.update(
        {
            "status": "stalled",
            "started_at": "2026-06-23T21:22:13Z",
            "finished_at": "2026-06-23T21:42:13Z",
            "wall_time_s": 1200.0,
            "failure_reason": "no_progress_for:900s",
        }
    )
    cme_surrogate.update_run_index_record(experiment_dir, record)

    run_index = pd.read_csv(experiment_dir / "run_index.csv")
    stalled_row = run_index.loc[run_index["case_id"] == row["case_id"]].iloc[0]
    assert stalled_row["status"] == "stalled"
    assert stalled_row["failure_reason"] == "no_progress_for:900s"


def test_inspect_running_command_outputs_heartbeat_summary(tmp_path):
    row = _manifest_row()
    manifest = pd.DataFrame([row])
    manifest_path = tmp_path / "manifest.csv"
    manifest.to_csv(manifest_path, index=False)

    experiment_dir = tmp_path / "experiment"
    record = cme_surrogate.build_pending_record(row, experiment_dir)
    now = pd.Timestamp.now(tz="UTC")
    started_at = (now - pd.Timedelta(seconds=620)).isoformat().replace("+00:00", "Z")
    last_heartbeat_at = (now - pd.Timedelta(seconds=30)).isoformat().replace("+00:00", "Z")
    record.update({"status": "running", "started_at": started_at})
    cme_surrogate.write_dataframe_atomic(pd.DataFrame([record], columns=cme_surrogate.RUN_INDEX_COLUMNS), experiment_dir / "run_index.csv")

    paths = cme_surrogate.case_run_paths(experiment_dir, row["case_id"])
    paths["run_dir"].mkdir(parents=True, exist_ok=True)
    heartbeat = cme_surrogate.build_heartbeat_payload(
        case_id=row["case_id"],
        pid=4321,
        started_at=started_at,
        command="chimera ...",
        log_file=paths["log_file"],
        field_h5=paths["field_h5"],
        probe_h5=paths["probe_h5"],
        final_time_target=6.0,
        status="running",
        elapsed_wall_time_s=620.0,
        last_heartbeat_at=last_heartbeat_at,
        run_log_size_bytes=1200,
        last_log_line=" 20%:  t =  1.200  , avg(|divB|) =  2.0000E-03",
        inferred_latest_time=1.2,
        inferred_n_field_snapshots=0,
        inferred_n_probe_samples=0,
        field_h5_size_bytes=0,
        probe_h5_size_bytes=0,
        last_progress_at=last_heartbeat_at,
    )
    cme_surrogate.write_heartbeat_file(paths["heartbeat_file"], heartbeat)

    result = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "run_cme_surrogate_ensemble.py"),
            "--manifest",
            str(manifest_path),
            "--experiment",
            str(experiment_dir),
            "--inspect-running",
            "--stall-timeout",
            "900",
        ],
        cwd=str(REPO_ROOT),
        check=True,
        capture_output=True,
        text=True,
    )

    assert row["case_id"] in result.stdout
    assert "pid=4321" in result.stdout
    assert "progress=active" in result.stdout
    assert "latest_t=1.20/6.00" in result.stdout


def test_generate_case_visualizations_writes_expected_artifacts(tmp_path):
    run_dir = tmp_path / "run"
    field_h5 = run_dir / "fields.h5"
    probe_h5 = run_dir / "probes.h5"
    _write_fake_field_h5(field_h5)
    _write_fake_probe_h5(probe_h5, offset=0.0)

    manifest = cme_surrogate.generate_case_visualizations(
        {
            "field_h5": str(field_h5),
            "probe_h5": str(probe_h5),
            "central_probe_arrival_time": 3.0,
        }
    )
    assert Path(manifest["plot_manifest"]).exists()
    for path in manifest["plot_files"].values():
        artifact = Path(path)
        assert artifact.exists()
        assert artifact.stat().st_size > 0


def test_field_quiver_helper_draws_vectors():
    plt = cme_surrogate._import_pyplot()  # type: ignore[attr-defined]
    bx = np.ones((8, 8), dtype=np.float64)
    by = np.linspace(-0.2, 0.2, 64, dtype=np.float64).reshape(8, 8)
    extent = (-3.0, 3.0, -3.0, 3.0)
    stride = cme_surrogate._field_vector_stride(bx.shape, approx_vectors=4)  # type: ignore[attr-defined]
    scale, _ = cme_surrogate._field_quiver_scale(  # type: ignore[attr-defined]
        [{"Bx": bx, "By": by}],
        extent,
        stride,
        "direction",
    )

    fig, axis = plt.subplots(figsize=(6, 4))
    quiver = cme_surrogate._draw_field_quiver(  # type: ignore[attr-defined]
        axis,
        extent,
        bx,
        by,
        stride,
        scale,
        mode="direction",
    )

    assert quiver is not None
    assert len(axis.collections) >= 1
    plt.close(fig)


def test_probe_channel_plot_uses_individual_sensor_lines():
    plt = cme_surrogate._import_pyplot()  # type: ignore[attr-defined]
    sensor_x, sensor_y = cme_surrogate.sensor_layout(0.30)
    center_i, center_j = cme_surrogate._central_probe_indices(sensor_x, sensor_y)  # type: ignore[attr-defined]
    time_axis = np.array([0.0, 3.0, 6.0], dtype=np.float64)
    yy, xx = np.indices((5, 5), dtype=np.float64)
    values = np.stack(
        [
            1.0 + 0.02 * (xx + yy),
            1.2 + 0.03 * (xx + yy),
            0.9 + 0.01 * (xx + yy),
        ]
    )

    fig, axis = plt.subplots(figsize=(6, 4))
    cme_surrogate._plot_probe_channel_traces(  # type: ignore[attr-defined]
        axis,
        time_axis,
        values,
        sensor_x,
        sensor_y,
        center_i,
        center_j,
        arrival_time=3.0,
    )

    assert len(axis.collections) == 0
    assert len(axis.lines) == 26
    labels = [line.get_label() for line in axis.lines]
    assert labels.count("center sensor") == 1
    assert labels.count("arrival") == 1
    assert sum(line.get_linewidth() > 2.0 for line in axis.lines) == 1
    plt.close(fig)


def test_validate_run_backfills_missing_plot_artifacts(tmp_path):
    config = _config_with_resolution()
    manifest, _ = cme_surrogate.build_manifest_tables(config)
    row = manifest.iloc[0].to_dict()

    experiment_dir = tmp_path / "experiment"
    record = cme_surrogate.build_pending_record(row, experiment_dir)
    field_h5 = Path(record["field_h5"])
    probe_h5 = Path(record["probe_h5"])
    _write_fake_field_h5(field_h5, final_time=float(row["t_final"]))
    _write_fake_probe_h5(probe_h5, offset=0.0, final_time=float(row["t_final"]))
    _write_parameters(experiment_dir, row)
    cme_surrogate.write_text_atomic(Path(record["log_file"]), _completion_log_line(float(row["t_final"])))
    cme_surrogate.write_json_atomic(
        Path(record["status_file"]),
        {
            **record,
            "status": "completed",
            "started_at": cme_surrogate.utc_now_iso(),
            "finished_at": cme_surrogate.utc_now_iso(),
            "exit_code": 0,
        },
    )

    validated = cme_surrogate.validate_run(row, experiment_dir, stale_after_hours=6.0)
    assert validated["status"] == "completed"
    assert (field_h5.parent / "plot_manifest.json").exists()
    assert (field_h5.parent / "field_evolution.png").exists()
    assert (field_h5.parent / "field_evolution_magnetic_vectors.png").exists()
    assert (field_h5.parent / "probe_signals.png").exists()
    assert (field_h5.parent / "probe_peak_maps.png").exists()

    status_payload = json.loads(Path(record["status_file"]).read_text())
    assert Path(status_payload["plot_manifest"]).exists()


def test_validate_run_allows_intentionally_deleted_field_h5(tmp_path):
    config = _config_with_resolution()
    manifest, _ = cme_surrogate.build_manifest_tables(config)
    row = manifest.iloc[0].to_dict()

    experiment_dir = tmp_path / "experiment"
    record = cme_surrogate.build_pending_record(row, experiment_dir)
    field_h5 = Path(record["field_h5"])
    probe_h5 = Path(record["probe_h5"])
    _write_fake_field_h5(field_h5, final_time=float(row["t_final"]))
    _write_fake_probe_h5(probe_h5, offset=0.0, final_time=float(row["t_final"]))
    _write_parameters(experiment_dir, row)
    cme_surrogate.write_text_atomic(Path(record["log_file"]), _completion_log_line(float(row["t_final"])))

    completed = cme_surrogate.validate_run(row, experiment_dir, stale_after_hours=6.0)
    completed["field_h5_retained"] = False
    completed["field_h5_deleted_after_postprocess"] = True
    completed["field_h5_deleted_at"] = cme_surrogate.utc_now_iso()
    completed["field_h5_size_bytes_before_deletion"] = field_h5.stat().st_size
    cme_surrogate.persist_status_record(Path(record["status_file"]), completed, experiment_dir)
    field_h5.unlink()

    validated = cme_surrogate.validate_run(row, experiment_dir, stale_after_hours=6.0)
    assert validated["status"] == "completed"
    assert validated["failure_reason"] == completed["failure_reason"]
    assert validated["n_field_snapshots"] == completed["n_field_snapshots"]
    assert validated["final_time_reached"] == completed["final_time_reached"]


def test_execute_case_worker_can_delete_field_h5_after_postprocess(tmp_path):
    row = _manifest_row()
    experiment_dir = tmp_path / "experiment"
    _write_parameters(experiment_dir, row)
    run_dir = cme_surrogate.case_run_paths(experiment_dir, row["case_id"])["run_dir"]
    run_dir.mkdir(parents=True, exist_ok=True)
    field_h5 = run_dir / "fields.h5"
    probe_h5 = run_dir / "probes.h5"
    _write_fake_field_h5(field_h5, final_time=float(row["t_final"]))
    _write_fake_probe_h5(probe_h5, offset=0.0, final_time=float(row["t_final"]))

    original_validate_run = cme_surrogate.validate_run

    def fake_validate_run(manifest_row, experiment_dir_in, stale_after_hours, overrides=None):
        result = original_validate_run(manifest_row, experiment_dir_in, stale_after_hours, overrides=overrides)
        result["status"] = "completed"
        result["quality_pass"] = True
        result["failure_reason"] = ""
        return result

    original_build = cme_surrogate.build_chimera_command
    original_generate = cme_surrogate.generate_case_visualizations

    try:
        cme_surrogate.build_chimera_command = lambda repo_path, manifest_row, run_dir_in: [sys.executable, "-c", f"print({_completion_log_line(float(row['t_final']))!r}, end='')"]  # type: ignore[assignment]
        cme_surrogate.validate_run = fake_validate_run  # type: ignore[assignment]
        cme_surrogate.generate_case_visualizations = lambda run_record: {"plot_manifest": str(run_dir / "plot_manifest.json"), "plot_files": {"field_evolution": str(run_dir / "field_evolution.png"), "field_evolution_magnetic_vectors": str(run_dir / "field_evolution_magnetic_vectors.png"), "probe_signals": str(run_dir / "probe_signals.png"), "probe_peak_maps": str(run_dir / "probe_peak_maps.png")}}  # type: ignore[assignment]

        for name in ["plot_manifest.json", "field_evolution.png", "field_evolution_magnetic_vectors.png", "probe_signals.png", "probe_peak_maps.png"]:
            (run_dir / name).write_text("artifact\n")

        result = cme_surrogate.execute_case_worker(
            REPO_ROOT,
            experiment_dir,
            row,
            stale_after_hours=6.0,
            monitor_options={
                "heartbeat_interval_s": 0.1,
                "hdf5_check_interval_s": 0.1,
                "stall_timeout_s": 5.0,
                "delete_field_h5_after_postprocess": True,
            },
        )
    finally:
        cme_surrogate.build_chimera_command = original_build  # type: ignore[assignment]
        cme_surrogate.validate_run = original_validate_run  # type: ignore[assignment]
        cme_surrogate.generate_case_visualizations = original_generate  # type: ignore[assignment]

    status_payload = json.loads((run_dir / "status.json").read_text())
    assert result["status"] == "completed"
    assert not field_h5.exists()
    assert status_payload["field_h5_deleted_after_postprocess"] is True
    assert status_payload["field_h5_retained"] is False


def test_execute_case_worker_retains_field_h5_by_default(tmp_path):
    row = _manifest_row()
    experiment_dir = tmp_path / "experiment"
    _write_parameters(experiment_dir, row)
    run_dir = cme_surrogate.case_run_paths(experiment_dir, row["case_id"])["run_dir"]
    run_dir.mkdir(parents=True, exist_ok=True)
    field_h5 = run_dir / "fields.h5"
    probe_h5 = run_dir / "probes.h5"
    _write_fake_field_h5(field_h5, final_time=float(row["t_final"]))
    _write_fake_probe_h5(probe_h5, offset=0.0, final_time=float(row["t_final"]))

    original_validate_run = cme_surrogate.validate_run

    def fake_validate_run(manifest_row, experiment_dir_in, stale_after_hours, overrides=None):
        result = original_validate_run(manifest_row, experiment_dir_in, stale_after_hours, overrides=overrides)
        result["status"] = "completed"
        result["quality_pass"] = True
        result["failure_reason"] = ""
        return result

    original_build = cme_surrogate.build_chimera_command
    original_generate = cme_surrogate.generate_case_visualizations

    try:
        cme_surrogate.build_chimera_command = lambda repo_path, manifest_row, run_dir_in: [sys.executable, "-c", f"print({_completion_log_line(float(row['t_final']))!r}, end='')"]  # type: ignore[assignment]
        cme_surrogate.validate_run = fake_validate_run  # type: ignore[assignment]
        cme_surrogate.generate_case_visualizations = lambda run_record: {"plot_manifest": str(run_dir / "plot_manifest.json"), "plot_files": {"field_evolution": str(run_dir / "field_evolution.png"), "field_evolution_magnetic_vectors": str(run_dir / "field_evolution_magnetic_vectors.png"), "probe_signals": str(run_dir / "probe_signals.png"), "probe_peak_maps": str(run_dir / "probe_peak_maps.png")}}  # type: ignore[assignment]

        for name in ["plot_manifest.json", "field_evolution.png", "field_evolution_magnetic_vectors.png", "probe_signals.png", "probe_peak_maps.png"]:
            (run_dir / name).write_text("artifact\n")

        result = cme_surrogate.execute_case_worker(
            REPO_ROOT,
            experiment_dir,
            row,
            stale_after_hours=6.0,
            monitor_options={
                "heartbeat_interval_s": 0.1,
                "hdf5_check_interval_s": 0.1,
                "stall_timeout_s": 5.0,
            },
        )
    finally:
        cme_surrogate.build_chimera_command = original_build  # type: ignore[assignment]
        cme_surrogate.validate_run = original_validate_run  # type: ignore[assignment]
        cme_surrogate.generate_case_visualizations = original_generate  # type: ignore[assignment]

    status_payload = json.loads((run_dir / "status.json").read_text())
    assert result["status"] == "completed"
    assert field_h5.exists()
    assert status_payload["field_h5_deleted_after_postprocess"] is False
    assert status_payload["field_h5_retained"] is True


def test_consolidation_creates_single_dataset_h5(tmp_path):
    config = _config_with_resolution(nt=8)
    manifest, derived = cme_surrogate.build_manifest_tables(config)
    manifest = manifest.iloc[[0, 1, 2]].copy().reset_index(drop=True)
    derived = derived[derived["case_id"].isin(manifest["case_id"])].copy().reset_index(drop=True)

    manifest_path = tmp_path / "experiments" / cme_surrogate.EXPERIMENT_NAME / "manifest.csv"
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    cme_surrogate.write_dataframe_atomic(manifest, manifest_path)
    cme_surrogate.write_dataframe_atomic(derived, manifest_path.with_name("derived_parameters.csv"))

    experiment_dir = tmp_path / "outputs" / cme_surrogate.EXPERIMENT_NAME
    experiment_dir.mkdir(parents=True, exist_ok=True)

    run_records = []
    for index, row in enumerate(manifest.to_dict(orient="records")):
        record = cme_surrogate.build_pending_record(row, experiment_dir)
        _write_parameters(experiment_dir, row)
        record["solver_sha256"] = TEST_SOLVER
        _write_fake_probe_h5(Path(record["probe_h5"]), offset=float(index) * 0.1)
        record.update(
            {
                "status": "completed",
                "quality_pass": True,
                "central_probe_detects_tracer": True,
                "failure_reason": "",
            }
        )
        run_records.append(record)
    cme_surrogate.write_dataframe_atomic(pd.DataFrame(run_records, columns=cme_surrogate.RUN_INDEX_COLUMNS), experiment_dir / "run_index.csv")

    command = [
        sys.executable, str(REPO_ROOT / "scripts" / "consolidate_cme_surrogate_dataset.py"),
        "--experiment", str(experiment_dir), "--manifest", str(manifest_path),
    ]
    subprocess.run(command, cwd=REPO_ROOT, check=True)

    dataset_path = experiment_dir / "dataset" / "dataset.h5"
    assert dataset_path.exists(), f"Missing consolidated dataset: {dataset_path}"
    with h5py.File(dataset_path, "r") as handle:
        assert handle.attrs["solver_sha256"] == TEST_SOLVER
        assert handle["signals"].shape == (3, 8, 5, 5, 7)
        channel_names = [name.decode("utf-8") if isinstance(name, bytes) else str(name) for name in handle["channel_names"][()]]
        assert channel_names == cme_surrogate.DATASET_SIGNAL_ORDER

    original = dataset_path.read_bytes()
    mismatched = Path(run_records[1]["parameters_file"])
    payload = json.loads(mismatched.read_text())
    payload["solver_sha256"] = "0" * 64
    cme_surrogate.write_json_atomic(mismatched, payload)
    rejected = subprocess.run([*command, "--include-flagged"], cwd=REPO_ROOT, capture_output=True, text=True)
    assert rejected.returncode != 0
    assert "solver_sha256_mismatch" in rejected.stderr
    assert dataset_path.read_bytes() == original
