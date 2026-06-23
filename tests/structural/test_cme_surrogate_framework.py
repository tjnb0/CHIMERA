import json
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from scripts import cme_surrogate


REPO_ROOT = Path(__file__).resolve().parents[2]


def _config_with_resolution(resolution=192, nt=768):
    config = cme_surrogate._deep_merge(cme_surrogate.DEFAULT_DESIGN_CONFIG, {})  # type: ignore[attr-defined]
    config["production_resolution"] = resolution
    config["fixed"]["Nt"] = nt
    return config


def _write_fake_probe_h5(path: Path, offset: float) -> None:
    sensor_x, sensor_y = cme_surrogate.sensor_layout(0.30)
    time_axis = np.array([0.0, 3.0, 6.0], dtype=np.float64)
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


def _write_fake_field_h5(path: Path) -> None:
    time_axis = np.array([0.0, 3.0, 6.0], dtype=np.float64)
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


def test_manifest_generation_is_deterministic_and_single_cohort():
    config = _config_with_resolution()
    manifest_a, derived_a = cme_surrogate.build_manifest_tables(config)
    manifest_b, derived_b = cme_surrogate.build_manifest_tables(config)

    pd.testing.assert_frame_equal(manifest_a, manifest_b)
    pd.testing.assert_frame_equal(derived_a, derived_b)

    assert len(manifest_a) == 1024
    assert manifest_a["split"].nunique() == 1
    assert manifest_a["split"].iloc[0] == cme_surrogate.COHORT_LABEL
    assert manifest_a["chi"].between(6.0, 24.0).all()
    assert manifest_a["beta_w"].between(0.5, 8.0).all()
    assert np.allclose(manifest_a["U_cme"], manifest_a["U_sw"] + manifest_a["DeltaU"])
    assert derived_a["cells_per_radius"].nunique() == 1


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
    cme_surrogate.write_json_atomic(running_paths["parameters_file"], cme_surrogate.build_parameter_payload(running_row))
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
    assert running["completion_fraction"] == 0.5
    assert running["max_avg_abs_divB"] == 1.25e-03

    incomplete_row = dict(row)
    incomplete_row["case_id"] = "case_incomplete"
    incomplete_row["parameter_hash"] = cme_surrogate.parameter_hash(incomplete_row)
    incomplete_paths = cme_surrogate.case_run_paths(experiment_dir, incomplete_row["case_id"])
    incomplete_paths["run_dir"].mkdir(parents=True, exist_ok=True)
    cme_surrogate.write_json_atomic(incomplete_paths["parameters_file"], cme_surrogate.build_parameter_payload(incomplete_row))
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
    cme_surrogate.write_json_atomic(failed_paths["parameters_file"], cme_surrogate.build_parameter_payload(failed_row))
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
            {"case_id": "d", "split": cme_surrogate.COHORT_LABEL, "status": "incomplete"},
            {"case_id": "e", "split": cme_surrogate.COHORT_LABEL, "status": "corrupted"},
            {"case_id": "f", "split": cme_surrogate.COHORT_LABEL, "status": "stale"},
        ]
    )

    resume = cme_surrogate.select_cases_for_execution(run_index, resume=True)
    assert set(resume["case_id"]) == {"a", "c", "d", "e"}

    restart_failed = cme_surrogate.select_cases_for_execution(run_index, restart_failed=True)
    assert set(restart_failed["case_id"]) == {"c"}

    restart_incomplete = cme_surrogate.select_cases_for_execution(run_index, restart_incomplete=True)
    assert set(restart_incomplete["case_id"]) == {"d"}

    restart_stale = cme_surrogate.select_cases_for_execution(run_index, restart_stale=True)
    assert set(restart_stale["case_id"]) == {"f"}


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
    _write_fake_field_h5(field_h5)
    _write_fake_probe_h5(probe_h5, offset=0.0)
    cme_surrogate.write_json_atomic(Path(record["parameters_file"]), cme_surrogate.build_parameter_payload(row))
    cme_surrogate.write_text_atomic(Path(record["log_file"]), " 100%:  t =  6.000  , avg(|divB|) =  2.5000E-03\n")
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
    assert (field_h5.parent / "probe_signals.png").exists()
    assert (field_h5.parent / "probe_peak_maps.png").exists()

    status_payload = json.loads(Path(record["status_file"]).read_text())
    assert Path(status_payload["plot_manifest"]).exists()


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

    subprocess.run(
        [
            str(REPO_ROOT / ".venv" / "bin" / "python"),
            str(REPO_ROOT / "scripts" / "consolidate_cme_surrogate_dataset.py"),
            "--experiment",
            str(experiment_dir),
            "--manifest",
            str(manifest_path),
        ],
        cwd=str(REPO_ROOT),
        check=True,
    )

    dataset_path = experiment_dir / "dataset" / "dataset.h5"
    assert dataset_path.exists(), f"Missing consolidated dataset: {dataset_path}"
    with h5py.File(dataset_path, "r") as handle:
        assert handle["signals"].shape == (3, 8, 5, 5, 7)
        channel_names = [name.decode("utf-8") if isinstance(name, bytes) else str(name) for name in handle["channel_names"][()]]
        assert channel_names == cme_surrogate.DATASET_SIGNAL_ORDER
