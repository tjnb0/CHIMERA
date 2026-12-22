#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import h5py
import numpy as np
import pandas as pd

from scripts import cme_surrogate


def write_string_array(handle: h5py.File, name: str, values: list[str]) -> None:
    dtype = h5py.string_dtype(encoding="utf-8")
    handle.create_dataset(name, data=np.asarray(values, dtype=object), dtype=dtype)


def compact_summary(summary: dict[str, object]) -> dict[str, object]:
    dataset = summary.get("dataset", {})
    excluded_cases = summary.get("excluded_cases", [])
    return {
        "generated_at": summary.get("generated_at"),
        "channel_names": summary.get("channel_names"),
        "input_parameter_names": summary.get("input_parameter_names"),
        "derived_parameter_names": summary.get("derived_parameter_names"),
        "time_grid_size": len(summary.get("time_grid", [])),
        "dataset": {
            "solver_sha256": dataset.get("solver_sha256"),
            "n_cases": dataset.get("n_cases", 0),
            "path": dataset.get("path", ""),
            "quality_filtered": dataset.get("quality_filtered", True),
            "cohort_label": dataset.get("cohort_label", cme_surrogate.COHORT_LABEL),
        },
        "signal_min": summary.get("signal_min", {}),
        "signal_max": summary.get("signal_max", {}),
        "excluded_case_count": len(excluded_cases),
        "excluded_case_examples": excluded_cases[:5],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Consolidate raw CME-surrogate probe files into one ML-ready HDF5 dataset")
    parser.add_argument("--experiment", default=str(cme_surrogate.default_experiment_dir()), help="Experiment output directory")
    parser.add_argument("--manifest", required=True, help="Path to experiments/cme_surrogate_v1/manifest.csv")
    parser.add_argument("--include-flagged", action="store_true", help="Include completed cases that failed quality checks")
    args = parser.parse_args()

    experiment_dir = Path(args.experiment)
    dataset_dir = experiment_dir / "dataset"

    manifest_df = cme_surrogate.load_manifest(args.manifest)
    derived_df = pd.read_csv(Path(args.manifest).with_name("derived_parameters.csv"))
    run_index = cme_surrogate.load_run_index(experiment_dir / "run_index.csv")
    try:
        solver = cme_surrogate.check_experiment_identity(manifest_df, experiment_dir, run_index)
    except ValueError as exc:
        parser.error(str(exc))
    if not solver or run_index.empty:
        parser.error("No versioned runs found for consolidation.")
    if len(manifest_df[["t_final", "Nt", "R0", "x_sensor_center", "y_sensor_center"]].drop_duplicates()) != 1:
        parser.error("Consolidation requires a common time grid and sensor layout.")
    merged = manifest_df.merge(run_index, on=["case_id", "parameter_hash"], how="left", suffixes=("", "_run"))
    if "split_run" in merged.columns:
        merged["split"] = merged["split"].fillna(merged["split_run"])
        merged = merged.drop(columns=["split_run"])
    merged = merged.merge(derived_df, on="case_id", how="left", suffixes=("", "_derived"))

    if args.include_flagged:
        eligible = merged[merged["status"] == "completed"].copy()
    else:
        eligible = merged[(merged["status"] == "completed") & (merged["quality_pass"] == True)].copy()  # noqa: E712

    target_time = np.linspace(0.0, float(manifest_df["t_final"].iloc[0]), int(manifest_df["Nt"].iloc[0]), dtype=np.float64)
    derived_numeric_columns = [
        column
        for column in derived_df.columns
        if column not in {"case_id", "probe_x_coordinates", "probe_y_coordinates"}
    ]
    excluded_cases = []
    summary: dict[str, object] = {
        "generated_at": cme_surrogate.utc_now_iso(),
        "channel_names": cme_surrogate.DATASET_SIGNAL_ORDER,
        "input_parameter_names": cme_surrogate.INPUT_PARAMETER_COLUMNS,
        "derived_parameter_names": derived_numeric_columns,
        "time_grid": target_time.tolist(),
        "excluded_cases": excluded_cases,
        "dataset": {},
        "signal_min": {},
        "signal_max": {},
    }

    dataset_rows = eligible.copy()
    signals = np.empty((len(dataset_rows), target_time.size, 5, 5, len(cme_surrogate.DATASET_SIGNAL_ORDER)), dtype=np.float32)
    inputs = dataset_rows[cme_surrogate.INPUT_PARAMETER_COLUMNS].to_numpy(dtype=np.float32, copy=True)
    derived = dataset_rows[derived_numeric_columns].to_numpy(dtype=np.float32, copy=True)
    case_ids = dataset_rows["case_id"].astype(str).tolist()
    quality_pass = dataset_rows["quality_pass"].fillna(False).to_numpy(dtype=np.uint8, copy=True)
    detects = dataset_rows["central_probe_detects_tracer"].fillna(False).to_numpy(dtype=np.uint8, copy=True)
    failure_reason = dataset_rows["failure_reason"].fillna("").astype(str).tolist()
    sensor_x = None
    sensor_y = None

    for row_index, row in enumerate(dataset_rows.to_dict(orient="records")):
        row["probe_h5"] = cme_surrogate.case_run_paths(experiment_dir, row["case_id"])["probe_h5"]
        probe = cme_surrogate.load_completed_case_signals(row)
        signals[row_index] = cme_surrogate.resample_probe_signals(probe["time"], probe["signals"], target_time).astype(np.float32)
        sensor_x = probe["sensor_x"]
        sensor_y = probe["sensor_y"]

    if sensor_x is None:
        first = manifest_df.iloc[0]
        sensor_x, sensor_y = cme_surrogate.sensor_layout(first["R0"], first["x_sensor_center"], first["y_sensor_center"])

    dataset_dir.mkdir(parents=True, exist_ok=True)
    output_path = dataset_dir / "dataset.h5"
    for legacy_path in (dataset_dir / "train.h5", dataset_dir / "validation.h5", dataset_dir / "test.h5"):
        if legacy_path.exists():
            legacy_path.unlink()
    with h5py.File(output_path, "w") as handle:
        handle.attrs["solver_sha256"] = solver
        handle.create_dataset("inputs", data=inputs, dtype=np.float32)
        handle.create_dataset("derived_parameters", data=derived, dtype=np.float32)
        handle.create_dataset("signals", data=signals, dtype=np.float32)
        handle.create_dataset("time", data=target_time, dtype=np.float64)
        handle.create_dataset("sensor_x", data=sensor_x, dtype=np.float64)
        handle.create_dataset("sensor_y", data=sensor_y, dtype=np.float64)
        write_string_array(handle, "case_id", case_ids)
        write_string_array(handle, "channel_names", list(cme_surrogate.DATASET_SIGNAL_ORDER))
        write_string_array(handle, "parameter_names", list(cme_surrogate.INPUT_PARAMETER_COLUMNS))
        write_string_array(handle, "derived_parameter_names", derived_numeric_columns)
        q_group = handle.create_group("quality_flags")
        q_group.create_dataset("quality_pass", data=quality_pass, dtype=np.uint8)
        q_group.create_dataset("central_probe_detects_tracer", data=detects, dtype=np.uint8)
        write_string_array(q_group, "failure_reason", failure_reason)

    summary["dataset"] = {
        "solver_sha256": solver,
        "n_cases": int(len(dataset_rows)),
        "path": str(output_path),
        "quality_filtered": not args.include_flagged,
        "cohort_label": str(manifest_df["split"].iloc[0]) if "split" in manifest_df.columns and not manifest_df.empty else cme_surrogate.COHORT_LABEL,
    }

    if len(dataset_rows):
        channel_min = signals.min(axis=(0, 1, 2, 3))
        channel_max = signals.max(axis=(0, 1, 2, 3))
        for channel_name, min_value, max_value in zip(cme_surrogate.DATASET_SIGNAL_ORDER, channel_min, channel_max, strict=True):
            summary["signal_min"][channel_name] = float(min_value)
            summary["signal_max"][channel_name] = float(max_value)

    for row in merged.to_dict(orient="records"):
        if row.get("status") != "completed" or (not args.include_flagged and not bool(row.get("quality_pass"))):
            reason = row.get("failure_reason")
            if pd.isna(reason) or not str(reason).strip():
                reason = row.get("status", "excluded")
            excluded_cases.append({"case_id": row["case_id"], "reason": str(reason)})

    cme_surrogate.write_json_atomic(dataset_dir / "dataset_summary.json", summary)
    print(json.dumps(compact_summary(summary), indent=2, default=cme_surrogate.json_default))


if __name__ == "__main__":
    main()
