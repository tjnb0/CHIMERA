from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shlex
import subprocess
import tempfile
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from copy import deepcopy
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping

import h5py
import numpy as np
import pandas as pd
import yaml
from scipy.stats import qmc


EXPERIMENT_NAME = "cme_surrogate_v1"
PROBLEM_TYPE = 6
WIND_CASE = "cme_surrogate_v1"
PROBE_PRESET = "cme_surrogate_v1"
COHORT_LABEL = "all"
DIVB_PATTERN = re.compile(r"avg\(\|divB\|\)\s*=\s*([0-9.E+-]+)")
PROGRESS_TIME_PATTERN = re.compile(r"t\s*=\s*([0-9.E+-]+)\s*,\s*avg\(\|divB\|\)")
DATASET_SIGNAL_ORDER = ["rho", "P", "Vx", "Vy", "Bx", "By", "cme_fraction"]
INPUT_PARAMETER_COLUMNS = ["U_sw", "DeltaU", "chi", "beta_w", "impact_parameter_b"]
MANIFEST_COLUMNS = [
    "case_id",
    "seed",
    "split",
    "wind_case",
    "probe_preset",
    "U_sw",
    "DeltaU",
    "U_cme",
    "chi",
    "beta_w",
    "impact_parameter_b",
    "x_cme0",
    "y_cme0",
    "R0",
    "interface_width",
    "x_sensor_center",
    "y_sensor_center",
    "t_final",
    "Nt",
    "production_resolution",
    "parameter_hash",
]
DERIVED_PARAMETER_COLUMNS = [
    "case_id",
    "U_cme",
    "U_rel",
    "Ms_sw",
    "Ms_cme",
    "Ms_rel",
    "MA_sw",
    "MA_cme",
    "MA_rel",
    "Mf_sw",
    "Mf_cme",
    "Mf_rel",
    "Bx_w",
    "magnetic_pressure",
    "ram_pressure_sw",
    "ram_pressure_cme",
    "ram_pressure_rel",
    "t_cc",
    "ballistic_arrival_time",
    "cells_per_radius",
    "final_time",
    "probe_x_coordinates",
    "probe_y_coordinates",
]
RUN_INDEX_COLUMNS = [
    "case_id",
    "split",
    "parameter_hash",
    "status",
    "completion_fraction",
    "started_at",
    "finished_at",
    "wall_time_s",
    "exit_code",
    "run_dir",
    "command_file",
    "log_file",
    "parameters_file",
    "status_file",
    "field_h5",
    "probe_h5",
    "final_time_target",
    "final_time_reached",
    "n_probe_samples",
    "n_field_snapshots",
    "min_rho",
    "min_pressure",
    "min_cme_fraction",
    "max_cme_fraction",
    "tracer_mass_closure_error",
    "max_avg_abs_divB",
    "central_probe_arrival_time",
    "quality_pass",
    "failure_reason",
    "all_required_probe_channels",
    "central_probe_detects_tracer",
    "peak_central_density",
    "peak_central_pressure",
    "peak_central_dynamic_pressure",
    "peak_central_bmag",
    "central_tracer_fluence",
]

DEFAULT_DESIGN_CONFIG: dict[str, Any] = {
    "experiment_name": EXPERIMENT_NAME,
    "problem_type": PROBLEM_TYPE,
    "wind_case": WIND_CASE,
    "probe_preset": PROBE_PRESET,
    "production_cases": 1024,
    "sampling": {
        "method": "scrambled_sobol",
        "seed": 20260622,
    },
    "cohort_label": COHORT_LABEL,
    "fixed": {
        "gamma": 5.0 / 3.0,
        "rho_w": 1.0,
        "p_w": 1.0,
        "R0": 0.30,
        "interface_width": 0.06,
        "x_cme0": -2.0,
        "x_sensor_center": 2.0,
        "y_sensor_center": 0.0,
        "t_final": 6.0,
        "Nt": 768,
    },
    "parameter_ranges": {
        "U_sw": [0.4, 0.8],
        "DeltaU": [0.6, 1.2],
        "chi": [6.0, 24.0],
        "beta_w": [0.5, 8.0],
        "impact_parameter_b": [-0.5, 0.5],
    },
    "pilot": {
        "resolutions": [160, 192, 256],
        "cases": [
            {"case_label": "nominal_baseline", "U_sw": 0.6, "DeltaU": 0.9, "chi": 12.0, "beta_w": 2.0, "impact_parameter_b": 0.0},
            {"case_label": "slow_low_chi_strong_field", "U_sw": 0.4, "DeltaU": 0.6, "chi": 6.0, "beta_w": 0.5, "impact_parameter_b": 0.0},
            {"case_label": "fast_high_chi_weak_field", "U_sw": 0.8, "DeltaU": 1.2, "chi": 24.0, "beta_w": 8.0, "impact_parameter_b": 0.0},
            {"case_label": "large_impact_parameter", "U_sw": 0.6, "DeltaU": 0.9, "chi": 12.0, "beta_w": 2.0, "impact_parameter_b": 0.5},
        ],
        "comparison_times": [2.0, 3.0, 4.0, 5.0, 6.0],
    },
    "quality_thresholds": {
        "central_probe_threshold": 1.0e-3,
        "tracer_mass_closure_tolerance": 1.0e-6,
        "max_avg_abs_divB": 5.0e-2,
        "arrival_time_relative_tolerance": 0.02,
        "signal_difference_tolerance": 0.05,
        "resample_time_bins_for_arrival": 768,
    },
    "stale_after_hours": 6.0,
    "production_resolution": None,
}


def repo_root() -> Path:
    return Path(__file__).resolve().parents[1]


def default_experiment_dir() -> Path:
    return repo_root() / "outputs" / EXPERIMENT_NAME


def default_experiment_definition_dir() -> Path:
    return repo_root() / "experiments" / EXPERIMENT_NAME


def _deep_merge(base: Mapping[str, Any], override: Mapping[str, Any]) -> dict[str, Any]:
    merged = deepcopy(dict(base))
    for key, value in override.items():
        if isinstance(value, Mapping) and isinstance(merged.get(key), Mapping):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = deepcopy(value)
    return merged


def load_design_config(path: Path | str) -> dict[str, Any]:
    path = Path(path)
    config = deepcopy(DEFAULT_DESIGN_CONFIG)
    if path.exists():
        payload = yaml.safe_load(path.read_text())
        if payload:
            config = _deep_merge(config, payload)
    config.pop("splits", None)
    validate_design_config(config)
    return config


def save_design_config(config: Mapping[str, Any], path: Path | str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    write_text_atomic(path, yaml.safe_dump(dict(config), sort_keys=False))


def validate_design_config(config: Mapping[str, Any]) -> None:
    n_cases = int(config["production_cases"])
    if n_cases <= 0 or 2 ** int(math.log2(n_cases)) != n_cases:
        raise ValueError("production_cases must be a positive power of two for Sobol sampling")
    resolutions = list(config["pilot"]["resolutions"])
    if resolutions != [160, 192, 256]:
        raise ValueError("pilot resolutions must be exactly [160, 192, 256]")


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def json_default(value: Any) -> Any:
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (datetime,)):
        return value.isoformat()
    raise TypeError(f"Object of type {type(value)!r} is not JSON serializable")


def write_text_atomic(path: Path | str, text: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as handle:
        handle.write(text)
        tmp_path = Path(handle.name)
    tmp_path.replace(path)


def write_json_atomic(path: Path | str, payload: Any) -> None:
    write_text_atomic(Path(path), json.dumps(payload, indent=2, default=json_default) + "\n")


def write_dataframe_atomic(df: pd.DataFrame, path: Path | str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False, newline="") as handle:
        df.to_csv(handle, index=False)
        tmp_path = Path(handle.name)
    tmp_path.replace(path)


def _format_float(value: float) -> str:
    return f"{float(value):.12g}"


def sensor_layout(radius: float, x_center: float = 2.0, y_center: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    offsets = np.array([-radius, -0.5 * radius, 0.0, 0.5 * radius, radius], dtype=np.float64)
    sensor_x = np.tile((x_center + offsets)[None, :], (5, 1))
    sensor_y = np.tile((y_center + offsets)[:, None], (1, 5))
    return sensor_x, sensor_y


def _sample_linear(unit: np.ndarray, lo: float, hi: float) -> np.ndarray:
    return lo + unit * (hi - lo)


def _sample_log_uniform(unit: np.ndarray, lo: float, hi: float) -> np.ndarray:
    return np.exp(np.log(lo) + unit * (np.log(hi) - np.log(lo)))


def sobol_unit_samples(n_cases: int, seed: int) -> np.ndarray:
    dimension = len(INPUT_PARAMETER_COLUMNS)
    exponent = int(round(math.log2(n_cases)))
    sampler = qmc.Sobol(d=dimension, scramble=True, seed=seed)
    return sampler.random_base2(exponent)


def parameter_hash(row: Mapping[str, Any]) -> str:
    payload = {
        "wind_case": row["wind_case"],
        "probe_preset": row["probe_preset"],
        "production_resolution": int(row["production_resolution"]),
    }
    for name in INPUT_PARAMETER_COLUMNS:
        payload[name] = _format_float(float(row[name]))
    digest = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()
    return digest


def compute_derived_parameters(frame: pd.DataFrame, config: Mapping[str, Any]) -> pd.DataFrame:
    fixed = config["fixed"]
    gamma = float(fixed["gamma"])
    rho_w = float(fixed["rho_w"])
    p_w = float(fixed["p_w"])
    radius = float(fixed["R0"])
    x_cme0 = float(fixed["x_cme0"])
    x_sensor_center = float(fixed["x_sensor_center"])
    t_final = float(fixed["t_final"])
    resolution = int(frame["production_resolution"].iloc[0])

    u_sw = frame["U_sw"].to_numpy(dtype=np.float64)
    delta_u = frame["DeltaU"].to_numpy(dtype=np.float64)
    chi = frame["chi"].to_numpy(dtype=np.float64)
    beta_w = frame["beta_w"].to_numpy(dtype=np.float64)
    u_cme = frame["U_cme"].to_numpy(dtype=np.float64)

    cs_w = math.sqrt(gamma * p_w / rho_w)
    cs_cme = np.sqrt(gamma * p_w / (chi * rho_w))
    bx_w = np.sqrt(2.0 * p_w / beta_w)
    va_w = bx_w / math.sqrt(rho_w)
    va_cme = bx_w / np.sqrt(chi * rho_w)
    cf_w = np.maximum(cs_w, va_w)
    cf_cme = np.maximum(cs_cme, va_cme)

    sensor_x, sensor_y = sensor_layout(radius, x_center=float(fixed["x_sensor_center"]), y_center=float(fixed["y_sensor_center"]))
    sensor_x_json = json.dumps(sensor_x.tolist())
    sensor_y_json = json.dumps(sensor_y.tolist())
    dx = 6.0 / float(resolution)

    derived = pd.DataFrame(
        {
            "case_id": frame["case_id"],
            "U_cme": u_cme,
            "U_rel": delta_u,
            "Ms_sw": u_sw / cs_w,
            "Ms_cme": u_cme / cs_cme,
            "Ms_rel": delta_u / cs_w,
            "MA_sw": u_sw / va_w,
            "MA_cme": u_cme / va_cme,
            "MA_rel": delta_u / va_w,
            "Mf_sw": u_sw / cf_w,
            "Mf_cme": u_cme / cf_cme,
            "Mf_rel": delta_u / cf_w,
            "Bx_w": bx_w,
            "magnetic_pressure": 0.5 * bx_w * bx_w,
            "ram_pressure_sw": rho_w * u_sw * u_sw,
            "ram_pressure_cme": chi * rho_w * u_cme * u_cme,
            "ram_pressure_rel": rho_w * delta_u * delta_u,
            "t_cc": np.sqrt(chi) * radius / delta_u,
            "ballistic_arrival_time": (x_sensor_center - x_cme0) / u_cme,
            "cells_per_radius": radius / dx,
            "final_time": t_final,
            "probe_x_coordinates": sensor_x_json,
            "probe_y_coordinates": sensor_y_json,
        }
    )
    return derived[DERIVED_PARAMETER_COLUMNS]


def build_manifest_tables(config: Mapping[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame]:
    n_cases = int(config["production_cases"])
    seed = int(config["sampling"]["seed"])
    unit = sobol_unit_samples(n_cases, seed)
    ranges = config["parameter_ranges"]
    fixed = config["fixed"]
    production_resolution = int(config["production_resolution"])
    cohort_label = str(config.get("cohort_label", COHORT_LABEL))

    manifest = pd.DataFrame(
        {
            "case_id": [f"case_{index:06d}" for index in range(n_cases)],
            "seed": np.zeros(n_cases, dtype=np.int64),
            "split": cohort_label,
            "wind_case": config["wind_case"],
            "probe_preset": config["probe_preset"],
            "U_sw": _sample_linear(unit[:, 0], *ranges["U_sw"]),
            "DeltaU": _sample_linear(unit[:, 1], *ranges["DeltaU"]),
            "chi": _sample_log_uniform(unit[:, 2], *ranges["chi"]),
            "beta_w": _sample_log_uniform(unit[:, 3], *ranges["beta_w"]),
            "impact_parameter_b": _sample_linear(unit[:, 4], *ranges["impact_parameter_b"]),
            "x_cme0": float(fixed["x_cme0"]),
            "R0": float(fixed["R0"]),
            "interface_width": float(fixed["interface_width"]),
            "x_sensor_center": float(fixed["x_sensor_center"]),
            "y_sensor_center": float(fixed["y_sensor_center"]),
            "t_final": float(fixed["t_final"]),
            "Nt": int(fixed["Nt"]),
            "production_resolution": production_resolution,
        }
    )
    manifest["U_cme"] = manifest["U_sw"] + manifest["DeltaU"]
    manifest["y_cme0"] = manifest["impact_parameter_b"] * manifest["R0"]
    manifest["parameter_hash"] = [parameter_hash(row) for row in manifest.to_dict(orient="records")]
    manifest = manifest[MANIFEST_COLUMNS]

    derived = compute_derived_parameters(manifest, config)
    return manifest, derived


def build_pilot_cases_table(config: Mapping[str, Any]) -> pd.DataFrame:
    fixed = config["fixed"]
    rows: list[dict[str, Any]] = []
    for case_def in config["pilot"]["cases"]:
        for resolution in config["pilot"]["resolutions"]:
            row = {
                "case_id": f"pilot_{case_def['case_label']}_N{resolution}",
                "case_label": case_def["case_label"],
                "seed": 0,
                "split": "pilot",
                "wind_case": config["wind_case"],
                "probe_preset": config["probe_preset"],
                "U_sw": float(case_def["U_sw"]),
                "DeltaU": float(case_def["DeltaU"]),
                "U_cme": float(case_def["U_sw"] + case_def["DeltaU"]),
                "chi": float(case_def["chi"]),
                "beta_w": float(case_def["beta_w"]),
                "impact_parameter_b": float(case_def["impact_parameter_b"]),
                "x_cme0": float(fixed["x_cme0"]),
                "y_cme0": float(case_def["impact_parameter_b"]) * float(fixed["R0"]),
                "R0": float(fixed["R0"]),
                "interface_width": float(fixed["interface_width"]),
                "x_sensor_center": float(fixed["x_sensor_center"]),
                "y_sensor_center": float(fixed["y_sensor_center"]),
                "t_final": float(fixed["t_final"]),
                "Nt": int(fixed["Nt"]),
                "production_resolution": int(resolution),
            }
            row["parameter_hash"] = parameter_hash(row)
            rows.append(row)
    return pd.DataFrame(rows)


def build_parameter_payload(row: Mapping[str, Any]) -> dict[str, Any]:
    payload = {key: row[key] for key in MANIFEST_COLUMNS if key in row}
    payload["problem_type"] = PROBLEM_TYPE
    return payload


def build_chimera_command(repo_path: Path, row: Mapping[str, Any], run_dir: Path) -> list[str]:
    return [
        str(repo_path / "chimera"),
        str(PROBLEM_TYPE),
        str(int(row["production_resolution"])),
        str(int(row.get("seed", 0))),
        str(run_dir) + os.sep,
        "fields.h5",
        f"wind_case={row['wind_case']}",
        f"probe_preset={row['probe_preset']}",
        f"wind_u_sw={_format_float(float(row['U_sw']))}",
        f"wind_delta_u={_format_float(float(row['DeltaU']))}",
        f"wind_chi={_format_float(float(row['chi']))}",
        f"wind_beta={_format_float(float(row['beta_w']))}",
        f"wind_b={_format_float(float(row['impact_parameter_b']))}",
    ]


def case_run_paths(experiment_dir: Path, case_id: str) -> dict[str, Path]:
    experiment_dir = Path(experiment_dir).resolve()
    run_dir = experiment_dir / "runs" / case_id
    return {
        "run_dir": run_dir,
        "command_file": run_dir / "command.txt",
        "parameters_file": run_dir / "parameters.json",
        "status_file": run_dir / "status.json",
        "log_file": run_dir / "run.log",
        "field_h5": run_dir / "fields.h5",
        "probe_h5": run_dir / "probes.h5",
    }


def build_pending_record(row: Mapping[str, Any], experiment_dir: Path) -> dict[str, Any]:
    paths = case_run_paths(experiment_dir, str(row["case_id"]))
    return {
        "case_id": row["case_id"],
        "split": row.get("split", COHORT_LABEL),
        "parameter_hash": row["parameter_hash"],
        "status": "pending",
        "completion_fraction": 0.0,
        "started_at": "",
        "finished_at": "",
        "wall_time_s": math.nan,
        "exit_code": math.nan,
        "run_dir": str(paths["run_dir"]),
        "command_file": str(paths["command_file"]),
        "log_file": str(paths["log_file"]),
        "parameters_file": str(paths["parameters_file"]),
        "status_file": str(paths["status_file"]),
        "field_h5": str(paths["field_h5"]),
        "probe_h5": str(paths["probe_h5"]),
        "final_time_target": float(row["t_final"]),
        "final_time_reached": math.nan,
        "n_probe_samples": 0,
        "n_field_snapshots": 0,
        "min_rho": math.nan,
        "min_pressure": math.nan,
        "min_cme_fraction": math.nan,
        "max_cme_fraction": math.nan,
        "tracer_mass_closure_error": math.nan,
        "max_avg_abs_divB": math.nan,
        "central_probe_arrival_time": math.nan,
        "quality_pass": False,
        "failure_reason": "",
        "all_required_probe_channels": False,
        "central_probe_detects_tracer": False,
        "peak_central_density": math.nan,
        "peak_central_pressure": math.nan,
        "peak_central_dynamic_pressure": math.nan,
        "peak_central_bmag": math.nan,
        "central_tracer_fluence": math.nan,
    }


def initialize_run_index(manifest_df: pd.DataFrame, experiment_dir: Path) -> pd.DataFrame:
    records = [build_pending_record(row, experiment_dir) for row in manifest_df.to_dict(orient="records")]
    run_index = pd.DataFrame(records, columns=RUN_INDEX_COLUMNS)
    write_dataframe_atomic(run_index, experiment_dir / "run_index.csv")
    return run_index


def load_manifest(path: Path | str) -> pd.DataFrame:
    manifest = pd.read_csv(path)
    if "split" not in manifest.columns:
        manifest["split"] = COHORT_LABEL
    return manifest


def load_run_index(path: Path | str) -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        return pd.DataFrame(columns=RUN_INDEX_COLUMNS)
    return pd.read_csv(path)


def read_text_scalar(dataset: h5py.Dataset) -> str:
    value = dataset[()]
    if isinstance(value, bytes):
        return value.decode("utf-8").strip()
    array = np.asarray(value)
    if array.dtype.kind == "S":
        return b"".join(array.reshape(-1).tolist()).decode("utf-8").strip()
    if array.dtype.kind == "U":
        return "".join(array.reshape(-1).tolist()).strip()
    return str(value).strip()


def snapshot_keys(group: h5py.Group) -> list[str]:
    return sorted(group.keys(), key=lambda key: int(key.replace("SNAPSHOT", "")))


def _load_probe_cube(dataset: h5py.Dataset, expected_time_len: int) -> np.ndarray:
    values = np.asarray(dataset)
    if values.shape[0] == expected_time_len:
        return values
    if values.shape[-1] == expected_time_len:
        return np.moveaxis(values, -1, 0)
    raise ValueError(f"Unrecognized probe dataset shape {values.shape} for {dataset.name}")


def _parse_max_divb_from_log(log_path: Path) -> float:
    if not log_path.exists():
        return math.nan
    matches = [float(match.replace("D", "E")) for match in DIVB_PATTERN.findall(log_path.read_text())]
    return max(matches) if matches else math.nan


def _parse_completion_fraction_from_log(log_path: Path, final_time_target: float) -> float:
    if not log_path.exists():
        return 0.0
    matches = [float(match.replace("D", "E")) for match in PROGRESS_TIME_PATTERN.findall(log_path.read_text())]
    if not matches:
        return 0.0
    return min(1.0, max(0.0, matches[-1] / max(final_time_target, 1.0e-12)))


def _load_last_snapshot(group: h5py.Group) -> np.ndarray:
    keys = snapshot_keys(group)
    return np.asarray(group[keys[-1]])


def summarize_field_file(field_path: Path) -> dict[str, Any]:
    summary = {
        "n_field_snapshots": 0,
        "final_time_reached": math.nan,
        "min_rho": math.nan,
        "min_pressure": math.nan,
        "min_cme_fraction": math.nan,
        "max_cme_fraction": math.nan,
        "tracer_mass_closure_error": math.nan,
    }
    with h5py.File(field_path, "r") as handle:
        required = {"rho", "P", "Bx", "By", "Vx", "Vy", "time", "parameters", "domain_metadata", "wind_tunnel_metadata", "cme_fraction", "cme_fraction_metadata", "cme_fraction_budget"}
        missing = sorted(required.difference(handle.keys()))
        if missing:
            raise ValueError(f"field file is missing required groups: {', '.join(missing)}")

        rho_keys = snapshot_keys(handle["rho"])
        pressure_keys = snapshot_keys(handle["P"])
        cme_keys = snapshot_keys(handle["cme_fraction"])
        if not rho_keys or not pressure_keys or not cme_keys:
            raise ValueError("field file contains empty snapshot groups")
        if len(rho_keys) != len(pressure_keys) or len(rho_keys) != len(cme_keys):
            raise ValueError("field snapshot counts are inconsistent")

        summary["n_field_snapshots"] = len(rho_keys)
        times = np.asarray(handle["time/sim_time"])
        if len(times) != len(rho_keys):
            raise ValueError("time vector length does not match field snapshot count")
        summary["final_time_reached"] = float(times[-1])

        min_rho = math.inf
        min_pressure = math.inf
        min_cme = math.inf
        max_cme = -math.inf
        for key in rho_keys:
            rho = np.asarray(handle["rho"][key])
            pressure = np.asarray(handle["P"][key])
            cme = np.asarray(handle["cme_fraction"][key])
            min_rho = min(min_rho, float(np.min(rho)))
            min_pressure = min(min_pressure, float(np.min(pressure)))
            min_cme = min(min_cme, float(np.min(cme)))
            max_cme = max(max_cme, float(np.max(cme)))

        summary["min_rho"] = min_rho
        summary["min_pressure"] = min_pressure
        summary["min_cme_fraction"] = min_cme
        summary["max_cme_fraction"] = max_cme

        last_rho = _load_last_snapshot(handle["rho"])
        last_cme = _load_last_snapshot(handle["cme_fraction"])
        dx = float(np.asarray(handle["domain_metadata/dx"]).reshape(-1)[0])
        initial_mass = float(np.asarray(handle["cme_fraction_metadata/initial_tracer_mass"]).reshape(-1)[0])
        net_budget = np.asarray(handle["cme_fraction_budget/net_domain_mass_change"])
        final_mass = float(np.maximum(last_rho * last_cme, 0.0).sum() * dx * dx)
        summary["tracer_mass_closure_error"] = abs(final_mass - initial_mass - float(net_budget[-1]))
    return summary


def read_probe_file(probe_path: Path) -> dict[str, Any]:
    with h5py.File(probe_path, "r") as handle:
        required_groups = {"time", "signals", "metadata", "sensor_x", "sensor_y"}
        missing = sorted(required_groups.difference(handle.keys()))
        if missing:
            raise ValueError(f"probe file is missing required groups: {', '.join(missing)}")

        time_axis = np.asarray(handle["time/sim_time"], dtype=np.float64)
        if time_axis.size == 0:
            raise ValueError("probe file contains an empty time axis")

        channels: dict[str, np.ndarray] = {}
        for name in DATASET_SIGNAL_ORDER:
            if name not in handle["signals"]:
                raise ValueError(f"probe file is missing channel '{name}'")
            channels[name] = _load_probe_cube(handle["signals"][name], len(time_axis))

        sensor_x = np.asarray(handle["sensor_x"], dtype=np.float64)
        sensor_y = np.asarray(handle["sensor_y"], dtype=np.float64)
        return {
            "time": time_axis,
            "signals": channels,
            "sensor_x": sensor_x,
            "sensor_y": sensor_y,
            "probe_preset": read_text_scalar(handle["metadata/probe_preset"]),
        }


def _central_probe_indices(sensor_x: np.ndarray, sensor_y: np.ndarray) -> tuple[int, int]:
    distance = (sensor_x - 2.0) ** 2 + (sensor_y - 0.0) ** 2
    index = np.unravel_index(int(np.argmin(distance)), distance.shape)
    return int(index[0]), int(index[1])


def summarize_probe_file(probe_path: Path, arrival_threshold: float) -> dict[str, Any]:
    run = read_probe_file(probe_path)
    time_axis = run["time"]
    sensor_x = run["sensor_x"]
    sensor_y = run["sensor_y"]
    signals = run["signals"]
    center_i, center_j = _central_probe_indices(sensor_x, sensor_y)

    central_tracer = signals["cme_fraction"][:, center_i, center_j]
    detects = bool(np.max(central_tracer) >= arrival_threshold)
    arrival_time = math.nan
    if detects:
        first_index = int(np.argmax(central_tracer >= arrival_threshold))
        arrival_time = float(time_axis[first_index])

    central_rho = signals["rho"][:, center_i, center_j]
    central_pressure = signals["P"][:, center_i, center_j]
    central_vx = signals["Vx"][:, center_i, center_j]
    central_vy = signals["Vy"][:, center_i, center_j]
    central_bmag = np.sqrt(signals["Bx"][:, center_i, center_j] ** 2 + signals["By"][:, center_i, center_j] ** 2)
    central_dynamic = central_rho * (central_vx ** 2 + central_vy ** 2)

    return {
        "n_probe_samples": int(time_axis.size),
        "all_required_probe_channels": True,
        "central_probe_detects_tracer": detects,
        "central_probe_arrival_time": arrival_time,
        "peak_central_density": float(np.max(central_rho)),
        "peak_central_pressure": float(np.max(central_pressure)),
        "peak_central_dynamic_pressure": float(np.max(central_dynamic)),
        "peak_central_bmag": float(np.max(central_bmag)),
        "central_tracer_fluence": float(np.trapezoid(central_tracer, time_axis)),
    }


def _import_pyplot():
    cache_root = Path(os.environ.get("XDG_CACHE_HOME", tempfile.gettempdir())) / "chimera-mpl-cache"
    cache_root.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("XDG_CACHE_HOME", str(cache_root))
    mpl_config_dir = cache_root / "matplotlib"
    mpl_config_dir.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(mpl_config_dir))

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def _read_domain_metadata(handle: h5py.File) -> dict[str, float]:
    return {
        "domain_min": float(np.asarray(handle["domain_metadata/domain_min"]).reshape(-1)[0]),
        "domain_max": float(np.asarray(handle["domain_metadata/domain_max"]).reshape(-1)[0]),
    }


def _select_snapshot_indices(n_snapshots: int, n_samples: int = 4) -> list[int]:
    if n_snapshots <= 0:
        return []
    indices = np.linspace(0, n_snapshots - 1, min(n_samples, n_snapshots)).round().astype(int).tolist()
    unique: list[int] = []
    for index in indices:
        if index not in unique:
            unique.append(index)
    return unique


def plot_field_evolution(field_path: Path, output_path: Path) -> list[float]:
    plt = _import_pyplot()

    with h5py.File(field_path, "r") as handle:
        times = np.asarray(handle["time/sim_time"], dtype=np.float64)
        rho_keys = snapshot_keys(handle["rho"])
        cme_keys = snapshot_keys(handle["cme_fraction"])
        sample_indices = _select_snapshot_indices(len(times))
        domain = _read_domain_metadata(handle)
        extent = (
            domain["domain_min"],
            domain["domain_max"],
            domain["domain_min"],
            domain["domain_max"],
        )

        sampled_times: list[float] = []
        rho_frames: list[np.ndarray] = []
        cme_frames: list[np.ndarray] = []
        for index in sample_indices:
            sampled_times.append(float(times[index]))
            rho_frames.append(np.asarray(handle["rho"][rho_keys[index]], dtype=np.float64))
            cme_frames.append(np.asarray(handle["cme_fraction"][cme_keys[index]], dtype=np.float64))

    ncols = len(sampled_times)
    fig, axes = plt.subplots(2, ncols, figsize=(4.0 * ncols, 7.2), constrained_layout=True, squeeze=False)
    rho_vmin = min(float(frame.min()) for frame in rho_frames)
    rho_vmax = max(float(frame.max()) for frame in rho_frames)
    im_rho = None
    im_cme = None
    for col, sample_time in enumerate(sampled_times):
        im_rho = axes[0, col].imshow(
            rho_frames[col],
            origin="lower",
            extent=extent,
            aspect="equal",
            cmap="magma",
            vmin=rho_vmin,
            vmax=rho_vmax,
        )
        axes[0, col].set_title(f"rho, t={sample_time:.2f}")
        axes[0, col].set_xlabel("x")
        axes[0, col].set_ylabel("y")

        im_cme = axes[1, col].imshow(
            cme_frames[col],
            origin="lower",
            extent=extent,
            aspect="equal",
            cmap="viridis",
            vmin=0.0,
            vmax=1.0,
        )
        axes[1, col].set_title(f"cme_fraction, t={sample_time:.2f}")
        axes[1, col].set_xlabel("x")
        axes[1, col].set_ylabel("y")

    fig.colorbar(im_rho, ax=axes[0, :], shrink=0.92, label="rho")
    fig.colorbar(im_cme, ax=axes[1, :], shrink=0.92, label="cme_fraction")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)
    return sampled_times


def _plot_probe_channel_traces(
    axis,
    time_axis: np.ndarray,
    values: np.ndarray,
    sensor_x: np.ndarray,
    sensor_y: np.ndarray,
    center_i: int,
    center_j: int,
    arrival_time: float,
) -> None:
    n_sensors_y, n_sensors_x = values.shape[1], values.shape[2]
    flat_values = values.reshape(time_axis.size, n_sensors_y * n_sensors_x)
    flat_sensor_x = sensor_x.reshape(-1)
    flat_sensor_y = sensor_y.reshape(-1)
    center_index = center_i * n_sensors_x + center_j
    colors = _import_pyplot().cm.turbo(np.linspace(0.03, 0.97, flat_values.shape[1]))

    for sensor_index in range(flat_values.shape[1]):
        line_kwargs = {
            "color": colors[sensor_index],
            "alpha": 0.78,
            "lw": 1.0,
            "zorder": 2,
        }
        if sensor_index == center_index:
            line_kwargs.update(
                {
                    "color": "black",
                    "alpha": 1.0,
                    "lw": 2.1,
                    "zorder": 3,
                    "label": "center sensor",
                }
            )
        axis.plot(time_axis, flat_values[:, sensor_index], **line_kwargs)

    if math.isfinite(arrival_time):
        axis.axvline(arrival_time, color="0.3", lw=1.0, ls=":", label="arrival", zorder=1)

    axis.text(
        0.99,
        0.02,
        f"{flat_values.shape[1]} sensors\nx in [{flat_sensor_x.min():.2f}, {flat_sensor_x.max():.2f}]\ny in [{flat_sensor_y.min():.2f}, {flat_sensor_y.max():.2f}]",
        transform=axis.transAxes,
        ha="right",
        va="bottom",
        fontsize=7,
        color="0.25",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.65, "pad": 2.5},
    )


def plot_probe_signals(probe: Mapping[str, Any], output_path: Path, arrival_time: float) -> None:
    plt = _import_pyplot()

    time_axis = np.asarray(probe["time"], dtype=np.float64)
    sensor_x = np.asarray(probe["sensor_x"], dtype=np.float64)
    sensor_y = np.asarray(probe["sensor_y"], dtype=np.float64)
    center_i, center_j = _central_probe_indices(sensor_x, sensor_y)

    fig, axes = plt.subplots(4, 2, figsize=(12, 12), constrained_layout=True, squeeze=False)
    flat_axes = axes.ravel()
    for axis, name in zip(flat_axes, DATASET_SIGNAL_ORDER, strict=False):
        values = np.asarray(probe["signals"][name], dtype=np.float64)
        _plot_probe_channel_traces(axis, time_axis, values, sensor_x, sensor_y, center_i, center_j, arrival_time)
        axis.set_title(name)
        axis.set_xlabel("time")
        axis.set_ylabel("signal")
        axis.grid(alpha=0.2)

    for axis in flat_axes[len(DATASET_SIGNAL_ORDER):]:
        axis.axis("off")
    flat_axes[0].legend(frameon=False, fontsize=8)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_probe_peak_maps(probe: Mapping[str, Any], output_path: Path) -> None:
    plt = _import_pyplot()

    time_axis = np.asarray(probe["time"], dtype=np.float64)
    sensor_x = np.asarray(probe["sensor_x"], dtype=np.float64)
    sensor_y = np.asarray(probe["sensor_y"], dtype=np.float64)
    extent = (
        float(sensor_x.min()),
        float(sensor_x.max()),
        float(sensor_y.min()),
        float(sensor_y.max()),
    )

    bmag = np.sqrt(np.asarray(probe["signals"]["Bx"]) ** 2 + np.asarray(probe["signals"]["By"]) ** 2)
    panels = [
        ("Peak rho", np.max(np.asarray(probe["signals"]["rho"]), axis=0), "magma"),
        ("Peak P", np.max(np.asarray(probe["signals"]["P"]), axis=0), "plasma"),
        ("Peak |B|", np.max(bmag, axis=0), "cividis"),
        ("Tracer fluence", np.trapezoid(np.asarray(probe["signals"]["cme_fraction"]), time_axis, axis=0), "viridis"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(10, 8), constrained_layout=True, squeeze=False)
    for axis, (title, values, cmap) in zip(axes.ravel(), panels, strict=True):
        image = axis.imshow(values, origin="lower", extent=extent, aspect="equal", cmap=cmap)
        axis.scatter(sensor_x, sensor_y, color="white", s=10, alpha=0.7)
        axis.set_title(title)
        axis.set_xlabel("x")
        axis.set_ylabel("y")
        fig.colorbar(image, ax=axis, shrink=0.88)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def generate_case_visualizations(run_record: Mapping[str, Any]) -> dict[str, Any]:
    field_path = Path(run_record["field_h5"])
    probe_path = Path(run_record["probe_h5"])
    run_dir = field_path.parent
    probe = read_probe_file(probe_path)
    arrival_time = float(run_record.get("central_probe_arrival_time", math.nan))

    field_plot = run_dir / "field_evolution.png"
    probe_plot = run_dir / "probe_signals.png"
    peak_plot = run_dir / "probe_peak_maps.png"
    sampled_times = plot_field_evolution(field_path, field_plot)
    plot_probe_signals(probe, probe_plot, arrival_time)
    plot_probe_peak_maps(probe, peak_plot)

    manifest = {
        "generated_at": utc_now_iso(),
        "field_snapshot_times": sampled_times,
        "plot_files": {
            "field_evolution": str(field_plot),
            "probe_signals": str(probe_plot),
            "probe_peak_maps": str(peak_plot),
        },
    }
    manifest_path = run_dir / "plot_manifest.json"
    write_json_atomic(manifest_path, manifest)
    return {
        "plot_manifest": str(manifest_path),
        "plot_files": manifest["plot_files"],
    }


def backfill_case_visualizations(
    record: dict[str, Any],
    *,
    status_path: Path | None = None,
) -> dict[str, Any]:
    if record.get("status") not in {"completed", "incomplete"}:
        return record

    field_path = Path(str(record["field_h5"]))
    probe_path = Path(str(record["probe_h5"]))
    if not field_path.exists() or not probe_path.exists():
        return record

    run_dir = field_path.parent
    manifest_path = run_dir / "plot_manifest.json"
    field_plot = run_dir / "field_evolution.png"
    probe_plot = run_dir / "probe_signals.png"
    peak_plot = run_dir / "probe_peak_maps.png"
    expected_plots = [field_plot, probe_plot, peak_plot]

    if manifest_path.exists() and all(path.exists() and path.stat().st_size > 0 for path in expected_plots):
        return record

    try:
        record.update(generate_case_visualizations(record))
        record.pop("plot_generation_error", None)
    except Exception as exc:  # noqa: BLE001
        error_path = run_dir / "plot_generation_error.txt"
        write_text_atomic(error_path, f"{type(exc).__name__}: {exc}\n")
        record["plot_generation_error"] = str(error_path)

    if status_path is not None:
        payload = {}
        if status_path.exists():
            try:
                payload = json.loads(status_path.read_text())
            except json.JSONDecodeError:
                payload = {}
        payload.update(record)
        write_json_atomic(status_path, payload)
    return record


def validate_run(
    manifest_row: Mapping[str, Any],
    experiment_dir: Path,
    stale_after_hours: float,
    overrides: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    overrides = dict(overrides or {})
    record = build_pending_record(manifest_row, experiment_dir)
    status_path = Path(record["status_file"])
    paths = case_run_paths(experiment_dir, str(manifest_row["case_id"]))

    existing_status: dict[str, Any] = {}
    if status_path.exists():
        try:
            existing_status = json.loads(status_path.read_text())
        except json.JSONDecodeError as exc:
            record["status"] = "corrupted"
            record["failure_reason"] = f"invalid_status_json: {exc}"
            return record

    record.update({key: existing_status.get(key, record.get(key)) for key in RUN_INDEX_COLUMNS if key in existing_status})
    record.update({key: value for key, value in overrides.items() if key in RUN_INDEX_COLUMNS})
    record.update(
        {
            "split": manifest_row.get("split", COHORT_LABEL),
            "run_dir": str(paths["run_dir"]),
            "command_file": str(paths["command_file"]),
            "log_file": str(paths["log_file"]),
            "parameters_file": str(paths["parameters_file"]),
            "status_file": str(paths["status_file"]),
            "field_h5": str(paths["field_h5"]),
            "probe_h5": str(paths["probe_h5"]),
        }
    )

    issues: list[str] = []
    parameter_payload: dict[str, Any] = {}
    if Path(record["parameters_file"]).exists():
        try:
            parameter_payload = json.loads(Path(record["parameters_file"]).read_text())
        except json.JSONDecodeError as exc:
            record["status"] = "corrupted"
            record["failure_reason"] = f"invalid_parameters_json: {exc}"
            return record
        if parameter_payload.get("parameter_hash") != manifest_row["parameter_hash"]:
            record["status"] = "stale"
            record["failure_reason"] = "parameter_hash_mismatch"
            return record

    if record["status"] == "running" and record["started_at"]:
        started_at = datetime.fromisoformat(record["started_at"].replace("Z", "+00:00"))
        if datetime.now(timezone.utc) - started_at > timedelta(hours=stale_after_hours):
            record["status"] = "stale"
            record["failure_reason"] = "stale_running_status"
            return record

    field_exists = Path(record["field_h5"]).exists()
    probe_exists = Path(record["probe_h5"]).exists()
    exit_code = record["exit_code"]
    exit_code_is_set = pd.notna(exit_code)
    exit_code_value = int(exit_code) if exit_code_is_set else None

    if record["status"] == "running":
        record["completion_fraction"] = _parse_completion_fraction_from_log(
            Path(record["log_file"]),
            float(record["final_time_target"]),
        )
        record["max_avg_abs_divB"] = _parse_max_divb_from_log(Path(record["log_file"]))
        record["failure_reason"] = ""
        if exit_code_is_set and exit_code_value is not None and exit_code_value != 0:
            record["status"] = "failed"
            record["quality_pass"] = False
            record["failure_reason"] = f"exit_code_{exit_code_value}"
            return record
        if not record["finished_at"] and not exit_code_is_set and (not field_exists or not probe_exists):
            return record

    if not field_exists and not probe_exists:
        if exit_code_is_set and exit_code_value is not None and exit_code_value != 0:
            record["status"] = "failed"
            record["quality_pass"] = False
            record["failure_reason"] = f"exit_code_{exit_code_value}"
            return record
        record["status"] = "pending" if not record["started_at"] else "incomplete"
        record["failure_reason"] = "" if record["status"] == "pending" else "missing_outputs"
        return record

    if not field_exists or not probe_exists:
        if exit_code_is_set and exit_code_value is not None and exit_code_value != 0:
            record["status"] = "failed"
            record["quality_pass"] = False
            record["failure_reason"] = f"exit_code_{exit_code_value};missing_fields_or_probes"
            return record
        record["status"] = "incomplete"
        record["failure_reason"] = "missing_fields_or_probes"
        return record

    try:
        field_summary = summarize_field_file(Path(record["field_h5"]))
    except Exception as exc:  # noqa: BLE001
        record["status"] = "corrupted"
        record["failure_reason"] = f"field_validation_failed: {exc}"
        return record

    try:
        probe_summary = summarize_probe_file(Path(record["probe_h5"]), float(DEFAULT_DESIGN_CONFIG["quality_thresholds"]["central_probe_threshold"]))
    except Exception as exc:  # noqa: BLE001
        record["status"] = "corrupted"
        record["failure_reason"] = f"probe_validation_failed: {exc}"
        return record

    record.update(field_summary)
    record.update(probe_summary)
    record["max_avg_abs_divB"] = _parse_max_divb_from_log(Path(record["log_file"]))
    record["completion_fraction"] = min(
        1.0,
        max(0.0, float(record["final_time_reached"]) / max(float(record["final_time_target"]), 1.0e-12)),
    )

    quality = DEFAULT_DESIGN_CONFIG["quality_thresholds"]
    if float(record["min_rho"]) <= 0.0:
        issues.append("nonpositive_density")
    if float(record["min_pressure"]) <= 0.0:
        issues.append("nonpositive_pressure")
    if float(record["min_cme_fraction"]) < -1.0e-8 or float(record["max_cme_fraction"]) > 1.0 + 1.0e-8:
        issues.append("tracer_bounds")
    if float(record["tracer_mass_closure_error"]) > float(quality["tracer_mass_closure_tolerance"]):
        issues.append("tracer_mass_closure")
    if math.isfinite(float(record["max_avg_abs_divB"])) and float(record["max_avg_abs_divB"]) > float(quality["max_avg_abs_divB"]):
        issues.append("divergence_warning")
    if not bool(record["central_probe_detects_tracer"]):
        issues.append("no_central_arrival")

    if exit_code_is_set and exit_code_value is not None and exit_code_value != 0:
        record["status"] = "failed"
        issues.append(f"exit_code_{exit_code_value}")
    else:
        record["status"] = "completed"

    if not math.isclose(float(record["final_time_reached"]), float(record["final_time_target"]), rel_tol=0.0, abs_tol=1.0e-8):
        if record["status"] == "completed":
            record["status"] = "incomplete"
        issues.append("final_time_mismatch")

    record["quality_pass"] = not issues
    record["failure_reason"] = ";".join(issues)
    record = backfill_case_visualizations(record, status_path=status_path)
    return record


def rebuild_run_index(manifest_df: pd.DataFrame, experiment_dir: Path, stale_after_hours: float) -> pd.DataFrame:
    records = [
        validate_run(row, experiment_dir, stale_after_hours=stale_after_hours)
        for row in manifest_df.to_dict(orient="records")
    ]
    run_index = pd.DataFrame(records, columns=RUN_INDEX_COLUMNS)
    write_dataframe_atomic(run_index, experiment_dir / "run_index.csv")
    return run_index


def summarize_status_counts(run_index: pd.DataFrame) -> dict[str, Any]:
    counts = run_index["status"].value_counts().to_dict() if not run_index.empty else {}
    summary = {
        "generated_at": utc_now_iso(),
        "total": int(len(run_index)),
        "pending": int(counts.get("pending", 0)),
        "running": int(counts.get("running", 0)),
        "completed": int(counts.get("completed", 0)),
        "failed": int(counts.get("failed", 0)),
        "incomplete": int(counts.get("incomplete", 0)),
        "corrupted": int(counts.get("corrupted", 0)),
        "stale": int(counts.get("stale", 0)),
        "skipped": int(counts.get("skipped", 0)),
    }
    return summary


def write_status_summary(experiment_dir: Path, run_index: pd.DataFrame) -> dict[str, Any]:
    summary = summarize_status_counts(run_index)
    write_dataframe_atomic(pd.DataFrame([summary]), experiment_dir / "status_summary.csv")
    write_json_atomic(experiment_dir / "status_summary.json", summary)
    return summary


def write_verification_report(experiment_dir: Path, run_index: pd.DataFrame) -> None:
    report = run_index.copy()
    write_dataframe_atomic(report, experiment_dir / "verification_report.csv")
    write_json_atomic(experiment_dir / "verification_report.json", report.to_dict(orient="records"))


def ensure_new_run_target(experiment_dir: Path) -> None:
    if not experiment_dir.exists():
        experiment_dir.mkdir(parents=True, exist_ok=True)
        return
    allowed_preexisting = {"pilot"}
    contents = [path for path in experiment_dir.iterdir() if path.name not in allowed_preexisting]
    if contents:
        raise RuntimeError(f"{experiment_dir} already exists and is not empty; refuse to overwrite without explicit cleanup")


def select_cases_for_execution(
    run_index: pd.DataFrame,
    *,
    resume: bool = False,
    restart_failed: bool = False,
    restart_incomplete: bool = False,
    restart_corrupted: bool = False,
    restart_stale: bool = False,
    new_run: bool = False,
    case_id: str | None = None,
    split: str | None = None,
    limit: int | None = None,
) -> pd.DataFrame:
    selection = run_index.copy()
    if case_id:
        selection = selection[selection["case_id"] == case_id]
    if split:
        selection = selection[selection["split"] == split]

    allowed_statuses: set[str]
    if new_run:
        allowed_statuses = {"pending"}
    else:
        allowed_statuses = set()
        if resume:
            allowed_statuses.update({"pending", "failed", "incomplete", "corrupted"})
        if restart_failed:
            allowed_statuses.add("failed")
        if restart_incomplete:
            allowed_statuses.add("incomplete")
        if restart_corrupted:
            allowed_statuses.add("corrupted")
        if restart_stale:
            allowed_statuses.add("stale")
        if not allowed_statuses:
            allowed_statuses = {"pending"}

    selection = selection[selection["status"].isin(sorted(allowed_statuses))]
    if limit is not None:
        selection = selection.head(limit)
    return selection


def execute_case_worker(repo_path: Path, experiment_dir: Path, manifest_row: Mapping[str, Any], stale_after_hours: float) -> dict[str, Any]:
    paths = case_run_paths(experiment_dir, str(manifest_row["case_id"]))
    paths["run_dir"].mkdir(parents=True, exist_ok=True)

    command = build_chimera_command(repo_path, manifest_row, paths["run_dir"])
    parameters_payload = build_parameter_payload(manifest_row)
    write_text_atomic(paths["command_file"], shlex.join(command) + "\n")
    write_json_atomic(paths["parameters_file"], parameters_payload)

    started_at = utc_now_iso()
    running_record = build_pending_record(manifest_row, experiment_dir)
    running_record.update(
        {
            "status": "running",
            "started_at": started_at,
            "exit_code": math.nan,
            "completion_fraction": 0.0,
        }
    )
    write_json_atomic(paths["status_file"], running_record)

    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "1")

    start = time.perf_counter()
    with paths["log_file"].open("w", encoding="utf-8") as log_handle:
        completed = subprocess.run(
            command,
            cwd=str(repo_path),
            stdout=log_handle,
            stderr=subprocess.STDOUT,
            text=True,
            env=env,
        )
    elapsed = time.perf_counter() - start
    finished_at = utc_now_iso()

    completed_record = validate_run(
        manifest_row,
        experiment_dir,
        stale_after_hours=stale_after_hours,
        overrides={
            "started_at": started_at,
            "finished_at": finished_at,
            "wall_time_s": elapsed,
            "exit_code": completed.returncode,
        },
    )
    if Path(completed_record["field_h5"]).exists() and Path(completed_record["probe_h5"]).exists():
        try:
            completed_record.update(generate_case_visualizations(completed_record))
        except Exception as exc:  # noqa: BLE001
            error_path = paths["run_dir"] / "plot_generation_error.txt"
            write_text_atomic(error_path, f"{type(exc).__name__}: {exc}\n")
            completed_record["plot_generation_error"] = str(error_path)
    write_json_atomic(paths["status_file"], completed_record)
    return completed_record


def normalize_probe_signals(signals: Mapping[str, np.ndarray]) -> np.ndarray:
    stacked = np.stack([signals[name] for name in DATASET_SIGNAL_ORDER], axis=-1)
    return stacked.astype(np.float64, copy=False)


def resample_probe_signals(time_axis: np.ndarray, signals: np.ndarray, target_time: np.ndarray) -> np.ndarray:
    n_target = target_time.size
    n_sensors_y = signals.shape[1]
    n_sensors_x = signals.shape[2]
    n_channels = signals.shape[3]
    resampled = np.empty((n_target, n_sensors_y, n_sensors_x, n_channels), dtype=np.float64)
    for iy in range(n_sensors_y):
        for ix in range(n_sensors_x):
            for channel_index in range(n_channels):
                resampled[:, iy, ix, channel_index] = np.interp(
                    target_time,
                    time_axis,
                    signals[:, iy, ix, channel_index],
                    left=signals[0, iy, ix, channel_index],
                    right=signals[-1, iy, ix, channel_index],
                )
    return resampled


def load_completed_case_signals(run_record: Mapping[str, Any]) -> dict[str, Any]:
    probe = read_probe_file(Path(run_record["probe_h5"]))
    signals = normalize_probe_signals(probe["signals"])
    return {
        "time": probe["time"],
        "signals": signals,
        "sensor_x": probe["sensor_x"],
        "sensor_y": probe["sensor_y"],
    }


def estimate_runtime_seconds(pilot_results: pd.DataFrame, n_cases: int, jobs: int, resolution: int) -> float:
    if pilot_results.empty:
        return math.nan
    matching = pilot_results[pilot_results["production_resolution"] == resolution]
    if matching.empty:
        return math.nan
    mean_wall_time = float(matching["wall_time_s"].mean())
    return mean_wall_time * float(n_cases) / max(int(jobs), 1)


def _read_field_arrays(field_path: Path) -> dict[str, Any]:
    with h5py.File(field_path, "r") as handle:
        time_axis = np.asarray(handle["time/sim_time"], dtype=np.float64)
        keys = snapshot_keys(handle["rho"])
        rho = np.stack([np.asarray(handle["rho"][key], dtype=np.float64) for key in keys])
        pressure = np.stack([np.asarray(handle["P"][key], dtype=np.float64) for key in keys])
        cme = np.stack([np.asarray(handle["cme_fraction"][key], dtype=np.float64) for key in keys])
        domain_min = float(np.asarray(handle["domain_metadata/domain_min"]).reshape(-1)[0])
        dx = float(np.asarray(handle["domain_metadata/dx"]).reshape(-1)[0])
        return {
            "time": time_axis,
            "rho": rho,
            "pressure": pressure,
            "cme_fraction": cme,
            "domain_min": domain_min,
            "dx": dx,
        }


def _tracer_mass_and_centroid(rho: np.ndarray, cme_fraction: np.ndarray, domain_min: float, dx: float) -> tuple[float, float, float]:
    q_cme = np.maximum(rho * cme_fraction, 0.0)
    total = float(q_cme.sum()) * dx * dx
    if total <= 0.0:
        return 0.0, math.nan, math.nan
    x = domain_min + (np.arange(rho.shape[0], dtype=np.float64) + 0.5) * dx
    y = domain_min + (np.arange(rho.shape[1], dtype=np.float64) + 0.5) * dx
    X = np.repeat(x[:, None], rho.shape[1], axis=1)
    Y = np.repeat(y[None, :], rho.shape[0], axis=0)
    centroid_x = float((q_cme * X).sum() * dx * dx / total)
    centroid_y = float((q_cme * Y).sum() * dx * dx / total)
    return total, centroid_x, centroid_y


def run_resolution_pilot(config: Mapping[str, Any], output_root: Path, repo_path: Path) -> pd.DataFrame:
    pilot_df = build_pilot_cases_table(config)
    comparison_times = np.array(config["pilot"]["comparison_times"], dtype=np.float64)
    quality = config["quality_thresholds"]
    rows: list[dict[str, Any]] = []
    pilot_experiment_dir = output_root / "pilot"

    for row in pilot_df.to_dict(orient="records"):
        case_paths = case_run_paths(pilot_experiment_dir, row["case_id"])
        if case_paths["field_h5"].exists() and case_paths["probe_h5"].exists() and case_paths["parameters_file"].exists():
            result = validate_run(row, pilot_experiment_dir, stale_after_hours=float(config["stale_after_hours"]))
        else:
            result = execute_case_worker(repo_path, pilot_experiment_dir, row, stale_after_hours=float(config["stale_after_hours"]))
        run_dir = Path(result["run_dir"])
        wall_time_s = float(result["wall_time_s"]) if pd.notna(result["wall_time_s"]) else math.nan
        output_size_bytes = 0
        if Path(result["field_h5"]).exists():
            output_size_bytes += Path(result["field_h5"]).stat().st_size
        if Path(result["probe_h5"]).exists():
            output_size_bytes += Path(result["probe_h5"]).stat().st_size

        rows.append(
            {
                "case_label": row["case_label"],
                "case_id": row["case_id"],
                "production_resolution": int(row["production_resolution"]),
                "wall_time_s": wall_time_s,
                "output_size_bytes": output_size_bytes,
                "status": result["status"],
                "quality_pass": bool(result["quality_pass"]),
                "central_probe_arrival_time": result["central_probe_arrival_time"],
                "peak_central_density": result["peak_central_density"],
                "peak_central_pressure": result["peak_central_pressure"],
                "peak_central_dynamic_pressure": result["peak_central_dynamic_pressure"],
                "peak_central_bmag": result["peak_central_bmag"],
                "central_tracer_fluence": result["central_tracer_fluence"],
                "tracer_mass_closure_error": result["tracer_mass_closure_error"],
                "max_avg_abs_divB": result["max_avg_abs_divB"],
                "run_dir": str(run_dir),
                "field_h5": result["field_h5"],
                "probe_h5": result["probe_h5"],
            }
        )

    pilot_results = pd.DataFrame(rows)
    reference_by_case = pilot_results[pilot_results["production_resolution"] == 256].set_index("case_label")

    comparison_rows: list[dict[str, Any]] = []
    for row in pilot_results.to_dict(orient="records"):
        reference = reference_by_case.loc[row["case_label"]]
        test_probe = read_probe_file(Path(row["probe_h5"]))
        ref_probe = read_probe_file(Path(reference["probe_h5"]))
        test_signals = normalize_probe_signals(test_probe["signals"])
        ref_signals = normalize_probe_signals(ref_probe["signals"])
        target_time = np.linspace(0.0, float(config["fixed"]["t_final"]), int(config["fixed"]["Nt"]), dtype=np.float64)
        test_resampled = resample_probe_signals(test_probe["time"], test_signals, target_time)
        ref_resampled = resample_probe_signals(ref_probe["time"], ref_signals, target_time)

        norm_ref = np.linalg.norm(ref_resampled.reshape(ref_resampled.shape[0], -1))
        normalized_l2 = float(np.linalg.norm((test_resampled - ref_resampled).reshape(test_resampled.shape[0], -1)) / max(norm_ref, 1.0e-12))

        signal_peak_diffs = {}
        for name in ("rho", "P", "cme_fraction"):
            test_max = float(np.max(test_probe["signals"][name]))
            ref_max = float(np.max(ref_probe["signals"][name]))
            signal_peak_diffs[name] = abs(test_max - ref_max) / max(abs(ref_max), 1.0e-12)

        test_dynamic = test_probe["signals"]["rho"] * (test_probe["signals"]["Vx"] ** 2 + test_probe["signals"]["Vy"] ** 2)
        ref_dynamic = ref_probe["signals"]["rho"] * (ref_probe["signals"]["Vx"] ** 2 + ref_probe["signals"]["Vy"] ** 2)
        peak_dynamic_diff = abs(float(np.max(test_dynamic)) - float(np.max(ref_dynamic))) / max(float(np.max(ref_dynamic)), 1.0e-12)

        test_bmag = np.sqrt(test_probe["signals"]["Bx"] ** 2 + test_probe["signals"]["By"] ** 2)
        ref_bmag = np.sqrt(ref_probe["signals"]["Bx"] ** 2 + ref_probe["signals"]["By"] ** 2)
        peak_bmag_diff = abs(float(np.max(test_bmag)) - float(np.max(ref_bmag))) / max(float(np.max(ref_bmag)), 1.0e-12)

        test_hit_pattern = np.max(test_probe["signals"]["cme_fraction"], axis=0) >= float(quality["central_probe_threshold"])
        ref_hit_pattern = np.max(ref_probe["signals"]["cme_fraction"], axis=0) >= float(quality["central_probe_threshold"])
        same_hit_pattern = bool(np.array_equal(test_hit_pattern, ref_hit_pattern))

        test_fields = _read_field_arrays(Path(row["field_h5"]))
        ref_fields = _read_field_arrays(Path(reference["field_h5"]))
        centroid_diffs: list[float] = []
        mass_diffs: list[float] = []
        for sample_time in comparison_times:
            test_index = int(np.argmin(np.abs(test_fields["time"] - sample_time)))
            ref_index = int(np.argmin(np.abs(ref_fields["time"] - sample_time)))
            test_mass, test_cx, test_cy = _tracer_mass_and_centroid(
                test_fields["rho"][test_index],
                test_fields["cme_fraction"][test_index],
                test_fields["domain_min"],
                test_fields["dx"],
            )
            ref_mass, ref_cx, ref_cy = _tracer_mass_and_centroid(
                ref_fields["rho"][ref_index],
                ref_fields["cme_fraction"][ref_index],
                ref_fields["domain_min"],
                ref_fields["dx"],
            )
            centroid_diffs.append(
                max(abs(test_cx - ref_cx), abs(test_cy - ref_cy)) / max(abs(ref_cx), abs(ref_cy), 1.0)
            )
            mass_diffs.append(abs(test_mass - ref_mass) / max(abs(ref_mass), 1.0e-12))

        arrival_error = abs(float(row["central_probe_arrival_time"]) - float(reference["central_probe_arrival_time"]))
        arrival_tol = min(float(config["fixed"]["t_final"]) / float(quality["resample_time_bins_for_arrival"]), float(reference["central_probe_arrival_time"]) * float(quality["arrival_time_relative_tolerance"]))
        pass_row = (
            row["status"] == "completed"
            and reference["status"] == "completed"
            and arrival_error <= arrival_tol
            and normalized_l2 <= float(quality["signal_difference_tolerance"])
            and max(signal_peak_diffs.values()) <= float(quality["signal_difference_tolerance"])
            and peak_dynamic_diff <= float(quality["signal_difference_tolerance"])
            and peak_bmag_diff <= float(quality["signal_difference_tolerance"])
            and max(centroid_diffs) <= float(quality["signal_difference_tolerance"])
            and max(mass_diffs) <= float(quality["signal_difference_tolerance"])
            and same_hit_pattern
        )

        comparison_row = dict(row)
        comparison_row.update(
            {
                "arrival_time_error": arrival_error,
                "arrival_time_tolerance": arrival_tol,
                "normalized_l2_signal_error": normalized_l2,
                "peak_density_diff": signal_peak_diffs["rho"],
                "peak_pressure_diff": signal_peak_diffs["P"],
                "peak_dynamic_pressure_diff": peak_dynamic_diff,
                "peak_bmag_diff": peak_bmag_diff,
                "tracer_fluence_diff": abs(float(row["central_tracer_fluence"]) - float(reference["central_tracer_fluence"])) / max(float(reference["central_tracer_fluence"]), 1.0e-12),
                "max_tracer_centroid_diff": max(centroid_diffs),
                "max_tracer_mass_diff": max(mass_diffs),
                "same_sensor_hit_pattern": same_hit_pattern,
                "passes_pilot_criteria": pass_row if int(row["production_resolution"]) != 256 else True,
            }
        )
        comparison_rows.append(comparison_row)

    return pd.DataFrame(comparison_rows)


def choose_production_resolution(pilot_results: pd.DataFrame) -> int:
    for resolution in [160, 192, 256]:
        if resolution == 256:
            return 256
        subset = pilot_results[pilot_results["production_resolution"] == resolution]
        if not subset.empty and bool(subset["passes_pilot_criteria"].all()):
            return resolution
    return 256
