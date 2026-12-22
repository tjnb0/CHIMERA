from __future__ import annotations

import codecs
import hashlib
import json
import math
import os
import pty
import re
import select
import shlex
import subprocess
import tempfile
import threading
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
CME_SURROGATE_DOMAIN_MIN = -5.0
CME_SURROGATE_DOMAIN_MAX = 5.0
DIVB_PATTERN = re.compile(r"avg\(\|divB\|\)\s*=\s*([0-9.E+-]+)")
PROGRESS_TIME_PATTERN = re.compile(r"t\s*=\s*([0-9.E+-]+)\s*,\s*avg\(\|divB\|\)")
DATASET_SIGNAL_ORDER = ["rho", "P", "Vx", "Vy", "Bx", "By", "cme_fraction"]
INPUT_PARAMETER_COLUMNS = ["U_sw", "DeltaU", "chi", "beta_w", "impact_parameter_b"]
KNOWN_RUN_STATUSES = {
    "running",
    "completed",
    "failed",
    "incomplete",
    "corrupted",
    "terminated",
    "stalled",
    "timeout",
    "stale",
    "pending",
    "skipped",
}
MONITOR_FAILURE_STATUSES = {"terminated", "stalled", "timeout"}
RESUME_ELIGIBLE_STATUSES = {"pending", "failed", "terminated", "stalled", "timeout", "incomplete", "corrupted"}
RUN_INDEX_WRITE_LOCK = threading.Lock()
DEFAULT_HEARTBEAT_INTERVAL_S = 60.0
DEFAULT_HDF5_CHECK_INTERVAL_S = 300.0
DEFAULT_STALL_TIMEOUT_S = 1800.0
DEFAULT_TERMINATION_GRACE_PERIOD_S = 10.0
FIELD_SUMMARY_KEYS = (
    "n_field_snapshots",
    "final_time_reached",
    "min_rho",
    "min_pressure",
    "min_cme_fraction",
    "max_cme_fraction",
    "tracer_mass_closure_error",
)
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
    "domain_min",
    "domain_max",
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
    "solver_sha256",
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
    "production_cases": 512,
    "sampling": {
        "method": "scrambled_sobol",
        "seed": 20260622,
    },
    "cohort_label": COHORT_LABEL,
    "fixed": {
        "gamma": 5.0 / 3.0,
        "rho_w": 1.0,
        "p_w": 1.0,
        "domain_min": CME_SURROGATE_DOMAIN_MIN,
        "domain_max": CME_SURROGATE_DOMAIN_MAX,
        "R0": 0.30,
        "interface_width": 0.06,
        "x_cme0": -2.0,
        "x_sensor_center": 2.0,
        "y_sensor_center": 0.0,
        "t_final": 10.0,
        "Nt": 768,
    },
    "parameter_ranges": {
        "U_sw": [0.4, 0.8],
        "DeltaU": [0.6, 1.2],
        "chi": [2.0, 5.0],
        "beta_w": [0.5, 8.0],
        "impact_parameter_b": [-0.5, 0.5],
    },
    "pilot": {
        "resolutions": [160, 192, 256],
        "cases": [
            {"case_label": "nominal_baseline", "U_sw": 0.6, "DeltaU": 0.9, "chi": 3.0, "beta_w": 2.0, "impact_parameter_b": 0.0},
            {"case_label": "slow_low_chi_strong_field", "U_sw": 0.4, "DeltaU": 0.6, "chi": 2.0, "beta_w": 0.5, "impact_parameter_b": 0.0},
            {"case_label": "fast_high_chi_weak_field", "U_sw": 0.8, "DeltaU": 1.2, "chi": 5.0, "beta_w": 8.0, "impact_parameter_b": 0.0},
            {"case_label": "large_impact_parameter", "U_sw": 0.6, "DeltaU": 0.9, "chi": 3.0, "beta_w": 2.0, "impact_parameter_b": 0.5},
        ],
        "comparison_times": [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0],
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
    default_fixed = DEFAULT_DESIGN_CONFIG["fixed"]
    payload = {
        "wind_case": row["wind_case"],
        "probe_preset": row["probe_preset"],
        "production_resolution": int(row["production_resolution"]),
        "x_cme0": _format_float(float(row.get("x_cme0", default_fixed["x_cme0"]))),
        "R0": _format_float(float(row.get("R0", default_fixed["R0"]))),
        "interface_width": _format_float(float(row.get("interface_width", default_fixed["interface_width"]))),
        "x_sensor_center": _format_float(float(row.get("x_sensor_center", default_fixed["x_sensor_center"]))),
        "y_sensor_center": _format_float(float(row.get("y_sensor_center", default_fixed["y_sensor_center"]))),
        "t_final": _format_float(float(row.get("t_final", default_fixed["t_final"]))),
        "Nt": int(row.get("Nt", default_fixed["Nt"])),
        "domain_min": _format_float(float(row.get("domain_min", default_fixed["domain_min"]))),
        "domain_max": _format_float(float(row.get("domain_max", default_fixed["domain_max"]))),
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
    n_rows = len(frame)
    radius = frame.get("R0", pd.Series(np.full(n_rows, float(fixed["R0"]))))
    radius_values = radius.to_numpy(dtype=np.float64)
    x_cme0 = frame.get("x_cme0", pd.Series(np.full(n_rows, float(fixed["x_cme0"]))))
    x_cme0_values = x_cme0.to_numpy(dtype=np.float64)
    x_sensor_center = frame.get("x_sensor_center", pd.Series(np.full(n_rows, float(fixed["x_sensor_center"]))))
    x_sensor_center_values = x_sensor_center.to_numpy(dtype=np.float64)
    y_sensor_center = frame.get("y_sensor_center", pd.Series(np.full(n_rows, float(fixed["y_sensor_center"]))))
    y_sensor_center_values = y_sensor_center.to_numpy(dtype=np.float64)
    t_final = frame.get("t_final", pd.Series(np.full(n_rows, float(fixed["t_final"]))))
    t_final_values = t_final.to_numpy(dtype=np.float64)
    domain_min = frame.get("domain_min", pd.Series(np.full(n_rows, float(fixed["domain_min"]))))
    domain_min_values = domain_min.to_numpy(dtype=np.float64)
    domain_max = frame.get("domain_max", pd.Series(np.full(n_rows, float(fixed["domain_max"]))))
    domain_max_values = domain_max.to_numpy(dtype=np.float64)
    resolution = frame["production_resolution"].to_numpy(dtype=np.float64)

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

    sensor_x_json: list[str] = []
    sensor_y_json: list[str] = []
    for radius_value, x_center_value, y_center_value in zip(
        radius_values,
        x_sensor_center_values,
        y_sensor_center_values,
        strict=True,
    ):
        sensor_x, sensor_y = sensor_layout(radius_value, x_center=float(x_center_value), y_center=float(y_center_value))
        sensor_x_json.append(json.dumps(sensor_x.tolist()))
        sensor_y_json.append(json.dumps(sensor_y.tolist()))
    dx = (domain_max_values - domain_min_values) / resolution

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
            "t_cc": np.sqrt(chi) * radius_values / delta_u,
            "ballistic_arrival_time": (x_sensor_center_values - x_cme0_values) / u_cme,
            "cells_per_radius": radius_values / dx,
            "final_time": t_final_values,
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
    manifest["domain_min"] = float(fixed["domain_min"])
    manifest["domain_max"] = float(fixed["domain_max"])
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
                "domain_min": float(fixed["domain_min"]),
                "domain_max": float(fixed["domain_max"]),
            }
            row["parameter_hash"] = parameter_hash(row)
            rows.append(row)
    return pd.DataFrame(rows)


def build_parameter_payload(row: Mapping[str, Any]) -> dict[str, Any]:
    payload = {key: row[key] for key in MANIFEST_COLUMNS if key in row}
    if "solver_sha256" in row:
        payload["solver_sha256"] = row["solver_sha256"]
    payload["domain_min"] = float(row.get("domain_min", DEFAULT_DESIGN_CONFIG["fixed"]["domain_min"]))
    payload["domain_max"] = float(row.get("domain_max", DEFAULT_DESIGN_CONFIG["fixed"]["domain_max"]))
    payload["problem_type"] = PROBLEM_TYPE
    return payload


def build_chimera_command(repo_path: Path, row: Mapping[str, Any], run_dir: Path) -> list[str]:
    default_fixed = DEFAULT_DESIGN_CONFIG["fixed"]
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
        f"wind_domain_min={_format_float(float(row.get('domain_min', default_fixed['domain_min'])))}",
        f"wind_domain_max={_format_float(float(row.get('domain_max', default_fixed['domain_max'])))}",
        f"wind_x_cme0={_format_float(float(row.get('x_cme0', default_fixed['x_cme0'])))}",
        f"probe_x_center={_format_float(float(row.get('x_sensor_center', default_fixed['x_sensor_center'])))}",
        f"probe_y_center={_format_float(float(row.get('y_sensor_center', default_fixed['y_sensor_center'])))}",
        f"wind_t_final={_format_float(float(row['t_final']))}",
    ]


def _safe_file_size(path: Path) -> int:
    try:
        return int(path.stat().st_size)
    except FileNotFoundError:
        return 0


def _format_size_bytes(size_bytes: int) -> str:
    units = ["B", "KB", "MB", "GB", "TB"]
    value = float(max(size_bytes, 0))
    unit_index = 0
    while value >= 1024.0 and unit_index < len(units) - 1:
        value /= 1024.0
        unit_index += 1
    if unit_index == 0:
        return f"{int(value)}{units[unit_index]}"
    return f"{value:.1f}{units[unit_index]}"


def _format_optional_float(value: float) -> str:
    if not math.isfinite(value):
        return "n/a"
    return f"{value:.2f}"


def _tail_text(path: Path, max_bytes: int = 8192) -> str:
    if not path.exists():
        return ""
    with path.open("rb") as handle:
        handle.seek(0, os.SEEK_END)
        size = handle.tell()
        handle.seek(max(size - max_bytes, 0), os.SEEK_SET)
        return handle.read().decode("utf-8", errors="replace")


def _tail_last_log_line(path: Path, max_bytes: int = 8192) -> str:
    text = _tail_text(path, max_bytes=max_bytes)
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    return lines[-1] if lines else ""


def _extract_latest_time_from_text(text: str) -> float:
    matches = [float(match.replace("D", "E")) for match in PROGRESS_TIME_PATTERN.findall(text)]
    if not matches:
        return math.nan
    return float(matches[-1])


def _heartbeat_signature(payload: Mapping[str, Any]) -> tuple[Any, ...]:
    return (
        int(payload.get("run_log_size_bytes", 0) or 0),
        int(payload.get("field_h5_size_bytes", 0) or 0),
        int(payload.get("probe_h5_size_bytes", 0) or 0),
        float(payload.get("inferred_latest_time", math.nan)),
        int(payload.get("inferred_n_field_snapshots", 0) or 0),
        int(payload.get("inferred_n_probe_samples", 0) or 0),
    )


def _heartbeat_progress_state(
    heartbeat_payload: Mapping[str, Any],
    stall_timeout_s: float,
    *,
    now: datetime | None = None,
) -> str:
    status = str(heartbeat_payload.get("status", ""))
    if status in {"stalled", "timeout"}:
        return "stalled"
    if status != "running":
        return "inactive"
    now = now or datetime.now(timezone.utc)
    last_progress_at = str(heartbeat_payload.get("last_progress_at", ""))
    if not last_progress_at:
        return "unknown"
    progress_dt = datetime.fromisoformat(last_progress_at.replace("Z", "+00:00"))
    progress_age_s = (now - progress_dt).total_seconds()
    if stall_timeout_s > 0.0 and progress_age_s > stall_timeout_s:
        return "stalled"
    return "active"


def advance_progress_state(
    previous_signature: tuple[Any, ...] | None,
    previous_last_progress_at: str,
    heartbeat_payload: Mapping[str, Any],
    observed_at: str,
) -> tuple[tuple[Any, ...], str, bool]:
    signature = _heartbeat_signature(heartbeat_payload)
    if previous_signature is None or signature != previous_signature:
        return signature, observed_at, True
    return signature, previous_last_progress_at, False


def case_run_paths(experiment_dir: Path, case_id: str) -> dict[str, Path]:
    experiment_dir = Path(experiment_dir).resolve()
    run_dir = experiment_dir / "runs" / case_id
    return {
        "run_dir": run_dir,
        "command_file": run_dir / "command.txt",
        "parameters_file": run_dir / "parameters.json",
        "status_file": run_dir / "status.json",
        "log_file": run_dir / "run.log",
        "heartbeat_file": run_dir / "heartbeat.json",
        "field_h5": run_dir / "fields.h5",
        "probe_h5": run_dir / "probes.h5",
    }


def infer_partial_hdf5_progress(field_path: Path, probe_path: Path) -> dict[str, Any]:
    summary: dict[str, Any] = {
        "field_h5_size_bytes": _safe_file_size(field_path),
        "probe_h5_size_bytes": _safe_file_size(probe_path),
        "field_h5_latest_time": math.nan,
        "probe_h5_latest_time": math.nan,
        "inferred_n_field_snapshots": 0,
        "inferred_n_probe_samples": 0,
    }

    if summary["field_h5_size_bytes"] > 0:
        try:
            with h5py.File(field_path, "r") as handle:
                if "time" in handle and "sim_time" in handle["time"]:
                    time_axis = handle["time/sim_time"]
                    n_samples = int(len(time_axis))
                    summary["inferred_n_field_snapshots"] = n_samples
                    if n_samples > 0:
                        summary["field_h5_latest_time"] = float(time_axis[n_samples - 1])
        except Exception:  # noqa: BLE001
            pass

    if summary["probe_h5_size_bytes"] > 0:
        try:
            with h5py.File(probe_path, "r") as handle:
                if "time" in handle and "sim_time" in handle["time"]:
                    time_axis = handle["time/sim_time"]
                    n_samples = int(len(time_axis))
                    summary["inferred_n_probe_samples"] = n_samples
                    if n_samples > 0:
                        summary["probe_h5_latest_time"] = float(time_axis[n_samples - 1])
        except Exception:  # noqa: BLE001
            pass

    latest_candidates = [
        float(summary["field_h5_latest_time"]),
        float(summary["probe_h5_latest_time"]),
    ]
    finite_candidates = [value for value in latest_candidates if math.isfinite(value)]
    summary["inferred_latest_time"] = max(finite_candidates) if finite_candidates else math.nan
    return summary


def build_heartbeat_payload(
    *,
    case_id: str,
    pid: int | None,
    started_at: str,
    command: str,
    log_file: Path,
    field_h5: Path,
    probe_h5: Path,
    final_time_target: float,
    status: str,
    elapsed_wall_time_s: float,
    last_heartbeat_at: str,
    run_log_size_bytes: int,
    last_log_line: str,
    inferred_latest_time: float,
    inferred_n_field_snapshots: int,
    inferred_n_probe_samples: int,
    field_h5_size_bytes: int,
    probe_h5_size_bytes: int,
    last_progress_at: str,
) -> dict[str, Any]:
    last_progress_dt = datetime.fromisoformat(last_progress_at.replace("Z", "+00:00"))
    heartbeat_dt = datetime.fromisoformat(last_heartbeat_at.replace("Z", "+00:00"))
    payload = {
        "case_id": case_id,
        "pid": int(pid) if pid is not None else None,
        "started_at": started_at,
        "last_heartbeat_at": last_heartbeat_at,
        "elapsed_wall_time_s": float(elapsed_wall_time_s),
        "command": command,
        "log_file": str(log_file),
        "field_h5": str(field_h5),
        "probe_h5": str(probe_h5),
        "field_h5_size_bytes": int(field_h5_size_bytes),
        "probe_h5_size_bytes": int(probe_h5_size_bytes),
        "run_log_size_bytes": int(run_log_size_bytes),
        "last_log_line": last_log_line,
        "final_time_target": float(final_time_target),
        "inferred_latest_time": float(inferred_latest_time),
        "inferred_n_field_snapshots": int(inferred_n_field_snapshots),
        "inferred_n_probe_samples": int(inferred_n_probe_samples),
        "status": status,
        "last_progress_at": last_progress_at,
        "progress_age_s": max(0.0, (heartbeat_dt - last_progress_dt).total_seconds()),
        "progress_active": status == "running",
    }
    return payload


def write_heartbeat_file(path: Path, payload: Mapping[str, Any]) -> None:
    write_json_atomic(path, dict(payload))


def read_heartbeat_file(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    try:
        payload = json.loads(path.read_text())
    except json.JSONDecodeError:
        return {}
    if not isinstance(payload, dict):
        return {}
    return payload


def build_pending_record(row: Mapping[str, Any], experiment_dir: Path) -> dict[str, Any]:
    paths = case_run_paths(experiment_dir, str(row["case_id"]))
    return {
        "case_id": row["case_id"],
        "split": row.get("split", COHORT_LABEL),
        "parameter_hash": row["parameter_hash"],
        "solver_sha256": row.get("solver_sha256", ""),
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
        "heartbeat_file": str(paths["heartbeat_file"]),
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


def _retained_field_summary_is_complete(record: Mapping[str, Any]) -> bool:
    for key in FIELD_SUMMARY_KEYS:
        value = record.get(key, math.nan)
        if not pd.notna(value):
            return False
    return True


def initialize_run_index(manifest_df: pd.DataFrame, experiment_dir: Path) -> pd.DataFrame:
    records = [build_pending_record(row, experiment_dir) for row in manifest_df.to_dict(orient="records")]
    run_index = pd.DataFrame(records, columns=RUN_INDEX_COLUMNS)
    write_dataframe_atomic(run_index, experiment_dir / "run_index.csv")
    return run_index


def load_manifest(path: Path | str) -> pd.DataFrame:
    manifest = pd.read_csv(path, float_precision="round_trip")
    if "split" not in manifest.columns:
        manifest["split"] = COHORT_LABEL
    if manifest["case_id"].duplicated().any():
        raise ValueError("Duplicate case_id in manifest")
    for row in manifest.to_dict(orient="records"):
        if row["parameter_hash"] != parameter_hash(row):
            raise ValueError(f"{row['case_id']} has a stale parameter_hash. Regenerate the manifest.")
    return manifest


def load_run_index(path: Path | str) -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        return pd.DataFrame(columns=RUN_INDEX_COLUMNS)
    return pd.read_csv(path)


def _experiment_solver(experiment_dir: Path) -> str:
    path = experiment_dir / "solver.sha256"
    return path.read_text().strip() if path.is_file() else ""


def _case_identity_error(row: Mapping[str, Any], parameters_file: Path, solver: str) -> str:
    if not parameters_file.is_file():
        return "missing_parameters_file"
    try:
        payload = json.loads(parameters_file.read_text())
    except json.JSONDecodeError:
        return "invalid_parameters_json"
    if not isinstance(payload, dict) or payload.get("case_id") != row["case_id"]:
        return "case_id_mismatch"
    try:
        actual_hash = parameter_hash(payload)
    except (KeyError, TypeError, ValueError, OverflowError):
        return "invalid_parameters_json"
    if payload.get("parameter_hash") != row["parameter_hash"] or actual_hash != row["parameter_hash"]:
        return "parameter_hash_mismatch"
    if not re.fullmatch("[0-9a-f]{64}", solver) or payload.get("solver_sha256") != solver:
        return "solver_sha256_mismatch"
    return ""


def check_experiment_identity(
    manifest: pd.DataFrame, experiment_dir: Path, run_index: pd.DataFrame, executable: Path | None = None
) -> str:
    """Check the entire cache before selecting work, even for a one-case resume."""
    solver = _experiment_solver(experiment_dir)
    message = f"Use a fresh output directory to keep {experiment_dir} separate."
    if (experiment_dir / "solver.sha256").exists() and not re.fullmatch("[0-9a-f]{64}", solver):
        raise ValueError(f"Invalid solver.sha256. {message}")
    if executable is not None and solver and hashlib.sha256(executable.read_bytes()).hexdigest() != solver:
        raise ValueError(f"CHIMERA executable differs from the recorded build. {message}")

    cases = manifest.set_index("case_id", drop=False).to_dict(orient="index")
    if run_index["case_id"].duplicated().any():
        raise ValueError(f"Duplicate case_id in run index. {message}")
    started = set()
    for record in run_index.to_dict(orient="records"):
        case_id = record["case_id"]
        if case_id not in cases or record["parameter_hash"] != cases[case_id]["parameter_hash"]:
            raise ValueError(f"{case_id} differs from the indexed design. {message}")
        if record["status"] != "pending":
            started.add(case_id)
            if not solver or record.get("solver_sha256") != solver:
                raise ValueError(f"{case_id} has a missing or different solver in the index. {message}")

    # A missing or out-of-date index must not let us relabel files from another build.
    started.update(path.name for path in (experiment_dir / "runs").glob("*") if path.is_dir() and any(path.iterdir()))
    for case_id in sorted(started):
        if case_id not in cases:
            raise ValueError(f"{case_id} is absent from the manifest. {message}")
        paths = case_run_paths(experiment_dir, case_id)
        error = _case_identity_error(cases[case_id], paths["parameters_file"], solver)
        if error:
            raise ValueError(f"{case_id} has {error}. {message}")
    return solver


def _bind_case_solver(experiment_dir: Path, row: Mapping[str, Any], executable: Path) -> str:
    # Recheck each launch in case the executable was rebuilt during a long ensemble.
    solver = hashlib.sha256(executable.read_bytes()).hexdigest()
    marker = experiment_dir / "solver.sha256"
    with RUN_INDEX_WRITE_LOCK:
        if not marker.exists():
            if any((experiment_dir / "runs").glob("*/*")):
                raise ValueError("Unversioned run files exist. Use a fresh output directory.")
            experiment_dir.mkdir(parents=True, exist_ok=True)
            with marker.open("x") as handle:
                handle.write(solver + "\n")
        if _experiment_solver(experiment_dir) != solver:
            raise ValueError("CHIMERA executable changed. Use a fresh output directory.")
    paths = case_run_paths(experiment_dir, row["case_id"])
    if paths["run_dir"].is_dir() and any(paths["run_dir"].iterdir()):
        error = _case_identity_error(row, paths["parameters_file"], solver)
        if error:
            raise ValueError(f"{row['case_id']} has {error}. Use a fresh output directory.")
    return solver


def update_run_index_record(experiment_dir: Path, record: Mapping[str, Any]) -> None:
    run_index_path = Path(experiment_dir) / "run_index.csv"
    with RUN_INDEX_WRITE_LOCK:
        run_index = load_run_index(run_index_path)
        for column in RUN_INDEX_COLUMNS:
            if column not in run_index.columns:
                run_index[column] = pd.Series(dtype="object")
        run_index = run_index[RUN_INDEX_COLUMNS].astype("object")

        row_df = pd.DataFrame([{column: record.get(column, math.nan) for column in RUN_INDEX_COLUMNS}], columns=RUN_INDEX_COLUMNS)
        case_id = str(record["case_id"])
        if run_index.empty or "case_id" not in run_index.columns or case_id not in set(run_index["case_id"].astype(str)):
            run_index = pd.concat([run_index[RUN_INDEX_COLUMNS], row_df], ignore_index=True)
        else:
            mask = run_index["case_id"].astype(str) == case_id
            for column in RUN_INDEX_COLUMNS:
                run_index.loc[mask, column] = row_df.iloc[0][column]
        write_dataframe_atomic(run_index[RUN_INDEX_COLUMNS], run_index_path)


def persist_status_record(
    status_path: Path,
    record: Mapping[str, Any],
    experiment_dir: Path,
    *,
    update_run_index: bool = True,
) -> None:
    write_json_atomic(status_path, dict(record))
    if update_run_index:
        update_run_index_record(experiment_dir, record)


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
    # The Fortran writer puts time last as seen by h5py, even for a 5x5x5 cube.
    if values.shape == (5, 5, expected_time_len) and expected_time_len == 5:
        sampling = dataset.file.get("metadata/sampling_mode")
        if sampling is not None and read_text_scalar(sampling) == "native_timestep":
            return np.moveaxis(values, -1, 0)
    if values.shape == (expected_time_len, 5, 5):
        return values
    if values.shape == (5, 5, expected_time_len):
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


def read_probe_file(probe_path: Path, *, expected: Mapping[str, Any] | None = None) -> dict[str, Any]:
    with h5py.File(probe_path, "r") as handle:
        required_groups = {"time", "signals", "metadata", "sensor_x", "sensor_y"}
        missing = sorted(required_groups.difference(handle.keys()))
        if missing:
            raise ValueError(f"probe file is missing required groups: {', '.join(missing)}")

        time_axis = np.asarray(handle["time/sim_time"], dtype=np.float64)
        if time_axis.ndim != 1 or time_axis.size == 0:
            raise ValueError("probe time axis must be a nonempty vector")
        if not np.isfinite(time_axis).all() or not np.all(np.diff(time_axis) > 0.0):
            raise ValueError("probe times must be finite and strictly increasing")

        channels: dict[str, np.ndarray] = {}
        for name in DATASET_SIGNAL_ORDER:
            if name not in handle["signals"]:
                raise ValueError(f"probe file is missing channel '{name}'")
            channels[name] = _load_probe_cube(handle["signals"][name], len(time_axis))
            if not np.isfinite(channels[name]).all():
                raise ValueError(f"probe channel '{name}' contains nonfinite samples")

        sensor_x = np.asarray(handle["sensor_x"], dtype=np.float64)
        sensor_y = np.asarray(handle["sensor_y"], dtype=np.float64)
        for name, grid in (("sensor_x", sensor_x), ("sensor_y", sensor_y)):
            if grid.shape != (5, 5) or not np.isfinite(grid).all():
                raise ValueError(f"{name} must be a finite 5x5 grid")
        if expected is not None:
            if not np.allclose(time_axis[[0, -1]], [0.0, expected["t_final"]], rtol=0.0, atol=1.0e-8):
                raise ValueError("probe times do not span the requested run")
            layout = sensor_layout(expected["R0"], expected["x_sensor_center"], expected["y_sensor_center"])
            if not np.allclose((sensor_x, sensor_y), layout, rtol=0.0, atol=1.0e-10):
                raise ValueError("probe coordinates differ from the requested sensor layout")
        return {
            "time": time_axis,
            "signals": channels,
            "sensor_x": sensor_x,
            "sensor_y": sensor_y,
            "probe_preset": read_text_scalar(handle["metadata/probe_preset"]),
        }


def _central_probe_indices(sensor_x: np.ndarray, sensor_y: np.ndarray) -> tuple[int, int]:
    x_center = 0.5 * (float(np.min(sensor_x)) + float(np.max(sensor_x)))
    y_center = 0.5 * (float(np.min(sensor_y)) + float(np.max(sensor_y)))
    distance = (sensor_x - x_center) ** 2 + (sensor_y - y_center) ** 2
    index = np.unravel_index(int(np.argmin(distance)), distance.shape)
    return int(index[0]), int(index[1])


def summarize_probe_file(
    probe_path: Path, arrival_threshold: float, *, expected: Mapping[str, Any] | None = None
) -> dict[str, Any]:
    run = read_probe_file(probe_path, expected=expected)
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


def _field_snapshot_extent(domain: Mapping[str, float]) -> tuple[float, float, float, float]:
    return (
        domain["domain_min"],
        domain["domain_max"],
        domain["domain_min"],
        domain["domain_max"],
    )


def _load_field_plot_frames(field_path: Path) -> tuple[list[float], tuple[float, float, float, float], list[dict[str, np.ndarray]]]:
    with h5py.File(field_path, "r") as handle:
        times = np.asarray(handle["time/sim_time"], dtype=np.float64)
        rho_keys = snapshot_keys(handle["rho"])
        cme_keys = snapshot_keys(handle["cme_fraction"])
        vx_keys = snapshot_keys(handle["Vx"])
        bx_keys = snapshot_keys(handle["Bx"])
        by_keys = snapshot_keys(handle["By"])
        sample_indices = _select_snapshot_indices(len(times))
        domain = _read_domain_metadata(handle)
        extent = _field_snapshot_extent(domain)

        sampled_times: list[float] = []
        frames: list[dict[str, np.ndarray]] = []
        for index in sample_indices:
            sampled_times.append(float(times[index]))
            bx = np.asarray(handle["Bx"][bx_keys[index]], dtype=np.float64)
            by = np.asarray(handle["By"][by_keys[index]], dtype=np.float64)
            frames.append(
                {
                    "rho": np.asarray(handle["rho"][rho_keys[index]], dtype=np.float64),
                    "cme_fraction": np.asarray(handle["cme_fraction"][cme_keys[index]], dtype=np.float64),
                    "Vx": np.asarray(handle["Vx"][vx_keys[index]], dtype=np.float64),
                    "Bx": bx,
                    "By": by,
                    "bmag": np.sqrt(bx * bx + by * by),
                }
            )

    return sampled_times, extent, frames


def _field_panel_limits(frames: list[dict[str, np.ndarray]], field_name: str) -> tuple[float, float]:
    vmin = min(float(frame[field_name].min()) for frame in frames)
    vmax = max(float(frame[field_name].max()) for frame in frames)
    if math.isclose(vmin, vmax):
        pad = max(1.0e-9, abs(vmin) * 1.0e-6, 1.0e-6)
        return vmin - pad, vmax + pad
    return vmin, vmax


def _field_vector_stride(shape: tuple[int, int], approx_vectors: int = 14) -> int:
    return max(1, int(math.ceil(max(shape) / float(max(1, approx_vectors)))))


def _field_vector_samples(
    extent: tuple[float, float, float, float],
    bx: np.ndarray,
    by: np.ndarray,
    stride: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    xmin, xmax, ymin, ymax = extent
    ny, nx = bx.shape
    x = np.linspace(xmin, xmax, nx, dtype=np.float64)
    y = np.linspace(ymin, ymax, ny, dtype=np.float64)
    xs = x[::stride]
    ys = y[::stride]
    Xs, Ys = np.meshgrid(xs, ys)
    U = bx[::stride, ::stride]
    V = by[::stride, ::stride]
    return Xs, Ys, U, V


def _field_quiver_scale(
    frames: list[dict[str, np.ndarray]],
    extent: tuple[float, float, float, float],
    stride: int,
    mode: str,
) -> tuple[float, float]:
    max_mag = 0.0
    for frame in frames:
        _, _, U, V = _field_vector_samples(extent, frame["Bx"], frame["By"], stride)
        mag = np.sqrt(U * U + V * V)
        if mode == "direction":
            mag = np.where(mag > 0.0, 1.0, 0.0)
        max_mag = max(max_mag, float(np.nanmax(mag)))
    domain_length = max(extent[1] - extent[0], extent[3] - extent[2], 1.0)
    if max_mag <= 0.0:
        return 1.0, 0.0
    return max_mag / (0.18 * domain_length), max_mag


def _draw_field_quiver(
    axis,
    extent: tuple[float, float, float, float],
    bx: np.ndarray,
    by: np.ndarray,
    stride: int,
    scale: float,
    *,
    mode: str,
    color: str = "white",
):
    Xs, Ys, U, V = _field_vector_samples(extent, bx, by, stride)
    mag = np.sqrt(U * U + V * V)
    if mode == "direction":
        nz = mag > 0.0
        U = np.where(nz, U / mag, 0.0)
        V = np.where(nz, V / mag, 0.0)
    if not np.any(mag > 0.0):
        return None
    return axis.quiver(
        Xs,
        Ys,
        U,
        V,
        angles="xy",
        scale_units="xy",
        scale=scale,
        color=color,
        width=0.003,
        alpha=0.88,
    )


def _place_field_quiver_key(axis, quiver, mode: str, vector_ref: float, color: str = "white") -> None:
    if quiver is None:
        return
    label = f"|B|={vector_ref:.2f}" if mode == "magnitude" else "direction only"
    axis.quiverkey(
        quiver,
        0.60,
        0.08,
        max(vector_ref, 1.0e-12),
        label,
        labelpos="E",
        coordinates="axes",
        labelcolor=color,
    )


def _render_field_scalar_panels(
    plt,
    sampled_times: list[float],
    extent: tuple[float, float, float, float],
    frames: list[dict[str, np.ndarray]],
    output_path: Path,
) -> None:
    panel_specs = [
        ("rho", "rho", "magma", None),
        ("cme_fraction", "cme_fraction", "viridis", (0.0, 1.0)),
        ("Vx", "Vx", "coolwarm", None),
        ("|B|", "bmag", "cividis", None),
    ]
    ncols = len(sampled_times)
    fig, axes = plt.subplots(len(panel_specs), ncols, figsize=(4.0 * ncols, 12.6), constrained_layout=True, squeeze=False)
    images = []
    for row_idx, (label, field_name, cmap, fixed_limits) in enumerate(panel_specs):
        vmin, vmax = fixed_limits if fixed_limits is not None else _field_panel_limits(frames, field_name)
        image = None
        for col_idx, sample_time in enumerate(sampled_times):
            image = axes[row_idx, col_idx].imshow(
                frames[col_idx][field_name],
                origin="lower",
                extent=extent,
                aspect="equal",
                cmap=cmap,
                vmin=vmin,
                vmax=vmax,
            )
            axes[row_idx, col_idx].set_title(f"{label}, t={sample_time:.2f}")
            axes[row_idx, col_idx].set_xlabel("x")
            axes[row_idx, col_idx].set_ylabel("y")
        images.append((image, label))

    for row_idx, (image, label) in enumerate(images):
        fig.colorbar(image, ax=axes[row_idx, :], shrink=0.92, label=label)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def _render_field_vector_panels(
    plt,
    sampled_times: list[float],
    extent: tuple[float, float, float, float],
    frames: list[dict[str, np.ndarray]],
    output_path: Path,
) -> None:
    stride = _field_vector_stride(frames[0]["Bx"].shape)
    direction_scale, _ = _field_quiver_scale(frames, extent, stride, "direction")
    magnitude_scale, magnitude_ref = _field_quiver_scale(frames, extent, stride, "magnitude")
    panel_specs = [
        ("rho", "rho", "magma", "direction", None),
        ("cme_fraction", "cme_fraction", "viridis", "direction", (0.0, 1.0)),
        ("|B|", "bmag", "cividis", "magnitude", None),
    ]
    ncols = len(sampled_times)
    fig, axes = plt.subplots(len(panel_specs), ncols, figsize=(4.0 * ncols, 10.4), constrained_layout=True, squeeze=False)
    images = []
    for row_idx, (label, field_name, cmap, mode, fixed_limits) in enumerate(panel_specs):
        vmin, vmax = fixed_limits if fixed_limits is not None else _field_panel_limits(frames, field_name)
        image = None
        for col_idx, sample_time in enumerate(sampled_times):
            image = axes[row_idx, col_idx].imshow(
                frames[col_idx][field_name],
                origin="lower",
                extent=extent,
                aspect="equal",
                cmap=cmap,
                vmin=vmin,
                vmax=vmax,
            )
            quiver = _draw_field_quiver(
                axes[row_idx, col_idx],
                extent,
                frames[col_idx]["Bx"],
                frames[col_idx]["By"],
                stride,
                direction_scale if mode == "direction" else magnitude_scale,
                mode=mode,
            )
            if col_idx == 0:
                _place_field_quiver_key(
                    axes[row_idx, col_idx],
                    quiver,
                    mode,
                    1.0 if mode == "direction" else magnitude_ref,
                )
            axes[row_idx, col_idx].set_title(f"{label} + B, t={sample_time:.2f}")
            axes[row_idx, col_idx].set_xlabel("x")
            axes[row_idx, col_idx].set_ylabel("y")
        images.append((image, label))

    for row_idx, (image, label) in enumerate(images):
        fig.colorbar(image, ax=axes[row_idx, :], shrink=0.92, label=label)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_field_evolution(
    field_path: Path,
    output_path: Path,
    magnetic_overlay_output_path: Path | None = None,
) -> list[float]:
    plt = _import_pyplot()
    sampled_times, extent, frames = _load_field_plot_frames(field_path)
    _render_field_scalar_panels(plt, sampled_times, extent, frames, output_path)
    if magnetic_overlay_output_path is not None:
        _render_field_vector_panels(plt, sampled_times, extent, frames, magnetic_overlay_output_path)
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
    field_vector_plot = run_dir / "field_evolution_magnetic_vectors.png"
    probe_plot = run_dir / "probe_signals.png"
    peak_plot = run_dir / "probe_peak_maps.png"
    sampled_times = plot_field_evolution(field_path, field_plot, field_vector_plot)
    plot_probe_signals(probe, probe_plot, arrival_time)
    plot_probe_peak_maps(probe, peak_plot)

    manifest = {
        "generated_at": utc_now_iso(),
        "field_snapshot_times": sampled_times,
        "plot_files": {
            "field_evolution": str(field_plot),
            "field_evolution_magnetic_vectors": str(field_vector_plot),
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
    field_vector_plot = run_dir / "field_evolution_magnetic_vectors.png"
    probe_plot = run_dir / "probe_signals.png"
    peak_plot = run_dir / "probe_peak_maps.png"
    expected_plots = [field_plot, field_vector_plot, probe_plot, peak_plot]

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
            "case_id": manifest_row["case_id"],
            "quality_pass": False,
            "split": manifest_row.get("split", COHORT_LABEL),
            "run_dir": str(paths["run_dir"]),
            "command_file": str(paths["command_file"]),
            "log_file": str(paths["log_file"]),
            "parameters_file": str(paths["parameters_file"]),
            "status_file": str(paths["status_file"]),
            "heartbeat_file": str(paths["heartbeat_file"]),
            "field_h5": str(paths["field_h5"]),
            "probe_h5": str(paths["probe_h5"]),
        }
    )
    if record["status"] not in KNOWN_RUN_STATUSES:
        unknown_status = str(record["status"])
        record["status"] = "corrupted"
        record["failure_reason"] = f"unknown_status:{unknown_status}"
        return record

    issues: list[str] = []
    if paths["run_dir"].is_dir() and any(paths["run_dir"].iterdir()):
        solver = _experiment_solver(experiment_dir)
        error = _case_identity_error(manifest_row, paths["parameters_file"], solver)
        if not error and record["parameter_hash"] != manifest_row["parameter_hash"]:
            error = "parameter_hash_mismatch"
        if not error and record["solver_sha256"] and record["solver_sha256"] != solver:
            error = "solver_sha256_mismatch"
        if error:
            record["status"] = "corrupted" if error == "invalid_parameters_json" else "stale"
            record["failure_reason"] = error
            return record
        record["solver_sha256"] = solver

    log_path = Path(record["log_file"])
    record["completion_fraction"] = _parse_completion_fraction_from_log(
        log_path,
        float(record["final_time_target"]),
    )
    record["max_avg_abs_divB"] = _parse_max_divb_from_log(log_path)

    prior_status = str(record["status"])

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
        record["failure_reason"] = ""
        if exit_code_is_set and exit_code_value is not None and exit_code_value != 0:
            record["status"] = "failed"
            record["quality_pass"] = False
            record["failure_reason"] = f"exit_code_{exit_code_value}"
            return record
        if not record["finished_at"] and not exit_code_is_set and (not field_exists or not probe_exists):
            return record

    if not field_exists and not probe_exists:
        if prior_status in MONITOR_FAILURE_STATUSES:
            record["status"] = prior_status
            record["quality_pass"] = False
            record["failure_reason"] = record["failure_reason"] or f"{prior_status}_without_complete_outputs"
            return record
        if exit_code_is_set and exit_code_value is not None and exit_code_value != 0:
            record["status"] = "failed"
            record["quality_pass"] = False
            record["failure_reason"] = f"exit_code_{exit_code_value}"
            return record
        record["status"] = "pending" if not record["started_at"] else "incomplete"
        record["failure_reason"] = "" if record["status"] == "pending" else "missing_outputs"
        return record

    field_deleted_after_postprocess = bool(existing_status.get("field_h5_deleted_after_postprocess", False))

    if not field_exists and probe_exists and field_deleted_after_postprocess and prior_status == "completed":
        if not _retained_field_summary_is_complete(record):
            record["status"] = "corrupted"
            record["quality_pass"] = False
            record["failure_reason"] = "missing_retained_field_summary"
            return record
    elif not field_exists or not probe_exists:
        if prior_status in MONITOR_FAILURE_STATUSES:
            record["status"] = prior_status
            record["quality_pass"] = False
            record["failure_reason"] = record["failure_reason"] or "missing_fields_or_probes"
            return record
        if exit_code_is_set and exit_code_value is not None and exit_code_value != 0:
            record["status"] = "failed"
            record["quality_pass"] = False
            record["failure_reason"] = f"exit_code_{exit_code_value};missing_fields_or_probes"
            return record
        record["status"] = "incomplete"
        record["failure_reason"] = "missing_fields_or_probes"
        return record

    if field_exists:
        try:
            field_summary = summarize_field_file(Path(record["field_h5"]))
        except Exception as exc:  # noqa: BLE001
            if prior_status in MONITOR_FAILURE_STATUSES:
                record["status"] = prior_status
                record["quality_pass"] = False
                record["failure_reason"] = record["failure_reason"] or f"partial_field_output: {exc}"
                return record
            record["status"] = "corrupted"
            record["failure_reason"] = f"field_validation_failed: {exc}"
            return record
    else:
        field_summary = {key: record[key] for key in FIELD_SUMMARY_KEYS}

    try:
        probe_summary = summarize_probe_file(
            Path(record["probe_h5"]), float(DEFAULT_DESIGN_CONFIG["quality_thresholds"]["central_probe_threshold"]),
            expected=manifest_row,
        )
    except Exception as exc:  # noqa: BLE001
        if prior_status in MONITOR_FAILURE_STATUSES:
            record["status"] = prior_status
            record["quality_pass"] = False
            record["failure_reason"] = record["failure_reason"] or f"partial_probe_output: {exc}"
            return record
        record["status"] = "corrupted"
        record["failure_reason"] = f"probe_validation_failed: {exc}"
        return record

    record.update(field_summary)
    record.update(probe_summary)
    record["max_avg_abs_divB"] = _parse_max_divb_from_log(log_path)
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

    if prior_status in MONITOR_FAILURE_STATUSES:
        record["status"] = prior_status
        issues.append(prior_status)
    elif exit_code_is_set and exit_code_value is not None and exit_code_value != 0:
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
        "terminated": int(counts.get("terminated", 0)),
        "stalled": int(counts.get("stalled", 0)),
        "timeout": int(counts.get("timeout", 0)),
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


def summarize_running_case(
    row: Mapping[str, Any],
    experiment_dir: Path,
    *,
    stall_timeout_s: float,
    now: datetime | None = None,
) -> dict[str, Any]:
    now = now or datetime.now(timezone.utc)
    paths = case_run_paths(experiment_dir, str(row["case_id"]))
    heartbeat = read_heartbeat_file(paths["heartbeat_file"])
    last_heartbeat_at = str(heartbeat.get("last_heartbeat_at", ""))
    heartbeat_age_s = math.inf
    if last_heartbeat_at:
        heartbeat_dt = datetime.fromisoformat(last_heartbeat_at.replace("Z", "+00:00"))
        heartbeat_age_s = max(0.0, (now - heartbeat_dt).total_seconds())

    started_at = str(heartbeat.get("started_at", row.get("started_at", "")))
    elapsed_wall_time_s = float(heartbeat.get("elapsed_wall_time_s", math.nan))
    if started_at and not math.isfinite(elapsed_wall_time_s):
        started_dt = datetime.fromisoformat(started_at.replace("Z", "+00:00"))
        elapsed_wall_time_s = max(0.0, (now - started_dt).total_seconds())

    field_size = int(heartbeat.get("field_h5_size_bytes", _safe_file_size(paths["field_h5"])) or 0)
    probe_size = int(heartbeat.get("probe_h5_size_bytes", _safe_file_size(paths["probe_h5"])) or 0)
    log_size = int(heartbeat.get("run_log_size_bytes", _safe_file_size(paths["log_file"])) or 0)
    last_log_line = str(heartbeat.get("last_log_line", "")) or _tail_last_log_line(paths["log_file"])
    latest_time = float(heartbeat.get("inferred_latest_time", math.nan))
    final_time_target = float(heartbeat.get("final_time_target", row.get("final_time_target", math.nan)))
    n_field_snapshots = int(heartbeat.get("inferred_n_field_snapshots", 0) or 0)
    n_probe_samples = int(heartbeat.get("inferred_n_probe_samples", 0) or 0)
    status = str(heartbeat.get("status", row.get("status", "running")))
    progress_state = _heartbeat_progress_state(heartbeat, stall_timeout_s, now=now) if heartbeat else "unknown"

    return {
        "case_id": str(row["case_id"]),
        "pid": heartbeat.get("pid"),
        "elapsed_wall_time_s": elapsed_wall_time_s,
        "heartbeat_age_s": heartbeat_age_s,
        "inferred_latest_time": latest_time,
        "final_time_target": final_time_target,
        "field_h5_size_bytes": field_size,
        "probe_h5_size_bytes": probe_size,
        "run_log_size_bytes": log_size,
        "last_log_line": last_log_line,
        "inferred_n_field_snapshots": n_field_snapshots,
        "inferred_n_probe_samples": n_probe_samples,
        "progress_state": progress_state,
        "status": status,
    }


def format_running_case_line(summary: Mapping[str, Any]) -> str:
    pid = summary.get("pid")
    pid_text = str(pid) if pid not in (None, "", math.nan) else "n/a"
    heartbeat_age_s = float(summary.get("heartbeat_age_s", math.nan))
    heartbeat_age_text = "n/a" if not math.isfinite(heartbeat_age_s) else f"{heartbeat_age_s:.0f}s"
    return (
        f"{summary['case_id']} pid={pid_text} elapsed={float(summary['elapsed_wall_time_s']):.0f}s "
        f"heartbeat_age={heartbeat_age_text} latest_t={_format_optional_float(float(summary['inferred_latest_time']))}/"
        f"{_format_optional_float(float(summary['final_time_target']))} "
        f"field={_format_size_bytes(int(summary['field_h5_size_bytes']))} "
        f"probes={_format_size_bytes(int(summary['probe_h5_size_bytes']))} "
        f"log={_format_size_bytes(int(summary['run_log_size_bytes']))} "
        f"snapshots={int(summary['inferred_n_field_snapshots'])} "
        f"probe_samples={int(summary['inferred_n_probe_samples'])} "
        f"progress={summary['progress_state']} status={summary['status']} "
        f"last_log={str(summary['last_log_line']) or '<none>'}"
    )


def inspect_running_cases(run_index: pd.DataFrame, experiment_dir: Path, *, stall_timeout_s: float) -> list[dict[str, Any]]:
    if run_index.empty:
        return []
    running_rows = run_index[run_index["status"] == "running"]
    return [
        summarize_running_case(row, experiment_dir, stall_timeout_s=stall_timeout_s)
        for row in running_rows.to_dict(orient="records")
    ]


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
    restart_terminated: bool = False,
    restart_stalled: bool = False,
    restart_timeout: bool = False,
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
            allowed_statuses.update(RESUME_ELIGIBLE_STATUSES)
        if restart_failed:
            allowed_statuses.add("failed")
        if restart_terminated:
            allowed_statuses.add("terminated")
        if restart_stalled:
            allowed_statuses.add("stalled")
        if restart_timeout:
            allowed_statuses.add("timeout")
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


def _build_runtime_status_record(
    manifest_row: Mapping[str, Any],
    experiment_dir: Path,
    *,
    status: str,
    started_at: str,
    elapsed_wall_time_s: float,
    exit_code: int | float,
    completion_fraction: float,
    failure_reason: str,
    max_avg_abs_divb: float,
    finished_at: str = "",
) -> dict[str, Any]:
    record = build_pending_record(manifest_row, experiment_dir)
    record.update(
        {
            "status": status,
            "started_at": started_at,
            "finished_at": finished_at,
            "wall_time_s": float(elapsed_wall_time_s),
            "exit_code": exit_code,
            "completion_fraction": float(completion_fraction),
            "failure_reason": failure_reason,
            "max_avg_abs_divB": max_avg_abs_divb,
        }
    )
    return record


def _drain_process_output(
    master_fd: int,
    log_handle,
    stream_state: dict[str, Any],
    *,
    drain_all: bool = False,
) -> bool:
    had_data = False
    while True:
        if not drain_all:
            ready, _, _ = select.select([master_fd], [], [], 0.0)
            if master_fd not in ready:
                break
        try:
            chunk = os.read(master_fd, 65536)
        except OSError:
            break
        if not chunk:
            break
        had_data = True
        log_handle.write(chunk)
        log_handle.flush()
        stream_state["run_log_size_bytes"] += len(chunk)
        text = stream_state["decoder"].decode(chunk)
        if not text:
            if not drain_all:
                break
            continue

        combined = stream_state["line_buffer"] + text
        if combined.endswith("\n") or combined.endswith("\r"):
            lines = combined.splitlines()
            stream_state["line_buffer"] = ""
        else:
            split_lines = combined.splitlines()
            if combined:
                stream_state["line_buffer"] = split_lines.pop() if split_lines else combined
                lines = split_lines
            else:
                lines = []

        for line in lines:
            stripped = line.strip()
            if not stripped:
                continue
            stream_state["last_log_line"] = stripped
            latest_time = _extract_latest_time_from_text(stripped)
            if math.isfinite(latest_time):
                stream_state["latest_log_time"] = latest_time
            divb_matches = [float(match.replace("D", "E")) for match in DIVB_PATTERN.findall(stripped)]
            if divb_matches:
                stream_state["max_avg_abs_divb"] = max(stream_state["max_avg_abs_divb"], max(divb_matches))
        if not drain_all:
            break
    return had_data


def format_live_heartbeat_line(heartbeat_payload: Mapping[str, Any]) -> str:
    return (
        f"{heartbeat_payload['case_id']} elapsed={float(heartbeat_payload['elapsed_wall_time_s']):.0f}s "
        f"log={_format_size_bytes(int(heartbeat_payload['run_log_size_bytes']))} "
        f"field={_format_size_bytes(int(heartbeat_payload['field_h5_size_bytes']))} "
        f"probes={_format_size_bytes(int(heartbeat_payload['probe_h5_size_bytes']))} "
        f"latest_t={_format_optional_float(float(heartbeat_payload['inferred_latest_time']))}/"
        f"{_format_optional_float(float(heartbeat_payload['final_time_target']))} "
        f"snapshots={int(heartbeat_payload['inferred_n_field_snapshots'])} "
        f"probe_samples={int(heartbeat_payload['inferred_n_probe_samples'])} "
        f"status={heartbeat_payload['status']}"
    )


def execute_case_worker(
    repo_path: Path,
    experiment_dir: Path,
    manifest_row: Mapping[str, Any],
    stale_after_hours: float,
    monitor_options: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    monitor_options = dict(monitor_options or {})
    heartbeat_interval_s = max(float(monitor_options.get("heartbeat_interval_s", DEFAULT_HEARTBEAT_INTERVAL_S)), 0.1)
    hdf5_check_interval_s = float(monitor_options.get("hdf5_check_interval_s", DEFAULT_HDF5_CHECK_INTERVAL_S))
    stall_timeout_s = max(float(monitor_options.get("stall_timeout_s", DEFAULT_STALL_TIMEOUT_S) or 0.0), 0.0)
    max_runtime_s = monitor_options.get("max_runtime_s")
    max_runtime_s = None if max_runtime_s in (None, "", 0, 0.0) else max(float(max_runtime_s), 0.0)
    live_log = bool(monitor_options.get("live_log", False))
    delete_field_h5_after_postprocess = bool(monitor_options.get("delete_field_h5_after_postprocess", False))
    termination_grace_period_s = max(
        float(monitor_options.get("termination_grace_period_s", DEFAULT_TERMINATION_GRACE_PERIOD_S)),
        1.0,
    )

    paths = case_run_paths(experiment_dir, str(manifest_row["case_id"]))
    command = build_chimera_command(repo_path, manifest_row, paths["run_dir"])
    solver = _bind_case_solver(experiment_dir, manifest_row, Path(command[0]))
    manifest_row = {**manifest_row, "solver_sha256": solver}
    paths["run_dir"].mkdir(parents=True, exist_ok=True)
    command_text = shlex.join(command)
    parameters_payload = build_parameter_payload(manifest_row)
    write_text_atomic(paths["command_file"], command_text + "\n")
    write_json_atomic(paths["parameters_file"], parameters_payload)

    started_at = utc_now_iso()
    running_record = _build_runtime_status_record(
        manifest_row,
        experiment_dir,
        status="running",
        started_at=started_at,
        elapsed_wall_time_s=0.0,
        exit_code=math.nan,
        completion_fraction=0.0,
        failure_reason="",
        max_avg_abs_divb=math.nan,
    )
    persist_status_record(paths["status_file"], running_record, experiment_dir)

    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "1")
    start_monotonic = time.monotonic()
    final_status_override: str | None = None
    final_failure_reason = ""
    process: subprocess.Popen[bytes] | None = None
    keyboard_interrupt = False
    last_progress_at = started_at
    last_signature: tuple[Any, ...] | None = None
    hdf5_cache = infer_partial_hdf5_progress(paths["field_h5"], paths["probe_h5"])
    stream_state: dict[str, Any] = {
        "decoder": codecs.getincrementaldecoder("utf-8")("replace"),
        "line_buffer": "",
        "last_log_line": "",
        "latest_log_time": math.nan,
        "max_avg_abs_divb": math.nan,
        "run_log_size_bytes": 0,
    }
    master_fd, slave_fd = pty.openpty()

    try:
        with paths["log_file"].open("wb", buffering=0) as log_handle:
            process = subprocess.Popen(
                command,
                cwd=str(repo_path),
                stdout=slave_fd,
                stderr=slave_fd,
                stdin=subprocess.DEVNULL,
                env=env,
            )
            os.close(slave_fd)
            slave_fd = -1

            initial_heartbeat = build_heartbeat_payload(
                case_id=str(manifest_row["case_id"]),
                pid=process.pid,
                started_at=started_at,
                command=command_text,
                log_file=paths["log_file"],
                field_h5=paths["field_h5"],
                probe_h5=paths["probe_h5"],
                final_time_target=float(manifest_row["t_final"]),
                status="running",
                elapsed_wall_time_s=0.0,
                last_heartbeat_at=started_at,
                run_log_size_bytes=0,
                last_log_line="",
                inferred_latest_time=math.nan,
                inferred_n_field_snapshots=int(hdf5_cache["inferred_n_field_snapshots"]),
                inferred_n_probe_samples=int(hdf5_cache["inferred_n_probe_samples"]),
                field_h5_size_bytes=int(hdf5_cache["field_h5_size_bytes"]),
                probe_h5_size_bytes=int(hdf5_cache["probe_h5_size_bytes"]),
                last_progress_at=started_at,
            )
            last_signature, last_progress_at, _ = advance_progress_state(None, started_at, initial_heartbeat, started_at)
            initial_heartbeat["last_progress_at"] = last_progress_at
            write_heartbeat_file(paths["heartbeat_file"], initial_heartbeat)

            next_heartbeat_at = start_monotonic + heartbeat_interval_s
            next_hdf5_check_at = start_monotonic + max(hdf5_check_interval_s, 0.1)

            while True:
                loop_now = time.monotonic()
                timeout_s = max(0.0, min(0.25, next_heartbeat_at - loop_now))
                ready, _, _ = select.select([master_fd], [], [], timeout_s)
                if master_fd in ready:
                    _drain_process_output(master_fd, log_handle, stream_state)

                loop_now = time.monotonic()
                if hdf5_check_interval_s <= 0.0 or loop_now >= next_hdf5_check_at:
                    hdf5_cache = infer_partial_hdf5_progress(paths["field_h5"], paths["probe_h5"])
                    next_hdf5_check_at = loop_now + max(hdf5_check_interval_s, 0.1)
                else:
                    hdf5_cache["field_h5_size_bytes"] = _safe_file_size(paths["field_h5"])
                    hdf5_cache["probe_h5_size_bytes"] = _safe_file_size(paths["probe_h5"])

                process_returncode = process.poll()
                should_emit_heartbeat = loop_now >= next_heartbeat_at or process_returncode is not None
                if should_emit_heartbeat:
                    heartbeat_at = utc_now_iso()
                    latest_time_candidates = [
                        float(stream_state["latest_log_time"]),
                        float(hdf5_cache.get("inferred_latest_time", math.nan)),
                    ]
                    finite_latest = [value for value in latest_time_candidates if math.isfinite(value)]
                    inferred_latest_time = max(finite_latest) if finite_latest else math.nan
                    candidate_heartbeat = build_heartbeat_payload(
                        case_id=str(manifest_row["case_id"]),
                        pid=process.pid,
                        started_at=started_at,
                        command=command_text,
                        log_file=paths["log_file"],
                        field_h5=paths["field_h5"],
                        probe_h5=paths["probe_h5"],
                        final_time_target=float(manifest_row["t_final"]),
                        status="running",
                        elapsed_wall_time_s=loop_now - start_monotonic,
                        last_heartbeat_at=heartbeat_at,
                        run_log_size_bytes=int(stream_state["run_log_size_bytes"]),
                        last_log_line=str(stream_state["last_log_line"] or stream_state["line_buffer"].strip()),
                        inferred_latest_time=inferred_latest_time,
                        inferred_n_field_snapshots=int(hdf5_cache["inferred_n_field_snapshots"]),
                        inferred_n_probe_samples=int(hdf5_cache["inferred_n_probe_samples"]),
                        field_h5_size_bytes=int(hdf5_cache["field_h5_size_bytes"]),
                        probe_h5_size_bytes=int(hdf5_cache["probe_h5_size_bytes"]),
                        last_progress_at=last_progress_at,
                    )
                    last_signature, last_progress_at, _ = advance_progress_state(
                        last_signature,
                        last_progress_at,
                        candidate_heartbeat,
                        heartbeat_at,
                    )
                    heartbeat_payload = build_heartbeat_payload(
                        case_id=str(manifest_row["case_id"]),
                        pid=process.pid,
                        started_at=started_at,
                        command=command_text,
                        log_file=paths["log_file"],
                        field_h5=paths["field_h5"],
                        probe_h5=paths["probe_h5"],
                        final_time_target=float(manifest_row["t_final"]),
                        status="running",
                        elapsed_wall_time_s=loop_now - start_monotonic,
                        last_heartbeat_at=heartbeat_at,
                        run_log_size_bytes=int(stream_state["run_log_size_bytes"]),
                        last_log_line=str(stream_state["last_log_line"] or stream_state["line_buffer"].strip()),
                        inferred_latest_time=inferred_latest_time,
                        inferred_n_field_snapshots=int(hdf5_cache["inferred_n_field_snapshots"]),
                        inferred_n_probe_samples=int(hdf5_cache["inferred_n_probe_samples"]),
                        field_h5_size_bytes=int(hdf5_cache["field_h5_size_bytes"]),
                        probe_h5_size_bytes=int(hdf5_cache["probe_h5_size_bytes"]),
                        last_progress_at=last_progress_at,
                    )

                    if max_runtime_s is not None and heartbeat_payload["elapsed_wall_time_s"] > max_runtime_s:
                        final_status_override = "timeout"
                        final_failure_reason = f"max_runtime_exceeded:{int(max_runtime_s)}s"
                    elif stall_timeout_s > 0.0 and float(heartbeat_payload["progress_age_s"]) > stall_timeout_s:
                        final_status_override = "stalled"
                        final_failure_reason = f"no_progress_for:{int(stall_timeout_s)}s"

                    if final_status_override is not None:
                        heartbeat_payload["status"] = final_status_override
                        heartbeat_payload["progress_active"] = False
                        provisional_record = _build_runtime_status_record(
                            manifest_row,
                            experiment_dir,
                            status=final_status_override,
                            started_at=started_at,
                            elapsed_wall_time_s=float(heartbeat_payload["elapsed_wall_time_s"]),
                            exit_code=math.nan,
                            completion_fraction=min(
                                1.0,
                                max(
                                    0.0,
                                    float(heartbeat_payload["inferred_latest_time"]) / max(float(manifest_row["t_final"]), 1.0e-12),
                                ),
                            )
                            if math.isfinite(float(heartbeat_payload["inferred_latest_time"]))
                            else 0.0,
                            failure_reason=final_failure_reason,
                            max_avg_abs_divb=float(stream_state["max_avg_abs_divb"]),
                        )
                        persist_status_record(paths["status_file"], provisional_record, experiment_dir)

                    write_heartbeat_file(paths["heartbeat_file"], heartbeat_payload)
                    if live_log:
                        print(format_live_heartbeat_line(heartbeat_payload), flush=True)
                    next_heartbeat_at = loop_now + heartbeat_interval_s

                if final_status_override is not None:
                    if process.poll() is None:
                        process.terminate()
                        deadline = time.monotonic() + termination_grace_period_s
                        while process.poll() is None and time.monotonic() < deadline:
                            _drain_process_output(master_fd, log_handle, stream_state, drain_all=True)
                            time.sleep(0.1)
                        if process.poll() is None:
                            process.kill()
                    _drain_process_output(master_fd, log_handle, stream_state, drain_all=True)
                    break

                if process_returncode is not None:
                    _drain_process_output(master_fd, log_handle, stream_state, drain_all=True)
                    break
    except KeyboardInterrupt:
        keyboard_interrupt = True
        final_status_override = "terminated"
        final_failure_reason = "terminated_by_user_interrupt"
        if process is not None and process.poll() is None:
            process.terminate()
            deadline = time.monotonic() + termination_grace_period_s
            while process.poll() is None and time.monotonic() < deadline:
                time.sleep(0.1)
            if process.poll() is None:
                process.kill()
    finally:
        if slave_fd != -1:
            os.close(slave_fd)
        os.close(master_fd)

    elapsed = time.monotonic() - start_monotonic
    finished_at = utc_now_iso()
    returncode = process.wait() if process is not None else 130

    if final_status_override is not None:
        provisional_record = _build_runtime_status_record(
            manifest_row,
            experiment_dir,
            status=final_status_override,
            started_at=started_at,
            elapsed_wall_time_s=elapsed,
            exit_code=returncode,
            completion_fraction=min(
                1.0,
                max(0.0, float(stream_state["latest_log_time"]) / max(float(manifest_row["t_final"]), 1.0e-12)),
            )
            if math.isfinite(float(stream_state["latest_log_time"]))
            else 0.0,
            failure_reason=final_failure_reason,
            max_avg_abs_divb=float(stream_state["max_avg_abs_divb"]),
            finished_at=finished_at,
        )
        persist_status_record(paths["status_file"], provisional_record, experiment_dir)

    completed_record = validate_run(
        manifest_row,
        experiment_dir,
        stale_after_hours=stale_after_hours,
        overrides={
            "started_at": started_at,
            "finished_at": finished_at,
            "wall_time_s": elapsed,
            "exit_code": returncode,
        },
    )
    if Path(completed_record["field_h5"]).exists() and Path(completed_record["probe_h5"]).exists():
        try:
            completed_record.update(generate_case_visualizations(completed_record))
        except Exception as exc:  # noqa: BLE001
            error_path = paths["run_dir"] / "plot_generation_error.txt"
            write_text_atomic(error_path, f"{type(exc).__name__}: {exc}\n")
            completed_record["plot_generation_error"] = str(error_path)
    if (
        delete_field_h5_after_postprocess
        and completed_record["status"] == "completed"
        and "plot_generation_error" not in completed_record
        and Path(completed_record["field_h5"]).exists()
    ):
        field_path = Path(completed_record["field_h5"])
        completed_record["field_h5_retained"] = False
        completed_record["field_h5_deleted_after_postprocess"] = True
        completed_record["field_h5_deleted_at"] = finished_at
        completed_record["field_h5_size_bytes_before_deletion"] = field_path.stat().st_size
        field_path.unlink()
    elif Path(completed_record["field_h5"]).exists():
        completed_record["field_h5_retained"] = True
        completed_record["field_h5_deleted_after_postprocess"] = False
    hdf5_cache = infer_partial_hdf5_progress(paths["field_h5"], paths["probe_h5"])
    latest_time_candidates = [
        float(stream_state["latest_log_time"]),
        float(hdf5_cache.get("inferred_latest_time", math.nan)),
        float(completed_record.get("final_time_reached", math.nan)),
    ]
    finite_latest = [value for value in latest_time_candidates if math.isfinite(value)]
    final_inferred_latest_time = max(finite_latest) if finite_latest else math.nan
    final_heartbeat = build_heartbeat_payload(
        case_id=str(manifest_row["case_id"]),
        pid=process.pid if process is not None else None,
        started_at=started_at,
        command=command_text,
        log_file=paths["log_file"],
        field_h5=paths["field_h5"],
        probe_h5=paths["probe_h5"],
        final_time_target=float(manifest_row["t_final"]),
        status=str(completed_record["status"]),
        elapsed_wall_time_s=elapsed,
        last_heartbeat_at=finished_at,
        run_log_size_bytes=int(stream_state["run_log_size_bytes"]),
        last_log_line=str(stream_state["last_log_line"] or stream_state["line_buffer"].strip()),
        inferred_latest_time=final_inferred_latest_time,
        inferred_n_field_snapshots=int(hdf5_cache["inferred_n_field_snapshots"]),
        inferred_n_probe_samples=int(hdf5_cache["inferred_n_probe_samples"]),
        field_h5_size_bytes=int(hdf5_cache["field_h5_size_bytes"]),
        probe_h5_size_bytes=int(hdf5_cache["probe_h5_size_bytes"]),
        last_progress_at=last_progress_at,
    )
    final_heartbeat["progress_active"] = False
    write_heartbeat_file(paths["heartbeat_file"], final_heartbeat)
    persist_status_record(paths["status_file"], completed_record, experiment_dir)
    if keyboard_interrupt:
        raise KeyboardInterrupt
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
    probe = read_probe_file(Path(run_record["probe_h5"]), expected=run_record)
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
    ny, nx = rho.shape
    x = domain_min + (np.arange(nx, dtype=np.float64) + 0.5) * dx
    y = domain_min + (np.arange(ny, dtype=np.float64) + 0.5) * dx
    centroid_x = float((q_cme * x[None, :]).sum() * dx * dx / total)
    centroid_y = float((q_cme * y[:, None]).sum() * dx * dx / total)
    return total, centroid_x, centroid_y


def run_resolution_pilot(config: Mapping[str, Any], output_root: Path, repo_path: Path) -> pd.DataFrame:
    pilot_df = build_pilot_cases_table(config)
    comparison_times = np.array(config["pilot"]["comparison_times"], dtype=np.float64)
    quality = config["quality_thresholds"]
    rows: list[dict[str, Any]] = []
    pilot_experiment_dir = output_root / "pilot"
    check_experiment_identity(
        pilot_df, pilot_experiment_dir, load_run_index(pilot_experiment_dir / "run_index.csv"), repo_path / "chimera"
    )

    for row in pilot_df.to_dict(orient="records"):
        case_paths = case_run_paths(pilot_experiment_dir, row["case_id"])
        if case_paths["field_h5"].exists() and case_paths["probe_h5"].exists() and case_paths["parameters_file"].exists():
            result = validate_run(row, pilot_experiment_dir, stale_after_hours=float(config["stale_after_hours"]))
        else:
            result = execute_case_worker(repo_path, pilot_experiment_dir, row, stale_after_hours=float(config["stale_after_hours"]))
        if result["status"] != "completed":
            raise ValueError(f"Cannot compare {row['case_id']} with status {result['status']}: {result['failure_reason']}")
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
                "solver_sha256": result["solver_sha256"],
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
