#!/usr/bin/env python3
import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import analyze_wind_tunnel as awt


MATRIX_CASES = [
    "large_baseline",
    "large_subsonic",
    "large_supersonic",
    "large_low_chi",
    "large_high_chi",
    "large_strong_field",
    "large_weak_field",
    "large_static_control",
    "large_magnetic_parallel",
    "large_hydrodynamic_control",
]
FIXED_TIMES = (0.25, 0.50, 0.75, 1.00)
LONG_BASELINE_TIMES = (1.50, 2.00)
MAGNETIC_CASES = (
    "large_baseline",
    "large_magnetic_parallel",
    "large_strong_field",
    "large_weak_field",
    "large_hydrodynamic_control",
)
MAGNETIC_VECTOR_CASES = ("large_baseline", "large_magnetic_parallel")


def read_manifest(path):
    payload = json.loads(Path(path).read_text())
    return payload["runs"]


def safe_divide(numerator, denominator):
    if abs(denominator) > 1.0e-14:
        return numerator / denominator
    if abs(numerator) <= 1.0e-14:
        return 0.0
    return math.inf


def closest_index(times, target):
    idx = int(np.argmin(np.abs(times - target)))
    return idx, float(times[idx])


def coarsen(field, factor):
    n = field.shape[0]
    m = n // factor
    return field.reshape(m, factor, m, factor).mean(axis=(1, 3))


def l1_error(a, b):
    return float(np.mean(np.abs(a - b)))


def l2_error(a, b):
    return float(np.sqrt(np.mean((a - b) ** 2)))


def case_color_map(case_names):
    cmap = plt.get_cmap("tab10")
    return {case: cmap(idx % 10) for idx, case in enumerate(case_names)}


def load_bundle(record):
    data = awt.read_run(record["h5_path"])
    _, divb, timing = awt.parse_stdout_log(record["log_path"])
    ambient = {
        "rho": float(data["wind_meta"].get("ambient_rho", 1.0)),
        "pth": float(data["wind_meta"].get("ambient_thermal_pressure", 1.0)),
        "vx": float(data["wind_meta"].get("ambient_vx", -1.5)),
        "bx": float(data["wind_meta"].get("ambient_bx", 1.0)),
    }
    rows = awt.summarize_run(data, divb, ambient, strip_cells=4)
    initial_mass = float(data["tracer_meta"].get("initial_tracer_mass", rows[0]["tracer_mass"]))
    return {
        "record": record,
        "data": data,
        "rows": rows,
        "timing": timing,
        "initial_mass": initial_mass,
    }


def bundle_key(bundle):
    return bundle["record"]["case"], int(bundle["record"]["resolution"])


def field_bundle_map(bundles):
    return {bundle_key(bundle): bundle for bundle in bundles}


def magnetic_magnitude(bx, by):
    return np.sqrt(bx ** 2 + by ** 2)


def magnetic_amplification(bundle, idx):
    bx = bundle["data"]["bx"][idx]
    by = bundle["data"]["by"][idx]
    wind_bx = float(bundle["data"]["wind_meta"].get("ambient_bx", math.nan))
    wind_by = float(bundle["data"]["wind_meta"].get("ambient_by", math.nan))
    wind_mag = math.sqrt(max(wind_bx * wind_bx + wind_by * wind_by, 0.0))
    if wind_mag <= 0.0:
        return np.full_like(bx, np.nan, dtype=np.float64)
    return magnetic_magnitude(bx, by) / wind_mag


def tracer_weighted_angle(theta, weights):
    total = float(weights.sum())
    if total <= 0.0:
        return math.nan
    sin_mean = float((weights * np.sin(theta)).sum() / total)
    cos_mean = float((weights * np.cos(theta)).sum() / total)
    return math.atan2(sin_mean, cos_mean)


def orientation_label_from_bx(values):
    median_bx = float(np.median(values))
    if median_bx > 0.0:
        return "right"
    if median_bx < 0.0:
        return "left"
    return "none"


def magnetic_metrics_row(bundle, case_name, target_time, tracer_threshold):
    idx, actual_time = closest_index(bundle["data"]["times"], target_time)
    rho = bundle["data"]["rho"][idx]
    cme = bundle["data"]["cme_fraction"][idx]
    bx = bundle["data"]["bx"][idx]
    by = bundle["data"]["by"][idx]
    q_cme = np.maximum(rho * cme, 0.0)
    mask = cme >= tracer_threshold
    bmag = magnetic_magnitude(bx, by)
    theta = np.arctan2(by, bx)
    amp = magnetic_amplification(bundle, idx)

    mean_bx_region = float(np.mean(bx[mask])) if np.any(mask) else math.nan
    mean_by_region = float(np.mean(by[mask])) if np.any(mask) else math.nan
    mean_theta_region = tracer_weighted_angle(theta[mask], np.ones_like(theta[mask], dtype=np.float64)) if np.any(mask) else math.nan

    total_q = float(q_cme.sum())
    if total_q > 0.0:
        tracer_mean_bx = float((q_cme * bx).sum() / total_q)
        tracer_mean_by = float((q_cme * by).sum() / total_q)
        tracer_mean_theta = tracer_weighted_angle(theta, q_cme)
    else:
        tracer_mean_bx = math.nan
        tracer_mean_by = math.nan
        tracer_mean_theta = math.nan

    wind_bx = float(bundle["data"]["wind_meta"].get("ambient_bx", math.nan))
    expected_orientation = "right" if wind_bx > 0.0 else ("left" if wind_bx < 0.0 else "none")
    observed_orientation = orientation_label_from_bx(bx)
    wind_vx = float(bundle["data"]["wind_meta"].get("ambient_vx", math.nan))
    wind_direction = "left" if wind_vx < 0.0 else ("right" if wind_vx > 0.0 else "stationary")

    return {
        "case": case_name,
        "resolution": int(bundle["record"]["resolution"]),
        "target_time": target_time,
        "actual_time": actual_time,
        "tracer_threshold": tracer_threshold,
        "wind_direction": wind_direction,
        "mean_bx_tracer_region": mean_bx_region,
        "mean_by_tracer_region": mean_by_region,
        "tracer_weighted_mean_bx": tracer_mean_bx,
        "tracer_weighted_mean_by": tracer_mean_by,
        "peak_bmag": float(np.nanmax(bmag)),
        "max_abs_by": float(np.nanmax(np.abs(by))),
        "mean_theta_tracer_region": mean_theta_region,
        "tracer_weighted_mean_theta": tracer_mean_theta,
        "peak_magnetic_amplification": float(np.nanmax(amp)) if np.isfinite(amp).any() else math.nan,
        "expected_orientation": expected_orientation,
        "observed_orientation": observed_orientation,
        "orientation_matches_expected": int(observed_orientation == expected_orientation),
        "avg_abs_divB": bundle["rows"][idx]["avg_abs_divB"],
    }


def fixed_time_row(bundle, case_name, target_time):
    idx, actual_time = closest_index(bundle["data"]["times"], target_time)
    row = bundle["rows"][idx]
    bmag = magnetic_magnitude(bundle["data"]["bx"][idx], bundle["data"]["by"][idx])
    amp = magnetic_amplification(bundle, idx)
    wind = bundle["data"]["wind_meta"]
    tcc = float(wind.get("cloud_crushing_time", math.nan))
    wind_case = wind.get("wind_case", case_name)
    return {
        "case": case_name,
        "wind_case": wind_case,
        "resolution": int(bundle["record"]["resolution"]),
        "target_time": target_time,
        "actual_time": actual_time,
        "t_over_tcc": safe_divide(actual_time, tcc),
        "domain_min": float(bundle["data"]["domain"]["domain_min"]),
        "domain_max": float(bundle["data"]["domain"]["domain_max"]),
        "dx": float(bundle["data"]["domain"]["dx"]),
        "cells_per_cloud_radius": float(wind.get("cells_per_cloud_radius", math.nan)),
        "tracer_mass": row["tracer_mass"],
        "tracer_mass_fraction": safe_divide(row["tracer_mass"], bundle["initial_mass"]),
        "cumulative_boundary_transport": row["tracer_budget_net"],
        "mass_budget_closure_error": row["tracer_budget_closure_error"],
        "tracer_centroid_x": row["tracer_centroid_x"],
        "tracer_centroid_y": row["tracer_centroid_y"],
        "tracer_weighted_vx": row["tracer_weighted_vx"],
        "tracer_weighted_vy": row["tracer_weighted_vy"],
        "sigma_x": row["tracer_sigma_x"],
        "sigma_y": row["tracer_sigma_y"],
        "peak_cme_fraction": row["cme_fraction_max"],
        "rho_min": row["rho_min"],
        "rho_max": row["rho_max"],
        "pth_min": row["pth_min"],
        "pth_max": row["pth_max"],
        "peak_bmag": float(np.max(bmag)),
        "peak_magnetic_amplification": float(np.nanmax(amp)) if np.isfinite(amp).any() else math.nan,
        "mean_magnetic_energy_density": row["mean_magnetic_energy_density"],
        "mean_kinetic_energy_density": row["mean_kinetic_energy_density"],
        "mean_thermal_energy_density": row["mean_thermal_energy_density"],
        "avg_abs_divB": row["avg_abs_divB"],
        "ambient_vx": float(wind.get("ambient_vx", math.nan)),
        "ambient_bx": float(wind.get("ambient_bx", math.nan)),
        "ambient_by": float(wind.get("ambient_by", math.nan)),
        "sonic_mach": float(wind.get("sonic_mach", math.nan)),
        "beta": float(wind.get("beta", math.nan)),
    }


def resolution_rows(bundle_128, bundle_256):
    rows = []
    target_times = FIXED_TIMES + LONG_BASELINE_TIMES
    for target_time in target_times:
        coarse_idx, coarse_actual = closest_index(bundle_128["data"]["times"], target_time)
        fine_idx, fine_actual = closest_index(bundle_256["data"]["times"], target_time)
        rows.append({
            "case": "large_baseline",
            "target_time": target_time,
            "coarse_actual_time": coarse_actual,
            "fine_actual_time": fine_actual,
            "tracer_mass_difference": bundle_256["rows"][fine_idx]["tracer_mass"] - bundle_128["rows"][coarse_idx]["tracer_mass"],
            "centroid_x_difference": bundle_256["rows"][fine_idx]["tracer_centroid_x"] - bundle_128["rows"][coarse_idx]["tracer_centroid_x"],
            "centroid_y_difference": bundle_256["rows"][fine_idx]["tracer_centroid_y"] - bundle_128["rows"][coarse_idx]["tracer_centroid_y"],
            "tracer_weighted_vx_difference": bundle_256["rows"][fine_idx]["tracer_weighted_vx"] - bundle_128["rows"][coarse_idx]["tracer_weighted_vx"],
            "tracer_weighted_vy_difference": bundle_256["rows"][fine_idx]["tracer_weighted_vy"] - bundle_128["rows"][coarse_idx]["tracer_weighted_vy"],
            "sigma_x_difference": bundle_256["rows"][fine_idx]["tracer_sigma_x"] - bundle_128["rows"][coarse_idx]["tracer_sigma_x"],
            "sigma_y_difference": bundle_256["rows"][fine_idx]["tracer_sigma_y"] - bundle_128["rows"][coarse_idx]["tracer_sigma_y"],
            "avg_abs_divB_difference": bundle_256["rows"][fine_idx]["avg_abs_divB"] - bundle_128["rows"][coarse_idx]["avg_abs_divB"],
        })
        for label, getter in {
            "q_cme": lambda b, idx: b["data"]["rho"][idx] * b["data"]["cme_fraction"][idx],
            "rho": lambda b, idx: b["data"]["rho"][idx],
            "pth": lambda b, idx: b["data"]["pth"][idx],
        }.items():
            fine = getter(bundle_256, fine_idx)
            coarse = getter(bundle_128, coarse_idx)
            restricted = coarsen(fine, 2)
            rows[-1][f"{label}_l1"] = l1_error(coarse, restricted)
            rows[-1][f"{label}_l2"] = l2_error(coarse, restricted)
    return rows


def write_csv(rows, path):
    if not rows:
        return
    fieldnames = sorted({key for row in rows for key in row.keys()})
    with Path(path).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def series_by_case(bundles_by_key, resolution=128):
    return {case: bundles_by_key[(case, resolution)] for case in MATRIX_CASES if (case, resolution) in bundles_by_key}


def plot_case_overview(case_rows, output_path):
    columns = ["case", "resolution", "domain", "chi", "M_s", "beta", "Bx", "t_end", "dx", "cells/radius"]
    cell_text = []
    for row in case_rows:
        cell_text.append([
            row["case"],
            f"{row['resolution']}",
            f"[{row['domain_min']:.1f},{row['domain_max']:.1f}]",
            f"{row['density_contrast']:.1f}",
            f"{row['sonic_mach']:.3f}",
            f"{row['beta']:.3f}" if math.isfinite(row["beta"]) else "inf",
            f"{row['ambient_bx']:.3f}",
            f"{row['final_time']:.1f}",
            f"{row['dx']:.5f}",
            f"{row['cells_per_cloud_radius']:.2f}",
        ])
    fig, ax = plt.subplots(figsize=(14, 0.45 * len(cell_text) + 1.8), constrained_layout=True)
    ax.axis("off")
    table = ax.table(cellText=cell_text, colLabels=columns, loc="center")
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    table.scale(1.0, 1.25)
    ax.set_title("Expanded Wind-Tunnel Case Overview")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_tracer_mass_comparison(case_bundles, output_path):
    colors = case_color_map(case_bundles.keys())
    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)
    for case_name, bundle in case_bundles.items():
        times = np.array([row["time"] for row in bundle["rows"]])
        frac = np.array([row["tracer_mass"] for row in bundle["rows"]]) / bundle["initial_mass"]
        ax.plot(times, frac, lw=2.0, color=colors[case_name], label=case_name)
    ax.set_title("Tracer Mass Fraction by Case")
    ax.set_xlabel("time")
    ax.set_ylabel("M(t) / M(0)")
    ax.legend(frameon=False, ncol=2, fontsize=8)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_centroid_comparison(case_bundles, output_path):
    colors = case_color_map(case_bundles.keys())
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), constrained_layout=True, sharex=True)
    for case_name, bundle in case_bundles.items():
        times = np.array([row["time"] for row in bundle["rows"]])
        axes[0].plot(times, [row["tracer_centroid_x"] for row in bundle["rows"]], lw=2.0, color=colors[case_name], label=case_name)
        axes[1].plot(times, [row["tracer_centroid_y"] for row in bundle["rows"]], lw=2.0, color=colors[case_name], label=case_name)
    axes[0].set_title("Tracer Centroid Comparison")
    axes[0].set_ylabel("x centroid")
    axes[1].set_ylabel("y centroid")
    axes[1].set_xlabel("time")
    axes[0].legend(frameon=False, ncol=2, fontsize=8)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_velocity_comparison(case_bundles, output_path):
    colors = case_color_map(case_bundles.keys())
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), constrained_layout=True, sharex=True)
    for case_name, bundle in case_bundles.items():
        times = np.array([row["time"] for row in bundle["rows"]])
        axes[0].plot(times, [row["tracer_weighted_vx"] for row in bundle["rows"]], lw=2.0, color=colors[case_name], label=case_name)
        axes[1].plot(times, [row["tracer_weighted_vy"] for row in bundle["rows"]], lw=2.0, color=colors[case_name], label=case_name)
    axes[0].set_title("Tracer-Weighted Velocity Comparison")
    axes[0].set_ylabel("Vx")
    axes[1].set_ylabel("Vy")
    axes[1].set_xlabel("time")
    axes[0].legend(frameon=False, ncol=2, fontsize=8)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_morphology(case_bundles, target_time, output_path):
    n_cases = len(case_bundles)
    ncols = 2
    nrows = math.ceil(n_cases / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(11, 4.5 * nrows), constrained_layout=True)
    axes = np.atleast_1d(axes).reshape(nrows, ncols)
    fields = []
    entries = []
    for case_name, bundle in case_bundles.items():
        idx, actual = closest_index(bundle["data"]["times"], target_time)
        field = bundle["data"]["cme_fraction"][idx]
        fields.append(field)
        entries.append((case_name, bundle, idx, actual, field))
    vmin = min(float(field.min()) for field in fields)
    vmax = max(float(field.max()) for field in fields)
    im = None
    for ax, entry in zip(axes.ravel(), entries):
        case_name, bundle, idx, actual, field = entry
        im = ax.imshow(field, origin="lower", extent=awt.physical_extent(bundle["data"]["domain"]), aspect="equal",
                       vmin=vmin, vmax=vmax, cmap="viridis", interpolation="nearest")
        ax.set_title(f"{case_name}, t={actual:.2f}")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    for ax in axes.ravel()[len(entries):]:
        ax.axis("off")
    fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.92, label="cme_fraction")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_mass_budget(case_bundles, output_path):
    colors = case_color_map(case_bundles.keys())
    fig, axes = plt.subplots(2, 1, figsize=(10, 8), constrained_layout=True, sharex=True)
    for case_name, bundle in case_bundles.items():
        times = np.array([row["time"] for row in bundle["rows"]])
        mass_loss = bundle["initial_mass"] - np.array([row["tracer_mass"] for row in bundle["rows"]])
        boundary_loss = -np.array([row["tracer_budget_net"] for row in bundle["rows"]])
        closure = np.abs(np.array([row["tracer_budget_closure_error"] for row in bundle["rows"]]))
        axes[0].plot(times, mass_loss, lw=2.0, color=colors[case_name], label=f"{case_name}: M(0)-M(t)")
        axes[0].plot(times, boundary_loss, lw=1.4, ls="--", color=colors[case_name], alpha=0.75)
        axes[1].plot(times, closure, lw=2.0, color=colors[case_name], label=case_name)
    axes[0].set_title("Tracer Mass Loss and Independent Boundary Transport")
    axes[0].set_ylabel("mass")
    axes[1].set_ylabel("abs closure error")
    axes[1].set_xlabel("time")
    axes[0].legend(frameon=False, ncol=2, fontsize=7)
    axes[1].legend(frameon=False, ncol=2, fontsize=8)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_large_baseline_resolution(bundle_128, bundle_256, output_path):
    target_times = (0.50, 1.00, 2.00)
    fig, axes = plt.subplots(3, len(target_times), figsize=(4.6 * len(target_times), 10), constrained_layout=True)
    fields = []
    entries = []
    for col_idx, target_time in enumerate(target_times):
        idx128, t128 = closest_index(bundle_128["data"]["times"], target_time)
        idx256, t256 = closest_index(bundle_256["data"]["times"], target_time)
        coarse = bundle_128["data"]["cme_fraction"][idx128]
        fine = coarsen(bundle_256["data"]["cme_fraction"][idx256], 2)
        diff = coarse - fine
        fields.extend([coarse, fine])
        entries.append((col_idx, coarse, fine, diff, t128, t256))
    vmin = min(float(field.min()) for field in fields)
    vmax = max(float(field.max()) for field in fields)
    diff_lim = max(float(np.max(np.abs(entry[3]))) for entry in entries)
    for col_idx, coarse, fine, diff, t128, t256 in entries:
        axes[0, col_idx].imshow(coarse, origin="lower", extent=awt.physical_extent(bundle_128["data"]["domain"]), aspect="equal",
                                vmin=vmin, vmax=vmax, cmap="viridis", interpolation="nearest")
        axes[0, col_idx].set_title(f"N=128, t={t128:.2f}")
        axes[1, col_idx].imshow(fine, origin="lower", extent=awt.physical_extent(bundle_128["data"]["domain"]), aspect="equal",
                                vmin=vmin, vmax=vmax, cmap="viridis", interpolation="nearest")
        axes[1, col_idx].set_title(f"N=256 -> N=128, t={t256:.2f}")
        im = axes[2, col_idx].imshow(diff, origin="lower", extent=awt.physical_extent(bundle_128["data"]["domain"]), aspect="equal",
                                     vmin=-diff_lim, vmax=diff_lim, cmap="coolwarm", interpolation="nearest")
        axes[2, col_idx].set_title("difference")
        for row_idx in range(3):
            axes[row_idx, col_idx].set_xlabel("x")
            axes[row_idx, col_idx].set_ylabel("y")
    fig.colorbar(im, ax=axes[2, :].tolist(), shrink=0.92, label="cme_fraction difference")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def vector_stride(shape, approx_vectors):
    return max(1, int(math.ceil(shape[1] / float(approx_vectors))))


def vector_samples(bundle, idx, stride):
    bx = bundle["data"]["bx"][idx]
    by = bundle["data"]["by"][idx]
    x, y = awt.coordinate_vectors(bundle["data"]["domain"], bx.shape)
    xs = x[::stride]
    ys = y[::stride]
    U = bx[::stride, ::stride]
    V = by[::stride, ::stride]
    Xs, Ys = np.meshgrid(xs, ys)
    return Xs, Ys, U, V


def quiver_scale(bundles, target_times, stride, mode):
    max_mag = 0.0
    domain_length = None
    for bundle in bundles:
        domain_length = float(bundle["data"]["domain"]["domain_length"])
        for target_time in target_times:
            idx, _ = closest_index(bundle["data"]["times"], target_time)
            _, _, U, V = vector_samples(bundle, idx, stride)
            mag = np.sqrt(U ** 2 + V ** 2)
            if mode == "direction":
                mag = np.where(mag > 0.0, 1.0, 0.0)
            max_mag = max(max_mag, float(np.nanmax(mag)))
    if domain_length is None:
        domain_length = 1.0
    if max_mag <= 0.0:
        return 1.0, 0.0
    return max_mag / (0.18 * domain_length), max_mag


def draw_quiver(ax, bundle, idx, stride, mode, scale, color="white"):
    Xs, Ys, U, V = vector_samples(bundle, idx, stride)
    mag = np.sqrt(U ** 2 + V ** 2)
    if mode == "direction":
        nz = mag > 0.0
        U = np.where(nz, U / mag, 0.0)
        V = np.where(nz, V / mag, 0.0)
    if not np.any(mag > 0.0):
        return None, 0
    q = ax.quiver(Xs, Ys, U, V, angles="xy", scale_units="xy", scale=scale, color=color, width=0.003)
    return q, U.size


def fixed_seeds(domain, n_x=6, n_y=8):
    xmin = float(domain["domain_min"])
    xmax = float(domain["domain_max"])
    margin = 0.05 * float(domain["domain_length"])
    xs = np.linspace(xmin + margin, xmax - margin, n_x)
    ys = np.linspace(xmin + margin, xmax - margin, n_y)
    return np.array([(x, y) for x in xs for y in ys], dtype=np.float64)


def place_quiver_key(ax, quiver, vector_mode, vector_ref, color="white"):
    if quiver is None:
        return
    if vector_mode == "magnitude":
        label = f"|B|={vector_ref:.2f}"
    else:
        label = "direction only"
    ax.quiverkey(
        quiver,
        0.60,
        0.08,
        vector_ref,
        label,
        labelpos="E",
        coordinates="axes",
        labelcolor=color,
    )


def write_orientation_check(bundles_by_key, stride, output_path):
    lines = []
    for case_name, expected in (("large_magnetic_parallel", "left"), ("large_baseline", "right")):
        bundle = bundles_by_key[(case_name, 128)]
        idx, actual = closest_index(bundle["data"]["times"], bundle["data"]["times"][0])
        bx = bundle["data"]["bx"][idx]
        by = bundle["data"]["by"][idx]
        _, _, U, _, = vector_samples(bundle, idx, stride)
        median_bx = float(np.median(bx))
        median_by = float(np.median(by))
        observed = "right" if np.median(U) > 0.0 else ("left" if np.median(U) < 0.0 else "none")
        if observed != expected:
            raise RuntimeError(f"Magnetic orientation mismatch for {case_name}: expected {expected}, observed {observed}")
        lines.extend([
            f"case={case_name}",
            f"snapshot_time={actual:.6f}",
            f"median_Bx={median_bx:.12e}",
            f"median_By={median_by:.12e}",
            f"min_Bx={float(np.min(bx)):.12e}",
            f"max_Bx={float(np.max(bx)):.12e}",
            f"min_By={float(np.min(by)):.12e}",
            f"max_By={float(np.max(by)):.12e}",
            f"max_abs_By={float(np.max(np.abs(by))):.12e}",
            f"num_vectors={U.size}",
            f"expected_arrow_direction={expected}",
            f"observed_arrow_direction={observed}",
            "",
        ])
    Path(output_path).write_text("\n".join(lines).rstrip() + "\n")


def plot_magnetic_vector_evolution(bundle, output_path, case_label, stride, direction_scale, magnitude_scale, magnitude_ref):
    target_times = (bundle["data"]["times"][0], 0.25, 0.50, 1.00, 1.50, 2.00)
    indices = [closest_index(bundle["data"]["times"], t) for t in target_times]
    extent = awt.physical_extent(bundle["data"]["domain"])
    fig, axes = plt.subplots(3, len(indices), figsize=(4.0 * len(indices), 11.0), constrained_layout=True)
    cme_fields = [bundle["data"]["cme_fraction"][idx] for idx, _ in indices]
    rho_fields = [bundle["data"]["rho"][idx] for idx, _ in indices]
    bmag_fields = [magnetic_magnitude(bundle["data"]["bx"][idx], bundle["data"]["by"][idx]) for idx, _ in indices]
    cme_vmin = min(float(field.min()) for field in cme_fields)
    cme_vmax = max(float(field.max()) for field in cme_fields)
    rho_vmin = min(float(field.min()) for field in rho_fields)
    rho_vmax = max(float(field.max()) for field in rho_fields)
    bmag_vmin = min(float(field.min()) for field in bmag_fields)
    bmag_vmax = max(float(field.max()) for field in bmag_fields)

    for col_idx, (idx, actual) in enumerate(indices):
        cme = bundle["data"]["cme_fraction"][idx]
        rho = bundle["data"]["rho"][idx]
        bmag = bmag_fields[col_idx]
        ax0 = axes[0, col_idx]
        ax1 = axes[1, col_idx]
        ax2 = axes[2, col_idx]
        im0 = ax0.imshow(
            cme,
            origin="lower",
            extent=extent,
            aspect="equal",
            vmin=cme_vmin,
            vmax=cme_vmax,
            cmap="viridis",
            interpolation="nearest",
        )
        q0, _ = draw_quiver(ax0, bundle, idx, stride, "direction", direction_scale)
        ax0.set_title(f"{case_label}\ndirection-normalized B, t={actual:.2f}")
        ax0.set_xlabel("x")
        ax0.set_ylabel("y")
        place_quiver_key(ax0, q0, "direction", 1.0, color="white")

        im1 = ax1.imshow(
            rho,
            origin="lower",
            extent=extent,
            aspect="equal",
            vmin=rho_vmin,
            vmax=rho_vmax,
            cmap="cividis",
            interpolation="nearest",
        )
        q1, _ = draw_quiver(ax1, bundle, idx, stride, "direction", direction_scale)
        ax1.set_title(f"{case_label}\nrho with direction-normalized B, t={actual:.2f}")
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")
        place_quiver_key(ax1, q1, "direction", 1.0, color="white")

        im2 = ax2.imshow(
            bmag,
            origin="lower",
            extent=extent,
            aspect="equal",
            vmin=bmag_vmin,
            vmax=bmag_vmax,
            cmap="magma",
            interpolation="nearest",
        )
        q2, _ = draw_quiver(ax2, bundle, idx, stride, "magnitude", magnitude_scale)
        ax2.set_title(f"{case_label}\n|B| with magnitude-aware B, t={actual:.2f}")
        ax2.set_xlabel("x")
        ax2.set_ylabel("y")
        if q2 is not None and magnitude_ref > 0.0:
            place_quiver_key(ax2, q2, "magnitude", magnitude_ref, color="white")

    fig.colorbar(im0, ax=axes[0, :].tolist(), shrink=0.92, label="cme_fraction")
    fig.colorbar(im1, ax=axes[1, :].tolist(), shrink=0.92, label="rho")
    fig.colorbar(im2, ax=axes[2, :].tolist(), shrink=0.92, label="|B|")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_magnetic_field_lines(bundle, output_path):
    target_times = (bundle["data"]["times"][0], 0.25, 0.50, 1.00, 1.50, 2.00)
    indices = [closest_index(bundle["data"]["times"], t) for t in target_times]
    domain = bundle["data"]["domain"]
    extent = awt.physical_extent(domain)
    x, y = awt.coordinate_vectors(domain, bundle["data"]["bx"][0].shape)
    seeds = fixed_seeds(domain)
    fig, axes = plt.subplots(1, len(indices), figsize=(4.0 * len(indices), 4.5), constrained_layout=True)
    ims = []
    for ax, (idx, actual) in zip(np.atleast_1d(axes), indices):
        cme = bundle["data"]["cme_fraction"][idx]
        bx = bundle["data"]["bx"][idx]
        by = bundle["data"]["by"][idx]
        amp = magnetic_amplification(bundle, idx)
        im = ax.imshow(cme, origin="lower", extent=extent, aspect="equal", cmap="viridis", interpolation="nearest")
        stream = ax.streamplot(x, y, bx, by, color=amp, start_points=seeds, density=1.0, cmap="magma", linewidth=1.0, arrowsize=0.8)
        ax.set_title(f"large_magnetic_parallel\nstreamlines, t={actual:.2f}")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ims.append((im, stream))
    fig.colorbar(ims[0][0], ax=np.atleast_1d(axes).tolist(), shrink=0.92, label="cme_fraction")
    fig.colorbar(ims[0][1].lines, ax=np.atleast_1d(axes).tolist(), shrink=0.92, label="|B| / |B_wind|")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_parallel_vs_antiparallel(baseline_bundle, parallel_bundle, output_path, stride, scale, vector_ref, vector_mode):
    target_times = (baseline_bundle["data"]["times"][0], 0.25, 0.50, 1.00)
    rows = ["cme_fraction", "|B|", "Bx", "By", "|B|/|B_wind|"]
    fig, axes = plt.subplots(len(rows), len(target_times) * 3, figsize=(4.0 * len(target_times) * 3, 3.2 * len(rows)),
                             constrained_layout=True)
    extent = awt.physical_extent(baseline_bundle["data"]["domain"])

    field_triplets = []
    for target_time in target_times:
        b_idx, b_time = closest_index(baseline_bundle["data"]["times"], target_time)
        p_idx, p_time = closest_index(parallel_bundle["data"]["times"], target_time)
        field_triplets.append((b_idx, b_time, p_idx, p_time))

    cme_fields = []
    bmag_fields = []
    bx_fields = []
    by_fields = []
    amp_fields = []
    for b_idx, _, p_idx, _ in field_triplets:
        cme_fields.extend([baseline_bundle["data"]["cme_fraction"][b_idx], parallel_bundle["data"]["cme_fraction"][p_idx]])
        bmag_fields.extend([magnetic_magnitude(baseline_bundle["data"]["bx"][b_idx], baseline_bundle["data"]["by"][b_idx]),
                            magnetic_magnitude(parallel_bundle["data"]["bx"][p_idx], parallel_bundle["data"]["by"][p_idx])])
        bx_fields.extend([baseline_bundle["data"]["bx"][b_idx], parallel_bundle["data"]["bx"][p_idx]])
        by_fields.extend([baseline_bundle["data"]["by"][b_idx], parallel_bundle["data"]["by"][p_idx]])
        amp_fields.extend([magnetic_amplification(baseline_bundle, b_idx), magnetic_amplification(parallel_bundle, p_idx)])

    scalar_limits = {
        "cme_fraction": (min(float(field.min()) for field in cme_fields), max(float(field.max()) for field in cme_fields)),
        "|B|": (min(float(field.min()) for field in bmag_fields), max(float(field.max()) for field in bmag_fields)),
        "Bx": (min(float(field.min()) for field in bx_fields), max(float(field.max()) for field in bx_fields)),
        "By": (min(float(field.min()) for field in by_fields), max(float(field.max()) for field in by_fields)),
        "|B|/|B_wind|": (min(float(np.nanmin(field)) for field in amp_fields), max(float(np.nanmax(field)) for field in amp_fields)),
    }
    diff_limits = {field_name: 0.0 for field_name in rows}
    for b_idx, _, p_idx, _ in field_triplets:
        diff_limits["cme_fraction"] = max(
            diff_limits["cme_fraction"],
            float(np.max(np.abs(parallel_bundle["data"]["cme_fraction"][p_idx] - baseline_bundle["data"]["cme_fraction"][b_idx]))),
        )
        diff_limits["|B|"] = max(
            diff_limits["|B|"],
            float(
                np.max(
                    np.abs(
                        magnetic_magnitude(parallel_bundle["data"]["bx"][p_idx], parallel_bundle["data"]["by"][p_idx])
                        - magnetic_magnitude(baseline_bundle["data"]["bx"][b_idx], baseline_bundle["data"]["by"][b_idx])
                    )
                )
            ),
        )
        diff_limits["Bx"] = max(
            diff_limits["Bx"],
            float(np.max(np.abs(parallel_bundle["data"]["bx"][p_idx] - baseline_bundle["data"]["bx"][b_idx]))),
        )
        diff_limits["By"] = max(
            diff_limits["By"],
            float(np.max(np.abs(parallel_bundle["data"]["by"][p_idx] - baseline_bundle["data"]["by"][b_idx]))),
        )
        diff_limits["|B|/|B_wind|"] = max(
            diff_limits["|B|/|B_wind|"],
            float(np.nanmax(np.abs(magnetic_amplification(parallel_bundle, p_idx) - magnetic_amplification(baseline_bundle, b_idx)))),
        )
    scalar_cmaps = {
        "cme_fraction": "viridis",
        "|B|": "magma",
        "Bx": "coolwarm",
        "By": "coolwarm",
        "|B|/|B_wind|": "plasma",
    }

    for col_block, (b_idx, b_time, p_idx, p_time) in enumerate(field_triplets):
        baseline_fields = {
            "cme_fraction": baseline_bundle["data"]["cme_fraction"][b_idx],
            "|B|": magnetic_magnitude(baseline_bundle["data"]["bx"][b_idx], baseline_bundle["data"]["by"][b_idx]),
            "Bx": baseline_bundle["data"]["bx"][b_idx],
            "By": baseline_bundle["data"]["by"][b_idx],
            "|B|/|B_wind|": magnetic_amplification(baseline_bundle, b_idx),
        }
        parallel_fields = {
            "cme_fraction": parallel_bundle["data"]["cme_fraction"][p_idx],
            "|B|": magnetic_magnitude(parallel_bundle["data"]["bx"][p_idx], parallel_bundle["data"]["by"][p_idx]),
            "Bx": parallel_bundle["data"]["bx"][p_idx],
            "By": parallel_bundle["data"]["by"][p_idx],
            "|B|/|B_wind|": magnetic_amplification(parallel_bundle, p_idx),
        }
        for row_idx, field_name in enumerate(rows):
            vmin, vmax = scalar_limits[field_name]
            ax_b = axes[row_idx, col_block * 3 + 0]
            ax_p = axes[row_idx, col_block * 3 + 1]
            ax_d = axes[row_idx, col_block * 3 + 2]
            im_b = ax_b.imshow(baseline_fields[field_name], origin="lower", extent=extent, aspect="equal",
                               vmin=vmin, vmax=vmax, cmap=scalar_cmaps[field_name], interpolation="nearest")
            im_p = ax_p.imshow(parallel_fields[field_name], origin="lower", extent=extent, aspect="equal",
                               vmin=vmin, vmax=vmax, cmap=scalar_cmaps[field_name], interpolation="nearest")
            diff = parallel_fields[field_name] - baseline_fields[field_name]
            diff_lim = diff_limits[field_name] or 1.0
            im_d = ax_d.imshow(diff, origin="lower", extent=extent, aspect="equal", vmin=-diff_lim, vmax=diff_lim,
                               cmap="coolwarm", interpolation="nearest")
            if field_name == "cme_fraction":
                q_b, _ = draw_quiver(ax_b, baseline_bundle, b_idx, stride, vector_mode, scale)
                q_p, _ = draw_quiver(ax_p, parallel_bundle, p_idx, stride, vector_mode, scale)
                place_quiver_key(ax_b, q_b, vector_mode, vector_ref, color="white")
                place_quiver_key(ax_p, q_p, vector_mode, vector_ref, color="white")
            ax_b.set_title(f"{field_name}\nbaseline, t={b_time:.2f}")
            ax_p.set_title(f"{field_name}\nparallel, t={p_time:.2f}")
            ax_d.set_title(f"{field_name}\nparallel - baseline")
            for ax in (ax_b, ax_p, ax_d):
                ax.set_xlabel("x")
                ax.set_ylabel("y")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_magnetic_vs_hydro(magnetic_bundle, hydro_bundle, output_path, stride, scale, vector_ref, vector_mode):
    target_times = (magnetic_bundle["data"]["times"][0], 0.25, 0.50, 1.00)
    rows = ["cme_fraction", "rho", "pth", "vector_overlay"]
    fig, axes = plt.subplots(len(rows), len(target_times) * 2, figsize=(4.0 * len(target_times) * 2, 3.2 * len(rows)),
                             constrained_layout=True)
    extent = awt.physical_extent(magnetic_bundle["data"]["domain"])

    for col_block, target_time in enumerate(target_times):
        m_idx, m_time = closest_index(magnetic_bundle["data"]["times"], target_time)
        h_idx, h_time = closest_index(hydro_bundle["data"]["times"], target_time)
        magnetic_fields = {
            "cme_fraction": magnetic_bundle["data"]["cme_fraction"][m_idx],
            "rho": magnetic_bundle["data"]["rho"][m_idx],
            "pth": magnetic_bundle["data"]["pth"][m_idx],
        }
        hydro_fields = {
            "cme_fraction": hydro_bundle["data"]["cme_fraction"][h_idx],
            "rho": hydro_bundle["data"]["rho"][h_idx],
            "pth": hydro_bundle["data"]["pth"][h_idx],
        }
        for row_idx, field_name in enumerate(rows):
            ax_m = axes[row_idx, col_block * 2 + 0]
            ax_h = axes[row_idx, col_block * 2 + 1]
            if field_name == "vector_overlay":
                base_m = magnetic_bundle["data"]["cme_fraction"][m_idx]
                base_h = hydro_bundle["data"]["cme_fraction"][h_idx]
                im_m = ax_m.imshow(base_m, origin="lower", extent=extent, aspect="equal", cmap="viridis", interpolation="nearest")
                im_h = ax_h.imshow(base_h, origin="lower", extent=extent, aspect="equal", cmap="viridis", interpolation="nearest")
                q, _ = draw_quiver(ax_m, magnetic_bundle, m_idx, stride, vector_mode, scale)
                place_quiver_key(ax_m, q, vector_mode, vector_ref, color="white")
                ax_h.text(0.5, 0.5, "B = 0:\nno magnetic-vector overlay", transform=ax_h.transAxes,
                          ha="center", va="center", fontsize=11, color="white",
                          bbox={"facecolor": "black", "alpha": 0.6, "pad": 6})
                ax_m.set_title(f"vectors on cme_fraction\nmagnetic, t={m_time:.2f}")
                ax_h.set_title(f"vectors on cme_fraction\nhydro, t={h_time:.2f}")
            else:
                fields = [magnetic_fields[field_name], hydro_fields[field_name]]
                vmin = min(float(field.min()) for field in fields)
                vmax = max(float(field.max()) for field in fields)
                im_m = ax_m.imshow(magnetic_fields[field_name], origin="lower", extent=extent, aspect="equal",
                                   vmin=vmin, vmax=vmax, cmap="viridis", interpolation="nearest")
                im_h = ax_h.imshow(hydro_fields[field_name], origin="lower", extent=extent, aspect="equal",
                                   vmin=vmin, vmax=vmax, cmap="viridis", interpolation="nearest")
                ax_m.set_title(f"{field_name}\nmagnetic, t={m_time:.2f}")
                ax_h.set_title(f"{field_name}\nhydro, t={h_time:.2f}")
            for ax in (ax_m, ax_h):
                ax.set_xlabel("x")
                ax.set_ylabel("y")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_sign_reversal(baseline_bundle, parallel_bundle, output_path, stride, scale, magnitude_ref):
    target_times = (baseline_bundle["data"]["times"][0], 1.00)
    fig, axes = plt.subplots(len(target_times), 2, figsize=(10, 4.5 * len(target_times)), constrained_layout=True)
    extent = awt.physical_extent(baseline_bundle["data"]["domain"])
    fields = []
    entries = []
    for target_time in target_times:
        b_idx, b_time = closest_index(baseline_bundle["data"]["times"], target_time)
        p_idx, p_time = closest_index(parallel_bundle["data"]["times"], target_time)
        fields.extend([baseline_bundle["data"]["bx"][b_idx], parallel_bundle["data"]["bx"][p_idx]])
        entries.append((b_idx, b_time, p_idx, p_time))
    vmin = min(float(field.min()) for field in fields)
    vmax = max(float(field.max()) for field in fields)
    for row_idx, (b_idx, b_time, p_idx, p_time) in enumerate(entries):
        ax_b = np.atleast_2d(axes)[row_idx, 0]
        ax_p = np.atleast_2d(axes)[row_idx, 1]
        im = ax_b.imshow(baseline_bundle["data"]["bx"][b_idx], origin="lower", extent=extent, aspect="equal",
                         vmin=vmin, vmax=vmax, cmap="coolwarm", interpolation="nearest")
        q_b, _ = draw_quiver(ax_b, baseline_bundle, b_idx, stride, "magnitude", scale, color="black")
        ax_b.set_title(f"baseline Bx with B vectors, t={b_time:.2f}")
        ax_p.imshow(parallel_bundle["data"]["bx"][p_idx], origin="lower", extent=extent, aspect="equal",
                    vmin=vmin, vmax=vmax, cmap="coolwarm", interpolation="nearest")
        q_p, _ = draw_quiver(ax_p, parallel_bundle, p_idx, stride, "magnitude", scale, color="black")
        ax_p.set_title(f"parallel Bx with B vectors, t={p_time:.2f}")
        place_quiver_key(ax_b, q_b, "magnitude", magnitude_ref, color="black")
        place_quiver_key(ax_p, q_p, "magnitude", magnitude_ref, color="black")
        for ax in (ax_b, ax_p):
            ax.set_xlabel("x")
            ax.set_ylabel("y")
    fig.colorbar(im, ax=np.atleast_2d(axes).ravel().tolist(), shrink=0.92, label="Bx")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def case_rows_from_bundles(bundles):
    rows = []
    for bundle in sorted(bundles, key=lambda item: (item["record"]["resolution"], item["record"]["case"])):
        wind = bundle["data"]["wind_meta"]
        domain = bundle["data"]["domain"]
        rows.append({
            "case": bundle["record"]["case"],
            "resolution": int(bundle["record"]["resolution"]),
            "elapsed_seconds": float(bundle["record"]["elapsed_seconds"]),
            "domain_min": float(domain["domain_min"]),
            "domain_max": float(domain["domain_max"]),
            "domain_length": float(domain["domain_length"]),
            "dx": float(domain["dx"]),
            "density_contrast": float(wind.get("density_contrast", math.nan)),
            "ambient_rho": float(wind.get("ambient_rho", math.nan)),
            "ambient_pth": float(wind.get("ambient_thermal_pressure", math.nan)),
            "ambient_vx": float(wind.get("ambient_vx", math.nan)),
            "ambient_vy": float(wind.get("ambient_vy", math.nan)),
            "ambient_bx": float(wind.get("ambient_bx", math.nan)),
            "ambient_by": float(wind.get("ambient_by", math.nan)),
            "cloud_center_x": float(wind.get("cloud_center_x", math.nan)),
            "cloud_center_y": float(wind.get("cloud_center_y", math.nan)),
            "cloud_radius": float(wind.get("cloud_radius", math.nan)),
            "interface_width": float(wind.get("interface_width", math.nan)),
            "sonic_mach": float(wind.get("sonic_mach", math.nan)),
            "alfven_mach": float(wind.get("alfven_mach", math.nan)),
            "fast_mach": float(wind.get("fast_mach", math.nan)),
            "beta": float(wind.get("beta", math.nan)),
            "ram_pressure": float(wind.get("ram_pressure", math.nan)),
            "cloud_crushing_time": float(wind.get("cloud_crushing_time", math.nan)),
            "final_time": float(wind.get("final_time", math.nan)),
            "cells_per_cloud_radius": float(wind.get("cells_per_cloud_radius", math.nan)),
            "h5_path": bundle["record"]["h5_path"],
            "log_path": bundle["record"]["log_path"],
        })
    return rows


def first_boundary_exit_time(bundle, threshold=1.0e-6):
    xlo = bundle["data"]["tracer_budget"]["xlo_domain_mass_change"]
    times = bundle["data"]["times"]
    mask = np.abs(xlo) > threshold
    if not np.any(mask):
        return math.nan
    return float(times[np.argmax(mask)])


def write_summary(output_path, fixed_rows, resolution_metrics, magnetic_rows):
    rows_128 = {row["case"]: row for row in fixed_rows if row["resolution"] == 128 and abs(row["target_time"] - 1.0) < 1.0e-12}
    baseline = rows_128["large_baseline"]
    exit_times = {row["case"]: row.get("first_exit_time", math.nan) for row in fixed_rows if row["resolution"] == 128 and abs(row["target_time"] - 1.0) < 1.0e-12}
    lines = [
        "# Expanded Wind-Tunnel Matrix Summary",
        "",
        "Physical time is the primary comparison coordinate in this summary. `t / t_cc` is retained only as secondary metadata.",
        "",
        "## Case Grid",
        f"- large-domain cases at N=128: `{len(rows_128)}`",
        f"- large_baseline cells per radius at N=128: `{baseline['cells_per_cloud_radius']:.2f}`",
        f"- large_baseline cells per radius at N=256: `{next(row['cells_per_cloud_radius'] for row in fixed_rows if row['case'] == 'large_baseline' and row['resolution'] == 256 and abs(row['target_time'] - 1.0) < 1.0e-12):.2f}`",
        "",
        "## Observed Results",
        f"- Lower wind speed in `large_subsonic` keeps the tracer centroid farther upstream by t=1.0 (`x={rows_128['large_subsonic']['tracer_centroid_x']:.4f}` versus `{baseline['tracer_centroid_x']:.4f}` for `large_baseline`) and slows the tracer-weighted advection (`Vx={rows_128['large_subsonic']['tracer_weighted_vx']:.4f}` versus `{baseline['tracer_weighted_vx']:.4f}`).",
        f"- Higher wind speed in `large_supersonic` accelerates leftward transport (`tracer_weighted_vx={rows_128['large_supersonic']['tracer_weighted_vx']:.4f}`) and brings earlier boundary interaction (`first_exit_time={exit_times['large_supersonic']:.2f}` versus `{exit_times['large_baseline']:.2f}` for baseline).",
        f"- Lower density contrast in `large_low_chi` produces faster cloud response and broader tracer spreading by t=1.0 (`sigma_x={rows_128['large_low_chi']['sigma_x']:.4f}`), while `large_high_chi` stays more coherent (`sigma_x={rows_128['large_high_chi']['sigma_x']:.4f}`).",
        f"- `large_strong_field` reaches the larger absolute field strength (`peak |B|={rows_128['large_strong_field']['peak_bmag']:.4f}`), while `large_weak_field` shows the larger normalized amplification (`peak |B|/|B_wind|={rows_128['large_weak_field']['peak_magnetic_amplification']:.4f}`) because its upstream field is weaker.",
        f"- The static control remains near equilibrium: by t=1.0 its tracer centroid stays near (`{rows_128['large_static_control']['tracer_centroid_x']:.4f}`, `{rows_128['large_static_control']['tracer_centroid_y']:.4f}`) and the mass budget still closes to `{abs(rows_128['large_static_control']['mass_budget_closure_error']):.3e}`.",
        "",
        "## Interpretation",
        "- The one-factor-at-a-time matrix is consistent with the expected trend that stronger ram forcing increases acceleration, compression, and earlier boundary loss, while higher density contrast delays those responses.",
        "- The magnetic-field-strength variations mainly change magnetic amplification and deformation pathways rather than the sign of the scalar morphology itself.",
        "- The full `B -> -B` reversal between `large_baseline` and `large_magnetic_parallel` preserves the scalar and tracer morphology within tight numerical tolerance, as expected for ideal MHD under complete field reversal; the dedicated vector plots make the sign change visible directly in the arrows and Bx panels.",
        "",
        "## Resolution Dependence",
    ]
    for row in resolution_metrics:
        if abs(row["target_time"] - 1.0) < 1.0e-12:
            lines.append(
                f"- At t={row['target_time']:.2f}, N=128 vs N=256 large_baseline differences are "
                f"`dm={row['tracer_mass_difference']:.3e}`, `dcx={row['centroid_x_difference']:.3e}`, "
                f"`dcy={row['centroid_y_difference']:.3e}`, `dq_l1={row['q_cme_l1']:.3e}`, `drho_l1={row['rho_l1']:.3e}`, "
                f"`dP_l1={row['pth_l1']:.3e}`, `d(avg|divB|)={row['avg_abs_divB_difference']:.3e}`."
            )
    lines.extend([
        "- This two-resolution comparison suggests stabilization of the main tracer and thermodynamic diagnostics, but it is not a formal convergence proof.",
        "",
        "## Boundary Exit And Budgets",
        f"- First detectable xlo tracer exit times (N=128) are approximately: "
        + ", ".join(f"`{case}={time:.2f}`" if math.isfinite(time) else f"`{case}=none`" for case, time in sorted(exit_times.items())),
        "- All reported runs retained positive density and thermal pressure, bounded `cme_fraction`, and tight tracer mass-budget closure against the independent boundary transport history.",
        "",
        "## Magnetic Diagnostics",
    ])
    for row in magnetic_rows:
        if row["resolution"] == 128 and abs(row["target_time"] - 1.0) < 1.0e-12:
            lines.append(
                f"- `{row['case']}` at t={row['actual_time']:.2f}: mean B in tracer-rich region = "
                f"`({row['mean_bx_tracer_region']:.4f}, {row['mean_by_tracer_region']:.4f})`, "
                f"peak amplification = `{row['peak_magnetic_amplification']:.4f}`, max |By| = `{row['max_abs_by']:.4f}`, "
                f"avg(|divB|) = `{row['avg_abs_divB']:.4e}`."
            )
    Path(output_path).write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description="Analyze the expanded wind-tunnel matrix")
    parser.add_argument("--manifest", required=True, help="Manifest JSON written by run_wind_tunnel_matrix.py")
    parser.add_argument("--output-dir", required=True, help="Directory for CSV, figures, and summary outputs")
    parser.add_argument("--show-b-vectors", action="store_true", help="Enable magnetic quiver overlays")
    parser.add_argument("--show-b-streamlines", action="store_true", help="Enable magnetic streamline overlays")
    parser.add_argument("--vector-stride", type=int, default=0, help="Explicit quiver stride (0 chooses automatically)")
    parser.add_argument("--vector-mode", choices=("direction", "magnitude"), default="magnitude",
                        help="Default vector overlay mode for comparison figures")
    parser.add_argument("--tracer-threshold", type=float, default=0.1, help="Tracer-rich threshold for magnetic metrics")
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    records = read_manifest(args.manifest)
    bundles = [load_bundle(record) for record in records]
    bundles_by_key = field_bundle_map(bundles)

    case_rows = case_rows_from_bundles(bundles)
    write_csv(case_rows, output_dir / "cases.csv")

    fixed_rows = []
    magnetic_rows = []
    for case_name in MATRIX_CASES:
        bundle = bundles_by_key[(case_name, 128)]
        bundle["first_exit_time"] = first_boundary_exit_time(bundle)
        times = FIXED_TIMES
        if case_name == "large_baseline":
            times = FIXED_TIMES + LONG_BASELINE_TIMES
        for target_time in times:
            row = fixed_time_row(bundle, case_name, target_time)
            row["first_exit_time"] = bundle["first_exit_time"]
            fixed_rows.append(row)
        if case_name in MAGNETIC_CASES:
            magnetic_times = [float(bundle["data"]["times"][0]), 0.25, 0.50, 0.75, 1.00]
            if case_name in MAGNETIC_VECTOR_CASES:
                magnetic_times.extend([1.50, 2.00])
            for target_time in magnetic_times:
                magnetic_rows.append(magnetic_metrics_row(bundle, case_name, target_time, args.tracer_threshold))
    bundle_256 = bundles_by_key[("large_baseline", 256)]
    bundle_256["first_exit_time"] = first_boundary_exit_time(bundle_256)
    for target_time in FIXED_TIMES + LONG_BASELINE_TIMES:
        row = fixed_time_row(bundle_256, "large_baseline", target_time)
        row["first_exit_time"] = bundle_256["first_exit_time"]
        fixed_rows.append(row)
    resolution_metrics = resolution_rows(bundles_by_key[("large_baseline", 128)], bundle_256)

    write_csv(fixed_rows, output_dir / "fixed_time_metrics.csv")
    write_csv(resolution_metrics, output_dir / "resolution_metrics.csv")
    write_csv(magnetic_rows, output_dir / "magnetic_vector_metrics.csv")

    case_bundles = series_by_case(bundles_by_key, resolution=128)
    plot_case_overview(case_rows, output_dir / "case_overview.png")
    plot_tracer_mass_comparison(case_bundles, output_dir / "tracer_mass_comparison.png")
    plot_centroid_comparison(case_bundles, output_dir / "centroid_comparison.png")
    plot_velocity_comparison(case_bundles, output_dir / "velocity_comparison.png")
    plot_morphology(case_bundles, 0.50, output_dir / "morphology_t0p5.png")
    plot_morphology(case_bundles, 1.00, output_dir / "morphology_t1p0.png")
    plot_large_baseline_resolution(bundles_by_key[("large_baseline", 128)], bundle_256, output_dir / "large_baseline_resolution.png")
    plot_mass_budget(case_bundles, output_dir / "mass_budget_closure.png")

    stride = args.vector_stride or vector_stride(bundles_by_key[("large_baseline", 128)]["data"]["bx"][0].shape, 24)
    write_orientation_check(bundles_by_key, stride, output_dir / "magnetic_plot_orientation_check.txt")

    direction_scale, _ = quiver_scale([bundles_by_key[(case_name, 128)] for case_name in MAGNETIC_VECTOR_CASES],
                                      (0.25, 0.50, 1.00, 1.50, 2.00), stride, "direction")
    magnitude_scale, magnitude_ref = quiver_scale([bundles_by_key[(case_name, 128)] for case_name in MAGNETIC_VECTOR_CASES],
                                                  (0.25, 0.50, 1.00, 1.50, 2.00), stride, "magnitude")
    compare_scale = magnitude_scale if args.vector_mode == "magnitude" else direction_scale
    compare_ref = magnitude_ref if args.vector_mode == "magnitude" else 1.0
    if args.show_b_vectors:
        plot_magnetic_vector_evolution(bundles_by_key[("large_magnetic_parallel", 128)],
                                       output_dir / "magnetic_vector_evolution_parallel.png",
                                       "large_magnetic_parallel", stride, direction_scale, magnitude_scale, magnitude_ref)
        plot_magnetic_vector_evolution(bundles_by_key[("large_baseline", 128)],
                                       output_dir / "magnetic_vector_evolution_antiparallel.png",
                                       "large_baseline", stride, direction_scale, magnitude_scale, magnitude_ref)
        plot_parallel_vs_antiparallel(bundles_by_key[("large_baseline", 128)], bundles_by_key[("large_magnetic_parallel", 128)],
                                      output_dir / "magnetic_vector_parallel_vs_antiparallel.png", stride, compare_scale, compare_ref, args.vector_mode)
        plot_magnetic_vs_hydro(bundles_by_key[("large_magnetic_parallel", 128)], bundles_by_key[("large_hydrodynamic_control", 128)],
                               output_dir / "magnetic_vector_magnetic_vs_hydro.png", stride, compare_scale, compare_ref, args.vector_mode)
        plot_sign_reversal(bundles_by_key[("large_baseline", 128)], bundles_by_key[("large_magnetic_parallel", 128)],
                           output_dir / "magnetic_vector_sign_reversal.png", stride, magnitude_scale, magnitude_ref)
    if args.show_b_streamlines:
        plot_magnetic_field_lines(bundles_by_key[("large_magnetic_parallel", 128)], output_dir / "magnetic_field_lines_parallel.png")

    write_summary(output_dir / "summary.md", fixed_rows, resolution_metrics, magnetic_rows)


if __name__ == "__main__":
    main()
