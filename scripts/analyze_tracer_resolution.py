#!/usr/bin/env python3
import argparse
import csv
import math
from pathlib import Path

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import analyze_wind_tunnel as awt


TARGET_FIELDS = ("q_cme", "cme_fraction", "rho", "pth", "vx")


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


def scalar_or_nan(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def load_run_bundle(resolution, h5_path, log_path, ambient, strip_cells):
    data = awt.read_run(h5_path)
    _, divb, timing = awt.parse_stdout_log(log_path)
    rows = awt.summarize_run(data, divb, ambient, strip_cells)
    initial_tracer_mass = scalar_or_nan(data.get("tracer_meta", {}).get("initial_tracer_mass", math.nan))
    if not math.isfinite(initial_tracer_mass) or initial_tracer_mass <= 0.0:
        initial_tracer_mass = rows[0]["tracer_mass"]
    return {
        "resolution": resolution,
        "h5_path": Path(h5_path),
        "log_path": Path(log_path),
        "data": data,
        "rows": rows,
        "timing": timing,
        "initial_tracer_mass": initial_tracer_mass,
    }


def extract_fixed_time_metrics(bundle, target_time):
    data = bundle["data"]
    rows = bundle["rows"]
    idx, actual_time = closest_index(data["times"], target_time)
    row = rows[idx]

    bmag = np.sqrt(data["bx"][idx] ** 2 + data["by"][idx] ** 2)
    tracer_mass = row["tracer_mass"]
    initial_mass = bundle["initial_tracer_mass"]
    budget_net = row["tracer_budget_net"]
    closure = tracer_mass - initial_mass - budget_net
    mass_fraction = tracer_mass / max(initial_mass, 1.0e-16)

    return {
        "row_type": "fixed_time",
        "resolution": bundle["resolution"],
        "target_time": target_time,
        "actual_time": actual_time,
        "tracer_mass": tracer_mass,
        "tracer_mass_fraction": mass_fraction,
        "cumulative_boundary_transport": budget_net,
        "cumulative_boundary_loss": -budget_net,
        "mass_budget_closure_error": closure,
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
        "bmag_peak": float(np.max(bmag)),
        "avg_abs_divB": row["avg_abs_divB"],
        "max_abs_divB": math.nan,
        "remnant_only": int(mass_fraction < 0.10),
        "wall_time_s": bundle["timing"]["wall_time_s"],
        "wall_time_status": bundle["timing"]["wall_time_status"],
        "wall_time_source": bundle["timing"]["wall_time_source"],
    }


def get_field(data, idx, field_name):
    if field_name == "q_cme":
        return data["rho"][idx] * data["cme_fraction"][idx]
    if field_name == "cme_fraction":
        return data["cme_fraction"][idx]
    if field_name == "rho":
        return data["rho"][idx]
    if field_name == "pth":
        return data["pth"][idx]
    if field_name == "vx":
        return data["vx"][idx]
    raise ValueError(f"unsupported field: {field_name}")


def field_error_rows(runs_by_resolution, target_time):
    fine = runs_by_resolution[256]
    fine_idx, fine_actual = closest_index(fine["data"]["times"], target_time)
    records = []
    for coarse_resolution in (64, 128):
        coarse = runs_by_resolution[coarse_resolution]
        coarse_idx, coarse_actual = closest_index(coarse["data"]["times"], target_time)
        factor = 256 // coarse_resolution
        for field_name in TARGET_FIELDS:
            fine_field = get_field(fine["data"], fine_idx, field_name)
            coarse_field = get_field(coarse["data"], coarse_idx, field_name)
            restricted = coarsen(fine_field, factor)
            records.append({
                "row_type": "field_error",
                "resolution": coarse_resolution,
                "reference_resolution": 256,
                "field": field_name,
                "target_time": target_time,
                "actual_time": coarse_actual,
                "reference_time": fine_actual,
                "l1_error": l1_error(coarse_field, restricted),
                "l2_error": l2_error(coarse_field, restricted),
                "max_abs_error": float(np.max(np.abs(coarse_field - restricted))),
            })

    for field_name in TARGET_FIELDS:
        err64 = next(row for row in records if row["field"] == field_name and row["resolution"] == 64)
        err128 = next(row for row in records if row["field"] == field_name and row["resolution"] == 128)
        err128["error_decreases_vs_64_l1"] = int(err128["l1_error"] <= err64["l1_error"])
        err128["error_decreases_vs_64_l2"] = int(err128["l2_error"] <= err64["l2_error"])
        err128["log2_l1_ratio_64_to_128"] = math.log2(err64["l1_error"] / err128["l1_error"]) if err128["l1_error"] > 0.0 else math.nan
        err128["log2_l2_ratio_64_to_128"] = math.log2(err64["l2_error"] / err128["l2_error"]) if err128["l2_error"] > 0.0 else math.nan
        err64["error_decreases_vs_64_l1"] = math.nan
        err64["error_decreases_vs_64_l2"] = math.nan
        err64["log2_l1_ratio_64_to_128"] = math.nan
        err64["log2_l2_ratio_64_to_128"] = math.nan
    return records


def write_csv(rows, path):
    fieldnames = sorted({key for row in rows for key in row.keys()})
    with Path(path).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def plot_mass_series(runs_by_resolution, output_path):
    fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
    for resolution in (64, 128, 256):
        bundle = runs_by_resolution[resolution]
        times = np.array([row["time"] for row in bundle["rows"]])
        tracer_mass = np.array([row["tracer_mass"] for row in bundle["rows"]])
        ax.plot(times, tracer_mass / bundle["initial_tracer_mass"], lw=2.0, label=f"N={resolution}")
    ax.set_title("Remaining Tracer Mass Fraction")
    ax.set_xlabel("time")
    ax.set_ylabel("M(t) / M(0)")
    ax.legend(frameon=False)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_centroids(runs_by_resolution, output_path):
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), constrained_layout=True, sharex=True)
    for resolution in (64, 128, 256):
        bundle = runs_by_resolution[resolution]
        times = np.array([row["time"] for row in bundle["rows"]])
        frac = np.array([row["tracer_mass"] for row in bundle["rows"]]) / bundle["initial_tracer_mass"]
        remnant = frac < 0.10
        cx = np.array([row["tracer_centroid_x"] for row in bundle["rows"]])
        cy = np.array([row["tracer_centroid_y"] for row in bundle["rows"]])
        axes[0].plot(times, cx, lw=2.0, label=f"N={resolution}")
        axes[1].plot(times, cy, lw=2.0, label=f"N={resolution}")
        if np.any(remnant):
            axes[0].scatter(times[remnant], cx[remnant], marker="x", s=18)
            axes[1].scatter(times[remnant], cy[remnant], marker="x", s=18)
    axes[0].set_title("Tracer Centroid vs Time")
    axes[0].set_ylabel("x centroid")
    axes[1].set_ylabel("y centroid")
    axes[1].set_xlabel("time")
    axes[0].legend(frameon=False)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_widths(runs_by_resolution, output_path):
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), constrained_layout=True, sharex=True)
    for resolution in (64, 128, 256):
        bundle = runs_by_resolution[resolution]
        times = np.array([row["time"] for row in bundle["rows"]])
        frac = np.array([row["tracer_mass"] for row in bundle["rows"]]) / bundle["initial_tracer_mass"]
        remnant = frac < 0.10
        sx = np.array([row["tracer_sigma_x"] for row in bundle["rows"]])
        sy = np.array([row["tracer_sigma_y"] for row in bundle["rows"]])
        axes[0].plot(times, sx, lw=2.0, label=f"N={resolution}")
        axes[1].plot(times, sy, lw=2.0, label=f"N={resolution}")
        if np.any(remnant):
            axes[0].scatter(times[remnant], sx[remnant], marker="x", s=18)
            axes[1].scatter(times[remnant], sy[remnant], marker="x", s=18)
    axes[0].set_title("Tracer Width vs Time")
    axes[0].set_ylabel("sigma_x")
    axes[1].set_ylabel("sigma_y")
    axes[1].set_xlabel("time")
    axes[0].legend(frameon=False)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_morphology(runs_by_resolution, output_path, target_times):
    fig, axes = plt.subplots(len(target_times), 3, figsize=(11, 4 * len(target_times)), constrained_layout=True)
    fields = []
    indices = {}
    for row_idx, target_time in enumerate(target_times):
        for col_idx, resolution in enumerate((64, 128, 256)):
            bundle = runs_by_resolution[resolution]
            idx, actual_time = closest_index(bundle["data"]["times"], target_time)
            field = bundle["data"]["cme_fraction"][idx]
            fields.append(field)
            indices[(row_idx, col_idx)] = (field, actual_time, resolution, awt.physical_extent(bundle["data"]["domain"]))
    vmin = min(float(field.min()) for field in fields)
    vmax = max(float(field.max()) for field in fields)
    for row_idx in range(len(target_times)):
        for col_idx in range(3):
            ax = np.atleast_2d(axes)[row_idx, col_idx]
            field, actual_time, resolution, extent = indices[(row_idx, col_idx)]
            im = ax.imshow(field, origin="lower", extent=extent, aspect="equal", vmin=vmin, vmax=vmax, interpolation="nearest", cmap="viridis")
            ax.set_title(f"N={resolution}, t={actual_time:.2f}")
            ax.set_xlabel("x")
            ax.set_ylabel("y")
    fig.colorbar(im, ax=np.ravel(np.atleast_2d(axes)).tolist(), shrink=0.92, label="cme_fraction")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_mass_budget(runs_by_resolution, output_path):
    fig, axes = plt.subplots(2, 1, figsize=(8, 7), constrained_layout=True, sharex=True)
    for resolution in (64, 128, 256):
        bundle = runs_by_resolution[resolution]
        times = np.array([row["time"] for row in bundle["rows"]])
        tracer_mass = np.array([row["tracer_mass"] for row in bundle["rows"]])
        initial_mass = bundle["initial_tracer_mass"]
        budget_loss = -np.array([row["tracer_budget_net"] for row in bundle["rows"]])
        closure = np.abs(tracer_mass - initial_mass - np.array([row["tracer_budget_net"] for row in bundle["rows"]]))
        axes[0].plot(times, initial_mass - tracer_mass, lw=2.0, label=f"M(0)-M(t), N={resolution}")
        axes[0].plot(times, budget_loss, lw=1.8, ls="--", label=f"-net boundary transport, N={resolution}")
        axes[1].plot(times, closure, lw=2.0, label=f"N={resolution}")
    axes[0].set_title("Tracer Mass Loss vs Independent Boundary Transport")
    axes[0].set_ylabel("mass")
    axes[1].set_ylabel("abs closure error")
    axes[1].set_xlabel("time")
    axes[0].legend(frameon=False, ncol=2)
    axes[1].legend(frameon=False)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_field_errors(field_rows, output_path):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True, sharex=True)
    color_map = {
        "q_cme": "#0f766e",
        "cme_fraction": "#1d4ed8",
        "rho": "#b45309",
        "pth": "#9333ea",
        "vx": "#be123c",
    }
    for col_idx, target_time in enumerate((0.25, 0.50)):
        subset = [row for row in field_rows if abs(row["target_time"] - target_time) < 1.0e-12]
        for field_name in TARGET_FIELDS:
            xs = [row["resolution"] for row in subset if row["field"] == field_name]
            l1s = [row["l1_error"] for row in subset if row["field"] == field_name]
            l2s = [row["l2_error"] for row in subset if row["field"] == field_name]
            axes[0, col_idx].plot(xs, l1s, marker="o", lw=2.0, color=color_map[field_name], label=field_name)
            axes[1, col_idx].plot(xs, l2s, marker="o", lw=2.0, color=color_map[field_name], label=field_name)
        axes[0, col_idx].set_title(f"Field Errors at t={target_time:.2f}")
        axes[1, col_idx].set_xlabel("resolution")
        axes[0, col_idx].set_yscale("log")
        axes[1, col_idx].set_yscale("log")
    axes[0, 0].set_ylabel("L1 error")
    axes[1, 0].set_ylabel("L2 error")
    axes[0, 0].legend(frameon=False, ncol=2)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def write_summary(path, fixed_rows, field_rows, runs_by_resolution):
    lines = [
        "# Passive Tracer Resolution Summary",
        "",
        "Centroid and width entries are marked `remnant-only` once the remaining tracer mass drops below 10% of the exact `t=0` tracer mass.",
        "The solver logs only the mean `avg(|divB|)` diagnostic; no production maximum-divergence time series is currently available.",
        "",
        "## Run Timing",
    ]
    for resolution in (64, 128, 256):
        bundle = runs_by_resolution[resolution]
        timing = bundle["timing"]
        wall = f"{timing['wall_time_s']:.2f}" if math.isfinite(timing["wall_time_s"]) else timing["wall_time_status"]
        lines.append(
            f"- N={resolution}: wall_time_s=`{wall}`, status=`{timing['wall_time_status']}`, source=`{timing['wall_time_source']}`, initial_tracer_mass=`{bundle['initial_tracer_mass']:.6e}`"
        )

    for target_time in (0.25, 0.50, 0.75, 1.00):
        lines.extend([
            "",
            f"## Fixed-Time Metrics at t={target_time:.2f}",
            "",
            "| N | actual_t | M(t) | M(t)/M(0) | boundary_net | closure | cx | cy | vx_wt | vy_wt | sigma_x | sigma_y | peak C | rho_min | rho_max | pth_min | pth_max | peak |B| | divB_mean | note |",
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
        ])
        for row in [r for r in fixed_rows if abs(r["target_time"] - target_time) < 1.0e-12]:
            note = "remnant-only" if row["remnant_only"] else "primary"
            lines.append(
                f"| {row['resolution']} | {row['actual_time']:.2f} | {row['tracer_mass']:.6e} | {row['tracer_mass_fraction']:.6e} | {row['cumulative_boundary_transport']:.6e} | {row['mass_budget_closure_error']:.6e} | {row['tracer_centroid_x']:.6e} | {row['tracer_centroid_y']:.6e} | {row['tracer_weighted_vx']:.6e} | {row['tracer_weighted_vy']:.6e} | {row['sigma_x']:.6e} | {row['sigma_y']:.6e} | {row['peak_cme_fraction']:.6e} | {row['rho_min']:.6e} | {row['rho_max']:.6e} | {row['pth_min']:.6e} | {row['pth_max']:.6e} | {row['bmag_peak']:.6e} | {row['avg_abs_divB']:.6e} | {note} |"
            )

    for target_time in (0.25, 0.50):
        lines.extend([
            "",
            f"## Field Errors vs Restricted N=256 at t={target_time:.2f}",
            "",
            "| field | N | L1 | L2 | max abs | L1 decreases from N=64 to N=128 | L2 decreases from N=64 to N=128 | log2(L1_64/L1_128) | log2(L2_64/L2_128) |",
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
        ])
        for row in [r for r in field_rows if abs(r["target_time"] - target_time) < 1.0e-12]:
            flag_l1 = row.get("error_decreases_vs_64_l1", math.nan)
            flag_l2 = row.get("error_decreases_vs_64_l2", math.nan)
            log_l1 = row.get("log2_l1_ratio_64_to_128", math.nan)
            log_l2 = row.get("log2_l2_ratio_64_to_128", math.nan)
            lines.append(
                f"| {row['field']} | {row['resolution']} | {row['l1_error']:.6e} | {row['l2_error']:.6e} | {row['max_abs_error']:.6e} | {flag_l1} | {flag_l2} | {log_l1:.6e} | {log_l2:.6e} |"
            )

    Path(path).write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description="Analyze passive tracer resolution behavior for problem_type=6")
    parser.add_argument("--run", action="append", required=True, help="Resolution bundle as N:path/to/run.h5:path/to/run.log")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--strip-cells", type=int, default=4)
    parser.add_argument("--rho-ambient", type=float, default=1.0)
    parser.add_argument("--pth-ambient", type=float, default=1.0)
    parser.add_argument("--vx-ambient", type=float, default=-1.5)
    parser.add_argument("--bx-ambient", type=float, default=1.0)
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    ambient = {
        "rho": args.rho_ambient,
        "pth": args.pth_ambient,
        "vx": args.vx_ambient,
        "bx": args.bx_ambient,
    }

    runs_by_resolution = {}
    for spec in args.run:
        resolution_str, h5_path, log_path = spec.split(":", 2)
        resolution = int(resolution_str)
        runs_by_resolution[resolution] = load_run_bundle(resolution, h5_path, log_path, ambient, args.strip_cells)

    fixed_rows = []
    for target_time in (0.25, 0.50, 0.75, 1.00):
        for resolution in (64, 128, 256):
            fixed_rows.append(extract_fixed_time_metrics(runs_by_resolution[resolution], target_time))

    field_rows = []
    for target_time in (0.25, 0.50):
        field_rows.extend(field_error_rows(runs_by_resolution, target_time))

    csv_rows = fixed_rows + field_rows
    write_csv(csv_rows, output_dir / "resolution_metrics.csv")
    plot_mass_series(runs_by_resolution, output_dir / "tracer_mass_resolution.png")
    plot_centroids(runs_by_resolution, output_dir / "tracer_centroid_resolution.png")
    plot_widths(runs_by_resolution, output_dir / "tracer_width_resolution.png")
    plot_morphology(runs_by_resolution, output_dir / "tracer_morphology_resolution.png", (0.25, 0.50))
    plot_mass_budget(runs_by_resolution, output_dir / "mass_budget_closure.png")
    plot_field_errors(field_rows, output_dir / "field_error_resolution.png")
    write_summary(output_dir / "summary.md", fixed_rows, field_rows, runs_by_resolution)


if __name__ == "__main__":
    main()
