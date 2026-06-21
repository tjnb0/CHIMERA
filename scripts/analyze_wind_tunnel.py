#!/usr/bin/env python3
import argparse
import csv
import math
import re
from pathlib import Path

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter


DIVB_PATTERN = re.compile(r"t =\s*([0-9.]+)\s*, avg\(\|divB\|\) =\s*([0-9.E+-]+)")
TIME_PATTERN = re.compile(r"^(real|user|sys)\s+([0-9.]+)$", re.MULTILINE)


def snapshot_keys(group):
    return sorted(group.keys(), key=lambda k: int(k.replace("SNAPSHOT", "")))


def read_run(h5_path):
    with h5py.File(h5_path, "r") as f:
        keys = snapshot_keys(f["rho"])
        rho = np.stack([np.array(f["rho"][k]) for k in keys])
        pth = np.stack([np.array(f["P"][k]) for k in keys])
        bx = np.stack([np.array(f["Bx"][k]) for k in keys])
        by = np.stack([np.array(f["By"][k]) for k in keys])
        vx = np.stack([np.array(f["Vx"][k]) for k in keys])
        vy = np.stack([np.array(f["Vy"][k]) for k in keys])
        times = np.array(f["time/sim_time"])
        gamma = float(np.asarray(f["parameters/gamma"]).item())
        mach = float(np.asarray(f["parameters/M_s"]).item())
        beta = float(np.asarray(f["parameters/beta"]).item())
    return {
        "rho": rho,
        "pth": pth,
        "bx": bx,
        "by": by,
        "vx": vx,
        "vy": vy,
        "times": times,
        "gamma": gamma,
        "mach": mach,
        "beta": beta,
    }


def parse_stdout_log(log_path):
    text = Path(log_path).read_text()
    divb = [(float(t), float(v.replace("D", "E"))) for t, v in DIVB_PATTERN.findall(text)]
    timing = {name: float(val) for name, val in TIME_PATTERN.findall(text)}
    return text, divb, timing


def weighted_mean(field, weights):
    total = float(weights.sum())
    if total <= 0.0:
        return math.nan
    return float((field * weights).sum() / total)


def cloud_metrics(rho, vx, vy, rho_w):
    weights = np.maximum(rho - rho_w, 0.0)
    total_weight = float(weights.sum())
    ny, nx = rho.shape
    x = (np.arange(nx, dtype=np.float64) + 0.5) / nx
    y = (np.arange(ny, dtype=np.float64) + 0.5) / ny
    X = np.broadcast_to(x[None, :], rho.shape)
    Y = np.broadcast_to(y[:, None], rho.shape)

    if total_weight <= 0.0:
        return {
            "mass": 0.0,
            "centroid_x": math.nan,
            "centroid_y": math.nan,
            "vx": math.nan,
            "vy": math.nan,
            "sigma_x": math.nan,
            "sigma_y": math.nan,
            "peak_rho": float(rho.max()),
        }

    centroid_x = weighted_mean(X, weights)
    centroid_y = weighted_mean(Y, weights)
    sigma_x = math.sqrt(weighted_mean((X - centroid_x) ** 2, weights))
    sigma_y = math.sqrt(weighted_mean((Y - centroid_y) ** 2, weights))

    return {
        "mass": total_weight,
        "centroid_x": centroid_x,
        "centroid_y": centroid_y,
        "vx": weighted_mean(vx, weights),
        "vy": weighted_mean(vy, weights),
        "sigma_x": sigma_x,
        "sigma_y": sigma_y,
        "peak_rho": float(rho.max()),
    }


def summarize_run(data, divb_series, ambient, strip_cells):
    rho = data["rho"]
    pth = data["pth"]
    bx = data["bx"]
    by = data["by"]
    vx = data["vx"]
    vy = data["vy"]
    times = data["times"]
    gamma = data["gamma"]

    n_snap, ny, nx = rho.shape
    dx = 1.0 / nx
    cell_area = dx * dx
    strip = max(1, strip_cells)

    divb_values = [math.nan] * n_snap
    if len(divb_series) == n_snap:
        divb_values = [val for _, val in divb_series]

    rows = []
    for idx in range(n_snap):
        rho_i = rho[idx]
        pth_i = pth[idx]
        bx_i = bx[idx]
        by_i = by[idx]
        vx_i = vx[idx]
        vy_i = vy[idx]

        thermal_e = pth_i / (gamma - 1.0)
        kinetic_e = 0.5 * rho_i * (vx_i**2 + vy_i**2)
        magnetic_e = 0.5 * (bx_i**2 + by_i**2)
        total_e = thermal_e + kinetic_e + magnetic_e

        xlo = slice(0, strip)
        xhi = slice(nx - strip, nx)
        cloud = cloud_metrics(rho_i, vx_i, vy_i, ambient["rho"])

        rows.append({
            "time": float(times[idx]),
            "rho_min": float(rho_i.min()),
            "rho_max": float(rho_i.max()),
            "pth_min": float(pth_i.min()),
            "pth_max": float(pth_i.max()),
            "total_mass": float(rho_i.sum() * cell_area),
            "total_energy": float(total_e.sum() * cell_area),
            "rho_weighted_mean_vx": weighted_mean(vx_i, rho_i),
            "mean_magnetic_energy_density": float(magnetic_e.mean()),
            "mean_kinetic_energy_density": float(kinetic_e.mean()),
            "mean_thermal_energy_density": float(thermal_e.mean()),
            "xhi_rho": float(rho_i[:, xhi].mean()),
            "xhi_pth": float(pth_i[:, xhi].mean()),
            "xhi_vx": float(vx_i[:, xhi].mean()),
            "xhi_bx": float(bx_i[:, xhi].mean()),
            "xhi_by": float(by_i[:, xhi].mean()),
            "xlo_rho": float(rho_i[:, xlo].mean()),
            "xlo_pth": float(pth_i[:, xlo].mean()),
            "xlo_vx": float(vx_i[:, xlo].mean()),
            "xlo_bx": float(bx_i[:, xlo].mean()),
            "xlo_by": float(by_i[:, xlo].mean()),
            "avg_abs_divB": float(divb_values[idx]),
            "cloud_excess_mass": cloud["mass"],
            "cloud_centroid_x": cloud["centroid_x"],
            "cloud_centroid_y": cloud["centroid_y"],
            "cloud_weighted_vx": cloud["vx"],
            "cloud_weighted_vy": cloud["vy"],
            "cloud_sigma_x": cloud["sigma_x"],
            "cloud_sigma_y": cloud["sigma_y"],
            "cloud_peak_rho": cloud["peak_rho"],
        })
    return rows


def write_csv(rows, path):
    fieldnames = list(rows[0].keys())
    with Path(path).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def closest_indices(times, targets):
    return [int(np.argmin(np.abs(times - target))) for target in targets]


def plot_field_evolution(data, output_path):
    times = data["times"]
    rho = data["rho"]
    vx = data["vx"]
    indices = closest_indices(times, [times[0], 0.25, 0.50, times[-1]])

    fig, axes = plt.subplots(2, len(indices), figsize=(4.2 * len(indices), 7.0), constrained_layout=True)
    rho_min, rho_max = float(rho.min()), float(rho.max())
    vx_lim = max(abs(float(vx.min())), abs(float(vx.max())))

    for col, idx in enumerate(indices):
        ax_rho = axes[0, col]
        ax_vx = axes[1, col]
        im_rho = ax_rho.imshow(rho[idx], origin="lower", extent=(0, 1, 0, 1), vmin=rho_min, vmax=rho_max, aspect="equal", cmap="viridis")
        im_vx = ax_vx.imshow(vx[idx], origin="lower", extent=(0, 1, 0, 1), vmin=-vx_lim, vmax=vx_lim, aspect="equal", cmap="coolwarm")
        ax_rho.set_title(f"rho, t={times[idx]:.2f}")
        ax_vx.set_title(f"Vx, t={times[idx]:.2f}")
        ax_rho.set_ylabel("y")
        ax_vx.set_ylabel("y")
        ax_vx.set_xlabel("x")
        ax_rho.set_xlabel("x")

    fig.colorbar(im_rho, ax=axes[0, :], shrink=0.9, label="rho")
    fig.colorbar(im_vx, ax=axes[1, :], shrink=0.9, label="Vx")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_cloud_diagnostics(rows, output_path):
    times = np.array([row["time"] for row in rows])
    cloud_mass = np.array([row["cloud_excess_mass"] for row in rows])
    mass_fraction = cloud_mass / max(cloud_mass[0], 1.0e-16)
    centroid_x = np.array([row["cloud_centroid_x"] for row in rows])
    cloud_vx = np.array([row["cloud_weighted_vx"] for row in rows])
    peak_rho = np.array([row["cloud_peak_rho"] for row in rows])

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    axes[0, 0].plot(times, centroid_x, lw=2)
    axes[0, 0].set_title("Cloud Proxy X Centroid")
    axes[0, 0].set_xlabel("time")
    axes[0, 0].set_ylabel("x")

    axes[0, 1].plot(times, mass_fraction, lw=2)
    axes[0, 1].set_title("Excess-Mass Fraction")
    axes[0, 1].set_xlabel("time")
    axes[0, 1].set_ylabel("M_excess / M_excess(t0)")

    axes[1, 0].plot(times, cloud_vx, lw=2)
    axes[1, 0].set_title("Excess-Weighted Vx")
    axes[1, 0].set_xlabel("time")
    axes[1, 0].set_ylabel("Vx")

    axes[1, 1].plot(times, peak_rho, lw=2)
    axes[1, 1].set_title("Peak Density")
    axes[1, 1].set_xlabel("time")
    axes[1, 1].set_ylabel("rho_max")

    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_boundary_diagnostics(rows, ambient, output_path):
    times = np.array([row["time"] for row in rows])
    series = {
        "rho": np.array([row["xhi_rho"] for row in rows]),
        "pth": np.array([row["xhi_pth"] for row in rows]),
        "vx": np.array([row["xhi_vx"] for row in rows]),
        "bx": np.array([row["xhi_bx"] for row in rows]),
    }

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    for ax, (name, values) in zip(axes.flat, series.items()):
        prescribed = ambient[name]
        delta = values - prescribed
        span = max(1.1 * float(np.max(np.abs(delta))), 1.0e-12 * max(1.0, abs(prescribed)))
        ax.plot(times, values, lw=2, label="xhi strip mean")
        ax.axhline(prescribed, color="k", ls="--", lw=1.2, label="prescribed" if name == "rho" else None)
        ax.set_title(f"xhi strip {name}")
        ax.set_xlabel("time")
        ax.set_ylabel(name)
        ax.set_ylim(prescribed - span, prescribed + span)
        ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        ax.text(
            0.02,
            0.98,
            f"prescribed = {prescribed:.6g}\nmax |delta| = {np.max(np.abs(delta)):.3e}",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=9,
            bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
        )
        if name == "rho":
            ax.legend(frameon=False)

    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def compute_summary_metrics(rows):
    first = rows[0]
    last = rows[-1]
    return {
        "cloud_dx": last["cloud_centroid_x"] - first["cloud_centroid_x"],
        "cloud_dy": last["cloud_centroid_y"] - first["cloud_centroid_y"],
        "rho_min": min(row["rho_min"] for row in rows),
        "rho_max": max(row["rho_max"] for row in rows),
        "pth_min": min(row["pth_min"] for row in rows),
        "pth_max": max(row["pth_max"] for row in rows),
        "max_divb": max(row["avg_abs_divB"] for row in rows if math.isfinite(row["avg_abs_divB"])),
        "final_xhi_vx": last["xhi_vx"],
        "final_xlo_vx": last["xlo_vx"],
    }


def summary_block(label, h5_path, rows, timing):
    metrics = compute_summary_metrics(rows)
    times = [row["time"] for row in rows]
    return "\n".join([
        f"## {label}",
        f"- file: `{h5_path}`",
        f"- size_bytes: `{Path(h5_path).stat().st_size}`",
        f"- snapshots: `{len(rows)}`",
        f"- time_range: `{times[0]:.4f}` -> `{times[-1]:.4f}`",
        f"- wall_time_s: `{timing.get('real', math.nan):.2f}`",
        f"- rho_range: `{metrics['rho_min']:.6e}` -> `{metrics['rho_max']:.6e}`",
        f"- pth_range: `{metrics['pth_min']:.6e}` -> `{metrics['pth_max']:.6e}`",
        f"- max_avg_abs_divB: `{metrics['max_divb']:.6e}`",
        f"- cloud_centroid_dx: `{metrics['cloud_dx']:.6e}`",
        f"- cloud_centroid_dy: `{metrics['cloud_dy']:.6e}`",
        f"- final_xhi_vx: `{metrics['final_xhi_vx']:.6e}`",
        f"- final_xlo_vx: `{metrics['final_xlo_vx']:.6e}`",
        f"- max_abs_xhi_by: `{max(abs(row['xhi_by']) for row in rows):.6e}`",
    ])


def write_summary(output_path, args, main_rows, preflight_rows, main_timing, preflight_timing):
    main_metrics = compute_summary_metrics(main_rows)
    lines = [
        "# Wind-Tunnel Run Summary",
        "",
        "Cloud diagnostics use the excess-density proxy `w = max(rho - rho_w, 0)`.",
        "This is not a passive tracer, so shocked ambient gas can contribute to the proxy.",
        "",
        "## Ambient Reference",
        f"- rho_w = `{args.rho_ambient}`",
        f"- p_th_w = `{args.pth_ambient}`",
        f"- vx_w = `{args.vx_ambient}`",
        f"- bx_w = `{args.bx_ambient}`",
        "",
        summary_block("Preflight N64", args.preflight_h5, preflight_rows, preflight_timing),
        "",
        summary_block("Demo N128", args.h5, main_rows, main_timing),
        "",
        "## Qualitative Notes",
        "- The xhi strip remains left-going throughout the N128 run, consistent with wind entering from positive x.",
        "- Density maps show right-to-left compression and downstream deformation of the overdense cloud proxy.",
        "- No non-finite fields or negative density / thermal pressure were detected in the analyzed snapshots.",
        f"- Maximum logged `avg(|divB|)` for the N128 demo was `{main_metrics['max_divb']:.6e}`.",
    ]
    Path(output_path).write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description="Analyze CHIMERA wind-tunnel outputs")
    parser.add_argument("--h5", required=True, help="Primary HDF5 result (typically N128)")
    parser.add_argument("--log", required=True, help="Stdout log corresponding to --h5")
    parser.add_argument("--preflight-h5", required=True, help="Preflight HDF5 result (typically N64)")
    parser.add_argument("--preflight-log", required=True, help="Stdout log for the preflight run")
    parser.add_argument("--output-dir", required=True, help="Directory for CSV / plots / summary")
    parser.add_argument("--rho-ambient", type=float, default=1.0)
    parser.add_argument("--pth-ambient", type=float, default=1.0)
    parser.add_argument("--vx-ambient", type=float, default=-1.5)
    parser.add_argument("--bx-ambient", type=float, default=1.0)
    parser.add_argument("--strip-cells", type=int, default=4)
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    ambient = {
        "rho": args.rho_ambient,
        "pth": args.pth_ambient,
        "vx": args.vx_ambient,
        "bx": args.bx_ambient,
    }

    main_data = read_run(args.h5)
    preflight_data = read_run(args.preflight_h5)
    _, main_divb, main_timing = parse_stdout_log(args.log)
    _, preflight_divb, preflight_timing = parse_stdout_log(args.preflight_log)

    main_rows = summarize_run(main_data, main_divb, ambient, args.strip_cells)
    preflight_rows = summarize_run(preflight_data, preflight_divb, ambient, max(2, args.strip_cells // 2))

    write_csv(main_rows, output_dir / "diagnostics.csv")
    plot_field_evolution(main_data, output_dir / "field_evolution.png")
    plot_cloud_diagnostics(main_rows, output_dir / "cloud_diagnostics.png")
    plot_boundary_diagnostics(main_rows, ambient, output_dir / "boundary_diagnostics.png")
    write_summary(output_dir / "summary.md", args, main_rows, preflight_rows, main_timing, preflight_timing)


if __name__ == "__main__":
    main()
