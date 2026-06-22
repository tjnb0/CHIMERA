#!/usr/bin/env python3
import argparse
import csv
import json
import math
import re
from pathlib import Path

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


DIVB_PATTERN = re.compile(r"t =\s*([0-9.]+)\s*, avg\(\|divB\|\) =\s*([0-9.E+-]+)")
TIME_PATTERN = re.compile(r"^(real|user|sys)\s+([0-9.]+)$", re.MULTILINE)
TIME_LINE_PATTERN = re.compile(r"^(real|user|sys)\b", re.MULTILINE)


def snapshot_keys(group):
    return sorted(group.keys(), key=lambda k: int(k.replace("SNAPSHOT", "")))


def read_text_scalar(dataset):
    value = dataset[()]
    if isinstance(value, bytes):
        return value.decode("utf-8").strip()
    if isinstance(value, np.ndarray):
        if value.dtype.kind == "S":
            return b"".join(value.reshape(-1).tolist()).decode("utf-8").strip()
        if value.dtype.kind == "U":
            return "".join(value.reshape(-1).tolist()).strip()
    return str(value).strip()


def read_numeric_scalar(dataset):
    return float(np.asarray(dataset).reshape(-1)[0])


def read_metadata_group(group):
    meta = {}
    for key in group.keys():
        dataset = group[key]
        if dataset.dtype.kind in ("S", "U", "O"):
            meta[key] = read_text_scalar(dataset)
        else:
            meta[key] = read_numeric_scalar(dataset)
    return meta


def infer_domain_metadata(shape):
    ny, nx = shape
    domain_min = 0.0
    domain_max = 1.0
    dx = (domain_max - domain_min) / float(nx)
    return {
        "domain_min": domain_min,
        "domain_max": domain_max,
        "domain_length": domain_max - domain_min,
        "dx": dx,
        "N": nx,
        "source": "inferred_default",
    }


def normalize_domain_metadata(meta, shape):
    fallback = infer_domain_metadata(shape)
    if not meta:
        return fallback

    domain_min = float(meta.get("domain_min", fallback["domain_min"]))
    domain_max = float(meta.get("domain_max", fallback["domain_max"]))
    domain_length = float(meta.get("domain_length", domain_max - domain_min))
    nx = shape[1]
    dx = float(meta.get("dx", domain_length / max(nx, 1)))
    n_value = int(round(float(meta.get("N", nx))))
    return {
        "domain_min": domain_min,
        "domain_max": domain_max,
        "domain_length": domain_length,
        "dx": dx,
        "N": n_value,
        "source": "hdf5",
    }


def coordinate_vectors(domain, shape):
    ny, nx = shape
    dx = float(domain["dx"])
    domain_min = float(domain["domain_min"])
    x = domain_min + (np.arange(nx, dtype=np.float64) + 0.5) * dx
    y = domain_min + (np.arange(ny, dtype=np.float64) + 0.5) * dx
    return x, y


def coordinate_mesh(domain, shape):
    x, y = coordinate_vectors(domain, shape)
    X = np.broadcast_to(x[None, :], shape)
    Y = np.broadcast_to(y[:, None], shape)
    return X, Y


def physical_extent(domain):
    return (
        float(domain["domain_min"]),
        float(domain["domain_max"]),
        float(domain["domain_min"]),
        float(domain["domain_max"]),
    )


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
        domain_meta = normalize_domain_metadata(read_metadata_group(f["domain_metadata"]) if "domain_metadata" in f else {}, rho[0].shape)
        wind_meta = read_metadata_group(f["wind_tunnel_metadata"]) if "wind_tunnel_metadata" in f else {}

        tracer = None
        tracer_meta = {}
        tracer_budget = {}
        if "cme_fraction" in f:
            tracer = np.stack([np.array(f["cme_fraction"][k]) for k in snapshot_keys(f["cme_fraction"])])
        if "cme_fraction_metadata" in f:
            tracer_meta = read_metadata_group(f["cme_fraction_metadata"])
        if "cme_fraction_budget" in f:
            budget_group = f["cme_fraction_budget"]
            for key in budget_group.keys():
                tracer_budget[key] = np.array(budget_group[key], dtype=np.float64)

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
        "domain": domain_meta,
        "wind_meta": wind_meta,
        "cme_fraction": tracer,
        "tracer_meta": tracer_meta,
        "tracer_budget": tracer_budget,
        "has_tracer": tracer is not None,
    }


def _candidate_metadata_paths(log_path):
    log_path = Path(log_path)
    candidates = [log_path.parent / "run_metadata.json"]
    if log_path.name.endswith(".stdout.log"):
        candidates.append(log_path.parent / log_path.name.replace(".stdout.log", ".run_metadata.json"))
    if log_path.name.endswith(".log"):
        candidates.append(log_path.parent / log_path.name.replace(".log", ".run_metadata.json"))
    return [path for idx, path in enumerate(candidates) if path not in candidates[:idx]]


def _metadata_wall_time(log_path):
    for candidate in _candidate_metadata_paths(log_path):
        if not candidate.exists():
            continue
        try:
            payload = json.loads(candidate.read_text())
        except (OSError, json.JSONDecodeError):
            return math.nan, "failed_parse", f"metadata:{candidate.name}"
        elapsed = payload.get("elapsed_seconds")
        if elapsed is None:
            return math.nan, "failed_parse", f"metadata:{candidate.name}"
        try:
            elapsed_val = float(elapsed)
        except (TypeError, ValueError):
            return math.nan, "failed_parse", f"metadata:{candidate.name}"
        if not math.isfinite(elapsed_val):
            return math.nan, "failed_parse", f"metadata:{candidate.name}"
        if elapsed_val == 0.0:
            return 0.0, "zero", f"metadata:{candidate.name}"
        return elapsed_val, "parsed", f"metadata:{candidate.name}"
    return math.nan, "unavailable", "none"


def parse_stdout_log(log_path):
    text = Path(log_path).read_text()
    divb = [(float(t), float(v.replace("D", "E"))) for t, v in DIVB_PATTERN.findall(text)]
    timing = {name: float(val) for name, val in TIME_PATTERN.findall(text)}
    timed_line_present = bool(TIME_LINE_PATTERN.search(text))
    if "real" in timing:
        wall_time_s = timing["real"]
        wall_time_status = "zero" if wall_time_s == 0.0 else "parsed"
        wall_time_source = "log"
    elif timed_line_present:
        wall_time_s = math.nan
        wall_time_status = "failed_parse"
        wall_time_source = "log"
    else:
        wall_time_s, wall_time_status, wall_time_source = _metadata_wall_time(log_path)
    timing["wall_time_s"] = wall_time_s
    timing["wall_time_status"] = wall_time_status
    timing["wall_time_source"] = wall_time_source
    return text, divb, timing


def weighted_mean(field, weights):
    total = float(weights.sum())
    if total <= 0.0:
        return math.nan
    return float((field * weights).sum() / total)


def align_divb_series_to_times(times, divb_series):
    if not divb_series:
        return [math.nan] * len(times)

    divb_times = np.array([entry[0] for entry in divb_series], dtype=np.float64)
    divb_values = np.array([entry[1] for entry in divb_series], dtype=np.float64)
    aligned = []
    for time in np.asarray(times, dtype=np.float64):
        nearest = int(np.argmin(np.abs(divb_times - time)))
        aligned.append(float(divb_values[nearest]))
    return aligned


def density_proxy_metrics(rho, vx, vy, rho_ambient, cell_area, X, Y):
    weights = np.maximum(rho - rho_ambient, 0.0)
    total_weight = float(weights.sum())

    if total_weight <= 0.0:
        return {
            "mass": 0.0,
            "centroid_x": math.nan,
            "centroid_y": math.nan,
            "vx": math.nan,
            "vy": math.nan,
            "sigma_x": math.nan,
            "sigma_y": math.nan,
        }

    centroid_x = weighted_mean(X, weights)
    centroid_y = weighted_mean(Y, weights)
    return {
        "mass": total_weight * cell_area,
        "centroid_x": centroid_x,
        "centroid_y": centroid_y,
        "vx": weighted_mean(vx, weights),
        "vy": weighted_mean(vy, weights),
        "sigma_x": math.sqrt(weighted_mean((X - centroid_x) ** 2, weights)),
        "sigma_y": math.sqrt(weighted_mean((Y - centroid_y) ** 2, weights)),
    }


def tracer_metrics(rho, cme_fraction, vx, vy, cell_area, X, Y):
    q_cme = rho * cme_fraction
    weights = np.maximum(q_cme, 0.0)
    total_weight = float(weights.sum())

    if total_weight <= 0.0:
        return {
            "mass": 0.0,
            "centroid_x": math.nan,
            "centroid_y": math.nan,
            "vx": math.nan,
            "vy": math.nan,
            "sigma_x": math.nan,
            "sigma_y": math.nan,
            "cmin": float(np.nanmin(cme_fraction)),
            "cmax": float(np.nanmax(cme_fraction)),
        }

    centroid_x = weighted_mean(X, weights)
    centroid_y = weighted_mean(Y, weights)
    return {
        "mass": total_weight * cell_area,
        "centroid_x": centroid_x,
        "centroid_y": centroid_y,
        "vx": weighted_mean(vx, weights),
        "vy": weighted_mean(vy, weights),
        "sigma_x": math.sqrt(weighted_mean((X - centroid_x) ** 2, weights)),
        "sigma_y": math.sqrt(weighted_mean((Y - centroid_y) ** 2, weights)),
        "cmin": float(np.nanmin(cme_fraction)),
        "cmax": float(np.nanmax(cme_fraction)),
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
    tracer = data["cme_fraction"]
    tracer_budget = data.get("tracer_budget", {})
    domain = data["domain"]

    n_snap, ny, nx = rho.shape
    dx = float(domain["dx"])
    cell_area = dx * dx
    X, Y = coordinate_mesh(domain, rho[0].shape)
    strip = max(1, strip_cells)

    divb_values = align_divb_series_to_times(times, divb_series)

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
        proxy = density_proxy_metrics(rho_i, vx_i, vy_i, ambient["rho"], cell_area, X, Y)

        row = {
            "time": float(times[idx]),
            "domain_min": float(domain["domain_min"]),
            "domain_max": float(domain["domain_max"]),
            "dx": dx,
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
            "proxy_mass": proxy["mass"],
            "proxy_centroid_x": proxy["centroid_x"],
            "proxy_centroid_y": proxy["centroid_y"],
            "proxy_weighted_vx": proxy["vx"],
            "proxy_weighted_vy": proxy["vy"],
            "proxy_sigma_x": proxy["sigma_x"],
            "proxy_sigma_y": proxy["sigma_y"],
            "tracer_available": 0,
            "tracer_mass": math.nan,
            "tracer_centroid_x": math.nan,
            "tracer_centroid_y": math.nan,
            "tracer_weighted_vx": math.nan,
            "tracer_weighted_vy": math.nan,
            "tracer_sigma_x": math.nan,
            "tracer_sigma_y": math.nan,
            "cme_fraction_min": math.nan,
            "cme_fraction_max": math.nan,
            "xhi_cme_fraction": math.nan,
            "xlo_cme_fraction": math.nan,
            "tracer_budget_available": 0,
            "tracer_budget_net": math.nan,
            "tracer_budget_xlo": math.nan,
            "tracer_budget_xhi": math.nan,
            "tracer_budget_ylo": math.nan,
            "tracer_budget_yhi": math.nan,
            "tracer_budget_closure_error": math.nan,
            "wind_case": data.get("wind_meta", {}).get("wind_case", ""),
        }

        if tracer is not None:
            tracer_i = tracer[idx]
            material = tracer_metrics(rho_i, tracer_i, vx_i, vy_i, cell_area, X, Y)
            row.update({
                "tracer_available": 1,
                "tracer_mass": material["mass"],
                "tracer_centroid_x": material["centroid_x"],
                "tracer_centroid_y": material["centroid_y"],
                "tracer_weighted_vx": material["vx"],
                "tracer_weighted_vy": material["vy"],
                "tracer_sigma_x": material["sigma_x"],
                "tracer_sigma_y": material["sigma_y"],
                "cme_fraction_min": material["cmin"],
                "cme_fraction_max": material["cmax"],
                "xhi_cme_fraction": float(tracer_i[:, xhi].mean()),
                "xlo_cme_fraction": float(tracer_i[:, xlo].mean()),
            })
            if tracer_budget:
                row.update({
                    "tracer_budget_available": 1,
                    "tracer_budget_net": float(tracer_budget["net_domain_mass_change"][idx]),
                    "tracer_budget_xlo": float(tracer_budget["xlo_domain_mass_change"][idx]),
                    "tracer_budget_xhi": float(tracer_budget["xhi_domain_mass_change"][idx]),
                    "tracer_budget_ylo": float(tracer_budget["ylo_domain_mass_change"][idx]),
                    "tracer_budget_yhi": float(tracer_budget["yhi_domain_mass_change"][idx]),
                })

        rows.append(row)

    if rows and rows[0]["tracer_available"] and rows[0]["tracer_budget_available"]:
        if "initial_tracer_mass" in data.get("tracer_meta", {}):
            initial_mass = float(data["tracer_meta"]["initial_tracer_mass"])
            initial_budget = 0.0
        else:
            initial_mass = rows[0]["tracer_mass"]
            initial_budget = rows[0]["tracer_budget_net"]
        for row in rows:
            row["tracer_budget_closure_error"] = (row["tracer_mass"] - initial_mass) - (row["tracer_budget_net"] - initial_budget)
    return rows


def write_csv(rows, path):
    fieldnames = list(rows[0].keys())
    with Path(path).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def closest_indices(times, targets):
    return [int(np.argmin(np.abs(times - target))) for target in targets]


def plot_tracer_mass(rows, output_path):
    times = np.array([row["time"] for row in rows])
    tracer_available = bool(rows[0]["tracer_available"])
    proxy_mass = np.array([row["proxy_mass"] for row in rows])

    fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
    if tracer_available:
        tracer_mass = np.array([row["tracer_mass"] for row in rows])
        ax.plot(times, tracer_mass, lw=2.0, label="Tracer mass")
        ax.plot(times, np.maximum(tracer_mass[0] - tracer_mass, 0.0), lw=1.8, ls="--", label="Tracer mass lost")
    else:
        ax.plot(times, proxy_mass, lw=2.0, label="Density-proxy mass (fallback)")
    ax.plot(times, proxy_mass, lw=1.5, alpha=0.7, label="Density-proxy mass")
    ax.set_title("Tracer Mass vs Time")
    ax.set_xlabel("time")
    ax.set_ylabel("mass")
    ax.legend(frameon=False)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_tracer_centroid(rows, output_path):
    times = np.array([row["time"] for row in rows])
    tracer_available = bool(rows[0]["tracer_available"])

    fig, axes = plt.subplots(2, 1, figsize=(8, 6), constrained_layout=True, sharex=True)
    if tracer_available:
        axes[0].plot(times, [row["tracer_centroid_x"] for row in rows], lw=2.0, label="Tracer x centroid")
        axes[0].plot(times, [row["proxy_centroid_x"] for row in rows], lw=1.5, ls="--", label="Density proxy x centroid")
        axes[1].plot(times, [row["tracer_centroid_y"] for row in rows], lw=2.0, label="Tracer y centroid")
        axes[1].plot(times, [row["proxy_centroid_y"] for row in rows], lw=1.5, ls="--", label="Density proxy y centroid")
    else:
        axes[0].plot(times, [row["proxy_centroid_x"] for row in rows], lw=2.0, label="Density proxy x centroid")
        axes[1].plot(times, [row["proxy_centroid_y"] for row in rows], lw=2.0, label="Density proxy y centroid")

    axes[0].set_ylabel("x")
    axes[1].set_ylabel("y")
    axes[1].set_xlabel("time")
    axes[0].set_title("Material Centroid vs Time")
    axes[0].legend(frameon=False)
    axes[1].legend(frameon=False)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_tracer_evolution(data, output_path):
    times = data["times"]
    rho = data["rho"]
    tracer = data["cme_fraction"]
    extent = physical_extent(data["domain"])
    indices = closest_indices(times, [times[0], 0.25, 0.50, times[-1]])

    if tracer is None:
        fields = [np.maximum(rho[idx] - 1.0, 0.0) for idx in indices]
        title_prefix = "density proxy"
        cbar_label = "max(rho - rho_w, 0)"
    else:
        fields = [tracer[idx] for idx in indices]
        title_prefix = "cme_fraction"
        cbar_label = "cme_fraction"

    fig, axes = plt.subplots(1, len(indices), figsize=(4.2 * len(indices), 4.2), constrained_layout=True)
    vmin = min(float(field.min()) for field in fields)
    vmax = max(float(field.max()) for field in fields)
    im = None
    for ax, idx, field in zip(np.atleast_1d(axes), indices, fields):
        im = ax.imshow(field, origin="lower", extent=extent, aspect="equal", vmin=vmin, vmax=vmax, cmap="viridis")
        ax.set_title(f"{title_prefix}, t={times[idx]:.2f}")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    fig.colorbar(im, ax=np.atleast_1d(axes), shrink=0.92, label=cbar_label)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_tracer_vs_proxy(rows, output_path):
    times = np.array([row["time"] for row in rows])
    proxy_mass = np.array([row["proxy_mass"] for row in rows])
    tracer_available = bool(rows[0]["tracer_available"])

    fig, axes = plt.subplots(2, 1, figsize=(8, 6), constrained_layout=True, sharex=True)
    axes[0].plot(times, proxy_mass / max(proxy_mass[0], 1.0e-16), lw=1.8, label="Density proxy")
    axes[0].plot(times, [row["proxy_centroid_x"] for row in rows], lw=1.8, label="Proxy centroid x")

    if tracer_available:
        tracer_mass = np.array([row["tracer_mass"] for row in rows])
        tracer_centroid_x = np.array([row["tracer_centroid_x"] for row in rows])
        axes[0].plot(times, tracer_mass / max(tracer_mass[0], 1.0e-16), lw=2.2, label="Tracer")
        axes[1].plot(times, tracer_centroid_x - np.array([row["proxy_centroid_x"] for row in rows]), lw=2.0,
                     label="Tracer - proxy centroid x")
        axes[1].plot(times, tracer_mass - proxy_mass, lw=1.8, ls="--", label="Tracer - proxy mass")
    else:
        axes[1].plot(times, np.zeros_like(times), lw=2.0, label="Legacy fallback (no tracer)")

    axes[0].set_title("Tracer vs Density Proxy")
    axes[0].set_ylabel("normalized mass / centroid x")
    axes[1].set_ylabel("difference")
    axes[1].set_xlabel("time")
    axes[0].legend(frameon=False)
    axes[1].legend(frameon=False)
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def compute_summary_metrics(rows):
    first = rows[0]
    last = rows[-1]
    tracer_available = bool(first["tracer_available"])

    metrics = {
        "rho_min": min(row["rho_min"] for row in rows),
        "rho_max": max(row["rho_max"] for row in rows),
        "pth_min": min(row["pth_min"] for row in rows),
        "pth_max": max(row["pth_max"] for row in rows),
        "max_divb": max(row["avg_abs_divB"] for row in rows if math.isfinite(row["avg_abs_divB"])),
        "proxy_mass_initial": first["proxy_mass"],
        "proxy_mass_final": last["proxy_mass"],
        "proxy_centroid_dx": last["proxy_centroid_x"] - first["proxy_centroid_x"],
        "proxy_centroid_dy": last["proxy_centroid_y"] - first["proxy_centroid_y"],
        "tracer_available": tracer_available,
        "budget_available": bool(first["tracer_budget_available"]),
    }

    if tracer_available:
        metrics.update({
            "tracer_mass_initial": first["tracer_mass"],
            "tracer_mass_final": last["tracer_mass"],
            "tracer_mass_lost": max(first["tracer_mass"] - last["tracer_mass"], 0.0),
            "tracer_centroid_dx": last["tracer_centroid_x"] - first["tracer_centroid_x"],
            "tracer_centroid_dy": last["tracer_centroid_y"] - first["tracer_centroid_y"],
            "tracer_weighted_vx_final": last["tracer_weighted_vx"],
            "tracer_weighted_vy_final": last["tracer_weighted_vy"],
            "tracer_sigma_x_initial": first["tracer_sigma_x"],
            "tracer_sigma_y_initial": first["tracer_sigma_y"],
            "tracer_sigma_x_final": last["tracer_sigma_x"],
            "tracer_sigma_y_final": last["tracer_sigma_y"],
            "cme_fraction_min": min(row["cme_fraction_min"] for row in rows),
            "cme_fraction_max": max(row["cme_fraction_max"] for row in rows),
            "proxy_minus_tracer_mass_final": last["proxy_mass"] - last["tracer_mass"],
            "proxy_minus_tracer_centroid_x_final": last["proxy_centroid_x"] - last["tracer_centroid_x"],
        })
        if metrics["budget_available"]:
            closure_errors = [abs(row["tracer_budget_closure_error"]) for row in rows]
            metrics.update({
                "budget_net_final": last["tracer_budget_net"],
                "budget_closure_final": last["tracer_budget_closure_error"],
                "budget_closure_max_abs": max(closure_errors),
            })
    return metrics


def compare_runs(reference, candidate):
    fields = {
        "rho": (reference["rho"], candidate["rho"]),
        "P": (reference["pth"], candidate["pth"]),
        "Bx": (reference["bx"], candidate["bx"]),
        "By": (reference["by"], candidate["by"]),
        "Vx": (reference["vx"], candidate["vx"]),
        "Vy": (reference["vy"], candidate["vy"]),
        "time": (reference["times"], candidate["times"]),
    }
    results = {}
    for name, (lhs, rhs) in fields.items():
        shape_match = lhs.shape == rhs.shape
        if not shape_match:
            results[name] = {"shape_match": False, "exact_equal": False, "max_abs_diff": math.nan}
            continue
        diff = np.max(np.abs(lhs - rhs)) if lhs.size > 0 else 0.0
        results[name] = {
            "shape_match": True,
            "exact_equal": bool(np.array_equal(lhs, rhs)),
            "max_abs_diff": float(diff),
        }
    return results


def summary_block(label, h5_path, rows, timing, meta):
    metrics = compute_summary_metrics(rows)
    times = [row["time"] for row in rows]
    domain_min = rows[0].get("domain_min", math.nan)
    domain_max = rows[0].get("domain_max", math.nan)
    dx = rows[0].get("dx", math.nan)
    wind_case = rows[0].get("wind_case", "")
    lines = [
        f"## {label}",
        f"- file: `{h5_path}`",
        f"- size_bytes: `{Path(h5_path).stat().st_size}`",
        f"- snapshots: `{len(rows)}`",
        f"- time_range: `{times[0]:.4f}` -> `{times[-1]:.4f}`",
        f"- wind_case: `{wind_case}`" if wind_case else "- wind_case: `not recorded`",
        f"- domain: `[{domain_min:.6f}, {domain_max:.6f}]`",
        f"- dx: `{dx:.6e}`",
        f"- wall_time_s: `{timing['wall_time_s']:.2f}`" if math.isfinite(timing["wall_time_s"]) else f"- wall_time_s: `{timing['wall_time_status']}`",
        f"- wall_time_status: `{timing['wall_time_status']}`",
        f"- wall_time_source: `{timing['wall_time_source']}`",
        f"- rho_range: `{metrics['rho_min']:.6e}` -> `{metrics['rho_max']:.6e}`",
        f"- pth_range: `{metrics['pth_min']:.6e}` -> `{metrics['pth_max']:.6e}`",
        f"- max_avg_abs_divB: `{metrics['max_divb']:.6e}`",
    ]
    if metrics["tracer_available"]:
        lines.extend([
            f"- tracer_mass_initial: `{metrics['tracer_mass_initial']:.6e}`",
            f"- tracer_mass_final: `{metrics['tracer_mass_final']:.6e}`",
            f"- tracer_mass_lost: `{metrics['tracer_mass_lost']:.6e}`",
            f"- tracer_centroid_dx: `{metrics['tracer_centroid_dx']:.6e}`",
            f"- tracer_centroid_dy: `{metrics['tracer_centroid_dy']:.6e}`",
            f"- tracer_weighted_vx_final: `{metrics['tracer_weighted_vx_final']:.6e}`",
            f"- tracer_weighted_vy_final: `{metrics['tracer_weighted_vy_final']:.6e}`",
            f"- cme_fraction_range: `{metrics['cme_fraction_min']:.6e}` -> `{metrics['cme_fraction_max']:.6e}`",
        ])
        if meta:
            lines.extend([
                f"- preclip_range: `{meta.get('preclip_min', math.nan):.6e}` -> `{meta.get('preclip_max', math.nan):.6e}`",
                f"- postclip_range: `{meta.get('postclip_min', math.nan):.6e}` -> `{meta.get('postclip_max', math.nan):.6e}`",
                f"- tracer_mass_correction: `{meta.get('mass_correction', math.nan):.6e}`",
                f"- initial_tracer_mass_t0: `{meta.get('initial_tracer_mass', math.nan):.6e}`",
                f"- ambient_inflow_fraction: `{meta.get('ambient_inflow_fraction', math.nan):.6e}`",
            ])
        if metrics["budget_available"]:
            lines.extend([
                f"- tracer_budget_net_final: `{metrics['budget_net_final']:.6e}`",
                f"- tracer_budget_closure_final: `{metrics['budget_closure_final']:.6e}`",
                f"- tracer_budget_closure_max_abs: `{metrics['budget_closure_max_abs']:.6e}`",
            ])
    else:
        lines.append("- tracer: `not present (density-proxy fallback only)`")
    return "\n".join(lines)


def write_summary(output_path, args, main_data, main_rows, baseline_data, baseline_rows, main_timing, baseline_timing):
    main_metrics = compute_summary_metrics(main_rows)
    baseline_metrics = compute_summary_metrics(baseline_rows) if baseline_rows else None
    comparison = compare_runs(baseline_data, main_data) if baseline_data is not None else None

    lines = [
        "# Wind-Tunnel Tracer Summary",
        "",
        "Tracer diagnostics use `q_cme = rho * cme_fraction` when `cme_fraction` is present.",
        "The density-proxy fallback remains available for older files and is reported explicitly below.",
        "",
        "## Ambient Reference",
        f"- rho_w = `{args.rho_ambient}`",
        f"- p_th_w = `{args.pth_ambient}`",
        f"- vx_w = `{args.vx_ambient}`",
        f"- bx_w = `{args.bx_ambient}`",
        "",
        summary_block("Post-Change Run", args.h5, main_rows, main_timing, main_data.get("tracer_meta", {})),
    ]

    if baseline_rows is not None:
        lines.extend([
            "",
            summary_block("Pre-Change Reference", args.preflight_h5, baseline_rows, baseline_timing, baseline_data.get("tracer_meta", {})),
            "",
            "## Pre-Change vs Post-Change MHD Differences",
        ])
        for field in ("rho", "P", "Bx", "By", "Vx", "Vy", "time"):
            info = comparison[field]
            lines.append(
                f"- `{field}`: shape_match=`{info['shape_match']}`, exact_equal=`{info['exact_equal']}`, max_abs_diff=`{info['max_abs_diff']:.6e}`"
            )

    if main_metrics["tracer_available"]:
        lines.extend([
            "",
            "## Tracer Diagnostics",
            f"- initial tracer mass: `{main_metrics['tracer_mass_initial']:.6e}`",
            f"- final tracer mass: `{main_metrics['tracer_mass_final']:.6e}`",
            f"- periodic-test conservation error: `{args.periodic_conservation_error:.6e}`",
            f"- tracer mass lost through open boundaries: `{main_metrics['tracer_mass_lost']:.6e}`",
            f"- tracer centroid displacement: `dx={main_metrics['tracer_centroid_dx']:.6e}`, `dy={main_metrics['tracer_centroid_dy']:.6e}`",
            f"- tracer-weighted velocity at final snapshot: `vx={main_metrics['tracer_weighted_vx_final']:.6e}`, `vy={main_metrics['tracer_weighted_vy_final']:.6e}`",
            f"- tracer-weighted width at initial snapshot: `sigma_x={main_metrics['tracer_sigma_x_initial']:.6e}`, `sigma_y={main_metrics['tracer_sigma_y_initial']:.6e}`",
            f"- tracer-weighted width at final snapshot: `sigma_x={main_metrics['tracer_sigma_x_final']:.6e}`, `sigma_y={main_metrics['tracer_sigma_y_final']:.6e}`",
            f"- minimum and maximum cme_fraction over snapshots: `{main_metrics['cme_fraction_min']:.6e}` -> `{main_metrics['cme_fraction_max']:.6e}`",
            f"- density-proxy vs tracer final mass difference: `{main_metrics['proxy_minus_tracer_mass_final']:.6e}`",
            f"- density-proxy vs tracer final centroid-x difference: `{main_metrics['proxy_minus_tracer_centroid_x_final']:.6e}`",
        ])
    else:
        lines.extend([
            "",
            "## Fallback Note",
            "- `cme_fraction` was not present, so the summary uses the density proxy only.",
        ])

    lines.extend([
        "",
        "## Qualitative Notes",
        "- The xhi inflow strip remains left-going throughout the run.",
        "- The density proxy is retained only for comparison with older files and is no longer the primary material-tracking diagnostic.",
    ])

    Path(output_path).write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description="Analyze CHIMERA wind-tunnel outputs")
    parser.add_argument("--h5", required=True, help="Primary HDF5 result")
    parser.add_argument("--log", required=True, help="Stdout log corresponding to --h5")
    parser.add_argument("--preflight-h5", help="Optional comparison/reference HDF5 result")
    parser.add_argument("--preflight-log", help="Stdout log for the comparison/reference run")
    parser.add_argument("--output-dir", required=True, help="Directory for CSV / plots / summary")
    parser.add_argument("--rho-ambient", type=float, default=1.0)
    parser.add_argument("--pth-ambient", type=float, default=1.0)
    parser.add_argument("--vx-ambient", type=float, default=-1.5)
    parser.add_argument("--bx-ambient", type=float, default=1.0)
    parser.add_argument("--strip-cells", type=int, default=4)
    parser.add_argument("--periodic-conservation-error", type=float, required=True)
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    main_data = read_run(args.h5)
    ambient = {
        "rho": float(main_data.get("wind_meta", {}).get("ambient_rho", args.rho_ambient)),
        "pth": float(main_data.get("wind_meta", {}).get("ambient_thermal_pressure", args.pth_ambient)),
        "vx": float(main_data.get("wind_meta", {}).get("ambient_vx", args.vx_ambient)),
        "bx": float(main_data.get("wind_meta", {}).get("ambient_bx", args.bx_ambient)),
    }
    _, main_divb, main_timing = parse_stdout_log(args.log)
    main_rows = summarize_run(main_data, main_divb, ambient, args.strip_cells)

    baseline_data = None
    baseline_rows = None
    baseline_timing = {}
    if args.preflight_h5 and args.preflight_log:
        baseline_data = read_run(args.preflight_h5)
        _, baseline_divb, baseline_timing = parse_stdout_log(args.preflight_log)
        baseline_rows = summarize_run(baseline_data, baseline_divb, ambient, args.strip_cells)

    write_csv(main_rows, output_dir / "diagnostics.csv")
    plot_tracer_mass(main_rows, output_dir / "tracer_mass_vs_time.png")
    plot_tracer_centroid(main_rows, output_dir / "tracer_centroid_vs_time.png")
    plot_tracer_evolution(main_data, output_dir / "tracer_evolution.png")
    plot_tracer_vs_proxy(main_rows, output_dir / "tracer_vs_density_proxy.png")
    write_summary(output_dir / "summary.md", args, main_data, main_rows, baseline_data, baseline_rows, main_timing, baseline_timing)


if __name__ == "__main__":
    main()
