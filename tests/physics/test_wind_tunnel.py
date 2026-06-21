import h5py
import numpy as np


def _snapshot_keys(group):
    return sorted(group.keys(), key=lambda k: int(k.replace("SNAPSHOT", "")))


def _cloud_centroid_x(rho, rho_w=1.0):
    weights = np.maximum(rho - rho_w, 0.0)
    total_weight = float(weights.sum())
    if total_weight <= 0.0:
        return np.nan
    nx = rho.shape[1]
    x = (np.arange(nx, dtype=np.float64) + 0.5) / nx
    X = np.broadcast_to(x[None, :], rho.shape)
    return float((weights * X).sum() / total_weight)


def test_wind_tunnel_problem_runs_and_cloud_moves_left(run_sim):
    h5 = run_sim(problem_type=6, N=32, h5_name="wind_tunnel_smoke.h5", timeout=120)

    with h5py.File(h5, "r") as f:
        rho_keys = _snapshot_keys(f["rho"])
        P_keys = _snapshot_keys(f["P"])
        vx_keys = _snapshot_keys(f["Vx"])

        rho_all = np.stack([np.array(f["rho"][k]) for k in rho_keys])
        P_all = np.stack([np.array(f["P"][k]) for k in P_keys])
        vx_first = np.array(f["Vx"][vx_keys[0]])
        vx_last = np.array(f["Vx"][vx_keys[-1]])
        times = np.array(f["time/sim_time"])

        gamma = float(np.asarray(f["parameters/gamma"]).item())
        mach = float(np.asarray(f["parameters/M_s"]).item())
        beta = float(np.asarray(f["parameters/beta"]).item())

    assert np.isfinite(rho_all).all(), "Wind-tunnel density contains non-finite values"
    assert np.isfinite(P_all).all(), "Wind-tunnel thermal pressure contains non-finite values"
    assert np.isfinite(vx_first).all() and np.isfinite(vx_last).all(), \
        "Wind-tunnel velocity contains non-finite values"
    assert rho_all.min() > 0.0, f"Wind-tunnel density lost positivity: min={rho_all.min():.3e}"
    assert P_all.min() > 0.0, f"Wind-tunnel thermal pressure lost positivity: min={P_all.min():.3e}"
    assert np.all(np.diff(times) > 0.0), "Wind-tunnel snapshot times are not strictly increasing"
    assert gamma > 1.0 and np.isfinite(gamma), f"Invalid gamma written for problem 6: {gamma}"
    assert mach > 0.0 and np.isfinite(mach), f"Invalid Mach number written for problem 6: {mach}"
    assert beta > 0.0 and np.isfinite(beta), f"Invalid plasma beta written for problem 6: {beta}"

    xhi_strip_first = float(vx_first[:, -2:].mean())
    xhi_strip_last = float(vx_last[:, -2:].mean())
    assert xhi_strip_first < 0.0, "xhi inflow strip is not left-going at the first snapshot"
    assert xhi_strip_last < 0.0, "xhi inflow strip is not left-going at the last snapshot"

    x0 = _cloud_centroid_x(rho_all[0])
    xf = _cloud_centroid_x(rho_all[-1])
    assert np.isfinite(x0) and np.isfinite(xf), "Cloud centroid proxy is not finite"
    assert xf < x0, f"Cloud proxy did not move left: x0={x0:.4f}, xf={xf:.4f}"
