import h5py
import numpy as np


def _snapshot_keys(group):
    return sorted(group.keys(), key=lambda k: int(k.replace("SNAPSHOT", "")))


def _tracer_centroid(q_cme):
    weights = np.maximum(q_cme, 0.0)
    total_weight = float(weights.sum())
    if total_weight <= 0.0:
        return np.nan, np.nan
    ny, nx = q_cme.shape
    x = (np.arange(nx, dtype=np.float64) + 0.5) / nx
    y = (np.arange(ny, dtype=np.float64) + 0.5) / ny
    X = np.broadcast_to(x[None, :], q_cme.shape)
    Y = np.broadcast_to(y[:, None], q_cme.shape)
    return float((weights * X).sum() / total_weight), float((weights * Y).sum() / total_weight)


def _tracer_weighted_velocity(q_cme, vx, vy):
    weights = np.maximum(q_cme, 0.0)
    total_weight = float(weights.sum())
    if total_weight <= 0.0:
        return np.nan, np.nan
    return float((weights * vx).sum() / total_weight), float((weights * vy).sum() / total_weight)


def test_wind_tunnel_problem_runs_and_cloud_moves_left(run_sim):
    h5 = run_sim(problem_type=6, N=32, h5_name="wind_tunnel_smoke.h5", timeout=120)

    with h5py.File(h5, "r") as f:
        rho_keys = _snapshot_keys(f["rho"])
        P_keys = _snapshot_keys(f["P"])
        vx_keys = _snapshot_keys(f["Vx"])
        vy_keys = _snapshot_keys(f["Vy"])
        cme_keys = _snapshot_keys(f["cme_fraction"])

        rho_all = np.stack([np.array(f["rho"][k]) for k in rho_keys])
        P_all = np.stack([np.array(f["P"][k]) for k in P_keys])
        cme_all = np.stack([np.array(f["cme_fraction"][k]) for k in cme_keys])
        vx_first = np.array(f["Vx"][vx_keys[0]])
        vx_last = np.array(f["Vx"][vx_keys[-1]])
        vy_last = np.array(f["Vy"][vy_keys[-1]])
        times = np.array(f["time/sim_time"])
        budget_net = np.array(f["cme_fraction_budget/net_domain_mass_change"])
        budget_xlo = np.array(f["cme_fraction_budget/xlo_domain_mass_change"])
        budget_xhi = np.array(f["cme_fraction_budget/xhi_domain_mass_change"])
        budget_ylo = np.array(f["cme_fraction_budget/ylo_domain_mass_change"])
        budget_yhi = np.array(f["cme_fraction_budget/yhi_domain_mass_change"])

        gamma = float(np.asarray(f["parameters/gamma"]).item())
        mach = float(np.asarray(f["parameters/M_s"]).item())
        beta = float(np.asarray(f["parameters/beta"]).item())
        tracer_enabled = int(np.asarray(f["cme_fraction_metadata/enabled"]).item())
        initial_tracer_mass = float(np.asarray(f["cme_fraction_metadata/initial_tracer_mass"]).item())

    assert np.isfinite(rho_all).all(), "Wind-tunnel density contains non-finite values"
    assert np.isfinite(P_all).all(), "Wind-tunnel thermal pressure contains non-finite values"
    assert np.isfinite(cme_all).all(), "Wind-tunnel cme_fraction contains non-finite values"
    assert np.isfinite(vx_first).all() and np.isfinite(vx_last).all(), \
        "Wind-tunnel velocity contains non-finite values"
    assert rho_all.min() > 0.0, f"Wind-tunnel density lost positivity: min={rho_all.min():.3e}"
    assert P_all.min() > 0.0, f"Wind-tunnel thermal pressure lost positivity: min={P_all.min():.3e}"
    assert cme_all.min() >= -1.0e-8, f"Wind-tunnel cme_fraction undershot below 0: min={cme_all.min():.3e}"
    assert cme_all.max() <= 1.0 + 1.0e-8, f"Wind-tunnel cme_fraction overshot above 1: max={cme_all.max():.3e}"
    assert np.all(np.diff(times) > 0.0), "Wind-tunnel snapshot times are not strictly increasing"
    assert gamma > 1.0 and np.isfinite(gamma), f"Invalid gamma written for problem 6: {gamma}"
    assert mach > 0.0 and np.isfinite(mach), f"Invalid Mach number written for problem 6: {mach}"
    assert beta > 0.0 and np.isfinite(beta), f"Invalid plasma beta written for problem 6: {beta}"
    assert tracer_enabled == 1, "Wind-tunnel tracer metadata should report enabled = 1"
    assert cme_keys == rho_keys, "cme_fraction snapshots do not match rho snapshots"
    assert budget_net.shape == times.shape, "Tracer budget history must align with saved times"
    assert budget_xlo.shape == times.shape and budget_xhi.shape == times.shape, "Tracer x-boundary budgets must align with saved times"
    assert budget_ylo.shape == times.shape and budget_yhi.shape == times.shape, "Tracer y-boundary budgets must align with saved times"

    xhi_strip_first = float(vx_first[:, -2:].mean())
    xhi_strip_last = float(vx_last[:, -2:].mean())
    assert xhi_strip_first < 0.0, "xhi inflow strip is not left-going at the first snapshot"
    assert xhi_strip_last < 0.0, "xhi inflow strip is not left-going at the last snapshot"

    q_cme_all = rho_all * cme_all
    cell_area = 1.0 / float(rho_all.shape[1] * rho_all.shape[2])
    tracer_mass = q_cme_all.reshape(q_cme_all.shape[0], -1).sum(axis=1) * cell_area
    mass0 = float(tracer_mass[0])
    vx_tracer_last, vy_tracer_last = _tracer_weighted_velocity(q_cme_all[-1], vx_last, vy_last)
    x0, y0 = _tracer_centroid(q_cme_all[0])
    xf, yf = _tracer_centroid(q_cme_all[-1])
    xhi_cme_first = float(cme_all[0][:, -2:].mean())
    xhi_cme_last = float(cme_all[-1][:, -2:].mean())
    closure = tracer_mass - initial_tracer_mass - budget_net
    rel_closure = np.abs(closure) / max(initial_tracer_mass, 1.0e-16)

    assert initial_tracer_mass > 0.0 and mass0 > 0.0, "Initial tracer mass is not positive"
    assert np.isfinite(x0) and np.isfinite(xf) and np.isfinite(y0) and np.isfinite(yf), "Tracer centroid is not finite"
    assert abs(x0 - 0.65) < 0.08, f"Initial tracer centroid is not near the initialized cloud location: x0={x0:.4f}"
    assert abs(y0 - 0.50) < 0.05, f"Initial tracer centroid is not near the initialized cloud midplane: y0={y0:.4f}"
    assert xf < x0, f"Tracer centroid did not move left: x0={x0:.4f}, xf={xf:.4f}"
    assert abs(yf - 0.50) < 0.10, f"Tracer centroid drifted too far from the symmetry plane: yf={yf:.4f}"
    assert np.isfinite(vx_tracer_last) and vx_tracer_last < 0.0, \
        f"Tracer-weighted Vx is not left-going at the last snapshot: {vx_tracer_last}"
    assert np.isfinite(vy_tracer_last) and abs(vy_tracer_last) < 0.30, \
        f"Tracer-weighted Vy became unexpectedly large: {vy_tracer_last}"
    assert xhi_cme_first < 1.0e-6, f"Ambient inflow is not tracer-free at the first snapshot: {xhi_cme_first:.3e}"
    assert xhi_cme_last < 1.0e-6, f"Ambient inflow is not tracer-free at the last snapshot: {xhi_cme_last:.3e}"
    assert budget_xlo.min() < -1.0e-6, "Tracer never left through the outflow boundary"
    assert np.max(np.abs(budget_xhi)) < 1.0e-10, "Tracer-free inflow should not inject tracer through xhi"
    assert np.max(np.abs(budget_ylo)) < 1.0e-10 and np.max(np.abs(budget_yhi)) < 1.0e-10, \
        "Periodic y boundaries should not contribute net tracer transport"
    assert np.max(rel_closure) < 5.0e-11, f"Tracer boundary budget does not close: max rel error={np.max(rel_closure):.3e}"
