import math
import re

import h5py
import numpy as np


DIVB_PATTERN = re.compile(r"avg\(\|divB\|\)\s*=\s*([0-9.E+-]+)")
GAMMA_WIND = 5.0 / 3.0
CS_WIND = math.sqrt(GAMMA_WIND)
BASELINE_MACH = 1.5 / CS_WIND


def _snapshot_keys(group):
    return sorted(group.keys(), key=lambda k: int(k.replace("SNAPSHOT", "")))


def _read_text_scalar(dataset):
    value = dataset[()]
    if isinstance(value, bytes):
        return value.decode("utf-8").strip()
    array = np.asarray(value)
    if array.dtype.kind == "S":
        return b"".join(array.reshape(-1).tolist()).decode("utf-8").strip()
    if array.dtype.kind == "U":
        return "".join(array.reshape(-1).tolist()).strip()
    return str(value).strip()


def _read_meta_group(group):
    meta = {}
    for key in group.keys():
        dataset = group[key]
        if dataset.dtype.kind in ("S", "U", "O"):
            meta[key] = _read_text_scalar(dataset)
        else:
            meta[key] = float(np.asarray(dataset).reshape(-1)[0])
    return meta


def _load_run(path):
    with h5py.File(path, "r") as f:
        rho_keys = _snapshot_keys(f["rho"])
        cme_keys = _snapshot_keys(f["cme_fraction"])
        rho = np.stack([np.array(f["rho"][k]) for k in rho_keys])
        pth = np.stack([np.array(f["P"][k]) for k in rho_keys])
        bx = np.stack([np.array(f["Bx"][k]) for k in rho_keys])
        by = np.stack([np.array(f["By"][k]) for k in rho_keys])
        vx = np.stack([np.array(f["Vx"][k]) for k in rho_keys])
        vy = np.stack([np.array(f["Vy"][k]) for k in rho_keys])
        cme = np.stack([np.array(f["cme_fraction"][k]) for k in cme_keys])
        times = np.array(f["time/sim_time"])
        params = {key: float(np.asarray(f[f"parameters/{key}"]).reshape(-1)[0]) for key in ("gamma", "M_s", "beta")}
        domain = _read_meta_group(f["domain_metadata"])
        wind = _read_meta_group(f["wind_tunnel_metadata"])
        tracer_meta = _read_meta_group(f["cme_fraction_metadata"])
        tracer_budget = _read_meta_group(f["cme_fraction_budget"]) if False else {
            key: np.array(f[f"cme_fraction_budget/{key}"]) for key in f["cme_fraction_budget"].keys()
        }
    return {
        "rho": rho,
        "pth": pth,
        "bx": bx,
        "by": by,
        "vx": vx,
        "vy": vy,
        "cme": cme,
        "times": times,
        "params": params,
        "domain": domain,
        "wind": wind,
        "tracer_meta": tracer_meta,
        "tracer_budget": tracer_budget,
    }


def _coordinate_mesh(shape, domain):
    ny, nx = shape
    dx = float(domain["dx"])
    xmin = float(domain["domain_min"])
    x = xmin + (np.arange(nx, dtype=np.float64) + 0.5) * dx
    y = xmin + (np.arange(ny, dtype=np.float64) + 0.5) * dx
    X = np.broadcast_to(x[None, :], shape)
    Y = np.broadcast_to(y[:, None], shape)
    return X, Y


def _tracer_centroid(rho, cme, domain):
    q_cme = np.maximum(rho * cme, 0.0)
    total = float(q_cme.sum())
    if total <= 0.0:
        return math.nan, math.nan
    X, Y = _coordinate_mesh(q_cme.shape, domain)
    return float((q_cme * X).sum() / total), float((q_cme * Y).sum() / total)


def _tracer_mass(rho, cme, domain):
    q_cme = np.maximum(rho * cme, 0.0)
    dx = float(domain["dx"])
    return float(q_cme.sum() * dx * dx)


def _max_divb_from_stdout(stdout_text):
    values = [float(match.replace("D", "E")) for match in DIVB_PATTERN.findall(stdout_text)]
    return max(values) if values else math.nan


def _assert_close(value, expected, tol=1.0e-12):
    assert abs(value - expected) <= tol, f"value={value:.15e}, expected={expected:.15e}, tol={tol:.1e}"


def test_legacy_baseline_and_explicit_baseline_are_identical(run_sim):
    default_run = run_sim(problem_type=6, N=24, h5_name="wind_default.h5", timeout=180, return_result=True)
    explicit_run = run_sim(problem_type=6, N=24, h5_name="wind_explicit_baseline.h5", timeout=180,
                           extra_args=["wind_case=baseline"], return_result=True)

    default = _load_run(default_run["h5_path"])
    explicit = _load_run(explicit_run["h5_path"])

    for key in ("rho", "pth", "bx", "by", "vx", "vy", "cme", "times"):
        assert np.array_equal(default[key], explicit[key]), f"{key} changed between implicit and explicit baseline"
    for key in default["params"]:
        _assert_close(default["params"][key], explicit["params"][key])
    assert default_run["stdout"] == explicit_run["stdout"], "Timestep/progress history changed between implicit and explicit baseline"

    default_wind = {k: v for k, v in default["wind"].items() if k != "wind_case_argument"}
    explicit_wind = {k: v for k, v in explicit["wind"].items() if k != "wind_case_argument"}
    assert default_wind == explicit_wind, "Baseline wind metadata should differ only by the explicit wind_case_argument field"
    assert default["wind"]["wind_case"] == "baseline"
    assert default["wind"]["wind_case_argument"] == ""
    assert explicit["wind"]["wind_case_argument"] == "baseline"


def test_coordinate_translation_invariance_for_shifted_baseline(run_sim):
    baseline_run = run_sim(problem_type=6, N=24, h5_name="baseline_translation_ref.h5", timeout=180,
                           extra_args=["wind_case=baseline"], return_result=True)
    shifted_run = run_sim(problem_type=6, N=24, h5_name="baseline_translation_shifted.h5", timeout=180,
                          extra_args=["wind_case=baseline_shifted_origin_test"], return_result=True)

    baseline = _load_run(baseline_run["h5_path"])
    shifted = _load_run(shifted_run["h5_path"])

    for key in ("rho", "pth", "bx", "by", "vx", "vy", "cme", "times"):
        assert np.array_equal(baseline[key], shifted[key]), f"{key} should be translation invariant for shifted baseline"
    assert baseline_run["stdout"] == shifted_run["stdout"], "Shifted-origin translation test changed timestep/progress history"

    _assert_close(baseline["domain"]["domain_length"], shifted["domain"]["domain_length"])
    _assert_close(shifted["domain"]["domain_min"] - baseline["domain"]["domain_min"], -2.0)
    _assert_close(shifted["domain"]["domain_max"] - baseline["domain"]["domain_max"], -2.0)
    _assert_close(shifted["wind"]["cloud_center_x"] - baseline["wind"]["cloud_center_x"], -2.0)
    _assert_close(shifted["wind"]["cloud_center_y"] - baseline["wind"]["cloud_center_y"], -2.0)


def test_large_baseline_coordinate_metadata(run_sim):
    result = run_sim(problem_type=6, N=40, h5_name="large_baseline_metadata.h5", timeout=180,
                     extra_args=["wind_case=large_baseline"], return_result=True)
    run = _load_run(result["h5_path"])

    _assert_close(run["domain"]["domain_min"], -2.0)
    _assert_close(run["domain"]["domain_max"], 2.0)
    _assert_close(run["domain"]["domain_length"], 4.0)
    _assert_close(run["domain"]["dx"], 4.0 / 40.0)
    _assert_close(run["wind"]["cloud_center_x"], 1.0)
    _assert_close(run["wind"]["cloud_center_y"], 0.0)
    _assert_close(run["wind"]["cloud_radius"], 0.2)
    _assert_close(run["wind"]["interface_width"], 0.04)
    _assert_close(run["wind"]["cells_per_cloud_radius"], 0.2 / (4.0 / 40.0))
    _assert_close(run["wind"]["final_time"], 2.0)

    x0, y0 = _tracer_centroid(run["rho"][0], run["cme"][0], run["domain"])
    assert abs(x0 - 1.0) < 0.08, f"Large-baseline tracer centroid x0 should be near 1.0, got {x0:.4f}"
    assert abs(y0 - 0.0) < 0.06, f"Large-baseline tracer centroid y0 should be near 0.0, got {y0:.4f}"


CASE_EXPECTATIONS = {
    "baseline": {"chi": 8.0, "ambient_vx": -1.5, "ambient_bx": 1.0, "beta": 2.0, "final_time": 1.0, "domain_min": 0.0, "domain_max": 1.0},
    "large_baseline": {"chi": 8.0, "ambient_vx": -1.5, "ambient_bx": 1.0, "beta": 2.0, "final_time": 2.0, "domain_min": -2.0, "domain_max": 2.0},
    "large_subsonic": {"chi": 8.0, "mach": 0.5, "ambient_bx": 1.0, "beta": 2.0, "final_time": 2.0},
    "large_supersonic": {"chi": 8.0, "mach": 2.0, "ambient_bx": 1.0, "beta": 2.0, "final_time": 2.0},
    "large_low_chi": {"chi": 2.0, "ambient_vx": -1.5, "ambient_bx": 1.0, "beta": 2.0, "final_time": 2.0},
    "large_high_chi": {"chi": 32.0, "ambient_vx": -1.5, "ambient_bx": 1.0, "beta": 2.0, "final_time": 2.0},
    "large_strong_field": {"chi": 8.0, "ambient_vx": -1.5, "ambient_bx": 2.0, "beta": 0.5, "final_time": 2.0},
    "large_weak_field": {"chi": 8.0, "ambient_vx": -1.5, "ambient_bx": 0.5, "beta": 8.0, "final_time": 2.0},
    "large_static_control": {"chi": 8.0, "ambient_vx": 0.0, "ambient_bx": 1.0, "beta": 2.0, "final_time": 2.0},
    "large_magnetic_parallel": {"chi": 8.0, "ambient_vx": -1.5, "ambient_bx": -1.0, "beta": 2.0, "final_time": 2.0},
    "large_hydrodynamic_control": {"chi": 8.0, "ambient_vx": -1.5, "ambient_bx": 0.0, "beta": math.inf, "final_time": 2.0},
}


def test_named_case_initialization_metadata(run_sim):
    for case_name, expected in CASE_EXPECTATIONS.items():
        result = run_sim(problem_type=6, N=16, h5_name=f"{case_name}.h5", timeout=180,
                         extra_args=[f"wind_case={case_name}"], return_result=True)
        run = _load_run(result["h5_path"])
        wind = run["wind"]
        params = run["params"]

        assert wind["wind_case"] == case_name
        assert wind["wind_case_argument"] == case_name
        assert int(round(wind["pressure_equilibrium"])) == 1
        _assert_close(wind["density_contrast"], expected["chi"])
        _assert_close(wind["final_time"], expected["final_time"])
        _assert_close(wind["cloud_radius"], 0.1 if case_name == "baseline" else 0.2)
        _assert_close(wind["interface_width"], 0.02 if case_name == "baseline" else 0.04)
        _assert_close(float(run["tracer_meta"]["enabled"]), 1.0)
        assert float(run["tracer_meta"]["initial_tracer_mass"]) > 0.0
        assert np.isfinite(run["rho"]).all() and np.isfinite(run["pth"]).all()
        assert run["rho"].min() > 0.0 and run["pth"].min() > 0.0
        assert run["cme"].min() >= -1.0e-8 and run["cme"].max() <= 1.0 + 1.0e-8

        if "domain_min" in expected:
            _assert_close(run["domain"]["domain_min"], expected["domain_min"])
            _assert_close(run["domain"]["domain_max"], expected["domain_max"])
        if "ambient_vx" in expected:
            _assert_close(wind["ambient_vx"], expected["ambient_vx"])
        if "ambient_bx" in expected:
            _assert_close(wind["ambient_bx"], expected["ambient_bx"])
        if "mach" in expected:
            _assert_close(params["M_s"], expected["mach"], tol=1.0e-12)
        else:
            _assert_close(params["M_s"], abs(expected["ambient_vx"]) / CS_WIND if "ambient_vx" in expected else BASELINE_MACH, tol=1.0e-12)
        if math.isinf(expected["beta"]):
            assert math.isinf(params["beta"]), f"{case_name} should write beta=inf"
            assert math.isinf(wind["beta"]), f"{case_name} wind metadata should write beta=inf"
        else:
            _assert_close(params["beta"], expected["beta"], tol=1.0e-12)
            _assert_close(wind["beta"], expected["beta"], tol=1.0e-12)


def test_large_static_control_short_time_stability(run_sim):
    result = run_sim(problem_type=6, N=24, h5_name="large_static_control.h5", timeout=180,
                     extra_args=["wind_case=large_static_control"], return_result=True)
    run = _load_run(result["h5_path"])
    tracer_mass = np.array([_tracer_mass(run["rho"][idx], run["cme"][idx], run["domain"]) for idx in range(len(run["times"]))])
    x0, y0 = _tracer_centroid(run["rho"][0], run["cme"][0], run["domain"])
    xf, yf = _tracer_centroid(run["rho"][-1], run["cme"][-1], run["domain"])
    q_cme_last = np.maximum(run["rho"][-1] * run["cme"][-1], 0.0)
    total_q = float(q_cme_last.sum())
    vx_mean = float((q_cme_last * run["vx"][-1]).sum() / total_q)
    vy_mean = float((q_cme_last * run["vy"][-1]).sum() / total_q)
    symmetry = np.max(np.abs(run["cme"][-1] - np.flipud(run["cme"][-1])))
    closure = np.max(np.abs(tracer_mass - float(run["tracer_meta"]["initial_tracer_mass"]) - run["tracer_budget"]["net_domain_mass_change"]))

    assert abs(xf - x0) < 0.02, f"Static-control tracer centroid drifted in x: {x0:.4f} -> {xf:.4f}"
    assert abs(yf - y0) < 0.02, f"Static-control tracer centroid drifted in y: {y0:.4f} -> {yf:.4f}"
    assert np.max(np.abs(tracer_mass - tracer_mass[0])) / max(tracer_mass[0], 1.0e-16) < 5.0e-3
    assert abs(vx_mean) < 5.0e-3 and abs(vy_mean) < 5.0e-3
    assert symmetry < 5.0e-3, f"Static-control transverse symmetry broke too strongly: {symmetry:.3e}"
    assert closure < 1.0e-10, f"Static-control tracer mass budget did not close: {closure:.3e}"
    assert _max_divb_from_stdout(result["stdout"]) < 1.0e-2


def test_large_parallel_sign_reversal_symmetry(run_sim):
    anti = run_sim(problem_type=6, N=24, h5_name="large_antiparallel.h5", timeout=180,
                   extra_args=["wind_case=large_baseline"], return_result=True)
    parallel = run_sim(problem_type=6, N=24, h5_name="large_parallel.h5", timeout=180,
                       extra_args=["wind_case=large_magnetic_parallel"], return_result=True)

    anti_run = _load_run(anti["h5_path"])
    parallel_run = _load_run(parallel["h5_path"])

    for key in ("rho", "pth", "vx", "vy", "cme", "times"):
        diff = np.max(np.abs(anti_run[key] - parallel_run[key]))
        assert diff < 1.0e-11, f"{key} should stay invariant under full B sign reversal; max diff={diff:.3e}"
    bx_diff = np.max(np.abs(anti_run["bx"] + parallel_run["bx"]))
    by_diff = np.max(np.abs(anti_run["by"] + parallel_run["by"]))
    assert bx_diff < 1.0e-11, f"Bx should reverse sign under full B sign reversal; max diff={bx_diff:.3e}"
    assert by_diff < 1.0e-11, f"By should reverse sign under full B sign reversal; max diff={by_diff:.3e}"


def test_named_case_short_completion_matrix(run_sim):
    expected_vx_sign = {
        "baseline": -1.0,
        "large_baseline": -1.0,
        "large_subsonic": -1.0,
        "large_supersonic": -1.0,
        "large_low_chi": -1.0,
        "large_high_chi": -1.0,
        "large_strong_field": -1.0,
        "large_weak_field": -1.0,
        "large_static_control": 0.0,
        "large_magnetic_parallel": -1.0,
        "large_hydrodynamic_control": -1.0,
    }

    for case_name, vx_sign in expected_vx_sign.items():
        result = run_sim(problem_type=6, N=16, h5_name=f"matrix_{case_name}.h5", timeout=180,
                         extra_args=[f"wind_case={case_name}"], return_result=True)
        run = _load_run(result["h5_path"])
        rho = run["rho"]
        pth = run["pth"]
        cme = run["cme"]
        vx = run["vx"]
        wind = run["wind"]
        budget = run["tracer_budget"]["net_domain_mass_change"]
        mass = np.array([_tracer_mass(rho[idx], cme[idx], run["domain"]) for idx in range(len(run["times"]))])
        closure = np.max(np.abs(mass - float(run["tracer_meta"]["initial_tracer_mass"]) - budget))

        assert np.isfinite(rho).all() and np.isfinite(pth).all() and np.isfinite(cme).all()
        assert rho.min() > 0.0 and pth.min() > 0.0
        assert cme.min() >= -1.0e-8 and cme.max() <= 1.0 + 1.0e-8
        assert np.all(np.diff(run["times"]) > 0.0)
        if vx_sign < 0.0:
            assert wind["ambient_vx"] < 0.0
            assert float(cme[-1][:, -2:].mean()) < 1.0e-6
        else:
            assert abs(wind["ambient_vx"]) < 1.0e-12
        assert closure < 1.0e-9, f"{case_name} tracer mass budget did not close: {closure:.3e}"
        assert math.isfinite(_max_divb_from_stdout(result["stdout"]))
