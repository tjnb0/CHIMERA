"""
Structural tests: verify that HDF5 output has the correct format,
field names, dimensions, and time ordering.

These tests check that the solver produces well-formed output regardless
of whether the physics is correct. They run at low resolution (N=32)
and complete in seconds.
"""

import sys
from pathlib import Path

import numpy as np
import h5py

FIELDS  = ["rho", "P", "Bx", "By", "Vx", "Vy"]
N_TEST  = 32
PARAMS  = ["parameters/gamma", "parameters/M_s", "parameters/beta"]
DOMAIN_META = ["domain_min", "domain_max", "domain_length", "N", "dx"]
WIND_META = [
    "wind_case",
    "wind_case_argument",
    "pressure_equilibrium",
    "cloud_center_x",
    "cloud_center_y",
    "cloud_radius",
    "interface_width",
    "density_contrast",
    "ambient_rho",
    "ambient_thermal_pressure",
    "ambient_vx",
    "ambient_vy",
    "ambient_bx",
    "ambient_by",
    "cloud_initial_vx",
    "cloud_initial_vy",
    "gamma",
    "beta",
    "sonic_mach",
    "alfven_mach",
    "fast_mach",
    "ram_pressure",
    "cloud_crushing_time",
    "final_time",
    "cells_per_cloud_radius",
    "boundary_xlo",
    "boundary_xhi",
    "boundary_ylo",
    "boundary_yhi",
]
TRACER_META = [
    "tracer_name",
    "description",
    "intended_range",
    "evolved_conserved_quantity",
    "enabled",
    "ambient_inflow_fraction",
    "preclip_min",
    "preclip_max",
    "postclip_min",
    "postclip_max",
    "mass_correction",
    "initial_tracer_mass",
]
TRACER_BUDGET = [
    "net_domain_mass_change",
    "xlo_domain_mass_change",
    "xhi_domain_mass_change",
    "ylo_domain_mass_change",
    "yhi_domain_mass_change",
]
REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import analyze_wind_tunnel


def _snapshot_keys(group):
    return sorted(group.keys(), key=lambda k: int(k.replace("SNAPSHOT", "")))


def _read_text_scalar(dataset):
    value = dataset[()]
    if isinstance(value, bytes):
        return value.decode("utf-8").strip()
    if isinstance(value, np.ndarray):
        if value.dtype.kind == "S":
            return b"".join(value.reshape(-1).tolist()).decode("utf-8").strip()
        if value.dtype.kind == "U":
            return "".join(value.reshape(-1).tolist()).strip()
    return str(value).strip()


class TestHDF5Structure:
    """Check that every required dataset is present and well-formed."""

    def test_all_fields_present(self, run_sim):
        h5 = run_sim(problem_type=1, N=N_TEST)
        with h5py.File(h5, "r") as f:
            for field in FIELDS:
                assert field in f, f"Missing field group: {field}"

    def test_time_dataset_present(self, run_sim):
        h5 = run_sim(problem_type=1, N=N_TEST)
        with h5py.File(h5, "r") as f:
            assert "time/sim_time" in f, "Missing time/sim_time"

    def test_physics_parameters_present(self, run_sim):
        """gamma, M_s, and beta must be written for all problem types."""
        h5 = run_sim(problem_type=5, N=N_TEST, seed=1)
        with h5py.File(h5, "r") as f:
            for param in PARAMS:
                assert param in f, f"Missing parameter: {param}"

    def test_domain_metadata_present(self, run_sim):
        h5 = run_sim(problem_type=1, N=N_TEST, h5_name="ot_domain_metadata.h5")
        with h5py.File(h5, "r") as f:
            assert "domain_metadata" in f, "Missing domain_metadata group"
            meta = f["domain_metadata"]
            for key in DOMAIN_META:
                assert key in meta, f"Missing domain metadata field: {key}"
                values = np.asarray(meta[key]).reshape(-1)
                assert np.isfinite(values).all(), f"Domain metadata field {key} contains non-finite values"

    def test_snapshot_shape_matches_N(self, run_sim):
        """Every snapshot must be exactly (N, N)."""
        h5 = run_sim(problem_type=1, N=N_TEST)
        with h5py.File(h5, "r") as f:
            grp  = f["rho"]
            key  = _snapshot_keys(grp)[0]
            shape = np.array(grp[key]).shape
        assert shape == (N_TEST, N_TEST), \
            f"Expected ({N_TEST},{N_TEST}), got {shape}"

    def test_snapshot_counts_consistent_across_fields(self, run_sim):
        """All six fields must have the same number of snapshots."""
        h5 = run_sim(problem_type=1, N=N_TEST)
        with h5py.File(h5, "r") as f:
            counts = {field: len(f[field].keys()) for field in FIELDS}
        values = list(counts.values())
        assert len(set(values)) == 1, \
            f"Inconsistent snapshot counts: {counts}"

    def test_time_array_length_matches_snapshots(self, run_sim):
        """Length of time/sim_time must equal number of rho snapshots."""
        h5 = run_sim(problem_type=1, N=N_TEST)
        with h5py.File(h5, "r") as f:
            n_snaps = len(f["rho"].keys())
            n_times = len(np.array(f["time/sim_time"]))
        assert n_snaps == n_times, \
            f"Snapshot count ({n_snaps}) != time array length ({n_times})"

    def test_times_monotonically_increasing(self, run_sim):
        """Snapshot times must be strictly increasing."""
        h5 = run_sim(problem_type=1, N=N_TEST)
        with h5py.File(h5, "r") as f:
            t = np.array(f["time/sim_time"])
        assert np.all(np.diff(t) > 0), \
            f"Times not monotonically increasing: {t[:5]} ..."

    def test_at_least_five_snapshots_written(self, run_sim):
        """Confirms the simulation ran meaningfully, not just one step."""
        h5 = run_sim(problem_type=1, N=N_TEST)
        with h5py.File(h5, "r") as f:
            n = len(f["rho"].keys())
        assert n >= 5, f"Only {n} snapshots written"

    def test_p_dataset_is_thermal_pressure(self, run_sim):
        """
        The P dataset must store thermal pressure p = P_total - 0.5*B^2,
        not total pressure P*.

        Discrimination method: for the OT vortex the initial thermal
        pressure is uniform at p_0 = 5/(12π) ≈ 0.133.  The mean
        magnetic pressure over the periodic domain is
        mean(B^2/2) = 1/(8π) ≈ 0.040, so mean total P* ≈ 0.173.

        At the first snapshot (t ≈ tOut = 0.01), the flow has barely
        evolved, so if P stores thermal pressure its domain mean should
        still be close to 0.133 (<< 0.16).  If P accidentally stored
        total pressure, the mean would be ~0.173 (>> 0.16).
        """
        h5 = run_sim(problem_type=1, N=N_TEST)
        with h5py.File(h5, "r") as f:
            keys    = sorted(f["P"].keys(),
                             key=lambda k: int(k.replace("SNAPSHOT", "")))
            P_first = np.array(f["P"][keys[0]])
            P_last  = np.array(f["P"][keys[-1]])

        # Positivity (applies at all times)
        assert P_first.min() > 0.0, \
            f"Thermal pressure not positive at first snapshot: min = {P_first.min():.3e}"
        assert P_last.min() > 0.0, \
            f"Thermal pressure not positive at last snapshot: min = {P_last.min():.3e}"

        # Domain-mean anchor: separates thermal from total pressure.
        # Threshold 0.16 lies between p_0 ≈ 0.133 (thermal) and P*_0 ≈ 0.173 (total).
        p_thermal_init = 5.0 / (12.0 * np.pi)   # ≈ 0.133
        THRESHOLD      = 0.16
        assert P_first.mean() < THRESHOLD, (
            f"First-snapshot mean P = {P_first.mean():.4f} >= {THRESHOLD}. "
            f"Expected near {p_thermal_init:.4f} for thermal pressure; "
            f"mean total pressure would be ~0.173 — P may include B²/2."
        )

    def test_cme_fraction_schema_for_problem_6(self, run_sim):
        h5 = run_sim(problem_type=6, N=N_TEST, h5_name="wind_tunnel_tracer_schema.h5", timeout=120)
        with h5py.File(h5, "r") as f:
            assert "cme_fraction" in f, "Tracer-enabled wind-tunnel output is missing cme_fraction"
            assert "cme_fraction_metadata" in f, "Tracer-enabled wind-tunnel output is missing tracer metadata"
            assert "cme_fraction_budget" in f, "Tracer-enabled wind-tunnel output is missing tracer budget history"
            assert "wind_tunnel_metadata" in f, "Wind-tunnel output is missing wind_tunnel_metadata"

            rho_keys = _snapshot_keys(f["rho"])
            cme_keys = _snapshot_keys(f["cme_fraction"])
            assert cme_keys == rho_keys, "cme_fraction snapshot keys do not match rho"

            first = np.array(f["cme_fraction"][cme_keys[0]])
            last = np.array(f["cme_fraction"][cme_keys[-1]])
            assert first.shape == (N_TEST, N_TEST)
            assert last.shape == (N_TEST, N_TEST)
            assert np.isfinite(first).all() and np.isfinite(last).all(), "cme_fraction contains non-finite values"
            assert first.min() >= -1.0e-8 and last.min() >= -1.0e-8, "cme_fraction undershot below the documented tolerance"
            assert first.max() <= 1.0 + 1.0e-8 and last.max() <= 1.0 + 1.0e-8, "cme_fraction overshot above the documented tolerance"
            assert first.max() > 0.90, f"First tracer snapshot should still contain cloud material: max={first.max():.3e}"
            assert first.min() < 1.0e-6, f"First tracer snapshot should still contain tracer-free ambient material: min={first.min():.3e}"

            meta = f["cme_fraction_metadata"]
            for key in TRACER_META:
                assert key in meta, f"Missing tracer metadata field: {key}"

            assert int(np.asarray(meta["enabled"]).reshape(-1)[0]) == 1
            assert np.isfinite(float(np.asarray(meta["ambient_inflow_fraction"]).reshape(-1)[0]))
            assert np.isfinite(float(np.asarray(meta["preclip_min"]).reshape(-1)[0]))
            assert np.isfinite(float(np.asarray(meta["preclip_max"]).reshape(-1)[0]))
            assert np.isfinite(float(np.asarray(meta["postclip_min"]).reshape(-1)[0]))
            assert np.isfinite(float(np.asarray(meta["postclip_max"]).reshape(-1)[0]))
            assert np.isfinite(float(np.asarray(meta["mass_correction"]).reshape(-1)[0]))
            assert float(np.asarray(meta["initial_tracer_mass"]).reshape(-1)[0]) > 0.0

            assert _read_text_scalar(meta["tracer_name"]) == "cme_fraction"
            assert "Mass fraction" in _read_text_scalar(meta["description"])
            assert "[0, 1]" in _read_text_scalar(meta["intended_range"])
            assert "q_cme = rho * C_cme" in _read_text_scalar(meta["evolved_conserved_quantity"])

            budget = f["cme_fraction_budget"]
            times = np.array(f["time/sim_time"])
            for key in TRACER_BUDGET:
                assert key in budget, f"Missing tracer budget field: {key}"
                values = np.array(budget[key])
                assert values.shape == times.shape, f"Tracer budget field {key} is not time-aligned"
                assert np.isfinite(values).all(), f"Tracer budget field {key} contains non-finite values"

            wind = f["wind_tunnel_metadata"]
            for key in WIND_META:
                assert key in wind, f"Missing wind metadata field: {key}"
            assert _read_text_scalar(wind["wind_case"]) == "baseline"
            assert _read_text_scalar(wind["wind_case_argument"]) == ""
            assert _read_text_scalar(wind["boundary_xlo"]) == "outflow"
            assert _read_text_scalar(wind["boundary_xhi"]) == "inflow"

    def test_nontracer_outputs_may_omit_cme_fraction(self, run_sim):
        h5 = run_sim(problem_type=1, N=N_TEST, h5_name="ot_without_tracer_group.h5")
        with h5py.File(h5, "r") as f:
            assert "cme_fraction" not in f, "Legacy/nontracer problems should not write cme_fraction snapshots"
            if "cme_fraction_metadata" in f:
                enabled = int(np.asarray(f["cme_fraction_metadata/enabled"]).reshape(-1)[0])
                assert enabled == 0, "Nontracer metadata should report enabled = 0"

    def test_analysis_reader_handles_missing_tracer_group(self, run_sim, tmp_path):
        h5 = run_sim(problem_type=1, N=N_TEST, h5_name="legacy_no_tracer.h5")
        log = tmp_path / "legacy.log"
        log.write_text("10%:  t = 0.010, avg(|divB|) = 1.0E-12\n")

        data = analyze_wind_tunnel.read_run(h5)
        _, divb, timing = analyze_wind_tunnel.parse_stdout_log(log)
        rows = analyze_wind_tunnel.summarize_run(
            data,
            divb,
            {"rho": 1.0, "pth": 1.0, "vx": -1.5, "bx": 1.0},
            strip_cells=4,
        )

        assert data["has_tracer"] is False
        assert rows[0]["tracer_available"] == 0
        assert rows[0]["tracer_budget_available"] == 0
        assert timing["wall_time_status"] == "unavailable"

    def test_analysis_timing_prefers_metadata_when_log_lacks_wall_time(self, tmp_path):
        log = tmp_path / "run.log"
        metadata = tmp_path / "run_metadata.json"
        log.write_text("20%:  t = 0.020, avg(|divB|) = 2.0E-12\n")
        metadata.write_text('{"elapsed_seconds": 1.25}')

        _, _, timing = analyze_wind_tunnel.parse_stdout_log(log)
        assert timing["wall_time_status"] == "parsed"
        assert timing["wall_time_source"] == f"metadata:{metadata.name}"
        assert abs(timing["wall_time_s"] - 1.25) < 1.0e-12

    def test_analysis_timing_marks_failed_parse(self, tmp_path):
        log = tmp_path / "broken_time.log"
        log.write_text("real not-a-number\nuser 0.1\nsys 0.0\n")

        _, _, timing = analyze_wind_tunnel.parse_stdout_log(log)
        assert timing["wall_time_status"] == "failed_parse"
        assert timing["wall_time_source"] == "log"
