import h5py
import numpy as np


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


def _read_probe_cube(dataset, n_time):
    values = np.asarray(dataset)
    if values.shape[0] == n_time:
        return values
    if values.shape[-1] == n_time:
        return np.moveaxis(values, -1, 0)
    raise AssertionError(f"unexpected probe cube shape: {values.shape}")


def test_fast_cme_inlet_and_late_probe_signals(run_sim):
    # Case 000124, with a nearby inlet to expose the growing disturbance.
    # Hold dx, xhi, the cloud and all sensors fixed. Expanding the square also
    # changes the periodic y length, so expect agreement, not equality.
    speed, beta = 0.7820513676851988, 2.83203670120675
    ambient_bx = np.sqrt(2.0 / beta)
    late_times = np.linspace(7.5, 10.0, 251)

    def run_box(n, lower):
        path = run_sim(
            problem_type=6, N=n, h5_name=f"fast_{n}.h5",
            extra_args=[
                "wind_case=cme_surrogate_v1", "probe_preset=cme_surrogate_v1",
                f"wind_domain_min={lower}", "wind_domain_max=3",
                f"wind_u_sw={speed}", "wind_delta_u=1.181993996165693",
                "wind_chi=4.148724759348094", f"wind_beta={beta}", "wind_b=-0.0984533568844199",
            ],
        )
        with h5py.File(path, "r") as fields:
            times = fields["time/sim_time"][()]
            assert np.isclose(times[-1], late_times[-1])
            for index in np.flatnonzero(times >= late_times[0]):
                key = f"SNAPSHOT{index+1}"
                assert np.min(fields["Bx"][key][:, 0]) > 0.0
                assert np.max(np.abs(fields["By"][key][:, 0])) < 0.05 * ambient_bx

        with h5py.File(path.parent / "probes.h5", "r") as probes:
            t = probes["time/sim_time"][()]
            assert t[0] == 0 and t[-1] >= late_times[-1] - 1e-10 and np.all(np.diff(t) > 0)
            signals = []
            for channel, scale in (("Bx", ambient_bx), ("Vx", speed)):
                cube = _read_probe_cube(probes["signals"][channel], len(t))
                assert cube.shape == (len(t), 5, 5)
                for trace in cube.reshape(len(t), -1).T:
                    signals.append(np.interp(late_times, t, trace) / scale)
            return np.array(signals)

    near = run_box(48, -3)
    far = run_box(72, -6)
    # The old copied inlet update produced >15% discrepancies after transit.
    assert np.max(np.abs(near - far)) < 0.02


def test_cme_surrogate_case_generates_probe_outputs(run_sim):
    h5 = run_sim(
        problem_type=6,
        N=64,
        h5_name="cme_surrogate_fields.h5",
        timeout=240,
        extra_args=["wind_case=cme_surrogate_v1", "probe_preset=cme_surrogate_v1"],
    )
    probe_h5 = h5.parent / "probes.h5"
    assert probe_h5.exists(), f"Expected probe output alongside fields: {probe_h5}"

    with h5py.File(h5, "r") as fields:
        domain = fields["domain_metadata"]
        wind = fields["wind_tunnel_metadata"]
        assert float(np.asarray(domain["domain_min"]).reshape(-1)[0]) == -5.0
        assert float(np.asarray(domain["domain_max"]).reshape(-1)[0]) == 5.0
        assert _read_text_scalar(wind["wind_case"]) == "cme_surrogate_v1"
        assert _read_text_scalar(wind["boundary_xlo"]) == "inflow"
        assert _read_text_scalar(wind["boundary_xhi"]) == "outflow"
        assert float(np.asarray(wind["cloud_center_x"]).reshape(-1)[0]) == -2.0
        assert float(np.asarray(wind["cloud_center_y"]).reshape(-1)[0]) == 0.0
        assert float(np.asarray(wind["cloud_radius"]).reshape(-1)[0]) == 0.30
        assert float(np.asarray(wind["interface_width"]).reshape(-1)[0]) == 0.06

    with h5py.File(probe_h5, "r") as probes:
        assert sorted(probes["signals"].keys()) == ["Bx", "By", "P", "Vx", "Vy", "cme_fraction", "rho"]
        assert _read_text_scalar(probes["metadata/probe_preset"]) == "cme_surrogate_v1"
        times = np.asarray(probes["time/sim_time"], dtype=np.float64)
        tracer = _read_probe_cube(probes["signals/cme_fraction"], len(times))
        sensor_x = np.asarray(probes["sensor_x"], dtype=np.float64)
        sensor_y = np.asarray(probes["sensor_y"], dtype=np.float64)

        assert times[0] == 0.0
        assert times[-1] >= 10.0 - 1.0e-8
        assert tracer.shape[1:] == (5, 5)
        assert np.allclose(sensor_x[0], [1.70, 1.85, 2.00, 2.15, 2.30], atol=1.0e-12)
        assert np.allclose(sensor_y[:, 0], [-0.30, -0.15, 0.00, 0.15, 0.30], atol=1.0e-12)
        assert float(np.max(tracer[:, 2, 2])) > 1.0e-3, "Central probe should detect the passing CME surrogate"


def test_cme_surrogate_case_honors_runtime_geometry_overrides(run_sim):
    h5 = run_sim(
        problem_type=6,
        N=48,
        h5_name="cme_surrogate_t5_fields.h5",
        timeout=240,
        extra_args=[
            "wind_case=cme_surrogate_v1",
            "probe_preset=cme_surrogate_v1",
            "wind_t_final=5.0",
            "wind_domain_min=-10.0",
            "wind_domain_max=10.0",
            "wind_x_cme0=-8.0",
            "probe_x_center=5.0",
            "probe_y_center=0.0",
        ],
    )
    probe_h5 = h5.parent / "probes.h5"
    assert probe_h5.exists(), f"Expected probe output alongside fields: {probe_h5}"

    with h5py.File(h5, "r") as fields:
        field_times = np.asarray(fields["time/sim_time"], dtype=np.float64)
        domain = fields["domain_metadata"]
        wind = fields["wind_tunnel_metadata"]
        assert np.isclose(float(np.asarray(domain["domain_min"]).reshape(-1)[0]), -10.0, atol=1.0e-12)
        assert np.isclose(float(np.asarray(domain["domain_max"]).reshape(-1)[0]), 10.0, atol=1.0e-12)
        assert np.isclose(field_times[-1], 5.0, atol=1.0e-8)
        assert np.isclose(float(np.asarray(wind["final_time"]).reshape(-1)[0]), 5.0, atol=1.0e-8)
        assert np.isclose(float(np.asarray(wind["cloud_center_x"]).reshape(-1)[0]), -8.0, atol=1.0e-12)

    with h5py.File(probe_h5, "r") as probes:
        probe_times = np.asarray(probes["time/sim_time"], dtype=np.float64)
        sensor_x = np.asarray(probes["sensor_x"], dtype=np.float64)
        sensor_y = np.asarray(probes["sensor_y"], dtype=np.float64)
        assert np.isclose(probe_times[-1], 5.0, atol=1.0e-8)
        assert np.allclose(sensor_x[0], [4.70, 4.85, 5.00, 5.15, 5.30], atol=1.0e-12)
        assert np.allclose(sensor_y[:, 0], [-0.30, -0.15, 0.00, 0.15, 0.30], atol=1.0e-12)
