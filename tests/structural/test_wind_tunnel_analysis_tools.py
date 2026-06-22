import importlib.util
import math
import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS_DIR = REPO_ROOT / "scripts"


def _load_script_module(module_name, file_name):
    if str(SCRIPTS_DIR) not in sys.path:
        sys.path.insert(0, str(SCRIPTS_DIR))
    spec = importlib.util.spec_from_file_location(module_name, SCRIPTS_DIR / file_name)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_parse_stdout_log_reads_progress_prefixed_divb_lines(tmp_path):
    awt = _load_script_module("analyze_wind_tunnel_module", "analyze_wind_tunnel.py")
    log_path = tmp_path / "run.log"
    log_path.write_text(
        "  1%:  t =  0.020  , avg(|divB|) =  1.1772E-15\n"
        " 50%:  t =  1.000  , avg(|divB|) =  4.5107E-05\n"
    )

    _, divb, timing = awt.parse_stdout_log(log_path)

    assert divb == [(0.02, 1.1772e-15), (1.0, 4.5107e-05)]
    assert math.isnan(timing["wall_time_s"])


def test_summarize_run_aligns_divb_to_nearest_snapshot_time():
    awt = _load_script_module("analyze_wind_tunnel_module_2", "analyze_wind_tunnel.py")
    shape = (3, 4, 4)
    ones = np.ones(shape, dtype=np.float64)
    zeros = np.zeros(shape, dtype=np.float64)
    data = {
        "rho": ones.copy(),
        "pth": ones.copy(),
        "bx": ones.copy(),
        "by": zeros.copy(),
        "vx": zeros.copy(),
        "vy": zeros.copy(),
        "times": np.array([0.01, 0.02, 0.03], dtype=np.float64),
        "gamma": 5.0 / 3.0,
        "cme_fraction": ones.copy(),
        "tracer_budget": {},
        "domain": {
            "domain_min": -2.0,
            "domain_max": 2.0,
            "domain_length": 4.0,
            "dx": 1.0,
            "N": 4,
        },
        "wind_meta": {"wind_case": "unit_test_case"},
    }

    rows = awt.summarize_run(data, [(0.02, 1.0e-4), (0.03, 2.0e-4)], {"rho": 1.0}, strip_cells=1)

    assert rows[0]["avg_abs_divB"] == 1.0e-4
    assert rows[1]["avg_abs_divB"] == 1.0e-4
    assert rows[2]["avg_abs_divB"] == 2.0e-4


def test_write_orientation_check_reports_left_and_right_cases(tmp_path):
    awtm = _load_script_module("analyze_wind_tunnel_matrix_module", "analyze_wind_tunnel_matrix.py")
    output_path = tmp_path / "orientation.txt"

    def make_bundle(sign):
        return {
            "data": {
                "times": np.array([0.01], dtype=np.float64),
                "bx": np.full((1, 8, 8), sign, dtype=np.float64),
                "by": np.zeros((1, 8, 8), dtype=np.float64),
                "domain": {
                    "domain_min": -2.0,
                    "domain_max": 2.0,
                    "domain_length": 4.0,
                    "dx": 0.5,
                    "N": 8,
                },
            }
        }

    bundles_by_key = {
        ("large_magnetic_parallel", 128): make_bundle(-1.0),
        ("large_baseline", 128): make_bundle(1.0),
    }

    awtm.write_orientation_check(bundles_by_key, stride=2, output_path=output_path)
    text = output_path.read_text()

    assert "case=large_magnetic_parallel" in text
    assert "observed_arrow_direction=left" in text
    assert "case=large_baseline" in text
    assert "observed_arrow_direction=right" in text
    assert "max_abs_By=0.000000000000e+00" in text
