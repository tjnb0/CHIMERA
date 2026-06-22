# Wind-Tunnel Test Matrix

This page separates the permanent regression surface from the slower characterization runs for the expanded `problem_type=6` wind-tunnel family.

## Permanent Tests
- `Verified`: `tests/physics/test_wind_tunnel.py::test_wind_tunnel_problem_runs_and_cloud_moves_left` preserves the original baseline regression.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py::test_legacy_baseline_and_explicit_baseline_are_identical` requires omitted `wind_case` and `wind_case=baseline` to be field-identical, time-identical, and metadata-identical apart from the explicit argument string.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py::test_coordinate_translation_invariance_for_shifted_baseline` requires a translated square domain with the same relative initialization to produce identical arrays and timestep history while the coordinate metadata shifts by the expected offset.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py::test_large_baseline_coordinate_metadata` requires the large tunnel to report `domain=[-2,2]`, `dx=4/N`, cloud center `(1,0)`, radius `0.2`, and consistent tracer geometry in physical coordinates.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py::test_named_case_initialization_metadata` checks every named case for intended `chi`, wind speed or Mach number, `beta`, `Bx`, geometry, final time, and tracer-enabled metadata.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py::test_large_static_control_short_time_stability` checks tracer-centroid drift, tracer-mass conservation, bulk-velocity suppression, transverse symmetry, positivity, budget closure, and controlled `avg(|divB|)` for the near-equilibrium control.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py::test_large_parallel_sign_reversal_symmetry` requires `large_baseline` and `large_magnetic_parallel` to match in scalar MHD/tracer fields while `Bx` and `By` reverse sign.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py::test_named_case_short_completion_matrix` runs the named cases at modest resolution and requires successful completion, finite values, positive `rho/P`, bounded `cme_fraction`, correct wind direction, tracer-budget closure, and finite divergence diagnostics.
- `Verified`: `tests/structural/test_structural.py` checks that `domain_metadata` and `wind_tunnel_metadata` are present in `problem_type=6` outputs.
- `Verified`: `tests/structural/test_wind_tunnel_analysis_tools.py` checks the progress-log `avg(|divB|)` parser, nearest-time divergence assignment, and magnetic left/right orientation report.

## Characterization Runs
- `Verified`: `scripts/run_wind_tunnel_matrix.py` runs the explicit large-domain case list at `N=128`, plus `large_baseline` again at `N=256`.
- `Verified`: The matrix intentionally stays small and one-factor-at-a-time; it does not form a full Cartesian product.
- `Verified`: The large-domain reference resolutions are `6.4` cells per cloud radius at `N=128` and `12.8` cells per cloud radius at `N=256`.
- `Verified`: Physical time, not `t/t_cc`, is the primary comparison coordinate in the generated CSVs and figures.
- `Verified`: The permanent suite is intentionally faster and smaller than the characterization matrix; the full matrix belongs under `outputs/expanded_wind_tunnel/matrix/` and is not committed.

## Output Contract
- `Verified`: The reusable matrix analysis writes `cases.csv`, `fixed_time_metrics.csv`, `resolution_metrics.csv`, `magnetic_vector_metrics.csv`, `summary.md`, and the comparison PNGs under `outputs/expanded_wind_tunnel/matrix/`.
- `Verified`: The magnetic-visualization output set is:
  `magnetic_vector_evolution_parallel.png`
  `magnetic_vector_evolution_antiparallel.png`
  `magnetic_vector_parallel_vs_antiparallel.png`
  `magnetic_vector_magnetic_vs_hydro.png`
  `magnetic_field_lines_parallel.png`
  `magnetic_vector_sign_reversal.png`
  `magnetic_plot_orientation_check.txt`
- `Verified`: The orientation check must report the initial snapshot time, median/min/max `Bx`, median/min/max `By`, `max_abs_By`, vector count, expected direction, and observed direction for `large_baseline` and `large_magnetic_parallel`.

## Runtime Split
- `Verified`: The permanent tests are appropriate for routine regression and CI-like runs.
- `Verified`: The matrix scripts are appropriate for scientific characterization and figure regeneration.
- `Verified`: The matrix scripts do not delete unrelated outputs and stop on the first failed run.
