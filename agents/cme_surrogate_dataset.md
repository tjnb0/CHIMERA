# CME Surrogate Dataset

This document records the first-version CME-surrogate dataset workflow that was verified in this workspace on 2026-06-23.

## Scope
- `Verified`: The solver case is a controlled MHD surrogate, not a realistic CME model.
- `Verified`: The ML target is `simulation parameters -> 5x5 probe time-series signals`.
- `Verified`: The implementation lives on top of `problem_type=6` with `wind_case=cme_surrogate_v1` and `probe_preset=cme_surrogate_v1`.
- `Verified`: The production-sized manifest contains `1024` cases, but the verified acceptance run in this workspace remained a bounded smoke subset with `5` completed cases.

## Physical Contract
- `Verified`: Domain: `x,y in [-3, 3]`.
- `Verified`: Boundary conditions: `xlo=inflow`, `xhi=outflow`, `ylo=periodic`, `yhi=periodic`.
- `Verified`: Ambient wind points in `+x` with `rho_w=1`, `p_w=1`, `Vy_w=0`, `By_w=0`.
- `Verified`: The magnetic field is uniform and aligned with `+x`, with `Bx_w = sqrt(2 / beta_w)` in the code's normalization.
- `Verified`: The injected blob starts at `x_cme0=-2.0`, `y_cme0=b * R0`, with `R0=0.30` and `interface_width=0.06`.
- `Verified`: Pressure equilibrium is enforced at startup: `p_cme = p_w`.
- `Verified`: Density uses `rho_cme = chi * rho_w`.
- `Verified`: Velocity uses `U_cme = U_sw + DeltaU`, with both ambient and blob `Vy=0`.

## Design Parameters
- `Verified`: `U_sw in [0.4, 0.8]`
- `Verified`: `DeltaU in [0.6, 1.2]`
- `Verified`: `chi in [6.0, 24.0]`
- `Verified`: `beta_w in [0.5, 8.0]`
- `Verified`: `impact_parameter_b in [-0.5, 0.5]`
- `Verified`: Design sampling uses scrambled Sobol with seed `20260622`.
- `Verified`: The checked-in `1024`-case manifest uses a single compatibility cohort label, `split=all`; no train/validation/test partition files are generated in this version.

## Derived Tables
- `Verified`: `experiments/cme_surrogate_v1/derived_parameters.csv` stores:
  `U_cme`, `U_rel`, `Ms_sw`, `Ms_cme`, `Ms_rel`, `MA_sw`, `MA_cme`, `MA_rel`, `Mf_sw`, `Mf_cme`, `Mf_rel`, `Bx_w`, `magnetic_pressure`, `ram_pressure_sw`, `ram_pressure_cme`, `ram_pressure_rel`, `t_cc`, `ballistic_arrival_time`, `cells_per_radius`, `final_time`.

## Probe Contract
- `Verified`: Probe output is solver-native and written to `probes.h5` alongside `fields.h5`.
- `Verified`: The preset is a `5 x 5` sensor grid centered at `(2.0, 0.0)`.
- `Verified`: With `R0=0.30`, the coordinates are:
  `x = [1.70, 1.85, 2.00, 2.15, 2.30]`
  `y = [-0.30, -0.15, 0.00, 0.15, 0.30]`
- `Verified`: Channels are `rho`, `P`, `Vx`, `Vy`, `Bx`, `By`, and `cme_fraction`.
- `Verified`: `probes.h5` stores root datasets `sensor_x`, `sensor_y`; `time/sim_time`; `signals/<channel>`; and `metadata/{probe_preset,sampling_mode,sensor_count_x,sensor_count_y,channel_count}`.

## Per-Run Visualization Artifacts
- `Verified`: Every completed ensemble run now emits `field_evolution.png`, `probe_signals.png`, `probe_peak_maps.png`, and `plot_manifest.json` next to `fields.h5`, `probes.h5`, and `status.json`.
- `Verified`: `field_evolution.png` samples four field snapshots and renders `rho` plus `cme_fraction`.
- `Verified`: `probe_signals.png` shows the center sensor, array mean, and sensor-range envelope for all seven probe channels.
- `Verified`: `probe_peak_maps.png` maps peak `rho`, peak `P`, peak `|B|`, and tracer fluence across the `5 x 5` sensor array.
- `Verified`: `scripts/run_cme_surrogate_ensemble.py --verify` backfills these plot artifacts for already-completed runs if they are missing.

## Verified Entry Points
Generate or refresh the design:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/generate_cme_surrogate_design.py --config experiments/cme_surrogate_v1/design.yaml
```

Estimate production runtime from the pilot:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --estimate-only --jobs 8
```

Create a fresh pending run index and print commands without launching:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --new-run --dry-run --limit 4
```

Run or resume selected cases:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --resume --limit 4 --jobs 2
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --resume --case-id case_000018 --jobs 1
```

Rebuild status and verify outputs:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --status
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --verify
```

Rerun only incomplete work:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --restart-incomplete --case-id case_000000 --jobs 1
```

Consolidate completed probe outputs into one dataset and summarize it:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/consolidate_cme_surrogate_dataset.py --experiment outputs/cme_surrogate_v1 --manifest experiments/cme_surrogate_v1/manifest.csv
OMP_NUM_THREADS=1 .venv/bin/python scripts/summarize_cme_surrogate_dataset.py --experiment outputs/cme_surrogate_v1
```

## Run-Index Contract
- `Verified`: `outputs/cme_surrogate_v1/run_index.csv` stores:
  `case_id`, `split`, `parameter_hash`, `status`, `completion_fraction`, `started_at`, `finished_at`, `wall_time_s`, `exit_code`, `run_dir`, `command_file`, `log_file`, `parameters_file`, `status_file`, `field_h5`, `probe_h5`, `final_time_target`, `final_time_reached`, `n_probe_samples`, `n_field_snapshots`, `min_rho`, `min_pressure`, `min_cme_fraction`, `max_cme_fraction`, `tracer_mass_closure_error`, `max_avg_abs_divB`, `central_probe_arrival_time`, `quality_pass`, `failure_reason`, `all_required_probe_channels`, `central_probe_detects_tracer`, `peak_central_density`, `peak_central_pressure`, `peak_central_dynamic_pressure`, `peak_central_bmag`, `central_tracer_fluence`.
- `Verified`: Active `running` jobs now remain `running` during `--status` and `--verify` unless they exceed the stale timeout or report a nonzero exit code.
- `Verified`: The run-local `status.json` file for completed cases now also records `plot_manifest` and a `plot_files` mapping, even though those plot paths are not part of `run_index.csv`.
- `Verified`: The verified recovery drill removed one completed case's `probes.h5`, `--verify` downgraded it to `incomplete`, and `--restart-incomplete --case-id case_000000` restored it to `completed`.

## Pilot And Smoke Results
- `Verified`: The pilot suite ran `12` cases: four named scenarios at resolutions `160`, `192`, and `256`.
- `Verified`: `passes_pilot_criteria` counts by resolution were `160 -> 0/4`, `192 -> 0/4`, `256 -> 4/4`, so `production_resolution=256`.
- `Verified`: Mean pilot wall times were approximately `25.30 s` at `160`, `44.80 s` at `192`, and `110.83 s` at `256`.
- `Verified`: `--estimate-only --jobs 8` reported `estimated_wall_time_s=14117.341288968375` and `estimated_wall_time_h=3.921483691380104` for the full `1024`-case manifest.
- `Verified`: The bounded smoke subset currently contains five completed cases:
  `case_000000`, `case_000001`, `case_000002`, `case_000003`, and `case_000018`.
- `Verified`: Their wall times ranged from about `105.66 s` to `128.48 s`, and all five passed the built-in quality checks.
- `Verified`: The current checked-in smoke status summary is `completed=5`, `pending=1019`, with `running=failed=incomplete=corrupted=stale=0`.
- `Verified`: A fresh one-case `--new-run` smoke in `/private/tmp/cme_surrogate_plot_smoke.0bFqss` completed `case_000000` in about `117.98 s` and wrote the same plot artifact set automatically.

## Consolidated Dataset Artifacts
- `Verified`: Consolidation writes `outputs/cme_surrogate_v1/dataset/dataset.h5` and `dataset_summary.json`.
- `Verified`: The current smoke dataset shape is `signals (5, 768, 5, 5, 7)`, with `inputs (5, 5)` and `derived_parameters (5, 20)`.
- `Verified`: The dataset summary reports `cohort_label=all`, `quality_filtered=true`, `n_cases=5`, and `excluded_case_count=1019`.
- `Verified`: `outputs/cme_surrogate_v1/experiment_summary.json` now provides a compact view of run-index counts, dataset size, signal ranges, and example excluded cases without printing the entire time grid.
