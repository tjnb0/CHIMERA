# CME Surrogate Dataset

This document records the first-version CME-surrogate dataset workflow that was verified in this workspace on 2026-06-24.

## Boundary verification and downstream use

The inlet regression in `tests/physics/test_cme_surrogate_case.py::test_fast_cme_inlet_and_late_probe_signals` uses the five inputs from `case_000124`. Keep the cloud at x = −2, the sensor center at x = 2 and the cell size at 0.125. The 48² and 72² boxes both end at x = 3. The regression checks the inlet field and compares all 25 probes over the last quarter of the run.

For a longer check, run the same inputs to t = 16 on 64² [−3, 5]² and 96² [−7, 5]². These measurements compare the original `60ed5bd` build with the corrected open-face update using one OpenMP thread.

| Quantity | Original | Corrected |
| --- | ---: | ---: |
| Peak absolute By along the 64² inlet at t = 16 | 1.373 | 0.000794 |
| Mean absolute face divergence over the 64² domain at t = 16 | 0.01686 | 1.84e−14 |
| RMS difference in Bx between boxes at the probes | 0.20056 | 0.00276 |
| RMS difference in Vx between boxes at the probes | 0.19847 | 0.00223 |

RMS uses the difference between the two boxes for each build, over 25 probes and times 12.01 through 16 at intervals of 0.01. The longer box also changes the period in y. These differences measure sensitivity to box size. Periodic returns and reflections from prescribed inflow or zero-gradient outflow can still affect a signal. Check the intended time window and resolution before using a smaller production domain.

Use fresh pilot and ensemble directories for the corrected solver. The portable manifest retains its design-only `parameter_hash`. Starting the first case records the executable's SHA-256 in `solver.sha256`. Each launched case also records `solver_sha256` in `parameters.json`, `status.json` and the run index. A pending-only dry run leaves the build undecided. A rebuilt binary with different bytes needs a fresh directory, even if the source commit is unchanged. Record the GitHub commit and build environment separately.

Resume and pilot reuse check the executable and existing case metadata before launching work. Verification and consolidation compare the recorded identities offline. Keep the entire experiment directory together when moving it. Existing unversioned results cannot be safely assigned a build. Inspect a single case with `scripts/validate_cme_surrogate_run.py --case-id` to diagnose a stale record. A restart flag or `--include-flagged` cannot bypass these checks. Exported datasets carry the build digest in the HDF5 root attribute `solver_sha256` and in `dataset_summary.json`.

The pilot computes the tracer centroid from columns for x and rows for y. Run validation and export check increasing finite sample times from zero through the requested final time, the requested 5×5 sensor grid and finite samples in all seven channels. The native Fortran writer stores time last as read by h5py. For five samples, the reader uses `metadata/sampling_mode=native_timestep` to distinguish a native cube from a time-first fixture.

## Scope
- `Verified`: The solver case is a controlled MHD surrogate, not a realistic CME model.
- `Verified`: The ML target is `simulation parameters -> 5x5 probe time-series signals`.
- `Verified`: The implementation lives on top of `problem_type=6` with `wind_case=cme_surrogate_v1` and `probe_preset=cme_surrogate_v1`.
- `Verified`: The current production-sized manifest contains `512` cases, but the verified acceptance run in this workspace remained a bounded smoke subset with `5` completed cases.

## Physical Contract
- `Verified`: Domain: `x,y in [-5, 5]`.
- `Verified`: Boundary conditions: `xlo=inflow`, `xhi=outflow`, `ylo=periodic`, `yhi=periodic`.
- `Verified`: Ambient wind points in `+x` with `rho_w=1`, `p_w=1`, `Vy_w=0`, `By_w=0`.
- `Verified`: The magnetic field is uniform and aligned with `+x`, with `Bx_w = sqrt(2 / beta_w)` in the code's normalization.
- `Verified`: The injected blob starts at `x_cme0=-2.0`, `y_cme0=b * R0`, with `R0=0.30` and `interface_width=0.06`.
- `Verified`: The current checked-in design integrates each production case to `t_final=10.0`.
- `Verified`: Pressure equilibrium is enforced at startup: `p_cme = p_w`.
- `Verified`: Density uses `rho_cme = chi * rho_w`.
- `Verified`: Velocity uses `U_cme = U_sw + DeltaU`, with both ambient and blob `Vy=0`.

## Design Parameters
- `Verified`: `U_sw in [0.4, 0.8]`
- `Verified`: `DeltaU in [0.6, 1.2]`
- `Verified`: `chi in [2.0, 5.0]`
- `Verified`: `beta_w in [0.5, 8.0]`
- `Verified`: `impact_parameter_b in [-0.5, 0.5]`
- `Verified`: Design sampling uses scrambled Sobol with seed `20260622`.
- `Verified`: The checked-in `512`-case manifest uses a single compatibility cohort label, `split=all`; no train/validation/test partition files are generated in this version.

## Derived Tables
- `Verified`: `experiments/cme_surrogate_v1/derived_parameters.csv` stores:
  `U_cme`, `U_rel`, `Ms_sw`, `Ms_cme`, `Ms_rel`, `MA_sw`, `MA_cme`, `MA_rel`, `Mf_sw`, `Mf_cme`, `Mf_rel`, `Bx_w`, `magnetic_pressure`, `ram_pressure_sw`, `ram_pressure_cme`, `ram_pressure_rel`, `t_cc`, `ballistic_arrival_time`, `cells_per_radius`, `final_time`.

## Probe Contract
- `Verified`: Probe output is solver-native and written to `probes.h5` alongside `fields.h5`.
- `Verified`: The runner can now optionally delete `fields.h5` after successful validation and plot generation, but the probe file and derived status metrics remain.
- `Verified`: The preset is a `5 x 5` sensor grid centered at `(2.0, 0.0)`.
- `Verified`: With `R0=0.30`, the coordinates are:
  `x = [1.70, 1.85, 2.00, 2.15, 2.30]`
  `y = [-0.30, -0.15, 0.00, 0.15, 0.30]`
- `Verified`: Channels are `rho`, `P`, `Vx`, `Vy`, `Bx`, `By`, and `cme_fraction`.
- `Verified`: `probes.h5` stores root datasets `sensor_x`, `sensor_y`; `time/sim_time`; `signals/<channel>`; and `metadata/{probe_preset,sampling_mode,sensor_count_x,sensor_count_y,channel_count}`.

## Per-Run Visualization Artifacts
- `Verified`: Every completed ensemble run now emits `field_evolution.png`, `field_evolution_magnetic_vectors.png`, `probe_signals.png`, `probe_peak_maps.png`, and `plot_manifest.json` next to `fields.h5`, `probes.h5`, and `status.json`.
- `Verified`: `field_evolution.png` samples four field snapshots and renders `rho`, `cme_fraction`, `Vx`, and `|B|`.
- `Verified`: `field_evolution_magnetic_vectors.png` samples the same snapshots and overlays magnetic-field vectors on `rho`, `cme_fraction`, and `|B|` so field deflection/compression is visible directly.
- `Verified`: `probe_signals.png` shows the individual sensor traces for all seven probe channels instead of only plotting a mean/range envelope.
- `Verified`: `probe_peak_maps.png` maps peak `rho`, peak `P`, peak `|B|`, and tracer fluence across the `5 x 5` sensor array.
- `Verified`: `scripts/run_cme_surrogate_ensemble.py --verify` backfills these plot artifacts for already-completed runs if they are missing.

## Verified Entry Points
Generate or refresh the design:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/generate_cme_surrogate_design.py --config experiments/cme_surrogate_v1/design.yaml
```

Estimate production runtime from the pilot:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --estimate-only --jobs 1
```

Create a fresh pending run index and print commands without launching:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --new-run --dry-run --limit 4
```

Run or resume selected cases:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --resume --limit 4 --jobs 1 --live-log
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --resume --case-id case_000018 --jobs 1 --live-log
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --resume --jobs 1 --live-log --delete-field-h5-after-postprocess
```

Inspect active cases, rebuild status, and verify outputs:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --inspect-running --stall-timeout 900
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --status
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --verify
```

Run one live-debug case:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --case-id case_000012 --jobs 1 --live-log --heartbeat-interval 30 --hdf5-check-interval 120 --stall-timeout 900 --resume
```

Rerun interrupted work after a manual kill or Ctrl+C:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --resume --jobs 1 --live-log --heartbeat-interval 60 --hdf5-check-interval 300 --stall-timeout 1800
```

Consolidate completed probe outputs into one dataset and summarize it:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/consolidate_cme_surrogate_dataset.py --experiment outputs/cme_surrogate_v1 --manifest experiments/cme_surrogate_v1/manifest.csv
OMP_NUM_THREADS=1 .venv/bin/python scripts/summarize_cme_surrogate_dataset.py --experiment outputs/cme_surrogate_v1
```

## Run-Index Contract
- New `run_index.csv` files include
  `case_id`, `split`, `parameter_hash`, `solver_sha256`, `status`, `completion_fraction`, `started_at`, `finished_at`, `wall_time_s`, `exit_code`, `run_dir`, `command_file`, `log_file`, `parameters_file`, `status_file`, `heartbeat_file`, `field_h5`, `probe_h5`, `final_time_target`, `final_time_reached`, `n_probe_samples`, `n_field_snapshots`, `min_rho`, `min_pressure`, `min_cme_fraction`, `max_cme_fraction`, `tracer_mass_closure_error`, `max_avg_abs_divB`, `central_probe_arrival_time`, `quality_pass`, `failure_reason`, `all_required_probe_channels`, `central_probe_detects_tracer`, `peak_central_density`, `peak_central_pressure`, `peak_central_dynamic_pressure`, `peak_central_bmag`, `central_tracer_fluence`.
- `Verified`: Status categories now include `pending`, `running`, `completed`, `failed`, `incomplete`, `corrupted`, `terminated`, `stalled`, `timeout`, and `stale`.
- `Verified`: `--status` and `--verify` preserve `terminated`, `stalled`, and `timeout` outcomes so interrupted cases stay visible during recovery.
- `Verified`: The run-local `status.json` file for completed cases now also records `plot_manifest` and a `plot_files` mapping, even though those plot paths are not part of `run_index.csv`.
- `Verified`: The verified recovery drill removed one completed case's `probes.h5`, `--verify` downgraded it to `incomplete`, and `--restart-incomplete --case-id case_000000` restored it to `completed`.

## Live Monitoring And Recovery
- `Verified`: Each active case now writes `outputs/cme_surrogate_v1/runs/<case_id>/heartbeat.json` while CHIMERA is still running.
- `Verified`: `heartbeat.json` records `case_id`, `pid`, `started_at`, `last_heartbeat_at`, `elapsed_wall_time_s`, `command`, `log_file`, `field_h5`, `probe_h5`, `field_h5_size_bytes`, `probe_h5_size_bytes`, `run_log_size_bytes`, `last_log_line`, `final_time_target`, `inferred_latest_time`, `inferred_n_field_snapshots`, `inferred_n_probe_samples`, `status`, `last_progress_at`, `progress_age_s`, and `progress_active`.
- `Verified`: `--live-log` prints concise monitor lines such as `case_000012 elapsed=620s log=1.2MB field=80.0MB probes=4.0MB latest_t=1.84/10.00 snapshots=37 probe_samples=492 status=running`.
- `Verified`: By default the runner keeps `fields.h5`. `--delete-field-h5-after-postprocess` is an opt-in mode that removes `fields.h5` only after validation and plot generation succeed, so later `--status` and `--verify` still treat the run as completed.
- `Verified`: Stall detection is conservative: a case is only marked `stalled` when the log size, field size, probe size, inferred latest time, inferred field snapshot count, and inferred probe sample count all remain unchanged longer than `--stall-timeout`.
- `Verified`: `--max-runtime` marks a case `timeout` only on wall-clock duration; it does not override active progress detection before that limit is reached.
- `Verified`: `--inspect-running` does not launch new work. It reports PID, elapsed time, heartbeat age, latest inferred time, output sizes, last log line, and whether progress still appears active.
- `Verified`: `--resume` skips valid `completed` cases, reruns `pending`, `failed`, `terminated`, `stalled`, `timeout`, `incomplete`, and `corrupted` cases, and leaves `stale` cases alone unless `--restart-stale` is requested explicitly.
- `Verified`: On this laptop, safe production defaults are `--jobs 1` and at most `--jobs 2`. The runner warns when `--jobs` exceeds `4` or the detected physical-core count because CHIMERA can be CPU- and memory-heavy.

## Pilot And Smoke Results
- `Verified`: The pilot suite ran `12` cases: four named scenarios at resolutions `160`, `192`, and `256`.
- `Verified`: `passes_pilot_criteria` counts by resolution were `160 -> 0/4`, `192 -> 0/4`, `256 -> 4/4`, so `production_resolution=256`.
- `Verified`: Mean pilot wall times were approximately `19.64 s` at `160`, `35.23 s` at `192`, and `86.07 s` at `256`.
- `Verified`: The `slow_low_chi_strong_field` pilot completed cleanly at all three resolutions but never crossed the center probe threshold, so its per-run `quality_pass` flag remained false even though the solver stayed stable.
- Note: The configured CME-surrogate domain has since been expanded to `[-5,5]`, the production manifest has since been reduced to `512` cases, and the checked-in design now runs to `t_final=10.0`. Regenerate design artifacts and rerun the pilot before trusting the checked-in pilot timing or production estimates for the next launch.
- Note: The interrupted production run in `outputs/cme_surrogate_v1_prod512_delete_fields_20260704` belongs to the older `t_final=6.0` manifest and should not be resumed after the `t_final=10.0` regeneration.
- `Verified`: The bounded smoke subset currently contains five completed cases:
  `case_000000`, `case_000001`, `case_000002`, `case_000003`, and `case_000018`.
- `Verified`: Their wall times ranged from about `105.66 s` to `128.48 s`, and all five passed the built-in quality checks.
- `Verified`: The checked-in smoke subset still consists of five completed example cases, but any exact pending/excluded counts from the older `1024`-case manifest should be treated as stale after the move to `512` cases.
- `Verified`: A fresh one-case `--new-run` smoke in `/private/tmp/cme_surrogate_plot_smoke.0bFqss` completed `case_000000` in about `117.98 s` and wrote the same plot artifact set automatically.

## Consolidated Dataset Artifacts
- `Verified`: Consolidation writes `outputs/cme_surrogate_v1/dataset/dataset.h5` and `dataset_summary.json`.
- `Verified`: The current smoke dataset shape is `signals (5, 768, 5, 5, 7)`, with `inputs (5, 5)` and `derived_parameters (5, 20)`.
- `Verified`: The checked-in smoke dataset summary still reports `cohort_label=all`, `quality_filtered=true`, and `n_cases=5`; exact excluded-case counts from the older `1024`-case manifest are now stale.
- `Verified`: `outputs/cme_surrogate_v1/experiment_summary.json` now provides a compact view of run-index counts, dataset size, signal ranges, and example excluded cases without printing the entire time grid.
