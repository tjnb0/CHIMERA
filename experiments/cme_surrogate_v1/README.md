# CME Surrogate V1 Experiment

This directory stores the reproducible design artifacts for the first-version CME-surrogate dataset.

## Files
- `design.yaml`: authoritative experiment configuration.
- `pilot_cases.csv`: four named pilot scenarios across the tested resolutions.
- `pilot_results.csv`: verified pilot outcomes used to choose the production resolution.
- `manifest.csv`: the full `512`-case Sobol design.
- `derived_parameters.csv`: derived physical and diagnostic columns for each case.
- No split-membership file is generated in this version; the manifest uses a single compatibility label, `split=all`.

## Verified Configuration
- `problem_type=6`
- `wind_case=cme_surrogate_v1`
- `probe_preset=cme_surrogate_v1`
- configured domain: `x,y in [-5,5]`
- `production_cases=512`
- `production_resolution=256`
- `t_final=10.0`
- `Nt=768`
- `chi in [2.0, 5.0]`
- cohort label: `all`

## Running the corrected solver

Keep the older outputs for comparison. Start a fresh directory for a new build. For example, to run one production case after building CHIMERA, use

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1_open_edges --new-run --limit 1
```

Use that same `--experiment` path with `--resume`, `--verify` and the consolidation script. For a fresh resolution pilot, use `--force-pilot --output-dir outputs/cme_surrogate_v1_open_edges` with the design generator. The generator writes design tables alongside the supplied YAML file.

The runner checks the design hash and the SHA-256 of the actual executable. Keep `solver.sha256`, `run_index.csv` and `runs/` together. Older results without a recorded build and runs from different binaries cannot be combined or resumed together. A rebuild that changes the executable bytes requires a fresh directory. The exported `dataset.h5` records `solver_sha256` as a root attribute for downstream projects.

## Verified Commands
Generate or refresh the design:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/generate_cme_surrogate_design.py --config experiments/cme_surrogate_v1/design.yaml
```

Estimate the production runtime from pilot timing:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --estimate-only --jobs 1
```

Create a new pending run index without launching the full ensemble:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --new-run --dry-run --limit 4
```

Run or resume bounded subsets:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --resume --limit 4 --jobs 1 --live-log
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --resume --case-id case_000018 --jobs 1 --live-log
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --resume --jobs 1 --live-log --delete-field-h5-after-postprocess
```

Inspect active work, refresh status, verify outputs, and rerun interrupted work:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --inspect-running --stall-timeout 900
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --status
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --verify
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --resume --jobs 1 --live-log --heartbeat-interval 60 --hdf5-check-interval 300 --stall-timeout 1800
```

Run one monitored debug case:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --case-id case_000012 --jobs 1 --live-log --heartbeat-interval 30 --hdf5-check-interval 120 --stall-timeout 900 --resume
```

Consolidate completed cases into one ML-ready dataset:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/consolidate_cme_surrogate_dataset.py --experiment outputs/cme_surrogate_v1 --manifest experiments/cme_surrogate_v1/manifest.csv
OMP_NUM_THREADS=1 .venv/bin/python scripts/summarize_cme_surrogate_dataset.py --experiment outputs/cme_surrogate_v1
```

## Verified Pilot Outcome
- Note: The checked-in `pilot_results.csv` reflects the earlier `[-4,4]`, `t_final=6.0` configuration and should be refreshed again before using its timing numbers for a new `[-5,5]`, `t_final=10.0` launch.
- The pilot ran `12` total simulations: four named cases at resolutions `160`, `192`, and `256`.
- `passes_pilot_criteria` totals were `0/4` at `160`, `0/4` at `192`, and `4/4` at `256`.
- Mean wall times were about `19.64 s` at `160`, `35.23 s` at `192`, and `86.07 s` at `256`.
- The `slow_low_chi_strong_field` pilot remained numerically stable at all three resolutions but never crossed the center probe threshold, so its run-local `quality_pass` flag stayed false.
- The currently checked-in runtime estimates also belong to that earlier `[-4,4]`, `t_final=6.0` pilot and should be recomputed after the next pilot refresh.

## Current Restart Note
- The interrupted production run in `outputs/cme_surrogate_v1_prod512_delete_fields_20260704` was launched with the older `t_final=6.0` manifest. Do not resume it after regenerating the `t_final=10.0` design; start the next production run in a fresh experiment directory.

## Verified Smoke Status
- The bounded acceptance subset completed `5` cases: `case_000000`, `case_000001`, `case_000002`, `case_000003`, and `case_000018`.
- These five cases all live in the single checked-in cohort label, `all`.
- The verified recovery drill deleted one completed `probes.h5`, rebuilt status to `incomplete`, and restored the case with `--restart-incomplete`.
- The current smoke status summary is stored under `outputs/cme_surrogate_v1/status_summary.json` and `outputs/cme_surrogate_v1/experiment_summary.json`.

## Verified Run Artifacts
- Completed run directories now contain `fields.h5`, `probes.h5`, `status.json`, `field_evolution.png`, `field_evolution_magnetic_vectors.png`, `probe_signals.png`, `probe_peak_maps.png`, and `plot_manifest.json`.
- `field_evolution.png` now shows four scalar rows across the sampled times: `rho`, `cme_fraction`, `Vx`, and `|B|`.
- `field_evolution_magnetic_vectors.png` overlays the magnetic-field vectors on `rho`, `cme_fraction`, and `|B|` so the field geometry is visible alongside the scalar evolution.
- `probe_signals.png` now plots individual sensor traces for each channel instead of only plotting a mean/range summary.
- `scripts/run_cme_surrogate_ensemble.py --verify` backfills those plot artifacts for older completed runs if they are missing.
- By default the runner keeps `fields.h5`. If `--delete-field-h5-after-postprocess` is used, it validates and plots first, then deletes `fields.h5` to save disk while keeping the run marked completed.

## Monitoring And Recovery
- Every active case writes `runs/<case_id>/heartbeat.json` while CHIMERA is running.
- `heartbeat.json` records the active PID, timestamps, elapsed wall time, command, paths, log size, HDF5 sizes, last log line, target final time, inferred latest simulation time, inferred field snapshot count, inferred probe sample count, and current status.
- `--live-log` prints concise status lines without dumping the full solver stdout; the complete stdout/stderr stream still goes to `run.log`.
- `--inspect-running` reports active cases with PID, elapsed time, heartbeat age, latest inferred time, file sizes, the last log line, and whether progress still looks active or stalled.
- Status categories now include `pending`, `running`, `completed`, `failed`, `incomplete`, `corrupted`, `terminated`, `stalled`, `timeout`, and `stale`.
- `--resume` skips valid completed runs, reruns `pending`, `failed`, `terminated`, `stalled`, `timeout`, `incomplete`, and `corrupted` cases, and leaves `stale` cases alone unless `--restart-stale` is requested.
- On this laptop, start production with `--jobs 1` and use at most `--jobs 2` unless you have a strong reason to go higher. The runner warns when `--jobs` exceeds `4` or the detected physical-core count.
- After a manual kill or Ctrl+C, run `--status` or `--inspect-running` first, then restart with `--resume --jobs 1` so interrupted cases are picked up cleanly and completed cases are skipped.
