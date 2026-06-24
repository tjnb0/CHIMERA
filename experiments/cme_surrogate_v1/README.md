# CME Surrogate V1 Experiment

This directory stores the reproducible design artifacts for the first-version CME-surrogate dataset.

## Files
- `design.yaml`: authoritative experiment configuration.
- `pilot_cases.csv`: four named pilot scenarios across the tested resolutions.
- `pilot_results.csv`: verified pilot outcomes used to choose the production resolution.
- `manifest.csv`: the full `1024`-case Sobol design.
- `derived_parameters.csv`: derived physical and diagnostic columns for each case.
- No split-membership file is generated in this version; the manifest uses a single compatibility label, `split=all`.

## Verified Configuration
- `problem_type=6`
- `wind_case=cme_surrogate_v1`
- `probe_preset=cme_surrogate_v1`
- configured domain: `x,y in [-4,4]`
- `production_cases=1024`
- `production_resolution=256`
- `Nt=768`
- `chi in [2.0, 5.0]`
- cohort label: `all`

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
- Note: The configured CME-surrogate domain has since been expanded to `[-4,4]`, and the `chi` sweep has since been narrowed to `[2,5]` so the surrogate blobs are less dense. Refresh `pilot_results.csv` before using the checked-in pilot timing or production estimates for the next launch.
- The pilot ran `12` total simulations: four named cases at resolutions `160`, `192`, and `256`.
- `passes_pilot_criteria` totals were `0/4` at `160`, `0/4` at `192`, and `4/4` at `256`.
- Mean wall times were about `25.30 s` at `160`, `44.80 s` at `192`, and `110.83 s` at `256`.
- The verified estimated production runtime at `8` concurrent jobs is `14117.34 s` or about `3.92 h`.

## Verified Smoke Status
- The bounded acceptance subset completed `5` cases: `case_000000`, `case_000001`, `case_000002`, `case_000003`, and `case_000018`.
- These five cases all live in the single checked-in cohort label, `all`.
- The verified recovery drill deleted one completed `probes.h5`, rebuilt status to `incomplete`, and restored the case with `--restart-incomplete`.
- The current smoke status summary is stored under `outputs/cme_surrogate_v1/status_summary.json` and `outputs/cme_surrogate_v1/experiment_summary.json`.

## Verified Run Artifacts
- Completed run directories now contain `fields.h5`, `probes.h5`, `status.json`, `field_evolution.png`, `probe_signals.png`, `probe_peak_maps.png`, and `plot_manifest.json`.
- `probe_signals.png` now plots individual sensor traces for each channel instead of only plotting a mean/range summary.
- `scripts/run_cme_surrogate_ensemble.py --verify` backfills those plot artifacts for older completed runs if they are missing.

## Monitoring And Recovery
- Every active case writes `runs/<case_id>/heartbeat.json` while CHIMERA is running.
- `heartbeat.json` records the active PID, timestamps, elapsed wall time, command, paths, log size, HDF5 sizes, last log line, target final time, inferred latest simulation time, inferred field snapshot count, inferred probe sample count, and current status.
- `--live-log` prints concise status lines without dumping the full solver stdout; the complete stdout/stderr stream still goes to `run.log`.
- `--inspect-running` reports active cases with PID, elapsed time, heartbeat age, latest inferred time, file sizes, the last log line, and whether progress still looks active or stalled.
- Status categories now include `pending`, `running`, `completed`, `failed`, `incomplete`, `corrupted`, `terminated`, `stalled`, `timeout`, and `stale`.
- `--resume` skips valid completed runs, reruns `pending`, `failed`, `terminated`, `stalled`, `timeout`, `incomplete`, and `corrupted` cases, and leaves `stale` cases alone unless `--restart-stale` is requested.
- On this laptop, start production with `--jobs 1` and use at most `--jobs 2` unless you have a strong reason to go higher. The runner warns when `--jobs` exceeds `4` or the detected physical-core count.
- After a manual kill or Ctrl+C, run `--status` or `--inspect-running` first, then restart with `--resume --jobs 1` so interrupted cases are picked up cleanly and completed cases are skipped.
