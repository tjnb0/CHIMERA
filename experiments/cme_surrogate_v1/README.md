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
- `production_cases=1024`
- `production_resolution=256`
- `Nt=768`
- cohort label: `all`

## Verified Commands
Generate or refresh the design:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/generate_cme_surrogate_design.py --config experiments/cme_surrogate_v1/design.yaml
```

Estimate the production runtime from pilot timing:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --estimate-only --jobs 8
```

Create a new pending run index without launching the full ensemble:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --new-run --dry-run --limit 4
```

Run or resume bounded subsets:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --resume --limit 4 --jobs 2
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --resume --case-id case_000018 --jobs 1
```

Refresh status, verify outputs, and rerun only incomplete work:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --status
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --verify
OMP_NUM_THREADS=1 .venv/bin/python scripts/run_cme_surrogate_ensemble.py --manifest experiments/cme_surrogate_v1/manifest.csv --experiment outputs/cme_surrogate_v1 --restart-incomplete --case-id case_000000 --jobs 1
```

Consolidate completed cases into one ML-ready dataset:

```bash
OMP_NUM_THREADS=1 .venv/bin/python scripts/consolidate_cme_surrogate_dataset.py --experiment outputs/cme_surrogate_v1 --manifest experiments/cme_surrogate_v1/manifest.csv
OMP_NUM_THREADS=1 .venv/bin/python scripts/summarize_cme_surrogate_dataset.py --experiment outputs/cme_surrogate_v1
```

## Verified Pilot Outcome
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
- `scripts/run_cme_surrogate_ensemble.py --verify` backfills those plot artifacts for older completed runs if they are missing.
