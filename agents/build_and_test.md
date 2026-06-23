# Build And Test

See [baseline.md](baseline.md) for machine-specific audit history. This page maps the current build and test surface from `Makefile`, `scripts/run_tests.py`, and the test sources.

## Canonical Build Entry Points
- `Verified`: `make` defaults to `all` and links the `chimera` executable from eleven object files listed in dependency order in `Makefile`.
- `Verified`: `make tests` builds the four Fortran unit-test executables `tests/fortran/test_change_states`, `test_field_ops`, `test_bcs`, and `test_tracer`.
- `Verified`: `make clean` removes `chimera`, the four Fortran test executables, `obj/*.o`, and `mod/*.mod`, while intentionally leaving `outputs/` intact.
- `Verified`: `make tests` omits `src/mhd_write_h5.f90` and the HDF5 link step, so it is the cheapest real build path once execution is allowed.

## Makefile Assumptions
- `Verified`: The build is hard-coded to `gfortran` with `-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp`, module output via `-Jmod`, include path `-I/usr/lib64/gfortran/modules`, and HDF5 link flags `-L/usr/lib64 -lhdf5_fortran -lhdf5`.
- `Verified`: Manual object dependencies are declared in `Makefile`, not auto-generated: `mhd_field_ops`, `mhd_change_states`, `mhd_derivatives`, and `mhd_bc` depend on `mhd_config`; `mhd_flux` depends on `mhd_field_ops` and `mhd_config`; `mhd_init` depends on `mhd_config` and `mhd_field_ops`; `main` depends on all major modules.
- `Verified`: The non-Windows branch assumes POSIX shell semantics (`rm`, `mkdir -p`, shell `if [ -d ... ]`) and creates `obj/`, `mod/`, and `outputs/` as needed.
- `Inferred`: The hard-coded include/library paths make the default build Linux-oriented rather than portable-by-default.

## macOS First Simulation
- `Verified`: The following workflow was executed successfully on 2026-06-20 on Apple Silicon macOS `26.3.1` (`Darwin 25.3.0 arm64`).
- `Verified`: Homebrew `4.4.8` on this machine did not recognize macOS `26.3.1`, so package operations required a command-local compatibility override: `HOMEBREW_FAKE_MACOS=15.0`.
- `Verified`: The working native compiler toolchain is Homebrew `gfortran` `14.2.0_1` and Homebrew `h5fc` from `hdf5 1.14.5`.

Required Homebrew packages on this machine:

```bash
HOMEBREW_FAKE_MACOS=15.0 HOMEBREW_NO_AUTO_UPDATE=1 /opt/homebrew/bin/brew upgrade gcc
HOMEBREW_FAKE_MACOS=15.0 HOMEBREW_NO_AUTO_UPDATE=1 HOMEBREW_NO_INSTALL_CLEANUP=1 HOMEBREW_NO_INSTALLED_DEPENDENTS_CHECK=1 /opt/homebrew/bin/brew install hdf5
```

Required Python setup:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install pytest numpy h5py matplotlib pandas scipy PyYAML
.venv/bin/python -c "import pytest, numpy, h5py, matplotlib, pandas, scipy, yaml; print('Python dependencies OK')"
```

Verified working build commands:

```bash
make clean
make tests FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS=''
make all   FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS=''
```

Verified Fortran unit-test commands:

```bash
tests/fortran/test_change_states
tests/fortran/test_field_ops
tests/fortran/test_bcs
tests/fortran/test_tracer
```

Verified first smoke-run command:

```bash
tmproot=$(mktemp -d /private/tmp/chimera_smoke_run.XXXXXX)
outdir="$tmproot/output"
mkdir -p "$outdir"
OMP_NUM_THREADS=1 ./chimera 1 32 0 "$outdir/" smoke_ot_n32.h5
```

Verified one-off HDF5 verification command:

```bash
export OUTFILE=/private/tmp/chimera_smoke_run.sV3pss/output/smoke_ot_n32.h5
.venv/bin/python - <<'PY'
import h5py, math, numpy as np, os
path = os.environ["OUTFILE"]
fields = ["rho", "P", "Bx", "By", "Vx", "Vy"]
with h5py.File(path, "r") as f:
    snap_counts = {}
    for field in fields:
        keys = sorted(f[field].keys(), key=lambda k: int(k.replace("SNAPSHOT", "")))
        first = np.array(f[field][keys[0]])
        last = np.array(f[field][keys[-1]])
        assert first.shape == (32, 32)
        assert last.shape == (32, 32)
        assert np.isfinite(first).all() and np.isfinite(last).all()
        if field in ("rho", "P"):
            assert first.min() > 0.0
            assert last.min() > 0.0
        snap_counts[field] = len(keys)
    times = np.array(f["time/sim_time"])
    assert len(times) >= 1
    assert np.isfinite(times).all()
    assert np.all(np.diff(times) >= 0)
    assert times[-1] > 0.0
    assert len(set(snap_counts.values())) == 1
    assert snap_counts["rho"] == len(times)
    params = {name: np.array(f[f"parameters/{name}"]).reshape(-1)[0]
              for name in ("gamma", "M_s", "beta")}
    assert all(math.isfinite(float(v)) for v in params.values())
print("verification=OK")
PY
```

Verified structural-suite command with the same build override forced into nested `make` calls:

```bash
FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS='' MAKEFLAGS=-e .venv/bin/python scripts/run_tests.py --structural
```

Verified formal OT convergence command on this machine:

```bash
FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS='' MAKEFLAGS=-e OMP_NUM_THREADS=1 .venv/bin/python -m pytest -vv -s --basetemp=outputs/ot_validation_demo/pytest_convergence tests/validation/test_validation.py::TestOTConvergence::test_convergence
```

Required environment variables for this machine:
- `HOMEBREW_FAKE_MACOS=15.0` for Homebrew package commands.
- `OMP_NUM_THREADS=1` for the first deterministic smoke run.
- `MAKEFLAGS=-e` only when invoking `scripts/run_tests.py`, so its internal `make` calls honor the working `FC`, `FFLAGS`, and `HDF5_LIBS` overrides.

## Canonical Test Entry Points
- `Verified`: `python3 scripts/run_tests.py`
- `Verified`: `python3 scripts/run_tests.py --structural`
- `Verified`: `python3 scripts/run_tests.py --physics`
- `Verified`: `python3 scripts/run_tests.py --stress`
- `Verified`: `python3 scripts/run_tests.py --validation`
- `Verified`: `python3 scripts/run_tests.py --all`

## CME Surrogate Entry Points
- `Verified`: `scripts/generate_cme_surrogate_design.py` builds or refreshes `experiments/cme_surrogate_v1/{pilot_cases.csv,pilot_results.csv,manifest.csv,derived_parameters.csv}` from `design.yaml`, with the production manifest carrying a single compatibility cohort label `split=all`.
- `Verified`: `scripts/run_cme_surrogate_ensemble.py` supports design-time estimation plus execution controls such as `--new-run`, `--resume`, `--status`, `--verify`, `--restart-incomplete`, `--restart-failed`, `--restart-corrupted`, and `--restart-stale`.
- `Verified`: Completed ensemble run directories now include `field_evolution.png`, `probe_signals.png`, `probe_peak_maps.png`, and `plot_manifest.json` in addition to `fields.h5`, `probes.h5`, and `status.json`; `--verify` backfills those plot products for older completed runs when needed.
- `Verified`: `scripts/consolidate_cme_surrogate_dataset.py` converts completed raw `probes.h5` files into one ML-ready dataset at `outputs/cme_surrogate_v1/dataset/dataset.h5`.
- `Verified`: `scripts/summarize_cme_surrogate_dataset.py` writes `outputs/cme_surrogate_v1/experiment_summary.json`, which is the compact status view of the run index and consolidated dataset.

## What The Unified Runner Actually Does
- `Verified`: Default mode runs structural, physics, and stress suites, but not validation.
- `Verified`: Structural mode builds `make all tests`, runs the four Fortran executables, then runs pytest on `tests/structural/`.
- `Verified`: Physics, stress, and validation modes rely on pytest and the shared `tests/conftest.py` fixture, which builds `make all` once per session.
- `Verified`: Validation mode passes `slow=True`, so it includes the `@pytest.mark.slow` OT validation tests; non-validation pytest runs add `-m "not slow"`.
- `Verified`: `scripts/run_tests.py` only preflights `pytest`; the suites themselves also require `numpy` and `h5py` because the tests import them directly.

## Suite-To-Behavior Coverage Map
- `Verified`: `tests/fortran/test_change_states.f90` covers `src/mhd_change_states.f90::get_conserved` and `get_primitive`, including round-trip consistency plus density/pressure floor behavior. It does not directly call `apply_conserved_floors`.
- `Verified`: `tests/fortran/test_field_ops.f90` covers `src/mhd_field_ops.f90::compute_curl_2d`, `compute_divB`, and `src/mhd_derivatives.f90::compute_gradients` under periodic BCs.
- `Verified`: `tests/fortran/test_bcs.f90` covers `src/mhd_bc.f90::fill_ghost_cells` for periodic, outflow, mixed periodic/outflow, and corner behavior.
- `Verified`: `tests/fortran/test_tracer.f90` covers tracer flux consistency for `Rusanov`, `HLLE`, and `HLLD`, constant `C_cme` preservation under nonuniform `rho`, periodic tracer conservation/boundedness, prescribed inflow tracer states, outflow tracer loss, and SSP-RK3 tracer stage coefficients.
- `Verified`: `tests/structural/test_structural.py` covers the HDF5 writer surface: field groups, snapshot counts and shapes, time ordering, parameter datasets, the thermal-pressure meaning of `/P`, and the tracer HDF5 schema for `problem_type=6`.
- `Verified`: `tests/structural/test_cme_surrogate_framework.py` covers deterministic manifest generation for the single `split=all` cohort, probe layout, command construction, run-index status transitions for running/incomplete/failed cases, plot-artifact generation/backfill, restart selection, and consolidated-dataset shape checks.
- `Verified`: `tests/physics/test_physics.py` covers periodic OT and field-loop mass conservation, OT and field-loop positivity, KH completion, and field-loop error reduction under refinement.
- `Verified`: `tests/physics/test_rk3.py` covers SSP-RK3-specific behavior: bounded extrema/floor activation, OT energy-loss and early-time monotonicity bounds, and stage-coefficient mass conservation across OT, KH, and field-loop problems.
- `Verified`: `tests/physics/test_wind_tunnel.py` covers tracer-enabled wind-tunnel material tracking, tracer-free ambient inflow, bounded `cme_fraction`, tracer centroid motion, and tracer-weighted velocity.
- `Verified`: `tests/physics/test_cme_surrogate_case.py` covers the `cme_surrogate_v1` named case, probe-file creation, boundary metadata, probe coordinates, and central-probe tracer detection.
- `Verified`: `tests/stress/test_stress.py` is the only automated coverage of `problem_type=5`, the GRF generator, sampled or overridden `target_M_s`/`target_beta`, and the stored `parameters/{gamma,M_s,beta}` diagnostics.
- `Verified`: `tests/validation/test_validation.py` covers OT published bounds at `N=128`, OT self-convergence across `N=64/128/256`, conditional convergence toward `tests/validation/ot_reference.h5`, and the SHA-256 checksum guard on that reference artifact.

## Weakly Tested Or Untested Areas
- `Verified`: `problem_type=4` / `src/mhd_init.f90::setup_rotor` appears unexercised by the current automated suites.
- `Verified`: Nonuniform prescribed primitive or tracer inflow profiles remain unverified; the current automated evidence covers only uniform prescribed states.
- `Verified`: Alternate compile-time branches are only partly covered. `tests/fortran/test_tracer.f90` exercises the mass-flux consistency property through `Rusanov`, `HLLE`, and `HLLD`, but the automated end-to-end suite still builds only the default `Rusanov + MC + slope limiting + MOOD` configuration; `LIMITER_VAN_LEER`, `useSlopeLimiting=.false.`, and `fallback_2_MOOD=.false.` remain outside the normal regression surface.
- `Verified`: Several core procedures are only integration-covered, not directly unit-tested: `apply_conserved_floors`, `average_face_to_cell_B`, `apply_slope_limiter`, `reconstruction`, `thermal_pressure_check`, `update_conserved`, `constrained_transport`, and HLLD’s fallback-to-HLL guard.
- `Verified`: `scripts/run_mhd.py` and `scripts/run_mhd_MC.py` are not referenced by automated tests.
- `Verified`: The CME-surrogate runner and consolidation scripts depend on `pandas`, `scipy`, and `PyYAML`, which are not part of the older minimal Python dependency set.

## Reference Data And Validation
- `Verified`: `tests/validation/ot_reference.h5` is committed and checksum-guarded by `tests/validation/test_validation.py`.
- `Verified`: Validation can still run partially without that file because the published-bound OT tests do not require it.
- `Unknown`: `README.md` refers to `scripts/convert_athena_to_reference.py`, but that script is not present in the inspected tree.

## Side Effects And Cost
- `Verified`: `make` creates `obj/`, `mod/`, and `chimera`.
- `Verified`: `make tests` creates `obj/`, `mod/`, and the four Fortran unit-test executables.
- `Verified`: `python3 scripts/run_tests.py --structural` is the lightest documented end-to-end suite because it uses low-resolution runs plus the Fortran executables.
- `Verified`: `python3 scripts/run_tests.py --physics` and `--stress` launch multiple solver runs through pytest temporary directories.
- `Verified`: `python3 scripts/run_tests.py --validation` is the heaviest single suite because it runs OT at `N=64/128/256` and uses long timeouts.
- `Verified`: `scripts/run_mhd.py` is not a side-effect-free smoke helper: when `run_new_sim = True`, it deletes existing `outputs/*.h5` before launching a fresh run.
- `Verified`: `scripts/run_mhd_MC.py` is a batch driver with `N_RUNS = 1000` by default and writes many `outputs/mc_run_<seed>.h5` files.

## Current Verification Status
- `Verified`: On 2026-06-20, the native toolchain was repaired on this machine by upgrading Homebrew `gcc` to `14.2.0_1`, installing Homebrew `hdf5 1.14.5`, and verifying both a plain hello-world Fortran executable and a minimal `use hdf5` executable that created a readable HDF5 file.
- `Verified`: A repo-local virtual environment at `.venv` was created successfully, and `pytest`, `numpy`, `h5py`, and `matplotlib` all imported from `.venv/bin/python`.
- `Verified`: `make tests` and `make all` both succeeded on this machine with the command-line override `FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS=''`.
- `Verified`: The four direct Fortran unit-test executables all passed.
- `Verified`: A bounded first smoke run of `./chimera 1 32 0 ...` completed successfully with `OMP_NUM_THREADS=1`, wrote `100` snapshots to HDF5, and kept the reported average `|divB|` at about `1e-14`.
- `Verified`: `FC=h5fc ... HDF5_LIBS='' MAKEFLAGS=-e .venv/bin/python scripts/run_tests.py --structural` passed, including all four Fortran executables and `11` structural pytest cases.
- `Verified`: `FC=h5fc ... HDF5_LIBS='' MAKEFLAGS=-e OMP_NUM_THREADS=1 .venv/bin/python -m pytest -vv -s --basetemp=outputs/ot_validation_demo/pytest_convergence tests/validation/test_validation.py::TestOTConvergence::test_convergence` passed in `90.81` pytest seconds / `91.08` wall-clock seconds, with self-convergence rates `1.296646` for `rho` and `1.157795` for `P`, and monotonically decreasing Athena++ L2 errors from `N=64 -> 128 -> 256` for both fields.
- `Verified`: On 2026-06-23, `make clean`, `make tests`, `make all`, the four direct Fortran unit executables, `scripts/run_tests.py --structural`, and `scripts/run_tests.py --physics` all passed with `FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS='' MAKEFLAGS=-e`.
- `Verified`: On 2026-06-23, the CME-surrogate pilot selected `production_resolution=256`, the bounded smoke subset completed five cases in the single `split=all` cohort, the checked-in consolidation output shape was `(5, 768, 5, 5, 7)` for `signals`, and a fresh one-case `--new-run` smoke confirmed automatic generation of `field_evolution.png`, `probe_signals.png`, `probe_peak_maps.png`, and `plot_manifest.json`.
