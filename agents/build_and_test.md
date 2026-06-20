# Build And Test

See [baseline.md](baseline.md) for what was actually checked on this machine.

## Canonical Build Entry Points
- `Verified`: `make` builds the `chimera` executable.
- `Verified`: `make tests` builds the Fortran unit-test executables in `tests/fortran/`.
- `Verified`: `make clean` removes the main executable, Fortran test executables, object files, and module files, and leaves `outputs/` intact.
- `Verified`: `make tests` avoids `src/mhd_write_h5.f90` and the HDF5 link step, so it is the cheapest real probe of the base Fortran compiler/linker toolchain.

## Canonical Test Entry Points
- `Verified`: `python3 scripts/run_tests.py` is the unified test runner.
- `Verified`: `python3 scripts/run_tests.py --structural`
- `Verified`: `python3 scripts/run_tests.py --physics`
- `Verified`: `python3 scripts/run_tests.py --stress`
- `Verified`: `python3 scripts/run_tests.py --validation`
- `Verified`: `python3 scripts/run_tests.py --all`

## What The Unified Runner Actually Does
- `Verified`: The default mode runs structural, physics, and stress suites, but not validation.
- `Verified`: Structural mode builds both `make all` and `make tests`, runs the Fortran unit-test executables, and then runs pytest on `tests/structural/`.
- `Verified`: Physics, stress, and validation modes use pytest and rely on `tests/conftest.py`, which builds the main executable with `make all`.
- `Verified`: Validation mode passes `slow=True`, so it does not exclude the `@pytest.mark.slow` tests in `tests/validation/`.
- `Verified`: Non-validation pytest runs add `-m "not slow"`.

## Suite Layout
- `Verified`: `tests/fortran/` covers state conversion, field operations, and boundary conditions.
- `Verified`: `tests/structural/` checks HDF5 layout, snapshot counts, time ordering, and the thermal-pressure meaning of `/P`.
- `Verified`: `tests/physics/` checks periodic-problem mass conservation, positivity, field-loop convergence, and SSP/RK3-specific behavior.
- `Verified`: `tests/stress/` checks Monte Carlo / GRF completion and selected extreme-parameter regimes.
- `Verified`: `tests/validation/` checks OT-vortex published bounds, convergence behavior, and the checksum of `ot_reference.h5`.

## Reference Data And Validation
- `Verified`: `tests/validation/ot_reference.h5` is committed and checksum-guarded by `tests/validation/test_validation.py`.
- `Verified`: Validation can still run partially without that file because published-bound tests do not require it.
- `Unknown`: `README.md` refers to `scripts/convert_athena_to_reference.py`, but that script is not present in the inspected tree; see [open_questions.md](open_questions.md).

## Environment Notes
- `Verified`: The `Makefile` expects `gfortran`, OpenMP flags, and HDF5 include/library paths.
- `Verified`: The current `Makefile` hard-codes `/usr/lib64/gfortran/modules` and `/usr/lib64` for HDF5-related paths.
- `Inferred`: Those hard-coded paths appear Linux-oriented and may require adjustment on other machines.
- `Unknown`: A fully successful CHIMERA build on this machine has not been verified yet.

## Runtime Categories And Side Effects
- `Verified`: `make` creates `obj/`, `mod/`, and `chimera`; `make clean` removes the generated files but leaves `outputs/` intact.
- `Verified`: `make tests` creates `obj/`, `mod/`, and `tests/fortran/test_*`; `make clean` removes the generated files.
- `Verified`: `python3 scripts/run_tests.py --structural` runs `make all tests`, then the Fortran unit-test executables, then pytest on `tests/structural/`; when dependencies exist, the structural tests are intended to complete in seconds at `N=32`; HDF5 outputs are written under pytest temporary directories, not tracked repo paths.
- `Verified`: `python3 scripts/run_tests.py --physics` runs pytest on `tests/physics/` after `make all`; it includes several `N=32` and `N=64` runs plus RK3 checks; outputs are written under pytest temporary directories and are not tracked files.
- `Verified`: `python3 scripts/run_tests.py --stress` runs pytest on `tests/stress/` after `make all`; it launches multiple `problem_type=5`, `N=64` simulations and is more expensive than the structural suite; outputs are written under pytest temporary directories and are not tracked files.
- `Verified`: `python3 scripts/run_tests.py --validation` runs only the slow validation suite after `make all`; source comments describe the convergence portion as roughly `3–5 min`; it reads `tests/validation/ot_reference.h5` if present and writes simulation outputs under pytest temporary directories.
- `Verified`: `python3 scripts/run_tests.py --all` combines structural, physics, stress, and validation, so it should be treated as the most expensive documented test entrypoint.
- `Verified`: `python scripts/run_mhd.py` auto-creates `obj/`, `mod/`, and `outputs/`; when `run_new_sim = True`, it deletes existing `outputs/*.h5` before launching a new run, so it is not a side-effect-free smoke helper.
- `Verified`: `python scripts/run_mhd_MC.py` auto-creates `obj/`, `mod/`, and `outputs/`, then by default launches `N_RUNS = 1000` Monte Carlo simulations and writes many `outputs/mc_run_<seed>.h5` files; cleanup is manual.

## 2026-06-20 macOS arm64 Audit
- `Verified`: On this machine, `make tests` compiled `src/mhd_config.f90` and `src/mhd_change_states.f90`, then failed linking `tests/fortran/test_change_states` with `ld: library 'System' not found`.
- `Verified`: On this machine, `make all` failed earlier while compiling `src/mhd_write_h5.f90` because `hdf5.mod` was unavailable and the `Makefile` points at `/usr/lib64/gfortran/modules`.
- `Verified`: On this machine, `python3 scripts/run_tests.py --structural` failed in its build phase with the same `hdf5.mod` error before any Fortran executable or pytest case ran.
- `Verified`: On this machine, `python3 -m pytest --version` failed because `pytest` was not installed in the audited `python3`, and import probes also found `numpy`, `h5py`, and `matplotlib` missing.
- `Inferred`: The current repo can expose distinct blocking layers on macOS/Homebrew: first a base `gfortran` link problem, then missing HDF5 Fortran bindings and Linux-specific `Makefile` paths, then absent Python test dependencies.
