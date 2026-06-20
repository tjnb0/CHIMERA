# Build And Test

See [baseline.md](baseline.md) for what was actually checked on this machine.

## Canonical Build Entry Points
- `Verified`: `make` builds the `chimera` executable.
- `Verified`: `make tests` builds the Fortran unit-test executables in `tests/fortran/`.
- `Verified`: `make clean` removes the main executable, Fortran test executables, object files, and module files, and leaves `outputs/` intact.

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
