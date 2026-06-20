# Codebase Overview

See [build_and_test.md](build_and_test.md) for execution entrypoints and [scientific_contract.md](scientific_contract.md) for protected behavior.

## Repository Map
- `Verified`: `src/` contains the Fortran solver and module decomposition:
  `main.f90`, `mhd_config.f90`, `mhd_init.f90`, `mhd_bc.f90`, `mhd_change_states.f90`, `mhd_derivatives.f90`, `mhd_field_ops.f90`, `mhd_flux.f90`, and `mhd_write_h5.f90`.
- `Verified`: `tests/` contains `fortran/`, `structural/`, `physics/`, `stress/`, and `validation/`, plus shared pytest fixtures in `tests/conftest.py`.
- `Verified`: `scripts/` contains `run_mhd.py`, `run_mhd_MC.py`, and `run_tests.py`.
- `Verified`: The repo root also contains `README.md`, `Makefile`, `LICENSE`, and the committed validation reference `tests/validation/ot_reference.h5`.

## Solver Flow
- `Verified`: `src/main.f90` is the runtime entrypoint. It calls `get_user_options()`, `initialize_variables()`, `initialize_problem()`, converts the initial primitive state with `get_conserved()`, advances with SSP-RK3 stages, and writes HDF5 output through `write_prims_to_hdf5()`.
- `Verified`: `src/mhd_init.f90` owns CLI parsing, array allocation, problem selection, and initial-condition setup.
- `Verified`: `src/mhd_change_states.f90` owns primitive/conserved conversion and conserved-variable floors.
- `Verified`: `src/mhd_bc.f90`, `src/mhd_derivatives.f90`, `src/mhd_flux.f90`, and `src/mhd_field_ops.f90` provide ghost-cell filling, gradients/reconstruction, Riemann fluxes plus constrained transport, and magnetic-field diagnostics/operators.
- `Verified`: `src/mhd_write_h5.f90` owns file creation and the on-disk HDF5 group structure.

## Problem Setup Surface
- `Verified`: `problem_type` is parsed in `mhd_init.f90` with values `1=Orszag-Tang`, `2=Kelvin-Helmholtz`, `3=Field Loop`, `4=Rotor`, `5=Monte Carlo / GRF`.
- `Verified`: Problem-specific setup routines live in `mhd_init.f90`.
- `Verified`: Boundary-condition defaults for each built-in problem are set in those setup routines, not in the README.

## Tests As Behavioral Evidence
- `Verified`: `tests/conftest.py` builds the main executable with `make all` for pytest-driven runs.
- `Verified`: `tests/structural/test_structural.py` defines the expected HDF5 field names, snapshot/time consistency, and the meaning of the `/P` dataset.
- `Verified`: `tests/physics/test_physics.py` and `tests/physics/test_rk3.py` encode mass-conservation, positivity, field-loop convergence, SSP/RK3, and energy-behavior expectations.
- `Verified`: `tests/stress/test_stress.py` encodes GRF completion and high-Mach / low-beta robustness expectations.
- `Verified`: `tests/validation/test_validation.py` protects `tests/validation/ot_reference.h5` with a checksum guard and defines published-bound and convergence checks.

## Scripts
- `Verified`: `scripts/run_tests.py` is the canonical unified test runner and maps user-facing flags to the repo’s test suites.
- `Verified`: `scripts/run_mhd.py` is a local simulation-and-plot helper that expects an existing executable and may delete `outputs/*.h5` before a fresh run.
- `Verified`: `scripts/run_mhd_MC.py` is a Monte Carlo batch runner for `problem_type=5`.

## Trust Notes
- `Verified`: The README contains useful orientation, but not every claim matches the current code exactly. Example: the boundary-condition value table in `README.md` disagrees with `src/mhd_config.f90`.
- `Inferred`: Future changes should treat source and tests as the higher-confidence record when documentation and implementation diverge.
- `Unknown`: The intended home for additional utility scripts mentioned in the README is unclear; see [open_questions.md](open_questions.md).
