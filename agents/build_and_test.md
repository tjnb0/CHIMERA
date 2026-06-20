# Build And Test

See [baseline.md](baseline.md) for machine-specific audit history. This page maps the current build and test surface from `Makefile`, `scripts/run_tests.py`, and the test sources.

## Canonical Build Entry Points
- `Verified`: `make` defaults to `all` and links the `chimera` executable from nine object files listed in dependency order in `Makefile`.
- `Verified`: `make tests` builds only the three Fortran unit-test executables `tests/fortran/test_change_states`, `test_field_ops`, and `test_bcs`.
- `Verified`: `make clean` removes `chimera`, the three Fortran test executables, `obj/*.o`, and `mod/*.mod`, while intentionally leaving `outputs/` intact.
- `Verified`: `make tests` omits `src/mhd_write_h5.f90` and the HDF5 link step, so it is the cheapest real build path once execution is allowed.

## Makefile Assumptions
- `Verified`: The build is hard-coded to `gfortran` with `-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp`, module output via `-Jmod`, include path `-I/usr/lib64/gfortran/modules`, and HDF5 link flags `-L/usr/lib64 -lhdf5_fortran -lhdf5`.
- `Verified`: Manual object dependencies are declared in `Makefile`, not auto-generated: `mhd_field_ops`, `mhd_change_states`, `mhd_derivatives`, and `mhd_bc` depend on `mhd_config`; `mhd_flux` depends on `mhd_field_ops` and `mhd_config`; `mhd_init` depends on `mhd_config` and `mhd_field_ops`; `main` depends on all major modules.
- `Verified`: The non-Windows branch assumes POSIX shell semantics (`rm`, `mkdir -p`, shell `if [ -d ... ]`) and creates `obj/`, `mod/`, and `outputs/` as needed.
- `Inferred`: The hard-coded include/library paths make the default build Linux-oriented rather than portable-by-default.

## Canonical Test Entry Points
- `Verified`: `python3 scripts/run_tests.py`
- `Verified`: `python3 scripts/run_tests.py --structural`
- `Verified`: `python3 scripts/run_tests.py --physics`
- `Verified`: `python3 scripts/run_tests.py --stress`
- `Verified`: `python3 scripts/run_tests.py --validation`
- `Verified`: `python3 scripts/run_tests.py --all`

## What The Unified Runner Actually Does
- `Verified`: Default mode runs structural, physics, and stress suites, but not validation.
- `Verified`: Structural mode builds `make all tests`, runs the three Fortran executables, then runs pytest on `tests/structural/`.
- `Verified`: Physics, stress, and validation modes rely on pytest and the shared `tests/conftest.py` fixture, which builds `make all` once per session.
- `Verified`: Validation mode passes `slow=True`, so it includes the `@pytest.mark.slow` OT validation tests; non-validation pytest runs add `-m "not slow"`.
- `Verified`: `scripts/run_tests.py` only preflights `pytest`; the suites themselves also require `numpy` and `h5py` because the tests import them directly.

## Suite-To-Behavior Coverage Map
- `Verified`: `tests/fortran/test_change_states.f90` covers `src/mhd_change_states.f90::get_conserved` and `get_primitive`, including round-trip consistency plus density/pressure floor behavior. It does not directly call `apply_conserved_floors`.
- `Verified`: `tests/fortran/test_field_ops.f90` covers `src/mhd_field_ops.f90::compute_curl_2d`, `compute_divB`, and `src/mhd_derivatives.f90::compute_gradients` under periodic BCs.
- `Verified`: `tests/fortran/test_bcs.f90` covers `src/mhd_bc.f90::fill_ghost_cells` for periodic, outflow, mixed periodic/outflow, and corner behavior.
- `Verified`: `tests/structural/test_structural.py` covers the HDF5 writer surface: field groups, snapshot counts and shapes, time ordering, parameter datasets, and the thermal-pressure meaning of `/P`.
- `Verified`: `tests/physics/test_physics.py` covers periodic OT and field-loop mass conservation, OT and field-loop positivity, KH completion, and field-loop error reduction under refinement.
- `Verified`: `tests/physics/test_rk3.py` covers SSP-RK3-specific behavior: bounded extrema/floor activation, OT energy-loss and early-time monotonicity bounds, and stage-coefficient mass conservation across OT, KH, and field-loop problems.
- `Verified`: `tests/stress/test_stress.py` is the only automated coverage of `problem_type=5`, the GRF generator, sampled or overridden `target_M_s`/`target_beta`, and the stored `parameters/{gamma,M_s,beta}` diagnostics.
- `Verified`: `tests/validation/test_validation.py` covers OT published bounds at `N=128`, OT self-convergence across `N=64/128/256`, conditional convergence toward `tests/validation/ot_reference.h5`, and the SHA-256 checksum guard on that reference artifact.

## Weakly Tested Or Untested Areas
- `Verified`: `problem_type=4` / `src/mhd_init.f90::setup_rotor` appears unexercised by the current automated suites.
- `Verified`: `BC_FIXED`, `BC_INFLOW`, and the optional `f_ambient` path in `src/mhd_bc.f90::fill_ghost_cells` appear untested; built-in problem setups only use periodic or outflow BCs.
- `Verified`: Alternate compile-time branches are outside the current evidence base: `RIEMANN_HLLE`, `RIEMANN_HLLD`, `LIMITER_VAN_LEER`, `useSlopeLimiting=.false.`, and `fallback_2_MOOD=.false.` are not part of the normal automated suite because `src/mhd_config.f90` hard-codes the default build to `Rusanov + MC + slope limiting + MOOD`.
- `Verified`: Several core procedures are only integration-covered, not directly unit-tested: `apply_conserved_floors`, `average_face_to_cell_B`, `apply_slope_limiter`, `reconstruction`, `thermal_pressure_check`, `update_conserved`, `constrained_transport`, and HLLD’s fallback-to-HLL guard.
- `Verified`: `scripts/run_mhd.py` and `scripts/run_mhd_MC.py` are not referenced by automated tests.

## Reference Data And Validation
- `Verified`: `tests/validation/ot_reference.h5` is committed and checksum-guarded by `tests/validation/test_validation.py`.
- `Verified`: Validation can still run partially without that file because the published-bound OT tests do not require it.
- `Unknown`: `README.md` refers to `scripts/convert_athena_to_reference.py`, but that script is not present in the inspected tree.

## Side Effects And Cost
- `Verified`: `make` creates `obj/`, `mod/`, and `chimera`.
- `Verified`: `make tests` creates `obj/`, `mod/`, and the three Fortran unit-test executables.
- `Verified`: `python3 scripts/run_tests.py --structural` is the lightest documented end-to-end suite because it uses low-resolution runs plus the Fortran executables.
- `Verified`: `python3 scripts/run_tests.py --physics` and `--stress` launch multiple solver runs through pytest temporary directories.
- `Verified`: `python3 scripts/run_tests.py --validation` is the heaviest single suite because it runs OT at `N=64/128/256` and uses long timeouts.
- `Verified`: `scripts/run_mhd.py` is not a side-effect-free smoke helper: when `run_new_sim = True`, it deletes existing `outputs/*.h5` before launching a fresh run.
- `Verified`: `scripts/run_mhd_MC.py` is a batch driver with `N_RUNS = 1000` by default and writes many `outputs/mc_run_<seed>.h5` files.

## Current Verification Status
- `Verified`: During this documentation pass, the build graph and runner behavior were verified from `Makefile`, `scripts/run_tests.py`, source inspection, `make -n all`, `make -n tests`, `python3 scripts/run_tests.py --help`, and the reference-file checksum.
- `Unknown`: No real `make`, `make tests`, `python3 scripts/run_tests.py`, or direct `pytest` execution was performed in this read-only pass, so toolchain availability and runtime success on this machine remain unresolved here.
