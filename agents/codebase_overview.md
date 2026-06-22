# Codebase Overview

See [build_and_test.md](build_and_test.md) for command surfaces and [scientific_contract.md](scientific_contract.md) for solver behaviors that future work must preserve.

## Repository Map
- `Verified`: `src/` contains the runtime entrypoint and ten solver modules: `main.f90`, `mhd_config.f90`, `mhd_init.f90`, `mhd_bc.f90`, `mhd_change_states.f90`, `mhd_derivatives.f90`, `mhd_driver.f90`, `mhd_field_ops.f90`, `mhd_flux.f90`, `mhd_tracer.f90`, and `mhd_write_h5.f90`.
- `Verified`: `tests/` is split into `fortran/`, `structural/`, `physics/`, `stress/`, and `validation/`, with shared pytest fixtures in `tests/conftest.py`.
- `Verified`: `scripts/` contains the user-facing helpers `run_tests.py`, `run_mhd.py`, and `run_mhd_MC.py`.
- `Verified`: The root also contains `Makefile`, `README.md`, `LICENSE`, and the committed validation artifact `tests/validation/ot_reference.h5`.

## Runtime Entry Point
- `Verified`: `src/main.f90::main` is still the only runtime entrypoint, but it now delegates the SSP-RK3 evolution loop to `src/mhd_driver.f90::run_simulation` and the passive-tracer plumbing to `src/mhd_tracer.f90`.
- `Verified`: Startup flow is `mhd_init::get_user_options()` -> `mhd_init::initialize_variables()` -> `mhd_tracer::initialize_tracer_storage()` -> `mhd_init::initialize_grid()` -> `mhd_init::initialize_problem()` -> `mhd_tracer::initialize_problem_tracer()` -> `mhd_change_states::get_conserved()` -> `mhd_tracer::sync_tracer_conserved_from_fraction()` -> `mhd_driver::run_simulation()` -> `mhd_write_h5.f90::write_prims_to_hdf5()`.
- `Verified`: The timestep loop now lives in `src/mhd_driver.f90::run_simulation`: `average_face_to_cell_B()` -> `get_primitive()` -> CFL `dt` -> `compute_stage_fluxes()` -> `update_conserved()` for `Mass/Momx/Momy/Energy` -> `apply_conserved_floors()` -> tracer `update_tracer_state()` -> `constrained_transport()` -> MHD and tracer xlo/ylo outflow correction if needed -> SSP-RK3 blending -> diagnostics/output buffering.
- `Verified`: `src/mhd_driver.f90::compute_stage_fluxes` is the spatial-operator hub: `fill_ghost_cells()` -> `compute_gradients()` -> optional `apply_slope_limiter()` -> `reconstruction()` -> `thermal_pressure_check()` -> `compute_fluxes()` in x and y -> `mhd_tracer::compute_tracer_stage_fluxes()` using the already-computed mass fluxes.

## Shared State And Major Arrays
- `Verified`: `src/mhd_init.f90` is the shared-state module. It holds mesh/time scalars, primitive-like cell-centered state (`rho`, `vx`, `vy`, `P`, `Bx`, `By`), face-centered magnetic state (`b_x`, `b_y`), conserved state (`Mass`, `Momx`, `Momy`, `Energy`), ghost-padded arrays, gradients, reconstructed face states, flux arrays, diagnostics, and snapshot buffers (`rho_all`, `P_all`, `Bx_all`, `By_all`, `Vx_all`, `Vy_all`, `time_all`).
- `Verified`: `src/mhd_tracer.f90` owns the passive material-tracking state: conserved tracer mass `Q_cme`, cell-centered mass fraction `cme_fraction`, tracer snapshot buffer `cme_fraction_all`, tracer face reconstructions, tracer flux arrays, prescribed tracer boundary state, and roundoff-clipping diagnostics.
- `Verified`: Conserved quantities are cell-integrated, not densities: `Mass = rho*vol`, `Momx = rho*vx*vol`, `Momy = rho*vy*vol`, `Energy = (internal + kinetic + magnetic)*vol`. This matches `src/mhd_flux.f90::update_conserved`, which updates with `dt*dx` face-flux differences rather than `dt/dx`.
- `Verified`: Magnetic state is represented three ways: `Az` during initialization, face-centered `b_x/b_y` for constrained transport, and cell-centered `Bx/By` recovered by `src/mhd_field_ops.f90::average_face_to_cell_B` for primitive recovery and Riemann solves.
- `Verified`: The in-memory variable `P` is total pressure, not thermal pressure. Setup routines add magnetic pressure after constructing `B`; `src/mhd_change_states.f90::get_primitive` returns total pressure; `src/main.f90::main` subtracts `0.5*(Bx^2+By^2)` before writing `/P` to HDF5. `tests/structural/test_structural.py` treats the written `/P` dataset as thermal pressure.
- `Inferred`: `inv_rho` is declared as an allocatable module array in `mhd_init` but is not explicitly allocated in `initialize_variables()`. The current source appears to rely on allocatable assignment in `src/main.f90::main` when `inv_rho = 1.0d0 / rho`.
- `Inferred`: `xlin_node`, `v_x`, `v_y`, `Nsnap`, `io`, and `cf_max` appear vestigial or currently unused in the inspected runtime path.

## Problem Setup Surface
- `Verified`: `src/mhd_init.f90::get_user_options` parses `./chimera <problem_type> <N> <seed> [output_path] [h5_filename] [target_M_s] [target_beta]`.
- `Verified`: `problem_type` values are `1=Orszag-Tang`, `2=Kelvin-Helmholtz`, `3=Field Loop`, `4=Rotor`, `5=Monte Carlo / GRF`, and `6=Ram-pressure wind tunnel`; `src/mhd_init.f90::initialize_problem` dispatches to `setup_OT_vortex`, `setup_KH_instab`, `setup_FL_advec`, `setup_rotor`, `setup_Monte_Carlo`, or `setup_ram_pressure_wind_tunnel`.
- `Verified`: Built-in boundary-condition defaults come from the setup routines, not from README prose: OT, KH, field loop, and GRF set all sides periodic; rotor sets all sides outflow; the wind tunnel sets `xlo=outflow`, `xhi=inflow`, and `ylo/yhi=periodic`.
- `Verified`: `src/mhd_init.f90::setup_Monte_Carlo` seeds the RNG, samples `gamma/M_s/beta` through `sample_physics_parameters`, then calls `setup_GRF_fields`, which builds divergence-free velocity and magnetic fields from GRFs and stores realized `gamma_actual`, `M_s_actual`, and `beta_actual`.

## Module Responsibilities And Public Procedures
- `Verified`: `src/mhd_field_ops.f90` is `private` by default and publicly exposes `compute_curl_2d`, `compute_divB`, and `average_face_to_cell_B`.
- `Verified`: `src/mhd_change_states.f90` is `private` by default and publicly exposes `get_conserved`, `get_primitive`, and `apply_conserved_floors`.
- `Verified`: `src/mhd_derivatives.f90` is `private` by default and publicly exposes `compute_gradients`, `apply_slope_limiter`, `reconstruction`, and `thermal_pressure_check`.
- `Verified`: `src/mhd_flux.f90` is `private` by default and publicly exposes `update_conserved`, `constrained_transport`, and `compute_fluxes`; `compute_fluxes` dispatches to private `rusanov_flux`, `hlle_flux`, or `hlld_flux` based on `mhd_config::riemann_solver`.
- `Verified`: `src/mhd_tracer.f90` is `private` by default and publicly exposes the tracer lifecycle and transport hooks: initialization, conserved/fraction synchronization, stage-flux assembly from mass fluxes, SSP-RK3 updates/blends, tracer-specific xlo/ylo outflow correction, snapshot buffering, and clipping diagnostics.
- `Verified`: `src/mhd_bc.f90` is `private` by default and publicly exposes `fill_ghost_cells`; `fill_corners` and `corner_val` remain private helpers.
- `Verified`: `src/mhd_driver.f90` is `private` by default and publicly exposes `run_simulation`, which reuses the production SSP-RK3 path for both the executable and end-to-end tests.
- `Verified`: `src/mhd_write_h5.f90` is `private` by default and publicly exposes only `write_prims_to_hdf5`.

## Allocation Ownership
- `Verified`: `src/mhd_init.f90::initialize_variables` allocates nearly all persistent solver and output arrays.
- `Verified`: `src/main.f90::main` allocates SSP-RK3 backup arrays (`Mass_0`, `Momx_0`, `Momy_0`, `Energy_0`, `bx_0`, `by_0`) and late-stage trimmed output arrays before HDF5 writeout.
- `Verified`: `src/mhd_init.f90::setup_Monte_Carlo`, `generate_GRF`, and `setup_GRF_fields` allocate and deallocate their own local scratch arrays (`rng_seed`, Fourier buffers, GRF work arrays).
- `Verified`: `src/main.f90::main` explicitly deallocates `X`, `Y`, `xlin`, `Az`, trimmed output arrays, and the RK3 backup arrays. There is no centralized teardown for the module-level persistent solver arrays, so they live until process exit.

## Tests As Evidence
- `Verified`: `tests/conftest.py` builds the main executable with `make all` for pytest-driven suites and provides the `run_sim` and `ot_128_h5` fixtures.
- `Verified`: `tests/fortran/test_change_states.f90`, `test_field_ops.f90`, and `test_bcs.f90` directly cover state conversion/floor behavior, periodic/outflow/inflow ghost semantics, prescribed boundary flux effects, uniform mixed-boundary free-stream preservation, and exact `div(curl)` plus gradient accuracy.
- `Verified`: `tests/fortran/test_tracer.f90` directly covers tracer flux consistency for all selectable Riemann solvers, constant-fraction preservation, periodic conservative advection, inflow/outflow tracer transport, and SSP-RK3 tracer staging.
- `Verified`: `tests/structural/test_structural.py` defines the expected HDF5 field names, snapshot/time consistency, parameter datasets, the thermal-pressure meaning of `/P`, and the `cme_fraction` schema plus metadata for `problem_type=6`.
- `Verified`: `tests/physics/test_physics.py` and `tests/physics/test_rk3.py` are the main end-to-end coverage of periodic mass conservation, positivity, field-loop error reduction, SSP/RK3 behavior, and OT energy trends.
- `Verified`: `tests/physics/test_wind_tunnel.py` now uses `cme_fraction` rather than the excess-density proxy for cloud-material tracking in the wind-tunnel regression.
- `Verified`: `tests/stress/test_stress.py` is the only suite that exercises the Monte Carlo / GRF path and the extra CLI overrides `target_M_s` and `target_beta`.
- `Verified`: `tests/validation/test_validation.py` protects `tests/validation/ot_reference.h5` with a SHA-256 checksum guard and defines OT published-bound and convergence checks.

## Known Ambiguities
- `Unknown`: `M_s_actual` and `beta_actual` are always written to HDF5, but the inspected source only assigns them in `src/mhd_init.f90::setup_GRF_fields`. Their intended semantics for problem types `1-4` are therefore unresolved from source inspection alone.
- `Unknown`: The current code and tests only verify uniform prescribed primitive inflow. Nonuniform prescribed states, oblique magnetic inflow, and rectangular domains remain unverified.
- `Verified`: README is a lower-confidence source than implementation/tests when they disagree. Current examples include the boundary-condition value table and the missing `scripts/convert_athena_to_reference.py`; see [open_questions.md](open_questions.md).
