# Scientific Contract

This page records solver behaviors, data semantics, and protected artifacts that future work should preserve unless the user explicitly authorizes a scientific change.

## Protected External Surface
- `Verified`: The solver CLI preserves the five required fields `./chimera <problem_type> <N> <seed> [output_path] [h5_filename]`; optional arguments may follow them.
- `Verified`: `problem_type` values `1..6` select Orszag-Tang, Kelvin-Helmholtz, field-loop advection, rotor, Monte Carlo / GRF, and the ram-pressure wind-tunnel setup through `src/mhd_init.f90::initialize_problem`.
- `Verified`: The solver writes one HDF5 file per run through `src/mhd_write_h5.f90::write_prims_to_hdf5`.
- `Verified`: `problem_type=6` now supports `wind_case=<name>` as an optional keyed selector after the required CLI fields, while `problem_type=5` still accepts its legacy extra numeric override positions when they are not written as `key=value`.
- `Verified`: Tracer-enabled runs additionally write `cme_fraction`, `cme_fraction_metadata`, and `cme_fraction_budget`; existing files without those groups remain valid inputs for the Python readers.
- `Verified`: Modern outputs also write `domain_metadata`, and wind-tunnel outputs additionally write `wind_tunnel_metadata`.

## State Definitions Future Work Must Preserve
- `Verified`: The evolved conserved state is cell-integrated `Mass`, `Momx`, `Momy`, and `Energy`, not per-volume densities. `src/mhd_change_states.f90::get_conserved` defines `Mass = rho*vol`, `Mom = rho*v*vol`, and `Energy = [p_th/(gamma-1) + 0.5*rho|v|^2 + 0.5|B|^2]*vol`.
- `Verified`: The evolved tracer state is the cell-integrated passive scalar `Q_cme = rho * C_cme * vol`, stored in source as `Q_cme = Mass * cme_fraction`.
- `Verified`: `cme_fraction` is diagnostic/output state derived from `Q_cme / Mass`. It is materially informative but dynamically passive: it must not change density, momentum, energy, pressure, magnetic field, characteristic speeds, or the CFL timestep.
- `Verified`: The magnetic field is evolved in face-centered form (`b_x`, `b_y`) and only averaged back to cell-centered `Bx`, `By` for primitive recovery and flux evaluation through `src/mhd_field_ops.f90::average_face_to_cell_B`.
- `Verified`: The in-memory variable `P` is total pressure `p_th + 0.5*(Bx^2+By^2)`, not thermal pressure. This is a core semantic distinction used by `src/mhd_change_states.f90::get_primitive`, `src/mhd_driver.f90::compute_stage_fluxes`, and the HDF5 writer path.
- `Verified`: HDF5 `/P` is thermal pressure, because `src/main.f90::main` stores `P_all = P - 0.5*(Bx*Bx + By*By)` before calling `write_prims_to_hdf5`. `tests/structural/test_structural.py` treats that as contractual.
- `Verified`: The solver is 2D in x and y only. The runtime state and flux routines include `rho`, `vx`, `vy`, `Bx`, and `By`, but no `vz` or `Bz`.
- `Verified`: The code still uses normalized problem data and a square mesh, but wind-tunnel setups now carry explicit physical-domain metadata through `domain_min`, `domain_max`, and `domain_length` instead of assuming the physical box begins at zero.

## Numerical Algorithm Future Work Must Preserve
- `Verified`: Time integration is SSP-RK3 with the standard Shu-Osher stage blends implemented in `src/mhd_driver.f90::run_simulation`.
- `Verified`: `Q_cme` participates in every SSP-RK3 stage with the same `dt` and blend coefficients as the MHD conserved variables.
- `Verified`: `dt` is computed once per full step from `u^n` using `0.3 * min(dx / (c_f + |v|))`, then clipped to land on output times.
- `Verified`: The spatial operator is the ordered sequence in `src/mhd_driver.f90::compute_stage_fluxes`:
  ghost-cell fill -> centered gradients -> optional slope limiting -> MUSCL face reconstruction -> MOOD-like face fallback -> thermal-pressure face check -> x/y Riemann solves.
- `Verified`: The tracer flux is derived from the already-computed density mass flux: `F_q = C_face * F_rho`, where `C_face` is upwinded from the reconstructed left/right tracer mass fractions using the sign of `F_rho`.
- `Verified`: The cumulative tracer open-boundary budget is an SSP-RK3-weighted sum of the stage boundary operators, using weights `1/6`, `1/6`, and `2/3` for the three stage evaluations in `src/mhd_driver.f90::run_simulation`.
- `Verified`: Default compile-time choices are `RIEMANN_RUSANOV`, `LIMITER_MC`, `useSlopeLimiting=.true.`, and `fallback_2_MOOD=.true.` from `src/mhd_config.f90`. The test suite is primarily evidence for this default configuration.
- `Verified`: `src/mhd_flux.f90::compute_fluxes` supports `Rusanov`, `HLLE`, and `HLLD`; `HLLD` includes several degeneracy guards and per-interface fallbacks to simpler fluxes.
- `Verified` In `src/mhd_flux.f90::constrained_transport`, the same corner electric field updates both adjacent magnetic faces through the backward curl of `-Ez`. The driver advances the low normal faces with the same SSP-RK3 weights as the high faces. Both primitive recovery and the divergence diagnostic use those faces.
- `Verified`: `src/mhd_field_ops.f90::compute_divB` is diagnostic-only. It is printed in `src/mhd_driver.f90::run_simulation` but does not feed back into the evolution.

## Positivity, Floors, And Guards
- `Verified`: Active scalar floors/guards in source are `rho_floor = 1e-12`, `P_floor = 1e-12`, `e_floor_frac = 1e-10`, a reconstruction face floor of `1e-8` for density/pressure face states, a near-vacuum velocity cap `V_MAX = 50`, a timestep lower bound `1e-12`, and a CFL near-vacuum fast-speed cap of `50` when `rho < 1e-3`.
- `Verified`: `src/mhd_change_states.f90::get_primitive` enforces an absolute pressure floor and a proportional thermal-pressure floor after conserved-to-primitive recovery.
- `Verified`: `src/mhd_derivatives.f90::thermal_pressure_check` resets troubled face states back to cell-center values when implied thermal pressure would fall below `P_floor`.
- `Verified`: `src/mhd_change_states.f90::apply_conserved_floors` floors mass, zeroes momentum in mass-floored cells, and caps momentum magnitude; it does not implement a general conservative energy clamp despite comments that suggest one.
- `Verified`: Tracer boundedness is enforced only at roundoff scale: `src/mhd_tracer.f90` clips `cme_fraction` back into `[0, 1]` only when excursions are within `1e-12`, and it records pre/post extrema plus the resulting tracer-mass correction.
- `Inferred`: Because primitive recovery can floor thermal pressure after `Energy` is already stored, primitives can temporarily cease to be a strict algebraic inverse of the stored conserved energy.

## Boundary And Output Semantics
- `Verified` Problems 1, 2, 3 and 5 are periodic. Problem 4 uses outflow on all sides. Problem 6 is periodic in y. Its CME surrogate prescribes xlo inflow and xhi outflow. The other wind cases reverse those x boundaries.
- `Verified`: For `problem_type=6`, omitting `wind_case` must preserve the original baseline exactly; `wind_case=baseline` is an explicit alias for the same physical setup.
- `Verified`: `fill_ghost_cells()` implements periodic wrap, outflow zero-gradient copy, and fixed/inflow ghost fill through an optional `f_ambient` argument. `BC_FIXED` and `BC_INFLOW` now require a prescribed primitive state rather than silently degrading to outflow.
- `Verified`: Tracer boundaries follow the same geometry and corner precedence as the primitive-state boundaries: periodic wraps the tracer, outflow uses zero-gradient tracer state, and fixed/inflow boundaries require an explicit prescribed tracer fraction.
- `Verified` The main flux arrays hold high faces. At each stage `src/mhd_driver.f90::finish_stage` applies open low-face fluxes and shares the resulting induction and mass fluxes with constrained transport and tracer advection.
- `Verified`: `src/mhd_write_h5.f90::write_prims_to_hdf5` writes groups `rho`, `P`, `Bx`, `By`, `Vx`, `Vy`, `time`, and `parameters`, with `time/sim_time` and parameter datasets `gamma`, `M_s`, and `beta`.
- `Verified`: `domain_metadata` must report `domain_min`, `domain_max`, `domain_length`, `N`, and `dx`; wind-tunnel metadata must report the named case, geometry, ambient state, Mach numbers, `beta`, ram pressure, cloud-crushing time, final time, and boundary names.
- `Verified` The prescribed ambient wind has zero tracer fraction. The sign of the local mass flux selects the donor, including during backflow.
- `Verified`: Tracer metadata documents the dataset name, intended range, evolved conserved quantity, ambient inflow fraction, enabled flag, clipping diagnostics, and the exact `t=0` `initial_tracer_mass`.
- `Verified`: `cme_fraction_budget` stores cumulative signed domain-mass changes from `xlo`, `xhi`, `ylo`, `yhi`, plus their net sum, all aligned with `time/sim_time`.
- `Verified`: The first written snapshot is not the initial condition. Output buffering begins only when `t >= outputCount*tOut`, so the earliest snapshot is near `tOut = 0.01`.
- `Verified`: Physical time is now the primary comparison coordinate in the reusable wind-tunnel analysis scripts; `t/t_cc` remains secondary metadata rather than the primary report axis.

## Test-Backed Regression Expectations
- `Verified`: `tests/physics/test_physics.py` and `tests/physics/test_rk3.py` require periodic OT, field-loop, and KH runs to conserve mass to machine precision in the default build.
- `Verified`: `tests/fortran/test_tracer.f90` requires constant `C_cme` to remain constant under nonuniform `rho`, periodic tracer mass to be conserved to roundoff, tracer fluxes to satisfy `F_q = C0 * F_rho` for all selectable solver paths and `C0 in {0, 0.25, 1}`, periodic transport errors to decrease from `N=32 -> 64 -> 128`, tracer inflow/outflow semantics to match the prescribed boundary state, clipping diagnostics to behave exactly at the `1e-12` threshold, and tracer-disabled wind-tunnel evolution to remain bitwise identical in the MHD state.
- `Verified`: `tests/physics/test_physics.py`, `tests/physics/test_rk3.py`, and `tests/stress/test_stress.py` require density and thermal pressure to remain positive across standard and stress-test runs.
- `Verified`: `tests/physics/test_wind_tunnel.py` requires the wind-tunnel ambient inflow to remain tracer free, the tracer centroid to move left while staying near the symmetry plane, and the independent tracer boundary budget to close against the exact `t=0` tracer mass.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py` requires named-case metadata correctness, large-domain coordinate correctness, origin-translation invariance, static-control stability, magnetic sign-reversal symmetry, and short completion of the diagnostic matrix.
- `Verified`: `tests/physics/test_physics.py` requires field-loop error to decrease with refinement and sets a minimum acceptable convergence ratio of `1.5`.
- `Verified`: `tests/physics/test_rk3.py` treats SSP-like non-oscillatory behavior, early-time non-increasing OT energy, and OT energy loss below `3%` near `t=0.5` as regression checks.
- `Verified`: `tests/validation/test_validation.py` protects OT published bounds, OT self-convergence, and the SHA-256 checksum of `tests/validation/ot_reference.h5`.
- `Inferred`: Periodic constrained transport should preserve discrete divergence to machine precision because `tests/fortran/test_field_ops.f90` verifies the same discrete `div(curl)` identity used by `constrained_transport`, but the repo does not contain an end-to-end runtime assertion of that invariant.

## Areas Requiring Explicit Approval
- `Verified`: Repository policy requires approval before changing equations, numerical schemes or stage formulas, normalization or unit meaning, boundary-condition meaning, conserved-variable definitions, default solver/limiter choices, output semantics, or reference-data expectations.
- `Verified`: Changes in `src/mhd_change_states.f90`, `src/mhd_derivatives.f90`, `src/mhd_flux.f90`, `src/mhd_field_ops.f90`, `src/mhd_bc.f90`, and the problem-setup routines in `src/mhd_init.f90` are especially likely to cross that line.

## Unknowns To Avoid Guessing On
- `Unknown`: `M_s_actual` and `beta_actual` are only explicitly assigned in `src/mhd_init.f90::setup_GRF_fields`, but are written for every run. Their intended semantics for problem types `1-4` are unresolved from source/tests alone.
- `Unknown`: The current automated evidence only covers uniform prescribed primitive inflow with magnetic field aligned to the x direction. Oblique or spatially varying inflow states remain scientifically unverified.
- `Unknown`: Rectangular domains and virtual probes remain outside the current scientific contract; this task intentionally preserved the square-only assumption.
- `Unknown`: The intended regeneration path for `tests/validation/ot_reference.h5` is unresolved because `README.md` references a conversion script that is not present in the inspected tree.
