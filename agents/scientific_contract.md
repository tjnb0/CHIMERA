# Scientific Contract

This page records behaviors and artifacts that future work should preserve unless the user explicitly authorizes a scientific change.

## Protected External Surface
- `Verified`: The solver CLI is parsed in `src/mhd_init.f90` as `./chimera <problem_type> <N> <seed> [output_path] [h5_filename] [target_M_s] [target_beta]`.
- `Verified`: `problem_type` values `1` through `5` select the built-in OT, KH, field-loop, rotor, and Monte Carlo / GRF setups.
- `Verified`: The solver writes a single HDF5 file through `src/mhd_write_h5.f90`.

## Output Semantics That Tests Rely On
- `Verified`: `src/main.f90` stores `P_all = P - 0.5d0*(Bx*Bx + By*By)` before output, so the `/P` group contains thermal pressure, not total pressure.
- `Verified`: `src/mhd_write_h5.f90` writes groups `rho`, `P`, `Bx`, `By`, `Vx`, `Vy`, `time/sim_time`, and `parameters/{gamma,M_s,beta}`.
- `Verified`: `tests/structural/test_structural.py` treats that HDF5 structure as contractual behavior.

## Numerical Expectations Already Encoded In Tests
- `Verified`: Periodic OT, field-loop, and KH runs are expected to conserve mass to machine precision in the current test suite.
- `Verified`: Density and thermal pressure are expected to remain positive across standard and stress-test runs.
- `Verified`: The field-loop problem is expected to show improving error with resolution.
- `Verified`: The RK3-specific tests treat SSP behavior, early-time non-increasing energy, and bounded OT energy loss as regressions worth catching.
- `Verified`: Validation tests protect both qualitative published bounds and convergence behavior for the OT vortex.

## Reference Data And Protected Artifacts
- `Verified`: `tests/validation/ot_reference.h5` has an explicit SHA-256 checksum guard in `tests/validation/test_validation.py`.
- `Verified`: During this workspace-bootstrap task, the user prohibited edits to tests, validation logic, and `tests/validation/ot_reference.h5`.
- `Verified`: For future tasks, `tests/validation/ot_reference.h5` and validation-reference expectations should still be treated as protected unless a user explicitly authorizes regeneration or criteria changes.
- `Verified`: `README.md` should not be treated as proof of scientific behavior when source and tests can verify the current implementation.

## Areas Requiring Explicit Approval
- `Verified`: The root agent policy for this repo requires approval before changing equations, numerical schemes, normalization, boundary-condition meaning, conserved-variable definitions, default solver choices, or output semantics.
- `Inferred`: Changes in `src/mhd_change_states.f90`, `src/mhd_flux.f90`, `src/mhd_derivatives.f90`, `src/mhd_bc.f90`, `src/mhd_field_ops.f90`, and problem setup routines in `src/mhd_init.f90` are especially likely to cross that boundary.

## Unknowns To Avoid Guessing On
- `Unknown`: The intended process for regenerating `ot_reference.h5` is not fully reproducible from the current repo because the README names a conversion script that is not present.
- `Unknown`: The full set of scientifically accepted parameter regimes beyond the checked test ranges is not documented in the inspected files.
