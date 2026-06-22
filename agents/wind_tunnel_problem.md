# Wind-Tunnel Problem

This page records the current `problem_type=6` wind-tunnel surface after the expanded square-domain and named-case work landed on 2026-06-22.

## Intent
- `Verified`: `problem_type=6` is a 2D MHD wind tunnel with plasma entering at `xhi` and moving toward negative x.
- `Verified`: The problem includes one passive scalar `cme_fraction` for cloud-origin material tracking without changing the MHD update.
- `Verified`: The baseline wind-tunnel realization remains backward compatible when `wind_case` is omitted.
- `Verified`: The current task adds larger square domains and a small explicit named-case matrix; it does not add rectangular geometry, virtual probes, or arbitrary numeric run-time overrides.

## Square-Domain Convention
- `Verified`: The code now carries a canonical square-domain description through `domain_min`, `domain_max`, `domain_length`, and `dx`.
- `Verified`: Both axes use the same bounds; the solver still assumes `Nx = Ny = N` and `Lx = Ly = domain_length`.
- `Verified`: Cell centers use `x = domain_min + (i - 0.5) * dx` and `y = domain_min + (j - 0.5) * dx`.
- `Verified`: Face/node coordinates use `domain_min + (i - 1) * dx`.
- `Verified`: Translating the coordinate origin alone does not change the initialized field arrays for the dedicated shifted-origin regression case; only the coordinate metadata changes.
- `Verified`: The legacy baseline still uses `[0, 1] x [0, 1]`.
- `Verified`: The enlarged wind-tunnel family uses `[-2, 2] x [-2, 2]`.

## CLI Surface
- `Verified`: The required positional CLI remains `./chimera <problem_type> <N> <seed> [output_path] [h5_filename]`.
- `Verified`: `problem_type=6` now accepts optional keyed arguments after the required fields, with `wind_case=<name>` as the current supported selector.
- `Verified`: Omitting `wind_case` is exactly equivalent to `wind_case=baseline`.
- `Verified`: Unknown `wind_case` values stop with a clear error listing valid names.
- `Verified`: Legacy `problem_type=5` positional overrides for `target_M_s` and `target_beta` still work when the extra arguments are not written as `key=value`.

## Named Cases
- `Verified`: Publicly accepted `wind_case` values are `baseline`, `large_baseline`, `large_subsonic`, `large_supersonic`, `large_low_chi`, `large_high_chi`, `large_strong_field`, `large_weak_field`, `large_static_control`, `large_magnetic_parallel`, and `large_hydrodynamic_control`.
- `Verified`: `baseline_shifted_origin_test` also exists as a parser-visible test case used by the coordinate-translation regression; it is not part of the scientific matrix.
- `Verified`: `baseline` uses the original domain `[0, 1]`, cloud center `(0.65, 0.50)`, radius `0.10`, interface width `0.02`, `chi=8`, ambient `(rho, p_th, vx, vy, Bx, By) = (1, 1, -1.5, 0, 1, 0)`, and `t_end=1.0`.
- `Verified`: All large-domain named cases use `[-2, 2] x [-2, 2]`, cloud center `(1, 0)`, radius `0.2`, interface width `0.04`, pressure balance, `xlo=outflow`, `xhi=inflow`, `ylo/yhi=periodic`, and tracer-enabled initialization.
- `Verified`: `large_baseline` uses `chi=8`, ambient `(1, 1, -1.5, 0, 1, 0)`, `beta=2`, and `t_end=2.0`.
- `Verified`: `large_subsonic` changes only the wind speed to `M_s=0.5`.
- `Verified`: `large_supersonic` changes only the wind speed to `M_s=2.0`.
- `Verified`: `large_low_chi` changes only `chi` to `2`.
- `Verified`: `large_high_chi` changes only `chi` to `32`.
- `Verified`: `large_strong_field` changes only the aligned field strength to `beta=0.5`, giving `Bx=2.0`.
- `Verified`: `large_weak_field` changes only the aligned field strength to `beta=8.0`, giving `Bx=0.5`.
- `Verified`: `large_static_control` sets both ambient and cloud velocity to zero while keeping the uniform magnetic/pressure state.
- `Verified`: `large_magnetic_parallel` flips the aligned field sign to `Bx=-1.0`, so the wind and magnetic vectors are parallel instead of anti-parallel.
- `Verified`: `large_hydrodynamic_control` sets `Bx=By=0`, so the run is unmagnetized and writes `beta=inf`.

## Derived Numbers
- `Verified`: For the baseline large tunnel, `gamma=5/3`, `c_s=sqrt(5/3)=1.290994448736`, `M_s=1.161895003862`, `M_A=1.5`, `M_f=1.161895003862`, `beta=2`, ram pressure `=2.25`, and `t_cc=sqrt(8)*0.2/1.5=0.377123616633`.
- `Verified`: At `N=128` on the large domain, `dx=4/128=0.03125` and the cloud radius spans `0.2/dx=6.4` cells.
- `Verified`: At `N=256` on the large domain, `dx=4/256=0.015625` and the cloud radius spans `12.8` cells.

## Metadata Surface
- `Verified`: Every current HDF5 output now writes `domain_metadata/{domain_min, domain_max, domain_length, N, dx}`.
- `Verified`: Wind-tunnel runs additionally write `wind_tunnel_metadata` with `wind_case`, `wind_case_argument`, cloud geometry, density contrast, ambient state, cloud initial velocity, `gamma`, `beta`, sonic/Alfven/fast Mach numbers, ram pressure, cloud-crushing time, final time, cells per cloud radius, and boundary names.
- `Verified`: `parameters/M_s` and `parameters/beta` are now meaningful for `problem_type=6`; they are no longer left at placeholder zeros.
- `Verified`: Python analysis uses the physical-domain metadata rather than assuming `[0, 1]`.

## Analysis And Matrix Tooling
- `Verified`: `scripts/analyze_wind_tunnel.py` now reads physical-domain metadata, computes tracer diagnostics in physical coordinates, and plots with the correct physical extent.
- `Verified`: `scripts/run_wind_tunnel_matrix.py` enumerates the large-domain named cases explicitly, prints each solver command, records elapsed runtime, preserves logs, and writes `outputs/expanded_wind_tunnel/matrix/manifest.json`.
- `Verified`: `scripts/analyze_wind_tunnel_matrix.py` produces the fixed-time CSV summaries, resolution comparison, overview plots, mass-budget plot, magnetic-vector figures, and `summary.md` under `outputs/expanded_wind_tunnel/matrix/`.
- `Verified`: Fixed-time comparisons are keyed to physical time first: `t = 0.25, 0.50, 0.75, 1.00` for the matrix, plus `t = 1.50, 2.00` for the long large-baseline and magnetic sign-reversal figures.
- `Verified`: `t / t_cc` is retained as secondary metadata only.

## Exact Commands
- `Verified`: Build/test environment for this task:
  `export FC=h5fc`
  `export FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp'`
  `export HDF5_LIBS=''`
  `export MAKEFLAGS=-e`
  `export OMP_NUM_THREADS=1`
- `Verified`: Baseline-equivalent runs:
  `./chimera 6 256 0 output/ result.h5`
  `./chimera 6 256 0 output/ result.h5 wind_case=baseline`
- `Verified`: Large-domain run syntax:
  `./chimera 6 256 0 output/ result.h5 wind_case=large_baseline`
- `Verified`: Matrix commands:
  `.venv/bin/python scripts/run_wind_tunnel_matrix.py --output-dir outputs/expanded_wind_tunnel/matrix`
  `.venv/bin/python scripts/analyze_wind_tunnel_matrix.py --manifest outputs/expanded_wind_tunnel/matrix/manifest.json --output-dir outputs/expanded_wind_tunnel/matrix --show-b-vectors --show-b-streamlines`

## Permanent Tests
- `Verified`: `tests/physics/test_wind_tunnel.py` remains the baseline end-to-end wind-tunnel regression.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py` now covers legacy-baseline equivalence, coordinate-translation invariance, large-domain metadata, named-case initialization, static-control stability, magnetic sign reversal, and the short completion matrix.
- `Verified`: `tests/structural/test_structural.py` now requires `domain_metadata` and `wind_tunnel_metadata` for `problem_type=6`.
- `Verified`: `tests/structural/test_wind_tunnel_analysis_tools.py` protects the `avg(|divB|)` log parsing and the magnetic orientation-check output.
- `Verified`: See [wind_tunnel_test_matrix.md](wind_tunnel_test_matrix.md) for the matrix/test split and the expected analysis outputs.

## Known Limits
- `Verified`: The code is still square-only; `Nx != Ny`, `Lx != Ly`, and elongated rectangular tunnels are out of scope.
- `Verified`: The current verified inflow family is uniform and aligned with x; oblique or spatially varying inflow remains unverified.
- `Verified`: No virtual probes, new CME-transit problem, cooling, resistivity, viscosity, or full experiment-management layer were added here.
- `Verified`: Once the tracer remnant becomes very small, centroid/width diagnostics describe the surviving material, not a rigid cloud body.
