# Wind-Tunnel Problem

This page records the nominal `problem_type = 6` ram-pressure wind-tunnel setup added on 2026-06-21.

## Intent
- `Verified`: The problem is a 2D MHD wind tunnel with plasma entering at `xhi` and travelling toward negative x.
- `Verified`: `problem_type=6` now includes one passive scalar `C_cme` for tracking cloud/CME-origin material without changing the MHD evolution.
- `Verified`: Boundary assignment is `BC_xlo = BC_OUTFLOW`, `BC_xhi = BC_INFLOW`, `BC_ylo = BC_PERIODIC`, `BC_yhi = BC_PERIODIC`.
- `Verified`: The initial cloud is an overdense circular profile only at `t = 0`; it is not pinned, refreshed, or held fixed during evolution.
- `Verified`: The current built-in problem adds no gravity, cooling, solid obstacle, source term, or external body force.

## Nominal Parameters
- `Verified`: `gamma = 5/3`
- `Verified`: Ambient wind state is `rho_w = 1.0`, `p_th_w = 1.0`, `vx_w = -1.5`, `vy_w = 0.0`, `Bx_w = 1.0`, `By_w = 0.0`.
- `Verified`: The solver expects total pressure in memory, so the prescribed and initialized in-memory pressure is `P_tot = p_th_w + 0.5 * (Bx_w^2 + By_w^2) = 1.5`.
- `Verified`: The cloud-to-wind density contrast is `chi = 8.0`.
- `Verified`: The cloud center is `(x, y) = (0.65, 0.50) * boxsize`.
- `Verified`: The cloud radius is `0.10 * boxsize`.
- `Verified`: The cloud uses a smooth circular transition of physical width `0.02 * boxsize`, not a cell-count-dependent taper.
- `Verified`: The cloud is initially at rest and shares the same uniform magnetic field as the ambient wind.

## Derived Dimensionless Numbers
- `Verified`: Sound speed is `c_s = sqrt(gamma * p_th_w / rho_w) = sqrt(5/3) = 1.290994448736`.
- `Verified`: Alfven speed is `v_A = |B| / sqrt(rho_w) = 1.0`.
- `Verified`: For propagation parallel to the field, the fast speed is `c_f = max(c_s, v_A) = 1.290994448736`.
- `Verified`: Sonic Mach number is `M_s = |vx_w| / c_s = 1.161895003863`.
- `Verified`: Alfven Mach number is `M_A = |vx_w| / v_A = 1.5`.
- `Verified`: Fast-magnetosonic Mach number is `M_f = |vx_w| / c_f = 1.161895003863`.
- `Verified`: Plasma beta is `beta = 2 * p_th_w / |B|^2 = 2.0`.
- `Verified`: Ram pressure is `rho_w * vx_w^2 = 2.25`.
- `Verified`: Cloud-crushing time based on radius is `t_cc = sqrt(chi) * r_c / |vx_w| = 0.188561808316`.

## Pressure And Magnetic Conventions
- `Verified`: CHIMERA evolves total pressure in memory and writes thermal pressure to HDF5. Any boundary prescription must therefore provide total pressure to the solver but compare against thermal pressure in output files and Python analysis.
- `Verified`: `problem_type = 6` initializes `b_x` and `b_y` directly from the uniform ambient field so the face-centered and cell-centered magnetic fields start consistent.
- `Verified`: The prescribed inflow state currently covers all primitive quantities used by the Riemann solve: `rho`, total `P`, `vx`, `vy`, `Bx`, and `By`.
- `Verified`: The passive tracer is initialized from component densities, not from geometry alone: if `rho = (1-S) * rho_w + S * rho_cloud`, then `rho_cme = S * rho_cloud`, `rho_ambient = (1-S) * rho_w`, and `C_cme = rho_cme / rho`.
- `Verified`: The prescribed ambient inflow tracer fraction is `C_cme = 0`, so fresh wind enters through `xhi` without cloud material.

## Exact Commands
- `Verified`: Build environment used for this task:
  `export FC=h5fc`
  `export FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp'`
  `export HDF5_LIBS=''`
  `export MAKEFLAGS=-e`
- `Verified`: Build commands:
  `make tests`
  `make all`
- `Verified`: Fortran unit tests:
  `tests/fortran/test_change_states`
  `tests/fortran/test_field_ops`
  `tests/fortran/test_bcs`
  `tests/fortran/test_tracer`
- `Verified`: Pytest suite commands used for this task:
  `.venv/bin/python scripts/run_tests.py --structural`
  `.venv/bin/python scripts/run_tests.py --physics`
  `OMP_NUM_THREADS=1 .venv/bin/python -m pytest -vv -s --basetemp=outputs/ot_validation_demo/pytest_published tests/validation/test_validation.py::TestOTVortexValidation`
- `Verified`: Direct wind-tunnel runs:
  `OMP_NUM_THREADS=1 ./chimera 6 64 0 "$(pwd)/outputs/passive_tracer_demo/pre_change/" wind_tunnel_baseline_N64.h5`
  `OMP_NUM_THREADS=1 ./chimera 6 64 0 "$(pwd)/outputs/passive_tracer_demo/post_change/" wind_tunnel_tracer_N64.h5`
- `Verified`: Analysis command:
  `MPLCONFIGDIR="$(pwd)/outputs/passive_tracer_demo/post_change/mplcache" .venv/bin/python scripts/analyze_wind_tunnel.py --h5 outputs/passive_tracer_demo/post_change/wind_tunnel_tracer_N64.h5 --log outputs/passive_tracer_demo/post_change/run.log --preflight-h5 outputs/passive_tracer_demo/pre_change/wind_tunnel_baseline_N64.h5 --preflight-log outputs/passive_tracer_demo/pre_change/wind_tunnel_baseline_N64.stdout.log --output-dir outputs/passive_tracer_demo/post_change --periodic-conservation-error <measured_rel_err>`
- `Verified`: Fixed-time resolution sweep commands:
  `OMP_NUM_THREADS=1 (/usr/bin/time -p ./chimera 6 64 0 "$(pwd)/outputs/passive_tracer_validation/resolution/" wind_tunnel_tracer_N64.h5) > outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N64.log 2>&1`
  `OMP_NUM_THREADS=1 (/usr/bin/time -p ./chimera 6 128 0 "$(pwd)/outputs/passive_tracer_validation/resolution/" wind_tunnel_tracer_N128.h5) > outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N128.log 2>&1`
  `OMP_NUM_THREADS=1 (/usr/bin/time -p ./chimera 6 256 0 "$(pwd)/outputs/passive_tracer_validation/resolution/" wind_tunnel_tracer_N256.h5) > outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N256.log 2>&1`
- `Verified`: Fixed-time resolution analysis command:
  `MPLCONFIGDIR="$(pwd)/outputs/passive_tracer_validation/resolution/mplcache" .venv/bin/python scripts/analyze_tracer_resolution.py --run 64:$(pwd)/outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N64.h5:$(pwd)/outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N64.log --run 128:$(pwd)/outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N128.h5:$(pwd)/outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N128.log --run 256:$(pwd)/outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N256.h5:$(pwd)/outputs/passive_tracer_validation/resolution/wind_tunnel_tracer_N256.log --output-dir $(pwd)/outputs/passive_tracer_validation/resolution`

## Diagnostics
- `Verified`: `outputs/passive_tracer_demo/post_change/diagnostics.csv` records per-snapshot extrema, total mass/energy, density-weighted mean `Vx`, mean magnetic/kinetic/thermal energy density, xhi/xlo strip means, logged `avg(|divB|)`, tracer mass/centroid/velocity/width, `cme_fraction` extrema, and the legacy density-proxy metrics.
- `Verified`: Tracer diagnostics use `q_cme = rho * cme_fraction` when `cme_fraction` is present.
- `Verified`: Tracer-enabled HDF5 files now also write `cme_fraction_budget` with cumulative signed boundary-transport histories and `cme_fraction_metadata/initial_tracer_mass` so fixed-time mass-loss ratios and independent budget closure can be evaluated directly from the saved run.
- `Verified`: The density proxy `w = max(rho - rho_w, 0)` is retained only as an explicitly labeled fallback for legacy files and side-by-side comparison; it is no longer the primary cloud-material diagnostic.
- `Verified`: `tracer_mass_vs_time.png`, `tracer_centroid_vs_time.png`, `tracer_evolution.png`, and `tracer_vs_density_proxy.png` are the current post-change demonstration plots.
- `Verified`: `outputs/passive_tracer_validation/resolution/resolution_metrics.csv`, `tracer_mass_resolution.png`, `tracer_centroid_resolution.png`, `tracer_width_resolution.png`, `tracer_morphology_resolution.png`, `mass_budget_closure.png`, `field_error_resolution.png`, and `summary.md` capture the fixed-time `N=64/128/256` tracer-validation sweep.

## Fixed-Time Resolution Results
- `Verified`: At `t = 0.25`, all three resolutions preserve the initial tracer mass to roundoff while the independently integrated net boundary transport stays below `4e-11` in magnitude.
- `Verified`: At `t = 0.50`, the remaining tracer-mass fractions are `0.97754` (`N=64`), `0.97374` (`N=128`), and `0.97164` (`N=256`), with budget-closure errors below `5e-15`.
- `Verified`: At `t = 0.75`, the remaining tracer-mass fractions are `0.76085`, `0.77080`, and `0.76506`, and the tracer centroid stays pinned to the symmetry plane within about `5e-5`.
- `Verified`: At `t = 1.00`, the remaining tracer-mass fractions are `0.06338`, `0.03928`, and `0.02616`; centroid and width values are therefore remnant-only diagnostics rather than robust cloud-trajectory measures.
- `Verified`: Field-level errors against block-averaged `N=256` decrease from `N=64` to `N=128` for `q_cme`, `cme_fraction`, `rho`, thermal pressure, and `Vx` at both `t = 0.25` and `t = 0.50`.
- `Verified`: `/usr/bin/time -p` wall times for the fixed-time sweep were `1.37 s` (`N=64`), `12.52 s` (`N=128`), and `109.62 s` (`N=256`).

## Known Limitations
- `Verified`: The current solver is still square-only. Arrays, loops, reconstruction calls, CFL logic, constrained transport, output buffers, and many tests assume `N x N`, `dx = dy`, and `Lx = Ly`.
- `Verified`: A true elongated wind tunnel would require a dedicated `Nx/Ny/Lx/Ly` refactor across `mhd_config`, `mhd_init`, `mhd_driver`, `mhd_field_ops`, `mhd_derivatives`, `mhd_flux`, `mhd_write_h5`, Python readers, and regression tests.
- `Verified`: Only the uniform aligned-field inflow case is verified. Arbitrary magnetic-field orientation at inflow is unverified.
- `Verified`: The current prescribed-boundary plumbing is uniform in space. Nonuniform inflow profiles are unverified.
- `Verified`: Only one passive tracer is available. Distinguishing multiple CMEs, chemical species, or separately tagged ambient components would require a new design.
- `Verified`: `cme_fraction` is conservative and bounded to roundoff tolerance, but it still experiences numerical diffusion like any other advected scalar.
- `Verified`: Once most tracer mass has exited the domain, the residual centroid and width reflect the remnant material rather than the original cloud body; fixed-time summaries mark those late diagnostics explicitly.

## Later Sweep Parameters
- `Verified`: The most obvious runtime sweep parameters are `rho_w`, `p_th_w`, `vx_w`, `Bx_w`, `By_w`, cloud density contrast, cloud radius, cloud transition width, cloud center, `gamma`, `tEnd`, and output cadence.
