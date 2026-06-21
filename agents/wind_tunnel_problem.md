# Wind-Tunnel Problem

This page records the nominal `problem_type = 6` ram-pressure wind-tunnel setup added on 2026-06-21.

## Intent
- `Verified`: The problem is a 2D MHD wind tunnel with plasma entering at `xhi` and travelling toward negative x.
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
- `Verified`: Pytest suite commands used for this task:
  `.venv/bin/python scripts/run_tests.py --structural`
  `.venv/bin/python scripts/run_tests.py --physics`
  `OMP_NUM_THREADS=1 .venv/bin/python -m pytest -vv -s --basetemp=outputs/ot_validation_demo/pytest_published tests/validation/test_validation.py::TestOTVortexValidation`
- `Verified`: Direct wind-tunnel runs:
  `OMP_NUM_THREADS=1 ./chimera 6 64 0 "$(pwd)/outputs/wind_tunnel_demo/run/" wind_tunnel_cloud_N64.h5`
  `OMP_NUM_THREADS=1 ./chimera 6 128 0 "$(pwd)/outputs/wind_tunnel_demo/run/" wind_tunnel_cloud_N128.h5`
- `Verified`: Analysis command:
  `MPLCONFIGDIR="$(pwd)/outputs/wind_tunnel_demo/mplcache" .venv/bin/python scripts/analyze_wind_tunnel.py --h5 outputs/wind_tunnel_demo/run/wind_tunnel_cloud_N128.h5 --log outputs/wind_tunnel_demo/run/wind_tunnel_N128_stdout.log --preflight-h5 outputs/wind_tunnel_demo/run/wind_tunnel_cloud_N64.h5 --preflight-log outputs/wind_tunnel_demo/run/preflight_N64_stdout.log --output-dir outputs/wind_tunnel_demo/run`

## Diagnostics
- `Verified`: `outputs/wind_tunnel_demo/run/diagnostics.csv` records per-snapshot extrema, total mass/energy, density-weighted mean `Vx`, mean magnetic/kinetic/thermal energy density, xhi/xlo strip means, logged `avg(|divB|)`, and excess-density cloud-proxy metrics.
- `Verified`: The cloud proxy uses `w = max(rho - rho_w, 0)`. This is not a passive tracer, so shocked ambient material can contribute.
- `Verified`: `field_evolution.png` shows density and `Vx` at representative times using common per-field color limits and physical x-direction orientation.
- `Verified`: `cloud_diagnostics.png` tracks proxy centroid, excess-mass fraction, excess-weighted `Vx`, and peak density.
- `Verified`: `boundary_diagnostics.png` compares the xhi strip against the prescribed inflow for `rho`, thermal pressure, `Vx`, and `Bx`.

## Known Limitations
- `Verified`: The current solver is still square-only. Arrays, loops, reconstruction calls, CFL logic, constrained transport, output buffers, and many tests assume `N x N`, `dx = dy`, and `Lx = Ly`.
- `Verified`: A true elongated wind tunnel would require a dedicated `Nx/Ny/Lx/Ly` refactor across `mhd_config`, `mhd_init`, `mhd_driver`, `mhd_field_ops`, `mhd_derivatives`, `mhd_flux`, `mhd_write_h5`, Python readers, and regression tests.
- `Verified`: Only the uniform aligned-field inflow case is verified. Arbitrary magnetic-field orientation at inflow is unverified.
- `Verified`: The current prescribed-boundary plumbing is uniform in space. Nonuniform inflow profiles are unverified.
- `Verified`: There is no passive tracer for cloud material, so all cloud diagnostics are proxy measurements rather than exact cloud identities.

## Later Sweep Parameters
- `Verified`: The most obvious runtime sweep parameters are `rho_w`, `p_th_w`, `vx_w`, `Bx_w`, `By_w`, cloud density contrast, cloud radius, cloud transition width, cloud center, `gamma`, `tEnd`, and output cadence.
