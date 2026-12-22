# Passive CME Tracer

This page records the passive material-tracking contract added for cloud/CME-origin material.

## Governing Definition
- `Verified`: The reported tracer field is `C_cme`, a cell-centered mass fraction with intended range `0 <= C_cme <= 1`.
- `Verified`: The evolved conserved quantity is `Q_cme = rho * C_cme * vol`, stored in source as the cell-integrated array `Q_cme`.
- `Verified`: The tracer is dynamically passive: it does not contribute to `rho`, momentum, pressure, total energy, magnetic field, characteristic speeds, or the CFL timestep.

## Storage And Update Path
- `Verified`: `src/mhd_tracer.f90` owns the tracer state, reconstructions, face fluxes, prescribed boundary fraction, snapshot buffer, and clipping diagnostics.
- `Verified`: `src/main.f90` initializes tracer storage, derives the problem-specific initial `cme_fraction`, converts it to conserved `Q_cme`, and passes trimmed tracer snapshots plus metadata to the HDF5 writer.
- `Verified` The driver updates `Q_cme` in every SSP-RK3 stage. It accounts for open low faces before clipping roundoff and uses the same stage weights as the fluid update.

## Flux Formula
- `Verified`: The tracer uses the already-computed density mass flux `F_rho` at each face.
- `Verified`: The face tracer fraction is upwinded from the reconstructed cell fractions:
  if `F_rho > 0`, use the left face state;
  if `F_rho < 0`, use the right face state;
  if `F_rho = 0`, use the arithmetic mean of the left and right tracer fractions.
- `Verified`: The conservative tracer flux is `F_q = C_face * F_rho`.
- `Verified`: Consistency proof is immediate: if `C_L = C_R = C0`, then `C_face = C0` for every sign of `F_rho`, so `F_q = C0 * F_rho`.

## Reconstruction And Boundedness
- `Verified`: The code reconstructs `C_cme`, not `Q_cme`, so a spatially constant mass fraction stays constant even when `rho` is nonuniform.
- `Verified`: `tests/fortran/test_tracer.f90` verifies constant-fraction preservation after a complete SSP-RK3 evolution under nonuniform `rho` and compressible velocity.
- `Verified`: Tracer boundedness is monotone to within roundoff in the tested cases. The only clipping allowed in `src/mhd_tracer.f90` is roundoff-scale clipping with tolerance `1e-12`.
- `Verified`: The HDF5 metadata records `preclip_min`, `preclip_max`, `postclip_min`, `postclip_max`, and `mass_correction` so any clipping event is visible downstream.

## Problem 6 Initialization
- `Verified`: The wind-tunnel cloud tracer is derived from the existing smoothed density profile rather than copied from the geometric smoothing function alone.
- `Verified`: For a mixed cell with `rho = (1-S) * rho_w + S * rho_cloud`, the code interprets the components as `rho_cme = S * rho_cloud`, `rho_ambient = (1-S) * rho_w`, and `C_cme = rho_cme / rho`.
- `Verified`: This construction gives `C_cme ~ 1` inside the dense cloud core, `C_cme ~ 0` in the ambient wind, and an interpretable mixed interface across the smoothed transition.
- `Verified` The ambient wind carries zero tracer fraction at xlo for the CME surrogate and at xhi for the other wind cases.
- `Verified`: The tracer initializer now follows the physical square-domain metadata, so translated domains with identical relative cloud placement produce identical tracer arrays and only shifted coordinate metadata.
- `Verified`: Problems without cloud/CME material leave the tracer disabled and keep `cme_fraction = 0`.

## Boundary Semantics
- `Verified`: Periodic boundaries wrap the tracer exactly like the cell-centered primitive state.
- `Verified`: Outflow boundaries use zero-gradient tracer state.
- `Verified`: Fixed and inflow boundaries require an explicitly prescribed tracer fraction; they must not silently copy tracer-bearing material from the interior.
- `Verified`: Mixed corners reuse the same geometry and precedence rules as the primitive-state boundary handling.
- `Verified`: `tests/fortran/test_tracer.f90` checks ghost-cell values, mixed inflow/periodic corner behavior, and the resulting boundary face tracer fluxes.

## Open-Boundary Budget Contract
- `Verified` In `src/mhd_tracer.f90::apply_tracer_boundary_fluxes`, the signed budget uses the same low-face transport added to `Q_cme` and the high-face fluxes used by `update_conserved`. At prescribed low faces, positive mass flux uses the prescribed fraction and negative mass flux uses the adjacent interior fraction.
- `Verified`: `src/mhd_driver.f90::run_simulation` accumulates the per-step tracer boundary transport with the same SSP-RK3 weights used by the solution update, namely `1/6`, `1/6`, and `2/3` for the three stage operators.
- `Verified`: The signed cumulative net tracer boundary transport satisfies the discrete contract `M(t) - M(0) = net_domain_mass_change` up to roundoff in the tracked open-boundary regressions.

## HDF5 Schema
- `Verified`: Tracer-enabled runs write snapshots under the permanent group name `cme_fraction`.
- `Verified`: The tracer snapshot count, spatial shape, and time alignment match `rho`.
- `Verified`: Modern outputs also write `domain_metadata/{domain_min, domain_max, domain_length, N, dx}` and, for `problem_type=6`, `wind_tunnel_metadata` describing the case geometry, ambient state, Mach numbers, beta, ram pressure, and cloud-crushing time.
- `Verified`: The metadata group `cme_fraction_metadata` records `tracer_name`, `description`, `intended_range`, `evolved_conserved_quantity`, `ambient_inflow_fraction`, `enabled`, `preclip_min`, `preclip_max`, `postclip_min`, `postclip_max`, `mass_correction`, and the exact `t=0` `initial_tracer_mass`.
- `Verified`: The group `cme_fraction_budget` records cumulative signed time histories `net_domain_mass_change`, `xlo_domain_mass_change`, `xhi_domain_mass_change`, `ylo_domain_mass_change`, and `yhi_domain_mass_change`, all aligned with `time/sim_time`.
- `Verified`: Legacy or nontracer files may omit `cme_fraction`; the readers and structural tests are written to allow that.

## Permanent Tests And Analysis
- `Verified`: `tests/fortran/test_tracer.f90` is the primary unit-test surface for flux consistency across `C0 in {0, 0.25, 1}` and all supported Riemann solvers, exact constant-fraction preservation, multi-resolution periodic advection errors (`N=32,64,128`), mixed-corner boundary semantics, open-boundary budget closure, clipping thresholds, and exact tracer passivity against a tracer-disabled wind-tunnel evolution.
- `Verified`: `tests/physics/test_wind_tunnel.py::test_wind_tunnel_problem_runs_and_cloud_moves_left` is the permanent end-to-end tracer regression for `problem_type=6`; it checks positive initial tracer mass, initial centroid placement, leftward transport, symmetry-plane retention, tracer-free ambient inflow, independent boundary-budget closure, and field positivity/finiteness.
- `Verified`: `tests/physics/test_wind_tunnel_cases.py` extends the permanent tracer surface to the named large-domain cases, the static control, the baseline-vs-shifted translation invariance check, and the short completion matrix.
- `Verified`: `tests/structural/test_structural.py` now checks the tracer HDF5 schema, the aligned `cme_fraction_budget` histories, the presence of both cloud and tracer-free ambient material in the first saved tracer snapshot, and analysis-reader compatibility with files that do not contain `cme_fraction`.
- `Verified`: `scripts/analyze_wind_tunnel.py` uses `cme_fraction` when available, consumes either `/usr/bin/time -p` timing or metadata timing when present, reads the physical domain from metadata, and falls back explicitly to the density proxy only for older files.
- `Verified`: `scripts/analyze_tracer_resolution.py` generates the fixed-time `N=64/128/256` tracer comparison CSV, plots, and summary under `outputs/passive_tracer_validation/resolution/`.
- `Verified`: `scripts/analyze_wind_tunnel_matrix.py` now computes fixed-time tracer metrics on physical coordinates, magnetic-vector diagnostics in tracer-rich regions (`cme_fraction >= 0.1` by default), and the independent tracer mass-budget closure for the named large-domain matrix.
- `Verified`: The late-time wind-tunnel tracer centroid and width become remnant-only diagnostics once the remaining tracer mass drops below `10%` of the exact `t=0` tracer mass; the fixed-time resolution summary marks that state explicitly instead of treating those late centroids as cloud-trajectory proxies.

## Future CME And Probe Guidance
- `Verified`: A future CME-transit problem should initialize `C_cme` from physically meaningful component densities exactly as the wind-tunnel problem does: derive `rho_cme` and `rho_ambient`, then set `C_cme = rho_cme / rho` and prescribe the intended inflow tracer fraction explicitly.
- `Verified`: Future virtual probes should sample `cme_fraction` directly from the cell-centered tracer field written to HDF5, alongside `rho` and the other cell-centered fields.
- `Verified`: If a probe needs cloud-origin mass density rather than fraction, it should derive `q_cme = rho * cme_fraction` from the sampled fields rather than reconstructing the old excess-density proxy.
- `Verified`: This task did not add virtual probes or a multi-tracer extension; both remain future design questions.
