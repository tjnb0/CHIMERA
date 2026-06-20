# Priorities

- `Verified`: Highest-value documentation follow-up is to reconcile repo documentation with the current code and tests, especially where the README disagrees with `src/mhd_config.f90` or references missing tooling.
- `Verified`: A practical next baseline task is to verify a real build and at least one representative test path on a supported environment, then update [baseline.md](baseline.md) with facts instead of assumptions.
- `Inferred`: If future work touches numerics, add decision records under [decisions/README.md](decisions/README.md) so solver-behavior changes do not get lost in commit history.
- `Inferred`: If future work expands contributor onboarding, document the expected Python and HDF5 toolchain bootstrap path rather than leaving it implicit.
