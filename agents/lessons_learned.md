# Lessons Learned

- `Verified`: Source and tests are a higher-confidence record than `README.md` when they disagree. A concrete example already exists: the README boundary-condition value table does not match `src/mhd_config.f90`.
- `Verified`: The validation reference file is protected by an in-repo SHA-256 checksum guard, so accidental changes to `tests/validation/ot_reference.h5` should be treated as serious.
- `Verified`: The unified test runner excludes slow validation tests by default; do not assume a plain `python3 scripts/run_tests.py` exercises the full validation suite.
- `Verified`: `make tests` is the cheapest real build probe when auditing a fresh machine, because it bypasses `src/mhd_write_h5.f90` and the HDF5 link step. During the 2026-06-20 audit, that let us distinguish a base `gfortran` link failure from the separate missing-`hdf5.mod` problem on the full `make all` path.
- `Verified`: On macOS, `ld: library 'System' not found` from Homebrew `gfortran` can come from a stale compiler sysroot even when Command Line Tools are installed correctly. `gfortran -print-sysroot`, `gfortran -v`, and a tiny hello-world link test are enough to confirm or rule that out quickly.
- `Verified`: On this machine's macOS `26.3.1`, Homebrew `4.4.8` required command-local `HOMEBREW_FAKE_MACOS=15.0` for narrow package operations. When upgrading `gcc`, Homebrew also tried to upgrade unrelated dependents; `HOMEBREW_NO_INSTALL_CLEANUP=1` and `HOMEBREW_NO_INSTALLED_DEPENDENTS_CHECK=1` kept the later `hdf5` install within task scope.
- `Verified`: CHIMERA uses total pressure internally but writes thermal pressure to HDF5. Future tests, analysis scripts, and documentation should treat in-memory `P` and on-disk `/P` as different quantities.
- `Verified`: The automated suites primarily validate the default compile-time build (`Rusanov + MC + slope limiting + MOOD`). Do not claim evidence for `HLLE`, `HLLD`, `Van Leer`, or no-limiter behavior unless those branches are explicitly rebuilt and exercised.
- `Verified`: `problem_type=5` is the only inspected path that explicitly initializes the realized `parameters/M_s` and `parameters/beta` datasets before HDF5 output.
