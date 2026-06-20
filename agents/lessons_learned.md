# Lessons Learned

- `Verified`: Source and tests are a higher-confidence record than `README.md` when they disagree. A concrete example already exists: the README boundary-condition value table does not match `src/mhd_config.f90`.
- `Verified`: The validation reference file is protected by an in-repo SHA-256 checksum guard, so accidental changes to `tests/validation/ot_reference.h5` should be treated as serious.
- `Verified`: The unified test runner excludes slow validation tests by default; do not assume a plain `python3 scripts/run_tests.py` exercises the full validation suite.
