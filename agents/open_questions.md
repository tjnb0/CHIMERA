# Open Questions

- `Unknown`: `README.md` references `scripts/convert_athena_to_reference.py`, but that file is not present in the inspected repository tree. Where is the intended reference-regeneration path documented now?
- `Unknown`: Should the README boundary-condition constant table be corrected to match `src/mhd_config.f90`?
- `Unknown`: What is the supported local build recipe for machines that do not match the Linux-style HDF5 paths hard-coded in `Makefile`?
- `Unknown`: Is `pytest` expected to be provisioned externally for contributors, or should the repository document a bootstrap path for Python test dependencies?
- `Unknown`: Are there accepted solver/limiter combinations beyond the defaults that should be documented as supported versus experimental?
