# Open Questions

- `Unknown`: `README.md` references `scripts/convert_athena_to_reference.py`, but that file is not present in the inspected repository tree. Where is the intended reference-regeneration path documented now?
- `Unknown`: Should the README boundary-condition constant table be corrected to match `src/mhd_config.f90`?
- `Unknown`: What is the supported local build recipe for machines that do not match the Linux-style HDF5 paths hard-coded in `Makefile`? The 2026-06-20 macOS/Homebrew audit found no `h5fc`, no discoverable `hdf5.mod`, and no `libhdf5_fortran` under `/opt/homebrew` or `/usr/local`.
- `Unknown`: Is Homebrew GCC on current macOS expected to need additional sysroot or linker setup before CHIMERA can build? In the 2026-06-20 audit, even a hello-world `gfortran` link failed with `ld: library 'System' not found`.
- `Unknown`: Is `pytest` expected to be provisioned externally for contributors, or should the repository document a bootstrap path for Python test dependencies? The audited `python3` also lacked `numpy`, `h5py`, and `matplotlib`.
- `Unknown`: Are there accepted solver/limiter combinations beyond the defaults that should be documented as supported versus experimental?
