# Baseline

This page separates commands that are documented by the repository from what was actually checked in this workspace on 2026-06-20.

## Repository-Documented Commands
- `Verified`: `README.md` documents `make`, `make tests`, and `python scripts/run_tests.py` as the primary build/test entrypoints.
- `Verified`: `README.md` documents direct binary usage as `./chimera <problem_type> <N> <seed> [output_path] [h5_filename] [target_M_s target_beta]`.
- `Verified`: `README.md` documents `python scripts/run_mhd.py` and `python scripts/run_mhd_MC.py` as helper entrypoints.
- `Verified`: `scripts/run_tests.py --help` and the script source confirm the documented flags `--structural`, `--physics`, `--stress`, `--validation`, and `--all`.

## Machine And Git State
- `Verified`: Audit workspace root was `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`.
- `Verified`: `git rev-parse HEAD` returned commit `12ef97db6ac19d2914f3ea9bbedb2183c80b74d6`.
- `Verified`: `git branch --show-current` returned `codex/dev`.
- `Verified`: `git status --short --branch` returned `## codex/dev`, so there were no tracked modifications before the audit started.
- `Verified`: `git merge-base --is-ancestor codex/dev HEAD` exited successfully, so the current `HEAD` descends from `codex/dev`.
- `Verified`: `uname -srm` reported `Darwin 25.3.0 arm64`.
- `Verified`: `sw_vers` reported `macOS 26.3.1` with build `25D771280a`.
- `Verified`: `xcode-select -p` returned `/Library/Developer/CommandLineTools`.
- `Verified`: `xcrun --show-sdk-path` returned `/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk`.
- `Verified`: `which gfortran` returned `/opt/homebrew/bin/gfortran`.
- `Verified`: `gfortran --version` reported `GNU Fortran (Homebrew GCC 13.1.0) 13.1.0`.
- `Verified`: `gfortran -print-file-name=libgomp.a` resolved to Homebrew GCC's `libgomp.a`, and `printf "" | gfortran -fopenmp -dM -E -x c -` defined `_OPENMP 201511`.
- `Verified`: `which python3` returned `/opt/homebrew/bin/python3`.
- `Verified`: `python3 --version` reported `Python 3.11.4`.
- `Verified`: `python3 -c '...'` reported executable `/opt/homebrew/opt/python@3.11/bin/python3.11`, CPython `3.11.4`, `venv_active=False`, and `soabi=cpython-311-darwin`.
- `Verified`: `python3 -c 'import importlib.util; ...'` found `h5py=missing`, `numpy=missing`, `matplotlib=missing`, and `pytest=missing`.
- `Verified`: `env | rg '^(OMP_NUM_THREADS|OMP_|FC|FFLAGS|CPPFLAGS|CFLAGS|CXXFLAGS|LDFLAGS|LIBRARY_PATH|LD_LIBRARY_PATH|DYLD_LIBRARY_PATH|CPATH|C_INCLUDE_PATH|CPLUS_INCLUDE_PATH|PKG_CONFIG_PATH|HDF5_|VIRTUAL_ENV|CONDA_PREFIX|PYTHONPATH|PATH)='` matched only `PATH`, so `OMP_NUM_THREADS` and the other listed build/test variables were unset in the audit shell.
- `Verified`: No `h5fc` or `h5cc` wrapper was available on `PATH`.
- `Verified`: `pkg-config` could not resolve `hdf5-fortran`.
- `Verified`: `find /opt/homebrew ...` and `find /usr/local ...` found no `hdf5.mod`, `libhdf5_fortran*`, `libhdf5*`, `h5fc`, or `h5cc` under those prefixes during this audit.
- `Verified`: The current `Makefile` uses `FFLAGS = -O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp -I/usr/lib64/gfortran/modules` and `HDF5_LIBS = -L/usr/lib64 -lhdf5_fortran -lhdf5`.
- `Inferred`: The `Makefile` HDF5 include and library paths are Linux-oriented and are not portable to this audited macOS/Homebrew setup as written.

## Command Audit

### Git Safety Checks
- `Verified`: Command `git status --short --branch`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `## codex/dev`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `git branch --show-current`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `codex/dev`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `git merge-base --is-ancestor codex/dev HEAD`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `HEAD` descends from `codex/dev`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `git rev-parse HEAD`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `12ef97db6ac19d2914f3ea9bbedb2183c80b74d6`; generated or modified files: none; failure class: not applicable.

### Environment Discovery
- `Verified`: Command `uname -srm`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `Darwin 25.3.0 arm64`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `sw_vers`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `macOS 26.3.1` build `25D771280a`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `which gfortran`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `/opt/homebrew/bin/gfortran`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `gfortran --version`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `GNU Fortran (Homebrew GCC 13.1.0) 13.1.0`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `which python3`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `/opt/homebrew/bin/python3`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `python3 --version`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `Python 3.11.4`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `python3 -c 'import os,platform,sys,sysconfig; ...'`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result executable `/opt/homebrew/opt/python@3.11/bin/python3.11`, CPython `3.11.4`, no venv; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `env | rg '^(OMP_NUM_THREADS|OMP_|FC|FFLAGS|CPPFLAGS|CFLAGS|CXXFLAGS|LDFLAGS|LIBRARY_PATH|LD_LIBRARY_PATH|DYLD_LIBRARY_PATH|CPATH|C_INCLUDE_PATH|CPLUS_INCLUDE_PATH|PKG_CONFIG_PATH|HDF5_|VIRTUAL_ENV|CONDA_PREFIX|PYTHONPATH|PATH)='`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result only `PATH` matched; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `which h5fc`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result `h5fc not found`; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `h5fc -show`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `127`; result `command not found`; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `h5fc -showconfig`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `127`; result `command not found`; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `which h5cc`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result `h5cc not found`; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `h5cc -show`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `127`; result `command not found`; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `pkg-config --modversion hdf5-fortran`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result `Package 'hdf5-fortran' not found`; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `pkg-config --cflags --libs hdf5-fortran`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result `Package 'hdf5-fortran' not found`; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `gfortran -print-file-name=libgomp.a`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result Homebrew `libgomp.a` path resolved; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `printf "" | gfortran -fopenmp -dM -E -x c - | rg _OPENMP`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `_OPENMP 201511`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `find /opt/homebrew -maxdepth 4 \( -name 'hdf5.mod' -o -name 'libhdf5_fortran*' -o -name 'libhdf5*' -o -name 'h5fc' -o -name 'h5cc' \) 2>/dev/null | sort`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result no matches; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `ls -la /opt/homebrew/include 2>/dev/null | rg hdf5`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result no HDF5 include entries; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `ls -la /opt/homebrew/lib 2>/dev/null | rg hdf5`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result no HDF5 library entries; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `find /usr/local -maxdepth 4 \( -name 'hdf5.mod' -o -name 'libhdf5_fortran*' -o -name 'libhdf5*' -o -name 'h5fc' -o -name 'h5cc' \) 2>/dev/null | sort`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result no matches; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `sh -c 'tmpdir=$(mktemp -d /private/tmp/chimera_omp_probe.XXXXXX) && ... gfortran -fopenmp ... && "$tmpdir/omp_probe"'`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result preprocessing and compile step proceeded, but link failed with `ld: library 'System' not found`; generated or modified files: temporary files under `/private/tmp/chimera_omp_probe.*`; likely failure class: environment/toolchain.
- `Verified`: Command `python3 -m pytest --version`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result `No module named pytest`; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `python3 -c 'import importlib.util; mods=[\"h5py\",\"numpy\",\"matplotlib\",\"pytest\"]; ...'`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result all four modules reported missing; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `sh -c 'tmpdir=$(mktemp -d /private/tmp/chimera_fc_probe.XXXXXX) && ... gfortran -c ... && gfortran ... && "$tmpdir/hello"'`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result object compilation succeeded but final link failed with `ld: library 'System' not found`; generated or modified files: temporary files under `/private/tmp/chimera_fc_probe.*`; likely failure class: environment/toolchain.
- `Verified`: Command `ls /opt/homebrew/Cellar | rg '^hdf5(@.*)?$'`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result no Homebrew `hdf5` Cellar entry matched; generated or modified files: none; likely failure class: dependency.
- `Verified`: Command `xcode-select -p`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `/Library/Developer/CommandLineTools`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `xcrun --show-sdk-path`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result `/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk`; generated or modified files: none; failure class: not applicable.

### Build And Test Attempts
- `Verified`: Command `make -n all`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result printed the full compile and link recipe for `chimera`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `make -n tests`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result printed the full compile and link recipe for the Fortran unit-test executables; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `git ls-files --others --ignored --exclude-standard`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result before builds showed only `.DS_Store` as ignored local state; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `find obj mod outputs tests/fortran -maxdepth 1 -type f 2>/dev/null | sort`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result before builds showed only the checked-in Fortran test sources under `tests/fortran/`; generated or modified files: none; failure class: not applicable.
- `Verified`: Command `make tests`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `2`; result compiled `src/mhd_config.f90` and `src/mhd_change_states.f90`, then failed linking `tests/fortran/test_change_states` with `ld: library 'System' not found`; generated or modified files: `obj/mhd_config.o`, `obj/mhd_change_states.o`, `mod/mhd_config.mod`, and `mod/mhd_change_states.mod`; likely failure class: environment/toolchain. It also emitted `f951: Warning: Nonexistent include directory '/usr/lib64/gfortran/modules'`.
- `Verified`: Command `find obj mod tests/fortran -maxdepth 1 -type f 2>/dev/null | sort`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result confirmed the partial build artifacts above and no test executable; generated or modified files: none beyond reporting state; failure class: not applicable.
- `Verified`: Command `make all`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `2`; result failed compiling `src/mhd_write_h5.f90` at `use hdf5` with `Fatal Error: Cannot open module file 'hdf5.mod'`; generated or modified files: no new files beyond the partial `make tests` artifacts; likely failure class: dependency plus build-system portability. It also emitted `f951: Warning: Nonexistent include directory '/usr/lib64/gfortran/modules'`.
- `Verified`: Command `python3 scripts/run_tests.py --structural`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `1`; result the unified runner failed in its build phase with the same `hdf5.mod` error before any Fortran executable or pytest case ran; generated or modified files: no new repo files beyond the partial `make tests` artifacts already present; likely failure class: dependency plus build-system portability.
- `Verified`: Command `make clean`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result removed partial build outputs (`chimera`, `tests/fortran/test_*`, `obj/*.o`, `mod/*.mod`) and left empty `obj/` and `mod/` directories; generated or modified files: cleaned the partial build artifacts created by `make tests`; failure class: not applicable.
- `Verified`: Command `find obj mod tests/fortran -maxdepth 1 -type f 2>/dev/null | sort`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result after `make clean` showed only the checked-in Fortran source files; generated or modified files: none beyond reporting state; failure class: not applicable.
- `Verified`: Command `git ls-files --others --ignored --exclude-standard`; working directory `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA`; exit `0`; result after `make clean` again showed only `.DS_Store`; generated or modified files: none; failure class: not applicable.

## Commands Verified On This Machine
- `Verified`: Git safety checks passed on `codex/dev`, and the branch descends from `codex/dev`.
- `Verified`: The local shell exposed Homebrew `gfortran` 13.1.0 and Homebrew `python3` 3.11.4 on macOS 26.3.1 arm64.
- `Verified`: OpenMP preprocessing support is present (`_OPENMP 201511`), but both a hello-world probe and an OpenMP probe failed at link time with `ld: library 'System' not found`.
- `Verified`: No HDF5 Fortran wrapper, library metadata, or `hdf5.mod` installation was discoverable from `PATH`, `pkg-config`, `/opt/homebrew`, or `/usr/local`.
- `Verified`: The repo's real `make tests` path exercises plain Fortran compilation first and, on this machine, fails at the test-executable link step.
- `Verified`: The repo's real `make all` and `python3 scripts/run_tests.py --structural` paths both fail earlier at `src/mhd_write_h5.f90` because `hdf5.mod` is unavailable and the `Makefile` points at `/usr/lib64`.
- `Verified`: `make clean` restored the workspace to the pre-audit practical state aside from the pre-existing ignored `.DS_Store`.

## Commands Not Yet Verified Here
- `Unknown`: No `chimera` executable was produced successfully on this machine during this audit.
- `Unknown`: No Fortran unit-test executable ran successfully on this machine during this audit.
- `Unknown`: No pytest suite ran successfully on this machine during this audit because the Python dependencies are absent and the build phase fails first.
- `Unknown`: No direct binary smoke test (`./chimera ...`) was attempted because the executable never built.
- `Unknown`: `python scripts/run_mhd.py` was not executed because it deletes existing `outputs/*.h5` when `run_new_sim = True` and requires a successful build first.
- `Unknown`: `python scripts/run_mhd_MC.py` was not executed because it is a long-running batch helper (`N_RUNS = 1000`) and requires a successful build first.
- `Unknown`: `python3 scripts/run_tests.py --physics`, `--stress`, `--validation`, and `--all` were not run because cheaper prerequisites already failed, and the slower suites would not add new signal until the toolchain and HDF5 setup are fixed.

## Practical Implications
- `Verified`: Future agents should not claim that CHIMERA builds or tests pass on this machine; no documented build or test command completed successfully during this audit.
- `Verified`: The first blocking layer is environment/toolchain: Homebrew `gfortran` can compile objects but cannot currently link executables on this machine.
- `Verified`: The second blocking layer is dependency setup and portability: HDF5 Fortran bindings are not installed or not discoverable, and the `Makefile` assumes Linux-style `/usr/lib64` paths.
- `Verified`: The Python test surface is also unavailable in the audited interpreter because `pytest`, `numpy`, `h5py`, and `matplotlib` are all missing.
- `Inferred`: Once the linker and HDF5 setup are addressed, `make tests` remains the cheapest real command for rechecking the base Fortran toolchain before retrying `make all` and the pytest-driven suites.
