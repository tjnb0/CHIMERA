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

## Repair And Smoke Run
- `Verified`: After the clean `codex/dev` safety checks passed, the authorized task branch `codex/fix/macos-smoke-run` was created successfully.
- `Verified`: `gfortran -v` from Homebrew GCC `13.1.0` reported `--with-sysroot=/Library/Developer/CommandLineTools/SDKs/MacOSX12.sdk`, while `ls -ld /Library/Developer/CommandLineTools/SDKs/MacOSX12.sdk /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk` showed that `MacOSX12.sdk` no longer existed and `MacOSX.sdk` pointed at `MacOSX26.2.sdk`.
- `Verified`: A minimal hello-world program failed with `ld: library 'System' not found` under GCC `13.1.0`, but the same probe linked and ran immediately when passed `-isysroot "$(xcrun --sdk macosx --show-sdk-path)"`. This isolated the original linker failure to the compiler's stale baked-in sysroot, not to missing Command Line Tools.
- `Verified`: Homebrew `4.4.8` initially rejected macOS `26.3.1` as unsupported. Command-local `HOMEBREW_FAKE_MACOS=15.0` was sufficient to use Homebrew without editing shell startup files.
- `Verified`: `HOMEBREW_FAKE_MACOS=15.0 HOMEBREW_NO_AUTO_UPDATE=1 /opt/homebrew/bin/brew upgrade gcc` upgraded the compiler from `13.1.0` to `14.2.0_1`. The command was interrupted after `gcc` completed because Homebrew began upgrading unrelated dependents, which was outside task scope.
- `Verified`: After the upgrade, `gfortran --version` reported `GNU Fortran (Homebrew GCC 14.2.0_1) 14.2.0`, `gfortran -print-sysroot` reported `/Library/Developer/CommandLineTools/SDKs/MacOSX15.sdk`, and a plain hello-world program compiled, linked, and ran without manual sysroot overrides.
- `Verified`: `HOMEBREW_FAKE_MACOS=15.0 HOMEBREW_NO_AUTO_UPDATE=1 HOMEBREW_NO_INSTALL_CLEANUP=1 HOMEBREW_NO_INSTALLED_DEPENDENTS_CHECK=1 /opt/homebrew/bin/brew install hdf5` installed `hdf5 1.14.5` plus `libaec`.
- `Verified`: `which -a h5fc` then returned `/opt/homebrew/bin/h5fc`, and `h5fc -showconfig` reported Fortran support ON with `/opt/homebrew/bin/gfortran 14.2.0`.
- `Verified`: A minimal temporary `use hdf5` program compiled with `h5fc`, ran successfully, created `/private/tmp/chimera_hdf5_probe.OzQCJh/probe.h5`, and `h5dump -n` showed a readable root group.
- `Verified`: A repository-local virtual environment was created at `.venv`, `.gitignore` was updated to ignore `.venv/`, and `.venv/bin/python -m pip install pytest numpy h5py matplotlib` succeeded.
- `Verified`: `.venv/bin/python -c "import pytest, numpy, h5py, matplotlib; print('Python dependencies OK')"` printed `Python dependencies OK`.
- `Verified`: `make tests FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS=''` and `make all FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS=''` both succeeded without tracked build-system changes.
- `Verified`: The direct Fortran unit-test executables `tests/fortran/test_change_states`, `tests/fortran/test_field_ops`, and `tests/fortran/test_bcs` all ran successfully and exited `0`.
- `Verified`: The first controlled solver run `OMP_NUM_THREADS=1 ./chimera 1 32 0 /private/tmp/chimera_smoke_run.sV3pss/output/ smoke_ot_n32.h5` completed in `0.328281` seconds, exited `0`, printed progress through `t = 1.000`, and kept the reported average `|divB|` below `1.2807E-14`.
- `Verified`: The smoke run produced `/private/tmp/chimera_smoke_run.sV3pss/output/smoke_ot_n32.h5` with size `5167232` bytes.
- `Verified`: A one-off `.venv/bin/python` + `h5py` verifier opened that HDF5 file, confirmed root groups `Bx, By, P, Vx, Vy, parameters, rho, time`, confirmed `100` snapshots per field, confirmed `(32, 32)` snapshot shapes, confirmed finite values throughout, confirmed positive `rho` and thermal `P`, confirmed strictly increasing times from `0.01` to `1.0`, and confirmed readable finite `parameters/gamma`, `parameters/M_s`, and `parameters/beta`.
- `Verified`: `FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS='' MAKEFLAGS=-e .venv/bin/python scripts/run_tests.py --structural` passed, including all `3` Fortran unit tests and all `9` structural pytest cases.

## Formal OT Convergence Run
- `Verified`: On 2026-06-21, the build prerequisite `make all FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS=''` succeeded again on this machine with `OMP_NUM_THREADS=1`.
- `Verified`: The direct formal convergence command `FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS='' MAKEFLAGS=-e OMP_NUM_THREADS=1 .venv/bin/python -m pytest -vv -s --basetemp=outputs/ot_validation_demo/pytest_convergence tests/validation/test_validation.py::TestOTConvergence::test_convergence` passed as `1 passed in 90.81s (0:01:30)` with `/usr/bin/time -p` wall time `91.08` seconds and exit status `0`.
- `Verified`: That formal pytest node generated `outputs/ot_validation_demo/pytest_convergence/test_convergence0/ot_conv_N64.h5` (`19912832` bytes), `ot_conv_N128.h5` (`78895232` bytes), and `ot_conv_N256.h5` (`314824832` bytes); the validation helpers selected the exact `t = 0.500000` snapshot from all three files.
- `Verified`: Using the exact helper definitions from `tests/validation/test_validation.py`, self-convergence against block-averaged `N=256` passed for both fields: `rho` L2(`64`) = `2.260501564149e-02`, L2(`128`) = `9.201854258834e-03`, rate = `1.296646`; `P` L2(`64`) = `2.445116501408e-02`, L2(`128`) = `1.095893740521e-02`, rate = `1.157795`.
- `Verified`: Convergence toward the committed Athena++ reference also decreased monotonically for both fields: `rho` L2(`64`,`128`,`256`) = `2.776619697768e-02`, `1.504072389378e-02`, `7.768377732087e-03`; `P` L2(`64`,`128`,`256`) = `3.187933178118e-02`, `1.837066432155e-02`, `9.775244813583e-03`.
- `Verified`: `shasum -a 256 tests/validation/ot_reference.h5` returned `45e66217f6a81bae0831f8201b0cf6b10cdd75df3b5ecfd24c1e7899b5e92b5d`, matching `REFERENCE_SHA256` in `tests/validation/test_validation.py`.

## Commands Verified On This Machine
- `Verified`: Git safety checks passed before work, the task branch `codex/fix/macos-smoke-run` descends from `codex/dev`, and no pre-existing tracked worktree changes were overwritten.
- `Verified`: The current working native compiler/linker pair is Homebrew `gfortran 14.2.0_1`, and the current working HDF5 Fortran wrapper is Homebrew `h5fc` from `hdf5 1.14.5`.
- `Verified`: A plain temporary Fortran hello-world executable and a temporary `use hdf5` executable both compile, link, run, and write output successfully on this machine.
- `Verified`: The Python test environment now works from `/Users/franciscoholguin/Documents/Research/AIMHD/CHIMERA/.venv`.
- `Verified`: CHIMERA now builds successfully on this machine with command-line overrides and no tracked Makefile changes: `make tests FC=h5fc ... HDF5_LIBS=''` and `make all FC=h5fc ... HDF5_LIBS=''`.
- `Verified`: All three Fortran unit tests pass, the first `N=32` Orszag-Tang smoke run completes successfully, its HDF5 output passes structural and basic numerical checks, and `scripts/run_tests.py --structural` passes when invoked with the same build overrides via `MAKEFLAGS=-e`.
- `Verified`: The formal validation node `tests/validation/test_validation.py::TestOTConvergence::test_convergence` now passes directly on this machine with `FC=h5fc`, `MAKEFLAGS=-e`, and `OMP_NUM_THREADS=1`, including both the self-convergence `rate > 1.0` checks and the monotonic convergence-toward-Athena++ checks.

## Commands Not Yet Verified Here
- `Unknown`: `python scripts/run_mhd.py` was not executed because it deletes existing `outputs/*.h5` when `run_new_sim = True`, which makes it a poor first controlled smoke helper.
- `Unknown`: `python scripts/run_mhd_MC.py` was not executed because it is a long-running batch helper (`N_RUNS = 1000`) and is outside smoke-test scope.
- `Unknown`: `python3 scripts/run_tests.py --physics`, `--stress`, `--validation`, and `--all` were not run end-to-end in these tasks; only the single formal validation node `tests/validation/test_validation.py::TestOTConvergence::test_convergence` was run directly.

## Passive Tracer Validation On 2026-06-21
- `Verified`: On branch `codex/feature/passive-cme-tracer`, `h5fc -show` resolved to Homebrew `gfortran` plus `/opt/homebrew/include` and `/opt/homebrew/lib` HDF5 paths, and `.venv/bin/python -c "import pytest, numpy, h5py, matplotlib; print('environment OK')"` succeeded.
- `Verified`: `make tests FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS=''` and `make all FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS=''` both succeeded after the passive-tracer budget and HDF5 updates.
- `Verified`: The direct Fortran unit-test executables `tests/fortran/test_change_states`, `test_field_ops`, `test_bcs`, and `test_tracer` all passed; `test_tracer` now covers tracer flux consistency for `C0 in {0, 0.25, 1}`, multi-resolution periodic transport (`N=32,64,128`), open-boundary budget closure, clipping thresholds, and exact MHD passivity.
- `Verified`: `FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS='' MAKEFLAGS=-e .venv/bin/python scripts/run_tests.py --structural` passed with `14` structural pytest cases, including the tracer budget schema and analysis-timing utility checks.
- `Verified`: `FC=h5fc FFLAGS='-O3 -Wall -ffree-line-length-none -march=native -funroll-loops -fopenmp' HDF5_LIBS='' MAKEFLAGS=-e .venv/bin/python scripts/run_tests.py --physics` passed with `16` physics pytest cases, including the expanded wind-tunnel tracer budget regression.
- `Verified`: The exact wind-tunnel tracer node `.venv/bin/python -m pytest -vv -s tests/physics/test_wind_tunnel.py::test_wind_tunnel_problem_runs_and_cloud_moves_left` passed.
- `Verified`: The fixed-time wind-tunnel sweep `N=64/128/256` completed with `/usr/bin/time -p` wall times `1.37 s`, `12.52 s`, and `109.62 s`; artifacts were written under `outputs/passive_tracer_validation/resolution/`.
- `Verified`: The generated fixed-time summary reports budget-closure errors of order `1e-14` or smaller at all sampled times, mass fractions `0.97754/0.97374/0.97164` at `t=0.50`, and late-time remnant fractions `0.06338/0.03928/0.02616` at `t=1.00` for `N=64/128/256`.

## Practical Implications
- `Verified`: The first reproducible, end-to-end CHIMERA smoke run has now been established on this Apple Silicon macOS machine.
- `Verified`: The original `ld: library 'System' not found` failure came from an outdated Homebrew GCC whose built-in sysroot pointed at a removed `MacOSX12.sdk`.
- `Verified`: The remaining repo portability issue is build configuration rather than numerical behavior: the checked-in `Makefile` still encodes Linux-oriented include/library paths, so macOS builds currently rely on `h5fc` plus command-line or `MAKEFLAGS=-e` overrides.
- `Verified`: The HDF5 writer path, direct solver smoke run, and structural suite all work once the compiler, HDF5 package, and local Python environment are repaired.
