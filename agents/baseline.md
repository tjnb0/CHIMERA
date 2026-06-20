# Baseline

This page separates commands that are documented by the repository from commands that were actually checked in this workspace on 2026-06-20.

## Repository-Documented Commands
- `Verified`: `README.md` documents `make`, `make tests`, and `python scripts/run_tests.py` as primary build/test entrypoints.
- `Verified`: `README.md` documents direct binary usage as `./chimera <problem_type> <N> <seed> [output_path] [h5_filename] [target_M_s target_beta]`.
- `Verified`: `README.md` documents `python scripts/run_mhd.py` and `python scripts/run_mhd_MC.py` as helper entrypoints.
- `Verified`: `scripts/run_tests.py --help` confirms the documented flags `--structural`, `--physics`, `--stress`, `--validation`, and `--all`.

## Commands Verified On This Machine
- `Verified`: `git status --short --branch` reported a clean working tree on `codex/dev`.
- `Verified`: `git branch --show-current` returned `codex/dev`.
- `Verified`: `git merge-base --is-ancestor codex/dev HEAD` exited successfully, so `HEAD` descends from `codex/dev`.
- `Verified`: `make -n all` printed the expected compile and link recipe without executing it.
- `Verified`: `make -n tests` printed the expected Fortran test-build recipe without executing it.
- `Verified`: `python3 scripts/run_tests.py --help` completed successfully.
- `Verified`: `gfortran --version` reported GNU Fortran 13.1.0.
- `Verified`: `python3 -m pytest --version` failed with `No module named pytest`.

## Commands Not Yet Verified Here
- `Unknown`: `make` has not been executed for real in this task.
- `Unknown`: `make tests` has not been executed for real in this task.
- `Unknown`: No pytest suite has been run in this task.
- `Unknown`: No CHIMERA simulation has been run in this task.
- `Unknown`: The local HDF5 Fortran toolchain compatibility with the current `Makefile` has not been confirmed.

## Practical Implications
- `Verified`: Future agents should not claim the build or tests pass on this machine unless they actually run them.
- `Verified`: Future agents should expect pytest setup work before Python-based test execution, because `pytest` is currently unavailable from `python3 -m pytest`.
- `Inferred`: Build verification on this machine may also require checking whether the Linux-style HDF5 paths in the `Makefile` match the local installation.
