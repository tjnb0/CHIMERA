# CHIMERA Agent Guide

Read [agents/README.md](agents/README.md) first, then read the documents that match your task before changing code.
Do not rely on README prose alone when source or tests can verify behavior.

## Repository Layout
- `src/`: Fortran solver modules and `main.f90`.
- `tests/`: Fortran unit tests plus Python structural, physics, stress, and validation suites.
- `scripts/`: Python helpers for single runs, Monte Carlo runs, and unified test execution.
- `README.md`: project overview and user-facing usage notes; verify claims against code/tests when accuracy matters.
- `Makefile`: canonical build and Fortran-unit-test entrypoints.
- `tests/validation/ot_reference.h5`: committed scientific reference artifact; do not modify it without explicit authorization.

## Canonical Entry Points
- Build main executable: `make`
- Build Fortran unit tests: `make tests`
- Unified test runner: `python3 scripts/run_tests.py`
- Suite selection: `python3 scripts/run_tests.py --structural|--physics|--stress|--validation|--all`

## Git Policy
- `main` is the upstream project branch.
- `codex/dev` is the Codex integration branch.
- All task branches must start from `codex/dev`, not from `main`.
- Do not synchronize `main` and `codex/dev` without explicit authorization.
- Do not merge `codex/dev` into `main`.
- Do not create or switch branches, commit, merge, rebase, cherry-pick, pull, fetch, or push unless explicitly authorized.

## Required Git Checks
Run before work and again before handing off:
- `git status --short --branch`
- `git branch --show-current`

Verify the task branch descends from `codex/dev` before changing code:
- `git merge-base --is-ancestor codex/dev HEAD`

If there are pre-existing uncommitted changes, report them and do not overwrite them.

## Change Discipline
- Keep patches minimal and easy to review.
- Before fixing a bug, establish a baseline or targeted reproduction.
- After every source change, run the relevant tests.
- For bug fixes, add or extend regression coverage whenever feasible.
- Do not weaken tests, tolerances, assertions, physical checks, or validation criteria just to make tests pass.
- Do not modify `tests/validation/ot_reference.h5` or relax validation-reference expectations unless the user explicitly authorizes it.
- Add or strengthen tests when they are needed for coverage, regression protection, or clearer scientific checks.

## Scientific Guardrails
Ask for explicit approval before changing any of the following:
- governing equations
- numerical schemes or stage formulas
- normalization or unit meaning
- boundary-condition meaning
- conserved-variable definitions
- default solver or limiter choices
- output semantics, field meaning, or reference-data expectations

## Reporting Requirements
Report:
- commands run
- tests passed
- tests failed
- tests not run
- remaining uncertainty or open questions

Use the deeper docs in `agents/` for task-specific guidance:
- [agents/codebase_overview.md](agents/codebase_overview.md)
- [agents/build_and_test.md](agents/build_and_test.md)
- [agents/scientific_contract.md](agents/scientific_contract.md)
- [agents/development_workflow.md](agents/development_workflow.md)
- [agents/open_questions.md](agents/open_questions.md)
