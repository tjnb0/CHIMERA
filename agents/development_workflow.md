# Development Workflow

## Branch Policy
- `Verified`: `codex/dev` is the base and integration branch for Codex-assisted work in this repository.
- `Verified`: `main` is the upstream project branch and is not the active Codex development base.
- `Verified`: Synchronization between `codex/dev` and `main` is a separate, explicitly authorized future task.
- `Verified`: Integration into `codex/dev` is a separate review step, not something to assume during task work.

## Intended Branch Shape

```text
main
  \
   codex/dev
      ├── codex/feature/<project>/<study>/<description>
      ├── codex/fix/<project>/<study>/<description>
      ├── codex/docs/<project>/<study>/<description>
      └── codex/experiment/<project>/<study>/<description>
```

Include the project and study in new task branch names. For example, a feature
for the continuous tunnel in SNOW–CHIMERA Paper 1 would use
`codex/feature/snow-chimera/paper1/continuous-tunnel`. Use `continuum` only
for the separate Continuum project. Existing branches keep their names.

- `Verified`: All new task branches should start from `codex/dev`.
- `Verified`: Agents must not synchronize `main` and `codex/dev` without explicit authorization.
- `Inferred`: The diagram describes workflow intent, not a guarantee about permanent ancestry after future upstream synchronization.

## Required Verification Commands
Run these before editing and again before handoff:

```bash
git status --short --branch
git branch --show-current
git merge-base --is-ancestor codex/dev HEAD
```

- `Verified`: A successful exit from `git merge-base --is-ancestor codex/dev HEAD` means the current `HEAD` descends from `codex/dev`.
- `Verified`: If the working tree is dirty before you start, report those changes and avoid overwriting them.

## Authorization Rules
- `Verified`: Branch creation, branch switching, commits, merges, rebases, pushes, pulls, and fetches require explicit authorization in this repo.
- `Verified`: Do not merge `codex/dev` into `main`.
- `Verified`: Do not merge or rebase `main` into `codex/dev` during ordinary task work.

## Practical Working Pattern
- `Verified`: Start by reading [../AGENTS.md](../AGENTS.md) and [README.md](README.md), then the task-specific docs.
- `Verified`: Keep patches minimal and reviewable.
- `Verified`: For bug work, establish a baseline or targeted reproduction before attempting a fix.
- `Verified`: After a source change, run the relevant tests and report what was and was not checked.
