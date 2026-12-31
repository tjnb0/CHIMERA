# Agent Workspace

This directory is the durable onboarding workspace for CHIMERA contributors and agents.

## Claim Labels
- `Verified`: confirmed from repository files or commands run in this workspace.
- `Inferred`: reasoned from repository evidence but not directly proven.
- `Unknown`: not yet verified; treat as an open question.

## Always Read
- [../AGENTS.md](../AGENTS.md)
- [development_workflow.md](development_workflow.md)

## Which Docs To Read For Which Task
- For SNOW and CHIMERA CME investigations, use the sibling
  [research repository](../../CHIMERA-CME-Research/README.md) and its
  [investigation workflow](../../CHIMERA-CME-Research/research/integration/NEXT.md#running-an-investigation).
  Keep solver changes and regression tests here. Leave the ignored local
  study copies and historical outputs intact.
- Documentation tasks:
  Read [codebase_overview.md](codebase_overview.md), [build_and_test.md](build_and_test.md), and [open_questions.md](open_questions.md).
- Build or test tasks:
  Read [build_and_test.md](build_and_test.md), [baseline.md](baseline.md), and [scientific_contract.md](scientific_contract.md).
- Source-code tasks:
  Read [codebase_overview.md](codebase_overview.md), [scientific_contract.md](scientific_contract.md), and the relevant test files named in [build_and_test.md](build_and_test.md).
- Numerical or scientific-behavior tasks:
  Read [scientific_contract.md](scientific_contract.md), [baseline.md](baseline.md), and [open_questions.md](open_questions.md) before proposing changes.
- Passive-tracer or material-tracking tasks:
  Read [passive_cme_tracer.md](passive_cme_tracer.md), [wind_tunnel_problem.md](wind_tunnel_problem.md), [wind_tunnel_test_matrix.md](wind_tunnel_test_matrix.md), and [scientific_contract.md](scientific_contract.md) before changing source or analysis.
- Performance or experiment tasks:
  Read [codebase_overview.md](codebase_overview.md), [baseline.md](baseline.md), [development_workflow.md](development_workflow.md), and [cme_surrogate_dataset.md](cme_surrogate_dataset.md) when the task touches experiment manifests, probe datasets, or recovery tooling.

## Document Index
- [codebase_overview.md](codebase_overview.md): verified map of the repository and runtime entrypoints.
- [build_and_test.md](build_and_test.md): canonical build/test commands and suite behavior.
- [baseline.md](baseline.md): what is documented by the repo versus what was actually checked on this machine.
- [scientific_contract.md](scientific_contract.md): behaviors and artifacts that future work must preserve unless explicitly authorized.
- [wind_tunnel_problem.md](wind_tunnel_problem.md): nominal ram-pressure wind-tunnel setup, commands, diagnostics, and current limits.
- [wind_tunnel_test_matrix.md](wind_tunnel_test_matrix.md): permanent wind-tunnel regressions versus the slower scientific matrix and figure-generation surface.
- [passive_cme_tracer.md](passive_cme_tracer.md): passive cloud/CME tracer design, boundary semantics, HDF5 schema, and future-extension guidance.
- [cme_surrogate_dataset.md](cme_surrogate_dataset.md): CME-surrogate problem contract, Sobol design workflow, probe layout, run-index semantics, and dataset consolidation commands.
- [development_workflow.md](development_workflow.md): branch policy and task-branch verification workflow.
- [lessons_learned.md](lessons_learned.md): small set of reusable findings discovered while working in this repo.
- [open_questions.md](open_questions.md): unresolved matters that should not be guessed at.
- [priorities.md](priorities.md): suggested next documentation and repo-understanding priorities.
- [decisions/README.md](decisions/README.md): how to record durable decisions.
- [tasks/TEMPLATE.md](tasks/TEMPLATE.md): task brief template for future work.

## Current State
- `Verified`: On 2026-06-22, the workspace reflects the expanded square-domain wind-tunnel work on top of `codex/dev`, including named `problem_type=6` cases, domain metadata, and magnetic-matrix analysis tooling.
- `Verified`: On 2026-06-23, the workspace also includes the first-version CME-surrogate dataset framework: solver-native probe outputs, `cme_surrogate_v1` experiment manifests, CSV run-index tooling, recovery flows, and dataset consolidation scripts.
- `Verified`: The non-stress acceptance pass completed on this machine with the macOS/HDF5 override environment documented in [build_and_test.md](build_and_test.md).
- `Verified`: The stress suite remains intentionally separate from this task; see [build_and_test.md](build_and_test.md) for its scope and cost.
