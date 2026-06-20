# Decisions Log

Use this directory for short, durable decision records when a change affects workflow, testing expectations, scientific behavior, or repository policy.

## Suggested Format
- File name: `YYYY-MM-DD-short-topic.md`
- Include:
  - decision summary
  - status (`Proposed`, `Accepted`, `Superseded`)
  - context
  - options considered
  - consequences
  - links to relevant code, tests, and task notes

## Scope Guidance
- `Verified`: Workflow and branch-policy decisions belong here when they go beyond the root guidance in [../../AGENTS.md](../../AGENTS.md).
- `Verified`: Scientific or output-semantics decisions should also be reflected in [../scientific_contract.md](../scientific_contract.md) once accepted.
- `Inferred`: Small local refactors usually do not need a decision record unless they change expectations for future contributors.
