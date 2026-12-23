<!-- BEGIN KF AGENT POLICY: source=https://github.com/kfuku52/kf-agent-policy; version=15; sha256=5b1ab97e403fd5da6de89933816e78c124a0d6d6cfc52d395f8639cf4d33824d -->
# Common agent policy

Repository-specific instructions refine or override these defaults.

## Goal and deliverables

Identify the requested outcome, deliverables and observable acceptance criteria.
Use relevant examples and contracts to choose a check that could fail. For a review,
investigation or plan, deliver that analysis. For implementation, keep working
through verification within the authorized scope. Resolve routine choices
without asking for approval of intermediate steps.

## Execution and verification

- Choose the simplest approach that meets the criteria. For long work, check
  progress against them and resume unfinished items after interruptions.
- Exercise affected behavior in the actual target. Use the repository's checks
  for the change and phase. On failure, diagnose the cause, correct it within
  scope and rerun affected checks. Change approach if progress stalls. Never
  weaken checks or hide errors to get a pass.
- If a decision, permission or dependency blocks one part, finish independent
  work. Verify the outcome of an uncertain external write before retrying.
  Stop at verified completion, an explicit limit or a concrete blocker
  with no authorized way forward.
- Finish by checking each deliverable and reviewing the diff. Report results,
  evidence and any unmet criteria, including skipped checks and blockers.

## Document editing

In Word and similar editors, use the application's default user name for new
tracked changes and comments, with configured initials as-is where supported,
unless explicitly directed otherwise. Never guess missing values or use the
assistant's name as a fallback. Preserve attribution for the original creator
and existing reviewers. Verify attribution in the saved document.

## Repository constraints

- Inspect the worktree and preserve unrelated edits. Keep the task branch or
  use the default branch for new work unless directed otherwise.
- Preserve public APIs, formats and saved data unless a breaking change is
  authorized. Update affected consumers, tests and docs together.
- Validate at trust boundaries and after relevant mutation. Reuse internal
  guarantees. Add runtime checks for concrete failure modes or requirements.
  Keep one-off audits out of normal runs.
- Require demonstrated incompatibility for library pins or upper bounds.
  Keep reproducibility locks separate.

Use the matching skill in `.agents/skills/` for the work in scope.

| Work | Skill | Acceptance |
| --- | --- | --- |
| GitHub push or release | `prepare-github-push` | Version bumped for push, protections and scope preserved |
| Software performance | `benchmark-performance` | Comparable measurements and equivalent results |
| GitHub Actions | `optimize-github-actions` | Required coverage retained, no untrusted PR code on self-hosted runners |
<!-- END KF AGENT POLICY -->

# Working on rkftools

- Use [development](docs/development.md) for setup, test selection and delivery,
  and [README](README.md) for public usage. Consult
  [usage contracts](docs/usage.md#transformation-contracts) before changing
  scientific behavior or output structure. See [test audit](docs/test-audit.md)
  before removing or consolidating regression cases.
- This is an R package, not a standalone CLI. Start shared tree changes at
  `R/tree-index.R`, conversions at `R/tree-table.R`, and model adapters at
  `R/model-tables.R`. Use the development guide's test-selection table for
  related modules. Public exports are in `NAMESPACE`; help originates in R
  roxygen comments.
- Run commands from the repository root with R and Rscript on PATH:
  `make setup-minimal`, `make test`, `make check`. Focus an iteration with
  `make test TEST_FILTER='table-roundtrip|branch-tables'`. Before delivery use
  the guide's checks, including `make release-check` for a push. There is no
  separate configured lint or static type checker; `R CMD check` is the
  existing code/help/example check. Do not claim it proves static type safety.
- Use [verify-rkftools-change](.agents/skills/verify-rkftools-change/SKILL.md)
  to choose and report checks after changes. Setup may download packages;
  benchmark runs and fitted-fixture regeneration are deliberate workflows,
  not prerequisites for every edit.
- Preserve numerical-label/edge-row correspondence, zero/missing branch
  lengths, trait names and missing cells, species parsing, and MAD mode/list
  contracts. Do not change seeds, fitting models, thresholds, tolerances, or
  legacy arguments merely to make verification pass. See usage/help and the
  affected regression for the precise contract.
- Keep `.local/`, `rkftools.Rcheck/`, package tarballs, `benchmark/`, IDE
  checkpoints, and personal R settings out of commits. Do not hand-edit
  generated `man/*.Rd` or `NAMESPACE`: use `make document` when needed.
  Regenerate figures or `tests/testthat/fixtures/phyloem-fit.rds` only for an
  intentional corresponding change, then review them.
