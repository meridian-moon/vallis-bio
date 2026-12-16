# MolProbity output is the test reference for Cβ deviation and omega

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 10)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**MolProbity output is the test reference for Cβ deviation and omega.**
The output of CCP4 9's `molprobity.cbetadev` for crambin is a test
fixture, and the `molprobity.omegalyze` counts for crambin are test
expectations. Rejected: self-consistency tests alone (they would not
catch a mistake in the port of `construct_fourth`).

## What implementation changed

From 2026-11-19-protein-health.md: No change.

From 2026-11-20-atom-integrity.md: No change. The MolProbity-based fixtures and expectations for Cβ deviation and omega are untouched and still pass.
