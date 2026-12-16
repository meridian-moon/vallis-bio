# Rotamer outliers wait for a later round

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 9)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**Rotamer outliers wait for a later round.** OEBio provides a discrete
rotamer library but no distribution to score a side chain against, and a
MolProbity-grade check needs the Top8000 distributions, whose license and
generation need their own decision. Rejected: a heuristic distance to the
nearest OEBio rotamer (it would disagree with MolProbity without a
published basis).

## What implementation changed

From 2026-11-19-protein-health.md: No change.

From 2026-11-20-atom-integrity.md: No change.
