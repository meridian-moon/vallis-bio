# One assessment, `buried_unsatisfied_hbonds`, in `protein_health`

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 1)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**One assessment, `buried_unsatisfied_hbonds`, in `protein_health`.**
`BuriedUnsatisfiedHBondAssessment` is a separate `Assessment` subclass, as
the existing record "One assessment per check" requires, appended to the
children of `make_protein_health_suite()` after `cbeta_deviation`.
Rejected: adding it to `protein_geometry` (that suite holds the first
round's geometry checks, and its results would change meaning); a suite of
its own (one check does not need a group); folding it into `clashes`
(contacts and missing contacts are different findings with different
options).

## What implementation changed

No change.
