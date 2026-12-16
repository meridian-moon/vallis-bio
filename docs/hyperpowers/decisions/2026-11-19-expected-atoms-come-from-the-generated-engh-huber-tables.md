# Expected atoms come from the generated Engh & Huber tables

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 4)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**Expected atoms come from the generated Engh & Huber tables.** A
residue's expected heavy atoms are the atom names in its residue bond
rows, without OXT; the HIS variants share one list. Rejected: OEBio's
residue database (a second source of atom names that could disagree with
the tables the geometry checks use); hand-written lists (the first round
chose generated tables over transcription).

## What implementation changed

From 2026-11-19-protein-health.md: No change.

From 2026-11-20-atom-integrity.md: No change.
