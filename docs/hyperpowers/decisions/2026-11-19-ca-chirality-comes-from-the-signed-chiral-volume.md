# CA chirality comes from the signed chiral volume

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 8)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**CA chirality comes from the signed chiral volume.** V = (N−CA)·[(C−CA)
× (CB−CA)] is positive for L residues (all 42 crambin residues with a CB
give 2.25 to 2.85 Å³), and V < 0 is an ERROR. Rejected: relying on the Cβ
deviation, which also flags an inverted CA but does not name the cause.

## What implementation changed

From 2026-11-19-protein-health.md: No change.

From 2026-11-20-atom-integrity.md: No change to the chiral volume rule or the existing skip of a residue whose volume is not finite. `ca_chirality` now counts the residues that had the atoms, so its NOT_APPLICABLE message says when none had a finite chiral volume, rather than that the atoms were missing.
