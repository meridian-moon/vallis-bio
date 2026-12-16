# Any atom in the file can be a partner; non-protein N and O act as donor and acceptor

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 4)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**Any atom in the file can be a partner; non-protein N and O act as donor
and acceptor.** Partners are other protein atoms, waters, ligand atoms, and
metals (for acceptors). Atoms of standard residues use the typing by name.
Waters, and N and O atoms in any other residue, may act as donor or
acceptor, so the check errs toward crediting a hydrogen bond. Rejected:
protein atoms only (a buried group held by a ligand or a structural water
would be flagged); protein and ligands without waters (structural waters
are part of the deposited model); chemistry-based typing of ligand atoms
(out of scope with ligand assessment).

## What implementation changed

No change.
