# Standard residues use ProtOr radii; other atoms use Bondi radii

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 6)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**Standard residues use ProtOr radii; other atoms use Bondi radii.**
ProtOr (Tsai et al., 1999) assigns united-atom radii that include the
attached hydrogens, which suits a calculation that leaves hydrogens out,
and it is FreeSASA's default, which makes FreeSASA a direct reference. Atoms
of other residues, ligands and metals, and an atom of a standard residue
whose name is not in the ProtOr table, take `OEGetBondiVdWRadius`, as
`clashes` does. Rejected: Bondi radii everywhere (explicit-atom radii
without the hydrogens underestimate shielding); radii by element alone
(aromatic and carbonyl carbons would be as large as methyl carbons).

## What implementation changed

No change.
