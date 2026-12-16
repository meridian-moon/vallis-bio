# Assessed atoms are the polar atoms of the 20 standard residues, typed by name

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 2)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**Assessed atoms are the polar atoms of the 20 standard residues, typed by
name.** Backbone N (not proline), O and OXT, and the side-chain atoms listed
under Design. Sulfur is not assessed: its hydrogen bonds are weak, and Cys
SG is usually in a disulfide or bound to a metal. Rejected: also assessing
ligand N and O atoms (it needs typing from arbitrary chemistry, and it is a
separate question about binding poses that can be a separate assessment
later); including Cys SG and Met SD (findings for disulfide and metal
sulfur would be noise).

## What implementation changed

No change.
