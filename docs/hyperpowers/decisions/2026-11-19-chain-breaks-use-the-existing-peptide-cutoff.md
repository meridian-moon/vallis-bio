# Chain breaks use the existing peptide cutoff

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 5)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**Chain breaks use the existing peptide cutoff.** Consecutive standard
residues of one chain form a break when C(i) and N(i+1) are both present
and at least `PEPTIDE_BOND_CUTOFF` (2.5 Å) apart, the cutoff
`peptide_successor` uses. A pair with C(i) or N(i+1) missing is not
judged; `missing_atoms` reports the atom. Rejected: a separate cutoff
(two meanings of "linked" in one library); reporting such pairs as breaks
(the same defect reported twice, and a guess about a gap nobody
measured).

## What implementation changed

From 2026-11-19-protein-health.md: The implementation added one case the decision does not mention. In `ChainBreakAssessment`, a pair whose C-N distance is not finite (from non-finite coordinates) is skipped like a pair with a missing atom, and is not counted as a break. Without that, `gap < PEPTIDE_BOND_CUTOFF` is false for NaN and the pair would have been reported as a break. The `chain_breaks` tests cover this case.

From 2026-11-20-atom-integrity.md: No change to the cutoff or to which pairs are judged; a pair with a missing C or N, or a non-finite C-N distance, was already skipped. `chain_breaks` now counts the pairs that had both atoms, so when every such pair is skipped its NOT_APPLICABLE message says that no pair had a finite C-N distance, rather than that the atoms were missing.
