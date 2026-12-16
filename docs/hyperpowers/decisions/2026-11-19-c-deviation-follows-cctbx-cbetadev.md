# Cβ deviation follows cctbx cbetadev

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 7)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**Cβ deviation follows cctbx cbetadev.** The ideal Cβ is the average of
the two `construct_fourth` constructions in cctbx
`mmtbx/validation/cbetadev.py` at commit
2855008840fbd4dffc0e3a583132aa1f5873598a, with its constants per residue
class, and a deviation of 0.25 Å or more is an outlier. Each construction
places an atom by bond length, bond angle and dihedral from three
reference atoms (stated exactly under `cbeta_deviation` below); that
reading reproduces MolProbity's crambin deviations to 0.00086 Å and its
dihedrals to 0.005°. The method is reimplemented from the algorithm and
constants, not copied. Rejected:
building the ideal Cβ from Engh & Huber angles (the numbers would differ
from MolProbity's, which users compare against).

## What implementation changed

From 2026-11-19-protein-health.md: `CbetaDeviationAssessment` and `geometry::ideal_cbeta` follow the decision. Two guards were added for degenerate input. A residue whose deviation is not finite (non-finite coordinates, or coincident or collinear N, CA and C) is skipped and not counted in `n_assessed`. When the N-CA-ideal-CB dihedral is undefined, as when CB lies on the line through CA and the ideal point, the finding is kept and the `dihedral` detail is omitted. The new helper `geometry::torsion_defined` in `src/geometry/measure` tests for that case. The spec's `details` bullet does not describe the omission.

From 2026-11-20-atom-integrity.md: No change to the cctbx construction, the 0.25 Å cutoff, or the existing skip of a residue whose deviation is not finite. `cbeta_deviation` now counts the residues that had the atoms, so its NOT_APPLICABLE message says when none had a finite deviation, rather than that the atoms were missing.
