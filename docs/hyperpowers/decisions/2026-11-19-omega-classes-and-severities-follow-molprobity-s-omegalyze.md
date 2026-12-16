# Omega classes and severities follow MolProbity's omegalyze

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 6)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**Omega classes and severities follow MolProbity's omegalyze.** Omega is
CA(i)–C(i)–N(j)–CA(j) for a residue i and its peptide successor j; cis is
-30° < ω < 30°, trans is |ω| > 150°, and anything else is twisted, as in
cctbx `mmtbx/validation/omegalyze.py` at commit
2855008840fbd4dffc0e3a583132aa1f5873598a. A cis peptide whose residue j is
PRO gives an INFO finding, any other cis peptide a WARNING, and a twisted
peptide an ERROR. Rejected: a WARNING for cis-proline (it is normal);
WARNING for twisted peptides (30° or more from planar is almost always a
modeling error, and the existing checks reserve ERROR for gross errors).

## What implementation changed

From 2026-11-19-protein-health.md: No change.

From 2026-11-20-atom-integrity.md: No change to the omega classes or severities, or to the existing skip of a peptide whose omega torsion is undefined. `peptide_omega` now counts the linked pairs that had both CA atoms, so its NOT_APPLICABLE message says when no pair had a defined omega torsion, rather than that the CA atoms were missing.
