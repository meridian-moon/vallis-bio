# Hydrogen bonds use the HBPLUS default criteria

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 7)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**Hydrogen bonds use the HBPLUS default criteria.** D...A at most 3.9 Å,
H...A at most 2.5 Å, and D-H...A, D-A-AA and H-A-AA each at least 90°,
where AA is each heavy atom bonded to the acceptor (McDonald & Thornton,
1994, Figure 1 and Methods; the HBPLUS manual). Figure 1 writes the
D...A limit as "< 3.9 Å"; here every limit is inclusive, as in the rest of
vallis::bio::health, a difference that only matters at exactly 3.9 Å. Rejected: a heavy-atom rule alone, D...A at most
3.5 Å (it ignores the hydrogen's direction where the file gives it); a
stricter 3.2 Å and 120° rule (stricter criteria report more unsatisfied
atoms with no published basis for the extra findings).

## What implementation changed

No change.
