# His roles come from explicit hydrogens, otherwise either; Asn and Gln are judged as deposited

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 9)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**His roles come from explicit hydrogens, otherwise either; Asn and Gln
are judged as deposited.** When a hydrogen is bonded to ND1 or NE2, a
ring N with a hydrogen is a donor and one without is an acceptor; when
neither ring N has a hydrogen (including a residue whose only hydrogens are
on carbon), either ring N may act as donor or acceptor, following the
record "Histidine protonation is inferred from explicit
hydrogens, and otherwise chosen by best fit". Rejected: testing Asn, Gln
and His flips as HBPLUS's flip analysis does (a flip changes the model, and
reporting suspect flips is a different finding that can be added later).

## What implementation changed

No change.
