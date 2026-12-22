# Donor hydrogens come from the file, else are calculated as HBPLUS does

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 8)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**Donor hydrogens come from the file, else are calculated as HBPLUS does.**
For each donor: explicit hydrogens when it has them; otherwise calculated
positions at 1.0 Å, following McDonald & Thornton's Methods: in the plane
of the donor's neighbors for fixed donors, with the backbone N-H 4° closer
to CA than to C (after Pauling et al., 1951, as the paper does); for Tyr OH,
the nearer to the acceptor of the two positions in the ring plane at 110°;
at the point of the 110° cone closest to the acceptor for Ser OG and Thr
OG1; and on the donor-acceptor line for waters and non-protein donors. Lys
NZ and an N-terminal NH3+ also take the closest point on the 110° cone.
That departs from HBPLUS, which fixes three staggered hydrogens against an
"arbitrarily chosen" atom: the choice cannot be reproduced, and a group that
rotates freely gets its best case, as Ser and Thr do. HBPLUS puts NH3+
hydrogens at 1.01 Å; the 0.01 Å difference is below coordinate error.
The molecule is never changed. Rejected: requiring explicit hydrogens (most
PDB entries would be not applicable, and adding hydrogens is out of
vallis::bio::health's scope); heavy atoms only (it throws away the hydrogen positions
the user said to use when present); optimizing rotatable hydrogens and
side-chain flips before judging, as Reduce does (it rebuilds half of Reduce
and conflicts with the record "Clashes are assessed on the atoms as
given"); three staggered NH3+ hydrogens as HBPLUS places them (the
reference atom is arbitrary).

## What implementation changed

No change.
