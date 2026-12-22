# An atom is satisfied by one hydrogen bond in any role it has, or by a metal

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 3)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**An atom is satisfied by one hydrogen bond in any role it has, or by a
metal.** A donor-and-acceptor atom such as Ser OG is satisfied by donating
or accepting. An acceptor within `max_metal_distance` (2.8 Å) of a metal
is satisfied. Rejected: counting capacity, so that one partner cannot
satisfy several atoms or an atom needs as many bonds as it has hydrogens
and lone pairs (it needs a global matching, and it changes which atoms make
zero bonds only in rare cases; McDonald & Thornton also conclude that
failing to form a second hydrogen bond is not as costly as failing to form
a first); occupancy weighting
(vallis::bio::health has not used occupancy anywhere).

## What implementation changed

No change.
