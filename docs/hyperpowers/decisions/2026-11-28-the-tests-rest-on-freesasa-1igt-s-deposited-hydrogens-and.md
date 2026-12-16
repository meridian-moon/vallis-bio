# The tests rest on FreeSASA, 1IGT's deposited hydrogens, and pinned counts

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 12)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**The tests rest on FreeSASA, 1IGT's deposited hydrogens, and pinned
counts.** FreeSASA 2.2.1 per-atom areas, made by a committed script, are a
reference for the SASA unit; 1IGT's deposited hydrogens test the
calculated positions; counts on
1crn, 1A6M and 1IGT are pinned after a sample of findings is checked by
hand. Rejected: comparing with HBPLUS output (HBPLUS is not available
here); a wall-clock speed test (timings fail at random on CI).

## What implementation changed

The FreeSASA reference (`tests/data/freesasa_protor_reference.csv` and `freesasa_protor_radii.csv`, made by `scripts/generate_freesasa_reference.py`), the 1IGT hydrogen-direction tests, and the pinned counts all shipped. Only crambin's test pins atom labels and distances after a hand check of its findings. The 1A6M and 1IGT assessment tests pin aggregate counts only, because pinning sampled findings for them was deferred to `BACKLOG.md`. `NeighborGrid` also gained a direct test after the final review.
