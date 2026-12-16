# Two tiers, after the paper's "highly unsatisfied" atoms: WARNING when no hydrogen bond passes even relaxed criteria, INFO when none passes the standard criteria but one passes the relaxed ones

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md (decision 11)
- Recorded: 2026-11-30; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md removed at finish

## Decision

**Two tiers, after the paper's "highly unsatisfied" atoms: WARNING when no
hydrogen bond passes even relaxed criteria, INFO when none passes the
standard criteria but one passes the relaxed ones.** The relaxed criteria
are H...A at most 3.0 Å and all three angles at least 60°, the limits
McDonald & Thornton use for their Table 4 list of highly unsatisfied atoms
(1.3% of buried NH and 1.8% of buried CO in well-refined structures,
against 9.5% and 5.1% under the standard criteria). D...A stays at 3.9 Å;
the paper does not say whether it relaxed D...A, so that is a choice. Both
severities are configurable, as the completeness checks' severity is, and
the INFO tier leaves the status at PASS; the highly unsatisfied severity
may not be set below the other. Rejected: WARNING for every atom
that fails the standard criteria (at the paper's rates nearly every
structure, including good high-resolution ones, would WARN); INFO for every
such atom (nothing would separate a near miss from an atom with no partner
at all); ERROR for buried charged groups (the finding names the residue,
so a caller can filter Asp, Glu, Lys, Arg and His).

## What implementation changed

No change.
