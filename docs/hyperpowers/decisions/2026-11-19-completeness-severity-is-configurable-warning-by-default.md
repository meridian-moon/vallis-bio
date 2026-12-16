# Completeness severity is configurable, WARNING by default

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 3)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish; plan docs/hyperpowers/plans/2026-11-20-atom-integrity.md removed at finish

## Decision

**Completeness severity is configurable, WARNING by default.**
`MissingAtomOptions` and `ChainBreakOptions` carry a `finding_severity`,
WARNING by default. A caller validating a model sets it to INFO, which
lists the findings without changing the status;
`make_protein_health_suite(Severity completeness_severity)` passes one
value to both checks. Rejected: WARNING always
(a validation user could not pass a correct but incomplete model);
INFO always (a screening user would miss structures that need repair).

## What implementation changed

From 2026-11-19-protein-health.md: No change.

From 2026-11-20-atom-integrity.md: No change. `atom_integrity` does not take `completeness_severity` because it always reports ERROR. `make_protein_health_suite` still passes one value to `missing_atoms` and `chain_breaks` only.
