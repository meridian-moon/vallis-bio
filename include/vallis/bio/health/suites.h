#ifndef VALLIS_BIO_HEALTH_SUITES_H
#define VALLIS_BIO_HEALTH_SUITES_H

#include "vallis/chem/health/result.h"
#include "vallis/chem/health/suite.h"

#include <memory>

namespace vallis::bio::health {

/// \brief The protein geometry suite: bond lengths, bond angles, clashes,
/// valence, and Ramachandran, each with default options.
std::shared_ptr<vallis::chem::health::Suite> protein_geometry_suite();

/// \brief The protein health suite: the protein geometry suite, then missing
/// atoms, atom integrity, chain breaks, peptide omega, CA chirality, C-beta
/// deviation, buried unsatisfied hydrogen bonds, metal coordination, and metal
/// ligand residues.
///
/// \p completeness_severity is the finding severity of the missing-atom and
/// chain-break checks: WARNING to screen a structure before use, INFO to list
/// gaps in a model without changing its status. Every other child uses its
/// default options; build a vallis::chem::health::Suite by hand for
/// other settings.
///
/// The nested valence check needs implicit hydrogen counts. Structures read
/// from files have them; after deleting atoms in memory, call
/// OEChem::OEAssignMDLHydrogens before running the suite, or the atom where a
/// truncated side chain now ends is reported with an invalid valence.
/// OEChem::OEAssignImplicitHydrogens does not fix this: it gives that atom
/// too many hydrogens.
std::shared_ptr<vallis::chem::health::Suite> protein_health_suite(
    vallis::chem::health::Severity completeness_severity = vallis::chem::health::Severity::WARNING);

} // namespace vallis::bio::health

#endif // VALLIS_BIO_HEALTH_SUITES_H
