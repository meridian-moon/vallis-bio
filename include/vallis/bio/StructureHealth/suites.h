#ifndef VALLIS_STRUCTUREHEALTH_SUITES_H
#define VALLIS_STRUCTUREHEALTH_SUITES_H

#include "vallis/chem/MolHealth/result.h"
#include "vallis/chem/MolHealth/suite.h"

#include <memory>

namespace Vallis::StructureHealth {

/// \brief The protein geometry suite: bond lengths, bond angles, clashes,
/// valence, and Ramachandran, each with default options.
std::shared_ptr<Vallis::MolHealth::AssessmentSuite> make_protein_geometry_suite();

/// \brief The protein health suite: the protein geometry suite, then missing
/// atoms, atom integrity, chain breaks, peptide omega, CA chirality, C-beta
/// deviation, buried unsatisfied hydrogen bonds, metal coordination, and metal
/// ligand residues.
///
/// \p completeness_severity is the finding severity of the missing-atom and
/// chain-break checks: WARNING to screen a structure before use, INFO to list
/// gaps in a model without changing its status. Every other child uses its
/// default options; build a Vallis::MolHealth::AssessmentSuite by hand for
/// other settings.
///
/// The nested valence check needs implicit hydrogen counts. Structures read
/// from files have them; after deleting atoms in memory, call
/// OEChem::OEAssignMDLHydrogens before running the suite, or the atom where a
/// truncated side chain now ends is reported with an invalid valence.
/// OEChem::OEAssignImplicitHydrogens does not fix this: it gives that atom
/// too many hydrogens.
std::shared_ptr<Vallis::MolHealth::AssessmentSuite> make_protein_health_suite(
    Vallis::MolHealth::Severity completeness_severity = Vallis::MolHealth::Severity::WARNING);

} // namespace Vallis::StructureHealth

#endif // VALLIS_STRUCTUREHEALTH_SUITES_H
