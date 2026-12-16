#ifndef VALLIS_STRUCTUREHEALTH_ASSESSMENTS_PEPTIDE_OMEGA_H
#define VALLIS_STRUCTUREHEALTH_ASSESSMENTS_PEPTIDE_OMEGA_H

#include "vallis/chem/MolHealth/assessment.h"

namespace Vallis::StructureHealth {

/// \brief Classifies peptide omega torsions as trans, cis, or twisted.
///
/// Omega is CA(i)-C(i)-N(j)-CA(j) for a residue i and its peptide successor
/// j, measured when both CA atoms are present and the torsion is defined
/// (finite coordinates, no three consecutive atoms collinear); an undefined
/// omega is skipped and not counted. The classes follow MolProbity's omegalyze:
/// cis is -30 < omega < 30 degrees, trans is |omega| > 150, and anything else
/// is twisted. A cis peptide before a proline is an INFO finding
/// ("cis_proline"), any other cis peptide a WARNING ("cis_peptide"), and a
/// twisted peptide an ERROR ("twisted_peptide").
class PeptideOmegaAssessment : public Vallis::MolHealth::Assessment {
public:
    PeptideOmegaAssessment();

    std::string GetName() const override;
    std::string GetDescription() const override;
    Vallis::MolHealth::AssessmentResult Assess(
        const Vallis::MolHealth::StructureContext& ctx) const override;
};

} // namespace Vallis::StructureHealth

#endif // VALLIS_STRUCTUREHEALTH_ASSESSMENTS_PEPTIDE_OMEGA_H
