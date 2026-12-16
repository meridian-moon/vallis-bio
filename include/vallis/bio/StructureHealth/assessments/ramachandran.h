#ifndef VALLIS_STRUCTUREHEALTH_ASSESSMENTS_RAMACHANDRAN_H
#define VALLIS_STRUCTUREHEALTH_ASSESSMENTS_RAMACHANDRAN_H

#include "vallis/chem/MolHealth/assessment.h"

namespace Vallis::StructureHealth {

/// \brief Classifies standard amino-acid backbone torsions with OEBio's
/// Ramachandran analysis.
///
/// Residues without a CA atom, residues whose phi or psi is undefined
/// (coincident or collinear backbone atoms, which OEBio reads as an arbitrary
/// angle, or a non-finite coordinate, for which it reports NaN), and residues
/// OEBio cannot classify (termini and chain breaks) are not assessed. Each
/// Outlier is a WARNING finding, code "ramachandran_outlier".
class RamachandranAssessment : public Vallis::MolHealth::Assessment {
public:
    RamachandranAssessment();

    std::string GetName() const override;
    std::string GetDescription() const override;
    Vallis::MolHealth::AssessmentResult Assess(
        const Vallis::MolHealth::StructureContext& ctx) const override;
};

} // namespace Vallis::StructureHealth

#endif // VALLIS_STRUCTUREHEALTH_ASSESSMENTS_RAMACHANDRAN_H
