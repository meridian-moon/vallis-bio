#ifndef VALLIS_BIO_HEALTH_ASSESSMENTS_CA_CHIRALITY_H
#define VALLIS_BIO_HEALTH_ASSESSMENTS_CA_CHIRALITY_H

#include "vallis/chem/MolHealth/assessment.h"

namespace vallis::bio::health {

/// \brief Reports CA atoms of standard amino acids modeled in the D form.
///
/// For each standard residue other than GLY with N, CA, C, and CB present,
/// the chiral volume V = (N - CA) . [(C - CA) x (CB - CA)] is positive for
/// the L form. A residue whose volume is not finite (non-finite coordinates)
/// is skipped and not counted. A negative V is an ERROR finding, code
/// "ca_chirality_inverted".
class CaChiralityAssessment : public Vallis::MolHealth::Assessment {
public:
    CaChiralityAssessment();

    std::string GetName() const override;
    std::string GetDescription() const override;
    Vallis::MolHealth::AssessmentResult Assess(
        const Vallis::MolHealth::StructureContext& ctx) const override;
};

} // namespace vallis::bio::health

#endif // VALLIS_BIO_HEALTH_ASSESSMENTS_CA_CHIRALITY_H
