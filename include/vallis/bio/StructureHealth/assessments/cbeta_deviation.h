#ifndef VALLIS_STRUCTUREHEALTH_ASSESSMENTS_CBETA_DEVIATION_H
#define VALLIS_STRUCTUREHEALTH_ASSESSMENTS_CBETA_DEVIATION_H

#include "vallis/chem/MolHealth/assessment.h"

namespace Vallis::StructureHealth {

/// \brief Settings for CbetaDeviationAssessment, in angstroms.
struct CbetaDeviationOptions {
    double warning_deviation = 0.25; ///< MolProbity's C-beta outlier cutoff.
};

/// \brief Reports CB atoms far from the position their backbone implies.
///
/// For each standard residue other than GLY with N, CA, C, and CB present,
/// the ideal C-beta is built from N, CA, and C as MolProbity's cbetadev builds
/// it, and the deviation is the distance from CB to that point. A residue whose
/// deviation is not finite (non-finite coordinates, or coincident or collinear
/// N, CA, and C) is skipped and not counted. A deviation of at least
/// warning_deviation is a WARNING finding, code "cbeta_deviation", with the
/// N-CA-ideal-CB dihedral in its details when that dihedral is defined (CB not
/// on the line through CA and the ideal point). A residue with an inverted CA also
/// deviates strongly; CaChiralityAssessment names that cause.
class CbetaDeviationAssessment : public Vallis::MolHealth::Assessment {
public:
    /// \throws std::invalid_argument if warning_deviation is NaN, infinite,
    ///         zero, or negative.
    explicit CbetaDeviationAssessment(
        const CbetaDeviationOptions& options = CbetaDeviationOptions());

    const CbetaDeviationOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    Vallis::MolHealth::AssessmentResult Assess(
        const Vallis::MolHealth::StructureContext& ctx) const override;

private:
    CbetaDeviationOptions options_;
};

} // namespace Vallis::StructureHealth

#endif // VALLIS_STRUCTUREHEALTH_ASSESSMENTS_CBETA_DEVIATION_H
