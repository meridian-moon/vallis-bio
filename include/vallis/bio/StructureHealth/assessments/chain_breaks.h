#ifndef VALLIS_STRUCTUREHEALTH_ASSESSMENTS_CHAIN_BREAKS_H
#define VALLIS_STRUCTUREHEALTH_ASSESSMENTS_CHAIN_BREAKS_H

#include "vallis/chem/MolHealth/assessment.h"

namespace Vallis::StructureHealth {

/// \brief Settings for ChainBreakAssessment.
struct ChainBreakOptions {
    /// Severity of each finding. WARNING suits screening a structure before
    /// use; INFO lists breaks without changing the status, for validating a
    /// model.
    Vallis::MolHealth::Severity finding_severity = Vallis::MolHealth::Severity::WARNING;
};

/// \brief Reports consecutive standard residues of a chain that are not linked.
///
/// Each pair of consecutive residue-table entries that are standard amino
/// acids with the same chain id, and whose C(i) and N(i+1) atoms are both
/// present, is checked. The pair is a break, code "chain_break", when the C-N
/// distance is at least 2.5 angstroms, the cutoff the geometry checks use to
/// decide that two residues are linked. Pairs with C(i) or N(i+1) missing are
/// not judged; MissingAtomAssessment reports the atom. A pair whose C-N
/// distance is not finite (non-finite coordinates) is skipped and not counted.
/// A numbering gap alone is not a break.
class ChainBreakAssessment : public Vallis::MolHealth::Assessment {
public:
    /// \throws std::invalid_argument if finding_severity is not INFO, WARNING, or ERROR.
    explicit ChainBreakAssessment(const ChainBreakOptions& options = ChainBreakOptions());

    const ChainBreakOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    Vallis::MolHealth::AssessmentResult Assess(
        const Vallis::MolHealth::StructureContext& ctx) const override;

private:
    ChainBreakOptions options_;
};

} // namespace Vallis::StructureHealth

#endif // VALLIS_STRUCTUREHEALTH_ASSESSMENTS_CHAIN_BREAKS_H
