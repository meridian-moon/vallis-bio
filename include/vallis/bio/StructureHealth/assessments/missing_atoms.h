#ifndef OEHEALTH_ASSESSMENTS_MISSING_ATOMS_H
#define OEHEALTH_ASSESSMENTS_MISSING_ATOMS_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Settings for MissingAtomAssessment.
struct MissingAtomOptions {
    /// Severity of each finding. WARNING suits screening a structure before
    /// use; INFO lists missing atoms without changing the status, for
    /// validating a model.
    Severity finding_severity = Severity::WARNING;
};

/// \brief Reports heavy atoms missing from standard amino-acid residues.
///
/// A residue's expected heavy atoms are the atom names of its Engh & Huber
/// (2001) bond targets, without OXT. Each residue with any of them absent
/// gives one finding, code "missing_atoms", naming the absent atoms; observed,
/// expected, and deviation hold the counts present, expected, and missing.
/// Hydrogens, atoms with atomic number 0, and unrecognized names are ignored.
class MissingAtomAssessment : public Assessment {
public:
    /// \throws std::invalid_argument if finding_severity is not INFO, WARNING, or ERROR.
    explicit MissingAtomAssessment(const MissingAtomOptions& options = MissingAtomOptions());

    const MissingAtomOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    MissingAtomOptions options_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_MISSING_ATOMS_H
