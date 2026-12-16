#ifndef VALLIS_STRUCTUREHEALTH_ASSESSMENTS_BURIED_UNSATISFIED_HBONDS_H
#define VALLIS_STRUCTUREHEALTH_ASSESSMENTS_BURIED_UNSATISFIED_HBONDS_H

#include "vallis/chem/MolHealth/assessment.h"
#include "vallis/chem/MolHealth/result.h"

namespace Vallis::StructureHealth {

/// \brief Settings for BuriedUnsatisfiedHBondAssessment. Distances in
///        angstroms, areas in square angstroms, angles in degrees.
struct BuriedUnsatisfiedHBondOptions {
    double max_buried_sasa = 1.0; ///< An atom at or below this area is buried.
    double probe_radius = 1.4;
    double max_donor_acceptor_distance = 3.9;    ///< HBPLUS D...A limit, both criteria sets.
    double max_hydrogen_acceptor_distance = 2.5; ///< HBPLUS H...A limit.
    double min_hbond_angle = 90.0;               ///< HBPLUS D-H...A, D-A-AA, H-A-AA limit.
    /// H...A limit of the relaxed criteria (McDonald & Thornton, 1994, Table 4).
    double relaxed_max_hydrogen_acceptor_distance = 3.0;
    double relaxed_min_hbond_angle = 60.0; ///< Angle limit of the relaxed criteria.
    double max_metal_distance = 2.8;       ///< A metal this close satisfies an acceptor.
    /// Severity when no hydrogen bond passes even the relaxed criteria.
    Vallis::MolHealth::Severity highly_unsatisfied_severity = Vallis::MolHealth::Severity::WARNING;
    /// Severity when a hydrogen bond passes only the relaxed criteria.
    Vallis::MolHealth::Severity unsatisfied_severity = Vallis::MolHealth::Severity::INFO;
};

/// \brief Reports buried polar atoms of standard residues that make no hydrogen bond.
///
/// Burial is per-atom Shrake-Rupley SASA (960 points, ProtOr radii for
/// standard residues and Bondi radii otherwise, waters and hydrogens left
/// out); an atom is buried at max_buried_sasa or less. A buried atom is
/// satisfied by one hydrogen bond under the HBPLUS criteria in any role it
/// has, with hydrogens from the file or calculated as HBPLUS places them, or,
/// as an acceptor, by a metal within max_metal_distance. An unsatisfied atom
/// gives one finding: "buried_highly_unsatisfied" when no bond passes even the
/// relaxed criteria, otherwise "buried_unsatisfied". Alternate locations are
/// never mixed: each test runs in one conformer view.
class BuriedUnsatisfiedHBondAssessment : public Vallis::MolHealth::Assessment {
public:
    /// \throws std::invalid_argument if a distance or radius is NaN, infinite,
    ///         zero, or negative; if max_buried_sasa is NaN, infinite, or
    ///         negative; if an angle limit is NaN, infinite, or outside
    ///         (0, 180]; if the relaxed criteria are stricter than the standard
    ///         ones; if a severity is not INFO, WARNING, or ERROR; or if
    ///         highly_unsatisfied_severity is less severe than unsatisfied_severity.
    explicit BuriedUnsatisfiedHBondAssessment(
        const BuriedUnsatisfiedHBondOptions& options = BuriedUnsatisfiedHBondOptions());

    const BuriedUnsatisfiedHBondOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    Vallis::MolHealth::AssessmentResult Assess(
        const Vallis::MolHealth::StructureContext& ctx) const override;

private:
    BuriedUnsatisfiedHBondOptions options_;
};

} // namespace Vallis::StructureHealth

#endif // VALLIS_STRUCTUREHEALTH_ASSESSMENTS_BURIED_UNSATISFIED_HBONDS_H
