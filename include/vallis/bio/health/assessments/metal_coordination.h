#ifndef VALLIS_BIO_HEALTH_ASSESSMENTS_METAL_COORDINATION_H
#define VALLIS_BIO_HEALTH_ASSESSMENTS_METAL_COORDINATION_H

#include "vallis/chem/health/assessment.h"
#include "vallis/chem/health/result.h"

namespace vallis::bio::health {

/// \brief Settings for MetalCoordinationAssessment. Distances in angstroms.
struct MetalCoordinationOptions {
    double ligand_distance_threshold = 0.5; ///< MetalCoord's stats -d default.
    double max_procrustes_distance = 0.3;   ///< MetalCoord's procrustes_threshold.
    double max_distance_z = 4.0;
    /// Floor on a distance mode's standard deviation in z-scores, since some
    /// MetalCoord modes are narrower than 0.01 A.
    double min_distance_std_dev = 0.05;
    vallis::chem::health::Severity coordination_number_severity =
        vallis::chem::health::Severity::WARNING;
    vallis::chem::health::Severity geometry_irregular_severity =
        vallis::chem::health::Severity::WARNING;
    vallis::chem::health::Severity geometry_unexpected_severity =
        vallis::chem::health::Severity::INFO;
    vallis::chem::health::Severity distance_severity = vallis::chem::health::Severity::WARNING;
};

/// \brief Names metal-site motifs and reports sites that depart from MetalCoord's data.
///
/// Sites are single-atom Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu, and Zn residues
/// and the metals of heme (HEM, HEC, HEA, HEB) and iron-sulfur (SF4, FES,
/// F3S) groups, each per conformer view, with ligands from MetalCoord 0.2.7's
/// finder. Scoped metals in other multi-atom groups are counted in
/// n_skipped_cofactor and not assessed.
///
/// Every site gives a "metal_site" INFO finding naming its motif, coordination
/// number, and best-fitting ideal polyhedron. Carbon ligands, which
/// MetalCoord's finder keeps beside a bidentate carboxylate, and the far
/// second oxygen of a carboxylate that binds through one oxygen are listed as
/// context but not counted, fitted, matched against motifs, or judged. The
/// axial Met S of a type 1 (blue) Cu site is not distance-judged, since its
/// long bond is real. Problem findings are
/// "metal_undercoordinated" and "metal_overcoordinated" (CN outside the
/// motif's range, or the metal's generic COD range), "metal_geometry_irregular"
/// (best Procrustes distance above max_procrustes_distance),
/// "metal_geometry_unexpected" (a well-fitting class the expectation does not
/// list), and "metal_ligand_distance" (a distance more than max_distance_z
/// standard deviations from the nearest MetalCoord distance mode). Heme and
/// iron-sulfur sites get no CN or polyhedron findings, and their porphyrin-N
/// and cluster-S distances are not judged, since those depend on the
/// cofactor's own geometry. Limits are exclusive; a CN at either end of a
/// range is inside it.
class MetalCoordinationAssessment : public vallis::chem::health::Assessment {
public:
    /// \throws std::invalid_argument if ligand_distance_threshold is not
    ///         finite or outside (0, 1] (MetalCoord's range); if
    ///         max_procrustes_distance, max_distance_z, or min_distance_std_dev
    ///         is not finite or not positive; or if a severity is not INFO,
    ///         WARNING, or ERROR.
    explicit MetalCoordinationAssessment(
        const MetalCoordinationOptions& options = MetalCoordinationOptions());

    const MetalCoordinationOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    vallis::chem::health::Result Assess(const vallis::chem::health::Context& ctx) const override;

private:
    MetalCoordinationOptions options_;
};

} // namespace vallis::bio::health

#endif // VALLIS_BIO_HEALTH_ASSESSMENTS_METAL_COORDINATION_H
