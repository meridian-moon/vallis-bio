#ifndef VALLIS_BIO_HEALTH_ASSESSMENTS_METAL_LIGAND_RESIDUES_H
#define VALLIS_BIO_HEALTH_ASSESSMENTS_METAL_LIGAND_RESIDUES_H

#include "vallis/chem/health/assessment.h"
#include "vallis/chem/health/result.h"

namespace vallis::bio::health {

/// \brief Settings for MetalLigandResidueAssessment. Angles in degrees.
///
/// The geometry limits are believed consistent with the donor-side
/// distributions of Harding (1999, Acta Cryst D55, 1432-1443; 2000, Acta
/// Cryst D56, 857-867), but that is not yet checked against the papers'
/// tables, so each geometry finding defaults to INFO and cannot change a
/// status.
struct MetalLigandResidueOptions {
    double ligand_distance_threshold = 0.5; ///< MetalCoord's stats -d default.
    double his_max_out_of_plane = 25.0;
    double his_max_angle_difference = 20.0;
    double cys_min_angle = 90.0;
    double cys_max_angle = 125.0;
    double carboxylate_max_out_of_plane = 45.0;
    double met_min_angle = 90.0;
    double met_max_angle = 130.0;
    vallis::chem::health::Severity disulfide_severity = vallis::chem::health::Severity::ERROR;
    vallis::chem::health::Severity modified_severity = vallis::chem::health::Severity::ERROR;
    vallis::chem::health::Severity protonated_severity = vallis::chem::health::Severity::WARNING;
    vallis::chem::health::Severity implausible_severity = vallis::chem::health::Severity::WARNING;
    vallis::chem::health::Severity his_out_of_plane_severity = vallis::chem::health::Severity::INFO;
    vallis::chem::health::Severity his_off_axis_severity = vallis::chem::health::Severity::INFO;
    vallis::chem::health::Severity cys_angle_severity = vallis::chem::health::Severity::INFO;
    vallis::chem::health::Severity carboxylate_out_of_plane_severity =
        vallis::chem::health::Severity::INFO;
    vallis::chem::health::Severity met_angle_severity = vallis::chem::health::Severity::INFO;
};

/// \brief Reports metal-coordinating residues that cannot coordinate as modeled.
///
/// The donors are the counted ligands of each metal site (as in
/// MetalCoordinationAssessment: carbons and the far second oxygen of a
/// carboxylate that binds through one oxygen are not donors) that belong to a
/// standard amino acid. State findings: "metal_ligand_disulfide" (a Cys SG bonded to
/// another SG), "metal_ligand_modified" (a bond to a heavy atom that the
/// residue's Engh & Huber topology, the peptide bond of a backbone N, or a
/// metal does not explain), "metal_ligand_protonated" (a hydrogen on a His
/// ring N, Cys SG, or carboxylate O; hydroxyls are not checked, since they
/// often coordinate while donating their hydrogen), and
/// "metal_ligand_implausible" (a donor typed IMPLAUSIBLE, such as a Lys NZ).
///
/// Geometry findings: "metal_ligand_his_out_of_plane" (the N-to-metal vector
/// against the least-squares ring plane), "metal_ligand_his_off_axis" (the
/// difference of the two metal-N-C angles), "metal_ligand_cys_angle"
/// (CB-SG-metal), "metal_ligand_carboxylate_out_of_plane" (the O-to-metal
/// vector against the least-squares carboxyl plane), and
/// "metal_ligand_met_angle" (CG-SD-metal and CE-SD-metal, each judged).
/// Measurement atoms come from the site's conformer view; a measurement with
/// a missing or non-finite atom is skipped and counted in
/// n_geometry_skipped. Limits are exclusive.
class MetalLigandResidueAssessment : public vallis::chem::health::Assessment {
public:
    /// \throws std::invalid_argument if ligand_distance_threshold is not
    ///         finite or outside (0, 1]; if an angle is not finite or outside
    ///         (0, 180]; if a minimum angle is not below its maximum; or if a
    ///         severity is not INFO, WARNING, or ERROR.
    explicit MetalLigandResidueAssessment(
        const MetalLigandResidueOptions& options = MetalLigandResidueOptions());

    const MetalLigandResidueOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    vallis::chem::health::Result Assess(const vallis::chem::health::Context& ctx) const override;

private:
    MetalLigandResidueOptions options_;
};

} // namespace vallis::bio::health

#endif // VALLIS_BIO_HEALTH_ASSESSMENTS_METAL_LIGAND_RESIDUES_H
