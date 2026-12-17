#include "vallis/bio/StructureHealth/assessments/metal_coordination.h"

#include "data/metalcoord_reference.h"
#include "metal/counted_ligands.h"
#include "metal/motifs.h"
#include "metal/polyhedra.h"
#include "metal/sites.h"
#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/detail/measure.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::StructureHealth {

using namespace Vallis::MolHealth;

namespace {

void require_positive(const std::string& name, double value) {
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::invalid_argument("metal_coordination " + name + " must be finite and positive");
    }
}

// A type 1 Cu's axial Met S sits well beyond the Cu-S modes (2.82 A in
// plastocyanin) although the bond is real, so judging it would warn on
// every well-refined blue copper site.
constexpr const char* TYPE_1_CU = "type 1 (blue) Cu";

struct NearestMode {
    double mean;
    double std_dev;
};

/// \brief The distance mode nearest a distance, from the most specific group available.
///
/// The (metal, class, element) group is used when a class was fitted and the
/// group exists, otherwise the (metal, element) group over all classes; a tie
/// goes to the lower mode. Empty when neither group exists.
std::optional<NearestMode> nearest_mode(const std::string& metal, const std::string& class_name,
                                        const std::string& element, double distance) {
    const auto search = [&](const std::string& group) {
        std::optional<NearestMode> nearest;
        for (const data::DistanceMode& row : data::distance_modes()) {
            if (metal != row.metal || group != row.class_name || element != row.ligand_element) {
                continue;
            }
            if (!nearest || std::abs(distance - row.mean) < std::abs(distance - nearest->mean)) {
                nearest = NearestMode{row.mean, row.std_dev};
            }
        }
        return nearest;
    };
    std::optional<NearestMode> nearest;
    if (!class_name.empty()) {
        nearest = search(class_name);
    }
    return nearest ? nearest : search("");
}

/// \brief The metal as SUBJECT followed by every ligand the finder kept as CONTEXT.
///
/// Carbons and dropped carboxylate oxygens are listed too, so that a reader
/// sees every atom the finder considered.
std::vector<AtomRef> site_atoms(const metal::MetalSite& site) {
    std::vector<AtomRef> atoms{make_atom_ref(site.metal)};
    for (const metal::Ligand& ligand : site.ligands) {
        AtomRef ref = make_atom_ref(ligand.atom);
        ref.role = AtomRole::CONTEXT;
        atoms.push_back(std::move(ref));
    }
    return atoms;
}

Finding group_finding(const std::string& code, Severity severity, std::string message,
                      std::vector<AtomRef> atoms) {
    Finding finding;
    finding.code = code;
    finding.severity = severity;
    finding.kind = FindingKind::GROUP;
    finding.message = std::move(message);
    finding.atoms = std::move(atoms);
    return finding;
}

// The messages are built outside the site loop, where repeated string
// concatenation would allocate a temporary per operand.

std::string site_message(const std::string& label, const std::string& motif, int cn,
                         const std::optional<metal::ClassFit>& fit) {
    return label + ": " + motif + ", CN " + std::to_string(cn) + ", " +
           (fit ? fit->class_name + " (Procrustes " + format_fixed(fit->distance, 3) + ")"
                : "no polyhedron fitted");
}

std::string coordination_message(const std::string& label, int cn, const char* direction,
                                 const metal::Expectation& expectation,
                                 const std::string& expected_for) {
    return label + ": CN " + std::to_string(cn) + " is " + direction + " the expected " +
           std::to_string(expectation.min_cn) + "-" + std::to_string(expectation.max_cn) + " for " +
           expected_for;
}

std::string unexpected_message(const std::string& label, const std::string& class_name,
                               const std::string& motif) {
    return label + ": " + class_name + " is not expected for " + motif;
}

} // namespace

MetalCoordinationAssessment::MetalCoordinationAssessment(const MetalCoordinationOptions& options)
    : options_(options) {
    // Checked here so that find_sites never sees a threshold it would reject.
    if (!std::isfinite(options_.ligand_distance_threshold) ||
        options_.ligand_distance_threshold <= 0.0 || options_.ligand_distance_threshold > 1.0) {
        throw std::invalid_argument(
            "metal_coordination ligand_distance_threshold must be finite and in (0, 1]");
    }
    require_positive("max_procrustes_distance", options_.max_procrustes_distance);
    require_positive("max_distance_z", options_.max_distance_z);
    require_positive("min_distance_std_dev", options_.min_distance_std_dev);
    validate_severity("metal_coordination coordination_number_severity",
                      options_.coordination_number_severity);
    validate_severity("metal_coordination geometry_irregular_severity",
                      options_.geometry_irregular_severity);
    validate_severity("metal_coordination geometry_unexpected_severity",
                      options_.geometry_unexpected_severity);
    validate_severity("metal_coordination distance_severity", options_.distance_severity);
}

const MetalCoordinationOptions& MetalCoordinationAssessment::GetOptions() const { return options_; }

std::string MetalCoordinationAssessment::GetName() const { return "metal_coordination"; }

std::string MetalCoordinationAssessment::GetDescription() const {
    return "Names metal-site coordination motifs and reports coordination numbers, polyhedra, "
           "and metal-ligand distances that depart from MetalCoord's reference data.";
}

AssessmentResult MetalCoordinationAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    const metal::SiteSearch search = metal::find_sites(mol, options_.ligand_distance_threshold);

    std::size_t n_motif_matched = 0;
    std::size_t n_undercoordinated = 0;
    std::size_t n_overcoordinated = 0;
    std::size_t n_geometry_irregular = 0;
    std::size_t n_geometry_unexpected = 0;
    std::size_t n_distance_outliers = 0;
    for (const metal::MetalSite& site : search.sites) {
        const AtomRef metal_ref = make_atom_ref(site.metal);
        const std::string label = residue_label(metal_ref) + " " + metal_ref.atom_name;
        const std::string symbol = OEChem::OEGetAtomicSymbol(site.metal->GetAtomicNum());

        // The counted site holds only the donors, so the motif's denticity
        // agrees with the CN and the fit.
        metal::MetalSite counted = site;
        counted.ligands =
            metal::counted_ligands(site, options_.max_distance_z, options_.min_distance_std_dev);
        std::vector<metal::Point> points{MolHealth::geometry::coordinates(mol, site.metal)};
        std::size_t n_waters = 0;
        for (const metal::Ligand& ligand : counted.ligands) {
            points.push_back(MolHealth::geometry::coordinates(mol, ligand.atom));
            if (ligand.type == metal::DonorType::WATER_O) {
                ++n_waters;
            }
        }
        const int cn = static_cast<int>(counted.ligands.size());
        const std::optional<metal::ClassFit> fit = metal::best_fit(points);
        const metal::Expectation expectation = metal::expectation_for(counted, ctx);
        const bool matched = !expectation.motif.empty();
        if (matched) {
            ++n_motif_matched;
        }
        const std::string motif = matched ? expectation.motif : "no recognized motif";
        const std::vector<AtomRef> atoms = site_atoms(site);

        Finding summary =
            group_finding("metal_site", Severity::INFO, site_message(label, motif, cn, fit), atoms);
        summary.details.push_back({"coordination_number", static_cast<double>(cn)});
        if (fit) {
            summary.details.push_back({"procrustes_distance", fit->distance});
        }
        summary.details.push_back({"n_waters", static_cast<double>(n_waters)});
        result.findings.push_back(std::move(summary));

        // A heme's or cluster's CN and polyhedron are set by the cofactor,
        // whose own geometry is out of scope.
        const bool cofactor = site.kind != metal::SiteKind::ION;
        if (!cofactor) {
            const std::string expected_for = matched ? expectation.motif : symbol + " (generic)";
            if (cn == 0) {
                ++n_undercoordinated;
                result.findings.push_back(group_finding("metal_undercoordinated",
                                                        options_.coordination_number_severity,
                                                        label + ": no ligands found", atoms));
            } else if (cn < expectation.min_cn) {
                ++n_undercoordinated;
                result.findings.push_back(group_finding(
                    "metal_undercoordinated", options_.coordination_number_severity,
                    coordination_message(label, cn, "below", expectation, expected_for), atoms));
            } else if (cn > expectation.max_cn) {
                ++n_overcoordinated;
                result.findings.push_back(group_finding(
                    "metal_overcoordinated", options_.coordination_number_severity,
                    coordination_message(label, cn, "above", expectation, expected_for), atoms));
            }

            if (fit && fit->distance > options_.max_procrustes_distance) {
                ++n_geometry_irregular;
                result.findings.push_back(group_finding(
                    "metal_geometry_irregular", options_.geometry_irregular_severity,
                    label + ": no polyhedron for CN " + std::to_string(cn) +
                        " fits within Procrustes " +
                        format_fixed(options_.max_procrustes_distance, 2) + " (best " +
                        fit->class_name + ", " + format_fixed(fit->distance, 3) + ")",
                    atoms));
            } else if (fit && !expectation.classes.empty() &&
                       std::find(expectation.classes.begin(), expectation.classes.end(),
                                 fit->class_name) == expectation.classes.end()) {
                ++n_geometry_unexpected;
                result.findings.push_back(group_finding(
                    "metal_geometry_unexpected", options_.geometry_unexpected_severity,
                    unexpected_message(label, fit->class_name, motif), atoms));
            }
        }

        const std::string fitted_class = fit ? fit->class_name : "";
        const bool blue_copper = expectation.motif == TYPE_1_CU;
        for (const metal::Ligand& ligand : counted.ligands) {
            if ((cofactor && (ligand.type == metal::DonorType::PORPHYRIN_N ||
                              ligand.type == metal::DonorType::CLUSTER_S)) ||
                (blue_copper && ligand.type == metal::DonorType::MET_S)) {
                continue;
            }
            const std::optional<NearestMode> mode = nearest_mode(
                symbol, fitted_class, OEChem::OEGetAtomicSymbol(ligand.atom->GetAtomicNum()),
                ligand.distance);
            if (!mode) {
                continue;
            }
            const double z = std::abs(ligand.distance - mode->mean) /
                             std::max(mode->std_dev, options_.min_distance_std_dev);
            if (!(z > options_.max_distance_z)) {
                continue;
            }
            ++n_distance_outliers;
            // atoms lists the site's ligands in order after the metal.
            const auto position =
                std::find_if(site.ligands.begin(), site.ligands.end(),
                             [&ligand](const metal::Ligand& l) { return l.atom == ligand.atom; });
            std::vector<AtomRef> distance_atoms = atoms;
            distance_atoms[1 + static_cast<std::size_t>(position - site.ligands.begin())].role =
                AtomRole::SUBJECT;
            Finding finding =
                group_finding("metal_ligand_distance", options_.distance_severity,
                              label + "-" + atom_path({make_atom_ref(ligand.atom)}) + " distance " +
                                  format_fixed(ligand.distance, 2) + " A is " + format_fixed(z, 1) +
                                  " sigma from " + format_fixed(mode->mean, 2) + " A",
                              std::move(distance_atoms));
            finding.observed = ligand.distance;
            finding.expected = mode->mean;
            finding.deviation = z;
            result.findings.push_back(std::move(finding));
        }
    }

    result.metrics = {
        {"n_metals", static_cast<double>(search.n_metals)},
        {"n_sites", static_cast<double>(search.sites.size())},
        {"n_skipped_cofactor", static_cast<double>(search.n_skipped_cofactor)},
        {"n_motif_matched", static_cast<double>(n_motif_matched)},
        {"n_undercoordinated", static_cast<double>(n_undercoordinated)},
        {"n_overcoordinated", static_cast<double>(n_overcoordinated)},
        {"n_geometry_irregular", static_cast<double>(n_geometry_irregular)},
        {"n_geometry_unexpected", static_cast<double>(n_geometry_unexpected)},
        {"n_distance_outliers", static_cast<double>(n_distance_outliers)},
    };
    if (search.sites.empty()) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no metal sites of Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu or Zn";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace Vallis::StructureHealth
