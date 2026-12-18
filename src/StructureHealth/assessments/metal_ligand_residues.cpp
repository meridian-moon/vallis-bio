#include "vallis/bio/StructureHealth/assessments/metal_ligand_residues.h"

#include "data/engh_huber_2001.h"
#include "metal/counted_ligands.h"
#include "metal/linalg.h"
#include "metal/sites.h"
#include "vallis/bio/StructureHealth/assessments/metal_coordination.h"
#include "vallis/chem/MolHealth/context.h"
#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/detail/measure.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace Vallis::StructureHealth {

using namespace Vallis::MolHealth;

namespace {

using metal::Point;

constexpr double PI = 3.14159265358979323846;

void require_angle(const std::string& name, double value) {
    if (!std::isfinite(value) || value <= 0.0 || value > 180.0) {
        throw std::invalid_argument("metal_ligand_residues " + name +
                                    " must be finite and in (0, 180]");
    }
}

void require_range(const std::string& min_name, double min, const std::string& max_name,
                   double max) {
    if (!(min < max)) {
        throw std::invalid_argument("metal_ligand_residues " + min_name + " must be below " +
                                    max_name);
    }
}

bool is_finite(const Point& p) {
    return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
}

Point minus(const Point& a, const Point& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

/// \brief The angle between two vectors in degrees.
///
/// atan2 stays accurate near 0 and 180 degrees, where acos loses precision.
double vector_angle(const Point& a, const Point& b) {
    const Point c{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    const double sine = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
    const double cosine = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    return std::atan2(sine, cosine) * 180.0 / PI;
}

/// \brief The normal of the least-squares plane through points.
///
/// The normal is the singular vector of the smallest singular value of the
/// centered points' scatter matrix. Empty when the points do not span a
/// plane (the two larger singular values are not both positive), where any
/// direction would do.
std::optional<Point> plane_normal(const std::vector<Point>& points) {
    Point mean{0.0, 0.0, 0.0};
    for (const Point& p : points) {
        for (std::size_t i = 0; i < 3; ++i) {
            mean[i] += p[i] / static_cast<double>(points.size());
        }
    }
    metal::Matrix3 scatter{};
    for (const Point& p : points) {
        const Point d = minus(p, mean);
        for (std::size_t r = 0; r < 3; ++r) {
            for (std::size_t c = 0; c < 3; ++c) {
                scatter[r][c] += d[r] * d[c];
            }
        }
    }
    const metal::Svd3 svd = metal::svd3(scatter);
    if (!(svd.s[1] > 0.0)) {
        return std::nullopt;
    }
    return Point{svd.v[0][2], svd.v[1][2], svd.v[2][2]};
}

/// \brief The angle between a vector and a plane given by its normal, in [0, 90].
double out_of_plane_angle(const Point& normal, const Point& vector) {
    return std::abs(90.0 - vector_angle(normal, vector));
}

/// \brief The other oxygen of a carboxylate O donor's carboxyl group, or "" when it has none.
///
/// A C-terminal OXT pairs with the backbone O, which coordinates as BACKBONE_O.
const char* carboxyl_partner(const std::string& name) {
    static constexpr std::array<std::array<const char*, 2>, 5> PAIRS{
        {{"OD1", "OD2"}, {"OD2", "OD1"}, {"OE1", "OE2"}, {"OE2", "OE1"}, {"OXT", "O"}}};
    for (const auto& pair : PAIRS) {
        if (name == pair[0]) {
            return pair[1];
        }
    }
    return "";
}

bool same_residue(const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b) {
    // Copies, since OEAtomGetResidue may hand back shared storage.
    const OEChem::OEResidue first = OEChem::OEAtomGetResidue(a);
    const OEChem::OEResidue second = OEChem::OEAtomGetResidue(b);
    return OEChem::OESameResidue(first, second);
}

/// \brief Whether a donor's bond to a heavy atom is part of its residue's topology.
///
/// The Engh & Huber rows of the residue are used whatever their variant, so
/// the HIS tautomers share one list. A backbone N's bond to the C of its
/// residue's predecessor (the residue just before it in context order, in
/// the same chain, and standard) is its peptide bond. Residue numbers are not
/// compared, since insertion codes make them unreliable.
bool topology_explains(const OEChem::OEAtomBase* donor, const OEChem::OEAtomBase* neighbor,
                       const std::string& residue_name, const ResidueInfo* predecessor,
                       const ResidueInfo* neighbor_residue) {
    const std::string donor_name = trimmed_atom_name(donor);
    const std::string neighbor_name = trimmed_atom_name(neighbor);
    if (same_residue(donor, neighbor)) {
        for (const data::ResidueBond& row : data::residue_bonds()) {
            if (residue_name == row.residue &&
                ((donor_name == row.atom1 && neighbor_name == row.atom2) ||
                 (donor_name == row.atom2 && neighbor_name == row.atom1))) {
                return true;
            }
        }
        return false;
    }
    return donor_name == "N" && neighbor_name == "C" && predecessor != nullptr &&
           neighbor_residue == predecessor && predecessor->is_standard_amino_acid;
}

/// \brief One donor at one site, with what every finding about it repeats.
struct Donor {
    const metal::MetalSite* site;
    const metal::Ligand* ligand;
    const ResidueInfo* residue;
    std::string path;  ///< The donor as atom_path names it.
    std::string label; ///< The metal's label.
    int denticity;     ///< 1 or 2 for a carboxylate O, otherwise 0.
};

Finding donor_finding(const Donor& donor, const std::string& code, Severity severity,
                      std::string message, const std::vector<const OEChem::OEAtomBase*>& context) {
    Finding finding;
    finding.code = code;
    finding.severity = severity;
    finding.kind = FindingKind::GROUP;
    finding.message = std::move(message);
    finding.atoms.push_back(make_atom_ref(donor.ligand->atom));
    AtomRef metal_ref = make_atom_ref(donor.site->metal);
    metal_ref.role = AtomRole::PARTNER;
    finding.atoms.push_back(std::move(metal_ref));
    for (const OEChem::OEAtomBase* atom : context) {
        AtomRef ref = make_atom_ref(atom);
        ref.role = AtomRole::CONTEXT;
        finding.atoms.push_back(std::move(ref));
    }
    if (donor.denticity > 0) {
        finding.details.push_back({"denticity", static_cast<double>(donor.denticity)});
    }
    return finding;
}

// The messages are built outside the donor loop, where repeated string
// concatenation would allocate a temporary per operand.

std::string state_message(const Donor& donor, const std::string& state,
                          const OEChem::OEAtomBase* other) {
    return donor.path + " coordinates " + donor.label + " but " + state + " " +
           atom_path({make_atom_ref(other)});
}

std::string protonated_message(const Donor& donor, const OEChem::OEAtomBase* hydrogen) {
    return donor.path + " coordinates " + donor.label + " but carries hydrogen " +
           trimmed_atom_name(hydrogen);
}

std::string implausible_message(const Donor& donor) {
    return donor.path + " is not a plausible ligand of " + donor.label;
}

std::string geometry_message(const Donor& donor, const std::string& measurement, double observed,
                             const std::string& limit) {
    return donor.path + " to " + donor.label + ": " + measurement + " " +
           format_fixed(observed, 1) + " deg, limit " + limit;
}

/// \brief Measures a donor's geometry and appends the findings beyond the limits.
class GeometryJudge {
public:
    GeometryJudge(const OEChem::OEMolBase& mol, const MetalLigandResidueOptions& options,
                  std::vector<Finding>& findings, std::size_t& n_skipped)
        : mol_(mol), options_(options), findings_(findings), n_skipped_(n_skipped) {}

    void Judge(const Donor& donor) {
        const std::string name = trimmed_atom_name(donor.ligand->atom);
        switch (donor.ligand->type) {
            case metal::DonorType::HIS_N: // ND1 or NE2 of HIS
                HisOutOfPlane(donor);
                HisOffAxis(donor, name == "ND1" ? "CG" : "CD2");
                break;
            case metal::DonorType::CYS_S:
                Range(donor, "CB", "CB-SG-metal angle", options_.cys_min_angle,
                      options_.cys_max_angle, "metal_ligand_cys_angle",
                      options_.cys_angle_severity);
                break;
            case metal::DonorType::CARBOXYLATE_O:
                if (donor.residue->name == "ASP" && (name == "OD1" || name == "OD2")) {
                    CarboxylateOutOfPlane(donor, {"CB", "CG", carboxyl_partner(name)});
                } else if (donor.residue->name == "GLU" && (name == "OE1" || name == "OE2")) {
                    CarboxylateOutOfPlane(donor, {"CG", "CD", carboxyl_partner(name)});
                }
                break;
            case metal::DonorType::MET_S:
                Range(donor, "CG", "CG-SD-metal angle", options_.met_min_angle,
                      options_.met_max_angle, "metal_ligand_met_angle",
                      options_.met_angle_severity);
                Range(donor, "CE", "CE-SD-metal angle", options_.met_min_angle,
                      options_.met_max_angle, "metal_ligand_met_angle",
                      options_.met_angle_severity);
                break;
            default:
                break;
        }
    }

private:
    /// \brief The one alternate-location code a measurement's atoms come from.
    ///
    /// Conformers never mix, so a measurement resolves a single code: the
    /// site's view, else the donor's code, else the lowest code among the
    /// named atoms of the residue (blank when none has one). In a blank view
    /// with a blank donor, the lowest code is a deterministic choice that
    /// does not depend on atom order.
    char MeasurementCode(const Donor& donor, const std::vector<std::string>& names) const {
        if (!is_blank_altloc(donor.site->view)) {
            return donor.site->view;
        }
        const char donor_code = alternate_location(donor.ligand->atom);
        if (!is_blank_altloc(donor_code)) {
            return donor_code;
        }
        char lowest = ' ';
        for (const OEChem::OEAtomBase* atom : donor.residue->atoms) {
            const char code = alternate_location(atom);
            if (!is_blank_altloc(code) && (is_blank_altloc(lowest) || code < lowest) &&
                std::find(names.begin(), names.end(), trimmed_atom_name(atom)) != names.end()) {
                lowest = code;
            }
        }
        return lowest;
    }

    /// \brief The named atoms of the donor's residue in the measurement's conformer.
    ///
    /// Each is the first atom of its name that is blank or has exactly the
    /// code from MeasurementCode. Empty when any is missing or has
    /// non-finite coordinates.
    std::vector<const OEChem::OEAtomBase*> ViewAtoms(const Donor& donor,
                                                     const std::vector<std::string>& names) const {
        const char measurement_code = MeasurementCode(donor, names);
        std::vector<const OEChem::OEAtomBase*> atoms;
        for (const std::string& name : names) {
            const auto found =
                std::find_if(donor.residue->atoms.begin(), donor.residue->atoms.end(),
                             [&name, measurement_code](const OEChem::OEAtomBase* atom) {
                                 const char code = alternate_location(atom);
                                 return trimmed_atom_name(atom) == name &&
                                        (is_blank_altloc(code) || code == measurement_code);
                             });
            if (found == donor.residue->atoms.end() ||
                !is_finite(geometry::coordinates(mol_, *found))) {
                return {};
            }
            atoms.push_back(*found);
        }
        return atoms;
    }

    Point DonorToMetal(const Donor& donor) const {
        return minus(geometry::coordinates(mol_, donor.site->metal),
                     geometry::coordinates(mol_, donor.ligand->atom));
    }

    void Add(const Donor& donor, const std::string& code, Severity severity,
             const std::string& measurement, double observed, double limit,
             const std::string& limit_text, const std::vector<const OEChem::OEAtomBase*>& context) {
        Finding finding =
            donor_finding(donor, code, severity,
                          geometry_message(donor, measurement, observed, limit_text), context);
        finding.observed = observed;
        finding.expected = limit;
        findings_.push_back(std::move(finding));
    }

    void Maximum(const Donor& donor, const std::string& code, Severity severity,
                 const std::string& measurement, double observed, double limit,
                 const std::vector<const OEChem::OEAtomBase*>& context) {
        if (observed > limit) {
            Add(donor, code, severity, measurement, observed, limit, format_fixed(limit, 1),
                context);
        }
    }

    // A plane measurement: the angle between the donor-to-metal vector and
    // the least-squares plane of the donor and the named atoms.
    void OutOfPlane(const Donor& donor, const std::vector<std::string>& others,
                    const std::string& code, Severity severity, const std::string& measurement,
                    double limit) {
        const std::vector<const OEChem::OEAtomBase*> context = ViewAtoms(donor, others);
        std::vector<Point> points{geometry::coordinates(mol_, donor.ligand->atom)};
        for (const OEChem::OEAtomBase* atom : context) {
            points.push_back(geometry::coordinates(mol_, atom));
        }
        const std::optional<Point> normal = context.empty() ? std::nullopt : plane_normal(points);
        if (!normal) {
            ++n_skipped_;
            return;
        }
        Maximum(donor, code, severity, measurement,
                out_of_plane_angle(*normal, DonorToMetal(donor)), limit, context);
    }

    void HisOutOfPlane(const Donor& donor) {
        std::vector<std::string> others;
        const std::string name = trimmed_atom_name(donor.ligand->atom);
        for (const char* ring : {"CG", "ND1", "CD2", "CE1", "NE2"}) {
            if (name != ring) {
                others.emplace_back(ring);
            }
        }
        OutOfPlane(donor, others, "metal_ligand_his_out_of_plane",
                   options_.his_out_of_plane_severity, "ring out-of-plane angle",
                   options_.his_max_out_of_plane);
    }

    void HisOffAxis(const Donor& donor, const char* first_carbon) {
        const std::vector<const OEChem::OEAtomBase*> carbons =
            ViewAtoms(donor, {first_carbon, "CE1"});
        const Point metal = geometry::coordinates(mol_, donor.site->metal);
        const Point n = geometry::coordinates(mol_, donor.ligand->atom);
        if (carbons.empty() ||
            !geometry::angle_defined(metal, n, geometry::coordinates(mol_, carbons[0])) ||
            !geometry::angle_defined(metal, n, geometry::coordinates(mol_, carbons[1]))) {
            ++n_skipped_;
            return;
        }
        const double difference = std::abs(
            geometry::angle_degrees(mol_, donor.site->metal, donor.ligand->atom, carbons[0]) -
            geometry::angle_degrees(mol_, donor.site->metal, donor.ligand->atom, carbons[1]));
        Maximum(donor, "metal_ligand_his_off_axis", options_.his_off_axis_severity,
                "metal-N-C angle difference", difference, options_.his_max_angle_difference,
                carbons);
    }

    void CarboxylateOutOfPlane(const Donor& donor, const std::vector<std::string>& others) {
        OutOfPlane(donor, others, "metal_ligand_carboxylate_out_of_plane",
                   options_.carboxylate_out_of_plane_severity, "carboxylate out-of-plane angle",
                   options_.carboxylate_max_out_of_plane);
    }

    // An angle carbon-donor-metal judged against [min, max].
    void Range(const Donor& donor, const char* carbon_name, const std::string& measurement,
               double min, double max, const std::string& code, Severity severity) {
        const std::vector<const OEChem::OEAtomBase*> carbons = ViewAtoms(donor, {carbon_name});
        const OEChem::OEAtomBase* carbon = carbons.empty() ? nullptr : carbons[0];
        if (carbon == nullptr ||
            !geometry::angle_defined(geometry::coordinates(mol_, carbon),
                                     geometry::coordinates(mol_, donor.ligand->atom),
                                     geometry::coordinates(mol_, donor.site->metal))) {
            ++n_skipped_;
            return;
        }
        const double angle =
            geometry::angle_degrees(mol_, carbon, donor.ligand->atom, donor.site->metal);
        if (angle < min || angle > max) {
            Add(donor, code, severity, measurement, angle, angle < min ? min : max,
                format_fixed(min, 1) + "-" + format_fixed(max, 1), {carbon});
        }
    }

    const OEChem::OEMolBase& mol_;
    const MetalLigandResidueOptions& options_;
    std::vector<Finding>& findings_;
    std::size_t& n_skipped_;
};

/// \brief 1 or 2 for a carboxylate O donor: whether its partner oxygen is also counted.
int denticity(const metal::Ligand& ligand, const std::vector<metal::Ligand>& counted) {
    if (ligand.type != metal::DonorType::CARBOXYLATE_O) {
        return 0;
    }
    const std::string partner = carboxyl_partner(trimmed_atom_name(ligand.atom));
    const bool bidentate =
        std::any_of(counted.begin(), counted.end(), [&](const metal::Ligand& other) {
            return other.atom != ligand.atom && trimmed_atom_name(other.atom) == partner &&
                   same_residue(other.atom, ligand.atom);
        });
    return bidentate ? 2 : 1;
}

std::size_t count_code(const std::vector<Finding>& findings, const std::string& code) {
    return static_cast<std::size_t>(
        std::count_if(findings.begin(), findings.end(),
                      [&code](const Finding& finding) { return finding.code == code; }));
}

} // namespace

MetalLigandResidueAssessment::MetalLigandResidueAssessment(const MetalLigandResidueOptions& options)
    : options_(options) {
    // Checked here so that find_sites never sees a threshold it would reject.
    if (!std::isfinite(options_.ligand_distance_threshold) ||
        options_.ligand_distance_threshold <= 0.0 || options_.ligand_distance_threshold > 1.0) {
        throw std::invalid_argument(
            "metal_ligand_residues ligand_distance_threshold must be finite and in (0, 1]");
    }
    require_angle("his_max_out_of_plane", options_.his_max_out_of_plane);
    require_angle("his_max_angle_difference", options_.his_max_angle_difference);
    require_angle("cys_min_angle", options_.cys_min_angle);
    require_angle("cys_max_angle", options_.cys_max_angle);
    require_angle("carboxylate_max_out_of_plane", options_.carboxylate_max_out_of_plane);
    require_angle("met_min_angle", options_.met_min_angle);
    require_angle("met_max_angle", options_.met_max_angle);
    require_range("cys_min_angle", options_.cys_min_angle, "cys_max_angle", options_.cys_max_angle);
    require_range("met_min_angle", options_.met_min_angle, "met_max_angle", options_.met_max_angle);
    validate_severity("metal_ligand_residues disulfide_severity", options_.disulfide_severity);
    validate_severity("metal_ligand_residues modified_severity", options_.modified_severity);
    validate_severity("metal_ligand_residues protonated_severity", options_.protonated_severity);
    validate_severity("metal_ligand_residues implausible_severity", options_.implausible_severity);
    validate_severity("metal_ligand_residues his_out_of_plane_severity",
                      options_.his_out_of_plane_severity);
    validate_severity("metal_ligand_residues his_off_axis_severity",
                      options_.his_off_axis_severity);
    validate_severity("metal_ligand_residues cys_angle_severity", options_.cys_angle_severity);
    validate_severity("metal_ligand_residues carboxylate_out_of_plane_severity",
                      options_.carboxylate_out_of_plane_severity);
    validate_severity("metal_ligand_residues met_angle_severity", options_.met_angle_severity);
}

const MetalLigandResidueOptions& MetalLigandResidueAssessment::GetOptions() const {
    return options_;
}

std::string MetalLigandResidueAssessment::GetName() const { return "metal_ligand_residues"; }

std::string MetalLigandResidueAssessment::GetDescription() const {
    return "Reports metal-coordinating residues in a state that cannot coordinate (disulfide, "
           "covalent modification, protonation, implausible donor) or with unusual donor-side "
           "geometry.";
}

AssessmentResult MetalLigandResidueAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    const metal::SiteSearch search = metal::find_sites(mol, options_.ligand_distance_threshold);

    const std::vector<ResidueInfo>& all_residues = ctx.GetResidues();
    std::vector<const ResidueInfo*> residue_of(mol.GetMaxAtomIdx(), nullptr);
    for (const ResidueInfo& residue : all_residues) {
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            residue_of[atom->GetIdx()] = &residue;
        }
    }
    // The residue just before one in context order, when in the same chain.
    const auto predecessor_of = [&all_residues](const ResidueInfo* residue) -> const ResidueInfo* {
        const auto index = static_cast<std::size_t>(residue - all_residues.data());
        if (index == 0 || all_residues[index - 1].chain_id != residue->chain_id) {
            return nullptr;
        }
        return &all_residues[index - 1];
    };

    // The donors are the ligands metal_coordination counts, with its default
    // limits, so that both checks agree on which atoms coordinate.
    const MetalCoordinationOptions coordination_defaults;
    std::size_t n_donors = 0;
    std::size_t n_geometry_skipped = 0;
    std::set<std::tuple<std::string, int, std::string, std::string>> residues;
    GeometryJudge judge(mol, options_, result.findings, n_geometry_skipped);
    for (const metal::MetalSite& site : search.sites) {
        const AtomRef metal_ref = make_atom_ref(site.metal);
        const std::string label = residue_label(metal_ref) + " " + metal_ref.atom_name;
        const std::vector<metal::Ligand> counted = metal::counted_ligands(
            site, coordination_defaults.max_distance_z, coordination_defaults.min_distance_std_dev);
        for (const metal::Ligand& ligand : counted) {
            const ResidueInfo* residue = residue_of[ligand.atom->GetIdx()];
            if (residue == nullptr || !residue->is_standard_amino_acid) {
                continue;
            }
            ++n_donors;
            residues.emplace(residue->chain_id, residue->number, residue->insert_code,
                             residue->name);
            const Donor donor{&site,   &ligand,
                              residue, atom_path({make_atom_ref(ligand.atom)}),
                              label,   denticity(ligand, counted)};

            const ResidueInfo* predecessor = predecessor_of(residue);
            const char donor_code = alternate_location(ligand.atom);
            std::vector<const OEChem::OEAtomBase*> disulfide_partners;
            std::vector<const OEChem::OEAtomBase*> unexplained;
            std::vector<const OEChem::OEAtomBase*> hydrogens;
            for (OESystem::OEIter<OEChem::OEBondBase> bond = ligand.atom->GetBonds(); bond;
                 ++bond) {
                const OEChem::OEAtomBase* neighbor = bond->GetNbr(ligand.atom);
                // A neighbor in another conformer is never present with the donor.
                const char code = alternate_location(neighbor);
                if (!altlocs_compatible(site.view, code) || !altlocs_compatible(donor_code, code)) {
                    continue;
                }
                if (neighbor->IsHydrogen()) {
                    hydrogens.push_back(neighbor);
                } else if (ligand.type == metal::DonorType::CYS_S &&
                           neighbor->GetAtomicNum() == OEChem::OEElemNo::S &&
                           trimmed_atom_name(neighbor) == "SG") {
                    disulfide_partners.push_back(neighbor);
                } else if (!neighbor->IsMetal() &&
                           !topology_explains(ligand.atom, neighbor, residue->name, predecessor,
                                              residue_of[neighbor->GetIdx()])) {
                    unexplained.push_back(neighbor);
                }
            }
            for (const OEChem::OEAtomBase* other : disulfide_partners) {
                result.findings.push_back(
                    donor_finding(donor, "metal_ligand_disulfide", options_.disulfide_severity,
                                  state_message(donor, "is in a disulfide with", other), {other}));
            }
            for (const OEChem::OEAtomBase* other : unexplained) {
                result.findings.push_back(
                    donor_finding(donor, "metal_ligand_modified", options_.modified_severity,
                                  state_message(donor, "is bonded to", other), {other}));
            }
            // Hydroxyls are left out: Ser and Thr often coordinate while
            // donating their hydrogen (Ser17 and Thr35 to Mg in Ras).
            const bool checks_protonation = ligand.type == metal::DonorType::HIS_N ||
                                            ligand.type == metal::DonorType::CYS_S ||
                                            ligand.type == metal::DonorType::CARBOXYLATE_O;
            if (ctx.HasHydrogens() && checks_protonation) {
                for (const OEChem::OEAtomBase* hydrogen : hydrogens) {
                    result.findings.push_back(donor_finding(
                        donor, "metal_ligand_protonated", options_.protonated_severity,
                        protonated_message(donor, hydrogen), {hydrogen}));
                }
            }
            if (ligand.type == metal::DonorType::IMPLAUSIBLE) {
                result.findings.push_back(donor_finding(donor, "metal_ligand_implausible",
                                                        options_.implausible_severity,
                                                        implausible_message(donor), {}));
            }
            judge.Judge(donor);
        }
    }

    const auto findings_of = [&result](const char* code) {
        return static_cast<double>(count_code(result.findings, code));
    };
    result.metrics = {
        {"n_donors", static_cast<double>(n_donors)},
        {"n_residues", static_cast<double>(residues.size())},
        {"n_geometry_skipped", static_cast<double>(n_geometry_skipped)},
        {"n_disulfide", findings_of("metal_ligand_disulfide")},
        {"n_modified", findings_of("metal_ligand_modified")},
        {"n_protonated", findings_of("metal_ligand_protonated")},
        {"n_implausible", findings_of("metal_ligand_implausible")},
        {"n_his_out_of_plane", findings_of("metal_ligand_his_out_of_plane")},
        {"n_his_off_axis", findings_of("metal_ligand_his_off_axis")},
        {"n_cys_angle", findings_of("metal_ligand_cys_angle")},
        {"n_carboxylate_out_of_plane", findings_of("metal_ligand_carboxylate_out_of_plane")},
        {"n_met_angle", findings_of("metal_ligand_met_angle")},
    };
    if (n_donors == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid residues coordinate a metal";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace Vallis::StructureHealth
