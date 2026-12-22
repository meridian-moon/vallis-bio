#include "vallis/bio/health/assessments/buried_unsatisfied_hbonds.h"

#include "data/protor_radii.h"
#include "hbond/criteria.h"
#include "hbond/polar_atoms.h"
#include "vallis/chem/health/detail/common.h"
#include "vallis/chem/health/detail/measure.h"
#include "vallis/chem/health/detail/neighbor_grid.h"
#include "vallis/chem/health/detail/sasa.h"

#include <oebio.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vallis::bio::health {

using namespace vallis::chem::health;

namespace {

using Vec = std::array<double, 3>;

bool is_finite(const Vec& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

void require_positive(const std::string& name, double value) {
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::invalid_argument("buried_unsatisfied_hbonds " + name +
                                    " must be finite and positive");
    }
}

void require_angle(const std::string& name, double value) {
    if (!std::isfinite(value) || value <= 0.0 || value > 180.0) {
        throw std::invalid_argument("buried_unsatisfied_hbonds " + name +
                                    " must be finite and in (0, 180]");
    }
}

int severity_rank(Severity severity) {
    switch (severity) {
        case Severity::INFO:
            return 0;
        case Severity::WARNING:
            return 1;
        case Severity::ERROR:
            return 2;
    }
    return -1;
}

const char* role_text(unsigned roles) {
    if (roles == hbond::DONOR_AND_ACCEPTOR) {
        return "donor and acceptor";
    }
    return roles == hbond::DONOR ? "donor" : "acceptor";
}

// The atom's roles over all of its conformer views. This and the two helpers
// below take the assessed atom's dependencies as an argument because they are
// fixed per assessed atom, while the two helpers run once per partner candidate.
unsigned all_roles(const OEChem::OEAtomBase* atom, const hbond::PolarType& type,
                   const std::vector<const OEChem::OEAtomBase*>& atom_dependencies) {
    unsigned roles = hbond::NO_ROLE;
    for (const char view : hbond::conformer_views({atom}, atom_dependencies)) {
        roles |= hbond::roles_in_view(atom, type, view);
    }
    return roles;
}

// Whether the two atoms take complementary roles in one conformer view they
// share. A union of each atom's roles over all views would pair a donor in
// conformer A with an acceptor in conformer B, which never coexist.
bool roles_complement_in_shared_view(
    const OEChem::OEAtomBase* atom, const hbond::PolarType& type,
    const std::vector<const OEChem::OEAtomBase*>& atom_dependencies,
    const OEChem::OEAtomBase* partner, const hbond::PolarType& partner_type) {
    std::vector<const OEChem::OEAtomBase*> deps = atom_dependencies;
    const std::vector<const OEChem::OEAtomBase*> partner_deps =
        hbond::role_dependencies(partner, partner_type);
    deps.insert(deps.end(), partner_deps.begin(), partner_deps.end());
    for (const char view : hbond::conformer_views({atom, partner}, deps)) {
        const unsigned roles = hbond::roles_in_view(atom, type, view);
        const unsigned partner_roles = hbond::roles_in_view(partner, partner_type, view);
        if (((roles & hbond::DONOR) != 0U && (partner_roles & hbond::ACCEPTOR) != 0U) ||
            ((roles & hbond::ACCEPTOR) != 0U && (partner_roles & hbond::DONOR) != 0U)) {
            return true;
        }
    }
    return false;
}

// Whether the atom accepts in some conformer view it shares with the metal.
bool accepts_in_view_with(const OEChem::OEAtomBase* atom, const hbond::PolarType& type,
                          const std::vector<const OEChem::OEAtomBase*>& atom_dependencies,
                          const OEChem::OEAtomBase* metal) {
    for (const char view : hbond::conformer_views({atom, metal}, atom_dependencies)) {
        if ((hbond::roles_in_view(atom, type, view) & hbond::ACCEPTOR) != 0U) {
            return true;
        }
    }
    return false;
}

struct Partner {
    const OEChem::OEAtomBase* atom;
    std::optional<hbond::PolarType> type; ///< Empty for a metal.
};

} // namespace

BuriedUnsatisfiedHBondAssessment::BuriedUnsatisfiedHBondAssessment(
    const BuriedUnsatisfiedHBondOptions& options)
    : options_(options) {
    if (!std::isfinite(options_.max_buried_sasa) || options_.max_buried_sasa < 0.0) {
        throw std::invalid_argument(
            "buried_unsatisfied_hbonds max_buried_sasa must be finite and not negative");
    }
    require_positive("probe_radius", options_.probe_radius);
    require_positive("max_donor_acceptor_distance", options_.max_donor_acceptor_distance);
    require_positive("max_hydrogen_acceptor_distance", options_.max_hydrogen_acceptor_distance);
    require_positive("relaxed_max_hydrogen_acceptor_distance",
                     options_.relaxed_max_hydrogen_acceptor_distance);
    require_positive("max_metal_distance", options_.max_metal_distance);
    require_angle("min_hbond_angle", options_.min_hbond_angle);
    require_angle("relaxed_min_hbond_angle", options_.relaxed_min_hbond_angle);
    if (options_.relaxed_max_hydrogen_acceptor_distance < options_.max_hydrogen_acceptor_distance ||
        options_.relaxed_min_hbond_angle > options_.min_hbond_angle) {
        throw std::invalid_argument(
            "buried_unsatisfied_hbonds relaxed criteria must not be stricter than the standard "
            "criteria");
    }
    validate_severity("buried_unsatisfied_hbonds highly_unsatisfied_severity",
                      options_.highly_unsatisfied_severity);
    validate_severity("buried_unsatisfied_hbonds unsatisfied_severity",
                      options_.unsatisfied_severity);
    if (severity_rank(options_.highly_unsatisfied_severity) <
        severity_rank(options_.unsatisfied_severity)) {
        throw std::invalid_argument(
            "buried_unsatisfied_hbonds highly_unsatisfied_severity must not be less severe than "
            "unsatisfied_severity");
    }
}

const BuriedUnsatisfiedHBondOptions& BuriedUnsatisfiedHBondAssessment::GetOptions() const {
    return options_;
}

std::string BuriedUnsatisfiedHBondAssessment::GetName() const {
    return "buried_unsatisfied_hbonds";
}

std::string BuriedUnsatisfiedHBondAssessment::GetDescription() const {
    return "Buried polar atoms of standard residues that make no hydrogen bond.";
}

Result BuriedUnsatisfiedHBondAssessment::Assess(const Context& ctx) const {
    Result result;
    result.assessment = GetName();
    const OEChem::OEMolBase& mol = ctx.GetMolecule();

    const std::vector<ResidueInfo>& residues = ctx.GetResidues();
    const bool any_standard =
        std::any_of(residues.begin(), residues.end(),
                    [](const ResidueInfo& residue) { return residue.is_standard_amino_acid; });
    if (!any_standard) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid residues";
        return result;
    }

    // Spheres for burial: heavy, non-water atoms with finite coordinates.
    const OEBio::OEIsWater is_water;
    std::vector<vallis::chem::health::geometry::SasaSphere> spheres;
    std::vector<std::size_t> sphere_of(mol.GetMaxAtomIdx(),
                                       std::numeric_limits<std::size_t>::max());
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const unsigned int element = atom->GetAtomicNum();
        if (element <= OEChem::OEElemNo::H || is_water(*atom)) {
            continue;
        }
        const Vec xyz = vallis::chem::health::geometry::coordinates(mol, atom);
        if (!is_finite(xyz)) {
            continue;
        }
        sphere_of[atom->GetIdx()] = spheres.size();
        spheres.push_back({xyz, data::sasa_radius(atom), alternate_location(atom)});
    }

    // Assessed atoms, in residue order, and their areas.
    std::vector<std::pair<const OEChem::OEAtomBase*, hbond::PolarType>> assessed;
    std::vector<std::size_t> targets;
    for (const ResidueInfo& residue : residues) {
        if (!residue.is_standard_amino_acid) {
            continue;
        }
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            const auto type = hbond::classify(atom);
            if (!type || !type->assessed ||
                !is_finite(vallis::chem::health::geometry::coordinates(mol, atom))) {
                continue;
            }
            assessed.emplace_back(atom, *type);
            targets.push_back(sphere_of[atom->GetIdx()]);
        }
    }
    const std::vector<double> areas = vallis::chem::health::geometry::solvent_accessible_areas(
        spheres, targets, options_.probe_radius);

    // Partners: every typed polar atom and every metal with finite coordinates.
    std::vector<Partner> partners;
    std::vector<Vec> partner_xyz;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const Vec xyz = vallis::chem::health::geometry::coordinates(mol, atom);
        if (!is_finite(xyz)) {
            continue;
        }
        if (atom->IsMetal()) {
            partners.push_back({atom, std::nullopt});
            partner_xyz.push_back(xyz);
        } else if (const auto type = hbond::classify(atom)) {
            partners.push_back({atom, type});
            partner_xyz.push_back(xyz);
        }
    }
    const double reach =
        std::max(options_.max_donor_acceptor_distance, options_.max_metal_distance);
    const vallis::chem::health::geometry::NeighborGrid grid(partner_xyz, reach);

    const hbond::HBondCriteria criteria{
        options_.max_donor_acceptor_distance,
        {options_.max_hydrogen_acceptor_distance, options_.min_hbond_angle},
        {options_.relaxed_max_hydrogen_acceptor_distance, options_.relaxed_min_hbond_angle}};

    std::size_t n_buried = 0;
    std::size_t n_highly_unsatisfied = 0;
    for (std::size_t i = 0; i < assessed.size(); ++i) {
        const OEChem::OEAtomBase* atom = assessed[i].first;
        const hbond::PolarType& type = assessed[i].second;
        const double area = areas[i];
        if (!meets_threshold(options_.max_buried_sasa, area)) {
            continue;
        }
        ++n_buried;

        const Vec xyz = vallis::chem::health::geometry::coordinates(mol, atom);
        const char code = alternate_location(atom);
        const std::vector<const OEChem::OEAtomBase*> atom_dependencies =
            hbond::role_dependencies(atom, type);
        const unsigned roles = all_roles(atom, type, atom_dependencies);
        bool satisfied = false;
        hbond::BondStrength strength = hbond::BondStrength::NONE;
        double nearest = std::numeric_limits<double>::infinity();
        const OEChem::OEAtomBase* nearest_atom = nullptr;
        // Grid candidates come in cell order, so a tie goes to the lower atom
        // index to keep the reported partner independent of the grid layout.
        const auto consider = [&nearest, &nearest_atom](double d,
                                                        const OEChem::OEAtomBase* candidate) {
            if (d < nearest || (d == nearest && candidate->GetIdx() < nearest_atom->GetIdx())) {
                nearest = d;
                nearest_atom = candidate;
            }
        };
        for (const std::size_t j : grid.Candidates(xyz, reach)) {
            const Partner& partner = partners[j];
            if (partner.atom == atom ||
                !altlocs_compatible(code, alternate_location(partner.atom))) {
                continue;
            }
            const double d = vallis::chem::health::geometry::point_distance(xyz, partner_xyz[j]);
            if (!partner.type) {
                if (accepts_in_view_with(atom, type, atom_dependencies, partner.atom) &&
                    meets_threshold(options_.max_donor_acceptor_distance, d)) {
                    consider(d, partner.atom);
                }
                satisfied = satisfied || hbond::metal_satisfies(mol, atom, type, partner.atom,
                                                                options_.max_metal_distance);
                // A satisfied atom gets no finding, so its nearest partner is
                // never read and the remaining partners cannot change a result.
                if (satisfied) {
                    break;
                }
                continue;
            }
            if (within_three_bonds(atom, partner.atom) ||
                !meets_threshold(options_.max_donor_acceptor_distance, d)) {
                continue;
            }
            if (roles_complement_in_shared_view(atom, type, atom_dependencies, partner.atom,
                                                *partner.type)) {
                consider(d, partner.atom);
            }
            // The second direction is only needed when the first is not already
            // STANDARD, the strongest result.
            strength = std::max(strength, hbond::hbond_strength(mol, atom, type, partner.atom,
                                                                *partner.type, criteria));
            if (strength != hbond::BondStrength::STANDARD) {
                strength = std::max(
                    strength,
                    hbond::hbond_strength(mol, partner.atom, *partner.type, atom, type, criteria));
            }
            // A STANDARD bond means no finding, so stop as for a satisfied atom.
            if (strength == hbond::BondStrength::STANDARD) {
                break;
            }
        }
        if (satisfied || strength == hbond::BondStrength::STANDARD) {
            continue;
        }

        const bool highly = strength == hbond::BondStrength::NONE;
        if (highly) {
            ++n_highly_unsatisfied;
        }
        Finding finding;
        finding.code = highly ? "buried_highly_unsatisfied" : "buried_unsatisfied";
        finding.severity =
            highly ? options_.highly_unsatisfied_severity : options_.unsatisfied_severity;
        finding.kind = FindingKind::ATOM;
        finding.atoms = {make_atom_ref(atom)};
        finding.observed = area;
        if (nearest_atom != nullptr) {
            finding.details = {{"nearest_partner_distance", nearest}};
        }
        finding.message = residue_label(finding.atoms[0]) + " " + finding.atoms[0].atom_name +
                          " (" + role_text(roles) + ") is buried (" + format_fixed(area, 1) +
                          " A^2) and makes " +
                          (highly ? "no hydrogen bond, even under relaxed criteria"
                                  : "only a weak hydrogen bond");
        // The partner is appended after the message, which names the buried atom only.
        if (nearest_atom != nullptr) {
            AtomRef partner = make_atom_ref(nearest_atom);
            partner.role = AtomRole::PARTNER;
            finding.atoms.push_back(partner);
        }
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_polar_atoms", static_cast<double>(assessed.size())},
        {"n_buried", static_cast<double>(n_buried)},
        {"n_unsatisfied", static_cast<double>(result.findings.size())},
        {"n_highly_unsatisfied", static_cast<double>(n_highly_unsatisfied)},
    };
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace vallis::bio::health
