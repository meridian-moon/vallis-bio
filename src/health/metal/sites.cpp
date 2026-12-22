#include "metal/sites.h"

#include "data/metalcoord_reference.h"
#include "hbond/criteria.h"
#include "vallis/chem/health/context.h"
#include "vallis/chem/health/detail/common.h"
#include "vallis/chem/health/detail/measure.h"
#include "vallis/chem/health/detail/neighbor_grid.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace vallis::bio::health::metal {

using namespace vallis::chem::health;

namespace {

using Vec = std::array<double, 3>;

// MetalCoord 0.2.7's get_ligands constants (metalCoord/analysis/structures.py).
// Atoms nearer than MIN_LIGAND_DISTANCE are never neighbors there
// (find_neighbors(min_dist=0.1)), which also keeps zero-length arms out of
// the angle tests here and in the polyhedron fit.
constexpr double MIN_LIGAND_DISTANCE = 0.1;
constexpr double DEFINITE_SCALE = 1.1;
constexpr double PRUNING_ANGLE = 60.0;
constexpr double METAL_SCALE = 1.3;
constexpr std::array<double, 13> PRUNING_SCALES{0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4,
                                                1.5, 1.6, 1.7, 1.8, 1.9, 2.0};
constexpr unsigned int MAX_ATOMIC_NUMBER = 118;

constexpr std::array<const char*, 4> HEME_RESIDUES{"HEM", "HEC", "HEA", "HEB"};
constexpr std::array<const char*, 3> CLUSTER_RESIDUES{"SF4", "FES", "F3S"};
constexpr std::array<const char*, 3> WATER_RESIDUES{"HOH", "WAT", "DOD"};
constexpr std::array<const char*, 4> PORPHYRIN_NITROGENS{"NA", "NB", "NC", "ND"};

struct SideChainRule {
    const char* residue;
    const char* atom;
    DonorType type;
};

constexpr std::array<SideChainRule, 13> SIDE_CHAIN_RULES{{
    {"CYS", "SG", DonorType::CYS_S},
    {"HIS", "ND1", DonorType::HIS_N},
    {"HIS", "NE2", DonorType::HIS_N},
    {"ASP", "OD1", DonorType::CARBOXYLATE_O},
    {"ASP", "OD2", DonorType::CARBOXYLATE_O},
    {"GLU", "OE1", DonorType::CARBOXYLATE_O},
    {"GLU", "OE2", DonorType::CARBOXYLATE_O},
    {"ASN", "OD1", DonorType::AMIDE_O},
    {"GLN", "OE1", DonorType::AMIDE_O},
    {"SER", "OG", DonorType::HYDROXYL_O},
    {"THR", "OG1", DonorType::HYDROXYL_O},
    {"TYR", "OH", DonorType::HYDROXYL_O},
    {"MET", "SD", DonorType::MET_S},
}};

template <std::size_t N>
bool is_one_of(const std::string& text, const std::array<const char*, N>& names) {
    return std::any_of(names.begin(), names.end(),
                       [&text](const char* name) { return text == name; });
}

bool is_finite(const Vec& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

// Radii indexed by atomic number; NaN where the table has none (index 0,
// the unknown element, among them).
const std::array<double, MAX_ATOMIC_NUMBER + 1>& radius_table() {
    static const std::array<double, MAX_ATOMIC_NUMBER + 1> table = [] {
        std::array<double, MAX_ATOMIC_NUMBER + 1> radii{};
        radii.fill(std::numeric_limits<double>::quiet_NaN());
        for (unsigned int element = 1; element <= MAX_ATOMIC_NUMBER; ++element) {
            const char* symbol = OEChem::OEGetAtomicSymbol(element);
            for (const data::CovalentRadius& row : data::covalent_radii()) {
                if (std::strcmp(row.element, symbol) == 0) {
                    radii[element] = row.radius;
                    break;
                }
            }
        }
        return radii;
    }();
    return table;
}

double radius_or_nan(unsigned int atomic_number) {
    return atomic_number <= MAX_ATOMIC_NUMBER ? radius_table()[atomic_number]
                                              : std::numeric_limits<double>::quiet_NaN();
}

struct Candidate {
    const OEChem::OEAtomBase* atom;
    double distance;
    double k;
    bool definite; // In MetalCoord's n0; otherwise in n1, the tentative ligands.
};

// One pass of MetalCoord's find_min_angle_and_update at one pruning scale.
//
// Members are visited n1 first, then n0, as MetalCoord builds its pair list,
// and the first pair with the smallest angle wins, as Python's min() picks.
// A pair of definite ligands within the pruning angle still sends the search
// to the closest pair holding a tentative ligand, whatever its angle.
void prune(std::vector<std::size_t>& n0, std::vector<std::size_t>& n1,
           const std::vector<Candidate>& candidates, const std::vector<std::vector<double>>& angles,
           double scale) {
    while (!n1.empty()) {
        std::vector<std::size_t> members(n1);
        members.insert(members.end(), n0.begin(), n0.end());

        bool all_beyond = true;
        bool found = false;
        double smallest = 0.0;
        std::size_t first = 0;
        std::size_t second = 0;
        for (const std::size_t a : members) {
            for (const std::size_t b : members) {
                if (a == b) {
                    continue;
                }
                const double angle = angles[a][b];
                if (!(angle > PRUNING_ANGLE)) {
                    all_beyond = false;
                }
                const bool has_tentative = !candidates[a].definite || !candidates[b].definite;
                if (has_tentative && (!found || angle < smallest)) {
                    found = true;
                    smallest = angle;
                    first = a;
                    second = b;
                }
            }
        }
        if (all_beyond || !found) {
            return;
        }

        const double k_first = candidates[first].k;
        const double k_second = candidates[second].k;
        const std::size_t farther = k_first > k_second ? first : second;
        const auto position = std::find(n1.begin(), n1.end(), farther);
        if (position == n1.end() || !(std::max(k_first, k_second) > scale)) {
            return;
        }
        n1.erase(position);
    }
}

// Whether the metal is its residue's only heavy atom. Its own alternate
// locations do not count as other atoms, but only a copy in a different,
// non-blank alternate location is one: a shared name alone is not enough,
// as an SDF read leaves every atom of a complex blank-named in one residue.
bool is_lone_atom(const OEChem::OEAtomBase* metal, const ResidueInfo& residue) {
    const std::string name = trimmed_atom_name(metal);
    const char code = alternate_location(metal);
    return std::all_of(residue.atoms.begin(), residue.atoms.end(),
                       [metal, &name, code](const OEChem::OEAtomBase* atom) {
                           return atom == metal || atom->GetAtomicNum() == OEChem::OEElemNo::H ||
                                  (atom->GetAtomicNum() == metal->GetAtomicNum() &&
                                   trimmed_atom_name(atom) == name &&
                                   !altlocs_compatible(code, alternate_location(atom)));
                       });
}

} // namespace

bool is_scoped_metal(unsigned int atomic_number) {
    switch (atomic_number) {
        case OEChem::OEElemNo::Na:
        case OEChem::OEElemNo::K:
        case OEChem::OEElemNo::Mg:
        case OEChem::OEElemNo::Ca:
        case OEChem::OEElemNo::Mn:
        case OEChem::OEElemNo::Fe:
        case OEChem::OEElemNo::Co:
        case OEChem::OEElemNo::Ni:
        case OEChem::OEElemNo::Cu:
        case OEChem::OEElemNo::Zn:
            return true;
        default:
            return false;
    }
}

double covalent_radius(unsigned int atomic_number) {
    const double radius = radius_or_nan(atomic_number);
    if (!std::isfinite(radius)) {
        throw std::out_of_range("no covalent radius for atomic number " +
                                std::to_string(atomic_number));
    }
    return radius;
}

DonorType donor_type(const OEChem::OEAtomBase* atom, unsigned int metal_atomic_number) {
    const std::string residue = trim(OEChem::OEAtomGetResidue(atom).GetName());
    const std::string name = trimmed_atom_name(atom);
    const unsigned int element = atom->GetAtomicNum();

    if (is_one_of(residue, WATER_RESIDUES) && element == OEChem::OEElemNo::O) {
        return DonorType::WATER_O;
    }
    if (is_one_of(residue, HEME_RESIDUES) && is_one_of(name, PORPHYRIN_NITROGENS)) {
        return DonorType::PORPHYRIN_N;
    }
    if (is_one_of(residue, CLUSTER_RESIDUES) && element == OEChem::OEElemNo::S) {
        return DonorType::CLUSTER_S;
    }
    // Only a standard residue's OXT is a protein carboxylate. On a ligand or
    // a non-standard residue it is OTHER, like every other atom there, so it
    // cannot count toward protein-donor rules such as the EF-hand loop.
    if (!is_standard_amino_acid(residue)) {
        return DonorType::OTHER;
    }
    if (name == "OXT") {
        return DonorType::CARBOXYLATE_O;
    }
    for (const SideChainRule& rule : SIDE_CHAIN_RULES) {
        if (residue == rule.residue && name == rule.atom) {
            return rule.type;
        }
    }
    if (name == "O") {
        return DonorType::BACKBONE_O;
    }
    if (name == "N") {
        const bool binds_amide = metal_atomic_number == OEChem::OEElemNo::Cu ||
                                 metal_atomic_number == OEChem::OEElemNo::Ni;
        return binds_amide ? DonorType::BACKBONE_N : DonorType::IMPLAUSIBLE;
    }
    if (element == OEChem::OEElemNo::N || element == OEChem::OEElemNo::O ||
        element == OEChem::OEElemNo::S) {
        return DonorType::IMPLAUSIBLE;
    }
    return DonorType::OTHER;
}

SiteSearch find_sites(const OEChem::OEMolBase& mol, double ligand_distance_threshold) {
    if (!std::isfinite(ligand_distance_threshold)) {
        throw std::invalid_argument("ligand_distance_threshold must be finite");
    }
    // MetalCoord's scales, computed as it computes them (np.floor, np.round).
    const double alpha = std::floor((1.0 + ligand_distance_threshold) * 10.0) / 10.0;
    double alpha1 = DEFINITE_SCALE;
    if (alpha1 > alpha - 0.1) {
        alpha1 = std::nearbyint((alpha - 0.2) * 10.0) / 10.0;
    }
    std::vector<double> scales;
    for (auto it = PRUNING_SCALES.rbegin(); it != PRUNING_SCALES.rend(); ++it) {
        if (*it < alpha && *it > alpha1) {
            scales.push_back(*it);
        }
    }

    // One grid over every heavy atom with finite coordinates serves every
    // metal, so the search stays local however many metals there are. Atoms
    // go in by index, so grid candidates come back in atom index order.
    std::vector<const OEChem::OEAtomBase*> by_index(mol.GetMaxAtomIdx(), nullptr);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        by_index[atom->GetIdx()] = atom;
    }
    std::vector<const OEChem::OEAtomBase*> atoms;
    std::vector<Vec> points;
    double max_radius = 0.0;
    for (const OEChem::OEAtomBase* atom : by_index) {
        if (atom == nullptr || atom->GetAtomicNum() == OEChem::OEElemNo::H) {
            continue;
        }
        const Vec xyz = vallis::chem::health::geometry::coordinates(mol, atom);
        if (!is_finite(xyz)) {
            continue;
        }
        atoms.push_back(atom);
        points.push_back(xyz);
        const double radius = radius_or_nan(atom->GetAtomicNum());
        if (std::isfinite(radius)) {
            max_radius = std::max(max_radius, radius);
        }
    }
    const double scale_reach = std::max(METAL_SCALE, alpha);
    const vallis::chem::health::geometry::NeighborGrid grid(points,
                                                            scale_reach * 2.0 * max_radius + 1.0);

    std::vector<std::pair<const OEChem::OEAtomBase*, const ResidueInfo*>> metals;
    const Context context(mol);
    for (const ResidueInfo& residue : context.GetResidues()) {
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            if (is_scoped_metal(atom->GetAtomicNum())) {
                metals.emplace_back(atom, &residue);
            }
        }
    }
    std::sort(metals.begin(), metals.end(),
              [](const auto& a, const auto& b) { return a.first->GetIdx() < b.first->GetIdx(); });

    SiteSearch search;
    for (const auto& [metal, residue] : metals) {
        const Vec center = vallis::chem::health::geometry::coordinates(mol, metal);
        if (!is_finite(center)) {
            continue;
        }
        SiteKind kind = SiteKind::ION;
        if (is_one_of(residue->name, HEME_RESIDUES)) {
            kind = SiteKind::HEME;
        } else if (is_one_of(residue->name, CLUSTER_RESIDUES)) {
            kind = SiteKind::IRON_SULFUR;
        } else if (!is_lone_atom(metal, *residue)) {
            ++search.n_skipped_cofactor;
            continue;
        }
        ++search.n_metals;

        const unsigned int metal_element = metal->GetAtomicNum();
        const double metal_radius = covalent_radius(metal_element);
        std::vector<Candidate> candidates;
        std::vector<const OEChem::OEAtomBase*> nearby_metals;
        for (const std::size_t index :
             grid.Candidates(center, scale_reach * (metal_radius + max_radius))) {
            const OEChem::OEAtomBase* atom = atoms[index];
            const double distance =
                vallis::chem::health::geometry::point_distance(center, points[index]);
            const double radius = radius_or_nan(atom->GetAtomicNum());
            if (atom == metal || distance < MIN_LIGAND_DISTANCE || !std::isfinite(radius)) {
                continue;
            }
            // Compare against scaled radius sums, as MetalCoord does, so that
            // boundary cases fall the same way.
            const double radius_sum = metal_radius + radius;
            if (atom->IsMetal()) {
                if (distance <= radius_sum * METAL_SCALE) {
                    nearby_metals.push_back(atom);
                }
            } else if (distance < radius_sum * alpha) {
                candidates.push_back(
                    {atom, distance, distance / radius_sum, distance <= radius_sum * alpha1});
            }
        }
        std::sort(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) {
            return a.distance != b.distance ? a.distance < b.distance
                                            : a.atom->GetIdx() < b.atom->GetIdx();
        });
        std::vector<const OEChem::OEAtomBase*> candidate_atoms;
        candidate_atoms.reserve(candidates.size());
        for (const Candidate& candidate : candidates) {
            candidate_atoms.push_back(candidate.atom);
        }
        std::vector<std::vector<double>> angles(candidates.size(),
                                                std::vector<double>(candidates.size(), 0.0));
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            for (std::size_t j = i + 1; j < candidates.size(); ++j) {
                angles[i][j] = vallis::chem::health::geometry::angle_degrees(
                    mol, candidate_atoms[i], metal, candidate_atoms[j]);
                angles[j][i] = angles[i][j];
            }
        }

        for (const char view : hbond::conformer_views({metal}, candidate_atoms)) {
            std::vector<std::size_t> n0;
            std::vector<std::size_t> n1;
            for (std::size_t i = 0; i < candidates.size(); ++i) {
                if (altlocs_compatible(view, alternate_location(candidates[i].atom))) {
                    (candidates[i].definite ? n0 : n1).push_back(i);
                }
            }
            for (const double scale : scales) {
                prune(n0, n1, candidates, angles, scale);
            }
            std::vector<std::size_t> kept(n0);
            kept.insert(kept.end(), n1.begin(), n1.end());
            std::sort(kept.begin(), kept.end());

            MetalSite site{metal, view, kind, {}, {}};
            for (const std::size_t i : kept) {
                const Candidate& candidate = candidates[i];
                site.ligands.push_back({candidate.atom, donor_type(candidate.atom, metal_element),
                                        candidate.distance, candidate.k});
            }
            for (const OEChem::OEAtomBase* other : nearby_metals) {
                if (altlocs_compatible(view, alternate_location(other))) {
                    site.metal_neighbors.push_back(other);
                }
            }
            search.sites.push_back(std::move(site));
        }
    }
    return search;
}

std::string site_label(const MetalSite& site) {
    const AtomRef metal_ref = make_atom_ref(site.metal);
    std::string label = residue_label(metal_ref) + " " + metal_ref.atom_name;
    if (site.view != ' ') {
        label += std::string(" (altloc ") + site.view + ")";
    }
    return label;
}

} // namespace vallis::bio::health::metal
