#include "hbond/criteria.h"

#include "vallis/chem/health/detail/common.h"
#include "vallis/chem/health/detail/measure.h"

#include <array>
#include <cmath>
#include <optional>
#include <set>

namespace vallis::bio::health::hbond {

using namespace vallis::chem::health;

namespace {

using Vec = std::array<double, 3>;

constexpr double PI = 3.14159265358979323846;

bool is_finite(const Vec& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

// The angle a-b-c in degrees, or nothing when it is undefined.
std::optional<double> angle_at(const Vec& a, const Vec& b, const Vec& c) {
    if (!vallis::chem::health::geometry::angle_defined(a, b, c)) {
        return std::nullopt;
    }
    const Vec u{a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    const Vec v{c[0] - b[0], c[1] - b[1], c[2] - b[2]};
    const Vec w{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
    const double sine = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    const double cosine = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    return std::atan2(sine, cosine) * 180.0 / PI;
}

bool at_least(const std::optional<double>& angle, double limit) {
    return angle && meets_threshold(*angle, limit);
}

std::vector<Vec> acceptor_neighbors(const OEChem::OEMolBase& mol,
                                    const OEChem::OEAtomBase* acceptor, char view) {
    std::vector<Vec> found;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = acceptor->GetAtoms(); nbr; ++nbr) {
        if (nbr->GetAtomicNum() == OEChem::OEElemNo::H || !available_in_view(nbr, view)) {
            continue;
        }
        const Vec xyz = vallis::chem::health::geometry::coordinates(mol, nbr);
        if (is_finite(xyz)) {
            found.push_back(xyz);
        }
    }
    return found;
}

bool passes(const Vec& d, const Vec& h, const Vec& a, const std::vector<Vec>& neighbors,
            const HBondLimits& limits) {
    if (!meets_threshold(limits.max_hydrogen_acceptor,
                         vallis::chem::health::geometry::point_distance(h, a)) ||
        !at_least(angle_at(d, h, a), limits.min_angle)) {
        return false;
    }
    for (const Vec& aa : neighbors) {
        if (!at_least(angle_at(d, a, aa), limits.min_angle) ||
            !at_least(angle_at(h, a, aa), limits.min_angle)) {
            return false;
        }
    }
    return true;
}

void append(std::vector<const OEChem::OEAtomBase*>& to,
            const std::vector<const OEChem::OEAtomBase*>& from) {
    to.insert(to.end(), from.begin(), from.end());
}

} // namespace

std::vector<char> conformer_views(const std::vector<const OEChem::OEAtomBase*>& anchors,
                                  const std::vector<const OEChem::OEAtomBase*>& dependencies) {
    char fixed = ' ';
    for (const OEChem::OEAtomBase* anchor : anchors) {
        const char code = alternate_location(anchor);
        if (is_blank_altloc(code)) {
            continue;
        }
        if (!is_blank_altloc(fixed) && code != fixed) {
            return {};
        }
        fixed = code;
    }
    if (!is_blank_altloc(fixed)) {
        return {fixed};
    }
    std::set<char> codes;
    for (const OEChem::OEAtomBase* atom : dependencies) {
        const char code = alternate_location(atom);
        if (!is_blank_altloc(code)) {
            codes.insert(code);
        }
    }
    if (codes.empty()) {
        return {' '};
    }
    return {codes.begin(), codes.end()};
}

BondStrength hbond_strength(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* donor,
                            const PolarType& donor_type, const OEChem::OEAtomBase* acceptor,
                            const PolarType& acceptor_type, const HBondCriteria& criteria) {
    const Vec d = vallis::chem::health::geometry::coordinates(mol, donor);
    const Vec a = vallis::chem::health::geometry::coordinates(mol, acceptor);
    if (!is_finite(d) || !is_finite(a) ||
        !meets_threshold(criteria.max_donor_acceptor,
                         vallis::chem::health::geometry::point_distance(d, a))) {
        return BondStrength::NONE;
    }

    std::vector<const OEChem::OEAtomBase*> dependencies;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = donor->GetAtoms(); nbr; ++nbr) {
        if (nbr->GetAtomicNum() == OEChem::OEElemNo::H) {
            dependencies.push_back(nbr);
        }
    }
    append(dependencies, defining_atoms(donor, donor_type));
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = acceptor->GetAtoms(); nbr; ++nbr) {
        if (nbr->GetAtomicNum() != OEChem::OEElemNo::H) {
            dependencies.push_back(nbr);
        }
    }
    append(dependencies, role_dependencies(donor, donor_type));
    append(dependencies, role_dependencies(acceptor, acceptor_type));

    BondStrength best = BondStrength::NONE;
    for (const char view : conformer_views({donor, acceptor}, dependencies)) {
        if ((roles_in_view(donor, donor_type, view) & DONOR) == 0U ||
            (roles_in_view(acceptor, acceptor_type, view) & ACCEPTOR) == 0U) {
            continue;
        }
        const std::vector<Vec> neighbors = acceptor_neighbors(mol, acceptor, view);
        for (const Vec& h : donor_hydrogens(mol, donor, donor_type, view, a)) {
            if (passes(d, h, a, neighbors, criteria.standard)) {
                return BondStrength::STANDARD;
            }
            if (passes(d, h, a, neighbors, criteria.relaxed)) {
                best = BondStrength::WEAK;
            }
        }
    }
    return best;
}

bool metal_satisfies(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* acceptor,
                     const PolarType& acceptor_type, const OEChem::OEAtomBase* metal,
                     double max_distance) {
    const Vec a = vallis::chem::health::geometry::coordinates(mol, acceptor);
    const Vec m = vallis::chem::health::geometry::coordinates(mol, metal);
    if (!is_finite(a) || !is_finite(m) ||
        !meets_threshold(max_distance, vallis::chem::health::geometry::point_distance(a, m))) {
        return false;
    }
    for (const char view :
         conformer_views({acceptor, metal}, role_dependencies(acceptor, acceptor_type))) {
        if ((roles_in_view(acceptor, acceptor_type, view) & ACCEPTOR) != 0U) {
            return true;
        }
    }
    return false;
}

} // namespace vallis::bio::health::hbond
