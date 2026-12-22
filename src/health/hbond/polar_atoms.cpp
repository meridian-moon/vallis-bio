#include "hbond/polar_atoms.h"

#include "vallis/chem/health/detail/common.h"
#include "vallis/chem/health/detail/measure.h"

#include <array>
#include <cmath>
#include <cstring>

namespace vallis::bio::health::hbond {

using namespace vallis::chem::health;

namespace {

constexpr double HYDROGEN_DISTANCE = 1.0;
constexpr double DEGENERATE_LENGTH = 1e-6;
constexpr double PI = 3.14159265358979323846;

using Vec = std::array<double, 3>;

struct NameRule {
    const char* residue; // "*" matches every standard residue.
    const char* atom;
    unsigned roles;
    Placement placement;
    const char* first;
    const char* second;
    double planar_angle;
    bool planar_single;
    bool donates_with_hydrogen;
    bool histidine_ring;
};

// The spec's roles table, with each donor's placement rule and defining atoms.
constexpr std::array<NameRule, 21> NAME_RULES{{
    {"*", "N", DONOR, Placement::FIXED_ONE, "C", "CA", 0.0, false, false, false},
    {"*", "O", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"*", "OXT", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"SER", "OG", DONOR_AND_ACCEPTOR, Placement::ROTATABLE, "CB", "", 0.0, false, false, false},
    {"THR", "OG1", DONOR_AND_ACCEPTOR, Placement::ROTATABLE, "CB", "", 0.0, false, false, false},
    {"TYR", "OH", DONOR_AND_ACCEPTOR, Placement::PLANAR, "CZ", "CE1", 110.0, true, false, false},
    {"ASN", "OD1", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"ASN", "ND2", DONOR, Placement::PLANAR, "CG", "OD1", 120.0, false, false, false},
    {"GLN", "OE1", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"GLN", "NE2", DONOR, Placement::PLANAR, "CD", "OE1", 120.0, false, false, false},
    {"ASP", "OD1", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"ASP", "OD2", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"GLU", "OE1", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"GLU", "OE2", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"LYS", "NZ", DONOR, Placement::ROTATABLE, "CE", "", 0.0, false, false, false},
    {"ARG", "NE", DONOR, Placement::FIXED_ONE, "CD", "CZ", 0.0, false, false, false},
    {"ARG", "NH1", DONOR, Placement::PLANAR, "CZ", "NE", 120.0, false, false, false},
    {"ARG", "NH2", DONOR, Placement::PLANAR, "CZ", "NE", 120.0, false, false, false},
    {"TRP", "NE1", DONOR, Placement::FIXED_ONE, "CD1", "CE2", 0.0, false, false, false},
    {"HIS", "ND1", DONOR_AND_ACCEPTOR, Placement::FIXED_ONE, "CG", "CE1", 0.0, false, false, true},
    {"HIS", "NE2", DONOR_AND_ACCEPTOR, Placement::FIXED_ONE, "CD2", "CE1", 0.0, false, false, true},
}};

Vec subtract(const Vec& a, const Vec& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Vec add(const Vec& a, const Vec& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
Vec scale(const Vec& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
double dot(const Vec& a, const Vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec cross(const Vec& a, const Vec& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double length(const Vec& a) { return std::sqrt(dot(a, a)); }

// unit(v), or nothing when v is too short to have a direction.
std::optional<Vec> unit(const Vec& v) {
    const double norm = length(v);
    if (!std::isfinite(norm) || norm < DEGENERATE_LENGTH) {
        return std::nullopt;
    }
    return scale(v, 1.0 / norm);
}

double radians(double degrees) { return degrees * PI / 180.0; }

bool is_finite(const Vec& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

bool is_hydrogen(const OEChem::OEAtomBase* atom) {
    return atom->GetAtomicNum() == OEChem::OEElemNo::H;
}

std::vector<const OEChem::OEAtomBase*> bonded_named(const OEChem::OEAtomBase* atom,
                                                    const std::string& name) {
    std::vector<const OEChem::OEAtomBase*> found;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = atom->GetAtoms(); nbr; ++nbr) {
        if (trimmed_atom_name(nbr) == name) {
            found.push_back(nbr);
        }
    }
    return found;
}

std::vector<const OEChem::OEAtomBase*> bonded_hydrogens(const OEChem::OEAtomBase* atom) {
    std::vector<const OEChem::OEAtomBase*> found;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = atom->GetAtoms(); nbr; ++nbr) {
        if (is_hydrogen(nbr)) {
            found.push_back(nbr);
        }
    }
    return found;
}

// The first atom of a list that is available in the view with finite coordinates.
std::optional<Vec> position_in_view(const OEChem::OEMolBase& mol,
                                    const std::vector<const OEChem::OEAtomBase*>& atoms,
                                    char view) {
    for (const OEChem::OEAtomBase* atom : atoms) {
        if (!available_in_view(atom, view)) {
            continue;
        }
        const Vec xyz = vallis::chem::health::geometry::coordinates(mol, atom);
        if (is_finite(xyz)) {
            return xyz;
        }
    }
    return std::nullopt;
}

bool has_hydrogen_in_view(const OEChem::OEAtomBase* atom, char view) {
    for (const OEChem::OEAtomBase* hydrogen : bonded_hydrogens(atom)) {
        if (available_in_view(hydrogen, view)) {
            return true;
        }
    }
    return false;
}

// The other ring nitrogen of a HIS, reached through CE1, all conformer copies.
std::vector<const OEChem::OEAtomBase*> other_ring_nitrogens(const OEChem::OEAtomBase* atom) {
    const std::string other = trimmed_atom_name(atom) == "ND1" ? "NE2" : "ND1";
    std::vector<const OEChem::OEAtomBase*> found;
    for (const OEChem::OEAtomBase* ce1 : bonded_named(atom, "CE1")) {
        for (const OEChem::OEAtomBase* nitrogen : bonded_named(ce1, other)) {
            found.push_back(nitrogen);
        }
    }
    return found;
}

std::optional<Vec> fixed_one(const Vec& d, const Vec& x1, const Vec& x2, bool backbone) {
    const auto u1 = unit(subtract(d, x1));
    const auto u2 = unit(subtract(d, x2));
    if (!u1 || !u2) {
        return std::nullopt;
    }
    const auto b = unit(add(*u1, *u2));
    if (!b) {
        return std::nullopt;
    }
    if (!backbone) {
        return add(d, scale(*b, HYDROGEN_DISTANCE));
    }
    // From the C side toward the CA side, in the plane: rotating the bisector
    // 2 degrees this way makes C-N-H exceed CA-N-H by 4 degrees.
    const auto q = unit(subtract(*u1, *u2));
    if (!q) {
        return std::nullopt;
    }
    const Vec direction = add(scale(*b, std::cos(radians(2.0))), scale(*q, std::sin(radians(2.0))));
    return add(d, scale(direction, HYDROGEN_DISTANCE));
}

std::vector<Vec> planar(const Vec& d, const Vec& c, const Vec& r, double angle, bool single,
                        const Vec& acceptor) {
    const auto a = unit(subtract(d, c));
    if (!a) {
        return {};
    }
    const Vec rc = subtract(r, c);
    const auto p = unit(subtract(rc, scale(*a, dot(rc, *a))));
    if (!p) {
        return {};
    }
    const double tilt = radians(180.0 - angle);
    const Vec along = scale(*a, std::cos(tilt));
    const Vec across = scale(*p, std::sin(tilt));
    const Vec first = add(d, scale(add(along, across), HYDROGEN_DISTANCE));
    const Vec second = add(d, scale(subtract(along, across), HYDROGEN_DISTANCE));
    if (!single) {
        return {first, second};
    }
    const double to_first = length(subtract(first, acceptor));
    const double to_second = length(subtract(second, acceptor));
    return {to_second < to_first ? second : first};
}

std::optional<Vec> rotatable(const Vec& d, const Vec& x, const Vec& acceptor) {
    const auto a = unit(subtract(d, x));
    if (!a) {
        return std::nullopt;
    }
    const Vec ad = subtract(acceptor, d);
    auto w = unit(subtract(ad, scale(*a, dot(ad, *a))));
    if (!w) {
        // The acceptor is on the D-X axis: every point of the cone is equally
        // close, so take a fixed perpendicular built from the coordinate axis
        // least aligned with a.
        std::size_t axis = 0;
        for (std::size_t i = 1; i < 3; ++i) {
            if (std::fabs((*a)[i]) < std::fabs((*a)[axis])) {
                axis = i;
            }
        }
        Vec e{0.0, 0.0, 0.0};
        e[axis] = 1.0;
        w = unit(cross(*a, e));
        if (!w) {
            return std::nullopt;
        }
    }
    const double tilt = radians(70.0);
    const Vec direction = add(scale(*a, std::cos(tilt)), scale(*w, std::sin(tilt)));
    return add(d, scale(direction, HYDROGEN_DISTANCE));
}

} // namespace

std::optional<PolarType> classify(const OEChem::OEAtomBase* atom) {
    const unsigned int element = atom->GetAtomicNum();
    if (element != OEChem::OEElemNo::N && element != OEChem::OEElemNo::O) {
        return std::nullopt;
    }
    const std::string residue = trim(OEChem::OEAtomGetResidue(atom).GetName());
    const std::string name = trimmed_atom_name(atom);
    if (!is_standard_amino_acid(residue)) {
        PolarType type;
        type.base_roles = DONOR_AND_ACCEPTOR;
        return type;
    }
    for (const NameRule& rule : NAME_RULES) {
        if (name != rule.atom || (std::strcmp(rule.residue, "*") != 0 && residue != rule.residue)) {
            continue;
        }
        if (name == "N" && residue == "PRO") {
            return std::nullopt;
        }
        PolarType type;
        type.base_roles = rule.roles;
        type.assessed = true;
        type.histidine_ring = rule.histidine_ring;
        type.donates_with_hydrogen = rule.donates_with_hydrogen;
        type.placement = rule.placement;
        type.first_name = rule.first;
        type.second_name = rule.second;
        type.planar_angle = rule.planar_angle;
        type.planar_single = rule.planar_single;
        if (name == "N") {
            type.backbone_nitrogen = true;
            if (bonded_named(atom, "C").empty()) {
                // The N terminus: NH3+, rotatable about N-CA.
                type.backbone_nitrogen = false;
                type.placement = Placement::ROTATABLE;
                type.first_name = "CA";
                type.second_name = "";
            }
        }
        return type;
    }
    return std::nullopt;
}

bool available_in_view(const OEChem::OEAtomBase* atom, char view) {
    const char code = alternate_location(atom);
    return is_blank_altloc(code) || (!is_blank_altloc(view) && code == view);
}

unsigned roles_in_view(const OEChem::OEAtomBase* atom, const PolarType& type, char view) {
    unsigned roles = type.base_roles;
    if (type.histidine_ring) {
        const bool own = has_hydrogen_in_view(atom, view);
        bool other = false;
        for (const OEChem::OEAtomBase* nitrogen : other_ring_nitrogens(atom)) {
            if (available_in_view(nitrogen, view) && has_hydrogen_in_view(nitrogen, view)) {
                other = true;
            }
        }
        if (own) {
            roles = DONOR;
        } else if (other) {
            roles = ACCEPTOR;
        } else {
            roles = DONOR_AND_ACCEPTOR;
        }
    }
    if (type.donates_with_hydrogen && has_hydrogen_in_view(atom, view)) {
        roles |= DONOR;
    }
    return roles;
}

std::vector<const OEChem::OEAtomBase*> role_dependencies(const OEChem::OEAtomBase* atom,
                                                         const PolarType& type) {
    std::vector<const OEChem::OEAtomBase*> found;
    if (!type.histidine_ring && !type.donates_with_hydrogen) {
        return found;
    }
    found = bonded_hydrogens(atom);
    if (type.histidine_ring) {
        for (const OEChem::OEAtomBase* nitrogen : other_ring_nitrogens(atom)) {
            found.push_back(nitrogen);
            for (const OEChem::OEAtomBase* hydrogen : bonded_hydrogens(nitrogen)) {
                found.push_back(hydrogen);
            }
        }
    }
    return found;
}

std::vector<const OEChem::OEAtomBase*> defining_atoms(const OEChem::OEAtomBase* donor,
                                                      const PolarType& type) {
    std::vector<const OEChem::OEAtomBase*> found;
    if (type.placement == Placement::LINE) {
        return found;
    }
    found = bonded_named(donor, type.first_name);
    if (type.placement == Placement::FIXED_ONE) {
        for (const OEChem::OEAtomBase* atom : bonded_named(donor, type.second_name)) {
            found.push_back(atom);
        }
    } else if (type.placement == Placement::PLANAR) {
        const std::vector<const OEChem::OEAtomBase*> carbons = found;
        for (const OEChem::OEAtomBase* carbon : carbons) {
            for (const OEChem::OEAtomBase* atom : bonded_named(carbon, type.second_name)) {
                found.push_back(atom);
            }
        }
    }
    return found;
}

std::vector<const OEChem::OEAtomBase*> explicit_hydrogens(const OEChem::OEMolBase& mol,
                                                          const OEChem::OEAtomBase* donor,
                                                          char view) {
    std::vector<const OEChem::OEAtomBase*> found;
    for (const OEChem::OEAtomBase* hydrogen : bonded_hydrogens(donor)) {
        if (available_in_view(hydrogen, view) &&
            is_finite(vallis::chem::health::geometry::coordinates(mol, hydrogen))) {
            found.push_back(hydrogen);
        }
    }
    return found;
}

std::vector<Vec> calculated_hydrogens(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* donor,
                                      const PolarType& type, char view, const Vec& acceptor) {
    const Vec d = vallis::chem::health::geometry::coordinates(mol, donor);
    if (type.placement == Placement::FIXED_ONE) {
        const auto x1 = position_in_view(mol, bonded_named(donor, type.first_name), view);
        const auto x2 = position_in_view(mol, bonded_named(donor, type.second_name), view);
        if (x1 && x2) {
            if (const auto h = fixed_one(d, *x1, *x2, type.backbone_nitrogen)) {
                return {*h};
            }
        }
    } else if (type.placement == Placement::PLANAR) {
        // C and the R bonded to that same C, both in the view.
        for (const OEChem::OEAtomBase* carbon : bonded_named(donor, type.first_name)) {
            if (!available_in_view(carbon, view)) {
                continue;
            }
            const Vec c = vallis::chem::health::geometry::coordinates(mol, carbon);
            const auto r = position_in_view(mol, bonded_named(carbon, type.second_name), view);
            if (!is_finite(c) || !r) {
                continue;
            }
            std::vector<Vec> positions =
                planar(d, c, *r, type.planar_angle, type.planar_single, acceptor);
            if (!positions.empty()) {
                return positions;
            }
            break;
        }
    } else if (type.placement == Placement::ROTATABLE) {
        const auto x = position_in_view(mol, bonded_named(donor, type.first_name), view);
        if (x) {
            if (const auto h = rotatable(d, *x, acceptor)) {
                return {*h};
            }
        }
    }
    const auto toward = unit(subtract(acceptor, d));
    if (!toward) {
        return {};
    }
    return {add(d, scale(*toward, HYDROGEN_DISTANCE))};
}

std::vector<Vec> donor_hydrogens(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* donor,
                                 const PolarType& type, char view, const Vec& acceptor) {
    const std::vector<const OEChem::OEAtomBase*> hydrogens = explicit_hydrogens(mol, donor, view);
    if (hydrogens.empty()) {
        return calculated_hydrogens(mol, donor, type, view, acceptor);
    }
    std::vector<Vec> positions;
    positions.reserve(hydrogens.size());
    for (const OEChem::OEAtomBase* hydrogen : hydrogens) {
        positions.push_back(vallis::chem::health::geometry::coordinates(mol, hydrogen));
    }
    return positions;
}

} // namespace vallis::bio::health::hbond
