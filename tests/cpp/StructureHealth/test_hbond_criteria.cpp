#include <gtest/gtest.h>

#include "hbond/criteria.h"
#include "hbond/polar_atoms.h"
#include "test_helpers.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double PI = 3.14159265358979323846;

using hbond::BondStrength;
using Vec = std::array<double, 3>;

double radians(double degrees) { return degrees * PI / 180.0; }

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

/// The atom's type; throws when classify() gives none, so tests never read an empty optional.
hbond::PolarType typed(const OEChem::OEAtomBase* atom) {
    const auto type = hbond::classify(atom);
    if (!type) {
        throw std::runtime_error("atom has no hydrogen-bond type");
    }
    return *type;
}

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, int number, const Vec& xyz) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

Vec unit(const Vec& v) {
    const double norm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    return {v[0] / norm, v[1] / norm, v[2] / norm};
}

Vec minus(const Vec& a, const Vec& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

Vec along(const Vec& from, const Vec& direction, double length) {
    return {from[0] + length * direction[0], from[1] + length * direction[1],
            from[2] + length * direction[2]};
}

double angle_between(const Vec& u, const Vec& v) {
    const Vec a = unit(u);
    const Vec b = unit(v);
    return std::acos(std::clamp(a[0] * b[0] + a[1] * b[1] + a[2] * b[2], -1.0, 1.0)) * 180.0 / PI;
}

/// Rotate an xy-plane direction by degrees, turning away from `away_from`.
Vec rotate_away(const Vec& direction, double degrees, const Vec& away_from) {
    const double t = radians(degrees);
    const Vec plus{direction[0] * std::cos(t) - direction[1] * std::sin(t),
                   direction[0] * std::sin(t) + direction[1] * std::cos(t), 0.0};
    const Vec minus_turn{direction[0] * std::cos(t) + direction[1] * std::sin(t),
                         -direction[0] * std::sin(t) + direction[1] * std::cos(t), 0.0};
    return angle_between(plus, away_from) >= angle_between(minus_turn, away_from) ? plus
                                                                                  : minus_turn;
}

/// A water donor with an explicit hydrogen, and a backbone carbonyl O acceptor
/// with its carbon as the one AA. All in the xy plane.
struct Pair {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* donor;
    OEChem::OEAtomBase* acceptor;

    Pair(const Vec& d, const Vec& h, const Vec& a) {
        donor = add(mol, OEChem::OEElemNo::O, "O", "HOH", 1, d);
        OEChem::OEAtomBase* hydrogen = add(mol, OEChem::OEElemNo::H, "H1", "HOH", 1, h);
        mol.NewBond(donor, hydrogen, 1);
        acceptor = add(mol, OEChem::OEElemNo::O, "O", "GLY", 2, a);
    }

    OEChem::OEAtomBase* AddNeighbor(const Vec& xyz) {
        OEChem::OEAtomBase* atom = add(mol, OEChem::OEElemNo::C, "C", "GLY", 2, xyz);
        mol.NewBond(acceptor, atom, 1);
        return atom;
    }

    // The carbon straight behind A, so both AA angles are large.
    void AddNeighborBehind() {
        const Vec a = coords(mol, acceptor);
        AddNeighbor(along(a, unit(minus(a, coords(mol, donor))), 1.23));
    }

    BondStrength Strength(const hbond::HBondCriteria& criteria = {}) const {
        return hbond::hbond_strength(mol, donor, typed(donor), acceptor, typed(acceptor), criteria);
    }
};

} // namespace

TEST(HBondCriteria, ConformerViews) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* blank = add(mol, OEChem::OEElemNo::O, "O", "ALA", 1, {0, 0, 0});
    OEChem::OEAtomBase* a = add(mol, OEChem::OEElemNo::O, "O", "ALA", 2, {0, 0, 0});
    OEChem::OEAtomBase* b = add(mol, OEChem::OEElemNo::O, "O", "ALA", 3, {0, 0, 0});
    OEChem::OEAtomBase* b2 = add(mol, OEChem::OEElemNo::O, "O", "ALA", 4, {0, 0, 0});
    set_altloc(a, 'A');
    set_altloc(b, 'B');
    set_altloc(b2, 'B');
    EXPECT_EQ(hbond::conformer_views({blank}, {}), std::vector<char>{' '});
    EXPECT_EQ(hbond::conformer_views({blank}, {blank}), std::vector<char>{' '});
    EXPECT_EQ(hbond::conformer_views({blank}, {b, a, b2}), (std::vector<char>{'A', 'B'}));
    EXPECT_EQ(hbond::conformer_views({a, blank}, {b}), std::vector<char>{'A'});
    EXPECT_EQ(hbond::conformer_views({b, b2}, {a}), std::vector<char>{'B'});
    EXPECT_TRUE(hbond::conformer_views({a, b}, {}).empty());
}

TEST(HBondCriteria, DonorAcceptorDistanceLimit) {
    for (const auto& [distance, expected] : std::vector<std::pair<double, BondStrength>>{
             {3.899, BondStrength::STANDARD}, {3.901, BondStrength::NONE}}) {
        SCOPED_TRACE(distance);
        // H...A 2.4 either way: only D...A changes.
        Pair pair({0, 0, 0}, {distance - 2.4, 0, 0}, {distance, 0, 0});
        pair.AddNeighborBehind();
        EXPECT_EQ(pair.Strength(), expected);
    }
}

TEST(HBondCriteria, HydrogenAcceptorLimitsOfBothSets) {
    // D at the origin, A at 3.4 A, H 1.0 A from D and turned off the axis so
    // that H...A takes the wanted value; D-H...A stays above 90 degrees.
    const Vec d{0, 0, 0};
    const Vec a{3.4, 0, 0};
    for (const auto& [ha, expected] :
         std::vector<std::pair<double, BondStrength>>{{2.499, BondStrength::STANDARD},
                                                      {2.501, BondStrength::WEAK},
                                                      {2.999, BondStrength::WEAK},
                                                      {3.001, BondStrength::NONE}}) {
        SCOPED_TRACE(ha);
        const double cosine = (1.0 + 3.4 * 3.4 - ha * ha) / (2.0 * 3.4);
        const Vec h{cosine, std::sqrt(1.0 - cosine * cosine), 0.0};
        Pair pair(d, h, a);
        pair.AddNeighborBehind();
        ASSERT_GT(angle_between(minus(d, h), minus(a, h)), 90.0);
        EXPECT_EQ(pair.Strength(), expected);
    }
}

TEST(HBondCriteria, DonorHydrogenAcceptorAngleLimitsOfBothSets) {
    // H at the origin, D 1 A along -x, A 2 A away at the wanted D-H...A angle.
    const Vec h{0, 0, 0};
    const Vec d{-1, 0, 0};
    for (const auto& [angle, expected] :
         std::vector<std::pair<double, BondStrength>>{{90.1, BondStrength::STANDARD},
                                                      {89.9, BondStrength::WEAK},
                                                      {60.1, BondStrength::WEAK},
                                                      {59.9, BondStrength::NONE}}) {
        SCOPED_TRACE(angle);
        const double phi = radians(180.0 - angle);
        const Vec a{2.0 * std::cos(phi), 2.0 * std::sin(phi), 0.0};
        Pair pair(d, h, a);
        // AA straight away from H, so the AA angles stay large.
        pair.AddNeighbor(along(a, unit(minus(a, h)), 1.23));
        EXPECT_EQ(pair.Strength(), expected);
    }
}

TEST(HBondCriteria, AcceptorAngleLimitsOfBothSets) {
    // H is off the D-A line, so D-A-AA and H-A-AA differ by about 18 degrees;
    // turning AA away from the other arm makes the named angle the smaller one.
    const Vec d{0, 0, 0};
    const Vec h{0.6, 0.8, 0};
    const Vec a{2.5, 0.8, 0};
    for (const bool d_a_aa : {true, false}) {
        for (const auto& [angle, expected] :
             std::vector<std::pair<double, BondStrength>>{{90.1, BondStrength::STANDARD},
                                                          {89.9, BondStrength::WEAK},
                                                          {60.1, BondStrength::WEAK},
                                                          {59.9, BondStrength::NONE}}) {
            SCOPED_TRACE(std::string(d_a_aa ? "D-A-AA " : "H-A-AA ") + std::to_string(angle));
            const Vec arm = unit(minus(d_a_aa ? d : h, a));
            const Vec other = unit(minus(d_a_aa ? h : d, a));
            const Vec direction = rotate_away(arm, angle, other);
            Pair pair(d, h, a);
            pair.AddNeighbor(along(a, direction, 1.23));
            ASSERT_GT(angle_between(direction, other), angle);
            EXPECT_EQ(pair.Strength(), expected);
        }
    }
}

TEST(HBondCriteria, AcceptorWithoutHeavyNeighborsSkipsTheAcceptorAngles) {
    Pair pair({0, 0, 0}, {1, 0, 0}, {2.8, 0, 0});
    EXPECT_EQ(pair.Strength(), BondStrength::STANDARD);
    // An AA folded back toward the donor fails both sets.
    pair.AddNeighbor({2.0, 0.3, 0});
    EXPECT_EQ(pair.Strength(), BondStrength::NONE);
}

TEST(HBondCriteria, RolesMustMatch) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nz = add(mol, OEChem::OEElemNo::N, "NZ", "LYS", 1, {0, 0, 0});
    OEChem::OEAtomBase* nd2 = add(mol, OEChem::OEElemNo::N, "ND2", "ASN", 2, {2.9, 0, 0});
    OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 3, {0, 2.9, 0});
    // Two donors.
    EXPECT_EQ(hbond::hbond_strength(mol, nz, typed(nz), nd2, typed(nd2), {}), BondStrength::NONE);
    // A donor-only atom cannot accept.
    EXPECT_EQ(hbond::hbond_strength(mol, water, typed(water), nz, typed(nz), {}),
              BondStrength::NONE);
    // The water accepts from NZ, whose hydrogen is on the line without its CE.
    EXPECT_EQ(hbond::hbond_strength(mol, nz, typed(nz), water, typed(water), {}),
              BondStrength::STANDARD);
}

TEST(HBondCriteria, HistidineAcceptsOnlyInViewsWhereItIsAnAcceptor) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nd1 = add(mol, OEChem::OEElemNo::N, "ND1", "HIS", 1, {-2.2, 0, 0});
    OEChem::OEAtomBase* ce1 = add(mol, OEChem::OEElemNo::C, "CE1", "HIS", 1, {-1.1, -0.8, 0});
    OEChem::OEAtomBase* ne2 = add(mol, OEChem::OEElemNo::N, "NE2", "HIS", 1, {0, 0, 0});
    mol.NewBond(nd1, ce1, 1);
    mol.NewBond(ce1, ne2, 1);
    OEChem::OEAtomBase* he2 = add(mol, OEChem::OEElemNo::H, "HE2", "HIS", 1, {0.5, -0.86, 0});
    mol.NewBond(ne2, he2, 1);
    OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 2, {0, 2.9, 0});
    const auto strength = [&]() {
        return hbond::hbond_strength(mol, water, typed(water), ne2, typed(ne2), {});
    };
    // HE2 on NE2 in every view: NE2 donates only.
    EXPECT_EQ(strength(), BondStrength::NONE);
    // HE2 in conformer B and HD1 in conformer A: NE2 accepts in view A.
    set_altloc(he2, 'B');
    OEChem::OEAtomBase* hd1 = add(mol, OEChem::OEElemNo::H, "HD1", "HIS", 1, {-2.7, 0.86, 0});
    mol.NewBond(nd1, hd1, 1);
    set_altloc(hd1, 'A');
    EXPECT_EQ(strength(), BondStrength::STANDARD);
}

TEST(HBondCriteria, ExplicitHydrogensTakePrecedenceUnlessFromAnotherConformer) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* og = add(mol, OEChem::OEElemNo::O, "OG", "SER", 1, {0, 0, 0});
    OEChem::OEAtomBase* cb = add(mol, OEChem::OEElemNo::C, "CB", "SER", 1, {-1.43, 0, 0});
    mol.NewBond(og, cb, 1);
    OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 2, {0.9, 2.7, 0});
    const auto strength = [&]() {
        return hbond::hbond_strength(mol, og, typed(og), water, typed(water), {});
    };
    // The calculated hydrogen turns toward the water.
    EXPECT_EQ(strength(), BondStrength::STANDARD);
    // An explicit hydrogen pointing away replaces it.
    OEChem::OEAtomBase* hg = add(mol, OEChem::OEElemNo::H, "HG", "SER", 1, {0.33, -0.94, 0});
    mol.NewBond(og, hg, 1);
    EXPECT_EQ(strength(), BondStrength::NONE);
    // The same hydrogen in conformer B, with the pair in conformer A: ignored.
    set_altloc(hg, 'B');
    set_altloc(og, 'A');
    set_altloc(cb, 'A');
    EXPECT_EQ(strength(), BondStrength::STANDARD);
}

TEST(HBondCriteria, DefiningAtomsAndAcceptorNeighborsFromAnotherConformerAreIgnored) {
    {
        // TRP NE1 whose bisector points away from the water; CE2 in conformer B.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", 1, {0, 0, 0});
        OEChem::OEAtomBase* cd1 = add(mol, OEChem::OEElemNo::C, "CD1", "TRP", 1, {-1.0, 1.0, 0});
        OEChem::OEAtomBase* ce2 = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", 1, {-1.0, -1.0, 0});
        mol.NewBond(ne1, cd1, 1);
        mol.NewBond(ne1, ce2, 1);
        OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 2, {-2.9, 0, 0});
        const auto strength = [&]() {
            return hbond::hbond_strength(mol, ne1, typed(ne1), water, typed(water), {});
        };
        EXPECT_EQ(strength(), BondStrength::NONE);
        set_altloc(ce2, 'B');
        set_altloc(ne1, 'A');
        // In view A the rule lacks CE2, so the hydrogen goes on the N...O line.
        EXPECT_EQ(strength(), BondStrength::STANDARD);
    }
    {
        // An AA folded toward the donor, in conformer B; the pair is in A.
        Pair pair({0, 0, 0}, {1, 0, 0}, {2.8, 0, 0});
        OEChem::OEAtomBase* bad = pair.AddNeighbor({2.0, 0.3, 0});
        EXPECT_EQ(pair.Strength(), BondStrength::NONE);
        set_altloc(bad, 'B');
        set_altloc(pair.acceptor, 'A');
        EXPECT_EQ(pair.Strength(), BondStrength::STANDARD);
    }
}

TEST(HBondCriteria, BlankPairIsTestedOncePerConformerOfItsDependencies) {
    {
        // Acceptor neighbor in conformers A (folded back) and B (behind).
        Pair pair({0, 0, 0}, {1, 0, 0}, {2.8, 0, 0});
        OEChem::OEAtomBase* bad = pair.AddNeighbor({2.0, 0.3, 0});
        OEChem::OEAtomBase* good = pair.AddNeighbor({4.0, 0.2, 0});
        set_altloc(bad, 'A');
        set_altloc(good, 'B');
        EXPECT_EQ(pair.Strength(), BondStrength::STANDARD);
        // Both conformers folded back: never tested with neither neighbor.
        set_coords(pair.mol, good, {2.0, -0.3, 0});
        EXPECT_EQ(pair.Strength(), BondStrength::NONE);
    }
    {
        // Donor defining atoms in conformers: CE2 in A points the bisector away,
        // CE2 in B points it at the water.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", 1, {0, 0, 0});
        OEChem::OEAtomBase* cd1 = add(mol, OEChem::OEElemNo::C, "CD1", "TRP", 1, {-1.0, 1.0, 0});
        OEChem::OEAtomBase* ce2_a = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", 1, {1.0, 1.0, 0});
        OEChem::OEAtomBase* ce2_b = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", 1, {-1.0, -1.0, 0});
        mol.NewBond(ne1, cd1, 1);
        mol.NewBond(ne1, ce2_a, 1);
        mol.NewBond(ne1, ce2_b, 1);
        set_altloc(ce2_a, 'A');
        set_altloc(ce2_b, 'B');
        OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 2, {2.9, 0, 0});
        const auto strength = [&]() {
            return hbond::hbond_strength(mol, ne1, typed(ne1), water, typed(water), {});
        };
        EXPECT_EQ(strength(), BondStrength::STANDARD);
        set_coords(mol, ce2_b, {1.0, 1.0, 0});
        EXPECT_EQ(strength(), BondStrength::NONE);
    }
}

TEST(HBondCriteria, MetalsSatisfyAcceptorsWithinTheirDistance) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* o = add(mol, OEChem::OEElemNo::O, "OD1", "ASP", 1, {0, 0, 0});
    OEChem::OEAtomBase* zn = add(mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 2, {2.1, 0, 0});
    OEChem::OEAtomBase* nz = add(mol, OEChem::OEElemNo::N, "NZ", "LYS", 3, {0, 2.1, 0});
    const auto type = typed(o);
    EXPECT_TRUE(hbond::metal_satisfies(mol, o, type, zn, 2.8));
    EXPECT_FALSE(hbond::metal_satisfies(mol, o, type, zn, 2.0));
    // A bond between them changes nothing.
    mol.NewBond(o, zn, 1);
    EXPECT_TRUE(hbond::metal_satisfies(mol, o, type, zn, 2.8));
    // A donor-only atom is not satisfied by a metal.
    EXPECT_FALSE(hbond::metal_satisfies(mol, nz, typed(nz), zn, 2.8));
    // A metal in another conformer does not count.
    set_altloc(o, 'A');
    set_altloc(zn, 'B');
    EXPECT_FALSE(hbond::metal_satisfies(mol, o, type, zn, 2.8));
}

} // namespace Vallis::StructureHealth::test
