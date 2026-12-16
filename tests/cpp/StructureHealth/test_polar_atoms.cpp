#include <gtest/gtest.h>

#include "hbond/polar_atoms.h"
#include "test_helpers.h"
#include "vallis/chem/MolHealth/detail/common.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double PI = 3.14159265358979323846;

using hbond::ACCEPTOR;
using hbond::DONOR;
using hbond::DONOR_AND_ACCEPTOR;
using hbond::Placement;
using Vec = std::array<double, 3>;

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
                        const std::string& residue, const Vec& xyz, int number = 1) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

void bond(OEChem::OEMolBase& mol, OEChem::OEAtomBase* a, OEChem::OEAtomBase* b) {
    mol.NewBond(a, b, 1);
}

double angle_at(const Vec& a, const Vec& b, const Vec& c) {
    const Vec u{a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    const Vec v{c[0] - b[0], c[1] - b[1], c[2] - b[2]};
    const double cosine = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) /
                          std::sqrt((u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) *
                                    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]));
    return std::acos(std::clamp(cosine, -1.0, 1.0)) * 180.0 / PI;
}

double distance(const Vec& a, const Vec& b) {
    return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                     (a[2] - b[2]) * (a[2] - b[2]));
}

void expect_vec_near(const Vec& actual, const Vec& expected, double tolerance = 1e-9) {
    EXPECT_NEAR(actual[0], expected[0], tolerance);
    EXPECT_NEAR(actual[1], expected[1], tolerance);
    EXPECT_NEAR(actual[2], expected[2], tolerance);
}

double radians(double degrees) { return degrees * PI / 180.0; }

/// A HIS ring fragment, ND1-CE1-NE2, with optional hydrogens.
struct HisRing {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nd1;
    OEChem::OEAtomBase* ce1;
    OEChem::OEAtomBase* ne2;

    HisRing() {
        nd1 = add(mol, OEChem::OEElemNo::N, "ND1", "HIS", {0.0, 0.0, 0.0});
        ce1 = add(mol, OEChem::OEElemNo::C, "CE1", "HIS", {1.1, 0.8, 0.0});
        ne2 = add(mol, OEChem::OEElemNo::N, "NE2", "HIS", {2.2, 0.0, 0.0});
        bond(mol, nd1, ce1);
        bond(mol, ce1, ne2);
    }

    OEChem::OEAtomBase* AddHydrogen(OEChem::OEAtomBase* to, const std::string& name) {
        OEChem::OEAtomBase* hydrogen = add(mol, OEChem::OEElemNo::H, name, "HIS", {0.0, -1.0, 0.0});
        bond(mol, to, hydrogen);
        return hydrogen;
    }
};

unsigned roles(const OEChem::OEAtomBase* atom, char view = ' ') {
    const auto type = hbond::classify(atom);
    return type ? hbond::roles_in_view(atom, *type, view) : hbond::NO_ROLE;
}

} // namespace

TEST(CommonHelpers, AlternateLocationsAndBondDistance) {
    OEChem::OEGraphMol mol;
    // A chain a-b-c-d-e: d is three bonds from a, e is four.
    std::vector<OEChem::OEAtomBase*> chain;
    for (int i = 0; i < 5; ++i) {
        chain.push_back(
            add(mol, OEChem::OEElemNo::C, "C" + std::to_string(i), "LIG", {1.5 * i, 0.0, 0.0}));
        if (i > 0) {
            bond(mol, chain[i - 1], chain[i]);
        }
    }
    EXPECT_TRUE(within_three_bonds(chain[0], chain[0]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[1]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[2]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[3]));
    EXPECT_TRUE(within_three_bonds(chain[3], chain[0]));
    EXPECT_FALSE(within_three_bonds(chain[0], chain[4]));

    set_altloc(chain[1], 'A');
    EXPECT_EQ(alternate_location(chain[1]), 'A');
    EXPECT_TRUE(is_blank_altloc(alternate_location(chain[0])));
    EXPECT_TRUE(is_blank_altloc(' '));
    EXPECT_TRUE(is_blank_altloc('\0'));
    EXPECT_FALSE(is_blank_altloc('A'));
    EXPECT_TRUE(altlocs_compatible(' ', 'A'));
    EXPECT_TRUE(altlocs_compatible('B', '\0'));
    EXPECT_TRUE(altlocs_compatible('A', 'A'));
    EXPECT_FALSE(altlocs_compatible('A', 'B'));
}

TEST(PolarAtoms, ClassifiesEveryRowOfTheRolesTable) {
    struct Row {
        const char* residue;
        const char* atom;
        unsigned int element;
        unsigned roles;
    };
    const std::vector<Row> rows{
        {"ALA", "N", OEChem::OEElemNo::N, DONOR},
        {"GLY", "O", OEChem::OEElemNo::O, ACCEPTOR},
        {"LEU", "OXT", OEChem::OEElemNo::O, ACCEPTOR},
        {"SER", "OG", OEChem::OEElemNo::O, DONOR_AND_ACCEPTOR},
        {"THR", "OG1", OEChem::OEElemNo::O, DONOR_AND_ACCEPTOR},
        {"TYR", "OH", OEChem::OEElemNo::O, DONOR_AND_ACCEPTOR},
        {"ASN", "OD1", OEChem::OEElemNo::O, ACCEPTOR},
        {"ASN", "ND2", OEChem::OEElemNo::N, DONOR},
        {"GLN", "OE1", OEChem::OEElemNo::O, ACCEPTOR},
        {"GLN", "NE2", OEChem::OEElemNo::N, DONOR},
        {"ASP", "OD1", OEChem::OEElemNo::O, ACCEPTOR},
        {"ASP", "OD2", OEChem::OEElemNo::O, ACCEPTOR},
        {"GLU", "OE1", OEChem::OEElemNo::O, ACCEPTOR},
        {"GLU", "OE2", OEChem::OEElemNo::O, ACCEPTOR},
        {"LYS", "NZ", OEChem::OEElemNo::N, DONOR},
        {"ARG", "NE", OEChem::OEElemNo::N, DONOR},
        {"ARG", "NH1", OEChem::OEElemNo::N, DONOR},
        {"ARG", "NH2", OEChem::OEElemNo::N, DONOR},
        {"TRP", "NE1", OEChem::OEElemNo::N, DONOR},
        {"HIS", "ND1", OEChem::OEElemNo::N, DONOR_AND_ACCEPTOR},
        {"HIS", "NE2", OEChem::OEElemNo::N, DONOR_AND_ACCEPTOR},
    };
    for (const Row& row : rows) {
        SCOPED_TRACE(std::string(row.residue) + " " + row.atom);
        OEChem::OEGraphMol mol;
        // Padded, as the PDB reader stores names.
        OEChem::OEAtomBase* atom =
            add(mol, row.element, std::string(" ") + row.atom + " ", row.residue, {0, 0, 0});
        const auto type = hbond::classify(atom);
        ASSERT_TRUE(type.has_value());
        EXPECT_TRUE(type->assessed);
        EXPECT_EQ(type->base_roles, row.roles);
        EXPECT_EQ(hbond::roles_in_view(atom, *type, ' '), row.roles);
    }
}

TEST(PolarAtoms, LeavesOutProlineNAndNonPolarAtoms) {
    OEChem::OEGraphMol mol;
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::N, "N", "PRO", {0, 0, 0})));
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::C, "CA", "ALA", {0, 0, 0})));
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::O, "OD1", "SER", {0, 0, 0})));
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::S, "SG", "CYS", {0, 0, 0})));
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::H, "H", "ALA", {0, 0, 0})));
}

TEST(PolarAtoms, OtherResiduesAndWatersAreUnassessedDonorAndAcceptor) {
    OEChem::OEGraphMol mol;
    for (const auto& [residue, element] :
         std::vector<std::pair<std::string, unsigned int>>{{"HOH", OEChem::OEElemNo::O},
                                                           {"HEM", OEChem::OEElemNo::N},
                                                           {"SO4", OEChem::OEElemNo::O}}) {
        SCOPED_TRACE(residue);
        const auto type = hbond::classify(add(mol, element, "X1", residue, {0, 0, 0}));
        ASSERT_TRUE(type.has_value());
        EXPECT_FALSE(type->assessed);
        EXPECT_EQ(type->base_roles, DONOR_AND_ACCEPTOR);
        EXPECT_EQ(type->placement, Placement::LINE);
    }
}

TEST(PolarAtoms, BackboneNitrogenPlacementDependsOnThePrecedingCarbon) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, "C", "GLY", {-1.0, 1.0, 0.0}, 1);
    OEChem::OEAtomBase* n = add(mol, OEChem::OEElemNo::N, "N", "ALA", {0.0, 0.0, 0.0}, 2);
    OEChem::OEAtomBase* ca = add(mol, OEChem::OEElemNo::C, "CA", "ALA", {-1.0, -1.0, 0.0}, 2);
    bond(mol, n, ca);
    const auto terminal = hbond::classify(n);
    ASSERT_TRUE(terminal.has_value());
    EXPECT_EQ(terminal->placement, Placement::ROTATABLE);
    EXPECT_FALSE(terminal->backbone_nitrogen);
    EXPECT_EQ(terminal->first_name, "CA");
    bond(mol, c, n);
    const auto peptide = hbond::classify(n);
    ASSERT_TRUE(peptide.has_value());
    EXPECT_EQ(peptide->placement, Placement::FIXED_ONE);
    EXPECT_TRUE(peptide->backbone_nitrogen);
}

TEST(PolarAtoms, HistidineRolesFollowRingHydrogens) {
    {
        HisRing his;
        EXPECT_EQ(roles(his.nd1), DONOR_AND_ACCEPTOR);
        EXPECT_EQ(roles(his.ne2), DONOR_AND_ACCEPTOR);
    }
    {
        HisRing his;
        his.AddHydrogen(his.nd1, "HD1");
        EXPECT_EQ(roles(his.nd1), DONOR);
        EXPECT_EQ(roles(his.ne2), ACCEPTOR);
    }
    {
        HisRing his;
        his.AddHydrogen(his.ne2, "HE2");
        EXPECT_EQ(roles(his.nd1), ACCEPTOR);
        EXPECT_EQ(roles(his.ne2), DONOR);
    }
    {
        HisRing his;
        his.AddHydrogen(his.nd1, "HD1");
        his.AddHydrogen(his.ne2, "HE2");
        EXPECT_EQ(roles(his.nd1), DONOR);
        EXPECT_EQ(roles(his.ne2), DONOR);
    }
    {
        // A hydrogen on a ring carbon does not count.
        HisRing his;
        his.AddHydrogen(his.ce1, "HE1");
        EXPECT_EQ(roles(his.nd1), DONOR_AND_ACCEPTOR);
        EXPECT_EQ(roles(his.ne2), DONOR_AND_ACCEPTOR);
    }
}

TEST(PolarAtoms, HistidineRolesAreDecidedPerView) {
    HisRing his;
    OEChem::OEAtomBase* hd1 = his.AddHydrogen(his.nd1, "HD1");
    OEChem::OEAtomBase* he2 = his.AddHydrogen(his.ne2, "HE2");
    set_altloc(hd1, 'A');
    set_altloc(he2, 'B');
    EXPECT_EQ(roles(his.nd1, 'A'), DONOR);
    EXPECT_EQ(roles(his.ne2, 'A'), ACCEPTOR);
    EXPECT_EQ(roles(his.nd1, 'B'), ACCEPTOR);
    EXPECT_EQ(roles(his.ne2, 'B'), DONOR);
    EXPECT_EQ(roles(his.nd1, ' '), DONOR_AND_ACCEPTOR);

    const hbond::PolarType type = typed(his.nd1);
    const auto dependencies = hbond::role_dependencies(his.nd1, type);
    for (const OEChem::OEAtomBase* atom : {static_cast<const OEChem::OEAtomBase*>(hd1),
                                           static_cast<const OEChem::OEAtomBase*>(his.ne2),
                                           static_cast<const OEChem::OEAtomBase*>(he2)}) {
        EXPECT_NE(std::find(dependencies.begin(), dependencies.end(), atom), dependencies.end());
    }
}

TEST(PolarAtoms, ProtonatedCarboxylateDonates) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* od2 = add(mol, OEChem::OEElemNo::O, "OD2", "ASP", {0, 0, 0});
    EXPECT_EQ(roles(od2), ACCEPTOR);
    OEChem::OEAtomBase* hd2 = add(mol, OEChem::OEElemNo::H, "HD2", "ASP", {0.97, 0, 0});
    bond(mol, od2, hd2);
    EXPECT_EQ(roles(od2), DONOR_AND_ACCEPTOR);
    set_altloc(hd2, 'B');
    EXPECT_EQ(roles(od2, 'A'), ACCEPTOR);
    EXPECT_EQ(roles(od2, 'B'), DONOR_AND_ACCEPTOR);
    const hbond::PolarType type = typed(od2);
    EXPECT_EQ(hbond::role_dependencies(od2, type), std::vector<const OEChem::OEAtomBase*>{hd2});
}

TEST(PolarAtoms, ViewsHoldBlankAtomsAndTheirOwnCode) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* blank = add(mol, OEChem::OEElemNo::O, "O", "ALA", {0, 0, 0});
    OEChem::OEAtomBase* a = add(mol, OEChem::OEElemNo::O, "O", "GLY", {0, 0, 0});
    set_altloc(a, 'A');
    EXPECT_TRUE(hbond::available_in_view(blank, ' '));
    EXPECT_TRUE(hbond::available_in_view(blank, 'A'));
    EXPECT_FALSE(hbond::available_in_view(a, ' '));
    EXPECT_TRUE(hbond::available_in_view(a, 'A'));
    EXPECT_FALSE(hbond::available_in_view(a, 'B'));
}

TEST(PolarAtoms, FixedDonorTakesTheExternalBisector) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", {0, 0, 0});
    OEChem::OEAtomBase* cd1 = add(mol, OEChem::OEElemNo::C, "CD1", "TRP", {-1.0, 1.0, 0});
    OEChem::OEAtomBase* ce2 = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", {-1.0, -1.0, 0});
    bond(mol, ne1, cd1);
    bond(mol, ne1, ce2);
    const hbond::PolarType type = typed(ne1);
    const auto h = hbond::calculated_hydrogens(mol, ne1, type, ' ', {0, 5, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {1.0, 0.0, 0.0});
}

TEST(PolarAtoms, BackboneHydrogenLeansFourDegreesTowardCalpha) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, "C", "GLY", {-1.0, 1.0, 0.0}, 1);
    OEChem::OEAtomBase* n = add(mol, OEChem::OEElemNo::N, "N", "ALA", {0.0, 0.0, 0.0}, 2);
    OEChem::OEAtomBase* ca = add(mol, OEChem::OEElemNo::C, "CA", "ALA", {-1.0, -1.0, 0.0}, 2);
    bond(mol, c, n);
    bond(mol, n, ca);
    const hbond::PolarType type = typed(n);
    const auto h = hbond::calculated_hydrogens(mol, n, type, ' ', {0, 5, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {std::cos(radians(2.0)), -std::sin(radians(2.0)), 0.0});
    const Vec n_xyz{0, 0, 0};
    EXPECT_NEAR(angle_at(coords(mol, c), n_xyz, h[0]) - angle_at(coords(mol, ca), n_xyz, h[0]), 4.0,
                1e-9);
    EXPECT_NEAR(distance(h[0], n_xyz), 1.0, 1e-12);
}

TEST(PolarAtoms, PlanarAmideCarriesTwoHydrogensAt120Degrees) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nd2 = add(mol, OEChem::OEElemNo::N, "ND2", "ASN", {0, 0, 0});
    OEChem::OEAtomBase* cg = add(mol, OEChem::OEElemNo::C, "CG", "ASN", {-1.33, 0, 0});
    OEChem::OEAtomBase* od1 = add(mol, OEChem::OEElemNo::O, "OD1", "ASN", {-2.0, 1.1, 0});
    bond(mol, nd2, cg);
    bond(mol, cg, od1);
    const hbond::PolarType type = typed(nd2);
    const auto h = hbond::calculated_hydrogens(mol, nd2, type, ' ', {0, 5, 0});
    ASSERT_EQ(h.size(), 2U);
    expect_vec_near(h[0], {0.5, std::sqrt(3.0) / 2.0, 0.0});
    expect_vec_near(h[1], {0.5, -std::sqrt(3.0) / 2.0, 0.0});
    for (const Vec& position : h) {
        EXPECT_NEAR(angle_at(coords(mol, cg), {0, 0, 0}, position), 120.0, 1e-9);
    }
}

TEST(PolarAtoms, TyrosineTakesTheCandidateNearerTheAcceptor) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* oh = add(mol, OEChem::OEElemNo::O, "OH", "TYR", {0, 0, 0});
    OEChem::OEAtomBase* cz = add(mol, OEChem::OEElemNo::C, "CZ", "TYR", {-1.36, 0, 0});
    OEChem::OEAtomBase* ce1 = add(mol, OEChem::OEElemNo::C, "CE1", "TYR", {-2.06, 1.2, 0});
    bond(mol, oh, cz);
    bond(mol, cz, ce1);
    const hbond::PolarType type = typed(oh);
    const Vec plus{std::cos(radians(70.0)), std::sin(radians(70.0)), 0.0};
    const Vec minus{std::cos(radians(70.0)), -std::sin(radians(70.0)), 0.0};
    auto h = hbond::calculated_hydrogens(mol, oh, type, ' ', {0, -3, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], minus);
    h = hbond::calculated_hydrogens(mol, oh, type, ' ', {0, 3, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], plus);
    // Equidistant: the first candidate.
    h = hbond::calculated_hydrogens(mol, oh, type, ' ', {3, 0, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], plus);
    EXPECT_NEAR(angle_at(coords(mol, cz), {0, 0, 0}, h[0]), 110.0, 1e-9);
}

TEST(PolarAtoms, RotatableDonorPointsAt110DegreesTowardTheAcceptor) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* og = add(mol, OEChem::OEElemNo::O, "OG", "SER", {0, 0, 0});
    OEChem::OEAtomBase* cb = add(mol, OEChem::OEElemNo::C, "CB", "SER", {-1.43, 0, 0});
    bond(mol, og, cb);
    const hbond::PolarType type = typed(og);
    auto h = hbond::calculated_hydrogens(mol, og, type, ' ', {1.0, 2.0, 0.0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {std::cos(radians(70.0)), std::sin(radians(70.0)), 0.0});
    EXPECT_NEAR(angle_at(coords(mol, cb), {0, 0, 0}, h[0]), 110.0, 1e-9);
    // The acceptor on the O-CB axis: a = +x, so e = +y (the first axis with
    // the smallest |a| component) and a x e = +z.
    h = hbond::calculated_hydrogens(mol, og, type, ' ', {3.0, 0.0, 0.0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {std::cos(radians(70.0)), 0.0, std::sin(radians(70.0))});
}

TEST(PolarAtoms, OtherDonorsUseTheDonorAcceptorLine) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", {1, 1, 1});
    const hbond::PolarType type = typed(water);
    const auto h = hbond::calculated_hydrogens(mol, water, type, ' ', {1, 1, 4});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {1, 1, 2});
    // An acceptor on top of the donor gives no direction and no hydrogen.
    EXPECT_TRUE(hbond::calculated_hydrogens(mol, water, type, ' ', {1, 1, 1}).empty());
}

TEST(PolarAtoms, UnusableDefiningAtomsFallBackToTheLine) {
    const Vec acceptor{0.0, 3.0, 0.0};
    const Vec line{0.0, 1.0, 0.0};
    {
        // CE2 missing.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", {0, 0, 0});
        bond(mol, ne1, add(mol, OEChem::OEElemNo::C, "CD1", "TRP", {-1.0, 1.0, 0}));
        const auto h = hbond::calculated_hydrogens(mol, ne1, typed(ne1), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
    {
        // CE2 present but not finite.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", {0, 0, 0});
        bond(mol, ne1, add(mol, OEChem::OEElemNo::C, "CD1", "TRP", {-1.0, 1.0, 0}));
        OEChem::OEAtomBase* ce2 = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", {-1.0, -1.0, 0});
        bond(mol, ne1, ce2);
        set_x_nan(mol, ce2);
        const auto h = hbond::calculated_hydrogens(mol, ne1, typed(ne1), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
    {
        // CE2 only in conformer B; view A cannot use it, view B can.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", {0, 0, 0});
        bond(mol, ne1, add(mol, OEChem::OEElemNo::C, "CD1", "TRP", {-1.0, 1.0, 0}));
        OEChem::OEAtomBase* ce2 = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", {-1.0, -1.0, 0});
        bond(mol, ne1, ce2);
        set_altloc(ce2, 'B');
        const auto type = typed(ne1);
        auto h = hbond::calculated_hydrogens(mol, ne1, type, 'A', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
        h = hbond::calculated_hydrogens(mol, ne1, type, 'B', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], {1.0, 0.0, 0.0});
    }
    {
        // C, N and CA collinear: the bisector is degenerate.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, "C", "GLY", {-1.33, 0, 0}, 1);
        OEChem::OEAtomBase* n = add(mol, OEChem::OEElemNo::N, "N", "ALA", {0, 0, 0}, 2);
        OEChem::OEAtomBase* ca = add(mol, OEChem::OEElemNo::C, "CA", "ALA", {1.46, 0, 0}, 2);
        bond(mol, c, n);
        bond(mol, n, ca);
        const auto h = hbond::calculated_hydrogens(mol, n, typed(n), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
    {
        // R on the C-D axis: the plane is undefined.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* nd2 = add(mol, OEChem::OEElemNo::N, "ND2", "ASN", {0, 0, 0});
        OEChem::OEAtomBase* cg = add(mol, OEChem::OEElemNo::C, "CG", "ASN", {-1.33, 0, 0});
        bond(mol, nd2, cg);
        bond(mol, cg, add(mol, OEChem::OEElemNo::O, "OD1", "ASN", {-2.56, 0, 0}));
        const auto h = hbond::calculated_hydrogens(mol, nd2, typed(nd2), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
    {
        // A rotatable donor without its X.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* nz = add(mol, OEChem::OEElemNo::N, "NZ", "LYS", {0, 0, 0});
        const auto h = hbond::calculated_hydrogens(mol, nz, typed(nz), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
}

TEST(PolarAtoms, DefiningAtomsIncludeEveryConformerCopy) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nd2 = add(mol, OEChem::OEElemNo::N, "ND2", "ASN", {0, 0, 0});
    OEChem::OEAtomBase* cg = add(mol, OEChem::OEElemNo::C, "CG", "ASN", {-1.33, 0, 0});
    OEChem::OEAtomBase* od1_a = add(mol, OEChem::OEElemNo::O, "OD1", "ASN", {-2.0, 1.1, 0});
    OEChem::OEAtomBase* od1_b = add(mol, OEChem::OEElemNo::O, "OD1", "ASN", {-2.0, -1.1, 0});
    set_altloc(od1_a, 'A');
    set_altloc(od1_b, 'B');
    bond(mol, nd2, cg);
    bond(mol, cg, od1_a);
    bond(mol, cg, od1_b);
    const auto type = typed(nd2);
    const auto defining = hbond::defining_atoms(nd2, type);
    EXPECT_EQ(defining, (std::vector<const OEChem::OEAtomBase*>{cg, od1_a, od1_b}));
    // Each view builds its hydrogens from its own OD1: the same two positions,
    // swapped.
    const auto in_a = hbond::calculated_hydrogens(mol, nd2, type, 'A', {0, 5, 0});
    const auto in_b = hbond::calculated_hydrogens(mol, nd2, type, 'B', {0, 5, 0});
    ASSERT_EQ(in_a.size(), 2U);
    ASSERT_EQ(in_b.size(), 2U);
    expect_vec_near(in_a[0], in_b[1]);
    expect_vec_near(in_a[1], in_b[0]);
}

TEST(PolarAtoms, ExplicitHydrogensTakePrecedenceInTheirView) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* og = add(mol, OEChem::OEElemNo::O, "OG", "SER", {0, 0, 0});
    bond(mol, og, add(mol, OEChem::OEElemNo::C, "CB", "SER", {-1.43, 0, 0}));
    OEChem::OEAtomBase* hg = add(mol, OEChem::OEElemNo::H, "HG", "SER", {0.3, -0.9, 0.3});
    bond(mol, og, hg);
    set_altloc(hg, 'A');
    const auto type = typed(og);
    const Vec acceptor{1.0, 2.0, 0.0};
    auto h = hbond::donor_hydrogens(mol, og, type, 'A', acceptor);
    ASSERT_EQ(h.size(), 1U);
    // OEGraphMol stores coordinates in single precision.
    expect_vec_near(h[0], {0.3, -0.9, 0.3}, 1e-6);
    // In view B the hydrogen is unavailable, so the rotatable rule applies.
    h = hbond::donor_hydrogens(mol, og, type, 'B', acceptor);
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {std::cos(radians(70.0)), std::sin(radians(70.0)), 0.0});
    // A non-finite hydrogen does not count either.
    set_altloc(hg, ' ');
    set_x_nan(mol, hg);
    EXPECT_TRUE(hbond::explicit_hydrogens(mol, og, ' ').empty());
}

TEST(PolarAtoms, CalculatedHydrogensMatchDepositedOnesIn1IGT) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IGT.pdb");
    std::map<std::string, std::vector<double>> angles;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const auto type = hbond::classify(atom);
        if (!type || !type->assessed || type->histidine_ring ||
            (type->placement != Placement::FIXED_ONE && type->placement != Placement::PLANAR)) {
            continue;
        }
        // The default reader keeps one conformer, so view A sees everything kept.
        const char view = 'A';
        const auto deposited = hbond::explicit_hydrogens(mol, atom, view);
        if (deposited.empty()) {
            continue;
        }
        hbond::PolarType both = *type;
        both.planar_single = false; // Tyr: compare against the nearer candidate.
        const std::size_t expected = type->placement == Placement::PLANAR ? 2U : 1U;
        if (hbond::defining_atoms(atom, both).size() < 2U) {
            continue;
        }
        const Vec d = coords(mol, atom);
        const Vec far{d[0] + 10.0, d[1], d[2]};
        const auto calculated = hbond::calculated_hydrogens(mol, atom, both, view, far);
        ASSERT_EQ(calculated.size(), expected);
        const std::string residue = trimmed(OEChem::OEAtomGetResidue(atom).GetName());
        const std::string name = trimmed(atom->GetName());
        std::string group = residue;
        group.append(" ").append(name);
        if (type->backbone_nitrogen) {
            group = "backbone N";
        } else if (residue == "ARG" && name != "NE") {
            group = "ARG NH1/NH2";
        }
        for (const OEChem::OEAtomBase* hydrogen : deposited) {
            double best = std::numeric_limits<double>::infinity();
            for (const Vec& h : calculated) {
                best = std::min(best, angle_at(h, d, coords(mol, hydrogen)));
            }
            angles[group].push_back(best);
        }
    }
    const std::vector<std::string> fixed_groups{"backbone N",  "TRP NE1", "ARG NE",
                                                "ARG NH1/NH2", "ASN ND2", "GLN NE2"};
    for (const std::string& group : fixed_groups) {
        ASSERT_EQ(angles.count(group), 1U) << group;
    }
    ASSERT_EQ(angles.count("TYR OH"), 1U);
    for (auto& [group, values] : angles) {
        std::sort(values.begin(), values.end());
        const std::size_t n = values.size();
        const double median =
            n % 2 == 1 ? values[n / 2] : 0.5 * (values[n / 2 - 1] + values[n / 2]);
        // Linear interpolation between order statistics (NumPy's default).
        const double rank = 0.95 * static_cast<double>(n - 1);
        const auto low = static_cast<std::size_t>(std::floor(rank));
        const std::size_t high = std::min(low + 1, n - 1);
        const double p95 =
            values[low] + (rank - static_cast<double>(low)) * (values[high] - values[low]);
        std::cout << group << ": n=" << n << " median=" << median << " p95=" << p95 << "\n";
        const bool tyrosine = group == "TYR OH";
        EXPECT_LE(median, tyrosine ? 6.0 : 5.0) << group;
        EXPECT_LE(p95, tyrosine ? 20.0 : 10.0) << group;
    }
}

} // namespace Vallis::StructureHealth::test
