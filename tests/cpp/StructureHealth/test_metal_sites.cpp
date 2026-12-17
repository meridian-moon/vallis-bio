#include <gtest/gtest.h>

#include "metal/sites.h"
#include "test_helpers.h"

#include <array>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double PI = 3.14159265358979323846;
constexpr double THRESHOLD = 0.5;

using metal::DonorType;
using metal::SiteKind;
using Vec = std::array<double, 3>;

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, int number, const Vec& xyz) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

// The radius sum of a metal and a ligand element, so a test places atoms at a chosen k.
double radius_sum(unsigned int metal, unsigned int ligand) {
    return metal::covalent_radius(metal) + metal::covalent_radius(ligand);
}

// The unit vector at the given angle from +x in the xy plane.
Vec in_plane(double degrees) {
    const double radians = degrees * PI / 180.0;
    return {std::cos(radians), std::sin(radians), 0.0};
}

Vec scaled(const Vec& direction, double length) {
    return {direction[0] * length, direction[1] * length, direction[2] * length};
}

Vec offset(const Vec& origin, const Vec& delta) {
    return {origin[0] + delta[0], origin[1] + delta[1], origin[2] + delta[2]};
}

// A zinc ion at the origin, alone in residue ZN 301.
OEChem::OEAtomBase* add_zinc(OEChem::OEMolBase& mol, const Vec& xyz = {0.0, 0.0, 0.0}) {
    return add(mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 301, xyz);
}

// A water oxygen at k from a zinc at the origin, along direction.
OEChem::OEAtomBase* add_water(OEChem::OEMolBase& mol, int number, const Vec& direction, double k,
                              const Vec& origin = {0.0, 0.0, 0.0}) {
    const double length = k * radius_sum(OEChem::OEElemNo::Zn, OEChem::OEElemNo::O);
    return add(mol, OEChem::OEElemNo::O, "O", "HOH", number,
               offset(origin, scaled(direction, length)));
}

std::vector<const OEChem::OEAtomBase*> ligand_atoms(const metal::MetalSite& site) {
    std::vector<const OEChem::OEAtomBase*> atoms;
    atoms.reserve(site.ligands.size());
    for (const metal::Ligand& ligand : site.ligands) {
        atoms.push_back(ligand.atom);
    }
    return atoms;
}

// Ligands as "residue number atom" labels, comparable across molecules.
std::set<std::string> ligand_labels(const metal::MetalSite& site) {
    std::set<std::string> labels;
    for (const metal::Ligand& ligand : site.ligands) {
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(ligand.atom);
        labels.insert(trimmed(residue.GetName()) + " " +
                      std::to_string(residue.GetResidueNumber()) + " " +
                      trimmed(ligand.atom->GetName()));
    }
    return labels;
}

// The one site of a search; fails the test when there is not exactly one. A
// copy, so that callers may pass find_sites() results directly.
metal::MetalSite only_site(const metal::SiteSearch& search) {
    EXPECT_EQ(search.sites.size(), 1U);
    if (search.sites.empty()) {
        throw std::runtime_error("no site found");
    }
    return search.sites.front();
}

DonorType typed(OEChem::OEMolBase& mol, const std::string& residue, const std::string& name,
                unsigned int element, unsigned int metal = OEChem::OEElemNo::Zn) {
    return metal::donor_type(add(mol, element, name, residue, 1, {0.0, 0.0, 0.0}), metal);
}

} // namespace

TEST(MetalSites, ScopedMetals) {
    for (const unsigned int element :
         {OEChem::OEElemNo::Na, OEChem::OEElemNo::K, OEChem::OEElemNo::Mg, OEChem::OEElemNo::Ca,
          OEChem::OEElemNo::Mn, OEChem::OEElemNo::Fe, OEChem::OEElemNo::Co, OEChem::OEElemNo::Ni,
          OEChem::OEElemNo::Cu, OEChem::OEElemNo::Zn}) {
        EXPECT_TRUE(metal::is_scoped_metal(element)) << element;
    }
    EXPECT_FALSE(metal::is_scoped_metal(OEChem::OEElemNo::Cd));
    EXPECT_FALSE(metal::is_scoped_metal(OEChem::OEElemNo::O));
}

TEST(MetalSites, CovalentRadiiFromTheReferenceTable) {
    EXPECT_DOUBLE_EQ(metal::covalent_radius(OEChem::OEElemNo::C), 0.73);
    EXPECT_DOUBLE_EQ(metal::covalent_radius(OEChem::OEElemNo::Zn), 1.22);
    EXPECT_DOUBLE_EQ(metal::covalent_radius(OEChem::OEElemNo::O), 0.66);
    EXPECT_THROW(metal::covalent_radius(0), std::out_of_range);
    EXPECT_THROW(metal::covalent_radius(200), std::out_of_range);
}

TEST(MetalSites, DefiniteLigandAtExactlyAlpha1) {
    // Double coordinates keep the boundary exact; OEGraphMol stores floats.
    OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
    const OEChem::OEAtomBase* zn = add_zinc(mol);
    const OEChem::OEAtomBase* o = add_water(mol, 401, {1.0, 0.0, 0.0}, 1.1);

    const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
    const metal::MetalSite site = only_site(search);
    EXPECT_EQ(site.metal, zn);
    EXPECT_EQ(site.view, ' ');
    EXPECT_EQ(site.kind, SiteKind::ION);
    ASSERT_EQ(site.ligands.size(), 1U);
    EXPECT_EQ(site.ligands[0].atom, o);
    EXPECT_EQ(site.ligands[0].type, DonorType::WATER_O);
    EXPECT_NEAR(site.ligands[0].k, 1.1, 1e-12);
    EXPECT_NEAR(site.ligands[0].distance,
                1.1 * radius_sum(OEChem::OEElemNo::Zn, OEChem::OEElemNo::O), 1e-12);
    EXPECT_EQ(search.n_metals, 1U);
    EXPECT_EQ(search.n_skipped_cofactor, 0U);
}

TEST(MetalSites, CandidateAtAlphaIsExcluded) {
    OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
    add_zinc(mol);
    add_water(mol, 401, {1.0, 0.0, 0.0}, 1.5);
    const OEChem::OEAtomBase* inside = add_water(mol, 402, {0.0, 1.0, 0.0}, 1.49);

    const metal::MetalSite site = only_site(metal::find_sites(mol, THRESHOLD));
    EXPECT_EQ(ligand_atoms(site), std::vector<const OEChem::OEAtomBase*>{inside});
}

TEST(MetalSites, CloseAtomUnderPointOneAngstromIsExcluded) {
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    add(mol, OEChem::OEElemNo::O, "O", "HOH", 401, {0.05, 0.0, 0.0});
    const OEChem::OEAtomBase* o = add_water(mol, 402, {0.0, 1.0, 0.0}, 1.0);

    metal::SiteSearch search;
    ASSERT_NO_THROW(search = metal::find_sites(mol, THRESHOLD));
    EXPECT_EQ(ligand_atoms(only_site(search)), std::vector<const OEChem::OEAtomBase*>{o});
}

TEST(MetalSites, TentativeWithin60DegreesOfCloserLigandIsPruned) {
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const OEChem::OEAtomBase* o1 = add_water(mol, 401, in_plane(0.0), 1.0);
    add_water(mol, 402, in_plane(45.0), 1.35);

    const metal::MetalSite site = only_site(metal::find_sites(mol, THRESHOLD));
    EXPECT_EQ(ligand_atoms(site), std::vector<const OEChem::OEAtomBase*>{o1});
}

TEST(MetalSites, TentativeBeyond60DegreesIsKept) {
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const OEChem::OEAtomBase* o1 = add_water(mol, 401, in_plane(0.0), 1.0);
    const OEChem::OEAtomBase* o2 = add_water(mol, 402, in_plane(90.0), 1.35);

    const metal::MetalSite site = only_site(metal::find_sites(mol, THRESHOLD));
    EXPECT_EQ(ligand_atoms(site), (std::vector<const OEChem::OEAtomBase*>{o1, o2}));
}

TEST(MetalSites, DefinitePairWithin60StillTriggersTentativeCheck) {
    // O1 and O2 are 50 degrees apart, so not every pair is beyond 60 degrees.
    // MetalCoord then takes the closest pair holding a tentative atom (O3, 70
    // degrees from each) and drops O3 although that pair is beyond 60 degrees.
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const OEChem::OEAtomBase* o1 = add_water(mol, 401, in_plane(25.0), 1.0);
    const OEChem::OEAtomBase* o2 = add_water(mol, 402, in_plane(-25.0), 1.0);
    const double x = std::cos(70.0 * PI / 180.0) / std::cos(25.0 * PI / 180.0);
    add_water(mol, 403, {x, 0.0, std::sqrt(1.0 - x * x)}, 1.35);

    const metal::MetalSite site = only_site(metal::find_sites(mol, THRESHOLD));
    EXPECT_EQ(ligand_atoms(site), (std::vector<const OEChem::OEAtomBase*>{o1, o2}));
}

TEST(MetalSites, LowThresholdLowersAlpha1AndPrunesAtOnePointOne) {
    // At threshold 0.2 MetalCoord takes alpha 1.2, lowers alpha1 to 1.0 and
    // prunes at scale 1.1 only. Had alpha1 stayed 1.1, no scale would lie
    // between alpha1 and alpha and the atom at k 1.15 would survive.
    constexpr double LOW_THRESHOLD = 0.2;
    {
        OEChem::OEGraphMol mol;
        add_zinc(mol);
        const OEChem::OEAtomBase* o1 = add_water(mol, 401, in_plane(0.0), 0.95);
        add_water(mol, 402, in_plane(45.0), 1.15);

        const metal::MetalSite site = only_site(metal::find_sites(mol, LOW_THRESHOLD));
        EXPECT_EQ(ligand_atoms(site), std::vector<const OEChem::OEAtomBase*>{o1});
    }
    {
        OEChem::OEGraphMol mol;
        add_zinc(mol);
        const OEChem::OEAtomBase* o1 = add_water(mol, 401, in_plane(0.0), 0.95);
        const OEChem::OEAtomBase* o2 = add_water(mol, 402, in_plane(90.0), 1.15);
        add_water(mol, 403, in_plane(180.0), 1.21);

        const metal::MetalSite site = only_site(metal::find_sites(mol, LOW_THRESHOLD));
        EXPECT_EQ(ligand_atoms(site), (std::vector<const OEChem::OEAtomBase*>{o1, o2}));
    }
}

TEST(MetalSites, HydrogensAreNeverLigands) {
    auto build = [](OEChem::OEMolBase& mol, bool with_hydrogens) {
        add_zinc(mol);
        add_water(mol, 401, {1.0, 0.0, 0.0}, 1.0);
        const double his = radius_sum(OEChem::OEElemNo::Zn, OEChem::OEElemNo::N);
        add(mol, OEChem::OEElemNo::N, "NE2", "HIS", 10, {0.0, his, 0.0});
        if (with_hydrogens) {
            // Hydrogens closer to the zinc than any heavy atom, which k alone would accept.
            add(mol, OEChem::OEElemNo::H, "H1", "HOH", 401, {0.0, 0.0, 1.0});
            add(mol, OEChem::OEElemNo::H, "H2", "HOH", 401, {0.0, 0.0, -1.0});
            add(mol, OEChem::OEElemNo::H, "HE2", "HIS", 10, {-1.0, 0.0, 0.0});
        }
    };
    OEChem::OEGraphMol hydrogenated;
    build(hydrogenated, true);
    OEChem::OEGraphMol stripped;
    build(stripped, false);

    const std::set<std::string> with_h =
        ligand_labels(only_site(metal::find_sites(hydrogenated, THRESHOLD)));
    const std::set<std::string> without_h =
        ligand_labels(only_site(metal::find_sites(stripped, THRESHOLD)));
    EXPECT_EQ(with_h, without_h);
    EXPECT_EQ(with_h, (std::set<std::string>{"HIS 10 NE2", "HOH 401 O"}));
}

TEST(MetalSites, SurvivingCarbonIsTypedOther) {
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const double length = radius_sum(OEChem::OEElemNo::Zn, OEChem::OEElemNo::C);
    const OEChem::OEAtomBase* cd =
        add(mol, OEChem::OEElemNo::C, "CD", "GLU", 20, {length, 0.0, 0.0});

    const metal::MetalSite site = only_site(metal::find_sites(mol, THRESHOLD));
    ASSERT_EQ(site.ligands.size(), 1U);
    EXPECT_EQ(site.ligands[0].atom, cd);
    EXPECT_EQ(site.ligands[0].type, DonorType::OTHER);
}

TEST(MetalSites, OtherMetalsAreNeighborsNotLigands) {
    OEChem::OEGraphMol mol;
    const OEChem::OEAtomBase* fe1 =
        add(mol, OEChem::OEElemNo::Fe, "FE1", "SF4", 500, {0.0, 0.0, 0.0});
    const OEChem::OEAtomBase* fe2 =
        add(mol, OEChem::OEElemNo::Fe, "FE2", "SF4", 500, {2.7, 0.0, 0.0});
    const double fe_s = radius_sum(OEChem::OEElemNo::Fe, OEChem::OEElemNo::S);
    const OEChem::OEAtomBase* s1 =
        add(mol, OEChem::OEElemNo::S, "S1", "SF4", 500, {0.0, fe_s, 0.0});

    const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
    ASSERT_EQ(search.sites.size(), 2U);
    const metal::MetalSite& site = search.sites[0];
    EXPECT_EQ(site.metal, fe1);
    EXPECT_EQ(site.kind, SiteKind::IRON_SULFUR);
    EXPECT_EQ(ligand_atoms(site), std::vector<const OEChem::OEAtomBase*>{s1});
    EXPECT_EQ(site.ligands[0].type, DonorType::CLUSTER_S);
    EXPECT_EQ(site.metal_neighbors, std::vector<const OEChem::OEAtomBase*>{fe2});
    EXPECT_EQ(search.sites[1].metal_neighbors, std::vector<const OEChem::OEAtomBase*>{fe1});
}

TEST(MetalSites, DonorTypes) {
    OEChem::OEGraphMol mol;
    EXPECT_EQ(typed(mol, "CYS", "SG", OEChem::OEElemNo::S), DonorType::CYS_S);
    EXPECT_EQ(typed(mol, "HIS", "ND1", OEChem::OEElemNo::N), DonorType::HIS_N);
    EXPECT_EQ(typed(mol, "HIS", "NE2", OEChem::OEElemNo::N), DonorType::HIS_N);
    EXPECT_EQ(typed(mol, "ASP", "OD1", OEChem::OEElemNo::O), DonorType::CARBOXYLATE_O);
    EXPECT_EQ(typed(mol, "ASP", "OD2", OEChem::OEElemNo::O), DonorType::CARBOXYLATE_O);
    EXPECT_EQ(typed(mol, "GLU", "OE1", OEChem::OEElemNo::O), DonorType::CARBOXYLATE_O);
    EXPECT_EQ(typed(mol, "GLU", "OE2", OEChem::OEElemNo::O), DonorType::CARBOXYLATE_O);
    EXPECT_EQ(typed(mol, "ALA", "OXT", OEChem::OEElemNo::O), DonorType::CARBOXYLATE_O);
    EXPECT_EQ(typed(mol, "KCX", "OXT", OEChem::OEElemNo::O), DonorType::OTHER);
    EXPECT_EQ(typed(mol, "LIG", "OXT", OEChem::OEElemNo::O), DonorType::OTHER);
    EXPECT_EQ(typed(mol, "ASN", "OD1", OEChem::OEElemNo::O), DonorType::AMIDE_O);
    EXPECT_EQ(typed(mol, "GLN", "OE1", OEChem::OEElemNo::O), DonorType::AMIDE_O);
    EXPECT_EQ(typed(mol, "SER", "OG", OEChem::OEElemNo::O), DonorType::HYDROXYL_O);
    EXPECT_EQ(typed(mol, "THR", "OG1", OEChem::OEElemNo::O), DonorType::HYDROXYL_O);
    EXPECT_EQ(typed(mol, "TYR", "OH", OEChem::OEElemNo::O), DonorType::HYDROXYL_O);
    EXPECT_EQ(typed(mol, "GLY", "O", OEChem::OEElemNo::O), DonorType::BACKBONE_O);
    EXPECT_EQ(typed(mol, "GLY", "N", OEChem::OEElemNo::N, OEChem::OEElemNo::Cu),
              DonorType::BACKBONE_N);
    EXPECT_EQ(typed(mol, "GLY", "N", OEChem::OEElemNo::N, OEChem::OEElemNo::Ni),
              DonorType::BACKBONE_N);
    EXPECT_EQ(typed(mol, "GLY", "N", OEChem::OEElemNo::N, OEChem::OEElemNo::Zn),
              DonorType::IMPLAUSIBLE);
    EXPECT_EQ(typed(mol, "MET", "SD", OEChem::OEElemNo::S), DonorType::MET_S);
    for (const char* residue : {"HEM", "HEC", "HEA", "HEB"}) {
        for (const char* name : {"NA", "NB", "NC", "ND"}) {
            EXPECT_EQ(typed(mol, residue, name, OEChem::OEElemNo::N, OEChem::OEElemNo::Fe),
                      DonorType::PORPHYRIN_N)
                << residue << " " << name;
        }
    }
    for (const char* residue : {"SF4", "FES", "F3S"}) {
        EXPECT_EQ(typed(mol, residue, "S1", OEChem::OEElemNo::S, OEChem::OEElemNo::Fe),
                  DonorType::CLUSTER_S)
            << residue;
    }
    for (const char* residue : {"HOH", "WAT", "DOD"}) {
        EXPECT_EQ(typed(mol, residue, "O", OEChem::OEElemNo::O), DonorType::WATER_O) << residue;
    }
    EXPECT_EQ(typed(mol, "LYS", "NZ", OEChem::OEElemNo::N), DonorType::IMPLAUSIBLE);
    EXPECT_EQ(typed(mol, "ARG", "NE", OEChem::OEElemNo::N), DonorType::IMPLAUSIBLE);
    EXPECT_EQ(typed(mol, "ARG", "NH1", OEChem::OEElemNo::N), DonorType::IMPLAUSIBLE);
    EXPECT_EQ(typed(mol, "ARG", "NH2", OEChem::OEElemNo::N), DonorType::IMPLAUSIBLE);
    EXPECT_EQ(typed(mol, "ASN", "ND2", OEChem::OEElemNo::N), DonorType::IMPLAUSIBLE);
    EXPECT_EQ(typed(mol, "GLN", "NE2", OEChem::OEElemNo::N), DonorType::IMPLAUSIBLE);
    EXPECT_EQ(typed(mol, "TRP", "NE1", OEChem::OEElemNo::N), DonorType::IMPLAUSIBLE);
    EXPECT_EQ(typed(mol, "GLU", "CD", OEChem::OEElemNo::C), DonorType::OTHER);
    EXPECT_EQ(typed(mol, "ACT", "O1", OEChem::OEElemNo::O), DonorType::OTHER);
    EXPECT_EQ(typed(mol, "KCX", "OQ1", OEChem::OEElemNo::O), DonorType::OTHER);
    EXPECT_EQ(typed(mol, "CL", "CL", OEChem::OEElemNo::Cl), DonorType::OTHER);
}

TEST(MetalSites, AlternateLocationsAreNeverMixed) {
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const double his = radius_sum(OEChem::OEElemNo::Zn, OEChem::OEElemNo::N);
    OEChem::OEAtomBase* ne2_a =
        add(mol, OEChem::OEElemNo::N, "NE2", "HIS", 10, scaled(in_plane(0.0), his));
    set_altloc(ne2_a, 'A');
    OEChem::OEAtomBase* ne2_b =
        add(mol, OEChem::OEElemNo::N, "NE2", "HIS", 10, scaled(in_plane(30.0), his));
    set_altloc(ne2_b, 'B');
    const OEChem::OEAtomBase* o = add_water(mol, 401, in_plane(180.0), 1.0);

    const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
    ASSERT_EQ(search.sites.size(), 2U);
    EXPECT_EQ(search.sites[0].view, 'A');
    EXPECT_EQ(ligand_atoms(search.sites[0]), (std::vector<const OEChem::OEAtomBase*>{o, ne2_a}));
    EXPECT_EQ(search.sites[1].view, 'B');
    EXPECT_EQ(ligand_atoms(search.sites[1]), (std::vector<const OEChem::OEAtomBase*>{o, ne2_b}));
    EXPECT_EQ(search.n_metals, 1U);
}

TEST(MetalSites, AltlocCopiesOfOneMetalAreSeparateSites) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* zn_a = add_zinc(mol);
    set_altloc(zn_a, 'A');
    OEChem::OEAtomBase* zn_b = add_zinc(mol, {0.5, 0.0, 0.0});
    set_altloc(zn_b, 'B');
    add_water(mol, 401, {0.0, 1.0, 0.0}, 1.0);
    add_water(mol, 402, {0.0, -1.0, 0.0}, 1.0);

    const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
    ASSERT_EQ(search.sites.size(), 2U);
    EXPECT_EQ(search.sites[0].metal, zn_a);
    EXPECT_EQ(search.sites[0].view, 'A');
    EXPECT_EQ(search.sites[0].kind, SiteKind::ION);
    EXPECT_TRUE(search.sites[0].metal_neighbors.empty());
    EXPECT_EQ(search.sites[0].ligands.size(), 2U);
    EXPECT_EQ(search.sites[1].metal, zn_b);
    EXPECT_EQ(search.sites[1].view, 'B');
    EXPECT_EQ(search.sites[1].kind, SiteKind::ION);
    EXPECT_TRUE(search.sites[1].metal_neighbors.empty());
    EXPECT_EQ(search.sites[1].ligands.size(), 2U);
    EXPECT_EQ(search.n_metals, 2U);
}

TEST(MetalSites, NonFiniteCoordinatesSkipped) {
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const OEChem::OEAtomBase* o1 = add_water(mol, 401, {1.0, 0.0, 0.0}, 1.0);
    OEChem::OEAtomBase* o2 = add_water(mol, 402, {0.0, 1.0, 0.0}, 1.0);
    set_x_nan(mol, o2);
    OEChem::OEAtomBase* lost = add(mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 302, {0.0, 0.0, 1.5});
    set_x_nan(mol, lost);

    const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
    EXPECT_EQ(ligand_atoms(only_site(search)), std::vector<const OEChem::OEAtomBase*>{o1});
    EXPECT_EQ(search.n_metals, 1U);
}

TEST(MetalSites, ExplicitMetalBondDoesNotChangeTheSite) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* zn = add_zinc(mol);
    const double his = radius_sum(OEChem::OEElemNo::Zn, OEChem::OEElemNo::N);
    OEChem::OEAtomBase* ne2 = add(mol, OEChem::OEElemNo::N, "NE2", "HIS", 10, {his, 0.0, 0.0});
    add_water(mol, 401, {0.0, 1.0, 0.0}, 1.0);

    const std::vector<const OEChem::OEAtomBase*> unbonded =
        ligand_atoms(only_site(metal::find_sites(mol, THRESHOLD)));
    mol.NewBond(zn, ne2, 1);
    const metal::SiteSearch bonded = metal::find_sites(mol, THRESHOLD);
    EXPECT_EQ(ligand_atoms(only_site(bonded)), unbonded);
    EXPECT_EQ(only_site(bonded).kind, SiteKind::ION);
}

TEST(MetalSites, KindsAndSkippedCofactors) {
    OEChem::OEGraphMol mol;
    const OEChem::OEAtomBase* zn = add_zinc(mol);
    const Vec heme{20.0, 0.0, 0.0};
    const OEChem::OEAtomBase* fe_heme = add(mol, OEChem::OEElemNo::Fe, "FE", "HEM", 154, heme);
    add(mol, OEChem::OEElemNo::N, "NA", "HEM", 154, offset(heme, {2.0, 0.0, 0.0}));
    add(mol, OEChem::OEElemNo::C, "C1A", "HEM", 154, offset(heme, {3.0, 1.0, 0.0}));
    const Vec cluster{0.0, 20.0, 0.0};
    const OEChem::OEAtomBase* fe_cluster =
        add(mol, OEChem::OEElemNo::Fe, "FE1", "SF4", 500, cluster);
    add(mol, OEChem::OEElemNo::S, "S1", "SF4", 500, offset(cluster, {2.3, 0.0, 0.0}));
    const Vec cobalamin{0.0, 0.0, 20.0};
    add(mol, OEChem::OEElemNo::Co, "CO", "B12", 600, cobalamin);
    add(mol, OEChem::OEElemNo::N, "N21", "B12", 600, offset(cobalamin, {1.9, 0.0, 0.0}));

    const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
    ASSERT_EQ(search.sites.size(), 3U);
    EXPECT_EQ(search.sites[0].metal, zn);
    EXPECT_EQ(search.sites[0].kind, SiteKind::ION);
    EXPECT_EQ(search.sites[1].metal, fe_heme);
    EXPECT_EQ(search.sites[1].kind, SiteKind::HEME);
    EXPECT_EQ(search.sites[2].metal, fe_cluster);
    EXPECT_EQ(search.sites[2].kind, SiteKind::IRON_SULFUR);
    EXPECT_EQ(search.n_metals, 3U);
    EXPECT_EQ(search.n_skipped_cofactor, 1U);
}

TEST(MetalSites, SharedAtomNamesDoNotMakeAnIon) {
    const double zn_o = radius_sum(OEChem::OEElemNo::Zn, OEChem::OEElemNo::O);
    const double zn_n = radius_sum(OEChem::OEElemNo::Zn, OEChem::OEElemNo::N);
    auto expect_skipped = [](const OEChem::OEMolBase& mol, const char* label) {
        const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
        EXPECT_TRUE(search.sites.empty()) << label;
        EXPECT_EQ(search.n_metals, 0U) << label;
        EXPECT_EQ(search.n_skipped_cofactor, 1U) << label;
    };

    // A complex read from SDF: blank names and no residue data, so every
    // atom shares one residue and the metal's (empty) name.
    OEChem::OEGraphMol sdf;
    for (const auto& [element, xyz] :
         {std::pair<unsigned int, Vec>{OEChem::OEElemNo::Zn, {0.0, 0.0, 0.0}},
          std::pair<unsigned int, Vec>{OEChem::OEElemNo::O, {zn_o, 0.0, 0.0}},
          std::pair<unsigned int, Vec>{OEChem::OEElemNo::N, {0.0, zn_n, 0.0}}}) {
        sdf.SetCoords(sdf.NewAtom(element), xyz.data());
    }
    sdf.SetDimension(3);
    expect_skipped(sdf, "no residue data");

    OEChem::OEGraphMol blank;
    add(blank, OEChem::OEElemNo::Zn, "", "UNL", 1, {0.0, 0.0, 0.0});
    add(blank, OEChem::OEElemNo::O, "", "UNL", 1, {zn_o, 0.0, 0.0});
    add(blank, OEChem::OEElemNo::N, "", "UNL", 1, {0.0, zn_n, 0.0});
    expect_skipped(blank, "blank names");

    // Two zinc atoms named ZN in one residue without alternate locations are
    // two atoms of one group, not altloc copies of one ion.
    OEChem::OEGraphMol pair;
    add(pair, OEChem::OEElemNo::Zn, "ZN", "ZN2", 1, {0.0, 0.0, 0.0});
    add(pair, OEChem::OEElemNo::Zn, "ZN", "ZN2", 1, {3.0, 0.0, 0.0});
    const metal::SiteSearch pair_search = metal::find_sites(pair, THRESHOLD);
    EXPECT_TRUE(pair_search.sites.empty());
    EXPECT_EQ(pair_search.n_skipped_cofactor, 2U);
}

TEST(MetalSites, ManyIons) {
    OEChem::OEGraphMol mol;
    int ion = 1;
    int water = 1000;
    for (int layer = 0; layer < 2; ++layer) {
        for (int row = 0; row < 10; ++row) {
            for (int column = 0; column < 10; ++column) {
                const Vec center{10.0 * column, 10.0 * row, 10.0 * layer};
                add(mol, OEChem::OEElemNo::Zn, "ZN", "ZN", ion++, center);
                for (const Vec& direction : {Vec{1.0, 0.0, 0.0}, Vec{-1.0, 0.0, 0.0},
                                             Vec{0.0, 1.0, 0.0}, Vec{0.0, -1.0, 0.0}}) {
                    add_water(mol, water++, direction, 1.0, center);
                }
            }
        }
    }

    const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
    ASSERT_EQ(search.sites.size(), 200U);
    for (const metal::MetalSite& site : search.sites) {
        EXPECT_EQ(site.ligands.size(), 4U);
        EXPECT_EQ(site.kind, SiteKind::ION);
    }
    EXPECT_EQ(search.n_metals, 200U);
}

TEST(MetalSites, Myoglobin) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");

    const metal::MetalSite site = only_site(metal::find_sites(mol, THRESHOLD));
    EXPECT_EQ(site.kind, SiteKind::HEME);
    EXPECT_EQ(trimmed(site.metal->GetName()), "FE");
    EXPECT_EQ(ligand_labels(site),
              (std::set<std::string>{"HEM 154 NA", "HEM 154 NB", "HEM 154 NC", "HEM 154 ND",
                                     "HIS 93 NE2", "OXY 157 O1"}));
    for (const metal::Ligand& ligand : site.ligands) {
        const std::string name = trimmed(ligand.atom->GetName());
        if (name == "NE2") {
            EXPECT_EQ(ligand.type, DonorType::HIS_N);
        } else if (name == "O1") {
            EXPECT_EQ(ligand.type, DonorType::OTHER);
        } else {
            EXPECT_EQ(ligand.type, DonorType::PORPHYRIN_N) << name;
        }
    }
}

} // namespace Vallis::StructureHealth::test
