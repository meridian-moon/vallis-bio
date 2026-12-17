#include <gtest/gtest.h>

#include "data/metalcoord_reference.h"
#include "metal/counted_ligands.h"
#include "metal/sites.h"
#include "test_helpers.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double MAX_Z = 4.0;
constexpr double STD_DEV_FLOOR = 0.05;

/// The single (Ca, no class, O) distance mode the limits below are read from.
const data::DistanceMode& calcium_oxygen_mode() {
    const data::DistanceMode* found = nullptr;
    for (const data::DistanceMode& row : data::distance_modes()) {
        if (std::string(row.metal) == "Ca" && std::string(row.class_name).empty() &&
            std::string(row.ligand_element) == "O") {
            if (found != nullptr) {
                throw std::runtime_error("more than one (Ca, \"\", O) mode");
            }
            found = &row;
        }
    }
    if (found == nullptr) {
        throw std::runtime_error("no (Ca, \"\", O) mode");
    }
    return *found;
}

/// The distance at which a second carboxylate oxygen of Ca reaches the drop limit.
double calcium_limit(double max_z, double floor = STD_DEV_FLOOR) {
    const data::DistanceMode& mode = calcium_oxygen_mode();
    return mode.mean + max_z * std::max(mode.std_dev, floor);
}

/// A metal and a site assembled by hand, so each ligand's distance is set exactly.
///
/// The helper reads only the stored ligand distances and donor types, so the
/// atoms are spread along x merely to keep the molecule well formed.
class SiteBuilder {
public:
    explicit SiteBuilder(unsigned int element, const std::string& name)
        : element_(element), metal_(add_atom(mol_, element, name, name, 900, 0.0, 0.0, 0.0)) {}

    const OEChem::OEAtomBase* Ligand(unsigned int element, const std::string& name,
                                     const std::string& residue, int number, double distance) {
        OEChem::OEAtomBase* atom = add_atom(mol_, element, name, residue, number,
                                            static_cast<double>(mol_.NumAtoms()), 0.0, 0.0);
        ligands_.push_back({atom, metal::donor_type(atom, element_), distance, 1.0});
        return atom;
    }

    const OEChem::OEAtomBase* Oxygen(const std::string& name, const std::string& residue,
                                     int number, double distance) {
        return Ligand(OEChem::OEElemNo::O, name, residue, number, distance);
    }

    /// The counted ligands' atoms, in the order the helper returns them.
    std::vector<const OEChem::OEAtomBase*> Counted(double max_z = MAX_Z,
                                                   double floor = STD_DEV_FLOOR) const {
        // Sites list ligands by ascending distance, as find_sites does.
        std::vector<metal::Ligand> ligands = ligands_;
        std::stable_sort(
            ligands.begin(), ligands.end(),
            [](const metal::Ligand& a, const metal::Ligand& b) { return a.distance < b.distance; });
        const metal::MetalSite site{metal_, ' ', metal::SiteKind::ION, ligands, {}};
        std::vector<const OEChem::OEAtomBase*> atoms;
        for (const metal::Ligand& ligand : metal::counted_ligands(site, max_z, floor)) {
            atoms.push_back(ligand.atom);
        }
        return atoms;
    }

private:
    OEChem::OEGraphMol mol_;
    unsigned int element_;
    OEChem::OEAtomBase* metal_;
    std::vector<metal::Ligand> ligands_;
};

using Atoms = std::vector<const OEChem::OEAtomBase*>;

} // namespace

TEST(MetalCountedLigands, CarbonsAreDropped) {
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* oe1 = site.Oxygen("OE1", "GLU", 31, 2.43);
    const auto* oe2 = site.Oxygen("OE2", "GLU", 31, 2.38);
    site.Ligand(OEChem::OEElemNo::C, "CD", "GLU", 31, 2.80);
    const auto* water = site.Oxygen("O", "HOH", 400, 2.45);
    EXPECT_EQ(site.Counted(), (Atoms{oe2, oe1, water}));
}

TEST(MetalCountedLigands, FarSecondCarboxylateOxygenIsDropped) {
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* od1 = site.Oxygen("OD1", "ASP", 131, 2.45);
    site.Oxygen("OD2", "ASP", 131, calcium_limit(MAX_Z) + 1e-6);
    const auto* water = site.Oxygen("O", "HOH", 400, 2.40);
    EXPECT_EQ(site.Counted(), (Atoms{water, od1}));
}

TEST(MetalCountedLigands, OnlyTheFartherOxygenIsDropped) {
    // Both oxygens are past the limit; the nearer one still counts.
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* od1 = site.Oxygen("OD1", "ASP", 131, 3.30);
    site.Oxygen("OD2", "ASP", 131, 3.50);
    EXPECT_EQ(site.Counted(), (Atoms{od1}));
}

TEST(MetalCountedLigands, SecondOxygenJustInsideTheLimitIsKept) {
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* od1 = site.Oxygen("OD1", "ASP", 131, 2.45);
    const auto* od2 = site.Oxygen("OD2", "ASP", 131, calcium_limit(MAX_Z) - 1e-6);
    EXPECT_EQ(site.Counted(), (Atoms{od1, od2}));
}

TEST(MetalCountedLigands, LimitIsExclusive) {
    const data::DistanceMode& mode = calcium_oxygen_mode();
    constexpr double DISTANCE = 3.0;
    // The same expression the helper evaluates, so z is the exact boundary.
    const double z = (DISTANCE - mode.mean) / std::max(mode.std_dev, STD_DEV_FLOOR);
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* od1 = site.Oxygen("OD1", "ASP", 131, 2.45);
    const auto* od2 = site.Oxygen("OD2", "ASP", 131, DISTANCE);
    EXPECT_EQ(site.Counted(z), (Atoms{od1, od2}));
    EXPECT_EQ(site.Counted(std::nextafter(z, 0.0)), (Atoms{od1}));
}

TEST(MetalCountedLigands, LoneFarCarboxylateOxygenIsKept) {
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* od1 = site.Oxygen("OD1", "ASP", 129, 2.31);
    // Each of these is far, but its residue's other carboxylate oxygen is not a ligand.
    const auto* od2 = site.Oxygen("OD2", "ASP", 131, 3.50);
    const auto* oe2 = site.Oxygen("OE2", "GLU", 140, 3.55);
    EXPECT_EQ(site.Counted(), (Atoms{od1, od2, oe2}));
}

TEST(MetalCountedLigands, TerminalOxygenHasNoCarboxylatePartner) {
    // OXT pairs with the backbone O, never with a side-chain carboxylate
    // oxygen of its residue.
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* od1 = site.Oxygen("OD1", "ASP", 148, 2.40);
    const auto* oxt = site.Oxygen("OXT", "ASP", 148, 3.50);
    EXPECT_EQ(site.Counted(), (Atoms{od1, oxt}));
}

TEST(MetalCountedLigands, MetalWithoutOxygenModeDropsNothing) {
    for (const data::DistanceMode& row : data::distance_modes()) {
        ASSERT_FALSE(std::string(row.metal) == "Cd" && std::string(row.class_name).empty() &&
                     std::string(row.ligand_element) == "O");
    }
    SiteBuilder site(OEChem::OEElemNo::Cd, "CD");
    const auto* od1 = site.Oxygen("OD1", "ASP", 131, 2.30);
    const auto* od2 = site.Oxygen("OD2", "ASP", 131, 3.60);
    EXPECT_EQ(site.Counted(), (Atoms{od1, od2}));
}

TEST(MetalCountedLigands, LimitScalesWithMaxDistanceZ) {
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* od1 = site.Oxygen("OD1", "ASP", 131, 2.45);
    const double between = (calcium_limit(2.0) + calcium_limit(MAX_Z)) / 2.0;
    const auto* od2 = site.Oxygen("OD2", "ASP", 131, between);
    EXPECT_EQ(site.Counted(MAX_Z), (Atoms{od1, od2}));
    EXPECT_EQ(site.Counted(2.0), (Atoms{od1}));
}

TEST(MetalCountedLigands, StdDevFloorWidensTheLimit) {
    ASSERT_LT(calcium_oxygen_mode().std_dev, 0.2);
    SiteBuilder site(OEChem::OEElemNo::Ca, "CA");
    const auto* od1 = site.Oxygen("OD1", "ASP", 131, 2.45);
    const auto* od2 = site.Oxygen("OD2", "ASP", 131, calcium_limit(MAX_Z) + 0.05);
    EXPECT_EQ(site.Counted(MAX_Z), (Atoms{od1}));
    EXPECT_EQ(site.Counted(MAX_Z, 0.2), (Atoms{od1, od2}));
}

} // namespace Vallis::StructureHealth::test
