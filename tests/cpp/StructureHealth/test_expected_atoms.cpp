#include <gtest/gtest.h>

#include "geometry/expected_atoms.h"
#include "test_helpers.h"
#include "vallis/chem/MolHealth/context.h"

#include <algorithm>
#include <map>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::test {

TEST(ExpectedAtoms, HeavyAtomCountsOfTheTwentyResidues) {
    const std::map<std::string, std::size_t> counts = {
        {"ALA", 5}, {"ARG", 11}, {"ASN", 8}, {"ASP", 8},  {"CYS", 6},  {"GLN", 9}, {"GLU", 9},
        {"GLY", 4}, {"HIS", 10}, {"ILE", 8}, {"LEU", 8},  {"LYS", 9},  {"MET", 8}, {"PHE", 11},
        {"PRO", 7}, {"SER", 6},  {"THR", 7}, {"TRP", 14}, {"TYR", 12}, {"VAL", 7}};
    for (const auto& [name, count] : counts) {
        EXPECT_EQ(geometry::expected_heavy_atoms(name).size(), count) << name;
    }
    EXPECT_TRUE(geometry::expected_heavy_atoms("MSE").empty());
    EXPECT_TRUE(geometry::expected_heavy_atoms("HOH").empty());
}

TEST(ExpectedAtoms, OrderOfFirstAppearanceWithoutOxt) {
    EXPECT_EQ(geometry::expected_heavy_atoms("LYS"),
              (std::vector<std::string>{"CA", "CB", "C", "CG", "CD", "CE", "NZ", "O", "N"}));
    EXPECT_EQ(
        geometry::expected_heavy_atoms("HIS"),
        (std::vector<std::string>{"CA", "CB", "C", "CG", "CD2", "NE2", "CE1", "ND1", "O", "N"}));
}

TEST(ExpectedAtoms, EveryCrambinResidueMatchesItsList) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const StructureContext ctx(mol);
    ASSERT_EQ(ctx.GetResidues().size(), 46U);
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        std::vector<std::string> names;
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            // ASN 46 ends the chain with OXT, which the lists leave out.
            if (trimmed(atom->GetName()) != "OXT") {
                names.push_back(trimmed(atom->GetName()));
            }
        }
        std::vector<std::string> expected = geometry::expected_heavy_atoms(residue.name);
        std::sort(names.begin(), names.end());
        std::sort(expected.begin(), expected.end());
        EXPECT_EQ(names, expected) << residue.name << " " << residue.number;
    }
}

} // namespace Vallis::StructureHealth::test
