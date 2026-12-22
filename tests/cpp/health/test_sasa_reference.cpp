#include <gtest/gtest.h>

#include "data/protor_radii.h"
#include "test_helpers.h"
#include "vallis/chem/health/detail/sasa.h"

#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace vallis::bio::health::test {

namespace {

using vallis::chem::health::geometry::SasaSphere;

/// Split one CSV line on commas; the reference files never quote fields.
std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) {
        fields.push_back(field);
    }
    if (!line.empty() && line.back() == ',') {
        fields.emplace_back();
    }
    return fields;
}

/// Data rows of a tests/data CSV, without its # comments and header line.
std::vector<std::vector<std::string>> read_csv(const std::string& file_name) {
    std::ifstream file(std::string(VALLIS_BIO_HEALTH_TEST_DATA_DIR) + "/" + file_name);
    std::vector<std::vector<std::string>> rows;
    std::string line;
    bool header = true;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        if (header) {
            header = false;
            continue;
        }
        rows.push_back(split_csv(line));
    }
    return rows;
}

// Chain, residue number, insert code, atom name.
using AtomKey = std::tuple<std::string, int, std::string, std::string>;

struct Reference {
    double radius;
    double area;
};

/// Compare per-atom areas with the FreeSASA reference for one structure.
///
/// The spheres are the structure as the reference saw it: ATOM records of
/// standard residues, heavy atoms only, ProtOr radii.
void expect_matches_freesasa(const std::string& pdb) {
    std::map<AtomKey, Reference> reference;
    for (const auto& row : read_csv("freesasa_protor_reference.csv")) {
        if (row[0] == pdb) {
            reference[{row[1], std::stoi(row[2]), row[3], row[5]}] = {std::stod(row[6]),
                                                                      std::stod(row[7])};
        }
    }
    ASSERT_FALSE(reference.empty()) << pdb;

    OEChem::OEGraphMol mol;
    read_test_molecule(mol, pdb);
    std::vector<SasaSphere> spheres;
    std::vector<std::size_t> targets;
    std::vector<AtomKey> keys;
    std::vector<double> radii;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(atom);
        const std::string residue_name = trimmed(residue.GetName());
        if (residue.IsHetAtom() || atom->GetAtomicNum() == OEChem::OEElemNo::H) {
            continue;
        }
        const auto radius = data::protor_radius(residue_name, trimmed(atom->GetName()));
        if (!radius) {
            continue;
        }
        std::array<double, 3> xyz{};
        mol.GetCoords(atom, xyz.data());
        const char insert = residue.GetInsertCode();
        const AtomKey key{std::string(1, residue.GetChainID()), residue.GetResidueNumber(),
                          insert == ' ' ? "" : std::string(1, insert), trimmed(atom->GetName())};
        if (reference.count(key) != 0) {
            targets.push_back(spheres.size());
            keys.push_back(key);
            radii.push_back(*radius);
        }
        spheres.push_back({xyz, *radius, ' '});
    }
    ASSERT_EQ(targets.size(), reference.size()) << pdb;

    const std::vector<double> areas =
        vallis::chem::health::geometry::solvent_accessible_areas(spheres, targets, 1.4);
    double ours = 0.0;
    double theirs = 0.0;
    for (std::size_t t = 0; t < targets.size(); ++t) {
        const Reference& expected = reference.at(keys[t]);
        SCOPED_TRACE(pdb + " " + std::get<0>(keys[t]) + " " + std::to_string(std::get<1>(keys[t])) +
                     std::get<2>(keys[t]) + " " + std::get<3>(keys[t]));
        EXPECT_NEAR(radii[t], expected.radius, 1e-6);
        EXPECT_NEAR(areas[t], expected.area, 1.5);
        if (expected.area == 0.0) {
            EXPECT_LE(areas[t], 1.0);
        }
        ours += areas[t];
        theirs += expected.area;
    }
    EXPECT_NEAR(ours, theirs, 0.01 * theirs) << pdb;
}

} // namespace

TEST(ProtorRadii, MatchEveryFreesasaEntry) {
    const auto rows = read_csv("freesasa_protor_radii.csv");
    ASSERT_EQ(rows.size(), data::protor_radii().size());
    for (const auto& row : rows) {
        SCOPED_TRACE(row[0] + " " + row[1]);
        const auto radius = data::protor_radius(row[0], row[1]);
        ASSERT_TRUE(radius.has_value());
        EXPECT_NEAR(*radius, std::stod(row[2]), 1e-6);
    }
}

TEST(ProtorRadii, SortedAndExactLookup) {
    std::vector<std::pair<std::string, std::string>> keys;
    for (const data::ProtorRadius& row : data::protor_radii()) {
        keys.emplace_back(row.residue, row.atom);
    }
    EXPECT_TRUE(std::is_sorted(keys.begin(), keys.end()));
    EXPECT_EQ(std::adjacent_find(keys.begin(), keys.end()), keys.end());
    EXPECT_FALSE(data::protor_radius("ALA", "CG").has_value());
    EXPECT_FALSE(data::protor_radius("HOH", "O").has_value());
    EXPECT_FALSE(data::protor_radius("ala", "N").has_value());
    EXPECT_EQ(data::protor_radius("TYR", "OH"), std::optional<double>(1.46));
}

TEST(ProtorRadii, SasaRadiusFallsBackToBondi) {
    OEChem::OEGraphMol mol;
    // Padded names, as the PDB reader stores them, still find ProtOr entries.
    OEChem::OEAtomBase* og = add_atom(mol, OEChem::OEElemNo::O, " OG ", "SER", 1, 0, 0, 0);
    // A standard residue atom the table lacks takes the Bondi radius.
    OEChem::OEAtomBase* odd = add_atom(mol, OEChem::OEElemNo::S, "SX", "SER", 1, 0, 0, 0);
    // An atom of a non-standard residue takes the Bondi radius too.
    OEChem::OEAtomBase* ligand_o = add_atom(mol, OEChem::OEElemNo::O, "OG", "LIG", 2, 0, 0, 0);
    // OEGetBondiVdWRadius returns 2.0 for most elements it lacks; only element 0
    // (a dummy atom) returns 0, which takes the 2.0 fallback.
    OEChem::OEAtomBase* metal = add_atom(mol, 0U, "XX", "LIG", 2, 0, 0, 0);
    EXPECT_EQ(std::optional<double>(data::sasa_radius(og)), data::protor_radius("SER", "OG"));
    EXPECT_DOUBLE_EQ(data::sasa_radius(odd), OEChem::OEGetBondiVdWRadius(OEChem::OEElemNo::S));
    EXPECT_DOUBLE_EQ(data::sasa_radius(ligand_o), OEChem::OEGetBondiVdWRadius(OEChem::OEElemNo::O));
    ASSERT_DOUBLE_EQ(OEChem::OEGetBondiVdWRadius(0U), 0.0);
    EXPECT_DOUBLE_EQ(data::sasa_radius(metal), 2.0);
}

TEST(SasaReference, CrambinMatchesFreesasa) { expect_matches_freesasa("1crn.pdb"); }

TEST(SasaReference, MyoglobinMatchesFreesasa) { expect_matches_freesasa("1A6M.pdb"); }

} // namespace vallis::bio::health::test
