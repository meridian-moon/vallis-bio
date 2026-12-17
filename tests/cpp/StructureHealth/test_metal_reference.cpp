#include <gtest/gtest.h>

#include "metal/linalg.h"
#include "metal/polyhedra.h"
#include "metal/sites.h"
#include "test_helpers.h"

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double THRESHOLD = 0.5;
constexpr double MAX_PROCRUSTES_DISTANCE = 0.3;

// MetalCoord prints distances to three decimals; the window is wider below
// than above so that a fit no worse than MetalCoord's always passes.
constexpr double DISTANCE_BELOW = 0.02;
constexpr double DISTANCE_ABOVE = 0.005;

using metal::Point;

enum Column {
    FIXTURE,
    CHAIN,
    RESIDUE_NAME,
    RESIDUE_NUMBER,
    INSERT_CODE,
    ALT_LOC,
    METAL_ATOM,
    LIGANDS,
    COORDINATION,
    INITIAL_COORDINATION,
    BEST_CLASS,
    PROCRUSTES,
    CLEANED,
    N_COLUMNS
};

std::vector<std::string> split(const std::string& text, char separator) {
    std::vector<std::string> fields;
    std::stringstream stream(text);
    std::string field;
    while (std::getline(stream, field, separator)) {
        fields.push_back(field);
    }
    if (!text.empty() && text.back() == separator) {
        fields.emplace_back();
    }
    return fields;
}

/// Data rows of tests/data/metalcoord_reference.tsv, without # comments and the header.
std::vector<std::vector<std::string>> read_reference() {
    std::ifstream file(std::string(VALLIS_STRUCTUREHEALTH_TEST_DATA_DIR) +
                       "/metalcoord_reference.tsv");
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
        rows.push_back(split(line, '\t'));
    }
    return rows;
}

// A blank one-character PDB field is written as an empty string.
std::string code(char c) { return c == ' ' ? std::string() : std::string(1, c); }

// chain:residue_name:residue_number:insert_code:atom:alt_loc, as the TSV keys atoms.
std::string atom_key(const OEChem::OEAtomBase* atom) {
    const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(atom);
    return code(residue.GetChainID()) + ":" + trimmed(residue.GetName()) + ":" +
           std::to_string(residue.GetResidueNumber()) + ":" + code(residue.GetInsertCode()) + ":" +
           trimmed(atom->GetName()) + ":" + code(residue.GetAlternateLocation());
}

std::vector<std::string> sorted_ligand_keys(const metal::MetalSite& site) {
    std::vector<std::string> keys;
    keys.reserve(site.ligands.size());
    for (const metal::Ligand& ligand : site.ligands) {
        keys.push_back(atom_key(ligand.atom));
    }
    std::sort(keys.begin(), keys.end());
    return keys;
}

bool matches_row(const metal::MetalSite& site, const std::vector<std::string>& row) {
    const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(site.metal);
    return code(residue.GetChainID()) == row[CHAIN] &&
           trimmed(residue.GetName()) == row[RESIDUE_NAME] &&
           std::to_string(residue.GetResidueNumber()) == row[RESIDUE_NUMBER] &&
           code(residue.GetInsertCode()) == row[INSERT_CODE] &&
           trimmed(site.metal->GetName()) == row[METAL_ATOM] && code(site.view) == row[ALT_LOC];
}

// The metal followed by every ligand the finder returned, carbons included,
// as MetalCoord fits them.
std::vector<Point> site_points(const OEChem::OEMolBase& mol, const metal::MetalSite& site) {
    std::vector<Point> points;
    points.reserve(site.ligands.size() + 1);
    points.push_back(coords(mol, site.metal));
    for (const metal::Ligand& ligand : site.ligands) {
        points.push_back(coords(mol, ligand.atom));
    }
    return points;
}

struct Fixture {
    OEChem::OEGraphMol mol;
    metal::SiteSearch search;
};

} // namespace

TEST(MetalReference, AgreesWithMetalCoord) {
    const std::vector<std::vector<std::string>> rows = read_reference();
    ASSERT_FALSE(rows.empty());

    // Each fixture is read and searched once, however many rows it has.
    std::map<std::string, std::unique_ptr<Fixture>> fixtures;
    for (const std::vector<std::string>& row : rows) {
        ASSERT_EQ(row.size(), static_cast<std::size_t>(N_COLUMNS));
        SCOPED_TRACE(row[FIXTURE] + " " + row[CHAIN] + ":" + row[RESIDUE_NAME] + ":" +
                     row[RESIDUE_NUMBER] + ":" + row[INSERT_CODE] + ":" + row[METAL_ATOM] + ":" +
                     row[ALT_LOC]);

        std::unique_ptr<Fixture>& fixture = fixtures[row[FIXTURE]];
        if (!fixture) {
            fixture = std::make_unique<Fixture>();
            read_test_molecule(fixture->mol, row[FIXTURE]);
            fixture->search = metal::find_sites(fixture->mol, THRESHOLD);
        }

        const auto site = std::find_if(
            fixture->search.sites.begin(), fixture->search.sites.end(),
            [&row](const metal::MetalSite& candidate) { return matches_row(candidate, row); });
        ASSERT_NE(site, fixture->search.sites.end());

        if (row[CLEANED] == "1") {
            EXPECT_EQ(site->ligands.size(), std::stoul(row[INITIAL_COORDINATION]));
            const std::optional<metal::ClassFit> fit =
                metal::best_fit(site_points(fixture->mol, *site));
            ASSERT_TRUE(fit.has_value());
            EXPECT_GT(fit->distance, MAX_PROCRUSTES_DISTANCE);
            continue;
        }

        ASSERT_EQ(row[CLEANED], "0");
        EXPECT_EQ(sorted_ligand_keys(*site), split(row[LIGANDS], ';'));
        EXPECT_EQ(site->ligands.size(), std::stoul(row[COORDINATION]));
        // An empty class (procrustes -1.000) is a site for which MetalCoord
        // listed no non-sandwich class; only its ligands are compared.
        if (row[BEST_CLASS].empty()) {
            continue;
        }
        const std::optional<metal::ClassFit> fit =
            metal::best_fit(site_points(fixture->mol, *site));
        ASSERT_TRUE(fit.has_value());
        EXPECT_EQ(fit->class_name, row[BEST_CLASS]);
        const double procrustes = std::stod(row[PROCRUSTES]);
        EXPECT_GE(fit->distance, procrustes - DISTANCE_BELOW);
        EXPECT_LE(fit->distance, procrustes + DISTANCE_ABOVE);
    }
}

} // namespace Vallis::StructureHealth::test
