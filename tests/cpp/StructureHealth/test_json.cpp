#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/bond_lengths.h"
#include "vallis/chem/MolHealth/json.h"

#include <nlohmann/json.hpp>

namespace Vallis::StructureHealth::test {

namespace {

using Json = nlohmann::ordered_json;

} // namespace

// vallis-chem's half round-trips one of its own checks; this half keeps the
// round trip of a protein check's result.
TEST(ToJson, RealResultRoundTrips) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const Json root = Json::parse(to_json(BondLengthAssessment().Run(mol)));
    EXPECT_EQ(root["assessment"], "bond_lengths");
    EXPECT_TRUE(root["metrics"].contains("n_assessed"));
}

} // namespace Vallis::StructureHealth::test
