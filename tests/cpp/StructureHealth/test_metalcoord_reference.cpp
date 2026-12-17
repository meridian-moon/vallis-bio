#include <gtest/gtest.h>

#include "data/metalcoord_reference.h"

#include <array>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr std::array<const char*, 10> SCOPED_METALS = {"Na", "K",  "Mg", "Ca", "Mn",
                                                       "Fe", "Co", "Ni", "Cu", "Zn"};

bool starts_with(const char* text, const char* prefix) {
    return std::strncmp(text, prefix, std::strlen(prefix)) == 0;
}

std::set<std::string> generic_class_names(const std::string& metal) {
    std::set<std::string> names;
    for (const auto& row : data::generic_classes()) {
        if (metal == row.metal) {
            names.insert(row.class_name);
        }
    }
    return names;
}

std::set<int> generic_coordination_numbers(const std::string& metal) {
    std::set<int> numbers;
    for (const auto& row : data::generic_coordinations()) {
        if (metal == row.metal) {
            numbers.insert(row.coordination);
        }
    }
    return numbers;
}

} // namespace

TEST(MetalCoordReference, VersionIs027) { EXPECT_STREQ(data::metalcoord_version(), "0.2.7"); }

TEST(MetalCoordReference, IdealClassesCoverCn2To9WithoutSandwiches) {
    std::map<std::string, std::vector<data::IdealClassPoint>> classes;
    for (const auto& row : data::ideal_class_points()) {
        classes[row.class_name].push_back(row);
    }
    ASSERT_FALSE(classes.empty());

    std::set<int> coordinations;
    for (const auto& [name, points] : classes) {
        EXPECT_FALSE(starts_with(name.c_str(), "sandwich")) << name;
        const int coordination = points.front().coordination;
        coordinations.insert(coordination);
        ASSERT_EQ(points.size(), static_cast<size_t>(coordination) + 1) << name;
        for (size_t i = 0; i < points.size(); ++i) {
            EXPECT_EQ(points[i].index, static_cast<int>(i)) << name;
            EXPECT_EQ(points[i].coordination, coordination) << name;
        }
        EXPECT_NEAR(points[0].x, 0.0, 1e-9) << name;
        EXPECT_NEAR(points[0].y, 0.0, 1e-9) << name;
        EXPECT_NEAR(points[0].z, 0.0, 1e-9) << name;
    }
    EXPECT_EQ(coordinations, (std::set<int>{2, 3, 4, 5, 6, 7, 8, 9}));

    ASSERT_EQ(classes.count("tetrahedral"), 1U);
    EXPECT_EQ(classes["tetrahedral"].front().coordination, 4);
    ASSERT_EQ(classes.count("pentagonal-bipyramid"), 1U);
    EXPECT_EQ(classes["pentagonal-bipyramid"].front().coordination, 7);
    ASSERT_EQ(classes.count("tricapped-trigonal-prismatic"), 1U);
    EXPECT_EQ(classes["tricapped-trigonal-prismatic"].front().coordination, 9);
}

TEST(MetalCoordReference, GemmiRadii) {
    const std::map<std::string, double> expected = {
        {"Zn", 1.22}, {"N", 0.71},  {"O", 0.66}, {"S", 1.05},  {"Fe", 1.32}, {"Cu", 1.32},
        {"Ca", 1.76}, {"Na", 1.66}, {"K", 2.03}, {"Mg", 1.41}, {"C", 0.73},
    };
    std::map<std::string, double> radii;
    for (const auto& row : data::covalent_radii()) {
        radii[row.element] = row.radius;
    }
    for (const auto& [element, radius] : expected) {
        ASSERT_EQ(radii.count(element), 1U) << element;
        EXPECT_NEAR(radii[element], radius, 1e-6) << element;
    }
}

TEST(MetalCoordReference, ZincGenericClassesAtOrAboveFivePercent) {
    EXPECT_EQ(generic_class_names("Zn"),
              (std::set<std::string>{"tetrahedral", "octahedral", "trigonal-bipyramid",
                                     "square-pyramid"}));
    EXPECT_EQ(generic_class_names("Zn").count("trigonal-pyramid"), 0U);
    for (const auto& row : data::generic_classes()) {
        EXPECT_GE(row.fraction, 0.05) << row.metal << " " << row.class_name;
    }
}

TEST(MetalCoordReference, GenericExpectationsStayInsideCn2To9) {
    std::map<std::string, int> ideal_coordinations;
    for (const auto& row : data::ideal_class_points()) {
        ideal_coordinations[row.class_name] = row.coordination;
    }
    for (const auto& row : data::generic_classes()) {
        EXPECT_FALSE(starts_with(row.class_name, "sandwich")) << row.metal << " " << row.class_name;
        EXPECT_GE(row.coordination, 2) << row.metal << " " << row.class_name;
        EXPECT_LE(row.coordination, 9) << row.metal << " " << row.class_name;
        // A class without an ideal polyhedron can never be fitted, so it cannot be expected.
        ASSERT_EQ(ideal_coordinations.count(row.class_name), 1U)
            << row.metal << " " << row.class_name;
        EXPECT_EQ(ideal_coordinations[row.class_name], row.coordination)
            << row.metal << " " << row.class_name;
    }
    for (const auto& row : data::generic_coordinations()) {
        EXPECT_GE(row.coordination, 2) << row.metal;
        EXPECT_LE(row.coordination, 9) << row.metal;
        EXPECT_GE(row.fraction, 0.05) << row.metal << " " << row.coordination;
    }
    for (const char* metal : SCOPED_METALS) {
        EXPECT_FALSE(generic_class_names(metal).empty()) << metal;
        EXPECT_FALSE(generic_coordination_numbers(metal).empty()) << metal;
    }
    // Fe's sandwich_5_5 (27% of its sites) and CN 10 are outside the fitted classes.
    EXPECT_EQ(generic_class_names("Fe"), (std::set<std::string>{"octahedral", "tetrahedral"}));
    EXPECT_EQ(generic_coordination_numbers("Fe"), (std::set<int>{4, 5, 6}));
}

TEST(MetalCoordReference, GenericCoordinationsAreIndependentOfClasses) {
    // No Mg CN 5 class reaches 5%, but CN 5 as a whole does.
    EXPECT_EQ(generic_coordination_numbers("Mg"), (std::set<int>{4, 5, 6}));
    EXPECT_EQ(generic_coordination_numbers("Zn"), (std::set<int>{4, 5, 6}));
}

TEST(MetalCoordReference, DistanceModesAreOrderedAndCounted) {
    using GroupKey = std::tuple<std::string, std::string, std::string>;
    std::map<GroupKey, std::vector<data::DistanceMode>> groups;
    for (const auto& row : data::distance_modes()) {
        EXPECT_GE(row.count, 30) << row.metal << " " << row.class_name << " " << row.ligand_element;
        EXPECT_GT(row.std_dev, 0.0)
            << row.metal << " " << row.class_name << " " << row.ligand_element;
        EXPECT_GT(row.mean, 1.0) << row.metal << " " << row.class_name << " " << row.ligand_element;
        EXPECT_LT(row.mean, 4.0) << row.metal << " " << row.class_name << " " << row.ligand_element;
        groups[{row.metal, row.class_name, row.ligand_element}].push_back(row);
    }
    for (const auto& [key, modes] : groups) {
        const auto& [metal, class_name, element] = key;
        for (size_t i = 0; i < modes.size(); ++i) {
            EXPECT_EQ(modes[i].mode, static_cast<int>(i))
                << metal << " " << class_name << " " << element;
            EXPECT_EQ(modes[i].count, modes.front().count) << metal << " " << class_name;
            if (i > 0) {
                EXPECT_GT(modes[i].mean, modes[i - 1].mean)
                    << metal << " " << class_name << " " << element;
            }
        }
    }
    EXPECT_EQ(groups.count({"Zn", "", "N"}), 1U);
    EXPECT_EQ(groups.count({"Zn", "tetrahedral", "S"}), 1U);
}

} // namespace Vallis::StructureHealth::test
