#include <gtest/gtest.h>

#include "data/metalcoord_reference.h"
#include "metal/linalg.h"
#include "metal/polyhedra.h"
#include "test_helpers.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double PI = 3.14159265358979323846;

using metal::Matrix3;
using metal::Point;

// The points of one ideal class from ideal_class_points(), metal first.
std::vector<Point> ideal_class(const std::string& name) {
    std::vector<Point> points;
    for (const auto& row : data::ideal_class_points()) {
        if (name == row.class_name) {
            points.push_back({row.x, row.y, row.z});
        }
    }
    return points;
}

std::vector<std::string> ideal_class_names() {
    std::vector<std::string> names;
    for (const auto& row : data::ideal_class_points()) {
        if (row.index == 0) {
            names.emplace_back(row.class_name);
        }
    }
    return names;
}

// u diag(s) v^T.
Matrix3 reconstruct(const metal::Svd3& svd) {
    Matrix3 m{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t k = 0; k < 3; ++k) {
                m[i][j] += svd.u[i][k] * svd.s[k] * svd.v[j][k];
            }
        }
    }
    return m;
}

double max_abs_difference(const Matrix3& a, const Matrix3& b) {
    double worst = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            worst = std::max(worst, std::fabs(a[i][j] - b[i][j]));
        }
    }
    return worst;
}

// The largest deviation of x^T x from the identity.
double orthogonality_error(const Matrix3& x) {
    double worst = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            double dot = 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
                dot += x[k][i] * x[k][j];
            }
            worst = std::max(worst, std::fabs(dot - (i == j ? 1.0 : 0.0)));
        }
    }
    return worst;
}

void expect_valid_svd(const Matrix3& m) {
    const metal::Svd3 svd = metal::svd3(m);
    EXPECT_LT(max_abs_difference(reconstruct(svd), m), 1e-10);
    EXPECT_LT(orthogonality_error(svd.u), 1e-10);
    EXPECT_LT(orthogonality_error(svd.v), 1e-10);
    EXPECT_GE(svd.s[0], svd.s[1]);
    EXPECT_GE(svd.s[1], svd.s[2]);
    EXPECT_GE(svd.s[2], 0.0);
}

// Rodrigues rotation of every point about a unit axis, then scaling and translation.
std::vector<Point> moved(const std::vector<Point>& points, Point axis, double degrees, double scale,
                         const Point& shift) {
    const double length = std::sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    for (double& component : axis) {
        component /= length;
    }
    const double c = std::cos(degrees * PI / 180.0);
    const double s = std::sin(degrees * PI / 180.0);
    std::vector<Point> out;
    out.reserve(points.size());
    for (const Point& p : points) {
        const double dot = axis[0] * p[0] + axis[1] * p[1] + axis[2] * p[2];
        const Point cross{axis[1] * p[2] - axis[2] * p[1], axis[2] * p[0] - axis[0] * p[2],
                          axis[0] * p[1] - axis[1] * p[0]};
        Point r{};
        for (std::size_t k = 0; k < 3; ++k) {
            r[k] = p[k] * c + cross[k] * s + axis[k] * dot * (1.0 - c);
            r[k] = r[k] * scale + shift[k];
        }
        out.push_back(r);
    }
    return out;
}

// The points reordered as points[order[i]].
std::vector<Point> reordered(const std::vector<Point>& points,
                             const std::vector<std::size_t>& order) {
    std::vector<Point> out;
    out.reserve(order.size());
    for (std::size_t i : order) {
        out.push_back(points[i]);
    }
    return out;
}

// The smallest procrustes_distance over every ligand assignment, metal fixed.
double min_over_assignments(const std::vector<Point>& ideal, const std::vector<Point>& observed) {
    std::vector<std::size_t> order(observed.size());
    for (std::size_t i = 0; i < order.size(); ++i) {
        order[i] = i;
    }
    double best = std::numeric_limits<double>::infinity();
    do {
        best = std::min(best, metal::procrustes_distance(ideal, reordered(observed, order)));
    } while (std::next_permutation(order.begin() + 1, order.end()));
    return best;
}

std::vector<Point> scaled_octahedron_with_noise() {
    std::vector<Point> points = ideal_class("octahedral");
    const std::vector<Point> noise{{0.0, 0.0, 0.0},     {0.05, -0.05, 0.05},   {-0.05, 0.05, 0.05},
                                   {0.05, 0.05, -0.05}, {-0.05, -0.05, -0.05}, {0.05, -0.05, -0.05},
                                   {-0.05, 0.05, 0.05}};
    for (std::size_t i = 0; i < points.size(); ++i) {
        for (std::size_t k = 0; k < 3; ++k) {
            points[i][k] = 2.0 * points[i][k] + noise[i][k];
        }
    }
    return points;
}

} // namespace

TEST(Svd3, ReconstructsRandomMatrices) {
    // A fixed seed keeps the matrices, and so any failure, reproducible.
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 engine(20261217);
    std::uniform_real_distribution<double> uniform(-3.0, 3.0);
    for (int trial = 0; trial < 20; ++trial) {
        Matrix3 m{};
        for (auto& row : m) {
            for (double& value : row) {
                value = uniform(engine);
            }
        }
        SCOPED_TRACE(trial);
        expect_valid_svd(m);
    }
}

TEST(Svd3, RankDeficientMatrix) {
    const Matrix3 zero_row{{{1.0, 2.0, 3.0}, {0.0, 0.0, 0.0}, {4.0, 5.0, 6.5}}};
    expect_valid_svd(zero_row);
    EXPECT_LT(metal::svd3(zero_row).s[2], 1e-12);

    // The covariance of points in a plane, as a least-squares plane fit forms
    // it: symmetric and of rank 2, and its smallest singular vector is the
    // plane normal.
    const Point e1{2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0};
    const Point e2{-2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0};
    const Point normal{1.0 / 3.0, -2.0 / 3.0, 2.0 / 3.0};
    const std::vector<std::array<double, 2>> in_plane{
        {1.0, 2.0}, {-1.0, 0.5}, {0.3, -2.0}, {-0.3, -0.5}};
    Matrix3 covariance{};
    for (const auto& ab : in_plane) {
        Point p{};
        for (std::size_t k = 0; k < 3; ++k) {
            p[k] = ab[0] * e1[k] + ab[1] * e2[k];
        }
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                covariance[i][j] += p[i] * p[j];
            }
        }
    }
    expect_valid_svd(covariance);
    const metal::Svd3 svd = metal::svd3(covariance);
    EXPECT_LT(svd.s[2], 1e-12);
    const double along_normal =
        svd.v[0][2] * normal[0] + svd.v[1][2] * normal[1] + svd.v[2][2] * normal[2];
    EXPECT_NEAR(std::fabs(along_normal), 1.0, 1e-12);

    const Matrix3 zero{};
    expect_valid_svd(zero);
}

TEST(Procrustes, IdealClassFitsItself) {
    for (const std::string& name : ideal_class_names()) {
        SCOPED_TRACE(name);
        const std::vector<Point> points = ideal_class(name);
        EXPECT_LT(metal::procrustes_distance(points, points), 1e-9);
    }
}

// Single assignments whose distances MetalCoord's procrustes_fit and
// frobenius_distance give in float64 numpy (scipy's helmert, numpy's svd).
TEST(Procrustes, MatchesNumpyForOneAssignment) {
    const std::vector<Point> octahedron = ideal_class("octahedral");
    const std::vector<Point> swapped_axis =
        reordered(scaled_octahedron_with_noise(), {0, 1, 2, 3, 4, 6, 5});
    EXPECT_NEAR(metal::procrustes_distance(octahedron, swapped_axis), 0.030133536679483947, 1e-9);

    // A planar site makes A^T B rank deficient.
    const std::vector<Point> planar{
        {0.0, 0.0, 0.0}, {2.0, 0.1, 0.0}, {-0.3, 1.9, 0.0}, {-2.1, -0.2, 0.0}, {0.2, -2.0, 0.0}};
    EXPECT_NEAR(metal::procrustes_distance(ideal_class("tetrahedral"), planar), 0.606809778933597,
                1e-9);

    const std::vector<Point> bent{{0.0, 0.0, 0.0}, {1.9, 0.3, 0.1}, {-1.8, 0.4, -0.2}};
    EXPECT_NEAR(metal::procrustes_distance(ideal_class("linear"), bent), 0.11052127257230986, 1e-9);

    // numpy's R = U V^T is not corrected to a proper rotation, so a chiral
    // set fits its mirror image exactly.
    const std::vector<Point> chiral{
        {0.0, 0.0, 0.0}, {1.9, 0.2, 0.3}, {-0.4, 2.1, 0.1}, {-0.2, -0.5, 2.0}, {-1.1, -1.0, -1.2}};
    std::vector<Point> mirrored = chiral;
    for (Point& p : mirrored) {
        p[2] = -p[2];
    }
    EXPECT_LT(metal::procrustes_distance(chiral, mirrored), 1e-9);
}

TEST(Procrustes, RotatedPermutedScaledCopy) {
    const std::vector<std::vector<std::size_t>> orders{{0, 3, 1, 4, 2}, {0, 5, 3, 6, 1, 4, 2}};
    const std::vector<std::string> names{"tetrahedral", "octahedral"};
    for (std::size_t c = 0; c < names.size(); ++c) {
        SCOPED_TRACE(names[c]);
        const std::vector<Point> copy = reordered(
            moved(ideal_class(names[c]), {1.0, 2.0, 3.0}, 37.0, 2.1, {10.0, -5.0, 3.0}), orders[c]);
        const std::optional<metal::ClassFit> fit = metal::best_fit(copy);
        ASSERT_TRUE(fit.has_value());
        EXPECT_EQ(fit->class_name, names[c]);
        EXPECT_LT(fit->distance, 1e-6);
    }
}

// CN 9 has a single class and 9! assignments, the largest search best_fit runs.
TEST(Procrustes, Cn9SearchFindsTheClass) {
    const std::string name = "tricapped-trigonal-prismatic";
    const std::vector<Point> copy =
        reordered(moved(ideal_class(name), {3.0, -1.0, 2.0}, 71.0, 2.4, {-4.0, 8.0, 1.5}),
                  {0, 7, 2, 9, 4, 1, 8, 3, 6, 5});
    const std::optional<metal::ClassFit> fit = metal::best_fit(copy);
    ASSERT_TRUE(fit.has_value());
    EXPECT_EQ(fit->class_name, name);
    EXPECT_LT(fit->distance, 1e-6);
}

TEST(Procrustes, NoiseKeepsTheClass) {
    const std::optional<metal::ClassFit> fit = metal::best_fit(scaled_octahedron_with_noise());
    ASSERT_TRUE(fit.has_value());
    EXPECT_EQ(fit->class_name, "octahedral");
    EXPECT_LT(fit->distance, 0.1);
}

TEST(Procrustes, TetrahedronIsNotSquarePlanar) {
    const std::vector<Point> tetrahedron = ideal_class("tetrahedral");
    const std::vector<Point> square = ideal_class("square-planar");

    const std::optional<metal::ClassFit> tetrahedral_fit = metal::best_fit(tetrahedron);
    ASSERT_TRUE(tetrahedral_fit.has_value());
    EXPECT_EQ(tetrahedral_fit->class_name, "tetrahedral");

    const std::optional<metal::ClassFit> square_fit = metal::best_fit(square);
    ASSERT_TRUE(square_fit.has_value());
    EXPECT_EQ(square_fit->class_name, "square-planar");

    // Well beyond max_procrustes_distance (0.3) under every assignment.
    EXPECT_GT(min_over_assignments(square, tetrahedron), 0.3);
}

TEST(Procrustes, NoFitOutsideCn2To9) {
    EXPECT_FALSE(metal::best_fit({}).has_value());
    EXPECT_FALSE(metal::best_fit({{0.0, 0.0, 0.0}}).has_value());
    EXPECT_FALSE(metal::best_fit({{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}}).has_value());
    std::vector<Point> ten_ligands{{0.0, 0.0, 0.0}};
    for (int i = 0; i < 10; ++i) {
        const double angle = 2.0 * PI * i / 10.0;
        ten_ligands.push_back({2.0 * std::cos(angle), 2.0 * std::sin(angle), 0.3 * (i % 2)});
    }
    EXPECT_FALSE(metal::best_fit(ten_ligands).has_value());
}

TEST(Procrustes, MatchesMetalCoordOnMyoglobinHeme) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    const std::vector<std::pair<int, std::string>> atoms{
        {154, "FE"}, {154, "NA"}, {154, "NB"}, {154, "NC"}, {154, "ND"}, {93, "NE2"}, {157, "O1"}};
    std::vector<Point> site;
    for (const auto& [residue_number, name] : atoms) {
        const OEChem::OEAtomBase* atom = find_atom(mol, residue_number, name);
        ASSERT_NE(atom, nullptr) << name;
        site.push_back(coords(mol, atom));
    }
    const std::optional<metal::ClassFit> fit = metal::best_fit(site);
    ASSERT_TRUE(fit.has_value());
    EXPECT_EQ(fit->class_name, "octahedral");
    EXPECT_NEAR(fit->distance, 0.044, 0.005);
}

} // namespace Vallis::StructureHealth::test
