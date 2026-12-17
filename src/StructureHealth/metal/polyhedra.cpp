#include "metal/polyhedra.h"

#include "data/metalcoord_reference.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace Vallis::StructureHealth::metal {

namespace {

// ideal.csv's non-sandwich classes cover coordination numbers 2 to 9.
constexpr std::size_t MIN_LIGANDS = 2;
constexpr std::size_t MAX_LIGANDS = 9;

Point minus(const Point& a, const Point& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

double dot(const Point& a, const Point& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

} // namespace

double procrustes_distance(const std::vector<Point>& ideal, const std::vector<Point>& observed) {
    if (ideal.size() != observed.size() || ideal.size() < 2) {
        throw std::invalid_argument(
            "procrustes_distance needs two point sets of the same size, at least two points");
    }
    const std::size_t n = ideal.size();

    // procrustes_fit (metalCoord/correspondense/procrustes.py). The sums of
    // the points and of their squared lengths are gathered here for the
    // preshape norms below. Structured bindings name matrix and vector
    // elements once, which keeps this inner step of best_fit's search cheap
    // in unoptimized builds, where every operator[] is a call.
    Matrix3 atb{};
    auto& [atb0, atb1, atb2] = atb;
    auto& [m00, m01, m02] = atb0;
    auto& [m10, m11, m12] = atb1;
    auto& [m20, m21, m22] = atb2;
    double ata = 0.0;
    double btb = 0.0;
    Point sum_ideal{};
    Point sum_observed{};
    auto& [sax, say, saz] = sum_ideal;
    auto& [sbx, sby, sbz] = sum_observed;
    for (std::size_t j = 0; j < n; ++j) {
        const auto& [ax, ay, az] = ideal[j];
        const auto& [bx, by, bz] = observed[j];
        m00 += ax * bx;
        m01 += ax * by;
        m02 += ax * bz;
        m10 += ay * bx;
        m11 += ay * by;
        m12 += ay * bz;
        m20 += az * bx;
        m21 += az * by;
        m22 += az * bz;
        ata += ax * ax + ay * ay + az * az;
        btb += bx * bx + by * by + bz * bz;
        sax += ax;
        say += ay;
        saz += az;
        sbx += bx;
        sby += by;
        sbz += bz;
    }

    // R = U V^T, with no reflection correction, and c = tr(R^T A^T B) / tr(A^T A).
    const Svd3 svd = svd3(atb);
    const auto& [u0, u1, u2] = svd.u;
    const auto& [v0, v1, v2] = svd.v;
    const auto rotation_entry = [](const Point& u_row, const Point& v_row) {
        return u_row[0] * v_row[0] + u_row[1] * v_row[1] + u_row[2] * v_row[2];
    };
    const Matrix3 rotation{
        {{rotation_entry(u0, v0), rotation_entry(u0, v1), rotation_entry(u0, v2)},
         {rotation_entry(u1, v0), rotation_entry(u1, v1), rotation_entry(u1, v2)},
         {rotation_entry(u2, v0), rotation_entry(u2, v1), rotation_entry(u2, v2)}}};
    const auto& [r0, r1, r2] = rotation;
    const double trace = dot(r0, atb0) + dot(r1, atb1) + dot(r2, atb2);
    const double scale = trace / ata;
    // Row j of approx = scale * A * R is ideal[j] times these scaled rows.
    const auto& [r00, r01, r02] = r0;
    const auto& [r10, r11, r12] = r1;
    const auto& [r20, r21, r22] = r2;
    const double s00 = scale * r00;
    const double s01 = scale * r01;
    const double s02 = scale * r02;
    const double s10 = scale * r10;
    const double s11 = scale * r11;
    const double s12 = scale * r12;
    const double s20 = scale * r20;
    const double s21 = scale * r21;
    const double s22 = scale * r22;

    // frobenius_distance. H^T H = I - 1 1^T / n, so ||H X||_F^2 is
    // sum |x_j|^2 - |sum x_j|^2 / n, and R, being orthogonal, leaves the norm
    // of A unchanged: ||H approx||_F = |scale| ||H A||_F.
    const auto count_n = static_cast<double>(n);
    const double norm_approx =
        std::fabs(scale) * std::sqrt(ata - dot(sum_ideal, sum_ideal) / count_n);
    const double norm_observed = std::sqrt(btb - dot(sum_observed, sum_observed) / count_n);
    // Row k of H is 1 in columns 0..k and -(k + 1) in column k + 1, over
    // sqrt((k + 1)(k + 2)), so running sums give each row of H X without
    // forming H or either product, keeping the search allocation-free.
    double prefix_ax = 0.0;
    double prefix_ay = 0.0;
    double prefix_az = 0.0;
    double prefix_bx = 0.0;
    double prefix_by = 0.0;
    double prefix_bz = 0.0;
    double squared = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        const auto& [ax, ay, az] = ideal[j];
        const auto& [bx, by, bz] = observed[j];
        const double px = ax * s00 + ay * s10 + az * s20;
        const double py = ax * s01 + ay * s11 + az * s21;
        const double pz = ax * s02 + ay * s12 + az * s22;
        if (j > 0) {
            // Helmert row k = j - 1.
            const auto count = static_cast<double>(j);
            const double weight = 1.0 / std::sqrt(count * (count + 1.0));
            const double weight_approx = weight / norm_approx;
            const double weight_observed = weight / norm_observed;
            const double dx = weight_approx * (prefix_ax - count * px) -
                              weight_observed * (prefix_bx - count * bx);
            const double dy = weight_approx * (prefix_ay - count * py) -
                              weight_observed * (prefix_by - count * by);
            const double dz = weight_approx * (prefix_az - count * pz) -
                              weight_observed * (prefix_bz - count * bz);
            squared += dx * dx + dy * dy + dz * dz;
        }
        prefix_ax += px;
        prefix_ay += py;
        prefix_az += pz;
        prefix_bx += bx;
        prefix_by += by;
        prefix_bz += bz;
    }
    return std::sqrt(squared);
}

std::optional<ClassFit> best_fit(const std::vector<Point>& observed) {
    if (observed.size() < MIN_LIGANDS + 1 || observed.size() > MAX_LIGANDS + 1) {
        return std::nullopt;
    }
    const std::size_t n_points = observed.size();
    std::vector<Point> centered;
    centered.reserve(n_points);
    for (const Point& point : observed) {
        centered.push_back(minus(point, observed[0]));
    }

    std::optional<ClassFit> best;
    std::vector<Point> ideal;
    ideal.reserve(n_points);
    std::vector<Point> permuted(n_points);
    permuted[0] = centered[0];
    Point ideal_metal{};
    for (const auto& row : data::ideal_class_points()) {
        if (static_cast<std::size_t>(row.coordination) + 1 != n_points) {
            continue;
        }
        const Point point{row.x, row.y, row.z};
        if (row.index == 0) {
            ideal.clear();
            ideal_metal = point;
        }
        ideal.push_back(minus(point, ideal_metal));
        if (ideal.size() < n_points) {
            continue;
        }

        // Ligand j of the assignment is observed ligand order[j]; the metal
        // stays first, so only order[1..] is permuted.
        std::array<std::size_t, MAX_LIGANDS + 1> order{};
        std::iota(order.begin(), order.end(), std::size_t{0});
        double class_distance = std::numeric_limits<double>::infinity();
        do {
            for (std::size_t j = 1; j < n_points; ++j) {
                permuted[j] = centered[order[j]];
            }
            // std::min keeps the running minimum when a distance is NaN.
            class_distance = std::min(class_distance, procrustes_distance(ideal, permuted));
        } while (std::next_permutation(order.begin() + 1, order.begin() + n_points));

        if (class_distance < (best ? best->distance : std::numeric_limits<double>::infinity())) {
            best = ClassFit{row.class_name, class_distance};
        }
    }
    return best;
}

} // namespace Vallis::StructureHealth::metal
