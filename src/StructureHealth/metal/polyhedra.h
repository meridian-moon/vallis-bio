#ifndef VALLIS_STRUCTUREHEALTH_SRC_METAL_POLYHEDRA_H
#define VALLIS_STRUCTUREHEALTH_SRC_METAL_POLYHEDRA_H

#include "metal/linalg.h"

#include <optional>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::metal {

/// \brief MetalCoord 0.2.7's Procrustes distance between ideal and observed points.
///
/// Both sets are metal first and already centered on the metal, and row i of
/// one is matched to row i of the other. As MetalCoord's procrustes_fit, the
/// ideal set A is fitted to the observed set B by R = U V^T from
/// A^T B = U S V^T, without correcting R to a proper rotation (numpy's
/// convention), and by the scale c = tr(R^T A^T B) / tr(A^T A). The distance
/// is frobenius_distance: ||preshape(c A R) - preshape(B)||_F, where
/// preshape(X) = H X / ||H X||_F and H is scipy.linalg.helmert(n), the
/// Helmert matrix without its first row.
///
/// \throws std::invalid_argument if the sets differ in size or have fewer than two points.
double procrustes_distance(const std::vector<Point>& ideal, const std::vector<Point>& observed);

/// \brief The ideal polyhedron that fits a site best.
struct ClassFit {
    std::string class_name;
    double distance; ///< procrustes_distance under the best ligand assignment.
};

/// \brief Fit a site to every ideal class of its coordination number.
///
/// observed holds the metal followed by its ligands. Both it and each ideal
/// class of data::ideal_class_points() with as many ligands are centered on
/// their first point, and procrustes_distance is minimized over every
/// assignment of observed ligands to ideal ligand positions, the metal
/// staying matched to the ideal metal (up to 9! assignments). The class with
/// the smallest distance wins; a tie goes to the class listed first.
///
/// \returns std::nullopt when there are fewer than 2 or more than 9 ligands,
///     the coordination numbers with no ideal class, or when no assignment
///     gives a defined distance (all points coinciding).
std::optional<ClassFit> best_fit(const std::vector<Point>& observed);

} // namespace Vallis::StructureHealth::metal

#endif // VALLIS_STRUCTUREHEALTH_SRC_METAL_POLYHEDRA_H
