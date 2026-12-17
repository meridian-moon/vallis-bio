#ifndef VALLIS_STRUCTUREHEALTH_DATA_METALCOORD_REFERENCE_H
#define VALLIS_STRUCTUREHEALTH_DATA_METALCOORD_REFERENCE_H

#include "vallis/chem/MolHealth/detail/row_span.h"

namespace Vallis::StructureHealth::data {

// The table view is shared with vallis-chem's Allen table; naming it here
// keeps the generated table sources free of cross-repository qualifiers.
using Vallis::MolHealth::data::RowSpan;

/// \brief One point of an ideal coordination polyhedron from MetalCoord's ``ideal.csv``.
///
/// Index 0 is the metal at the origin; indices 1 to ``coordination`` are the
/// ligand positions. Each class is translated so its metal is at the origin,
/// as MetalCoord's fit does before fitting. Rows keep the file's order. Only
/// classes with coordination 2 to 9 that are not sandwich classes are present.
struct IdealClassPoint {
    const char* class_name;
    int coordination;
    int index;
    double x;
    double y;
    double z;
};

/// \brief One mode of a metal-ligand distance distribution, in angstroms.
///
/// ``class_name`` is "" for the (metal, ligand element) group over all
/// classes. Ligand elements are N, O, S, Cl, Br, and I. A group's modes are
/// numbered from 0 in increasing mean, and ``count`` is the number of
/// distances in the group, the same for each of its modes. Groups with fewer
/// than 30 distances are absent.
struct DistanceMode {
    const char* metal;
    const char* class_name;
    const char* ligand_element;
    int mode;
    double mean;
    double std_dev;
    int count;
};

/// \brief A class holding at least 5% of a metal's COD sites.
///
/// The fraction uses all of the metal's sites as the denominator. Only
/// classes present in ideal_class_points() are kept, since no site can be
/// fitted to a class without an ideal polyhedron.
struct GenericClass {
    const char* metal;
    const char* class_name;
    int coordination;
    double fraction;
};

/// \brief A coordination number held by at least 5% of a metal's COD sites.
///
/// Judged independently of the classes, so a coordination number can appear
/// although none of its classes reaches 5%. Only coordination numbers 2 to 9
/// are present.
struct GenericCoordination {
    const char* metal;
    int coordination;
    double fraction;
};

/// \brief gemmi's covalent radius of an element, in angstroms.
///
/// Every element gemmi defines is present, because any non-hydrogen atom can
/// be a ligand candidate.
struct CovalentRadius {
    const char* element;
    double radius;
};

RowSpan<IdealClassPoint> ideal_class_points();
RowSpan<DistanceMode> distance_modes();
RowSpan<GenericClass> generic_classes();
RowSpan<GenericCoordination> generic_coordinations();
RowSpan<CovalentRadius> covalent_radii();

/// \brief The version of the MetalCoord package the tables were generated from.
const char* metalcoord_version();

} // namespace Vallis::StructureHealth::data

#endif // VALLIS_STRUCTUREHEALTH_DATA_METALCOORD_REFERENCE_H
