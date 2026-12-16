#ifndef VALLIS_STRUCTUREHEALTH_SRC_GEOMETRY_IDEAL_CBETA_H
#define VALLIS_STRUCTUREHEALTH_SRC_GEOMETRY_IDEAL_CBETA_H

#include <array>
#include <string>

namespace Vallis::StructureHealth::geometry {

/// \brief The ideal C-beta position of a residue, given its backbone.
///
/// Follows cctbx mmtbx/validation/cbetadev.py at commit
/// 2855008840fbd4dffc0e3a583132aa1f5873598a: the midpoint of the "NCAB" point
/// place_atom(N, C, CA; dist, angleCAB, dihedralNCAB) and the "CNAB" point
/// place_atom(C, N, CA; dist, angleNAB, dihedralCNAB), with constants for ALA,
/// PRO, the beta-branched VAL, THR, and ILE, and every other residue.
std::array<double, 3> ideal_cbeta(const std::string& residue_name,
                                  const std::array<double, 3>& nitrogen,
                                  const std::array<double, 3>& alpha,
                                  const std::array<double, 3>& carbon);

} // namespace Vallis::StructureHealth::geometry

#endif // VALLIS_STRUCTUREHEALTH_SRC_GEOMETRY_IDEAL_CBETA_H
