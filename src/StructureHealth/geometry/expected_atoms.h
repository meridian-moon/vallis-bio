#ifndef VALLIS_STRUCTUREHEALTH_SRC_GEOMETRY_EXPECTED_ATOMS_H
#define VALLIS_STRUCTUREHEALTH_SRC_GEOMETRY_EXPECTED_ATOMS_H

#include <string>
#include <vector>

namespace Vallis::StructureHealth::geometry {

/// \brief The heavy atoms a standard amino-acid residue should have, without OXT.
///
/// The names are those in the residue's rows of the generated Engh & Huber
/// bond table, in order of first appearance (row order, then atom1 before
/// atom2). Rows of a named variant count only for the residue's first variant
/// in the table, so the HIS tautomers share one list. The lists are built once.
///
/// \returns An empty list for a name that is not one of the 20 standard residues.
const std::vector<std::string>& expected_heavy_atoms(const std::string& residue_name);

} // namespace Vallis::StructureHealth::geometry

#endif // VALLIS_STRUCTUREHEALTH_SRC_GEOMETRY_EXPECTED_ATOMS_H
