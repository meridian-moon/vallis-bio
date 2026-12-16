#ifndef VALLIS_STRUCTUREHEALTH_DETAIL_PEPTIDE_H
#define VALLIS_STRUCTUREHEALTH_DETAIL_PEPTIDE_H

#include "vallis/chem/MolHealth/context.h"

#include <cstddef>
#include <optional>

// Moved from oehealth's src/geometry/measure.h: these assume a polypeptide,
// so they stay with the protein checks, not in vallis-chem's measure.h.
namespace Vallis::StructureHealth {

/// \brief C(i)-N(j) distances at or above this, in angstroms, are chain breaks.
constexpr double PEPTIDE_BOND_CUTOFF = 2.5;

/// \brief The peptide successor of residue i, if it has one.
///
/// Residue j is the successor when it is the next entry in the residue
/// table, both are standard amino acids with the same chain id, C(i) and
/// N(j) are present, and their distance is under PEPTIDE_BOND_CUTOFF.
std::optional<std::size_t> peptide_successor(const Vallis::MolHealth::StructureContext& ctx,
                                             std::size_t i);

/// \brief The peptide predecessor of residue j, if it has one.
std::optional<std::size_t> peptide_predecessor(const Vallis::MolHealth::StructureContext& ctx,
                                               std::size_t j);

} // namespace Vallis::StructureHealth

#endif // VALLIS_STRUCTUREHEALTH_DETAIL_PEPTIDE_H
