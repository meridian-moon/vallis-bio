#ifndef VALLIS_STRUCTUREHEALTH_DATA_PROTOR_RADII_H
#define VALLIS_STRUCTUREHEALTH_DATA_PROTOR_RADII_H

#include "vallis/chem/MolHealth/detail/row_span.h"

#include <oechem.h>

#include <optional>
#include <string>

namespace Vallis::StructureHealth::data {

// The table view is shared with vallis-chem's Allen table; naming it here
// keeps the generated table sources free of cross-repository qualifiers.
using Vallis::MolHealth::data::RowSpan;

/// \brief One ProtOr united-atom radius (Tsai et al., 1999), in angstroms.
struct ProtorRadius {
    const char* residue;
    const char* atom;
    double radius;
};

/// \brief The ProtOr radii of the 20 standard residues, ordered by residue and atom name.
RowSpan<ProtorRadius> protor_radii();

/// \brief The ProtOr radius for a residue and atom name, both compared exactly.
/// \returns The radius, or nothing when the table has no such entry.
std::optional<double> protor_radius(const std::string& residue, const std::string& atom);

/// \brief An atom's radius for burial: the ProtOr radius for an atom of a
///        standard residue, otherwise OEGetBondiVdWRadius of its element, and
///        2.0 A for an element without a Bondi radius.
///
/// Residue and atom names are trimmed before the ProtOr lookup.
double sasa_radius(const OEChem::OEAtomBase* atom);

} // namespace Vallis::StructureHealth::data

#endif // VALLIS_STRUCTUREHEALTH_DATA_PROTOR_RADII_H
