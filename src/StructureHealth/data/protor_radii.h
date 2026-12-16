#ifndef OEHEALTH_DATA_PROTOR_RADII_H
#define OEHEALTH_DATA_PROTOR_RADII_H

#include "data/row_span.h"

#include <oechem.h>

#include <optional>
#include <string>

namespace OEHEALTH::data {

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

} // namespace OEHEALTH::data

#endif // OEHEALTH_DATA_PROTOR_RADII_H
