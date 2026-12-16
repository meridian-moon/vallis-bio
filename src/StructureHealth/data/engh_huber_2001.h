#ifndef VALLIS_STRUCTUREHEALTH_DATA_ENGH_HUBER_2001_H
#define VALLIS_STRUCTUREHEALTH_DATA_ENGH_HUBER_2001_H

#include "vallis/chem/MolHealth/detail/row_span.h"

namespace Vallis::StructureHealth::data {

// The table view is shared with vallis-chem's Allen table; naming it here
// keeps the generated table sources free of cross-repository qualifiers.
using Vallis::MolHealth::data::RowSpan;

/// \brief Which peptide or disulfide link row applies to a pair of residues.
///
/// The source file names these by link id; the generator normalizes both
/// spellings of the default row ("NOT GLY PRO" and "NOT PRO GLY") to DEFAULT.
enum class LinkVariant { DEFAULT, GLY, PRO, PRO_CIS, PRO_TRANS, PRO_ALL, DISULFIDE };

/// \brief An intra-residue bond target. Lengths are in angstroms.
///
/// ``variant`` is "." when the row applies to every form of the residue, and
/// otherwise one of "SS", "SH" (CYS), "cis", "trans" (PRO), or "HISD",
/// "HISE", "HISH" (HIS).
struct ResidueBond {
    const char* residue;
    const char* atom1;
    const char* atom2;
    const char* variant;
    double ideal;
    double sigma;
};

/// \brief An intra-residue angle target. Angles are in degrees; atom2 is the vertex.
struct ResidueAngle {
    const char* residue;
    const char* atom1;
    const char* atom2;
    const char* atom3;
    const char* variant;
    double ideal;
    double sigma;
};

/// \brief A link bond target: atom1 is in residue i, atom2 in residue j.
struct LinkBond {
    const char* atom1;
    const char* atom2;
    LinkVariant link_variant;
    double ideal;
    double sigma;
};

/// \brief A link angle target, in degrees, with atom2 as the vertex.
///
/// For peptide links, atoms named before the C-N pair belong to residue i
/// and atoms after it to residue j.
struct LinkAngle {
    const char* atom1;
    const char* atom2;
    const char* atom3;
    LinkVariant link_variant;
    double ideal;
    double sigma;
};

RowSpan<ResidueBond> residue_bonds();
RowSpan<ResidueAngle> residue_angles();
RowSpan<LinkBond> link_bonds();
RowSpan<LinkAngle> link_angles();

/// \brief The ``_standard_geometry.version`` string of the source file.
const char* source_version();

} // namespace Vallis::StructureHealth::data

#endif // VALLIS_STRUCTUREHEALTH_DATA_ENGH_HUBER_2001_H
