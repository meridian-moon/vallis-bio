#ifndef VALLIS_STRUCTUREHEALTH_SRC_METAL_MOTIFS_H
#define VALLIS_STRUCTUREHEALTH_SRC_METAL_MOTIFS_H

#include "metal/sites.h"
#include "vallis/chem/MolHealth/context.h"

#include <oechem.h>

#include <string>
#include <vector>

namespace Vallis::StructureHealth::metal {

/// \brief One distinct (residue, donor type) pair among a site's ligands.
///
/// first_atom is the residue's first ligand atom of that type in the site's
/// ligand order; denticity is how many of the site's ligand atoms the residue
/// supplies under that type.
struct SignatureEntry {
    const OEChem::OEAtomBase* first_atom;
    DonorType type;
    int denticity;
};

/// \brief The motif signature of a site.
///
/// One entry per distinct (residue, donor type) pair, in the order of each
/// pair's first ligand. WATER_O and OTHER ligands (carbons included) are left
/// out: waters fill open positions, and a missing catalytic water must not
/// change the motif. Residues are told apart as OEChem::OESameResidue does,
/// the same identity MolHealth::StructureContext groups residues by.
std::vector<SignatureEntry> signature(const MetalSite& site);

/// \brief What a site is expected to look like.
struct Expectation {
    std::string motif; ///< Motif table name, or "" for the generic expectations.
    int min_cn;        ///< 0 when the metal has no generic data.
    int max_cn;        ///< std::numeric_limits<int>::max() when the metal has no generic data.
    std::vector<std::string> classes; ///< MetalCoord class names; empty means no class expectation.
};

/// \brief The expectations for a site: its motif's, or its metal's generic ones.
///
/// Motif rows are tried in table order and the first match wins. A
/// signature with an IMPLAUSIBLE entry matches no row. The EF-hand row reads
/// residue positions from ctx.GetResidues(), so ctx must be built on the
/// molecule the site was found in.
///
/// With no matching row, min_cn and max_cn are the smallest and largest
/// coordination numbers of the metal's data::generic_coordinations() rows,
/// and classes are the class names of its data::generic_classes() rows.
Expectation expectation_for(const MetalSite& site, const MolHealth::StructureContext& ctx);

} // namespace Vallis::StructureHealth::metal

#endif // VALLIS_STRUCTUREHEALTH_SRC_METAL_MOTIFS_H
