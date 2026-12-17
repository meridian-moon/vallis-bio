#ifndef VALLIS_STRUCTUREHEALTH_SRC_METAL_COUNTED_LIGANDS_H
#define VALLIS_STRUCTUREHEALTH_SRC_METAL_COUNTED_LIGANDS_H

#include "metal/sites.h"

#include <vector>

namespace Vallis::StructureHealth::metal {

/// \brief The ligands of a site that count as coordinating it.
///
/// MetalCoord's finder keeps every atom inside 1.5 times the radius sum, so
/// it lists two kinds of atom that do not bind: a carbon beside a bidentate
/// carboxylate, and the far oxygen of a carboxylate that binds through its
/// other oxygen (calmodulin's Asp131 OD2, 3.60 A from Ca 152). Both are left
/// out here, so that the coordination number, the polyhedron fit, the
/// distance checks and the motif denticity all see the same donors.
///
/// Carbon ligands are dropped. When both side-chain CARBOXYLATE_O atoms of
/// one residue are ligands, the farther (the later in ligand order on a tie)
/// is dropped when its distance d exceeds the mean of the nearest
/// (metal, no class, O) mode of data::distance_modes() by more than
/// max_distance_z standard deviations, each deviation at least
/// min_distance_std_dev: d > mean and
/// (d - mean) / max(std_dev, min_distance_std_dev) > max_distance_z. The
/// nearest mode is the one with the smallest |d - mean|, a tie going to the
/// lower mode. A metal with no such mode drops no oxygen. OXT is not paired:
/// its partner is the backbone O, which is never a CARBOXYLATE_O.
///
/// \param site The site, with ligands in find_sites order.
/// \param max_distance_z The deviation limit, in standard deviations.
/// \param min_distance_std_dev The smallest standard deviation used.
/// \returns The kept ligands in the site's order.
std::vector<Ligand> counted_ligands(const MetalSite& site, double max_distance_z,
                                    double min_distance_std_dev);

} // namespace Vallis::StructureHealth::metal

#endif // VALLIS_STRUCTUREHEALTH_SRC_METAL_COUNTED_LIGANDS_H
