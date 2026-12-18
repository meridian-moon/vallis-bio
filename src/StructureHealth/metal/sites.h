#ifndef VALLIS_STRUCTUREHEALTH_SRC_METAL_SITES_H
#define VALLIS_STRUCTUREHEALTH_SRC_METAL_SITES_H

#include <oechem.h>

#include <cstddef>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::metal {

/// \brief What a ligand atom is, as the motif and residue checks read it.
///
/// BACKBONE_N is typed only for Cu and Ni, which coordinate deprotonated
/// amide N (the ATCUN motif); other metals get IMPLAUSIBLE for it.
enum class DonorType {
    CYS_S,
    HIS_N,
    CARBOXYLATE_O,
    AMIDE_O,
    HYDROXYL_O,
    BACKBONE_O,
    BACKBONE_N,
    MET_S,
    PORPHYRIN_N,
    CLUSTER_S,
    WATER_O,
    IMPLAUSIBLE,
    OTHER
};

/// \brief The kind of group a site's metal belongs to.
enum class SiteKind { ION, HEME, IRON_SULFUR };

/// \brief One atom coordinating a metal.
///
/// k is the distance over the sum of the two covalent radii.
struct Ligand {
    const OEChem::OEAtomBase* atom;
    DonorType type;
    double distance;
    double k;
};

/// \brief One metal atom in one conformer view.
struct MetalSite {
    const OEChem::OEAtomBase* metal;
    char view; ///< ' ' for the blank view.
    SiteKind kind;
    std::vector<Ligand> ligands; ///< Ascending distance, ties by atom index.
    std::vector<const OEChem::OEAtomBase*> metal_neighbors; ///< Ascending atom index.
};

/// \brief The sites of a molecule and the counts reported beside them.
///
/// n_metals counts metal atoms that gave sites, once each whatever their
/// views; n_skipped_cofactor counts scoped metal atoms in other multi-atom
/// groups (cobalamin and so on), which are out of scope.
struct SiteSearch {
    std::vector<MetalSite> sites;
    std::size_t n_metals = 0;
    std::size_t n_skipped_cofactor = 0;
};

/// \brief Whether an element is one of the metals the checks assess.
///
/// Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu, and Zn.
bool is_scoped_metal(unsigned int atomic_number);

/// \brief gemmi's covalent radius of an element, as MetalCoord uses it, in angstroms.
/// \throws std::out_of_range when the reference table has no radius for the element.
double covalent_radius(unsigned int atomic_number);

/// \brief The donor type of a ligand atom of a metal with the given atomic number.
DonorType donor_type(const OEChem::OEAtomBase* atom, unsigned int metal_atomic_number);

/// \brief Find the metal sites of a molecule with MetalCoord 0.2.7's ligand finder.
///
/// A site's metal is a scoped metal that is the only non-hydrogen atom of
/// its residue, apart from its own alternate-location copies (an ion), or
/// that belongs to a heme (HEM, HEC, HEA, HEB) or an iron-sulfur cluster
/// (SF4, FES, F3S). Metals with non-finite coordinates are ignored.
///
/// The ligands are MetalCoord's normal-mode ligands: non-hydrogen,
/// non-metal atoms at least 0.1 A from the metal with
/// k < alpha = floor((1 + ligand_distance_threshold) * 10) / 10, pruned by
/// angle at the metal. Bonds in the molecule play no part, since PDB readers
/// differ in whether they bond metals. Other metals within 1.3 times the
/// radius sum are metal neighbors, never ligands.
///
/// The views of a metal come from hbond::conformer_views over the metal and
/// its candidates; a view sees only atoms whose alternate location is
/// compatible with it, so alternate conformers are never mixed. Sites are
/// ordered by metal atom index, then view.
///
/// \throws std::invalid_argument if ligand_distance_threshold is not finite.
SiteSearch find_sites(const OEChem::OEMolBase& mol, double ligand_distance_threshold);

/// \brief The metal's name in findings: residue label and atom name, then
/// " (altloc X)" when the site's view X is not blank, so the findings of a
/// metal split across conformer views do not read alike.
std::string site_label(const MetalSite& site);

} // namespace Vallis::StructureHealth::metal

#endif // VALLIS_STRUCTUREHEALTH_SRC_METAL_SITES_H
