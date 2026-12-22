#include "metal/counted_ligands.h"

#include "data/metalcoord_reference.h"
#include "vallis/chem/health/detail/common.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace vallis::bio::health::metal {

namespace {

bool is_side_chain_carboxylate_o(const Ligand& ligand) {
    return ligand.type == DonorType::CARBOXYLATE_O &&
           vallis::chem::health::trimmed_atom_name(ligand.atom) != "OXT";
}

struct Mode {
    double mean;
    double std_dev;
};

/// \brief The (metal, no class, O) mode nearest a distance, a tie going to the lower mode.
std::optional<Mode> nearest_oxygen_mode(const std::string& metal, double distance) {
    std::optional<Mode> nearest;
    for (const data::DistanceMode& row : data::distance_modes()) {
        if (metal != row.metal || *row.class_name != '\0' ||
            std::string("O") != row.ligand_element) {
            continue;
        }
        if (!nearest || std::abs(distance - row.mean) < std::abs(distance - nearest->mean)) {
            nearest = Mode{row.mean, row.std_dev};
        }
    }
    return nearest;
}

} // namespace

std::vector<Ligand> counted_ligands(const MetalSite& site, double max_distance_z,
                                    double min_distance_std_dev) {
    const std::string metal = OEChem::OEGetAtomicSymbol(site.metal->GetAtomicNum());
    std::vector<bool> dropped(site.ligands.size(), false);
    for (std::size_t i = 0; i < site.ligands.size(); ++i) {
        const Ligand& ligand = site.ligands[i];
        if (ligand.atom->GetAtomicNum() == OEChem::OEElemNo::C) {
            dropped[i] = true;
            continue;
        }
        if (!is_side_chain_carboxylate_o(ligand)) {
            continue;
        }
        // Copies, since OEAtomGetResidue may hand back shared storage.
        const OEChem::OEResidue residue = OEChem::OEAtomGetResidue(ligand.atom);
        // Ligands are in ascending distance, so an earlier partner is the
        // nearer one, or the tie-winner, and this one is the farther.
        const bool has_nearer_partner = std::any_of(
            site.ligands.begin(), site.ligands.begin() + static_cast<std::ptrdiff_t>(i),
            [&residue](const Ligand& other) {
                const OEChem::OEResidue other_residue = OEChem::OEAtomGetResidue(other.atom);
                return is_side_chain_carboxylate_o(other) &&
                       OEChem::OESameResidue(other_residue, residue);
            });
        if (!has_nearer_partner) {
            continue;
        }
        const std::optional<Mode> mode = nearest_oxygen_mode(metal, ligand.distance);
        if (!mode || !(ligand.distance > mode->mean)) {
            continue;
        }
        const double z =
            (ligand.distance - mode->mean) / std::max(mode->std_dev, min_distance_std_dev);
        dropped[i] = z > max_distance_z;
    }

    std::vector<Ligand> counted;
    for (std::size_t i = 0; i < site.ligands.size(); ++i) {
        if (!dropped[i]) {
            counted.push_back(site.ligands[i]);
        }
    }
    return counted;
}

} // namespace vallis::bio::health::metal
