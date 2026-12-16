#include "vallis/bio/StructureHealth/detail/peptide.h"

#include "vallis/chem/MolHealth/detail/measure.h"

namespace Vallis::StructureHealth {

using Vallis::MolHealth::ResidueInfo;
using Vallis::MolHealth::StructureContext;

std::optional<std::size_t> peptide_successor(const StructureContext& ctx, std::size_t i) {
    const auto& residues = ctx.GetResidues();
    const std::size_t j = i + 1;
    if (j >= residues.size()) {
        return std::nullopt;
    }
    const ResidueInfo& first = residues[i];
    const ResidueInfo& second = residues[j];
    if (!first.is_standard_amino_acid || !second.is_standard_amino_acid ||
        first.chain_id != second.chain_id) {
        return std::nullopt;
    }
    const OEChem::OEAtomBase* carbon = first.FindAtom("C");
    const OEChem::OEAtomBase* nitrogen = second.FindAtom("N");
    if (carbon == nullptr || nitrogen == nullptr) {
        return std::nullopt;
    }
    if (MolHealth::geometry::distance(ctx.GetMolecule(), carbon, nitrogen) >= PEPTIDE_BOND_CUTOFF) {
        return std::nullopt;
    }
    return j;
}

std::optional<std::size_t> peptide_predecessor(const StructureContext& ctx, std::size_t j) {
    if (j == 0) {
        return std::nullopt;
    }
    const auto successor = peptide_successor(ctx, j - 1);
    if (successor && *successor == j) {
        return j - 1;
    }
    return std::nullopt;
}

} // namespace Vallis::StructureHealth
