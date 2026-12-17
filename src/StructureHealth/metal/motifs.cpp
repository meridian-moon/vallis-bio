#include "metal/motifs.h"

#include "data/metalcoord_reference.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::metal {

using MolHealth::ResidueInfo;
using MolHealth::StructureContext;

namespace {

using Signature = std::vector<DonorType>;

constexpr DonorType CYS = DonorType::CYS_S;
constexpr DonorType HIS = DonorType::HIS_N;
constexpr DonorType CARBOXYLATE = DonorType::CARBOXYLATE_O;
constexpr DonorType MET = DonorType::MET_S;
constexpr DonorType PORPHYRIN = DonorType::PORPHYRIN_N;
constexpr DonorType CLUSTER = DonorType::CLUSTER_S;

constexpr unsigned int FE = OEChem::OEElemNo::Fe;
constexpr unsigned int MN = OEChem::OEElemNo::Mn;
constexpr unsigned int ZN = OEChem::OEElemNo::Zn;
constexpr unsigned int CU = OEChem::OEElemNo::Cu;
constexpr unsigned int CA = OEChem::OEElemNo::Ca;

// Donor residues of an EF-hand loop lie within 12 consecutive residues.
constexpr std::size_t EF_HAND_WINDOW = 12;
constexpr int EF_HAND_MIN_PROTEIN_OXYGENS = 4;

/// \brief One row of the motif table.
///
/// A site matches when its metal is listed and its signature, as a
/// multiset of donor types, equals one of the signatures, or one of them
/// plus exactly one donor from optional_one. A row with ef_hand set is
/// matched by the EF-hand residue rule instead.
struct MotifRow {
    const char* name;
    std::vector<unsigned int> metals;
    std::vector<Signature> signatures;
    std::vector<DonorType> optional_one;
    bool ef_hand;
    int min_cn;
    int max_cn;
    std::vector<std::string> classes;
};

Signature sorted(Signature types) {
    std::sort(types.begin(), types.end());
    return types;
}

// Rows are categorical definitions from the literature, tried in this order.
const std::vector<MotifRow>& motif_table() {
    static const std::vector<MotifRow> rows{
        // Beinert H, Holm RH, Munck E (1997). Science 277, 653-659.
        {"Fe-S cluster, Cys",
         {FE},
         {{CLUSTER, CYS}, {CLUSTER, CYS, CYS}},
         {},
         false,
         4,
         4,
         {"tetrahedral"}},
        // Beinert, Holm & Munck (1997).
        {"Rieske Fe-S", {FE}, {{CLUSTER, HIS, HIS}}, {}, false, 4, 4, {"tetrahedral"}},
        // Beinert, Holm & Munck (1997).
        {"rubredoxin Fe Cys4", {FE}, {{CYS, CYS, CYS, CYS}}, {}, false, 4, 4, {"tetrahedral"}},
        // Poulos TL (2014). Chem Rev 114, 3919-3962.
        {"heme, proximal His",
         {FE},
         {{PORPHYRIN, HIS}},
         {},
         false,
         5,
         6,
         {"square-pyramid", "octahedral"}},
        // Poulos (2014).
        {"heme, bis-His", {FE}, {{PORPHYRIN, HIS, HIS}}, {}, false, 6, 6, {"octahedral"}},
        // Poulos (2014).
        {"heme, His/Met", {FE}, {{PORPHYRIN, HIS, MET}}, {}, false, 6, 6, {"octahedral"}},
        // Poulos (2014).
        {"heme, Cys thiolate",
         {FE},
         {{PORPHYRIN, CYS}},
         {},
         false,
         5,
         6,
         {"square-pyramid", "octahedral"}},
        // Vallee BL, Auld DS (1990). Biochemistry 29, 5647-5659.
        {"Zn structural Cys4", {ZN}, {{CYS, CYS, CYS, CYS}}, {}, false, 4, 4, {"tetrahedral"}},
        // Vallee & Auld (1990).
        {"Zn structural Cys3His", {ZN}, {{CYS, CYS, CYS, HIS}}, {}, false, 4, 4, {"tetrahedral"}},
        // Vallee & Auld (1990).
        {"Zn finger Cys2His2", {ZN}, {{CYS, CYS, HIS, HIS}}, {}, false, 4, 4, {"tetrahedral"}},
        // Vallee & Auld (1990).
        {"Zn catalytic Cys2His",
         {ZN},
         {{CYS, CYS, HIS}},
         {},
         false,
         4,
         5,
         {"tetrahedral", "trigonal-bipyramid", "square-pyramid"}},
        // Vallee & Auld (1990).
        {"Zn catalytic His3",
         {ZN},
         {{HIS, HIS, HIS}},
         {},
         false,
         4,
         5,
         {"tetrahedral", "trigonal-bipyramid", "square-pyramid"}},
        // Vallee & Auld (1990).
        {"Zn catalytic His2 carboxylate",
         {ZN},
         {{HIS, HIS, CARBOXYLATE}},
         {},
         false,
         4,
         5,
         {"tetrahedral", "trigonal-bipyramid", "square-pyramid"}},
        // Hegg EL, Que L Jr (1997). Eur J Biochem 250, 625-629.
        {"2-His-1-carboxylate facial triad",
         {FE, MN},
         {{HIS, HIS, CARBOXYLATE}},
         {},
         false,
         4,
         6,
         {"tetrahedral", "square-pyramid", "trigonal-bipyramid", "octahedral"}},
        // Solomon EI, Szilagyi RK, DeBeer George S, Basumallick L (2004).
        // Chem Rev 104, 419-458.
        {"type 1 (blue) Cu",
         {CU},
         {{HIS, HIS, CYS}},
         {MET, DonorType::BACKBONE_O, DonorType::AMIDE_O},
         false,
         3,
         4,
         {"trigonal-planar", "pyramid", "tetrahedral", "trigonal-pyramid"}},
        // Solomon EI, Heppner DE, Johnston EM, et al. (2014). Chem Rev 114,
        // 3659-3853. "No Cys" holds because the signature must match exactly.
        {"type 2 Cu",
         {CU},
         {{HIS, HIS, HIS}, {HIS, HIS, HIS, HIS}},
         {CARBOXYLATE},
         false,
         4,
         5,
         {"square-planar", "square-non-planar", "square-pyramid", "trigonal-bipyramid"}},
        // Gifford JL, Walsh MP, Vogel HJ (2007). Biochem J 405, 199-221.
        {"EF-hand Ca",
         {CA},
         {},
         {},
         true,
         6,
         8,
         {"octahedral", "pentagonal-bipyramid", "square-antiprismatic", "dodecahedral",
          "bicapped-octahedral"}},
    };
    return rows;
}

bool is_protein_donor(DonorType type) {
    return type != DonorType::PORPHYRIN_N && type != DonorType::CLUSTER_S &&
           type != DonorType::WATER_O && type != DonorType::OTHER;
}

bool is_protein_oxygen(DonorType type) {
    return type == DonorType::CARBOXYLATE_O || type == DonorType::AMIDE_O ||
           type == DonorType::HYDROXYL_O || type == DonorType::BACKBONE_O;
}

bool matches_signature(const MotifRow& row, const Signature& types) {
    for (const Signature& required : row.signatures) {
        if (sorted(required) == types) {
            return true;
        }
        for (const DonorType extra : row.optional_one) {
            Signature with_extra = required;
            with_extra.push_back(extra);
            if (sorted(with_extra) == types) {
                return true;
            }
        }
    }
    return false;
}

/// \brief The EF-hand residue rule.
///
/// Positions count every residue of a chain in StructureContext order, so
/// insertion codes and numbering gaps do not stretch or shrink the window.
bool is_ef_hand(const MetalSite& site, const std::vector<SignatureEntry>& entries,
                const StructureContext& ctx) {
    const auto oxygens =
        std::count_if(site.ligands.begin(), site.ligands.end(),
                      [](const Ligand& ligand) { return is_protein_oxygen(ligand.type); });
    if (oxygens < EF_HAND_MIN_PROTEIN_OXYGENS) {
        return false;
    }

    // residue stays nullptr for an entry whose atom is in no residue of ctx.
    struct Located {
        const ResidueInfo* residue = nullptr;
        std::size_t position = 0;
    };
    std::vector<Located> located(entries.size());
    std::map<std::string, std::size_t> chain_lengths;
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        const std::size_t position = chain_lengths[residue.chain_id]++;
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            for (std::size_t i = 0; i < entries.size(); ++i) {
                if (entries[i].first_atom == atom) {
                    located[i] = Located{&residue, position};
                }
            }
        }
    }

    const Located* first = nullptr;
    const Located* last = nullptr;
    for (std::size_t i = 0; i < entries.size(); ++i) {
        if (!is_protein_donor(entries[i].type)) {
            continue;
        }
        const Located& here = located[i];
        // A donor missing from ctx means ctx describes another molecule.
        if (here.residue == nullptr) {
            return false;
        }
        if (first != nullptr && here.residue->chain_id != first->residue->chain_id) {
            return false;
        }
        if (first == nullptr || here.position < first->position) {
            first = &here;
        }
        if (last == nullptr || here.position > last->position) {
            last = &here;
        }
    }
    if (first == nullptr || last->position - first->position + 1 > EF_HAND_WINDOW) {
        return false;
    }
    if (last->residue->name != "ASP" && last->residue->name != "GLU") {
        return false;
    }
    for (std::size_t i = 0; i < entries.size(); ++i) {
        if (located[i].residue == last->residue && entries[i].type == DonorType::CARBOXYLATE_O &&
            entries[i].denticity == 2) {
            return true;
        }
    }
    return false;
}

Expectation generic_expectation(unsigned int atomic_number) {
    const std::string symbol = OEChem::OEGetAtomicSymbol(atomic_number);
    Expectation expectation{"", 0, std::numeric_limits<int>::max(), {}};
    bool any = false;
    for (const data::GenericCoordination& row : data::generic_coordinations()) {
        if (symbol != row.metal) {
            continue;
        }
        expectation.min_cn =
            any ? std::min(expectation.min_cn, row.coordination) : row.coordination;
        expectation.max_cn =
            any ? std::max(expectation.max_cn, row.coordination) : row.coordination;
        any = true;
    }
    for (const data::GenericClass& row : data::generic_classes()) {
        if (symbol == row.metal) {
            expectation.classes.emplace_back(row.class_name);
        }
    }
    return expectation;
}

} // namespace

std::vector<SignatureEntry> signature(const MetalSite& site) {
    std::vector<SignatureEntry> entries;
    for (const Ligand& ligand : site.ligands) {
        if (ligand.type == DonorType::WATER_O || ligand.type == DonorType::OTHER) {
            continue;
        }
        // Copies, since OEAtomGetResidue may hand back shared storage.
        const OEChem::OEResidue residue = OEChem::OEAtomGetResidue(ligand.atom);
        auto same = std::find_if(entries.begin(), entries.end(), [&](const SignatureEntry& entry) {
            const OEChem::OEResidue other = OEChem::OEAtomGetResidue(entry.first_atom);
            return entry.type == ligand.type && OEChem::OESameResidue(other, residue);
        });
        if (same == entries.end()) {
            entries.push_back({ligand.atom, ligand.type, 1});
        } else {
            ++same->denticity;
        }
    }
    return entries;
}

Expectation expectation_for(const MetalSite& site, const StructureContext& ctx) {
    const unsigned int metal = site.metal->GetAtomicNum();
    const std::vector<SignatureEntry> entries = signature(site);
    Signature types;
    types.reserve(entries.size());
    for (const SignatureEntry& entry : entries) {
        if (entry.type == DonorType::IMPLAUSIBLE) {
            return generic_expectation(metal);
        }
        types.push_back(entry.type);
    }
    types = sorted(types);

    for (const MotifRow& row : motif_table()) {
        if (std::find(row.metals.begin(), row.metals.end(), metal) == row.metals.end()) {
            continue;
        }
        const bool matched =
            row.ef_hand ? is_ef_hand(site, entries, ctx) : matches_signature(row, types);
        if (matched) {
            return {row.name, row.min_cn, row.max_cn, row.classes};
        }
    }
    return generic_expectation(metal);
}

} // namespace Vallis::StructureHealth::metal
