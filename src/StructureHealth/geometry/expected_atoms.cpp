#include "geometry/expected_atoms.h"

#include "data/engh_huber_2001.h"

#include <algorithm>
#include <map>
#include <string>

namespace Vallis::StructureHealth::geometry {

using namespace Vallis::MolHealth;

namespace {

using AtomLists = std::map<std::string, std::vector<std::string>>;

AtomLists build_atom_lists() {
    AtomLists lists;
    std::map<std::string, std::string> first_variant;
    for (const data::ResidueBond& row : data::residue_bonds()) {
        const std::string residue = row.residue;
        const std::string variant = row.variant;
        if (variant != ".") {
            const auto inserted = first_variant.emplace(residue, variant);
            if (inserted.first->second != variant) {
                continue;
            }
        }
        std::vector<std::string>& names = lists[residue];
        for (const char* atom : {row.atom1, row.atom2}) {
            const std::string name = atom;
            if (name != "OXT" && std::find(names.begin(), names.end(), name) == names.end()) {
                names.push_back(name);
            }
        }
    }
    return lists;
}

} // namespace

const std::vector<std::string>& expected_heavy_atoms(const std::string& residue_name) {
    static const AtomLists LISTS = build_atom_lists();
    static const std::vector<std::string> NONE;
    const auto found = LISTS.find(residue_name);
    return found == LISTS.end() ? NONE : found->second;
}

} // namespace Vallis::StructureHealth::geometry
