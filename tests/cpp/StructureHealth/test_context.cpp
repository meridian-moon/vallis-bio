#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/bio/StructureHealth/detail/peptide.h"
#include "vallis/chem/MolHealth/context.h"

#include <string>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

std::size_t count_peptide_links(const StructureContext& ctx) {
    std::size_t links = 0;
    for (std::size_t i = 0; i < ctx.GetResidues().size(); ++i) {
        if (peptide_successor(ctx, i)) {
            ++links;
        }
    }
    return links;
}

void set_chain(OEChem::OEAtomBase* atom, const std::string& chain_id) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetExtChainID(chain_id);
    OEChem::OEAtomSetResidue(atom, residue);
}

} // namespace

TEST(StructureContext, KeepsExtendedChainIds) {
    // mmCIF chain ids can be longer than one character. GetChainID() returns
    // only the first, which would make chains "AA" and "AB" look the same.
    // vallis-chem's half checks the chain ids themselves; this half checks
    // that the peptide link test keeps the two chains apart.
    OEChem::OEGraphMol mol;
    const std::vector<OEChem::OEAtomBase*> first = {
        add_atom(mol, OEChem::OEElemNo::N, "N", "ALA", 1, 0.0, 0.0, 0.0),
        add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, 1.46, 0.0, 0.0),
        add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, 2.0, 1.4, 0.0)};
    const std::vector<OEChem::OEAtomBase*> second = {
        add_atom(mol, OEChem::OEElemNo::N, "N", "ALA", 2, 3.3, 1.4, 0.0),
        add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 2, 4.0, 2.6, 0.0),
        add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 2, 5.5, 2.6, 0.0)};
    for (OEChem::OEAtomBase* atom : first) {
        set_chain(atom, "AA");
    }
    for (OEChem::OEAtomBase* atom : second) {
        set_chain(atom, "AB");
    }
    const StructureContext ctx(mol);
    ASSERT_EQ(ctx.GetResidues().size(), 2U);
    // C(1)-N(2) is 1.3 A, but the residues are in different chains.
    EXPECT_FALSE(peptide_successor(ctx, 0));
}

TEST(PeptideLinks, CrambinHas45) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const StructureContext ctx(mol);
    EXPECT_EQ(count_peptide_links(ctx), 45U);
    EXPECT_EQ(peptide_successor(ctx, 0), std::optional<std::size_t>(1));
    EXPECT_FALSE(peptide_successor(ctx, 45));
    EXPECT_EQ(peptide_predecessor(ctx, 1), std::optional<std::size_t>(0));
    EXPECT_FALSE(peptide_predecessor(ctx, 0));
}

TEST(PeptideLinks, DeletingNitrogenBreaksTheLink) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    mol.DeleteAtom(find_atom(mol, 10, "N"));
    const StructureContext ctx(mol);
    // Residue 9 is at index 8 and residue 10 at index 9.
    EXPECT_FALSE(peptide_successor(ctx, 8));
    EXPECT_FALSE(peptide_predecessor(ctx, 9));
    EXPECT_EQ(count_peptide_links(ctx), 44U);
}

} // namespace Vallis::StructureHealth::test
