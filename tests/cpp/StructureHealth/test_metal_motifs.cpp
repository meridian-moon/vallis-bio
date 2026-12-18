#include <gtest/gtest.h>

#include "metal/motifs.h"
#include "metal/sites.h"
#include "test_helpers.h"
#include "vallis/chem/MolHealth/context.h"

#include <cctype>
#include <cstddef>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double THRESHOLD = 0.5;

using metal::DonorType;
using metal::SiteKind;
using Classes = std::vector<std::string>;

// Functions, not namespace-scope constants, since a vector built during
// static initialization could throw where nothing can catch it.
Classes tetrahedral() { return {"tetrahedral"}; }
Classes octahedral() { return {"octahedral"}; }
Classes heme_five_or_six() { return {"square-pyramid", "octahedral"}; }
Classes zn_catalytic() { return {"tetrahedral", "trigonal-bipyramid", "square-pyramid"}; }
Classes facial_triad() {
    return {"tetrahedral", "square-pyramid", "trigonal-bipyramid", "octahedral"};
}
Classes type_1_cu() { return {"trigonal-planar", "pyramid", "tetrahedral", "trigonal-pyramid"}; }
Classes type_2_cu() {
    return {"square-planar", "square-non-planar", "square-pyramid", "trigonal-bipyramid"};
}
Classes ef_hand() {
    return {"octahedral", "pentagonal-bipyramid", "square-antiprismatic", "dodecahedral",
            "bicapped-octahedral"};
}
Classes zn_generic() {
    return {"tetrahedral", "octahedral", "trigonal-bipyramid", "square-pyramid"};
}

OEChem::OEAtomBase* add_in_chain(OEChem::OEMolBase& mol, unsigned int element,
                                 const std::string& name, const std::string& residue_name,
                                 int number, char chain, char insert_code) {
    // Distinct positions keep the molecule well formed; the tests build sites
    // directly, so the geometry plays no part.
    const auto x = static_cast<double>(mol.NumAtoms());
    OEChem::OEAtomBase* atom = add_atom(mol, element, name, residue_name, number, x, 0.0, 0.0);
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetChainID(chain);
    residue.SetInsertCode(insert_code);
    OEChem::OEAtomSetResidue(atom, residue);
    return atom;
}

/// One ligand atom to add: residue name and number, atom name, element.
struct LigandSpec {
    const char* residue;
    int number;
    const char* name;
    unsigned int element;
};

LigandSpec cys(int number) { return {"CYS", number, "SG", OEChem::OEElemNo::S}; }
LigandSpec his(int number) { return {"HIS", number, "NE2", OEChem::OEElemNo::N}; }
LigandSpec asp(int number) { return {"ASP", number, "OD1", OEChem::OEElemNo::O}; }
LigandSpec met(int number) { return {"MET", number, "SD", OEChem::OEElemNo::S}; }
LigandSpec water(int number) { return {"HOH", number, "O", OEChem::OEElemNo::O}; }

/// A molecule holding one metal and the site built from chosen ligands.
///
/// The site is assembled by hand, with donor types from metal::donor_type,
/// so the motif rules are tested apart from the ligand finder. Atoms are
/// added in the order of the calls, which sets the residue order the
/// EF-hand rule reads.
class SiteBuilder {
public:
    explicit SiteBuilder(unsigned int element, const std::string& residue = "",
                         SiteKind kind = SiteKind::ION)
        : element_(element), kind_(kind) {
        const std::string symbol = OEChem::OEGetAtomicSymbol(element);
        std::string name;
        for (const char c : symbol) {
            name += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        }
        // The metal sits in a chain of its own, so it takes no position in
        // the protein chains the EF-hand window counts.
        metal_ = add_in_chain(mol_, element, name, residue.empty() ? name : residue, 900, 'M', ' ');
    }

    OEChem::OEAtomBase* Ligand(const LigandSpec& spec, char chain = 'A', char insert_code = ' ') {
        OEChem::OEAtomBase* atom = add_in_chain(mol_, spec.element, spec.name, spec.residue,
                                                spec.number, chain, insert_code);
        ligands_.push_back({atom, metal::donor_type(atom, element_), 2.0, 1.0});
        return atom;
    }

    void Ligands(const std::vector<LigandSpec>& specs) {
        for (const LigandSpec& spec : specs) {
            Ligand(spec);
        }
    }

    /// A residue that supplies no ligand, to fill a position in its chain.
    void Residue(const char* residue, int number, char chain = 'A', char insert_code = ' ') {
        add_in_chain(mol_, OEChem::OEElemNo::C, "CA", residue, number, chain, insert_code);
    }

    /// The four porphyrin N of a heme, in the metal's residue.
    void Heme(const char* residue) {
        for (const char* name : {"NA", "NB", "NC", "ND"}) {
            OEChem::OEAtomBase* atom =
                add_in_chain(mol_, OEChem::OEElemNo::N, name, residue, 900, 'M', ' ');
            ligands_.push_back({atom, metal::donor_type(atom, element_), 2.0, 1.0});
        }
    }

    /// The first n S atoms of an iron-sulfur cluster, in the metal's residue.
    void Cluster(const char* residue, int n) {
        for (int i = 1; i <= n; ++i) {
            const std::string name = "S" + std::to_string(i);
            OEChem::OEAtomBase* atom =
                add_in_chain(mol_, OEChem::OEElemNo::S, name, residue, 900, 'M', ' ');
            ligands_.push_back({atom, metal::donor_type(atom, element_), 2.0, 1.0});
        }
    }

    metal::MetalSite Site() const { return {metal_, ' ', kind_, ligands_, {}}; }

    metal::Expectation Expect() const {
        const MolHealth::StructureContext ctx(mol_);
        return metal::expectation_for(Site(), ctx);
    }

    std::string Motif() const { return Expect().motif; }

private:
    OEChem::OEGraphMol mol_;
    unsigned int element_;
    SiteKind kind_;
    OEChem::OEAtomBase* metal_;
    std::vector<metal::Ligand> ligands_;
};

std::string describe(const std::vector<metal::SignatureEntry>& entries) {
    std::ostringstream text;
    for (const metal::SignatureEntry& entry : entries) {
        const OEChem::OEResidue residue = OEChem::OEAtomGetResidue(entry.first_atom);
        text << trimmed(residue.GetName()) << residue.GetResidueNumber() << ":"
             << trimmed(entry.first_atom->GetName()) << "x" << entry.denticity << " ";
    }
    return text.str();
}

// A canonical EF-hand loop over positions first to first + 11: Asp at 1, 3
// and 5, a backbone O at 7 and a bidentate Glu at 12, with the water that
// takes position 9 added after the loop, where a PDB file lists waters.
void add_ef_hand_loop(SiteBuilder& site, int first, bool bidentate_glu = true) {
    site.Ligand(asp(first));
    site.Residue("GLY", first + 1);
    site.Ligand(asp(first + 2));
    site.Residue("GLY", first + 3);
    site.Ligand(asp(first + 4));
    site.Residue("GLY", first + 5);
    site.Ligand({"THR", first + 6, "O", OEChem::OEElemNo::O});
    for (int position = 7; position < 11; ++position) {
        site.Residue("GLY", first + position);
    }
    site.Ligand({"GLU", first + 11, "OE1", OEChem::OEElemNo::O});
    if (bidentate_glu) {
        site.Ligand({"GLU", first + 11, "OE2", OEChem::OEElemNo::O});
    }
    site.Ligand(water(500));
}

} // namespace

TEST(MetalMotifs, OneTestPerRow) {
    struct RowCase {
        const char* motif;
        unsigned int metal;
        const char* metal_residue;
        SiteKind kind;
        const char* cofactor; ///< Heme or cluster residue name, or "".
        int cluster_s;        ///< How many cluster S coordinate; 0 for a heme.
        std::vector<LigandSpec> ligands;
        int min_cn;
        int max_cn;
        Classes classes;
    };
    const unsigned int fe = OEChem::OEElemNo::Fe;
    const unsigned int zn = OEChem::OEElemNo::Zn;
    const unsigned int cu = OEChem::OEElemNo::Cu;
    const LigandSpec glu_oe1{"GLU", 30, "OE1", OEChem::OEElemNo::O};
    const std::vector<RowCase> cases{
        {"Fe-S cluster, Cys",
         fe,
         "SF4",
         SiteKind::IRON_SULFUR,
         "SF4",
         3,
         {cys(8)},
         4,
         4,
         tetrahedral()},
        {"Fe-S cluster, Cys",
         fe,
         "FES",
         SiteKind::IRON_SULFUR,
         "FES",
         2,
         {cys(41), cys(46)},
         4,
         4,
         tetrahedral()},
        {"Rieske Fe-S",
         fe,
         "FES",
         SiteKind::IRON_SULFUR,
         "FES",
         2,
         {his(44), his(64)},
         4,
         4,
         tetrahedral()},
        {"rubredoxin Fe Cys4",
         fe,
         "",
         SiteKind::ION,
         "",
         0,
         {cys(6), cys(9), cys(39), cys(42)},
         4,
         4,
         tetrahedral()},
        {"heme, proximal His",
         fe,
         "HEM",
         SiteKind::HEME,
         "HEM",
         0,
         {his(93)},
         5,
         6,
         heme_five_or_six()},
        {"heme, bis-His",
         fe,
         "HEC",
         SiteKind::HEME,
         "HEC",
         0,
         {his(18), his(80)},
         6,
         6,
         octahedral()},
        {"heme, His/Met",
         fe,
         "HEC",
         SiteKind::HEME,
         "HEC",
         0,
         {his(18), met(80)},
         6,
         6,
         octahedral()},
        {"heme, Cys thiolate",
         fe,
         "HEM",
         SiteKind::HEME,
         "HEM",
         0,
         {cys(357)},
         5,
         6,
         heme_five_or_six()},
        {"Zn structural Cys4",
         zn,
         "",
         SiteKind::ION,
         "",
         0,
         {cys(1), cys(4), cys(20), cys(23)},
         4,
         4,
         tetrahedral()},
        {"Zn structural Cys3His",
         zn,
         "",
         SiteKind::ION,
         "",
         0,
         {cys(1), cys(4), cys(20), his(23)},
         4,
         4,
         tetrahedral()},
        {"Zn finger Cys2His2",
         zn,
         "",
         SiteKind::ION,
         "",
         0,
         {cys(3), cys(6), his(19), his(23)},
         4,
         4,
         tetrahedral()},
        {"Zn catalytic Cys2His",
         zn,
         "",
         SiteKind::ION,
         "",
         0,
         {cys(46), cys(174), his(67), water(400)},
         4,
         5,
         zn_catalytic()},
        {"Zn catalytic His3",
         zn,
         "",
         SiteKind::ION,
         "",
         0,
         {his(94), his(96), his(119), water(400)},
         4,
         5,
         zn_catalytic()},
        {"Zn catalytic His2 carboxylate",
         zn,
         "",
         SiteKind::ION,
         "",
         0,
         {his(142), his(146), glu_oe1, water(400)},
         4,
         5,
         zn_catalytic()},
        {"2-His-1-carboxylate facial triad",
         fe,
         "",
         SiteKind::ION,
         "",
         0,
         {his(183), his(234), asp(185), water(400), water(401)},
         4,
         6,
         facial_triad()},
        {"2-His-1-carboxylate facial triad",
         OEChem::OEElemNo::Mn,
         "",
         SiteKind::ION,
         "",
         0,
         {his(183), his(234), asp(185), water(400)},
         4,
         6,
         facial_triad()},
        {"type 1 (blue) Cu",
         cu,
         "",
         SiteKind::ION,
         "",
         0,
         {his(37), his(87), cys(84), met(92)},
         3,
         4,
         type_1_cu()},
        {"type 2 Cu",
         cu,
         "",
         SiteKind::ION,
         "",
         0,
         {his(1), his(2), his(3), water(400)},
         4,
         5,
         type_2_cu()},
    };
    for (const RowCase& row : cases) {
        SCOPED_TRACE(std::string(row.motif) + " " + OEChem::OEGetAtomicSymbol(row.metal));
        SiteBuilder site(row.metal, row.metal_residue, row.kind);
        if (row.kind == SiteKind::HEME) {
            site.Heme(row.cofactor);
        } else if (row.kind == SiteKind::IRON_SULFUR) {
            site.Cluster(row.cofactor, row.cluster_s);
        }
        site.Ligands(row.ligands);
        const metal::Expectation expectation = site.Expect();
        EXPECT_EQ(expectation.motif, row.motif) << describe(metal::signature(site.Site()));
        EXPECT_EQ(expectation.min_cn, row.min_cn);
        EXPECT_EQ(expectation.max_cn, row.max_cn);
        EXPECT_EQ(expectation.classes, row.classes);
    }

    SiteBuilder ca(OEChem::OEElemNo::Ca);
    add_ef_hand_loop(ca, 20);
    const metal::Expectation calcium = ca.Expect();
    EXPECT_EQ(calcium.motif, "EF-hand Ca");
    EXPECT_EQ(calcium.min_cn, 6);
    EXPECT_EQ(calcium.max_cn, 8);
    EXPECT_EQ(calcium.classes, ef_hand());
}

TEST(MetalMotifs, FirstMatchOrder) {
    // Guards that a non-protein OTHER ligand (the O2 of OXY) does not stop the
    // heme match. No two rows of one metal share a signature, so this cannot
    // detect a reordering of the table.
    SiteBuilder site(OEChem::OEElemNo::Fe, "HEM", SiteKind::HEME);
    site.Heme("HEM");
    site.Ligand(his(93));
    site.Ligand({"OXY", 157, "O1", OEChem::OEElemNo::O});
    EXPECT_EQ(site.Motif(), "heme, proximal His");
}

TEST(MetalMotifs, WatersNotInSignature) {
    SiteBuilder dry(OEChem::OEElemNo::Zn);
    dry.Ligands({his(94), his(96), his(119)});
    SiteBuilder wet(OEChem::OEElemNo::Zn);
    wet.Ligands({his(94), his(96), water(400), his(119)});
    wet.Ligand({"GLU", 106, "CD", OEChem::OEElemNo::C});

    EXPECT_EQ(dry.Motif(), "Zn catalytic His3");
    EXPECT_EQ(wet.Motif(), "Zn catalytic His3");
    const std::vector<metal::SignatureEntry> entries = metal::signature(wet.Site());
    ASSERT_EQ(entries.size(), 3U);
    for (const metal::SignatureEntry& entry : entries) {
        EXPECT_EQ(entry.type, DonorType::HIS_N);
        EXPECT_EQ(entry.denticity, 1);
    }
}

TEST(MetalMotifs, BidentateAspCountsOnce) {
    SiteBuilder site(OEChem::OEElemNo::Ca);
    const OEChem::OEAtomBase* od1 = site.Ligand(asp(20));
    site.Ligand({"ASP", 20, "OD2", OEChem::OEElemNo::O});

    const std::vector<metal::SignatureEntry> entries = metal::signature(site.Site());
    ASSERT_EQ(entries.size(), 1U);
    EXPECT_EQ(entries[0].first_atom, od1);
    EXPECT_EQ(entries[0].type, DonorType::CARBOXYLATE_O);
    EXPECT_EQ(entries[0].denticity, 2);
}

TEST(MetalMotifs, SideChainAndBackboneOfOneResidue) {
    SiteBuilder site(OEChem::OEElemNo::Ca);
    const OEChem::OEAtomBase* od1 = site.Ligand(asp(20));
    const OEChem::OEAtomBase* o = site.Ligand({"ASP", 20, "O", OEChem::OEElemNo::O});

    const std::vector<metal::SignatureEntry> entries = metal::signature(site.Site());
    ASSERT_EQ(entries.size(), 2U);
    EXPECT_EQ(entries[0].first_atom, od1);
    EXPECT_EQ(entries[0].type, DonorType::CARBOXYLATE_O);
    EXPECT_EQ(entries[0].denticity, 1);
    EXPECT_EQ(entries[1].first_atom, o);
    EXPECT_EQ(entries[1].type, DonorType::BACKBONE_O);
    EXPECT_EQ(entries[1].denticity, 1);
}

TEST(MetalMotifs, ImplausibleMatchesNoRow) {
    const LigandSpec lys{"LYS", 50, "NZ", OEChem::OEElemNo::N};
    SiteBuilder cys3(OEChem::OEElemNo::Zn);
    cys3.Ligands({cys(1), cys(4), cys(20), lys});
    EXPECT_EQ(cys3.Motif(), "");

    // His3 alone is a motif, so only the IMPLAUSIBLE entry can reject this one.
    SiteBuilder his3(OEChem::OEElemNo::Zn);
    his3.Ligands({his(94), his(96), his(119), lys});
    const metal::Expectation expectation = his3.Expect();
    EXPECT_EQ(expectation.motif, "");
    EXPECT_EQ(expectation.classes, zn_generic());
}

TEST(MetalMotifs, OptionalExtrasOnlyFromTheList) {
    const unsigned int cu = OEChem::OEElemNo::Cu;
    auto motif = [cu](const std::vector<LigandSpec>& ligands) {
        SiteBuilder site(cu);
        site.Ligands(ligands);
        return site.Motif();
    };
    EXPECT_EQ(motif({his(37), his(87), cys(84)}), "type 1 (blue) Cu");
    EXPECT_EQ(motif({his(37), his(87), cys(84), met(92)}), "type 1 (blue) Cu");
    EXPECT_EQ(motif({his(37), his(87), cys(84), {"GLY", 45, "O", OEChem::OEElemNo::O}}),
              "type 1 (blue) Cu");
    EXPECT_EQ(motif({his(37), his(87), cys(84), {"GLN", 121, "OE1", OEChem::OEElemNo::O}}),
              "type 1 (blue) Cu");
    EXPECT_EQ(motif({his(37), his(87), cys(84), {"SER", 92, "OG", OEChem::OEElemNo::O}}), "");
    EXPECT_EQ(motif({his(37), his(87), cys(84), met(92), {"GLY", 45, "O", OEChem::OEElemNo::O}}),
              "");

    EXPECT_EQ(motif({his(1), his(2), his(3), his(4)}), "type 2 Cu");
    EXPECT_EQ(motif({his(1), his(2), his(3), asp(4)}), "type 2 Cu");
    EXPECT_EQ(motif({his(1), his(2), his(3), his(4), asp(5)}), "type 2 Cu");
    EXPECT_EQ(motif({his(1), his(2), his(3), cys(4)}), "");
    EXPECT_EQ(motif({his(1), his(2), his(3), asp(4), asp(5)}), "");
}

TEST(MetalMotifs, EfHandWindow) {
    SiteBuilder twelve(OEChem::OEElemNo::Ca);
    add_ef_hand_loop(twelve, 20);
    EXPECT_EQ(twelve.Motif(), "EF-hand Ca");

    // Donors from residue 20 to residue 32 span 13 positions.
    SiteBuilder thirteen(OEChem::OEElemNo::Ca);
    thirteen.Ligand(asp(20));
    add_ef_hand_loop(thirteen, 21);
    EXPECT_EQ(thirteen.Motif(), "");

    // Residue numbers 1 to 11 span 12 positions once 5A is counted, and 1
    // to 12 then span 13: positions, not numbers, define the window.
    auto inserted = [](int last) {
        SiteBuilder site(OEChem::OEElemNo::Ca);
        site.Ligand(asp(1));
        site.Ligand({"THR", 2, "OG1", OEChem::OEElemNo::O});
        site.Ligand({"THR", 3, "OG1", OEChem::OEElemNo::O});
        for (int number = 4; number < last; ++number) {
            site.Residue("GLY", number);
            if (number == 5) {
                site.Residue("GLY", 5, 'A', 'A');
            }
        }
        site.Ligand({"GLU", last, "OE1", OEChem::OEElemNo::O});
        site.Ligand({"GLU", last, "OE2", OEChem::OEElemNo::O});
        return site.Motif();
    };
    EXPECT_EQ(inserted(11), "EF-hand Ca");
    EXPECT_EQ(inserted(12), "");
}

TEST(MetalMotifs, EfHandNeedsOneChain) {
    SiteBuilder site(OEChem::OEElemNo::Ca);
    add_ef_hand_loop(site, 20);
    site.Ligand(asp(5), 'B');
    EXPECT_EQ(site.Motif(), "");
}

TEST(MetalMotifs, EfHandNeedsFourProteinOxygens) {
    // Three protein O and three waters: six ligands, but too few from the loop.
    SiteBuilder three(OEChem::OEElemNo::Ca);
    three.Ligand(asp(20));
    three.Ligands({water(500), water(501), water(502)});
    three.Ligand({"GLU", 31, "OE1", OEChem::OEElemNo::O});
    three.Ligand({"GLU", 31, "OE2", OEChem::OEElemNo::O});
    EXPECT_EQ(three.Motif(), "");

    SiteBuilder four(OEChem::OEElemNo::Ca);
    four.Ligands({asp(20), asp(22)});
    four.Ligands({water(500), water(501)});
    four.Ligand({"GLU", 31, "OE1", OEChem::OEElemNo::O});
    four.Ligand({"GLU", 31, "OE2", OEChem::OEElemNo::O});
    EXPECT_EQ(four.Motif(), "EF-hand Ca");
}

TEST(MetalMotifs, EfHandIgnoresNonStandardOxt) {
    // The OXT of a non-standard residue inside the loop is not a protein O,
    // so it neither makes up the fourth O nor counts as a loop residue.
    SiteBuilder site(OEChem::OEElemNo::Ca);
    site.Ligand(asp(20));
    site.Ligand({"KCX", 25, "OXT", OEChem::OEElemNo::O});
    site.Ligand({"GLU", 31, "OE1", OEChem::OEElemNo::O});
    site.Ligand({"GLU", 31, "OE2", OEChem::OEElemNo::O});
    site.Ligands({water(500), water(501)});
    EXPECT_EQ(site.Motif(), "");
}

TEST(MetalMotifs, EfHandNeedsBidentateLastResidue) {
    SiteBuilder monodentate(OEChem::OEElemNo::Ca);
    add_ef_hand_loop(monodentate, 20, false);
    EXPECT_EQ(monodentate.Motif(), "");

    // A bidentate Glu that is not the last donor residue does not count.
    SiteBuilder early(OEChem::OEElemNo::Ca);
    early.Ligand({"GLU", 20, "OE1", OEChem::OEElemNo::O});
    early.Ligand({"GLU", 20, "OE2", OEChem::OEElemNo::O});
    early.Ligands({asp(22), asp(24), asp(31)});
    EXPECT_EQ(early.Motif(), "");

    // The last residue must be Asp or Glu: a bidentate Asp closes the loop,
    // two O of another residue do not.
    SiteBuilder last_asp(OEChem::OEElemNo::Ca);
    last_asp.Ligands({asp(20), asp(22), asp(24)});
    last_asp.Ligand({"ASP", 31, "OD1", OEChem::OEElemNo::O});
    last_asp.Ligand({"ASP", 31, "OD2", OEChem::OEElemNo::O});
    EXPECT_EQ(last_asp.Motif(), "EF-hand Ca");

    SiteBuilder last_ser(OEChem::OEElemNo::Ca);
    last_ser.Ligands({asp(20), asp(22), asp(24)});
    last_ser.Ligand({"SER", 31, "OG", OEChem::OEElemNo::O});
    last_ser.Ligand({"SER", 31, "O", OEChem::OEElemNo::O});
    EXPECT_EQ(last_ser.Motif(), "");
}

TEST(MetalMotifs, GenericFallback) {
    SiteBuilder zn(OEChem::OEElemNo::Zn);
    zn.Ligands({his(1), cys(2), {"SER", 3, "OG", OEChem::OEElemNo::O}});
    const metal::Expectation zn_site = zn.Expect();
    EXPECT_EQ(zn_site.motif, "");
    EXPECT_EQ(zn_site.min_cn, 4);
    EXPECT_EQ(zn_site.max_cn, 6);
    EXPECT_EQ(zn_site.classes, zn_generic());

    SiteBuilder mg(OEChem::OEElemNo::Mg);
    mg.Ligands({{"THR", 17, "OG1", OEChem::OEElemNo::O}, {"SER", 35, "OG", OEChem::OEElemNo::O}});
    const metal::Expectation mg_generic = mg.Expect();
    EXPECT_EQ(mg_generic.motif, "");
    EXPECT_EQ(mg_generic.min_cn, 4);
    EXPECT_EQ(mg_generic.max_cn, 6);
    EXPECT_EQ(mg_generic.classes, (Classes{"octahedral", "tetrahedral"}));

    // Na's classes reach only CN 5 and 6, but its coordination numbers run
    // from 4 to 8: the range comes from the coordination rows.
    SiteBuilder na(OEChem::OEElemNo::Na);
    na.Ligand(water(400));
    const metal::Expectation na_generic = na.Expect();
    EXPECT_EQ(na_generic.min_cn, 4);
    EXPECT_EQ(na_generic.max_cn, 8);
    EXPECT_EQ(na_generic.classes, (Classes{"octahedral", "square-pyramid", "trigonal-bipyramid"}));

    SiteBuilder cd(OEChem::OEElemNo::Cd);
    cd.Ligand(cys(1));
    const metal::Expectation none = cd.Expect();
    EXPECT_EQ(none.motif, "");
    EXPECT_EQ(none.min_cn, 0);
    EXPECT_EQ(none.max_cn, std::numeric_limits<int>::max());
    EXPECT_TRUE(none.classes.empty());
}

TEST(MetalMotifs, Fixtures) {
    struct FixtureCase {
        const char* file;
        const char* metal;
        std::size_t n_sites;
        const char* motif;
    };
    const std::vector<FixtureCase> cases{
        {"3KS3.pdb", "ZN", 1, "Zn catalytic His3"},  {"1AAY.pdb", "ZN", 3, "Zn finger Cys2His2"},
        {"1IRO.pdb", "FE", 1, "rubredoxin Fe Cys4"}, {"1CLL.pdb", "CA", 4, "EF-hand Ca"},
        {"1PLC.pdb", "CU", 1, "type 1 (blue) Cu"},   {"2FDN.pdb", "FE", 8, "Fe-S cluster, Cys"},
        {"1A6M.pdb", "FE", 1, "heme, proximal His"},
    };
    for (const FixtureCase& fixture : cases) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const MolHealth::StructureContext ctx(mol);
        const metal::SiteSearch search = metal::find_sites(mol, THRESHOLD);
        std::size_t n_sites = 0;
        for (const metal::MetalSite& site : search.sites) {
            const std::string name = trimmed(site.metal->GetName());
            if (name.rfind(fixture.metal, 0) != 0) {
                continue;
            }
            ++n_sites;
            const OEChem::OEResidue residue = OEChem::OEAtomGetResidue(site.metal);
            EXPECT_EQ(metal::expectation_for(site, ctx).motif, fixture.motif)
                << name << " " << residue.GetResidueNumber() << " view '" << site.view
                << "': " << describe(metal::signature(site));
        }
        EXPECT_EQ(n_sites, fixture.n_sites);
    }
}

} // namespace Vallis::StructureHealth::test
