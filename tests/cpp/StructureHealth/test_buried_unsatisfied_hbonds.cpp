#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/buried_unsatisfied_hbonds.h"
#include "vallis/chem/MolHealth/detail/common.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

using Vec = std::array<double, 3>;

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, int number, const Vec& xyz) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

AssessmentResult assess(const OEChem::OEMolBase& mol,
                        const BuriedUnsatisfiedHBondOptions& options = {}) {
    const StructureContext ctx(mol);
    return BuriedUnsatisfiedHBondAssessment(options).Assess(ctx);
}

/// Options that bury every atom, so constructed fragments test only the bonds.
BuriedUnsatisfiedHBondOptions everything_buried() {
    BuriedUnsatisfiedHBondOptions options;
    options.max_buried_sasa = 1.0e6;
    return options;
}

/// A backbone carbonyl, GLY 1 C=O along +x with O at the origin.
struct Carbonyl {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* carbon;
    OEChem::OEAtomBase* oxygen;

    Carbonyl() {
        carbon = add(mol, OEChem::OEElemNo::C, "C", "GLY", 1, {-1.23, 0, 0});
        oxygen = add(mol, OEChem::OEElemNo::O, "O", "GLY", 1, {0, 0, 0});
        mol.NewBond(carbon, oxygen, 2);
    }

    // A water straight out from the O; its hydrogen goes on the O...O line.
    OEChem::OEAtomBase* AddWater(double distance, int number = 2) {
        return add(mol, OEChem::OEElemNo::O, "O", "HOH", number, {distance, 0, 0});
    }
};

std::vector<std::string> finding_labels(const AssessmentResult& result) {
    std::vector<std::string> labels;
    labels.reserve(result.findings.size());
    for (const Finding& finding : result.findings) {
        labels.push_back(residue_label(finding.atoms.at(0)) + " " + finding.atoms.at(0).atom_name);
    }
    return labels;
}

void expect_counts_match_findings(const AssessmentResult& result) {
    const auto highly = std::count_if(
        result.findings.begin(), result.findings.end(),
        [](const Finding& finding) { return finding.code == "buried_highly_unsatisfied"; });
    EXPECT_EQ(metric(result, "n_unsatisfied"), static_cast<double>(result.findings.size()));
    EXPECT_EQ(metric(result, "n_highly_unsatisfied"), static_cast<double>(highly));
}

void read_without_waters(OEChem::OEMolBase& mol, const std::string& file_name) {
    read_test_molecule(mol, file_name);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (trimmed(OEChem::OEAtomGetResidue(atom).GetName()) == "HOH") {
            mol.DeleteAtom(atom);
        }
    }
}

} // namespace

TEST(BuriedUnsatisfiedHBondAssessment, DefaultsAndName) {
    const BuriedUnsatisfiedHBondAssessment assessment;
    const BuriedUnsatisfiedHBondOptions& options = assessment.GetOptions();
    EXPECT_EQ(assessment.GetName(), "buried_unsatisfied_hbonds");
    EXPECT_EQ(assessment.GetDescription(),
              "Buried polar atoms of standard residues that make no hydrogen bond.");
    EXPECT_DOUBLE_EQ(options.max_buried_sasa, 1.0);
    EXPECT_DOUBLE_EQ(options.probe_radius, 1.4);
    EXPECT_DOUBLE_EQ(options.max_donor_acceptor_distance, 3.9);
    EXPECT_DOUBLE_EQ(options.max_hydrogen_acceptor_distance, 2.5);
    EXPECT_DOUBLE_EQ(options.min_hbond_angle, 90.0);
    EXPECT_DOUBLE_EQ(options.relaxed_max_hydrogen_acceptor_distance, 3.0);
    EXPECT_DOUBLE_EQ(options.relaxed_min_hbond_angle, 60.0);
    EXPECT_DOUBLE_EQ(options.max_metal_distance, 2.8);
    EXPECT_EQ(options.highly_unsatisfied_severity, Severity::WARNING);
    EXPECT_EQ(options.unsatisfied_severity, Severity::INFO);
}

TEST(BuriedUnsatisfiedHBondAssessment, RejectsInvalidOptions) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const auto rejects = [](const BuriedUnsatisfiedHBondOptions& options) {
        EXPECT_THROW(BuriedUnsatisfiedHBondAssessment{options}, std::invalid_argument);
    };
    for (double BuriedUnsatisfiedHBondOptions::* field :
         {&BuriedUnsatisfiedHBondOptions::probe_radius,
          &BuriedUnsatisfiedHBondOptions::max_donor_acceptor_distance,
          &BuriedUnsatisfiedHBondOptions::max_hydrogen_acceptor_distance,
          &BuriedUnsatisfiedHBondOptions::relaxed_max_hydrogen_acceptor_distance,
          &BuriedUnsatisfiedHBondOptions::max_metal_distance}) {
        for (const double value : {nan, inf, 0.0, -1.0}) {
            BuriedUnsatisfiedHBondOptions options;
            options.*field = value;
            rejects(options);
        }
    }
    for (const double value : {nan, inf, -0.5}) {
        BuriedUnsatisfiedHBondOptions options;
        options.max_buried_sasa = value;
        rejects(options);
    }
    for (double BuriedUnsatisfiedHBondOptions::* field :
         {&BuriedUnsatisfiedHBondOptions::min_hbond_angle,
          &BuriedUnsatisfiedHBondOptions::relaxed_min_hbond_angle}) {
        for (const double value : {nan, inf, 0.0, -10.0, 180.5}) {
            BuriedUnsatisfiedHBondOptions options;
            options.*field = value;
            rejects(options);
        }
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.relaxed_max_hydrogen_acceptor_distance = 2.4;
        rejects(options);
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.relaxed_min_hbond_angle = 95.0;
        rejects(options);
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.highly_unsatisfied_severity = Severity::INFO;
        options.unsatisfied_severity = Severity::WARNING;
        rejects(options);
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.highly_unsatisfied_severity = static_cast<Severity>(7);
        rejects(options);
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.unsatisfied_severity = static_cast<Severity>(-1);
        rejects(options);
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, AcceptsBoundaryOptions) {
    BuriedUnsatisfiedHBondOptions options;
    options.max_buried_sasa = 0.0;
    options.min_hbond_angle = 180.0;
    options.relaxed_min_hbond_angle = 180.0;
    options.relaxed_max_hydrogen_acceptor_distance = options.max_hydrogen_acceptor_distance;
    options.highly_unsatisfied_severity = Severity::ERROR;
    options.unsatisfied_severity = Severity::ERROR;
    EXPECT_NO_THROW(BuriedUnsatisfiedHBondAssessment{options});
}

TEST(BuriedUnsatisfiedHBondAssessment, NotApplicableWithoutStandardResidues) {
    OEChem::OEGraphMol mol;
    add(mol, OEChem::OEElemNo::O, "O", "HOH", 1, {0, 0, 0});
    add(mol, OEChem::OEElemNo::N, "N1", "LIG", 2, {3, 0, 0});
    const AssessmentResult result = assess(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no standard amino-acid residues");
    EXPECT_TRUE(result.findings.empty());
}

TEST(BuriedUnsatisfiedHBondAssessment, HighlyUnsatisfiedAtomWarns) {
    Carbonyl carbonyl;
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    EXPECT_EQ(result.status, Status::WARN);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "buried_highly_unsatisfied");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 1U);
    EXPECT_EQ(finding.atoms[0].atom_idx, carbonyl.oxygen->GetIdx());
    EXPECT_GT(finding.observed, 0.0);
    EXPECT_TRUE(std::isnan(finding.expected));
    EXPECT_TRUE(std::isnan(finding.deviation));
    // Nothing within 3.9 A could take the other role.
    EXPECT_TRUE(finding.details.empty());
    EXPECT_EQ(finding.message, "A GLY 1 O (acceptor) is buried (" +
                                   format_fixed(finding.observed, 1) +
                                   " A^2) and makes no hydrogen bond, even under relaxed criteria");
    EXPECT_EQ(metric(result, "n_polar_atoms"), 1.0);
    EXPECT_EQ(metric(result, "n_buried"), 1.0);
    expect_counts_match_findings(result);
}

TEST(BuriedUnsatisfiedHBondAssessment, WeaklyBondedAtomIsInfoAndPasses) {
    Carbonyl carbonyl;
    // On the line, H...A = 2.7: above 2.5, within the relaxed 3.0.
    carbonyl.AddWater(3.7);
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    EXPECT_EQ(result.status, Status::PASS);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "buried_unsatisfied");
    EXPECT_EQ(finding.severity, Severity::INFO);
    ASSERT_EQ(finding.details.size(), 1U);
    EXPECT_EQ(finding.details[0].name, "nearest_partner_distance");
    EXPECT_NEAR(finding.details[0].value, 3.7, 1e-6);
    EXPECT_EQ(finding.message, "A GLY 1 O (acceptor) is buried (" +
                                   format_fixed(finding.observed, 1) +
                                   " A^2) and makes only a weak hydrogen bond");
    expect_counts_match_findings(result);
}

TEST(BuriedUnsatisfiedHBondAssessment, StandardBondSatisfies) {
    Carbonyl carbonyl;
    carbonyl.AddWater(2.9);
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_buried"), 1.0);
    EXPECT_EQ(metric(result, "n_unsatisfied"), 0.0);
}

TEST(BuriedUnsatisfiedHBondAssessment, ConfiguredSeveritiesApply) {
    Carbonyl carbonyl;
    carbonyl.AddWater(3.7);
    BuriedUnsatisfiedHBondOptions options = everything_buried();
    options.unsatisfied_severity = Severity::ERROR;
    options.highly_unsatisfied_severity = Severity::ERROR;
    const AssessmentResult result = assess(carbonyl.mol, options);
    EXPECT_EQ(result.status, Status::FAIL);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].severity, Severity::ERROR);
}

TEST(BuriedUnsatisfiedHBondAssessment, MetalSatisfiesAcceptorWithOrWithoutBond) {
    for (const bool bonded : {false, true}) {
        SCOPED_TRACE(bonded ? "bonded" : "not bonded");
        Carbonyl carbonyl;
        OEChem::OEAtomBase* zinc =
            add(carbonyl.mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 2, {2.1, 0, 0});
        if (bonded) {
            carbonyl.mol.NewBond(carbonyl.oxygen, zinc, 1);
        }
        EXPECT_TRUE(assess(carbonyl.mol, everything_buried()).findings.empty());
    }
    // Beyond max_metal_distance the metal only sets the nearest distance.
    Carbonyl carbonyl;
    add(carbonyl.mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 2, {3.5, 0, 0});
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "buried_highly_unsatisfied");
    ASSERT_EQ(result.findings[0].details.size(), 1U);
    EXPECT_NEAR(result.findings[0].details[0].value, 3.5, 1e-6);
}

TEST(BuriedUnsatisfiedHBondAssessment, PartnersFromAnotherConformerDoNotCount) {
    Carbonyl carbonyl;
    OEChem::OEAtomBase* water = carbonyl.AddWater(2.9);
    set_altloc(carbonyl.oxygen, 'A');
    set_altloc(water, 'B');
    AssessmentResult result = assess(carbonyl.mol, everything_buried());
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "buried_highly_unsatisfied");
    EXPECT_TRUE(result.findings[0].details.empty());
    set_altloc(water, 'A');
    result = assess(carbonyl.mol, everything_buried());
    EXPECT_TRUE(result.findings.empty());
}

namespace {

const Finding& finding_for(const AssessmentResult& result, const OEChem::OEAtomBase* atom) {
    const auto it = std::find_if(result.findings.begin(), result.findings.end(),
                                 [atom](const Finding& finding) {
                                     return finding.atoms.at(0).atom_idx == atom->GetIdx();
                                 });
    if (it == result.findings.end()) {
        throw std::runtime_error("no finding for the atom");
    }
    return *it;
}

/// A histidine whose NE2 donates in conformer A and accepts in conformer B.
struct ConformerHistidine {
    OEChem::OEAtomBase* ne2;
    OEChem::OEAtomBase* nd1;

    ConformerHistidine(OEChem::OEMolBase& mol, int number, const Vec& ne2_xyz, double direction) {
        ne2 = add(mol, OEChem::OEElemNo::N, "NE2", "HIS", number, ne2_xyz);
        OEChem::OEAtomBase* ce1 = add(mol, OEChem::OEElemNo::C, "CE1", "HIS", number,
                                      {ne2_xyz[0], ne2_xyz[1] + direction * 1.3, ne2_xyz[2]});
        nd1 = add(mol, OEChem::OEElemNo::N, "ND1", "HIS", number,
                  {ne2_xyz[0], ne2_xyz[1] + direction * 2.6, ne2_xyz[2]});
        mol.NewBond(ne2, ce1, 1);
        mol.NewBond(ce1, nd1, 1);
        OEChem::OEAtomBase* he2 = add(mol, OEChem::OEElemNo::H, "HE2", "HIS", number,
                                      {ne2_xyz[0] + 0.87, ne2_xyz[1] + direction * 0.5, ne2_xyz[2]});
        OEChem::OEAtomBase* hd1 = add(mol, OEChem::OEElemNo::H, "HD1", "HIS", number,
                                      {ne2_xyz[0] + 0.87, ne2_xyz[1] + direction * 3.1, ne2_xyz[2]});
        mol.NewBond(ne2, he2, 1);
        mol.NewBond(nd1, hd1, 1);
        set_altloc(he2, 'A');
        set_altloc(hd1, 'B');
    }
};

} // namespace

TEST(BuriedUnsatisfiedHBondAssessment, ConformerDependentHistidineRolesSetTheNearestPartnerPerView) {
    // The carbonyl O sits 3.0 A from NE2. HE2 points 3.6 A from the O, past
    // the relaxed limit, so no bond forms in either view and only the
    // nearest-partner candidate differs.
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* carbon = add(mol, OEChem::OEElemNo::C, "C", "GLY", 1, {-1.23, 0, 0});
    OEChem::OEAtomBase* oxygen = add(mol, OEChem::OEElemNo::O, "O", "GLY", 1, {0, 0, 0});
    mol.NewBond(carbon, oxygen, 2);
    const ConformerHistidine his(mol, 2, {0, 3.0, 0}, 1.0);

    set_altloc(oxygen, 'B'); // NE2 only accepts in view B.
    AssessmentResult result = assess(mol, everything_buried());
    Finding finding = finding_for(result, oxygen);
    EXPECT_EQ(finding.code, "buried_highly_unsatisfied");
    EXPECT_TRUE(finding.details.empty());
    EXPECT_EQ(finding.atoms.size(), 1U);

    set_altloc(oxygen, 'A'); // NE2 donates in view A.
    result = assess(mol, everything_buried());
    finding = finding_for(result, oxygen);
    EXPECT_EQ(finding.code, "buried_highly_unsatisfied");
    ASSERT_EQ(finding.details.size(), 1U);
    EXPECT_NEAR(finding.details[0].value, 3.0, 1e-6);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[1].atom_idx, his.ne2->GetIdx());
}

TEST(BuriedUnsatisfiedHBondAssessment, AssessedHistidineRolesAreCheckedPerView) {
    // NE2 has a blank code, so its roles depend on the hydrogens: it donates
    // in view A (HE2) and accepts in view B (HD1). HE2 points away from the
    // carbonyl O, so no bond forms; only the nearest-partner candidacy differs.
    OEChem::OEGraphMol mol;
    const ConformerHistidine his(mol, 1, {0, 0, 0}, -1.0);
    OEChem::OEAtomBase* carbon = add(mol, OEChem::OEElemNo::C, "C", "GLY", 2, {0, 4.23, 0});
    OEChem::OEAtomBase* oxygen = add(mol, OEChem::OEElemNo::O, "O", "GLY", 2, {0, 3.0, 0});
    mol.NewBond(carbon, oxygen, 2);

    set_altloc(oxygen, 'B'); // NE2 only accepts in view B, and so does the O.
    AssessmentResult result = assess(mol, everything_buried());
    EXPECT_TRUE(finding_for(result, his.ne2).details.empty());

    set_altloc(oxygen, 'A'); // NE2 donates in view A.
    result = assess(mol, everything_buried());
    const Finding& finding = finding_for(result, his.ne2);
    ASSERT_EQ(finding.details.size(), 1U);
    EXPECT_NEAR(finding.details[0].value, 3.0, 1e-6);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[1].atom_idx, oxygen->GetIdx());
}

TEST(BuriedUnsatisfiedHBondAssessment, PartnersWithinThreeBondsDoNotCount) {
    // GLY 1 C=O and the next residue's N, bonded to that C: the N...O geometry
    // passes (N has no CA, so its hydrogen goes on the N...O line), but they
    // are two bonds apart.
    Carbonyl carbonyl;
    OEChem::OEAtomBase* n = add(carbonyl.mol, OEChem::OEElemNo::N, "N", "ALA", 2, {-1.8, 1.2, 0});
    carbonyl.mol.NewBond(carbonyl.carbon, n, 1);
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    EXPECT_EQ(metric(result, "n_polar_atoms"), 2.0);
    ASSERT_EQ(result.findings.size(), 2U);
    for (const Finding& finding : result.findings) {
        EXPECT_EQ(finding.code, "buried_highly_unsatisfied");
        EXPECT_TRUE(finding.details.empty());
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, CrambinPinned) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = assess(mol);
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_polar_atoms"), 114.0);
    EXPECT_EQ(metric(result, "n_buried"), 49.0);
    EXPECT_EQ(metric(result, "n_unsatisfied"), 5.0);
    EXPECT_EQ(metric(result, "n_highly_unsatisfied"), 5.0);
    expect_counts_match_findings(result);
    // Checked by hand: each partner in range is within three bonds or fails the
    // relaxed limits (ASN 46 N's hydrogen is 3.1 A from TYR 44 O). Crambin's
    // file has no waters.
    EXPECT_EQ(finding_labels(result),
              (std::vector<std::string>{"A SER 6 N", "A VAL 8 N", "A THR 39 N", "A TYR 44 O",
                                        "A ALA 45 N"}));
    std::vector<std::string> nearest;
    for (const Finding& finding : result.findings) {
        EXPECT_LE(finding.observed, 1.0);
        EXPECT_EQ(finding.severity, Severity::WARNING);
        nearest.push_back(finding.details.empty() ? "none"
                                                  : format_fixed(finding.details.at(0).value, 2));
    }
    // THR 39 N has no candidate: every polar atom in range is within three bonds.
    EXPECT_EQ(nearest, (std::vector<std::string>{"3.47", "3.53", "none", "3.50", "3.32"}));
}

TEST(BuriedUnsatisfiedHBondAssessment, CrambinPartnersSitAtTheNearestDistance) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = assess(mol);
    ASSERT_EQ(result.findings.size(), 5U);
    std::vector<std::string> partners;
    for (const Finding& finding : result.findings) {
        EXPECT_EQ(finding.kind, FindingKind::ATOM);
        ASSERT_FALSE(finding.atoms.empty());
        EXPECT_EQ(finding.atoms[0].role, AtomRole::SUBJECT);
        if (finding.details.empty()) {
            EXPECT_EQ(finding.atoms.size(), 1U);
            partners.emplace_back("none");
            continue;
        }
        ASSERT_EQ(finding.atoms.size(), 2U);
        const AtomRef& partner = finding.atoms[1];
        EXPECT_EQ(partner.role, AtomRole::PARTNER);
        const auto a = coords(mol, mol.GetAtom(OEChem::OEHasAtomIdx(finding.atoms[0].atom_idx)));
        const auto b = coords(mol, mol.GetAtom(OEChem::OEHasAtomIdx(partner.atom_idx)));
        const double d = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                                   (a[2] - b[2]) * (a[2] - b[2]));
        EXPECT_NEAR(d, finding.details[0].value, 1e-9);
        partners.push_back(residue_label(partner) + " " + partner.atom_name);
    }
    // THR 39 N has no candidate within 3.9 A, so it lists no partner.
    EXPECT_EQ(partners, (std::vector<std::string>{"A CYS 4 O", "A SER 6 O", "none", "A ASN 46 N",
                                                  "A CYS 4 O"}));
}

TEST(BuriedUnsatisfiedHBondAssessment, WeakPartnerIsListed) {
    Carbonyl carbonyl;
    OEChem::OEAtomBase* water = carbonyl.AddWater(3.7);
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.kind, FindingKind::ATOM);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[0].atom_idx, carbonyl.oxygen->GetIdx());
    EXPECT_EQ(finding.atoms[0].role, AtomRole::SUBJECT);
    EXPECT_EQ(finding.atoms[1].atom_idx, water->GetIdx());
    EXPECT_EQ(finding.atoms[1].role, AtomRole::PARTNER);
    EXPECT_EQ(finding.atoms[1].residue_name, "HOH");
}

TEST(BuriedUnsatisfiedHBondAssessment, MetalOutOfReachIsThePartner) {
    Carbonyl carbonyl;
    OEChem::OEAtomBase* zinc = add(carbonyl.mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 2, {3.5, 0, 0});
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    ASSERT_EQ(result.findings.size(), 1U);
    ASSERT_EQ(result.findings[0].atoms.size(), 2U);
    EXPECT_EQ(result.findings[0].atoms[1].atom_idx, zinc->GetIdx());
    EXPECT_EQ(result.findings[0].atoms[1].role, AtomRole::PARTNER);
}

TEST(BuriedUnsatisfiedHBondAssessment, TiedPartnersGoToTheLowerAtomIndex) {
    // Two waters 3.7 A from the O, along +y and +x: neither is a standard bond.
    for (const bool y_first : {true, false}) {
        SCOPED_TRACE(y_first ? "y first" : "x first");
        Carbonyl carbonyl;
        const Vec first_xyz = y_first ? Vec{0, 3.7, 0} : Vec{3.7, 0, 0};
        const Vec second_xyz = y_first ? Vec{3.7, 0, 0} : Vec{0, 3.7, 0};
        OEChem::OEAtomBase* first =
            add(carbonyl.mol, OEChem::OEElemNo::O, "O", "HOH", 2, first_xyz);
        add(carbonyl.mol, OEChem::OEElemNo::O, "O", "HOH", 3, second_xyz);
        const AssessmentResult result = assess(carbonyl.mol, everything_buried());
        ASSERT_EQ(result.findings.size(), 1U);
        ASSERT_EQ(result.findings[0].atoms.size(), 2U);
        EXPECT_EQ(result.findings[0].atoms[1].atom_idx, first->GetIdx());
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, ZeroMaxBuriedSasaBuriesOnlyFullyCoveredAtoms) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    BuriedUnsatisfiedHBondOptions options;
    options.max_buried_sasa = 0.0;
    const AssessmentResult result = assess(mol, options);
    EXPECT_LT(metric(result, "n_buried"), 49.0);
    EXPECT_GT(metric(result, "n_buried"), 0.0);
    for (const Finding& finding : result.findings) {
        EXPECT_EQ(finding.observed, 0.0);
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, MyoglobinPinnedWithAndWithoutWaters) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    const AssessmentResult with_waters = assess(mol);
    EXPECT_EQ(with_waters.status, Status::PASS);
    EXPECT_EQ(metric(with_waters, "n_polar_atoms"), 422.0);
    EXPECT_EQ(metric(with_waters, "n_buried"), 229.0);
    EXPECT_EQ(metric(with_waters, "n_unsatisfied"), 8.0);
    EXPECT_EQ(metric(with_waters, "n_highly_unsatisfied"), 0.0);
    expect_counts_match_findings(with_waters);
    // Checked by hand: each is a donor with SASA at most 0.4 A^2. Every partner
    // in range is within three bonds or fails the standard limits, and at
    // least one passes the relaxed ones (GLU 41 N's hydrogen is 2.62 A from
    // PRO 37 O). The nearest acceptor can be one that fails outright: ARG 31
    // NE's hydrogen is 3.31 A from SER 35 OG, and GLU 41 N's is 3.35 A from
    // THR 39 O.
    EXPECT_EQ(finding_labels(with_waters),
              (std::vector<std::string>{"A ARG 31 NE", "A GLU 41 N", "A THR 51 N", "A HIS 82 N",
                                        "A GLU 83 N", "A GLU 85 N", "A LEU 89 N", "A ALA 127 N"}));
    std::vector<std::string> wet_nearest;
    std::vector<std::string> wet_partners;
    for (const Finding& finding : with_waters.findings) {
        EXPECT_EQ(finding.code, "buried_unsatisfied");
        EXPECT_EQ(finding.severity, Severity::INFO);
        wet_nearest.push_back(
            finding.details.empty() ? "none" : format_fixed(finding.details.at(0).value, 2));
        wet_partners.push_back(finding.atoms.size() < 2 ? "none"
                                                        : residue_label(finding.atoms[1]) + " " +
                                                              finding.atoms[1].atom_name);
    }
    EXPECT_EQ(wet_nearest, (std::vector<std::string>{"3.36", "3.29", "3.45", "2.99", "2.76", "2.94",
                                                     "3.20", "2.85"}));
    EXPECT_EQ(wet_partners, (std::vector<std::string>{"A SER 35 OG", "A THR 39 O", "A GLU 54 OE1",
                                                      "A GLY 80 O", "A GLU 83 OE1", "A GLU 85 OE1",
                                                      "A LEU 86 O", "A ASP 126 OD1"}));

    OEChem::OEGraphMol dry;
    read_without_waters(dry, "1A6M.pdb");
    const AssessmentResult without_waters = assess(dry);
    EXPECT_EQ(without_waters.status, Status::WARN);
    // Waters never shield, so burial does not change.
    EXPECT_EQ(metric(without_waters, "n_polar_atoms"), 422.0);
    EXPECT_EQ(metric(without_waters, "n_buried"), 229.0);
    EXPECT_EQ(metric(without_waters, "n_unsatisfied"), 14.0);
    EXPECT_EQ(metric(without_waters, "n_highly_unsatisfied"), 2.0);
    expect_counts_match_findings(without_waters);
    // Checked by hand: the heme shields ARG 45 N (0.6 A^2; about 2 A^2 without
    // it), and each N's only partner beyond three bonds is a backbone O whose
    // hydrogen distance fails even the relaxed limit (3.22 A and 3.35 A).
    std::vector<std::string> highly;
    for (const Finding& finding : without_waters.findings) {
        if (finding.code != "buried_highly_unsatisfied") {
            continue;
        }
        EXPECT_EQ(finding.severity, Severity::WARNING);
        ASSERT_EQ(finding.details.size(), 1U);
        ASSERT_EQ(finding.atoms.size(), 2U);
        highly.push_back(residue_label(finding.atoms[0]) + " " + finding.atoms[0].atom_name + " " +
                         format_fixed(finding.details[0].value, 2) + " " +
                         residue_label(finding.atoms[1]) + " " + finding.atoms[1].atom_name);
    }
    EXPECT_EQ(highly, (std::vector<std::string>{"A ARG 45 N 3.17 A PHE 43 O",
                                                "A GLY 80 N 3.16 A LYS 78 O"}));
    // Waters can only remove findings.
    const auto wet = finding_labels(with_waters);
    const auto dry_labels = finding_labels(without_waters);
    const std::set<std::string> dry_set(dry_labels.begin(), dry_labels.end());
    for (const std::string& label : wet) {
        EXPECT_EQ(dry_set.count(label), 1U) << label;
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, MyoglobinWithAlternateLocations) {
    OEChem::OEGraphMol mol;
    OEChem::oemolistream stream;
    ASSERT_TRUE(stream.open(std::string(VALLIS_STRUCTUREHEALTH_TEST_DATA_DIR) + "/1A6M.pdb"));
    stream.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                                OEChem::OEIFlavor::PDB::Default |
                                                OEChem::OEIFlavor::PDB::ALTLOC);
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
    const AssessmentResult result = assess(mol);
    EXPECT_EQ(metric(result, "n_polar_atoms"), 458.0);
    EXPECT_EQ(metric(result, "n_buried"), 230.0);
    EXPECT_EQ(metric(result, "n_unsatisfied"), 7.0);
    EXPECT_EQ(metric(result, "n_highly_unsatisfied"), 0.0);
    expect_counts_match_findings(result);
}

TEST(BuriedUnsatisfiedHBondAssessment, AntibodyPinnedWithAndWithoutHydrogens) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IGT.pdb");
    const AssessmentResult with_hydrogens = assess(mol);
    EXPECT_EQ(with_hydrogens.status, Status::WARN);
    EXPECT_EQ(metric(with_hydrogens, "n_polar_atoms"), 3630.0);
    EXPECT_EQ(metric(with_hydrogens, "n_buried"), 1800.0);
    EXPECT_EQ(metric(with_hydrogens, "n_unsatisfied"), 491.0);
    EXPECT_EQ(metric(with_hydrogens, "n_highly_unsatisfied"), 240.0);
    expect_counts_match_findings(with_hydrogens);
    // Checked by hand, using the file's hydrogens:
    // - A GLN 6 OE1 (0.0 A^2): TYR 86 O at 2.63 A is another acceptor, and the
    //   hydrogens of THR 102 N (3.21 A) and TYR 87 N (4.53 A) are out of reach.
    // - C ASN 137 ND2 (0.2 A^2): its hydrogens are 3.22 A from D THR 192 OG1
    //   and 3.12 A from D THR 139 OG1, beyond the relaxed limit.
    // - B TRP 36 NE1 (0.0 A^2): its hydrogen is 1.90 A from TYR 79 O, but an
    //   angle at the O is 89.9 degrees, so the bond is only weak; LEU 80 N is
    //   another donor.
    struct Sampled {
        std::string label;
        std::string code;
        Severity severity;
        std::string nearest;
        std::string partner;
    };
    for (const Sampled& expected :
         {Sampled{"A GLN 6 OE1", "buried_highly_unsatisfied", Severity::WARNING, "3.40",
                  "A THR 102 N"},
          Sampled{"C ASN 137 ND2", "buried_highly_unsatisfied", Severity::WARNING, "3.33",
                  "D THR 192 OG1"},
          Sampled{"B TRP 36 NE1", "buried_unsatisfied", Severity::INFO, "2.83", "B TYR 79 O"}}) {
        SCOPED_TRACE(expected.label);
        const auto found = std::find_if(
            with_hydrogens.findings.begin(), with_hydrogens.findings.end(),
            [&expected](const Finding& finding) {
                return residue_label(finding.atoms.at(0)) + " " + finding.atoms.at(0).atom_name ==
                       expected.label;
            });
        ASSERT_NE(found, with_hydrogens.findings.end());
        EXPECT_EQ(found->code, expected.code);
        EXPECT_EQ(found->severity, expected.severity);
        ASSERT_EQ(found->details.size(), 1U);
        ASSERT_EQ(found->atoms.size(), 2U);
        EXPECT_EQ(format_fixed(found->details[0].value, 2), expected.nearest);
        EXPECT_EQ(residue_label(found->atoms[1]) + " " + found->atoms[1].atom_name,
                  expected.partner);
    }

    OEChem::OESuppressHydrogens(mol);
    const AssessmentResult without_hydrogens = assess(mol);
    // Hydrogens never shield, so burial does not change.
    EXPECT_EQ(metric(without_hydrogens, "n_polar_atoms"), 3630.0);
    EXPECT_EQ(metric(without_hydrogens, "n_buried"), 1800.0);
    EXPECT_EQ(metric(without_hydrogens, "n_unsatisfied"), 475.0);
    EXPECT_EQ(metric(without_hydrogens, "n_highly_unsatisfied"), 226.0);
    expect_counts_match_findings(without_hydrogens);
}

} // namespace Vallis::StructureHealth::test
