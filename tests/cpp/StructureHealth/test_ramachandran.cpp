#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/ramachandran.h"

#include <oebio.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <initializer_list>
#include <limits>
#include <string>

namespace Vallis::StructureHealth::test {

namespace {

/// Return crambin PDB text in which the CA of one residue has A and B alternate locations.
std::string crambin_with_alternate_ca(int residue_number) {
    std::ifstream file(std::string(VALLIS_STRUCTUREHEALTH_TEST_DATA_DIR) + "/1crn.pdb");
    std::string text;
    std::string line;
    while (std::getline(file, line)) {
        const bool is_target = line.compare(0, 6, "ATOM  ") == 0 && line.size() >= 54 &&
                               trimmed(line.substr(12, 4)) == "CA" &&
                               std::stoi(line.substr(22, 4)) == residue_number;
        if (!is_target) {
            text.append(line).append("\n");
            continue;
        }
        // Columns 31-38 hold x; the B conformer is shifted by 0.3 A along it.
        std::string a_line = line;
        a_line[16] = 'A';
        std::string b_line = a_line;
        b_line[16] = 'B';
        std::array<char, 9> x{};
        std::snprintf(x.data(), x.size(), "%8.3f", std::stod(line.substr(30, 8)) + 0.3);
        b_line.replace(30, 8, x.data());
        text.append(a_line).append("\n").append(b_line).append("\n");
    }
    return text;
}

} // namespace

TEST(RamachandranAssessment, Name) {
    const RamachandranAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "ramachandran");
    EXPECT_FALSE(assessment.GetDescription().empty());
}

TEST(RamachandranAssessment, CrambinMatchesWwpdbReport) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = RamachandranAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(result.status, Status::PASS);
    ASSERT_EQ(result.metrics.size(), 6U);
    EXPECT_EQ(result.metrics[0].name, "n_assessed");
    EXPECT_EQ(result.metrics[1].name, "n_favored");
    EXPECT_EQ(result.metrics[2].name, "n_allowed");
    EXPECT_EQ(result.metrics[3].name, "n_outliers");
    EXPECT_EQ(result.metrics[4].name, "pct_favored");
    EXPECT_EQ(result.metrics[5].name, "pct_outliers");
    // The two termini cannot be classified.
    EXPECT_EQ(metric(result, "n_assessed"), 44.0);
    EXPECT_EQ(metric(result, "n_outliers"), 0.0);
    // Count the categories directly with OEBio's (mol, residue) constructor, so a swap of
    // Favored and Allowed in the assessment cannot pass.
    double favored = 0.0;
    double allowed = 0.0;
    double outliers = 0.0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (trimmed(atom->GetName()) != "CA") {
            continue;
        }
        const OEBio::OERamachandranAnalysis analysis(mol, OEChem::OEAtomGetResidue(atom));
        const unsigned int category = analysis.GetRamaCategory();
        if (category == OEBio::OERamaCategory::Favored) {
            favored += 1.0;
        } else if (category == OEBio::OERamaCategory::Allowed) {
            allowed += 1.0;
        } else if (category == OEBio::OERamaCategory::Outlier) {
            outliers += 1.0;
        }
    }
    EXPECT_EQ(metric(result, "n_favored"), favored);
    EXPECT_EQ(metric(result, "n_allowed"), allowed);
    EXPECT_EQ(metric(result, "n_outliers"), outliers);
    EXPECT_DOUBLE_EQ(metric(result, "pct_favored"),
                     100.0 * favored / (favored + allowed + outliers));
    EXPECT_EQ(metric(result, "pct_outliers"), 0.0);
}

TEST(RamachandranAssessment, ResidueWithAlternateCaIsStillAssessed) {
    OEChem::OEGraphMol plain;
    read_crambin(plain);
    const AssessmentResult baseline = RamachandranAssessment().Run(plain);

    // The alternate must come from PDB text read with the ALTLOC flavor: only then does OEBio's
    // (mol, residue) constructor return Unknown for the residue, which is the case the atom
    // constructor in the assessment is meant to handle.
    OEChem::OEGraphMol mol;
    OEChem::oemolistream ifs;
    ifs.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                             OEChem::OEIFlavor::PDB::Default |
                                             OEChem::OEIFlavor::PDB::ALTLOC);
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ASSERT_TRUE(ifs.openstring(crambin_with_alternate_ca(20)));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));

    OEChem::OEAtomBase* ca = find_atom(mol, 20, "CA");
    ASSERT_NE(ca, nullptr);
    EXPECT_EQ(OEChem::OEAtomGetResidue(ca).GetAlternateLocation(), 'A');
    EXPECT_EQ(OEBio::OERamachandranAnalysis(mol, OEChem::OEAtomGetResidue(ca)).GetRamaCategory(),
              OEBio::OERamaCategory::Unknown);
    const unsigned int first_ca_category = OEBio::OERamachandranAnalysis(ca).GetRamaCategory();
    ASSERT_NE(first_ca_category, OEBio::OERamaCategory::Unknown);

    const AssessmentResult result = RamachandranAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), 44.0);
    EXPECT_EQ(metric(result, "n_assessed"), metric(baseline, "n_assessed"));
    EXPECT_EQ(metric(result, "n_favored"), metric(baseline, "n_favored"));
    EXPECT_EQ(metric(result, "n_allowed"), metric(baseline, "n_allowed"));
    EXPECT_EQ(metric(result, "n_outliers"), metric(baseline, "n_outliers"));
}

TEST(RamachandranAssessment, DisallowedTorsionsGiveOneOutlier) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // Residue 44 lies outside every disulfide ring, so its phi and psi can be set.
    // phi = psi = 0 is deep in the disallowed region for a general residue.
    ASSERT_TRUE(OEChem::OESetTorsion(mol, find_atom(mol, 43, "C"), find_atom(mol, 44, "N"),
                                     find_atom(mol, 44, "CA"), find_atom(mol, 44, "C"), 0.0));
    ASSERT_TRUE(OEChem::OESetTorsion(mol, find_atom(mol, 44, "N"), find_atom(mol, 44, "CA"),
                                     find_atom(mol, 44, "C"), find_atom(mol, 45, "N"), 0.0));
    const AssessmentResult result = RamachandranAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "ramachandran_outlier");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 3U);
    EXPECT_EQ(finding.atoms[0].atom_name, "N");
    EXPECT_EQ(finding.atoms[1].atom_name, "CA");
    EXPECT_EQ(finding.atoms[2].atom_name, "C");
    EXPECT_EQ(finding.kind, FindingKind::RESIDUE);
    EXPECT_EQ(roles_of(finding),
              (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT, AtomRole::SUBJECT}));
    EXPECT_EQ(finding.atoms[1].residue_number, 44);
    ASSERT_EQ(finding.details.size(), 4U);
    EXPECT_EQ(finding.details[0].name, "phi");
    EXPECT_EQ(finding.details[1].name, "psi");
    EXPECT_EQ(finding.details[2].name, "score");
    EXPECT_EQ(finding.details[3].name, "rama_type");
    EXPECT_NEAR(finding.details[0].value, 0.0, 0.01);
    EXPECT_NEAR(finding.details[1].value, 0.0, 0.01);
    EXPECT_EQ(finding.observed, finding.details[2].value);
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_outliers"), 1.0);
}

TEST(RamachandranAssessment, NothingToClassifyIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    EXPECT_EQ(RamachandranAssessment().Run(empty).status, Status::NOT_APPLICABLE);

    OEChem::OEGraphMol ethanol;
    OEChem::OESmilesToMol(ethanol, "CCO");
    ethanol.SetDimension(3);
    const AssessmentResult result = RamachandranAssessment().Run(ethanol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_FALSE(result.message.empty());
}

TEST(RamachandranAssessment, UndefinedTorsionIsNotClassified) {
    OEChem::OEGraphMol plain;
    read_crambin(plain);
    const AssessmentResult baseline = RamachandranAssessment().Run(plain);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // N on top of CA leaves the phi of ARG 10 undefined.
    OEChem::OEAtomBase* nitrogen = find_atom(mol, 10, "N");
    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    ASSERT_NE(nitrogen, nullptr);
    ASSERT_NE(alpha, nullptr);
    set_coords(mol, nitrogen, coords(mol, alpha));
    // OEBio still classifies the residue, reading the undefined phi as 0 degrees.
    ASSERT_NE(OEBio::OERamachandranAnalysis(alpha).GetRamaCategory(),
              OEBio::OERamaCategory::Unknown);

    const AssessmentResult result = RamachandranAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), metric(baseline, "n_assessed") - 1.0);
    for (const Finding& finding : result.findings) {
        EXPECT_FALSE(mentions_atom(finding, alpha)) << finding.message;
    }
}

TEST(RamachandranAssessment, UndefinedTorsionThroughDistantBondedNeighbourIsNotClassified) {
    OEChem::OEGraphMol plain;
    read_crambin(plain);
    const AssessmentResult baseline = RamachandranAssessment().Run(plain);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEAtomBase* previous_carbon = find_atom(mol, 9, "C");
    OEChem::OEAtomBase* nitrogen = find_atom(mol, 10, "N");
    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    ASSERT_NE(previous_carbon, nullptr);
    ASSERT_NE(nitrogen, nullptr);
    ASSERT_NE(alpha, nullptr);
    // C of residue 9 goes 3.0 A beyond N on the CA-N line: collinear, so the phi of residue 10
    // is undefined, and past the 2.5 A peptide-bond cutoff, though the C-N bond remains.
    const auto n_xyz = coords(mol, nitrogen);
    const auto ca_xyz = coords(mol, alpha);
    std::array<double, 3> direction{};
    double length = 0.0;
    for (std::size_t k = 0; k < 3; ++k) {
        direction[k] = n_xyz[k] - ca_xyz[k];
        length += direction[k] * direction[k];
    }
    length = std::sqrt(length);
    std::array<double, 3> xyz{};
    for (std::size_t k = 0; k < 3; ++k) {
        xyz[k] = n_xyz[k] + 3.0 * direction[k] / length;
    }
    set_coords(mol, previous_carbon, xyz);
    // OEBio follows the bond, so it still classifies the residue from an arbitrary phi.
    ASSERT_NE(OEBio::OERamachandranAnalysis(alpha).GetRamaCategory(),
              OEBio::OERamaCategory::Unknown);

    const AssessmentResult result = RamachandranAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), metric(baseline, "n_assessed") - 1.0);
    for (const Finding& finding : result.findings) {
        EXPECT_FALSE(mentions_atom(finding, alpha)) << finding.message;
    }
}

TEST(RamachandranAssessment, UnrelatedCrossResidueBondDoesNotExcludeDefinedTorsion) {
    // C of residue 20 goes 3.0 A beyond N(10) on the CA-N line, so it is collinear with the
    // phi atoms of residue 10 if it were taken as that residue's predecessor.
    auto move_carbon = [](OEChem::OEGraphMol& mol) {
        OEChem::OEAtomBase* far_carbon = find_atom(mol, 20, "C");
        OEChem::OEAtomBase* nitrogen = find_atom(mol, 10, "N");
        OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
        ASSERT_NE(far_carbon, nullptr);
        ASSERT_NE(nitrogen, nullptr);
        ASSERT_NE(alpha, nullptr);
        const auto n_xyz = coords(mol, nitrogen);
        const auto ca_xyz = coords(mol, alpha);
        std::array<double, 3> direction{};
        double length = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
            direction[k] = n_xyz[k] - ca_xyz[k];
            length += direction[k] * direction[k];
        }
        length = std::sqrt(length);
        std::array<double, 3> xyz{};
        for (std::size_t k = 0; k < 3; ++k) {
            xyz[k] = n_xyz[k] + 3.0 * direction[k] / length;
        }
        set_coords(mol, far_carbon, xyz);
    };

    OEChem::OEGraphMol unbonded;
    read_crambin(unbonded);
    move_carbon(unbonded);
    const AssessmentResult baseline = RamachandranAssessment().Run(unbonded);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    move_carbon(mol);
    OEChem::OEAtomBase* nitrogen = find_atom(mol, 10, "N");
    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    OEChem::OEAtomBase* far_carbon = find_atom(mol, 20, "C");
    ASSERT_NE(nitrogen, nullptr);
    ASSERT_NE(alpha, nullptr);
    ASSERT_NE(far_carbon, nullptr);
    ASSERT_NE(mol.NewBond(nitrogen, far_carbon, 1), nullptr);
    // OEBio pairs residue 10 with residue 9, so its phi is unaffected by the extra bond.
    ASSERT_NE(OEBio::OERamachandranAnalysis(alpha).GetRamaCategory(),
              OEBio::OERamaCategory::Unknown);

    const AssessmentResult result = RamachandranAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), metric(baseline, "n_assessed"));
}

namespace {

// Moves one backbone atom of crambin to infinity and checks that every residue whose phi or
// psi uses it is left out of the assessment and out of the findings.
void expect_infinite_atom_excludes(int atom_residue, const char* atom_name,
                                   std::initializer_list<int> affected) {
    OEChem::OEGraphMol plain;
    read_crambin(plain);
    const AssessmentResult baseline = RamachandranAssessment().Run(plain);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEAtomBase* moved = find_atom(mol, atom_residue, atom_name);
    ASSERT_NE(moved, nullptr);
    auto xyz = coords(mol, moved);
    xyz[0] = std::numeric_limits<double>::infinity();
    set_coords(mol, moved, xyz);

    const AssessmentResult result = RamachandranAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"),
              metric(baseline, "n_assessed") - static_cast<double>(affected.size()));
    for (const int residue : affected) {
        const OEChem::OEAtomBase* alpha = find_atom(mol, residue, "CA");
        ASSERT_NE(alpha, nullptr);
        for (const Finding& finding : result.findings) {
            EXPECT_FALSE(mentions_atom(finding, alpha)) << finding.message;
        }
    }
}

} // namespace

TEST(RamachandranAssessment, InfinitePredecessorCarbonIsNotClassified) {
    // C of residue 9 enters the psi of residue 9 and the phi of residue 10.
    expect_infinite_atom_excludes(9, "C", {9, 10});
}

TEST(RamachandranAssessment, InfiniteSuccessorNitrogenIsNotClassified) {
    // N of residue 11 enters the psi of residue 10 and the phi of residue 11.
    expect_infinite_atom_excludes(11, "N", {10, 11});
}

} // namespace Vallis::StructureHealth::test
