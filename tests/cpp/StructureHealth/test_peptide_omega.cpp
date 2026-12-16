#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/peptide_omega.h"

#include <cmath>
#include <string>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double PI = 3.14159265358979323846;

/// Build CA(1)-C(1)-N(2)-CA(2) of two residues with |omega| = omega_degrees, in double precision.
void make_peptide(OEChem::OEMol& mol, double omega_degrees, const std::string& second = "ALA") {
    const double omega = omega_degrees * PI / 180.0;
    add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, -0.5, 1.4, 0.0);
    add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, 0.0, 0.0, 0.0);
    add_atom(mol, OEChem::OEElemNo::N, "N", second, 2, 1.33, 0.0, 0.0);
    add_atom(mol, OEChem::OEElemNo::C, "CA", second, 2, 1.83, 1.4 * std::cos(omega),
             1.4 * std::sin(omega));
}

AssessmentResult omega_at(double omega_degrees) {
    OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
    make_peptide(mol, omega_degrees);
    return PeptideOmegaAssessment().Run(mol);
}

void set_omega(OEChem::OEMolBase& mol, int residue_i, double degrees) {
    ASSERT_TRUE(OEChem::OESetTorsion(mol, find_atom(mol, residue_i, "CA"),
                                     find_atom(mol, residue_i, "C"),
                                     find_atom(mol, residue_i + 1, "N"),
                                     find_atom(mol, residue_i + 1, "CA"), degrees * PI / 180.0));
}

} // namespace

TEST(PeptideOmegaAssessment, Name) {
    const PeptideOmegaAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "peptide_omega");
    EXPECT_EQ(assessment.GetDescription(),
              "Classifies peptide omega torsions as trans, cis, or twisted.");
}

TEST(PeptideOmegaAssessment, CrambinMatchesOmegalyze) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 4U);
    EXPECT_EQ(result.metrics[0].name, "n_peptides");
    EXPECT_EQ(result.metrics[1].name, "n_cis_proline");
    EXPECT_EQ(result.metrics[2].name, "n_cis_general");
    EXPECT_EQ(result.metrics[3].name, "n_twisted");
    // molprobity.omegalyze (CCP4 9) reports 5 peptides before a proline and 40
    // others, none cis or twisted.
    EXPECT_EQ(metric(result, "n_peptides"), 45.0);
    EXPECT_EQ(metric(result, "n_cis_proline"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_general"), 0.0);
    EXPECT_EQ(metric(result, "n_twisted"), 0.0);
}

TEST(PeptideOmegaAssessment, CisNonProlinePeptideIsAWarning) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_omega(mol, 44, 0.0); // TYR 44 - ALA 45
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "cis_peptide");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 4U);
    EXPECT_EQ(finding.atoms[0].atom_name, "CA");
    EXPECT_EQ(finding.atoms[1].atom_name, "C");
    EXPECT_EQ(finding.atoms[2].atom_name, "N");
    EXPECT_EQ(finding.atoms[3].atom_name, "CA");
    EXPECT_EQ(finding.kind, FindingKind::TORSION);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT,
                                                        AtomRole::SUBJECT, AtomRole::SUBJECT}));
    EXPECT_NEAR(finding.observed, 0.0, 0.01);
    EXPECT_EQ(finding.message.rfind("A TYR 44 CA-C-A ALA 45 N-CA omega ", 0), 0U)
        << finding.message;
    EXPECT_NE(finding.message.find(" deg (cis peptide)"), std::string::npos) << finding.message;
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_cis_general"), 1.0);
}

TEST(PeptideOmegaAssessment, CisProlineIsInformational) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_omega(mol, 40, 0.0); // CYS 40 - PRO 41
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "cis_proline");
    EXPECT_EQ(result.findings[0].severity, Severity::INFO);
    EXPECT_NE(result.findings[0].message.find(" deg (cis proline)"), std::string::npos);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_EQ(metric(result, "n_cis_proline"), 1.0);
}

TEST(PeptideOmegaAssessment, TwistedPeptideIsAnError) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_omega(mol, 44, 90.0);
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "twisted_peptide");
    EXPECT_EQ(result.findings[0].severity, Severity::ERROR);
    EXPECT_NEAR(result.findings[0].observed, 90.0, 0.01);
    EXPECT_EQ(result.findings[0].message,
              "A TYR 44 CA-C-A ALA 45 N-CA omega 90.0 deg (twisted peptide)");
    EXPECT_EQ(result.status, Status::FAIL);
    EXPECT_EQ(metric(result, "n_twisted"), 1.0);
}

TEST(PeptideOmegaAssessment, BoundariesBelongToTwisted) {
    const AssessmentResult at_30 = omega_at(30.0);
    ASSERT_EQ(at_30.findings.size(), 1U);
    EXPECT_EQ(at_30.findings[0].code, "twisted_peptide");
    EXPECT_NEAR(std::fabs(at_30.findings[0].observed), 30.0, 1e-9);

    const AssessmentResult under_30 = omega_at(29.999);
    ASSERT_EQ(under_30.findings.size(), 1U);
    EXPECT_EQ(under_30.findings[0].code, "cis_peptide");

    const AssessmentResult at_150 = omega_at(150.0);
    ASSERT_EQ(at_150.findings.size(), 1U);
    EXPECT_EQ(at_150.findings[0].code, "twisted_peptide");
    EXPECT_NEAR(std::fabs(at_150.findings[0].observed), 150.0, 1e-9);

    const AssessmentResult over_150 = omega_at(150.001);
    EXPECT_TRUE(over_150.findings.empty());
    EXPECT_EQ(metric(over_150, "n_peptides"), 1.0);
    EXPECT_EQ(over_150.status, Status::PASS);
}

TEST(PeptideOmegaAssessment, LinkWithoutCaIsNotCounted) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    delete_atom(mol, 45, "CA");
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    // Both peptides that involve residue 45 lose a torsion atom.
    EXPECT_EQ(metric(result, "n_peptides"), 43.0);
}

TEST(PeptideOmegaAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_peptides"), 43.0);
}

TEST(PeptideOmegaAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = PeptideOmegaAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no linked standard amino-acid residues with CA atoms to measure");
    EXPECT_EQ(metric(result, "n_peptides"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_proline"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_general"), 0.0);
    EXPECT_EQ(metric(result, "n_twisted"), 0.0);
}

TEST(PeptideOmegaAssessment, UndefinedOmegaIsSkipped) {
    for (const double x : {2.83, std::nan("")}) {
        OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
        add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, -0.5, 1.4, 0.0);
        add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, 0.0, 0.0, 0.0);
        add_atom(mol, OEChem::OEElemNo::N, "N", "ALA", 2, 1.33, 0.0, 0.0);
        add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 2, x, 0.0, 0.0);
        const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
        EXPECT_EQ(result.status, Status::NOT_APPLICABLE) << x;
        EXPECT_EQ(metric(result, "n_peptides"), 0.0) << x;
        EXPECT_TRUE(result.findings.empty()) << x;
    }
}

TEST(PeptideOmegaAssessment, NoMeasurableCandidateIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message,
              "no linked standard amino-acid residues with a defined omega torsion");
    EXPECT_EQ(metric(result, "n_peptides"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_proline"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_general"), 0.0);
    EXPECT_EQ(metric(result, "n_twisted"), 0.0);
}

} // namespace Vallis::StructureHealth::test
