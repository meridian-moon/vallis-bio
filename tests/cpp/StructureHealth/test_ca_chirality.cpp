#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/ca_chirality.h"
#include "vallis/chem/MolHealth/context.h"

#include <cmath>
#include <string>

namespace Vallis::StructureHealth::test {

TEST(CaChiralityAssessment, Name) {
    const CaChiralityAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "ca_chirality");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports CA atoms of standard amino acids modeled with inverted (D) chirality.");
}

TEST(CaChiralityAssessment, CrambinIsAllL) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 2U);
    EXPECT_EQ(result.metrics[0].name, "n_assessed");
    EXPECT_EQ(result.metrics[1].name, "n_inverted");
    // 46 residues, 4 of them GLY.
    EXPECT_EQ(metric(result, "n_assessed"), 42.0);
    EXPECT_EQ(metric(result, "n_inverted"), 0.0);
}

TEST(CaChiralityAssessment, MirroredCbetaIsInverted) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_coords(mol, find_atom(mol, 45, "CB"), mirrored_cbeta(mol, 45));
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "ca_chirality_inverted");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    ASSERT_EQ(finding.atoms.size(), 4U);
    EXPECT_EQ(finding.atoms[0].atom_name, "N");
    EXPECT_EQ(finding.atoms[1].atom_name, "CA");
    EXPECT_EQ(finding.atoms[2].atom_name, "C");
    EXPECT_EQ(finding.atoms[3].atom_name, "CB");
    EXPECT_EQ(finding.kind, FindingKind::ATOM);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::CONTEXT, AtomRole::SUBJECT,
                                                        AtomRole::CONTEXT, AtomRole::CONTEXT}));
    EXPECT_EQ(finding.atoms[1].residue_number, 45);
    EXPECT_LT(finding.observed, -2.0);
    EXPECT_EQ(finding.message.rfind("A ALA 45 CA chiral volume -", 0), 0U) << finding.message;
    EXPECT_NE(finding.message.find(" A^3 is negative (D form modeled for an L amino acid)"),
              std::string::npos)
        << finding.message;
    EXPECT_EQ(result.status, Status::FAIL);
    EXPECT_EQ(metric(result, "n_inverted"), 1.0);
}

TEST(CaChiralityAssessment, FirstAlternateCbetaIsMeasured) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    add_alternate_cbeta(mol, 45, mirrored_cbeta(mol, 45));
    // Both CB atoms belong to the one residue 45 of the context.
    const StructureContext ctx(mol);
    std::size_t cbeta_count = 0;
    for (const OEChem::OEAtomBase* atom : ctx.GetResidues()[44].atoms) {
        cbeta_count += trimmed(atom->GetName()) == "CB" ? 1 : 0;
    }
    ASSERT_EQ(cbeta_count, 2U);
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_assessed"), 42.0);
}

TEST(CaChiralityAssessment, NonFiniteCoordinatesAreSkipped) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEAtomBase* beta = find_atom(mol, 45, "CB");
    ASSERT_NE(beta, nullptr);
    std::array<double, 3> xyz = coords(mol, beta);
    xyz[0] = std::nan("");
    set_coords(mol, beta, xyz);
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), 41.0);
    EXPECT_EQ(metric(result, "n_inverted"), 0.0);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(result.status, Status::PASS);
}

TEST(CaChiralityAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), 41.0);
}

TEST(CaChiralityAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = CaChiralityAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no standard amino-acid residues with N, CA, C, and CB atoms");
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
    EXPECT_EQ(metric(result, "n_inverted"), 0.0);
}

TEST(CaChiralityAssessment, NoMeasurableCandidateIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no standard amino-acid residues with a finite CA chiral volume");
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
    EXPECT_EQ(metric(result, "n_inverted"), 0.0);
}

} // namespace Vallis::StructureHealth::test
