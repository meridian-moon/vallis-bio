#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/missing_atoms.h"

#include <oebio.h>

#include <stdexcept>

namespace Vallis::StructureHealth::test {

TEST(MissingAtomAssessment, DefaultsAndName) {
    const MissingAtomAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "missing_atoms");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports heavy atoms missing from standard amino-acid residues.");
    EXPECT_EQ(assessment.GetOptions().finding_severity, Severity::WARNING);
}

TEST(MissingAtomAssessment, RejectsAnInvalidSeverity) {
    MissingAtomOptions options;
    options.finding_severity = static_cast<Severity>(7);
    EXPECT_THROW(MissingAtomAssessment{options}, std::invalid_argument);
}

TEST(MissingAtomAssessment, CrambinIsComplete) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 3U);
    EXPECT_EQ(result.metrics[0].name, "n_residues_checked");
    EXPECT_EQ(result.metrics[1].name, "n_residues_incomplete");
    EXPECT_EQ(result.metrics[2].name, "n_atoms_missing");
    EXPECT_EQ(metric(result, "n_residues_checked"), 46.0);
    EXPECT_EQ(metric(result, "n_residues_incomplete"), 0.0);
    EXPECT_EQ(metric(result, "n_atoms_missing"), 0.0);
}

TEST(MissingAtomAssessment, DeletedSideChainGivesOneFinding) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // Residue 44 is TYR; remove its ring beyond CG.
    for (const char* name : {"CD1", "CD2", "CE1", "CE2", "CZ", "OH"}) {
        delete_atom(mol, 44, name);
    }
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "missing_atoms");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    EXPECT_EQ(finding.message, "A TYR 44 missing CD1, CE1, CD2, CE2, CZ, OH");
    ASSERT_EQ(finding.atoms.size(), 1U);
    EXPECT_EQ(finding.atoms[0].residue_number, 44);
    EXPECT_EQ(finding.kind, FindingKind::RESIDUE);
    EXPECT_EQ(finding.atoms[0].role, AtomRole::CONTEXT);
    EXPECT_EQ(finding.missing_atom_names,
              (std::vector<std::string>{"CD1", "CE1", "CD2", "CE2", "CZ", "OH"}));
    EXPECT_TRUE(finding.points.empty());
    EXPECT_EQ(finding.observed, 6.0);
    EXPECT_EQ(finding.expected, 12.0);
    EXPECT_EQ(finding.deviation, 6.0);
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_residues_incomplete"), 1.0);
    EXPECT_EQ(metric(result, "n_atoms_missing"), 6.0);

    MissingAtomOptions options;
    options.finding_severity = Severity::INFO;
    const AssessmentResult listed = MissingAtomAssessment(options).Run(mol);
    ASSERT_EQ(listed.findings.size(), 1U);
    EXPECT_EQ(listed.findings[0].severity, Severity::INFO);
    EXPECT_EQ(listed.status, Status::PASS);
}

TEST(MissingAtomAssessment, MissingNamesFollowTheMessage) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    for (const char* name : {"CZ", "NH1", "NH2"}) {
        delete_atom(mol, 10, name);
    }
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].message, "A ARG 10 missing CZ, NH1, NH2");
    EXPECT_EQ(result.findings[0].missing_atom_names,
              (std::vector<std::string>{"CZ", "NH1", "NH2"}));
}

TEST(MissingAtomAssessment, HydrogensAndUnknownNamesAreIgnored) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    ASSERT_TRUE(OEBio::OEPlaceHydrogens(mol));
    // An extra carbon with a name ALA does not have, in residue 45 itself.
    OEChem::OEAtomBase* extra = mol.NewAtom(OEChem::OEElemNo::C);
    extra->SetName("CX");
    OEChem::OEAtomSetResidue(extra, OEChem::OEAtomGetResidue(find_atom(mol, 45, "CA")));
    set_coords(mol, extra, {30.0, 30.0, 30.0});
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(result.status, Status::PASS);
}

TEST(MissingAtomAssessment, HydrogenNamedLikeAMissingAtomDoesNotCount) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(find_atom(mol, 45, "CA"));
    delete_atom(mol, 45, "CB");
    // Only the atomic number tells this atom from a real CB.
    OEChem::OEAtomBase* impostor = mol.NewAtom(OEChem::OEElemNo::H);
    impostor->SetName(" CB ");
    OEChem::OEAtomSetResidue(impostor, residue);
    set_coords(mol, impostor, {30.0, 30.0, 30.0});
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].message, "A ALA 45 missing CB");
}

TEST(MissingAtomAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_residues_checked"), 45.0);
    EXPECT_TRUE(result.findings.empty());
}

TEST(MissingAtomAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = MissingAtomAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_FALSE(result.message.empty());
    EXPECT_EQ(metric(result, "n_residues_checked"), 0.0);
    EXPECT_EQ(metric(result, "n_residues_incomplete"), 0.0);
    EXPECT_EQ(metric(result, "n_atoms_missing"), 0.0);
}

} // namespace Vallis::StructureHealth::test
