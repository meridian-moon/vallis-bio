#include <gtest/gtest.h>

#include "vallis/bio/StructureHealth/assessments/chain_breaks.h"
#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/detail/measure.h"
#ifdef VALLIS_BIO_CHECK_MISSING_ATOMS
#include "vallis/bio/StructureHealth/assessments/missing_atoms.h"
#endif
#include "test_helpers.h"

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace Vallis::StructureHealth::test {

namespace {

/// Apply a change to every atom whose residue number is at least first_number.
template <typename Change>
void for_residues_from(OEChem::OEMolBase& mol, int first_number, Change change) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() >= first_number) {
            change(atom);
        }
    }
}

void shift_residues_from(OEChem::OEMolBase& mol, int first_number, double dx) {
    for_residues_from(mol, first_number, [&mol, dx](OEChem::OEAtomBase* atom) {
        std::array<double, 3> xyz = coords(mol, atom);
        xyz[0] += dx;
        set_coords(mol, atom, xyz);
    });
}

} // namespace

TEST(ChainBreakAssessment, DefaultsAndName) {
    const ChainBreakAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "chain_breaks");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports consecutive standard amino-acid residues of a chain whose C and N atoms "
              "are not linked.");
    EXPECT_EQ(assessment.GetOptions().finding_severity, Severity::WARNING);
}

TEST(ChainBreakAssessment, RejectsAnInvalidSeverity) {
    ChainBreakOptions options;
    options.finding_severity = static_cast<Severity>(-1);
    EXPECT_THROW(ChainBreakAssessment{options}, std::invalid_argument);
}

TEST(ChainBreakAssessment, CrambinHasNoBreaks) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 2U);
    EXPECT_EQ(result.metrics[0].name, "n_links_checked");
    EXPECT_EQ(result.metrics[1].name, "n_breaks");
    EXPECT_EQ(metric(result, "n_links_checked"), 45.0);
    EXPECT_EQ(metric(result, "n_breaks"), 0.0);
}

TEST(ChainBreakAssessment, MovedResiduesGiveOneBreak) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    shift_residues_from(mol, 21, 10.0);
    const double gap =
        MolHealth::geometry::distance(mol, find_atom(mol, 20, "C"), find_atom(mol, 21, "N"));
    ASSERT_GT(gap, 2.5);
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "chain_break");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[0].residue_number, 20);
    EXPECT_EQ(finding.atoms[0].atom_name, "C");
    EXPECT_EQ(finding.atoms[1].residue_number, 21);
    EXPECT_EQ(finding.atoms[1].atom_name, "N");
    EXPECT_EQ(finding.kind, FindingKind::LINK);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
    EXPECT_NEAR(finding.observed, gap, 1e-5);
    EXPECT_EQ(finding.message, "A GLY 20 C-A THR 21 N " + format_fixed(finding.observed, 3) +
                                   " A apart (chain break)");
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_links_checked"), 45.0);
    EXPECT_EQ(metric(result, "n_breaks"), 1.0);

    ChainBreakOptions options;
    options.finding_severity = Severity::INFO;
    const AssessmentResult listed = ChainBreakAssessment(options).Run(mol);
    ASSERT_EQ(listed.findings.size(), 1U);
    EXPECT_EQ(listed.findings[0].severity, Severity::INFO);
    EXPECT_EQ(listed.status, Status::PASS);
}

TEST(ChainBreakAssessment, ResiduesOfAnotherChainAreNotChecked) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    shift_residues_from(mol, 21, 10.0);
    for_residues_from(mol, 21, [](OEChem::OEAtomBase* atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        residue.SetExtChainID("B");
        OEChem::OEAtomSetResidue(atom, residue);
    });
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_links_checked"), 44.0);
}

// MissingAtomAssessment is compiled only once missing_atoms is in
// VALLIS_BIO_CHECKS; until then this case would not link.
#ifdef VALLIS_BIO_CHECK_MISSING_ATOMS
TEST(ChainBreakAssessment, MissingNitrogenIsNotABreak) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    delete_atom(mol, 21, "N");
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_links_checked"), 44.0);
    // The absent atom is reported once, by missing_atoms.
    const AssessmentResult missing = MissingAtomAssessment().Run(mol);
    ASSERT_EQ(missing.findings.size(), 1U);
    EXPECT_EQ(missing.findings[0].message, "A THR 21 missing N");
}
#endif

TEST(ChainBreakAssessment, NonFiniteCoordinatesAreSkipped) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEAtomBase* nitrogen = find_atom(mol, 21, "N");
    ASSERT_NE(nitrogen, nullptr);
    std::array<double, 3> xyz = coords(mol, nitrogen);
    xyz[0] = std::nan("");
    set_coords(mol, nitrogen, xyz);
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_links_checked"), 44.0);
    EXPECT_EQ(metric(result, "n_breaks"), 0.0);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(result.status, Status::PASS);
}

TEST(ChainBreakAssessment, NumberingGapAloneIsNotABreak) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    for_residues_from(mol, 21, [](OEChem::OEAtomBase* atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        residue.SetResidueNumber(residue.GetResidueNumber() + 100);
        OEChem::OEAtomSetResidue(atom, residue);
    });
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_links_checked"), 45.0);
}

TEST(ChainBreakAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_links_checked"), 43.0);
}

TEST(ChainBreakAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = ChainBreakAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message,
              "no consecutive standard amino-acid residues with C and N atoms to check");
    EXPECT_EQ(metric(result, "n_links_checked"), 0.0);
    EXPECT_EQ(metric(result, "n_breaks"), 0.0);
}

TEST(ChainBreakAssessment, NoMeasurableCandidateIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message,
              "no consecutive standard amino-acid residues with a finite C-N distance");
    EXPECT_EQ(metric(result, "n_links_checked"), 0.0);
    EXPECT_EQ(metric(result, "n_breaks"), 0.0);
}

} // namespace Vallis::StructureHealth::test
