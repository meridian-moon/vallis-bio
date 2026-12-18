#include <gtest/gtest.h>

#include "test_helpers.h"
#include "vallis/bio/StructureHealth/StructureHealth.h"
#include "vallis/chem/MolHealth/MolHealth.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::test {

TEST(ProteinGeometrySuite, HasTheFiveAssessmentsInOrder) {
    const auto suite = make_protein_geometry_suite();
    EXPECT_EQ(suite->GetName(), "protein_geometry");
    EXPECT_FALSE(suite->GetDescription().empty());
    std::vector<std::string> names;
    for (const auto& child : suite->GetChildren()) {
        names.push_back(child->GetName());
    }
    EXPECT_EQ(names, (std::vector<std::string>{"bond_lengths", "bond_angles", "clashes", "valence",
                                               "ramachandran"}));
}

TEST(ProteinGeometrySuite, CrambinHasNoErrors) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_geometry_suite()->Run(mol);
    ASSERT_EQ(result.children.size(), 5U);
    for (const AssessmentResult& child : result.children) {
        EXPECT_NE(child.status, Status::ERROR) << child.assessment << ": " << child.message;
        EXPECT_NE(child.status, Status::FAIL) << child.assessment;
        for (const Finding& finding : child.findings) {
            EXPECT_NE(finding.severity, Severity::ERROR) << finding.message;
        }
    }
}

TEST(ProteinGeometrySuite, EmptyMoleculeIsNotApplicableEverywhere) {
    const OEChem::OEGraphMol mol;
    const AssessmentResult result = make_protein_geometry_suite()->Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    ASSERT_EQ(result.children.size(), 5U);
    for (const AssessmentResult& child : result.children) {
        EXPECT_EQ(child.status, Status::NOT_APPLICABLE) << child.assessment;
    }
}

namespace {

/// Return crambin PDB text without the named atoms of one residue.
std::string crambin_text_without(int residue_number, const std::vector<std::string>& names) {
    std::ifstream file(std::string(VALLIS_STRUCTUREHEALTH_TEST_DATA_DIR) + "/1crn.pdb");
    std::string text;
    std::string line;
    while (std::getline(file, line)) {
        const bool is_atom = line.compare(0, 6, "ATOM  ") == 0 && line.size() >= 26;
        if (is_atom && std::stoi(line.substr(22, 4)) == residue_number) {
            const std::string name = trimmed(line.substr(12, 4));
            if (std::find(names.begin(), names.end(), name) != names.end()) {
                continue;
            }
        }
        text.append(line).append("\n");
    }
    return text;
}

const AssessmentResult& child_named(const AssessmentResult& result, const std::string& name) {
    for (const AssessmentResult& child : result.children) {
        if (child.assessment == name) {
            return child;
        }
    }
    throw std::runtime_error("no child named " + name);
}

} // namespace

TEST(ProteinHealthSuite, NestsGeometryThenTheNineHealthChecks) {
    const auto suite = make_protein_health_suite();
    EXPECT_EQ(suite->GetName(), "protein_health");
    EXPECT_EQ(suite->GetDescription(),
              "Protein structure health: protein_geometry plus completeness, atom integrity, "
              "backbone checks, buried polar atoms without hydrogen bonds, and metal "
              "coordination.");
    std::vector<std::string> names;
    for (const auto& child : suite->GetChildren()) {
        names.push_back(child->GetName());
    }
    EXPECT_EQ(names,
              (std::vector<std::string>{"protein_geometry", "missing_atoms", "atom_integrity",
                                        "chain_breaks", "peptide_omega", "ca_chirality",
                                        "cbeta_deviation", "buried_unsatisfied_hbonds",
                                        "metal_coordination", "metal_ligand_residues"}));
}

TEST(ProteinHealthSuite, CompletenessSeverityReachesBothChecks) {
    for (const Severity severity : {Severity::WARNING, Severity::INFO}) {
        const auto suite = severity == Severity::WARNING ? make_protein_health_suite()
                                                         : make_protein_health_suite(severity);
        const auto missing =
            std::dynamic_pointer_cast<MissingAtomAssessment>(suite->GetChildren().at(1));
        const auto breaks =
            std::dynamic_pointer_cast<ChainBreakAssessment>(suite->GetChildren().at(3));
        ASSERT_TRUE(missing && breaks);
        EXPECT_EQ(missing->GetOptions().finding_severity, severity);
        EXPECT_EQ(breaks->GetOptions().finding_severity, severity);
    }
}

TEST(ProteinHealthSuite, CrambinHealthChecksPass) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    ASSERT_EQ(result.children.size(), 10U);
    EXPECT_EQ(result.children[0].assessment, "protein_geometry");
    EXPECT_EQ(result.children[0].children.size(), 5U);
    // missing_atoms to cbeta_deviation.
    for (std::size_t i = 1; i <= 6; ++i) {
        EXPECT_EQ(result.children[i].status, Status::PASS) << result.children[i].assessment;
    }
    // Crambin's file has no waters, so five buried backbone atoms are highly
    // unsatisfied (see test_buried_unsatisfied_hbonds.cpp).
    EXPECT_EQ(child_named(result, "buried_unsatisfied_hbonds").status, Status::WARN);
    // Crambin holds no metal.
    EXPECT_EQ(child_named(result, "metal_coordination").status, Status::NOT_APPLICABLE);
    EXPECT_EQ(child_named(result, "metal_ligand_residues").status, Status::NOT_APPLICABLE);
    // protein_geometry is WARN on crambin today (bond-length and bond-angle
    // outliers at |Z| >= 4); the health checks add nothing worse.
    EXPECT_EQ(result.status, result.children[0].status);
    EXPECT_EQ(result.status, make_protein_geometry_suite()->Run(mol).status);
}

TEST(ProteinHealthSuite, TruncatedSideChainReadFromFileKeepsInfoPromise) {
    OEChem::OEGraphMol mol;
    OEChem::oemolistream stream;
    stream.SetFormat(OEChem::OEFormat::PDB);
    ASSERT_TRUE(stream.openstring(crambin_text_without(1, {"OG1", "CG2"})));
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));

    const AssessmentResult screening = make_protein_health_suite()->Run(mol);
    const AssessmentResult& missing = child_named(screening, "missing_atoms");
    EXPECT_EQ(missing.status, Status::WARN);
    ASSERT_EQ(missing.findings.size(), 1U);
    EXPECT_EQ(missing.findings[0].message, "A THR 1 missing CG2, OG1");

    const AssessmentResult validation = make_protein_health_suite(Severity::INFO)->Run(mol);
    ASSERT_EQ(validation.children.size(), 10U);
    // The completeness severity does not reach buried_unsatisfied_hbonds or the two
    // metal checks, the last three children.
    for (std::size_t i = 1; i + 3 < validation.children.size(); ++i) {
        EXPECT_EQ(validation.children[i].status, Status::PASS) << validation.children[i].assessment;
    }
    // PASS alone would also hold if the finding were dropped; it must stay listed, as INFO.
    const AssessmentResult& listed = child_named(validation, "missing_atoms");
    ASSERT_EQ(listed.findings.size(), 1U);
    EXPECT_EQ(listed.findings[0].severity, Severity::INFO);
    EXPECT_EQ(child_named(validation.children[0], "valence").status, Status::PASS);
    EXPECT_EQ(validation.status, validation.children[0].status);
}

TEST(ProteinHealthSuite, EmptyMoleculeIsNotApplicableEverywhere) {
    const OEChem::OEGraphMol mol;
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    ASSERT_EQ(result.children.size(), 10U);
    for (const AssessmentResult& child : result.children) {
        EXPECT_EQ(child.status, Status::NOT_APPLICABLE) << child.assessment;
    }
}

TEST(ProteinHealthSuite, SmallMoleculeZincComplexRunsThroughProteinHealth) {
    // ZnCl4(2-) as an SDF read gives it: atoms and coordinates, no residue data.
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* zinc = mol.NewAtom(OEChem::OEElemNo::Zn);
    zinc->SetFormalCharge(-2);
    mol.SetCoords(zinc, std::vector<float>{0.0F, 0.0F, 0.0F}.data());
    // Alternate cube corners form a tetrahedron; the corner distance a * sqrt(3) is 2.29 A.
    const float a = 2.29F / std::sqrt(3.0F);
    for (const auto& corner :
         std::vector<std::vector<float>>{{a, a, a}, {a, -a, -a}, {-a, a, -a}, {-a, -a, a}}) {
        OEChem::OEAtomBase* chlorine = mol.NewAtom(OEChem::OEElemNo::Cl);
        mol.SetCoords(chlorine, corner.data());
        mol.NewBond(zinc, chlorine, 1);
    }
    mol.SetDimension(3);

    AssessmentResult result;
    ASSERT_NO_THROW(result = make_protein_health_suite()->Run(mol));
    const AssessmentResult& metals = child_named(result, "metal_coordination");
    EXPECT_EQ(metals.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(metric(metals, "n_skipped_cofactor"), 1.0);
    EXPECT_EQ(child_named(result, "metal_ligand_residues").status, Status::NOT_APPLICABLE);
}

TEST(ProteinHealthSuite, NonFiniteCoordinateIsReportedOnceAndBreaksNothing) {
    OEChem::OEGraphMol plain;
    read_crambin(plain);
    const AssessmentResult baseline = make_protein_health_suite()->Run(plain);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_x_nan(mol, find_atom(mol, 21, "CB"));
    const AssessmentResult result = make_protein_health_suite()->Run(mol);

    const AssessmentResult& integrity = child_named(result, "atom_integrity");
    EXPECT_EQ(integrity.status, Status::FAIL);
    ASSERT_EQ(integrity.findings.size(), 1U);
    EXPECT_EQ(integrity.findings[0].code, "nonfinite_coordinates");

    const AssessmentResult& geometry = result.children[0];
    const AssessmentResult& clashes = child_named(geometry, "clashes");
    const AssessmentResult& baseline_clashes = child_named(baseline.children[0], "clashes");
    EXPECT_EQ(clashes.status, baseline_clashes.status);
    EXPECT_EQ(clashes.findings.size(), baseline_clashes.findings.size());
    EXPECT_TRUE(clashes.findings.empty());
    for (const char* name : {"bond_lengths", "bond_angles"}) {
        EXPECT_TRUE(std::isfinite(metric(child_named(geometry, name), "rmsz"))) << name;
    }
    // The suite turns an exception into an ERROR child, so every child, nested ones too,
    // must have finished.
    for (const AssessmentResult& child : result.children) {
        EXPECT_NE(child.status, Status::ERROR) << child.assessment << ": " << child.message;
        for (const AssessmentResult& grandchild : child.children) {
            EXPECT_NE(grandchild.status, Status::ERROR)
                << grandchild.assessment << ": " << grandchild.message;
        }
    }
}

} // namespace Vallis::StructureHealth::test
