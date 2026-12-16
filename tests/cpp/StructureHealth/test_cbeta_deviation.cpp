#include <gtest/gtest.h>

#include "geometry/ideal_cbeta.h"
#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/cbeta_deviation.h"
#include "vallis/chem/MolHealth/detail/common.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

/// One residue row of molprobity.cbetadev output.
struct CbetadevRow {
    double deviation;
    double dihedral;
};

/// Read tests/data/1crn_cbetadev.txt, keyed by residue number.
std::map<int, CbetadevRow> read_cbetadev_fixture() {
    std::ifstream file(std::string(VALLIS_STRUCTUREHEALTH_TEST_DATA_DIR) + "/1crn_cbetadev.txt");
    if (!file) {
        throw std::runtime_error("cannot read 1crn_cbetadev.txt");
    }
    std::map<int, CbetadevRow> rows;
    std::string line;
    while (std::getline(file, line)) {
        if (line.rfind("1crn", 0) != 0) {
            continue; // the header line and the SUMMARY line
        }
        // pdb:alt:res:chainID:resnum:dev:dihedralNABB:Occ:ALT:
        std::vector<std::string> fields;
        std::stringstream stream(line);
        std::string field;
        while (std::getline(stream, field, ':')) {
            fields.push_back(field);
        }
        rows[std::stoi(fields.at(4))] = {std::stod(fields.at(5)), std::stod(fields.at(6))};
    }
    return rows;
}

double angle_difference(double a, double b) {
    const double difference = std::fmod(std::fabs(a - b), 360.0);
    return std::min(difference, 360.0 - difference);
}

/// Build N, CA, C, and CB of one ALA, with CB offset from its ideal position, in double precision.
void make_ala_with_offset(OEChem::OEMol& mol, double offset) {
    const std::array<double, 3> n{1.458, 0.0, 0.0};
    const std::array<double, 3> ca{0.0, 0.0, 0.0};
    const std::array<double, 3> c{-0.551, 1.420, 0.0};
    const std::array<double, 3> ideal = geometry::ideal_cbeta("ALA", n, ca, c);
    add_atom(mol, OEChem::OEElemNo::N, "N", "ALA", 1, n[0], n[1], n[2]);
    add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, ca[0], ca[1], ca[2]);
    add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, c[0], c[1], c[2]);
    add_atom(mol, OEChem::OEElemNo::C, "CB", "ALA", 1, ideal[0], ideal[1], ideal[2] + offset);
}

} // namespace

TEST(CbetaDeviationAssessment, DefaultsAndName) {
    const CbetaDeviationAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "cbeta_deviation");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports CB atoms that deviate from their ideal position given the backbone.");
    EXPECT_DOUBLE_EQ(assessment.GetOptions().warning_deviation, 0.25);
}

TEST(CbetaDeviationAssessment, RejectsInvalidOptions) {
    for (const double value : {std::numeric_limits<double>::quiet_NaN(),
                               std::numeric_limits<double>::infinity(), 0.0, -0.1}) {
        CbetaDeviationOptions options;
        options.warning_deviation = value;
        EXPECT_THROW(CbetaDeviationAssessment{options}, std::invalid_argument) << value;
    }
}

TEST(CbetaDeviationAssessment, CrambinMatchesMolProbity) {
    const std::map<int, CbetadevRow> reference = read_cbetadev_fixture();
    ASSERT_EQ(reference.size(), 42U);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // A threshold just above zero turns every assessed residue into a finding,
    // which exposes each deviation and dihedral.
    CbetaDeviationOptions options;
    options.warning_deviation = 1e-9;
    const AssessmentResult result = CbetaDeviationAssessment(options).Run(mol);
    ASSERT_EQ(result.findings.size(), 42U);
    for (const Finding& finding : result.findings) {
        const int number = finding.atoms.at(1).residue_number;
        const auto row = reference.find(number);
        ASSERT_NE(row, reference.end()) << number;
        EXPECT_NEAR(finding.deviation, row->second.deviation, 0.001) << number;
        ASSERT_EQ(finding.details.size(), 1U);
        EXPECT_EQ(finding.details[0].name, "dihedral");
        EXPECT_LE(angle_difference(finding.details[0].value, row->second.dihedral), 0.02) << number;
    }

    const AssessmentResult defaults = CbetaDeviationAssessment().Run(mol);
    EXPECT_EQ(defaults.status, Status::PASS);
    EXPECT_TRUE(defaults.findings.empty());
    ASSERT_EQ(defaults.metrics.size(), 2U);
    EXPECT_EQ(defaults.metrics[0].name, "n_assessed");
    EXPECT_EQ(defaults.metrics[1].name, "n_outliers");
    EXPECT_EQ(metric(defaults, "n_assessed"), 42.0);
    EXPECT_EQ(metric(defaults, "n_outliers"), 0.0);
}

TEST(CbetaDeviationAssessment, StretchedCbetaIsAnOutlier) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // Moving CB 0.3 A further from CA along the bond puts it at least
    // 0.3 - (1.536 - |CA-CB|) A from the ideal point, which lies 1.536 A or
    // less from CA.
    OEChem::OEAtomBase* cb = find_atom(mol, 45, "CB");
    const auto ca = coords(mol, find_atom(mol, 45, "CA"));
    auto xyz = coords(mol, cb);
    const std::array<double, 3> bond{xyz[0] - ca[0], xyz[1] - ca[1], xyz[2] - ca[2]};
    const double length = std::sqrt(bond[0] * bond[0] + bond[1] * bond[1] + bond[2] * bond[2]);
    for (std::size_t k = 0; k < 3; ++k) {
        xyz[k] += 0.3 * bond[k] / length;
    }
    set_coords(mol, cb, xyz);

    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "cbeta_deviation");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[0].atom_name, "CA");
    EXPECT_EQ(finding.atoms[1].atom_name, "CB");
    EXPECT_EQ(finding.kind, FindingKind::ATOM);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::CONTEXT, AtomRole::SUBJECT}));
    ASSERT_EQ(finding.points.size(), 1U);
    EXPECT_EQ(finding.points[0].name, "ideal_cb");
    const std::array<double, 3> cb_xyz = coords(mol, cb);
    const double dx = finding.points[0].x - cb_xyz[0];
    const double dy = finding.points[0].y - cb_xyz[1];
    const double dz = finding.points[0].z - cb_xyz[2];
    EXPECT_NEAR(std::sqrt(dx * dx + dy * dy + dz * dz), finding.deviation, 1e-9);
    EXPECT_GE(finding.deviation, 0.25);
    EXPECT_EQ(finding.message, "A ALA 45 CB deviates " + format_fixed(finding.deviation, 3) +
                                   " A from its ideal position");
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_outliers"), 1.0);
}

TEST(CbetaDeviationAssessment, UndefinedDihedralIsLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // CB on top of CA lies on the line through CA and the ideal point, where
    // the N-CA-ideal-CB dihedral is undefined; the deviation is still real.
    OEChem::OEAtomBase* cb = find_atom(mol, 45, "CB");
    ASSERT_NE(cb, nullptr);
    set_coords(mol, cb, coords(mol, find_atom(mol, 45, "CA")));
    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_GE(result.findings[0].deviation, 1.4);
    EXPECT_TRUE(result.findings[0].details.empty());
    EXPECT_EQ(result.status, Status::WARN);
}

TEST(CbetaDeviationAssessment, DeviationExactlyAtThresholdIsAnOutlier) {
    OEChem::OEMol at(OEChem::OEMCMolType::DoubleCartesian);
    make_ala_with_offset(at, 0.25);
    const AssessmentResult result = CbetaDeviationAssessment().Run(at);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_NEAR(result.findings[0].deviation, 0.25, 1e-12);

    OEChem::OEMol under(OEChem::OEMCMolType::DoubleCartesian);
    make_ala_with_offset(under, 0.249);
    const AssessmentResult none = CbetaDeviationAssessment().Run(under);
    EXPECT_TRUE(none.findings.empty());
    EXPECT_EQ(metric(none, "n_assessed"), 1.0);
}

TEST(CbetaDeviationAssessment, UndefinedIdealCbetaIsSkipped) {
    // C on the N-CA line leaves the ideal C-beta undefined, as does a NaN coordinate.
    for (const double x : {-1.525, std::nan("")}) {
        OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
        add_atom(mol, OEChem::OEElemNo::N, "N", "ALA", 1, 1.458, 0.0, 0.0);
        add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, 0.0, 0.0, 0.0);
        add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, x, 0.0, 0.0);
        add_atom(mol, OEChem::OEElemNo::C, "CB", "ALA", 1, -0.5, -0.8, 1.2);
        const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
        EXPECT_EQ(result.status, Status::NOT_APPLICABLE) << x;
        EXPECT_EQ(metric(result, "n_assessed"), 0.0) << x;
        EXPECT_TRUE(result.findings.empty()) << x;
    }
}

TEST(CbetaDeviationAssessment, FirstAlternateCbetaIsMeasured) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    add_alternate_cbeta(mol, 45, mirrored_cbeta(mol, 45));
    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_assessed"), 42.0);
}

TEST(CbetaDeviationAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), 41.0);
}

TEST(CbetaDeviationAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = CbetaDeviationAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no standard amino-acid residues with N, CA, C, and CB atoms");
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
    EXPECT_EQ(metric(result, "n_outliers"), 0.0);
}

TEST(CbetaDeviationAssessment, NoMeasurableCandidateIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no standard amino-acid residues with a finite CB deviation");
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
    EXPECT_EQ(metric(result, "n_outliers"), 0.0);
}

} // namespace Vallis::StructureHealth::test
