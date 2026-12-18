#include <gtest/gtest.h>

#include "metal/sites.h"
#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/metal_coordination.h"
#include "vallis/chem/MolHealth/detail/common.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double PI = 3.14159265358979323846;

using Vec = std::array<double, 3>;

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, int number, const Vec& xyz) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

Vec unit(const Vec& v) {
    const double length = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    return {v[0] / length, v[1] / length, v[2] / length};
}

Vec scaled(const Vec& v, double length) { return {v[0] * length, v[1] * length, v[2] * length}; }

// The unit vector at polar angle theta from +z and azimuth phi, in degrees.
Vec spherical(double theta, double phi) {
    const double t = theta * PI / 180.0;
    const double p = phi * PI / 180.0;
    return {std::sin(t) * std::cos(p), std::sin(t) * std::sin(p), std::cos(t)};
}

std::vector<Vec> tetrahedron() {
    return {unit({1, 1, 1}), unit({1, -1, -1}), unit({-1, 1, -1}), unit({-1, -1, 1})};
}

std::vector<Vec> trigonal_bipyramid() {
    return {spherical(90, 0), spherical(90, 120), spherical(90, 240), {0, 0, 1}, {0, 0, -1}};
}

std::vector<Vec> octahedron() {
    return {{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
}

std::vector<Vec> pentagonal_bipyramid() {
    std::vector<Vec> directions;
    directions.reserve(7);
    for (int i = 0; i < 5; ++i) {
        directions.push_back(spherical(90, 72.0 * i));
    }
    directions.push_back({0, 0, 1});
    directions.push_back({0, 0, -1});
    return directions;
}

std::vector<Vec> square() { return {{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}}; }

// A zinc ion at the origin, alone in residue ZN 301.
OEChem::OEAtomBase* add_zinc(OEChem::OEMolBase& mol) {
    return add(mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 301, {0, 0, 0});
}

OEChem::OEAtomBase* add_his(OEChem::OEMolBase& mol, int number, const Vec& direction,
                            double distance) {
    return add(mol, OEChem::OEElemNo::N, "NE2", "HIS", number, scaled(direction, distance));
}

OEChem::OEAtomBase* add_water(OEChem::OEMolBase& mol, int number, const Vec& direction,
                              double distance) {
    return add(mol, OEChem::OEElemNo::O, "O", "HOH", number, scaled(direction, distance));
}

OEChem::OEAtomBase* add_cys(OEChem::OEMolBase& mol, int number, const Vec& direction,
                            double distance) {
    return add(mol, OEChem::OEElemNo::S, "SG", "CYS", number, scaled(direction, distance));
}

// Zn catalytic His3 with waters filling the rest of a polyhedron.
void build_his3_with_waters(OEChem::OEMolBase& mol, const std::vector<Vec>& directions) {
    add_zinc(mol);
    for (std::size_t i = 0; i < directions.size(); ++i) {
        const int number = static_cast<int>(i);
        if (i < 3) {
            add_his(mol, 10 + number, directions[i], 2.05);
        } else {
            add_water(mol, 400 + number, directions[i], 2.05);
        }
    }
}

// Zn His3 and a water crowded into a cone of 35 degrees around +z.
void build_squeezed_his3(OEChem::OEMolBase& mol) {
    add_zinc(mol);
    add_his(mol, 10, spherical(35, 0), 2.05);
    add_his(mol, 11, spherical(35, 120), 2.05);
    add_his(mol, 12, spherical(35, 240), 2.05);
    add_water(mol, 400, {0, 0, 1}, 2.05);
}

// Zn Cys4 in a square, at the Zn-S tetrahedral distance mode.
void build_square_planar_cys4(OEChem::OEMolBase& mol) {
    add_zinc(mol);
    const std::vector<Vec> directions = square();
    for (std::size_t i = 0; i < directions.size(); ++i) {
        add_cys(mol, 10 + static_cast<int>(i), directions[i], 2.338);
    }
}

void build_seven_waters(OEChem::OEMolBase& mol) {
    add_zinc(mol);
    const std::vector<Vec> directions = pentagonal_bipyramid();
    for (std::size_t i = 0; i < directions.size(); ++i) {
        add_water(mol, 400 + static_cast<int>(i), directions[i], 2.1);
    }
}

OEChem::OEAtomBase* find_named(const OEChem::OEMolBase& mol, int residue_number,
                               const std::string& name) {
    OEChem::OEAtomBase* atom = find_atom(mol, residue_number, name);
    if (atom == nullptr) {
        throw std::runtime_error("no atom " + name + " in residue " +
                                 std::to_string(residue_number));
    }
    return atom;
}

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

void translate(OEChem::OEMolBase& mol, OEChem::OEAtomBase* atom, const Vec& delta) {
    const Vec xyz = coords(mol, atom);
    set_coords(mol, atom, {xyz[0] + delta[0], xyz[1] + delta[1], xyz[2] + delta[2]});
}

Vec direction_between(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* from,
                      const OEChem::OEAtomBase* to) {
    const Vec a = coords(mol, from);
    const Vec b = coords(mol, to);
    return unit({b[0] - a[0], b[1] - a[1], b[2] - a[2]});
}

// 3KS3 with its zinc moved 0.8 A toward His94 NE2, which leaves that
// ligand 1.2 A from the metal.
void read_moved_3ks3(OEChem::OEMolBase& mol) {
    read_test_molecule(mol, "3KS3.pdb");
    OEChem::OEAtomBase* zn = find_named(mol, 262, "ZN");
    const OEChem::OEAtomBase* ne2 = find_named(mol, 94, "NE2");
    translate(mol, zn, scaled(direction_between(mol, zn, ne2), 0.8));
}

AssessmentResult run(const OEChem::OEMolBase& mol, const MetalCoordinationOptions& options = {}) {
    return MetalCoordinationAssessment(options).Run(mol);
}

std::vector<Finding> with_code(const AssessmentResult& result, const std::string& code) {
    std::vector<Finding> found;
    std::copy_if(result.findings.begin(), result.findings.end(), std::back_inserter(found),
                 [&code](const Finding& finding) { return finding.code == code; });
    return found;
}

std::size_t count_code(const AssessmentResult& result, const std::string& code) {
    return with_code(result, code).size();
}

bool has_detail(const Finding& finding, const std::string& name) {
    return std::any_of(finding.details.begin(), finding.details.end(),
                       [&name](const Metric& m) { return m.name == name; });
}

double detail(const Finding& finding, const std::string& name) {
    for (const Metric& m : finding.details) {
        if (m.name == name) {
            return m.value;
        }
    }
    throw std::runtime_error("no detail named " + name);
}

bool ends_with(const std::string& text, const std::string& suffix) {
    return text.size() >= suffix.size() &&
           text.compare(text.size() - suffix.size(), suffix.size(), suffix) == 0;
}

bool starts_with(const std::string& text, const std::string& prefix) {
    return text.rfind(prefix, 0) == 0;
}

// Whether atom is listed in the finding with the given role.
bool lists_as(const Finding& finding, const OEChem::OEAtomBase* atom, AtomRole role) {
    return std::any_of(finding.atoms.begin(), finding.atoms.end(), [&](const AtomRef& ref) {
        return ref.atom_idx == atom->GetIdx() && ref.role == role;
    });
}

// The non-metal SUBJECT atoms of a finding: the ligand at fault, if any.
std::vector<const OEChem::OEAtomBase*> subject_ligands(const OEChem::OEMolBase& mol,
                                                       const Finding& finding) {
    std::vector<const OEChem::OEAtomBase*> atoms;
    for (std::size_t i = 1; i < finding.atoms.size(); ++i) {
        if (finding.atoms[i].role == AtomRole::SUBJECT) {
            atoms.push_back(mol.GetAtom(OEChem::OEHasAtomIdx(finding.atoms[i].atom_idx)));
        }
    }
    return atoms;
}

// Distance findings whose ligand at fault is the given atom.
std::vector<Finding> distance_findings_on(const OEChem::OEMolBase& mol,
                                          const AssessmentResult& result,
                                          const OEChem::OEAtomBase* ligand) {
    std::vector<Finding> found;
    for (const Finding& finding : with_code(result, "metal_ligand_distance")) {
        const auto subjects = subject_ligands(mol, finding);
        if (std::find(subjects.begin(), subjects.end(), ligand) != subjects.end()) {
            found.push_back(finding);
        }
    }
    return found;
}

} // namespace

TEST(MetalCoordinationAssessment, DefaultsAndName) {
    const MetalCoordinationAssessment assessment;
    const MetalCoordinationOptions& options = assessment.GetOptions();
    EXPECT_EQ(assessment.GetName(), "metal_coordination");
    EXPECT_EQ(assessment.GetDescription(),
              "Names metal-site coordination motifs and reports coordination numbers, polyhedra, "
              "and metal-ligand distances that depart from MetalCoord's reference data.");
    EXPECT_DOUBLE_EQ(options.ligand_distance_threshold, 0.5);
    EXPECT_DOUBLE_EQ(options.max_procrustes_distance, 0.3);
    EXPECT_DOUBLE_EQ(options.max_distance_z, 4.0);
    EXPECT_DOUBLE_EQ(options.min_distance_std_dev, 0.05);
    EXPECT_EQ(options.coordination_number_severity, Severity::WARNING);
    EXPECT_EQ(options.geometry_irregular_severity, Severity::WARNING);
    EXPECT_EQ(options.geometry_unexpected_severity, Severity::INFO);
    EXPECT_EQ(options.distance_severity, Severity::WARNING);
}

TEST(MetalCoordinationAssessment, RejectsInvalidOptions) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const auto rejects = [](const MetalCoordinationOptions& options) {
        EXPECT_THROW(MetalCoordinationAssessment{options}, std::invalid_argument);
    };
    for (const double value : {nan, inf, -inf, 0.0, -0.1, 1.01}) {
        MetalCoordinationOptions options;
        options.ligand_distance_threshold = value;
        rejects(options);
    }
    for (double MetalCoordinationOptions::* field :
         {&MetalCoordinationOptions::max_procrustes_distance,
          &MetalCoordinationOptions::max_distance_z,
          &MetalCoordinationOptions::min_distance_std_dev}) {
        for (const double value : {nan, inf, 0.0, -1.0}) {
            MetalCoordinationOptions options;
            options.*field = value;
            rejects(options);
        }
    }
    for (Severity MetalCoordinationOptions::* field :
         {&MetalCoordinationOptions::coordination_number_severity,
          &MetalCoordinationOptions::geometry_irregular_severity,
          &MetalCoordinationOptions::geometry_unexpected_severity,
          &MetalCoordinationOptions::distance_severity}) {
        MetalCoordinationOptions options;
        options.*field = static_cast<Severity>(7);
        rejects(options);
    }
}

TEST(MetalCoordinationAssessment, AcceptsBoundaryOptions) {
    MetalCoordinationOptions options;
    options.ligand_distance_threshold = 1.0;
    options.coordination_number_severity = Severity::ERROR;
    options.geometry_irregular_severity = Severity::INFO;
    options.geometry_unexpected_severity = Severity::ERROR;
    options.distance_severity = Severity::INFO;
    EXPECT_NO_THROW(MetalCoordinationAssessment{options});
}

TEST(MetalCoordinationAssessment, NotApplicableWithoutMetals) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = run(mol);
    EXPECT_EQ(result.assessment, "metal_coordination");
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no metal sites of Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu or Zn");
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_metals"), 0.0);
    EXPECT_EQ(metric(result, "n_sites"), 0.0);
}

TEST(MetalCoordinationAssessment, SmallMoleculeZincComplexIsNotApplicable) {
    OEChem::OEGraphMol mol;
    make_residue(mol, "Cl[Zn](Cl)(Cl)Cl", "ZCL");
    mol.SetDimension(3);
    const AssessmentResult result = run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no metal sites of Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu or Zn");
    EXPECT_EQ(metric(result, "n_metals"), 0.0);
    EXPECT_EQ(metric(result, "n_skipped_cofactor"), 1.0);
}

TEST(MetalCoordinationAssessment, SiteSummary) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "3KS3.pdb");
    const AssessmentResult result = run(mol);
    const std::vector<Finding> sites = with_code(result, "metal_site");
    ASSERT_EQ(sites.size(), 1U);
    EXPECT_EQ(static_cast<double>(sites.size()), metric(result, "n_sites"));
    const Finding& site = sites[0];
    EXPECT_EQ(site.severity, Severity::INFO);
    EXPECT_EQ(site.kind, FindingKind::GROUP);
    EXPECT_TRUE(starts_with(site.message,
                            "A ZN 262 ZN: Zn catalytic His3, CN 5, trigonal-bipyramid "
                            "(Procrustes "))
        << site.message;
    EXPECT_EQ(detail(site, "coordination_number"), 5.0);
    EXPECT_EQ(detail(site, "n_waters"), 2.0);
    // MetalCoord reports 0.169 for this site.
    EXPECT_NEAR(detail(site, "procrustes_distance"), 0.169, 0.001);
    EXPECT_TRUE(ends_with(
        site.message, "(Procrustes " + format_fixed(detail(site, "procrustes_distance"), 3) + ")"))
        << site.message;
    ASSERT_FALSE(site.atoms.empty());
    EXPECT_EQ(site.atoms[0].atom_name, "ZN");
    EXPECT_EQ(site.atoms[0].role, AtomRole::SUBJECT);
    for (std::size_t i = 1; i < site.atoms.size(); ++i) {
        EXPECT_EQ(site.atoms[i].role, AtomRole::CONTEXT) << site.atoms[i].atom_name;
    }
    EXPECT_TRUE(lists_as(site, find_named(mol, 119, "ND1"), AtomRole::CONTEXT));
    EXPECT_TRUE(lists_as(site, find_named(mol, 94, "NE2"), AtomRole::CONTEXT));
    EXPECT_TRUE(lists_as(site, find_named(mol, 96, "NE2"), AtomRole::CONTEXT));
    EXPECT_TRUE(lists_as(site, find_named(mol, 402, "O"), AtomRole::CONTEXT));
    EXPECT_TRUE(lists_as(site, find_named(mol, 707, "O"), AtomRole::CONTEXT));
    EXPECT_EQ(metric(result, "n_motif_matched"), 1.0);
}

TEST(MetalCoordinationAssessment, CarbonLigandsAreNotCounted) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1CLL.pdb");
    const AssessmentResult result = run(mol);

    std::map<unsigned int, Finding> site_of_metal;
    for (const Finding& finding : with_code(result, "metal_site")) {
        site_of_metal[finding.atoms.at(0).atom_idx] = finding;
        EXPECT_NE(finding.message.find(": EF-hand Ca, CN 7, "), std::string::npos)
            << finding.message;
        EXPECT_EQ(detail(finding, "coordination_number"), 7.0) << finding.message;
    }
    EXPECT_EQ(site_of_metal.size(), 4U);
    EXPECT_EQ(count_code(result, "metal_overcoordinated"), 0U);

    // Asp131 OD2 is 3.60 A from CA 152, inside the finder's cutoff, while
    // OD1 binds at 2.45 A: the far oxygen is not counted or distance-checked,
    // but stays listed as context.
    const OEChem::OEAtomBase* ca152 = find_named(mol, 152, "CA");
    const OEChem::OEAtomBase* od2 = find_named(mol, 131, "OD2");
    ASSERT_EQ(site_of_metal.count(ca152->GetIdx()), 1U);
    EXPECT_TRUE(lists_as(site_of_metal[ca152->GetIdx()], od2, AtomRole::CONTEXT));
    EXPECT_TRUE(distance_findings_on(mol, result, od2).empty());

    // Every carbon the finder keeps is a Glu CD, listed as context.
    std::size_t n_carbons = 0;
    for (const metal::MetalSite& site : metal::find_sites(mol, 0.5).sites) {
        for (const metal::Ligand& ligand : site.ligands) {
            if (ligand.atom->GetAtomicNum() != OEChem::OEElemNo::C) {
                continue;
            }
            ++n_carbons;
            EXPECT_EQ(trimmed(ligand.atom->GetName()), "CD");
            EXPECT_EQ(trimmed(OEChem::OEAtomGetResidue(ligand.atom).GetName()), "GLU");
            ASSERT_EQ(site_of_metal.count(site.metal->GetIdx()), 1U);
            EXPECT_TRUE(
                lists_as(site_of_metal[site.metal->GetIdx()], ligand.atom, AtomRole::CONTEXT));
        }
    }
    EXPECT_GT(n_carbons, 0U);

    for (const Finding& finding : with_code(result, "metal_ligand_distance")) {
        for (const OEChem::OEAtomBase* atom : subject_ligands(mol, finding)) {
            EXPECT_NE(atom->GetAtomicNum(), OEChem::OEElemNo::C) << finding.message;
        }
    }
}

TEST(MetalCoordinationAssessment, BlueCopperAxialMetIsNotDistanceChecked) {
    // Plastocyanin's Cu-SD(Met92) is 2.82 A, far from the Cu-S modes, but the
    // long axial bond is real and typical of type 1 copper.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1PLC.pdb");
    const OEChem::OEAtomBase* sd = find_named(mol, 92, "SD");
    const AssessmentResult result = run(mol);
    const std::vector<Finding> sites = with_code(result, "metal_site");
    ASSERT_EQ(sites.size(), 1U);
    EXPECT_TRUE(starts_with(sites[0].message, "A CU 100 CU: type 1 (blue) Cu, CN 4, "))
        << sites[0].message;
    EXPECT_TRUE(lists_as(sites[0], sd, AtomRole::CONTEXT));
    EXPECT_TRUE(distance_findings_on(mol, result, sd).empty());

    // The Cys S of the same site is still judged.
    OEChem::OEAtomBase* cu = find_named(mol, 100, "CU");
    OEChem::OEAtomBase* sg = find_named(mol, 84, "SG");
    translate(mol, sg, scaled(direction_between(mol, cu, sg), 0.9));
    const AssessmentResult moved = run(mol);
    EXPECT_TRUE(starts_with(with_code(moved, "metal_site").at(0).message,
                            "A CU 100 CU: type 1 (blue) Cu, CN 4, "))
        << with_code(moved, "metal_site").at(0).message;
    EXPECT_EQ(distance_findings_on(mol, moved, sg).size(), 1U);
    EXPECT_TRUE(distance_findings_on(mol, moved, sd).empty());
}

TEST(MetalCoordinationAssessment, NarrowModesUseTheStdDevFloor) {
    // Cu square-planar S has a mode at 2.180623 A with std_dev 0.007018.
    OEChem::OEGraphMol mol;
    add(mol, OEChem::OEElemNo::Cu, "CU", "CU", 301, {0, 0, 0});
    const OEChem::OEAtomBase* sg = add_cys(mol, 10, {1, 0, 0}, 2.180623 - 0.1);
    add_water(mol, 400, {0, 1, 0}, 1.938789);
    add_water(mol, 401, {-1, 0, 0}, 1.938789);
    add_water(mol, 402, {0, -1, 0}, 1.938789);

    const AssessmentResult floored = run(mol);
    const std::vector<Finding> sites = with_code(floored, "metal_site");
    ASSERT_EQ(sites.size(), 1U);
    EXPECT_NE(sites[0].message.find(", square-planar (Procrustes "), std::string::npos)
        << sites[0].message;
    EXPECT_TRUE(distance_findings_on(mol, floored, sg).empty());

    MetalCoordinationOptions options;
    options.min_distance_std_dev = 0.001;
    const AssessmentResult narrow = run(mol, options);
    const std::vector<Finding> findings = distance_findings_on(mol, narrow, sg);
    ASSERT_EQ(findings.size(), 1U);
    EXPECT_NEAR(findings[0].observed, 2.080623, 1e-5);
    EXPECT_NEAR(findings[0].expected, 2.180623, 1e-9);
    EXPECT_NEAR(findings[0].deviation, 0.1 / 0.007018, 0.01);
}

TEST(MetalCoordinationAssessment, SummaryWithoutFit) {
    OEChem::OEGraphMol mol;
    add(mol, OEChem::OEElemNo::Na, "NA", "NA", 1, {0, 0, 0});
    add_water(mol, 400, {1, 0, 0}, 2.4);
    const AssessmentResult result = run(mol);
    const std::vector<Finding> sites = with_code(result, "metal_site");
    ASSERT_EQ(sites.size(), 1U);
    EXPECT_EQ(sites[0].message, "A NA 1 NA: no recognized motif, CN 1, no polyhedron fitted");
    EXPECT_FALSE(has_detail(sites[0], "procrustes_distance"));
    EXPECT_EQ(detail(sites[0], "coordination_number"), 1.0);
    EXPECT_EQ(detail(sites[0], "n_waters"), 1.0);

    const std::vector<Finding> under = with_code(result, "metal_undercoordinated");
    ASSERT_EQ(under.size(), 1U);
    EXPECT_EQ(under[0].message, "A NA 1 NA: CN 1 is below the expected 4-8 for Na (generic)");
    EXPECT_EQ(under[0].severity, Severity::WARNING);
    EXPECT_EQ(under[0].kind, FindingKind::GROUP);
    EXPECT_EQ(roles_of(under[0]), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::CONTEXT}));
    EXPECT_EQ(count_code(result, "metal_geometry_irregular"), 0U);
    EXPECT_EQ(count_code(result, "metal_geometry_unexpected"), 0U);
    EXPECT_EQ(metric(result, "n_motif_matched"), 0.0);
    EXPECT_EQ(metric(result, "n_undercoordinated"), 1.0);
    EXPECT_EQ(result.status, Status::WARN);
}

TEST(MetalCoordinationAssessment, NoLigands) {
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const AssessmentResult result = run(mol);
    const std::vector<Finding> under = with_code(result, "metal_undercoordinated");
    ASSERT_EQ(under.size(), 1U);
    EXPECT_EQ(under[0].message, "A ZN 301 ZN: no ligands found");
    EXPECT_TRUE(ends_with(under[0].message, "no ligands found"));
    EXPECT_EQ(roles_of(under[0]), (std::vector<AtomRole>{AtomRole::SUBJECT}));
    EXPECT_EQ(with_code(result, "metal_site").at(0).message,
              "A ZN 301 ZN: no recognized motif, CN 0, no polyhedron fitted");
    EXPECT_EQ(result.status, Status::WARN);
}

TEST(MetalCoordinationAssessment, LabelNamesTheConformerView) {
    // Two copies of one water, A and B, at the same place split the zinc
    // into two otherwise identical sites; only the label tells them apart.
    OEChem::OEGraphMol mol;
    const std::vector<Vec> directions = tetrahedron();
    build_his3_with_waters(mol, {directions[0], directions[1], directions[2]});
    for (const char code : {'A', 'B'}) {
        set_altloc(add_water(mol, 403, directions[3], 2.05), code);
    }
    const std::vector<Finding> sites = with_code(run(mol), "metal_site");
    ASSERT_EQ(sites.size(), 2U);
    const std::string label_a = "A ZN 301 ZN (altloc A): ";
    const std::string label_b = "A ZN 301 ZN (altloc B): ";
    ASSERT_TRUE(starts_with(sites[0].message, label_a)) << sites[0].message;
    ASSERT_TRUE(starts_with(sites[1].message, label_b)) << sites[1].message;
    EXPECT_EQ(sites[0].message.substr(label_a.size()), sites[1].message.substr(label_b.size()));
}

TEST(MetalCoordinationAssessment, Overcoordinated) {
    OEChem::OEGraphMol mol;
    build_seven_waters(mol);
    const AssessmentResult result = run(mol);
    const std::vector<Finding> over = with_code(result, "metal_overcoordinated");
    ASSERT_EQ(over.size(), 1U);
    EXPECT_EQ(over[0].message, "A ZN 301 ZN: CN 7 is above the expected 4-6 for Zn (generic)");
    EXPECT_EQ(over[0].atoms.size(), 8U);
    EXPECT_EQ(count_code(result, "metal_undercoordinated"), 0U);
    EXPECT_EQ(metric(result, "n_overcoordinated"), 1.0);
}

TEST(MetalCoordinationAssessment, IrregularGeometry) {
    OEChem::OEGraphMol mol;
    build_squeezed_his3(mol);
    const AssessmentResult result = run(mol);
    const std::vector<Finding> irregular = with_code(result, "metal_geometry_irregular");
    ASSERT_EQ(irregular.size(), 1U);
    EXPECT_TRUE(starts_with(irregular[0].message,
                            "A ZN 301 ZN: no polyhedron for CN 4 fits within Procrustes 0.30 "
                            "(best "))
        << irregular[0].message;
    const Finding site = with_code(result, "metal_site").at(0);
    EXPECT_TRUE(ends_with(irregular[0].message,
                          ", " + format_fixed(detail(site, "procrustes_distance"), 3) + ")"))
        << irregular[0].message;
    EXPECT_GT(detail(site, "procrustes_distance"), 0.3);
    EXPECT_EQ(irregular[0].severity, Severity::WARNING);
    EXPECT_EQ(count_code(result, "metal_geometry_unexpected"), 0U);
    EXPECT_EQ(metric(result, "n_geometry_irregular"), 1.0);
}

TEST(MetalCoordinationAssessment, UnexpectedGeometry) {
    OEChem::OEGraphMol mol;
    build_square_planar_cys4(mol);
    const AssessmentResult result = run(mol);
    const std::vector<Finding> unexpected = with_code(result, "metal_geometry_unexpected");
    ASSERT_EQ(unexpected.size(), 1U);
    EXPECT_EQ(unexpected[0].message,
              "A ZN 301 ZN: square-planar is not expected for Zn "
              "structural Cys4");
    EXPECT_EQ(unexpected[0].severity, Severity::INFO);
    EXPECT_EQ(unexpected[0].kind, FindingKind::GROUP);
    EXPECT_EQ(count_code(result, "metal_geometry_irregular"), 0U);
    EXPECT_EQ(metric(result, "n_geometry_unexpected"), 1.0);
    EXPECT_EQ(result.status, Status::PASS);
}

TEST(MetalCoordinationAssessment, DistanceOutlier) {
    OEChem::OEGraphMol mol;
    read_moved_3ks3(mol);
    const OEChem::OEAtomBase* ne2 = find_named(mol, 94, "NE2");
    const AssessmentResult result = run(mol);
    const std::vector<Finding> findings = distance_findings_on(mol, result, ne2);
    ASSERT_EQ(findings.size(), 1U);
    const Finding& finding = findings[0];
    EXPECT_EQ(finding.severity, Severity::WARNING);
    EXPECT_EQ(finding.kind, FindingKind::GROUP);
    EXPECT_EQ(finding.atoms.at(0).atom_name, "ZN");
    EXPECT_EQ(finding.atoms[0].role, AtomRole::SUBJECT);
    EXPECT_TRUE(lists_as(finding, ne2, AtomRole::SUBJECT));
    EXPECT_EQ(subject_ligands(mol, finding).size(), 1U);
    EXPECT_NEAR(finding.observed, 1.227, 0.005);
    EXPECT_GT(finding.deviation, 4.0);
    EXPECT_EQ(finding.message, "A ZN 262 ZN-A HIS 94 NE2 distance " +
                                   format_fixed(finding.observed, 2) + " A is " +
                                   format_fixed(finding.deviation, 1) + " sigma from " +
                                   format_fixed(finding.expected, 2) + " A");
    EXPECT_EQ(metric(result, "n_distance_outliers"),
              static_cast<double>(count_code(result, "metal_ligand_distance")));
}

TEST(MetalCoordinationAssessment, CofactorSitesSkipCnAndGeometry) {
    {
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "1A6M.pdb");
        delete_atom(mol, 157, "O1");
        const AssessmentResult result = run(mol);
        ASSERT_EQ(count_code(result, "metal_site"), 1U);
        for (const char* code : {"metal_undercoordinated", "metal_overcoordinated",
                                 "metal_geometry_irregular", "metal_geometry_unexpected"}) {
            EXPECT_EQ(count_code(result, code), 0U) << code;
        }
        for (const Finding& finding : with_code(result, "metal_ligand_distance")) {
            for (const OEChem::OEAtomBase* atom : subject_ligands(mol, finding)) {
                const std::string name = trimmed(atom->GetName());
                EXPECT_TRUE(name != "NA" && name != "NB" && name != "NC" && name != "ND")
                    << finding.message;
            }
        }
    }
    {
        // 0.8 A is about as far as the His can move and stay a ligand: the
        // finder's cutoff is 1.5 x (1.32 + 0.71) = 3.045 A from the Fe, and
        // Fe-NE2 is 2.06 A in 1A6M.
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "1A6M.pdb");
        const OEChem::OEAtomBase* fe = find_named(mol, 154, "FE");
        OEChem::OEAtomBase* ne2 = find_named(mol, 93, "NE2");
        const Vec away = scaled(direction_between(mol, fe, ne2), 0.8);
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
            if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() == 93) {
                translate(mol, atom, away);
            }
        }
        const AssessmentResult result = run(mol);
        EXPECT_EQ(distance_findings_on(mol, result, ne2).size(), 1U);
        for (const char* code : {"metal_undercoordinated", "metal_overcoordinated",
                                 "metal_geometry_irregular", "metal_geometry_unexpected"}) {
            EXPECT_EQ(count_code(result, code), 0U) << code;
        }
    }
}

TEST(MetalCoordinationAssessment, ProcrustesLimitIsExclusive) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "3KS3.pdb");
    const double d = detail(with_code(run(mol), "metal_site").at(0), "procrustes_distance");

    MetalCoordinationOptions options;
    options.max_procrustes_distance = d;
    EXPECT_EQ(count_code(run(mol, options), "metal_geometry_irregular"), 0U);
    options.max_procrustes_distance = d - 1e-6;
    const AssessmentResult beyond = run(mol, options);
    ASSERT_EQ(count_code(beyond, "metal_geometry_irregular"), 1U);
    EXPECT_EQ(with_code(beyond, "metal_geometry_irregular")[0].message,
              "A ZN 262 ZN: no polyhedron for CN 5 fits within Procrustes " +
                  format_fixed(d - 1e-6, 2) + " (best trigonal-bipyramid, " + format_fixed(d, 3) +
                  ")");
}

TEST(MetalCoordinationAssessment, DistanceZLimitIsExclusive) {
    OEChem::OEGraphMol mol;
    read_moved_3ks3(mol);
    const OEChem::OEAtomBase* ne2 = find_named(mol, 94, "NE2");
    const std::vector<Finding> outliers = distance_findings_on(mol, run(mol), ne2);
    ASSERT_EQ(outliers.size(), 1U);
    const double z = outliers[0].deviation;

    MetalCoordinationOptions options;
    options.max_distance_z = z;
    EXPECT_TRUE(distance_findings_on(mol, run(mol, options), ne2).empty());
    options.max_distance_z = z - 1e-6;
    EXPECT_EQ(distance_findings_on(mol, run(mol, options), ne2).size(), 1U);
}

TEST(MetalCoordinationAssessment, CoordinationRangeEndsAreInside) {
    {
        OEChem::OEGraphMol mol;
        build_his3_with_waters(mol, tetrahedron());
        const AssessmentResult result = run(mol);
        EXPECT_NE(with_code(result, "metal_site").at(0).message.find("Zn catalytic His3, CN 4,"),
                  std::string::npos);
        EXPECT_EQ(count_code(result, "metal_undercoordinated"), 0U);
        EXPECT_EQ(count_code(result, "metal_overcoordinated"), 0U);
    }
    {
        OEChem::OEGraphMol mol;
        build_his3_with_waters(mol, trigonal_bipyramid());
        const AssessmentResult result = run(mol);
        EXPECT_NE(with_code(result, "metal_site").at(0).message.find("Zn catalytic His3, CN 5,"),
                  std::string::npos);
        EXPECT_EQ(count_code(result, "metal_undercoordinated"), 0U);
        EXPECT_EQ(count_code(result, "metal_overcoordinated"), 0U);
    }
    {
        OEChem::OEGraphMol mol;
        build_his3_with_waters(mol, octahedron());
        const AssessmentResult result = run(mol);
        const std::vector<Finding> over = with_code(result, "metal_overcoordinated");
        ASSERT_EQ(over.size(), 1U);
        EXPECT_EQ(over[0].message,
                  "A ZN 301 ZN: CN 6 is above the expected 4-5 for Zn catalytic His3");
        EXPECT_EQ(count_code(result, "metal_undercoordinated"), 0U);
    }
}

TEST(MetalCoordinationAssessment, ConfiguredSeveritiesApply) {
    MetalCoordinationOptions options;
    options.coordination_number_severity = Severity::ERROR;
    options.geometry_irregular_severity = Severity::INFO;
    options.geometry_unexpected_severity = Severity::WARNING;
    options.distance_severity = Severity::INFO;
    const auto severities = [](const AssessmentResult& result, const std::string& code) {
        std::vector<Severity> found;
        for (const Finding& finding : with_code(result, code)) {
            found.push_back(finding.severity);
        }
        return found;
    };
    {
        OEChem::OEGraphMol mol;
        add_zinc(mol);
        const AssessmentResult result = run(mol, options);
        EXPECT_EQ(severities(result, "metal_undercoordinated"),
                  (std::vector<Severity>{Severity::ERROR}));
        EXPECT_EQ(severities(result, "metal_site"), (std::vector<Severity>{Severity::INFO}));
        EXPECT_EQ(result.status, Status::FAIL);
    }
    {
        OEChem::OEGraphMol mol;
        build_seven_waters(mol);
        EXPECT_EQ(severities(run(mol, options), "metal_overcoordinated"),
                  (std::vector<Severity>{Severity::ERROR}));
    }
    {
        OEChem::OEGraphMol mol;
        build_squeezed_his3(mol);
        const AssessmentResult result = run(mol, options);
        EXPECT_EQ(severities(result, "metal_geometry_irregular"),
                  (std::vector<Severity>{Severity::INFO}));
    }
    {
        OEChem::OEGraphMol mol;
        build_square_planar_cys4(mol);
        const AssessmentResult result = run(mol, options);
        EXPECT_EQ(severities(result, "metal_geometry_unexpected"),
                  (std::vector<Severity>{Severity::WARNING}));
        EXPECT_EQ(result.status, Status::WARN);
    }
    {
        OEChem::OEGraphMol mol;
        read_moved_3ks3(mol);
        const AssessmentResult result = run(mol, options);
        const std::vector<Severity> found = severities(result, "metal_ligand_distance");
        ASSERT_FALSE(found.empty());
        for (const Severity severity : found) {
            EXPECT_EQ(severity, Severity::INFO);
        }
    }
}

TEST(MetalCoordinationAssessment, MetricsOnFixtures) {
    struct Expected {
        const char* file;
        std::vector<double> metrics; ///< In the assessment's metric order.
    };
    const std::vector<std::string> names{
        "n_metals",           "n_sites",           "n_skipped_cofactor",   "n_motif_matched",
        "n_undercoordinated", "n_overcoordinated", "n_geometry_irregular", "n_geometry_unexpected",
        "n_distance_outliers"};
    // Counts set after hand-checking every WARNING finding on each fixture.
    // The two distance outliers:
    // - 3KS3: Zn-O of HOH 707 is 2.57 A (LINK record), a water at occupancy 0.29.
    // - 5P21: Mg-O of HOH 172 is 2.30 A (LINK record), the longest of a
    //   slightly expanded Mg site.
    // 1CLL's Asp131 OD2 (3.60 A from CA 152) is a far second carboxylate
    // oxygen and 1PLC's Met92 SD is a type 1 Cu axial Met, so neither is judged.
    const std::vector<Expected> cases{
        {"3KS3.pdb", {1, 1, 0, 1, 0, 0, 0, 0, 1}}, {"1AAY.pdb", {3, 3, 0, 3, 0, 0, 0, 0, 0}},
        {"1IRO.pdb", {1, 1, 0, 1, 0, 0, 0, 0, 0}}, {"1CLL.pdb", {4, 4, 0, 4, 0, 0, 0, 0, 0}},
        {"1PLC.pdb", {1, 1, 0, 1, 0, 0, 0, 0, 0}}, {"5P21.pdb", {1, 1, 0, 0, 0, 0, 0, 0, 1}},
        {"2FDN.pdb", {8, 8, 0, 8, 0, 0, 0, 0, 0}}, {"1A6M.pdb", {1, 1, 0, 1, 0, 0, 0, 0, 0}},
    };
    for (const Expected& fixture : cases) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const AssessmentResult result = run(mol);
        ASSERT_EQ(result.metrics.size(), names.size());
        for (std::size_t i = 0; i < names.size(); ++i) {
            EXPECT_EQ(result.metrics[i].name, names[i]);
            EXPECT_EQ(result.metrics[i].value, fixture.metrics[i]) << names[i];
        }
        EXPECT_EQ(static_cast<double>(count_code(result, "metal_site")), metric(result, "n_sites"));
        EXPECT_EQ(static_cast<double>(count_code(result, "metal_ligand_distance")),
                  metric(result, "n_distance_outliers"));
    }
}

} // namespace Vallis::StructureHealth::test
