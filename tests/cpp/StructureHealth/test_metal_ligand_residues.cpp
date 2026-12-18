#include <gtest/gtest.h>

#include "metal/linalg.h"
#include "test_helpers.h"
#include "vallis/bio/StructureHealth/assessments/metal_ligand_residues.h"
#include "vallis/chem/MolHealth/detail/common.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Vallis::StructureHealth::test {

namespace {

constexpr double PI = 3.14159265358979323846;

using Vec = std::array<double, 3>;

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, int number, const Vec& xyz) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

Vec plus(const Vec& a, const Vec& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }

Vec minus(const Vec& a, const Vec& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

Vec scaled(const Vec& v, double length) { return {v[0] * length, v[1] * length, v[2] * length}; }

double dot(const Vec& a, const Vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec cross(const Vec& a, const Vec& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

Vec unit(const Vec& v) { return scaled(v, 1.0 / std::sqrt(dot(v, v))); }

double radians(double degrees) { return degrees * PI / 180.0; }

// p rotated by angle degrees about the axis through origin along unit axis
// (Rodrigues' formula, right-handed).
Vec rotated(const Vec& p, const Vec& origin, const Vec& axis, double angle) {
    const Vec r = minus(p, origin);
    const double c = std::cos(radians(angle));
    const double s = std::sin(radians(angle));
    const Vec term =
        plus(plus(scaled(r, c), scaled(cross(axis, r), s)), scaled(axis, dot(axis, r) * (1.0 - c)));
    return plus(origin, term);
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

Vec direction_between(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* from,
                      const OEChem::OEAtomBase* to) {
    return unit(minus(coords(mol, to), coords(mol, from)));
}

// Add a hydrogen 1.0 A from its parent, on the side away from the metal, bonded to the parent.
OEChem::OEAtomBase* add_hydrogen(OEChem::OEMolBase& mol, OEChem::OEAtomBase* parent,
                                 const OEChem::OEAtomBase* metal, const std::string& name) {
    const OEChem::OEResidue residue = OEChem::OEAtomGetResidue(parent);
    OEChem::OEAtomBase* hydrogen =
        add(mol, OEChem::OEElemNo::H, name, residue.GetName(), residue.GetResidueNumber(),
            plus(coords(mol, parent), direction_between(mol, metal, parent)));
    mol.NewBond(parent, hydrogen, 1);
    return hydrogen;
}

AssessmentResult run(const OEChem::OEMolBase& mol, const MetalLigandResidueOptions& options = {}) {
    return MetalLigandResidueAssessment(options).Run(mol);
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

// Findings of a code whose SUBJECT (the first atom) is the given donor.
std::vector<Finding> findings_on(const AssessmentResult& result, const std::string& code,
                                 const OEChem::OEAtomBase* donor) {
    std::vector<Finding> found;
    for (const Finding& finding : with_code(result, code)) {
        if (!finding.atoms.empty() && finding.atoms[0].atom_idx == donor->GetIdx()) {
            found.push_back(finding);
        }
    }
    return found;
}

// The only finding of a code on a donor whose message contains text.
Finding only_finding(const AssessmentResult& result, const std::string& code,
                     const OEChem::OEAtomBase* donor, const std::string& text = "") {
    std::vector<Finding> found;
    for (const Finding& finding : findings_on(result, code, donor)) {
        if (finding.message.find(text) != std::string::npos) {
            found.push_back(finding);
        }
    }
    if (found.size() != 1) {
        throw std::runtime_error(std::to_string(found.size()) + " findings of " + code + " on " +
                                 trimmed(donor->GetName()) + " with '" + text + "'");
    }
    return found[0];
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

// Whether atom is listed in the finding with the given role.
bool lists_as(const Finding& finding, const OEChem::OEAtomBase* atom, AtomRole role) {
    return std::any_of(finding.atoms.begin(), finding.atoms.end(), [&](const AtomRef& ref) {
        return ref.atom_idx == atom->GetIdx() && ref.role == role;
    });
}

// A zinc ion at the origin, alone in residue ZN 301.
OEChem::OEAtomBase* add_zinc(OEChem::OEMolBase& mol) {
    return add(mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 301, {0, 0, 0});
}

// Zn with a Cys SG 2.3 A along +x and its CB at the given CB-SG-Zn angle.
OEChem::OEAtomBase* build_zinc_cys(OEChem::OEMolBase& mol, double angle) {
    add_zinc(mol);
    const Vec sg{2.3, 0, 0};
    OEChem::OEAtomBase* donor = add(mol, OEChem::OEElemNo::S, "SG", "CYS", 10, sg);
    add(mol, OEChem::OEElemNo::C, "CB", "CYS", 10,
        plus(sg, scaled({-std::cos(radians(angle)), std::sin(radians(angle)), 0}, 1.82)));
    return donor;
}

// Cu with a Met SD 2.3 A along +x and CG, CE at the given angles to the metal.
OEChem::OEAtomBase* build_copper_met(OEChem::OEMolBase& mol, double cg_angle, double ce_angle) {
    add(mol, OEChem::OEElemNo::Cu, "CU", "CU", 301, {0, 0, 0});
    const Vec sd{2.3, 0, 0};
    OEChem::OEAtomBase* donor = add(mol, OEChem::OEElemNo::S, "SD", "MET", 10, sd);
    const double cg = radians(cg_angle);
    add(mol, OEChem::OEElemNo::C, "CG", "MET", 10,
        plus(sd, scaled({-std::cos(cg), std::sin(cg), 0}, 1.81)));
    const double ce = radians(ce_angle);
    const double ce_x = -std::cos(ce);
    const double ce_z = std::sqrt(1.0 - ce_x * ce_x - 0.25);
    add(mol, OEChem::OEElemNo::C, "CE", "MET", 10, plus(sd, scaled({ce_x, -0.5, ce_z}, 1.79)));
    return donor;
}

// The approximate normal of a His ring, from two of its diagonals.
Vec ring_normal(const OEChem::OEMolBase& mol, int number) {
    const auto at = [&](const char* name) { return coords(mol, find_named(mol, number, name)); };
    return unit(cross(minus(at("ND1"), at("CD2")), minus(at("NE2"), at("CG"))));
}

// Rotate a His ring's five atoms about an axis through one of them.
void rotate_ring(OEChem::OEMolBase& mol, int number, const Vec& origin, const Vec& axis,
                 double angle) {
    for (const char* name : {"CG", "ND1", "CD2", "CE1", "NE2"}) {
        OEChem::OEAtomBase* atom = find_named(mol, number, name);
        set_coords(mol, atom, rotated(coords(mol, atom), origin, axis, angle));
    }
}

// 3KS3 with His94's ring tilted about NE2 so the zinc sits target degrees
// out of the ring's plane.
void tilt_his94(OEChem::OEMolBase& mol, double target) {
    const OEChem::OEAtomBase* zn = find_named(mol, 262, "ZN");
    const OEChem::OEAtomBase* ne2 = find_named(mol, 94, "NE2");
    const Vec v = direction_between(mol, ne2, zn);
    const Vec n = ring_normal(mol, 94);
    // Rotating about n x v by theta moves the signed out-of-plane angle
    // asin(v . n) to asin(v . n) + theta.
    const double signed_angle = std::asin(dot(v, n)) * 180.0 / PI;
    rotate_ring(mol, 94, coords(mol, ne2), unit(cross(n, v)), target - signed_angle);
}

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

void set_chain(OEChem::OEAtomBase* atom, const std::string& chain) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetChainID(chain[0]);
    residue.SetExtChainID(chain.c_str());
    OEChem::OEAtomSetResidue(atom, residue);
}

// Positions of a peptide C(i-1) and of CA(i) around a backbone N at (2, 0, 0).
const Vec PEPTIDE_C{2.0 + 1.33 * 0.5, 1.33 * 0.8660254037844386, 0};
const Vec BACKBONE_CA{2.0 + 1.46 * 0.5, -1.46 * 0.8660254037844386, 0};

// A GLY backbone N at (2, 0, 0), with its CA, bonded to carbon.
OEChem::OEAtomBase* add_backbone_n(OEChem::OEMolBase& mol, int number, OEChem::OEAtomBase* carbon) {
    OEChem::OEAtomBase* n = add(mol, OEChem::OEElemNo::N, "N", "GLY", number, {2.0, 0, 0});
    OEChem::OEAtomBase* ca = add(mol, OEChem::OEElemNo::C, "CA", "GLY", number, BACKBONE_CA);
    mol.NewBond(carbon, n, 1);
    mol.NewBond(n, ca, 1);
    return n;
}

// The degrees conformer A's ring carbons are turned in the ring plane about
// NE2 in build_zinc_his_conformers.
constexpr double HIS_A_TURN = 6.0;

// A Zn at the origin bound to His 10 NE2 2.1 A along +x, with the ring in
// the xy plane and the zinc on NE2's outward bisector. ND1 and NE2 are
// blank; CG, CD2 and CE1 each have an A and a B copy. B is the ideal ring
// (both Zn-NE2-C angles 126 deg). In A those three atoms are turned
// HIS_A_TURN degrees about NE2 in the plane, so the two angles differ by
// 2 * HIS_A_TURN. Every ring carbon stays beyond the zinc's candidate
// cutoff, so the site has the blank view. Atoms are added in the given
// order of (name, code) pairs.
OEChem::OEAtomBase* build_zinc_his_conformers(
    OEChem::OEMolBase& mol, const std::vector<std::pair<std::string, char>>& order) {
    add_zinc(mol);
    const Vec ne2{2.1, 0, 0};
    const double radius = 1.36 / (2.0 * std::sin(radians(36.0)));
    const Vec center{ne2[0] + radius, 0, 0};
    const auto vertex = [&](double angle) {
        return plus(center,
                    {radius * std::cos(radians(angle)), radius * std::sin(radians(angle)), 0});
    };
    const auto position = [&](const std::string& name, char code) {
        const double angle = name == "CE1"   ? 108.0
                             : name == "ND1" ? 36.0
                             : name == "CG"  ? -36.0
                             : name == "CD2" ? -108.0
                                             : 180.0;
        const Vec ideal = vertex(angle);
        return code == 'A' ? rotated(ideal, ne2, {0, 0, 1}, HIS_A_TURN) : ideal;
    };
    OEChem::OEAtomBase* donor = nullptr;
    for (const auto& [name, code] : order) {
        const unsigned int element = name[0] == 'N' ? OEChem::OEElemNo::N : OEChem::OEElemNo::C;
        OEChem::OEAtomBase* atom = add(mol, element, name, "HIS", 10, position(name, code));
        set_altloc(atom, code);
        if (name == "NE2") {
            donor = atom;
        }
    }
    return donor;
}

} // namespace

TEST(MetalLigandResidueAssessment, DefaultsAndName) {
    const MetalLigandResidueAssessment assessment;
    const MetalLigandResidueOptions& options = assessment.GetOptions();
    EXPECT_EQ(assessment.GetName(), "metal_ligand_residues");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports metal-coordinating residues in a state that cannot coordinate (disulfide, "
              "covalent modification, protonation, implausible donor) or with unusual donor-side "
              "geometry.");
    EXPECT_DOUBLE_EQ(options.ligand_distance_threshold, 0.5);
    EXPECT_DOUBLE_EQ(options.his_max_out_of_plane, 25.0);
    EXPECT_DOUBLE_EQ(options.his_max_angle_difference, 20.0);
    EXPECT_DOUBLE_EQ(options.cys_min_angle, 90.0);
    EXPECT_DOUBLE_EQ(options.cys_max_angle, 125.0);
    EXPECT_DOUBLE_EQ(options.carboxylate_max_out_of_plane, 45.0);
    EXPECT_DOUBLE_EQ(options.met_min_angle, 90.0);
    EXPECT_DOUBLE_EQ(options.met_max_angle, 130.0);
    EXPECT_EQ(options.disulfide_severity, Severity::ERROR);
    EXPECT_EQ(options.modified_severity, Severity::ERROR);
    EXPECT_EQ(options.protonated_severity, Severity::WARNING);
    EXPECT_EQ(options.implausible_severity, Severity::WARNING);
    EXPECT_EQ(options.his_out_of_plane_severity, Severity::INFO);
    EXPECT_EQ(options.his_off_axis_severity, Severity::INFO);
    EXPECT_EQ(options.cys_angle_severity, Severity::INFO);
    EXPECT_EQ(options.carboxylate_out_of_plane_severity, Severity::INFO);
    EXPECT_EQ(options.met_angle_severity, Severity::INFO);
}

TEST(MetalLigandResidueAssessment, RejectsInvalidOptions) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const auto rejects = [](const MetalLigandResidueOptions& options) {
        EXPECT_THROW(MetalLigandResidueAssessment{options}, std::invalid_argument);
    };
    for (const double value : {nan, inf, -inf, 0.0, -0.1, 1.01}) {
        MetalLigandResidueOptions options;
        options.ligand_distance_threshold = value;
        rejects(options);
    }
    for (double MetalLigandResidueOptions::* field :
         {&MetalLigandResidueOptions::his_max_out_of_plane,
          &MetalLigandResidueOptions::his_max_angle_difference,
          &MetalLigandResidueOptions::cys_min_angle, &MetalLigandResidueOptions::cys_max_angle,
          &MetalLigandResidueOptions::carboxylate_max_out_of_plane,
          &MetalLigandResidueOptions::met_min_angle, &MetalLigandResidueOptions::met_max_angle}) {
        for (const double value : {nan, inf, 0.0, 181.0}) {
            MetalLigandResidueOptions options;
            options.*field = value;
            rejects(options);
        }
    }
    {
        MetalLigandResidueOptions options;
        options.cys_min_angle = options.cys_max_angle;
        rejects(options);
        options.cys_min_angle = options.cys_max_angle + 1.0;
        rejects(options);
    }
    {
        MetalLigandResidueOptions options;
        options.met_max_angle = options.met_min_angle;
        rejects(options);
        options.met_max_angle = options.met_min_angle - 1.0;
        rejects(options);
    }
    for (Severity MetalLigandResidueOptions::* field :
         {&MetalLigandResidueOptions::disulfide_severity,
          &MetalLigandResidueOptions::modified_severity,
          &MetalLigandResidueOptions::protonated_severity,
          &MetalLigandResidueOptions::implausible_severity,
          &MetalLigandResidueOptions::his_out_of_plane_severity,
          &MetalLigandResidueOptions::his_off_axis_severity,
          &MetalLigandResidueOptions::cys_angle_severity,
          &MetalLigandResidueOptions::carboxylate_out_of_plane_severity,
          &MetalLigandResidueOptions::met_angle_severity}) {
        MetalLigandResidueOptions options;
        options.*field = static_cast<Severity>(7);
        rejects(options);
    }
}

TEST(MetalLigandResidueAssessment, AcceptsBoundaryOptions) {
    MetalLigandResidueOptions options;
    options.ligand_distance_threshold = 1.0;
    options.his_max_out_of_plane = 180.0;
    options.his_max_angle_difference = 180.0;
    options.carboxylate_max_out_of_plane = 180.0;
    options.cys_min_angle = 179.0;
    options.cys_max_angle = 180.0;
    options.met_min_angle = 1e-6;
    options.met_max_angle = 2e-6;
    EXPECT_NO_THROW(MetalLigandResidueAssessment{options});
}

TEST(MetalLigandResidueAssessment, PlanarPointsGiveTheirNormal) {
    // A regular pentagon has two equal in-plane singular values; the normal
    // is still the singular vector of the smallest one.
    const Vec normal = unit({1, 2, 3});
    const Vec e1 = unit(cross(normal, {0, 0, 1}));
    const Vec e2 = cross(normal, e1);
    const Vec center{4, -2, 7};
    for (const double stretch : {1.0, 1.7}) {
        std::vector<Vec> points;
        for (int i = 0; i < 5; ++i) {
            const double angle = radians(72.0 * i + 10.0);
            points.push_back(plus(center, plus(scaled(e1, 1.2 * stretch * std::cos(angle)),
                                               scaled(e2, 1.2 * std::sin(angle)))));
        }
        Vec mean{0, 0, 0};
        for (const Vec& p : points) {
            mean = plus(mean, scaled(p, 1.0 / 5.0));
        }
        metal::Matrix3 covariance{};
        for (const Vec& p : points) {
            const Vec d = minus(p, mean);
            for (std::size_t r = 0; r < 3; ++r) {
                for (std::size_t c = 0; c < 3; ++c) {
                    covariance[r][c] += d[r] * d[c];
                }
            }
        }
        const metal::Svd3 svd = metal::svd3(covariance);
        const Vec found{svd.v[0][2], svd.v[1][2], svd.v[2][2]};
        EXPECT_NEAR(std::abs(dot(found, normal)), 1.0, 1e-12) << stretch;
        EXPECT_NEAR(svd.s[2], 0.0, 1e-12) << stretch;
        EXPECT_GT(svd.s[1], 1.0) << stretch;
    }
}

TEST(MetalLigandResidueAssessment, NotApplicableWithoutProteinDonors) {
    {
        OEChem::OEGraphMol mol;
        add_zinc(mol);
        const std::vector<Vec> directions{unit({1, 1, 1}), unit({1, -1, -1}), unit({-1, 1, -1}),
                                          unit({-1, -1, 1})};
        for (std::size_t i = 0; i < directions.size(); ++i) {
            add(mol, OEChem::OEElemNo::O, "O", "HOH", 400 + static_cast<int>(i),
                scaled(directions[i], 2.05));
        }
        const AssessmentResult result = run(mol);
        EXPECT_EQ(result.assessment, "metal_ligand_residues");
        EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
        EXPECT_EQ(result.message, "no standard amino-acid residues coordinate a metal");
        EXPECT_TRUE(result.findings.empty());
        EXPECT_EQ(metric(result, "n_donors"), 0.0);
        EXPECT_EQ(metric(result, "n_residues"), 0.0);
    }
    {
        OEChem::OEGraphMol mol;
        read_crambin(mol);
        const AssessmentResult result = run(mol);
        EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
        EXPECT_EQ(result.message, "no standard amino-acid residues coordinate a metal");
    }
}

TEST(MetalLigandResidueAssessment, Disulfide) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IRO.pdb");
    OEChem::OEAtomBase* sg6 = find_named(mol, 6, "SG");
    OEChem::OEAtomBase* sg9 = find_named(mol, 9, "SG");
    const OEChem::OEAtomBase* fe = find_named(mol, 55, "FE");
    mol.NewBond(sg6, sg9, 1);
    const AssessmentResult result = run(mol);
    ASSERT_EQ(count_code(result, "metal_ligand_disulfide"), 2U);
    const Finding first = only_finding(result, "metal_ligand_disulfide", sg6);
    EXPECT_EQ(first.message,
              "A CYS 6 SG coordinates A FE 55 FE but is in a disulfide with "
              "A CYS 9 SG");
    EXPECT_EQ(first.severity, Severity::ERROR);
    EXPECT_EQ(first.kind, FindingKind::GROUP);
    EXPECT_EQ(roles_of(first),
              (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::PARTNER, AtomRole::CONTEXT}));
    EXPECT_TRUE(lists_as(first, fe, AtomRole::PARTNER));
    EXPECT_TRUE(lists_as(first, sg9, AtomRole::CONTEXT));
    EXPECT_EQ(only_finding(result, "metal_ligand_disulfide", sg9).message,
              "A CYS 9 SG coordinates A FE 55 FE but is in a disulfide with A CYS 6 SG");
    EXPECT_EQ(count_code(result, "metal_ligand_modified"), 0U);
    EXPECT_EQ(metric(result, "n_disulfide"), 2.0);
    EXPECT_EQ(result.status, Status::FAIL);
}

TEST(MetalLigandResidueAssessment, Modified) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IRO.pdb");
    OEChem::OEAtomBase* sg = find_named(mol, 42, "SG");
    const OEChem::OEAtomBase* fe = find_named(mol, 55, "FE");
    OEChem::OEAtomBase* carbon =
        add(mol, OEChem::OEElemNo::C, "C1", "LIG", 900,
            plus(coords(mol, sg), scaled(direction_between(mol, fe, sg), 1.82)));
    mol.NewBond(sg, carbon, 1);
    const AssessmentResult result = run(mol);
    ASSERT_EQ(count_code(result, "metal_ligand_modified"), 1U);
    const Finding finding = only_finding(result, "metal_ligand_modified", sg);
    EXPECT_EQ(finding.message, "A CYS 42 SG coordinates A FE 55 FE but is bonded to A LIG 900 C1");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    EXPECT_EQ(finding.kind, FindingKind::GROUP);
    EXPECT_EQ(roles_of(finding),
              (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::PARTNER, AtomRole::CONTEXT}));
    EXPECT_TRUE(lists_as(finding, carbon, AtomRole::CONTEXT));
    EXPECT_EQ(metric(result, "n_modified"), 1.0);
    EXPECT_EQ(result.status, Status::FAIL);
}

TEST(MetalLigandResidueAssessment, MetalBondIsNotAModification) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    OEChem::OEAtomBase* ne2 = find_named(mol, 93, "NE2");
    OEChem::OEAtomBase* fe = find_named(mol, 154, "FE");
    const AssessmentResult as_read = run(mol);
    EXPECT_EQ(metric(as_read, "n_donors"), 1.0);
    EXPECT_EQ(count_code(as_read, "metal_ligand_modified"), 0U);

    // The file's CONECT record bonds the Fe to the proximal His, but
    // OEChem's PDB reader drops that bond, so add it as a reader that keeps
    // CONECT bonds would.
    if (ne2->GetBond(fe) == nullptr) {
        mol.NewBond(ne2, fe, 1);
    }
    const AssessmentResult bonded = run(mol);
    EXPECT_EQ(metric(bonded, "n_donors"), 1.0);
    EXPECT_EQ(count_code(bonded, "metal_ligand_modified"), 0U);
    EXPECT_EQ(bonded.status, as_read.status);
}

TEST(MetalLigandResidueAssessment, PeptideBondIsNotAModification) {
    const auto build = [](OEChem::OEGraphMol& mol, const std::string& carbon_name) {
        add(mol, OEChem::OEElemNo::Cu, "CU", "CU", 301, {0, 0, 0});
        OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, carbon_name, "GLY", 1,
                                    {2.0 + 1.33 * 0.5, 1.33 * std::sqrt(0.75), 0});
        OEChem::OEAtomBase* n = add(mol, OEChem::OEElemNo::N, "N", "GLY", 2, {2.0, 0, 0});
        OEChem::OEAtomBase* ca = add(mol, OEChem::OEElemNo::C, "CA", "GLY", 2,
                                     {2.0 + 1.46 * 0.5, -1.46 * std::sqrt(0.75), 0});
        mol.NewBond(c, n, 1);
        mol.NewBond(n, ca, 1);
        return n;
    };
    {
        OEChem::OEGraphMol mol;
        build(mol, "C");
        const AssessmentResult result = run(mol);
        EXPECT_EQ(metric(result, "n_donors"), 1.0);
        EXPECT_EQ(count_code(result, "metal_ligand_modified"), 0U);
        EXPECT_EQ(count_code(result, "metal_ligand_implausible"), 0U);
        EXPECT_EQ(result.status, Status::PASS);
    }
    {
        // The same bond to a carbon not named C is not a peptide bond.
        OEChem::OEGraphMol mol;
        const OEChem::OEAtomBase* n = build(mol, "CX");
        const AssessmentResult result = run(mol);
        EXPECT_EQ(only_finding(result, "metal_ligand_modified", n).message,
                  "A GLY 2 N coordinates A CU 301 CU but is bonded to A GLY 1 CX");
    }
}

TEST(MetalLigandResidueAssessment, PeptideExemptionNeedsTheChainPredecessor) {
    {
        // GLY 1 C bonded to GLY 3 N: GLY 2 lies between them.
        OEChem::OEGraphMol mol;
        add(mol, OEChem::OEElemNo::Cu, "CU", "CU", 301, {0, 0, 0});
        OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, "C", "GLY", 1, PEPTIDE_C);
        add(mol, OEChem::OEElemNo::C, "CA", "GLY", 2, {20, 0, 0});
        const OEChem::OEAtomBase* n = add_backbone_n(mol, 3, c);
        const AssessmentResult result = run(mol);
        EXPECT_EQ(metric(result, "n_donors"), 1.0);
        EXPECT_EQ(only_finding(result, "metal_ligand_modified", n).message,
                  "A GLY 3 N coordinates A CU 301 CU but is bonded to A GLY 1 C");
    }
    {
        // B GLY 1 C bonded to A GLY 2 N. B GLY 1 directly precedes A GLY 2
        // in residue order, but in another chain.
        OEChem::OEGraphMol mol;
        add(mol, OEChem::OEElemNo::Cu, "CU", "CU", 301, {0, 0, 0});
        add(mol, OEChem::OEElemNo::C, "CA", "GLY", 1, {20, 0, 0});
        OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, "C", "GLY", 1, PEPTIDE_C);
        set_chain(c, "B");
        const OEChem::OEAtomBase* n = add_backbone_n(mol, 2, c);
        const AssessmentResult result = run(mol);
        EXPECT_EQ(metric(result, "n_donors"), 1.0);
        EXPECT_EQ(only_finding(result, "metal_ligand_modified", n).message,
                  "A GLY 2 N coordinates A CU 301 CU but is bonded to B GLY 1 C");
    }
}

TEST(MetalLigandResidueAssessment, Protonated) {
    {
        // 3KS3 has no hydrogens; the one added makes the file have some.
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "3KS3.pdb");
        OEChem::OEAtomBase* ne2 = find_named(mol, 94, "NE2");
        const OEChem::OEAtomBase* zn = find_named(mol, 262, "ZN");
        const OEChem::OEAtomBase* hydrogen = add_hydrogen(mol, ne2, zn, "HE2");
        const AssessmentResult result = run(mol);
        ASSERT_EQ(count_code(result, "metal_ligand_protonated"), 1U);
        const Finding finding = only_finding(result, "metal_ligand_protonated", ne2);
        EXPECT_EQ(finding.message, "A HIS 94 NE2 coordinates A ZN 262 ZN but carries hydrogen HE2");
        EXPECT_EQ(finding.severity, Severity::WARNING);
        EXPECT_EQ(finding.kind, FindingKind::GROUP);
        EXPECT_EQ(roles_of(finding),
                  (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::PARTNER, AtomRole::CONTEXT}));
        EXPECT_TRUE(lists_as(finding, hydrogen, AtomRole::CONTEXT));
        EXPECT_FALSE(has_detail(finding, "denticity"));
        EXPECT_EQ(count_code(result, "metal_ligand_modified"), 0U);
        EXPECT_EQ(metric(result, "n_protonated"), 1.0);
        EXPECT_EQ(result.status, Status::WARN);
    }
    {
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "1IRO.pdb");
        OEChem::OEAtomBase* sg = find_named(mol, 39, "SG");
        add_hydrogen(mol, sg, find_named(mol, 55, "FE"), "HG");
        const AssessmentResult result = run(mol);
        EXPECT_EQ(only_finding(result, "metal_ligand_protonated", sg).message,
                  "A CYS 39 SG coordinates A FE 55 FE but carries hydrogen HG");
        EXPECT_EQ(count_code(result, "metal_ligand_protonated"), 1U);
    }
    {
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "1CLL.pdb");
        OEChem::OEAtomBase* od1 = find_named(mol, 20, "OD1");
        add_hydrogen(mol, od1, find_named(mol, 149, "CA"), "HD1");
        const AssessmentResult result = run(mol);
        const Finding finding = only_finding(result, "metal_ligand_protonated", od1);
        EXPECT_EQ(finding.message, "A ASP 20 OD1 coordinates A CA 149 CA but carries hydrogen HD1");
        EXPECT_EQ(detail(finding, "denticity"), 1.0);
    }
}

TEST(MetalLigandResidueAssessment, HydroxylNotChecked) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "5P21.pdb");
    const OEChem::OEAtomBase* mg = find_named(mol, 168, "MG");
    add_hydrogen(mol, find_named(mol, 17, "OG"), mg, "HG");
    add_hydrogen(mol, find_named(mol, 35, "OG1"), mg, "HG1");
    const AssessmentResult result = run(mol);
    EXPECT_EQ(metric(result, "n_donors"), 2.0);
    EXPECT_EQ(count_code(result, "metal_ligand_protonated"), 0U);
    EXPECT_EQ(count_code(result, "metal_ligand_modified"), 0U);
}

TEST(MetalLigandResidueAssessment, StateChecksKeepConformersApart) {
    // The donor SG is conformer A, so the site has view A. A bonded
    // neighbor in conformer B is never present with it.
    for (const char code : {'B', 'A', ' '}) {
        const std::size_t expected = code == 'B' ? 0U : 1U;
        {
            OEChem::OEGraphMol mol;
            OEChem::OEAtomBase* sg = build_zinc_cys(mol, 110.0);
            set_altloc(sg, 'A');
            OEChem::OEAtomBase* other = add(mol, OEChem::OEElemNo::S, "SG", "CYS", 20,
                                            plus(coords(mol, sg), scaled(unit({1, 0, 1}), 2.05)));
            set_altloc(other, code);
            mol.NewBond(sg, other, 1);
            const AssessmentResult result = run(mol);
            EXPECT_EQ(metric(result, "n_donors"), 1.0) << code;
            EXPECT_EQ(count_code(result, "metal_ligand_disulfide"), expected) << code;
            EXPECT_EQ(count_code(result, "metal_ligand_modified"), 0U) << code;
        }
        {
            OEChem::OEGraphMol mol;
            OEChem::OEAtomBase* sg = build_zinc_cys(mol, 110.0);
            set_altloc(sg, 'A');
            OEChem::OEAtomBase* hydrogen = add_hydrogen(mol, sg, find_named(mol, 301, "ZN"), "HG");
            set_altloc(hydrogen, code);
            const AssessmentResult result = run(mol);
            EXPECT_EQ(metric(result, "n_donors"), 1.0) << code;
            EXPECT_EQ(count_code(result, "metal_ligand_protonated"), expected) << code;
        }
    }
}

TEST(MetalLigandResidueAssessment, Implausible) {
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const OEChem::OEAtomBase* nz = add(mol, OEChem::OEElemNo::N, "NZ", "LYS", 10, {2.1, 0, 0});
    add(mol, OEChem::OEElemNo::O, "O", "HOH", 400, {0, 2.05, 0});
    add(mol, OEChem::OEElemNo::O, "O", "HOH", 401, {0, -2.05, 0});
    add(mol, OEChem::OEElemNo::O, "O", "HOH", 402, {-2.05, 0, 0});
    const AssessmentResult result = run(mol);
    ASSERT_EQ(count_code(result, "metal_ligand_implausible"), 1U);
    const Finding finding = only_finding(result, "metal_ligand_implausible", nz);
    EXPECT_EQ(finding.message, "A LYS 10 NZ is not a plausible ligand of A ZN 301 ZN");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    EXPECT_EQ(finding.kind, FindingKind::GROUP);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::PARTNER}));
    EXPECT_EQ(metric(result, "n_donors"), 1.0);
    EXPECT_EQ(metric(result, "n_residues"), 1.0);
    EXPECT_EQ(metric(result, "n_implausible"), 1.0);
    EXPECT_EQ(result.status, Status::WARN);
}

TEST(MetalLigandResidueAssessment, LabelNamesTheConformerView) {
    // Two copies of one water, A and B, split the zinc into two sites; the
    // blank NZ is a donor of both, and each finding names its site's view.
    OEChem::OEGraphMol mol;
    add_zinc(mol);
    const OEChem::OEAtomBase* nz = add(mol, OEChem::OEElemNo::N, "NZ", "LYS", 10, {2.1, 0, 0});
    add(mol, OEChem::OEElemNo::O, "O", "HOH", 400, {0, 2.05, 0});
    add(mol, OEChem::OEElemNo::O, "O", "HOH", 401, {0, -2.05, 0});
    for (const char code : {'A', 'B'}) {
        set_altloc(add(mol, OEChem::OEElemNo::O, "O", "HOH", 402, {-2.05, 0, 0}), code);
    }
    const std::vector<Finding> findings = findings_on(run(mol), "metal_ligand_implausible", nz);
    ASSERT_EQ(findings.size(), 2U);
    EXPECT_EQ(findings[0].message,
              "A LYS 10 NZ is not a plausible ligand of A ZN 301 ZN (altloc A)");
    EXPECT_EQ(findings[1].message,
              "A LYS 10 NZ is not a plausible ligand of A ZN 301 ZN (altloc B)");
}

TEST(MetalLigandResidueAssessment, HisOutOfPlane) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "3KS3.pdb");
    const Status unmodified = run(mol).status;
    tilt_his94(mol, 40.0);
    const OEChem::OEAtomBase* ne2 = find_named(mol, 94, "NE2");
    const AssessmentResult result = run(mol);
    ASSERT_EQ(count_code(result, "metal_ligand_his_out_of_plane"), 1U);
    const Finding finding = only_finding(result, "metal_ligand_his_out_of_plane", ne2);
    // The tilt is set against an approximate ring normal, so the
    // least-squares angle is near, not at, 40 degrees.
    EXPECT_NEAR(finding.observed, 40.0, 1.0);
    EXPECT_DOUBLE_EQ(finding.expected, 25.0);
    EXPECT_EQ(finding.message, "A HIS 94 NE2 to A ZN 262 ZN: ring out-of-plane angle " +
                                   format_fixed(finding.observed, 1) + " deg, limit 25.0");
    EXPECT_EQ(finding.severity, Severity::INFO);
    EXPECT_EQ(finding.kind, FindingKind::GROUP);
    EXPECT_EQ(finding.atoms.size(), 6U);
    EXPECT_TRUE(lists_as(finding, find_named(mol, 262, "ZN"), AtomRole::PARTNER));
    for (const char* name : {"CG", "ND1", "CD2", "CE1"}) {
        EXPECT_TRUE(lists_as(finding, find_named(mol, 94, name), AtomRole::CONTEXT)) << name;
    }
    EXPECT_EQ(metric(result, "n_his_out_of_plane"), 1.0);
    EXPECT_EQ(result.status, unmodified);
}

TEST(MetalLigandResidueAssessment, HisOffAxis) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "3KS3.pdb");
    const OEChem::OEAtomBase* ne2 = find_named(mol, 94, "NE2");
    EXPECT_TRUE(findings_on(run(mol), "metal_ligand_his_off_axis", ne2).empty());
    // Turning the ring in its plane about NE2 by 25 degrees changes the two
    // Zn-NE2-C angles by 25 in opposite senses.
    rotate_ring(mol, 94, coords(mol, ne2), ring_normal(mol, 94), 25.0);
    const AssessmentResult result = run(mol);
    const Finding finding = only_finding(result, "metal_ligand_his_off_axis", ne2);
    EXPECT_GT(finding.observed, 30.0);
    EXPECT_DOUBLE_EQ(finding.expected, 20.0);
    EXPECT_EQ(finding.message, "A HIS 94 NE2 to A ZN 262 ZN: metal-N-C angle difference " +
                                   format_fixed(finding.observed, 1) + " deg, limit 20.0");
    EXPECT_EQ(finding.severity, Severity::INFO);
    EXPECT_EQ(finding.atoms.size(), 4U);
    EXPECT_TRUE(lists_as(finding, find_named(mol, 94, "CD2"), AtomRole::CONTEXT));
    EXPECT_TRUE(lists_as(finding, find_named(mol, 94, "CE1"), AtomRole::CONTEXT));
    EXPECT_TRUE(findings_on(result, "metal_ligand_his_out_of_plane", ne2).empty());
    EXPECT_EQ(metric(result, "n_his_off_axis"), 1.0);
}

TEST(MetalLigandResidueAssessment, CysAngle) {
    {
        OEChem::OEGraphMol mol;
        const OEChem::OEAtomBase* sg = build_zinc_cys(mol, 140.0);
        const AssessmentResult result = run(mol);
        const Finding finding = only_finding(result, "metal_ligand_cys_angle", sg);
        EXPECT_NEAR(finding.observed, 140.0, 1e-4);
        EXPECT_DOUBLE_EQ(finding.expected, 125.0);
        EXPECT_EQ(finding.message,
                  "A CYS 10 SG to A ZN 301 ZN: CB-SG-metal angle 140.0 deg, limit 90.0-125.0");
        EXPECT_EQ(finding.severity, Severity::INFO);
        EXPECT_EQ(roles_of(finding),
                  (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::PARTNER, AtomRole::CONTEXT}));
        EXPECT_TRUE(lists_as(finding, find_named(mol, 10, "CB"), AtomRole::CONTEXT));
        EXPECT_EQ(metric(result, "n_cys_angle"), 1.0);
        EXPECT_EQ(result.status, Status::PASS);
    }
    {
        OEChem::OEGraphMol mol;
        build_zinc_cys(mol, 110.0);
        const AssessmentResult result = run(mol);
        EXPECT_EQ(count_code(result, "metal_ligand_cys_angle"), 0U);
        EXPECT_EQ(metric(result, "n_donors"), 1.0);
    }
    {
        OEChem::OEGraphMol mol;
        const OEChem::OEAtomBase* sg = build_zinc_cys(mol, 80.0);
        const Finding finding = only_finding(run(mol), "metal_ligand_cys_angle", sg);
        EXPECT_DOUBLE_EQ(finding.expected, 90.0);
        EXPECT_EQ(finding.message,
                  "A CYS 10 SG to A ZN 301 ZN: CB-SG-metal angle 80.0 deg, limit 90.0-125.0");
    }
}

TEST(MetalLigandResidueAssessment, CarboxylateOutOfPlaneAndDenticity) {
    {
        // A Ca 60 degrees out of the plane of an Asp carboxylate, built in a
        // frame whose plane normal is 30 degrees from the O-to-Ca vector.
        OEChem::OEGraphMol mol;
        add(mol, OEChem::OEElemNo::Ca, "CA", "CA", 301, {0, 0, 0});
        const Vec od1{2.4, 0, 0};
        const Vec e1{0, 1, 0};
        const Vec f{0.5, 0, std::sqrt(0.75)};
        const Vec cg = plus(od1, scaled(f, 1.25));
        const OEChem::OEAtomBase* donor = add(mol, OEChem::OEElemNo::O, "OD1", "ASP", 10, od1);
        add(mol, OEChem::OEElemNo::C, "CG", "ASP", 10, cg);
        add(mol, OEChem::OEElemNo::O, "OD2", "ASP", 10,
            plus(cg, scaled(plus(scaled(f, 0.5), scaled(e1, std::sqrt(0.75))), 1.25)));
        add(mol, OEChem::OEElemNo::C, "CB", "ASP", 10,
            plus(cg, scaled(minus(scaled(f, 0.5), scaled(e1, std::sqrt(0.75))), 1.52)));
        const AssessmentResult result = run(mol);
        EXPECT_EQ(metric(result, "n_donors"), 1.0);
        const Finding finding =
            only_finding(result, "metal_ligand_carboxylate_out_of_plane", donor);
        EXPECT_NEAR(finding.observed, 60.0, 1e-4);
        EXPECT_DOUBLE_EQ(finding.expected, 45.0);
        EXPECT_EQ(finding.message,
                  "A ASP 10 OD1 to A CA 301 CA: carboxylate out-of-plane angle 60.0 deg, "
                  "limit 45.0");
        EXPECT_EQ(finding.severity, Severity::INFO);
        EXPECT_EQ(finding.atoms.size(), 5U);
        for (const char* name : {"CB", "CG", "OD2"}) {
            EXPECT_TRUE(lists_as(finding, find_named(mol, 10, name), AtomRole::CONTEXT)) << name;
        }
        EXPECT_EQ(detail(finding, "denticity"), 1.0);
        EXPECT_EQ(metric(result, "n_carboxylate_out_of_plane"), 1.0);
    }
    {
        // With a tiny limit every carboxylate donor of 1CLL gives a finding.
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "1CLL.pdb");
        MetalLigandResidueOptions options;
        options.carboxylate_max_out_of_plane = 1e-6;
        const AssessmentResult result = run(mol, options);
        const std::string code = "metal_ligand_carboxylate_out_of_plane";
        EXPECT_EQ(detail(only_finding(result, code, find_named(mol, 31, "OE1")), "denticity"), 2.0);
        EXPECT_EQ(detail(only_finding(result, code, find_named(mol, 31, "OE2")), "denticity"), 2.0);
        EXPECT_EQ(detail(only_finding(result, code, find_named(mol, 20, "OD1")), "denticity"), 1.0);
        // Asp131 OD2 is a far second oxygen, so OD1 binds alone.
        EXPECT_TRUE(findings_on(result, code, find_named(mol, 131, "OD2")).empty());
        EXPECT_EQ(detail(only_finding(result, code, find_named(mol, 131, "OD1")), "denticity"),
                  1.0);
        for (const Finding& finding : with_code(result, code)) {
            EXPECT_TRUE(has_detail(finding, "denticity")) << finding.message;
        }
    }
}

TEST(MetalLigandResidueAssessment, MetAngle) {
    {
        OEChem::OEGraphMol mol;
        const OEChem::OEAtomBase* sd = build_copper_met(mol, 150.0, 100.0);
        const AssessmentResult result = run(mol);
        ASSERT_EQ(count_code(result, "metal_ligand_met_angle"), 1U);
        const Finding finding = only_finding(result, "metal_ligand_met_angle", sd);
        EXPECT_NEAR(finding.observed, 150.0, 1e-4);
        EXPECT_DOUBLE_EQ(finding.expected, 130.0);
        EXPECT_EQ(finding.message,
                  "A MET 10 SD to A CU 301 CU: CG-SD-metal angle 150.0 deg, limit 90.0-130.0");
        EXPECT_EQ(finding.severity, Severity::INFO);
        EXPECT_EQ(finding.atoms.size(), 3U);
        EXPECT_TRUE(lists_as(finding, find_named(mol, 10, "CG"), AtomRole::CONTEXT));
        EXPECT_EQ(metric(result, "n_met_angle"), 1.0);
    }
    {
        OEChem::OEGraphMol mol;
        const OEChem::OEAtomBase* sd = build_copper_met(mol, 110.0, 80.0);
        const AssessmentResult result = run(mol);
        ASSERT_EQ(count_code(result, "metal_ligand_met_angle"), 1U);
        const Finding finding = only_finding(result, "metal_ligand_met_angle", sd);
        EXPECT_NEAR(finding.observed, 80.0, 1e-4);
        EXPECT_DOUBLE_EQ(finding.expected, 90.0);
        EXPECT_EQ(finding.message,
                  "A MET 10 SD to A CU 301 CU: CE-SD-metal angle 80.0 deg, limit 90.0-130.0");
        EXPECT_TRUE(lists_as(finding, find_named(mol, 10, "CE"), AtomRole::CONTEXT));
    }
}

TEST(MetalLigandResidueAssessment, MissingRingAtomSkipsHisMeasurements) {
    MetalLigandResidueOptions options;
    options.his_max_out_of_plane = 1e-6;
    options.his_max_angle_difference = 1e-6;
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "3KS3.pdb");
    EXPECT_EQ(metric(run(mol, options), "n_geometry_skipped"), 0.0);
    delete_atom(mol, 94, "CD2");
    const OEChem::OEAtomBase* ne2 = find_named(mol, 94, "NE2");
    const AssessmentResult result = run(mol, options);
    EXPECT_EQ(metric(result, "n_geometry_skipped"), 2.0);
    EXPECT_TRUE(findings_on(result, "metal_ligand_his_out_of_plane", ne2).empty());
    EXPECT_TRUE(findings_on(result, "metal_ligand_his_off_axis", ne2).empty());
    // The other two His are still measured.
    EXPECT_EQ(count_code(result, "metal_ligand_his_out_of_plane"), 2U);
    EXPECT_EQ(count_code(result, "metal_ligand_his_off_axis"), 2U);
    EXPECT_EQ(metric(result, "n_donors"), 3.0);
}

TEST(MetalLigandResidueAssessment, GeometryFollowsOneConformer) {
    // Between A's 2 * HIS_A_TURN and the mixed copies' HIS_A_TURN, so only
    // conformer A alone gives an off-axis finding.
    MetalLigandResidueOptions options;
    options.his_max_angle_difference = 1.5 * HIS_A_TURN;
    // B comes before A for CG and CE1, and after it for CD2; the second
    // order reverses the first.
    std::vector<std::pair<std::string, char>> order{{"ND1", ' '}, {"CG", 'B'},  {"CG", 'A'},
                                                    {"CD2", 'A'}, {"CD2", 'B'}, {"CE1", 'B'},
                                                    {"CE1", 'A'}, {"NE2", ' '}};
    std::vector<double> observed;
    for (int pass = 0; pass < 2; ++pass) {
        OEChem::OEGraphMol mol;
        const OEChem::OEAtomBase* ne2 = build_zinc_his_conformers(mol, order);
        const AssessmentResult result = run(mol, options);
        EXPECT_EQ(metric(result, "n_donors"), 1.0) << pass;
        EXPECT_EQ(metric(result, "n_geometry_skipped"), 0.0) << pass;
        EXPECT_EQ(count_code(result, "metal_ligand_his_out_of_plane"), 0U) << pass;
        const Finding finding = only_finding(result, "metal_ligand_his_off_axis", ne2);
        EXPECT_NEAR(finding.observed, 2.0 * HIS_A_TURN, 1e-3) << pass;
        for (const AtomRef& ref : finding.atoms) {
            if (ref.role == AtomRole::CONTEXT) {
                EXPECT_EQ(ref.alt_loc, "A") << pass << " " << ref.atom_name;
            }
        }
        observed.push_back(finding.observed);
        std::reverse(order.begin(), order.end());
    }
    EXPECT_DOUBLE_EQ(observed[0], observed[1]);
}

TEST(MetalLigandResidueAssessment, GeometryLimitsAreExclusive) {
    using Field = double MetalLigandResidueOptions::*;
    // The angle measured for one donor, read from a finding forced by limits
    // that every angle violates.
    const auto measured = [](const OEChem::OEMolBase& mol, MetalLigandResidueOptions options,
                             const std::string& code, const OEChem::OEAtomBase* donor,
                             const std::string& text) {
        return only_finding(run(mol, options), code, donor, text).observed;
    };
    const auto count_on = [](const OEChem::OEMolBase& mol, const MetalLigandResidueOptions& options,
                             const std::string& code, const OEChem::OEAtomBase* donor,
                             const std::string& text) {
        std::size_t n = 0;
        for (const Finding& finding : findings_on(run(mol, options), code, donor)) {
            n += finding.message.find(text) != std::string::npos ? 1 : 0;
        }
        return n;
    };

    struct MaximumCase {
        const char* file;
        int residue;
        const char* atom;
        Field field;
        const char* code;
    };
    for (const MaximumCase& c :
         {MaximumCase{"3KS3.pdb", 94, "NE2", &MetalLigandResidueOptions::his_max_out_of_plane,
                      "metal_ligand_his_out_of_plane"},
          MaximumCase{"3KS3.pdb", 119, "ND1", &MetalLigandResidueOptions::his_max_angle_difference,
                      "metal_ligand_his_off_axis"},
          MaximumCase{"1CLL.pdb", 20, "OD1",
                      &MetalLigandResidueOptions::carboxylate_max_out_of_plane,
                      "metal_ligand_carboxylate_out_of_plane"}}) {
        SCOPED_TRACE(c.code);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, c.file);
        const OEChem::OEAtomBase* donor = find_named(mol, c.residue, c.atom);
        MetalLigandResidueOptions options;
        options.*c.field = 1e-6;
        const double a = measured(mol, options, c.code, donor, "");
        options.*c.field = a;
        EXPECT_EQ(count_on(mol, options, c.code, donor, ""), 0U);
        options.*c.field = a - 1e-6;
        EXPECT_EQ(count_on(mol, options, c.code, donor, ""), 1U);
    }

    struct RangeCase {
        const char* file;
        int residue;
        const char* atom;
        Field min;
        Field max;
        const char* code;
        const char* measurement;
    };
    for (const RangeCase& c :
         {RangeCase{"1IRO.pdb", 6, "SG", &MetalLigandResidueOptions::cys_min_angle,
                    &MetalLigandResidueOptions::cys_max_angle, "metal_ligand_cys_angle",
                    "CB-SG-metal"},
          RangeCase{"1PLC.pdb", 92, "SD", &MetalLigandResidueOptions::met_min_angle,
                    &MetalLigandResidueOptions::met_max_angle, "metal_ligand_met_angle",
                    "CG-SD-metal"},
          RangeCase{"1PLC.pdb", 92, "SD", &MetalLigandResidueOptions::met_min_angle,
                    &MetalLigandResidueOptions::met_max_angle, "metal_ligand_met_angle",
                    "CE-SD-metal"}}) {
        SCOPED_TRACE(c.measurement);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, c.file);
        const OEChem::OEAtomBase* donor = find_named(mol, c.residue, c.atom);
        MetalLigandResidueOptions probe;
        probe.*c.min = 179.0;
        probe.*c.max = 180.0;
        const double a = measured(mol, probe, c.code, donor, c.measurement);

        MetalLigandResidueOptions options;
        options.*c.min = a;
        options.*c.max = 180.0;
        EXPECT_EQ(count_on(mol, options, c.code, donor, c.measurement), 0U);
        options.*c.min = a + 1e-6;
        EXPECT_EQ(count_on(mol, options, c.code, donor, c.measurement), 1U);

        options.*c.min = 1e-6;
        options.*c.max = a;
        EXPECT_EQ(count_on(mol, options, c.code, donor, c.measurement), 0U);
        options.*c.max = a - 1e-6;
        EXPECT_EQ(count_on(mol, options, c.code, donor, c.measurement), 1U);
    }
}

TEST(MetalLigandResidueAssessment, ConfiguredSeveritiesApply) {
    {
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "3KS3.pdb");
        tilt_his94(mol, 40.0);
        MetalLigandResidueOptions options;
        options.his_out_of_plane_severity = Severity::WARNING;
        const AssessmentResult result = run(mol, options);
        const Finding finding =
            only_finding(result, "metal_ligand_his_out_of_plane", find_named(mol, 94, "NE2"));
        EXPECT_EQ(finding.severity, Severity::WARNING);
        EXPECT_EQ(result.status, Status::WARN);
    }
    {
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "1IRO.pdb");
        mol.NewBond(find_named(mol, 6, "SG"), find_named(mol, 9, "SG"), 1);
        MetalLigandResidueOptions options;
        options.disulfide_severity = Severity::WARNING;
        const AssessmentResult result = run(mol, options);
        for (const Finding& finding : with_code(result, "metal_ligand_disulfide")) {
            EXPECT_EQ(finding.severity, Severity::WARNING);
        }
        EXPECT_EQ(result.status, Status::WARN);
    }
    {
        OEChem::OEGraphMol mol;
        add_zinc(mol);
        add(mol, OEChem::OEElemNo::N, "NZ", "LYS", 10, {2.1, 0, 0});
        MetalLigandResidueOptions options;
        options.implausible_severity = Severity::ERROR;
        const AssessmentResult result = run(mol, options);
        EXPECT_EQ(with_code(result, "metal_ligand_implausible").at(0).severity, Severity::ERROR);
        EXPECT_EQ(result.status, Status::FAIL);
    }
    {
        OEChem::OEGraphMol mol;
        build_zinc_cys(mol, 140.0);
        MetalLigandResidueOptions options;
        options.cys_angle_severity = Severity::ERROR;
        const AssessmentResult result = run(mol, options);
        EXPECT_EQ(with_code(result, "metal_ligand_cys_angle").at(0).severity, Severity::ERROR);
        EXPECT_EQ(result.status, Status::FAIL);
    }
}

TEST(MetalLigandResidueAssessment, MetricsOnFixtures) {
    struct Expected {
        const char* file;
        std::vector<double> metrics; ///< In the assessment's metric order.
    };
    const std::vector<std::string> names{"n_donors",
                                         "n_residues",
                                         "n_geometry_skipped",
                                         "n_disulfide",
                                         "n_modified",
                                         "n_protonated",
                                         "n_implausible",
                                         "n_his_out_of_plane",
                                         "n_his_off_axis",
                                         "n_cys_angle",
                                         "n_carboxylate_out_of_plane",
                                         "n_met_angle"};
    const std::vector<std::string> codes{"",
                                         "",
                                         "",
                                         "metal_ligand_disulfide",
                                         "metal_ligand_modified",
                                         "metal_ligand_protonated",
                                         "metal_ligand_implausible",
                                         "metal_ligand_his_out_of_plane",
                                         "metal_ligand_his_off_axis",
                                         "metal_ligand_cys_angle",
                                         "metal_ligand_carboxylate_out_of_plane",
                                         "metal_ligand_met_angle"};
    // Counts set after hand-checking every finding, and every measured angle,
    // on each fixture. No fixture has a state finding. The two INFO findings
    // are 1AAY's His129 NE2 (Zn-NE2-CD2 114.7, Zn-NE2-CE1 135.2 deg, a
    // difference of 20.6) and His157 NE2 (113.2 and 135.7, 22.5), just past
    // the 20 degree limit. 1CLL counts its four bidentate Glu once each in
    // n_residues, and not Asp131 OD2, a far second oxygen.
    const std::vector<Expected> cases{
        {"3KS3.pdb", {3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
        {"1AAY.pdb", {12, 12, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0}},
        {"1IRO.pdb", {4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
        {"1CLL.pdb", {24, 20, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
        {"1PLC.pdb", {4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
        {"5P21.pdb", {2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
        {"2FDN.pdb", {8, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
        {"1A6M.pdb", {1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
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
            if (!codes[i].empty()) {
                EXPECT_EQ(static_cast<double>(count_code(result, codes[i])),
                          result.metrics[i].value)
                    << codes[i];
            }
        }
    }
}

} // namespace Vallis::StructureHealth::test
