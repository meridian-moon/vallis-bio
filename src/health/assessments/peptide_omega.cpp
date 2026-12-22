#include "vallis/bio/health/assessments/peptide_omega.h"

#include "vallis/bio/health/detail/peptide.h"
#include "vallis/chem/health/detail/common.h"
#include "vallis/chem/health/detail/measure.h"

#include <cmath>
#include <utility>

namespace vallis::bio::health {

using namespace vallis::chem::health;

namespace {

// Class limits from cctbx mmtbx/validation/omegalyze.py at commit
// 2855008840fbd4dffc0e3a583132aa1f5873598a.
constexpr double CIS_LIMIT = 30.0;
constexpr double TRANS_LIMIT = 150.0;

} // namespace

PeptideOmegaAssessment::PeptideOmegaAssessment() = default;

std::string PeptideOmegaAssessment::GetName() const { return "peptide_omega"; }

std::string PeptideOmegaAssessment::GetDescription() const {
    return "Classifies peptide omega torsions as trans, cis, or twisted.";
}

Result PeptideOmegaAssessment::Assess(const Context& ctx) const {
    Result result;
    result.assessment = GetName();

    const auto& residues = ctx.GetResidues();
    std::size_t n_with_atoms = 0;
    std::size_t n_peptides = 0;
    std::size_t n_cis_proline = 0;
    std::size_t n_cis_general = 0;
    std::size_t n_twisted = 0;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const auto j = peptide_successor(ctx, i);
        if (!j) {
            continue;
        }
        const ResidueInfo& first = residues[i];
        const ResidueInfo& second = residues[*j];
        const OEChem::OEAtomBase* alpha_i = first.FindAtom("CA");
        const OEChem::OEAtomBase* alpha_j = second.FindAtom("CA");
        if (alpha_i == nullptr || alpha_j == nullptr) {
            continue;
        }
        ++n_with_atoms;
        const OEChem::OEAtomBase* carbon = first.FindAtom("C");
        const OEChem::OEAtomBase* nitrogen = second.FindAtom("N");
        const auto& mol = ctx.GetMolecule();
        const auto p1 = vallis::chem::health::geometry::coordinates(mol, alpha_i);
        const auto p2 = vallis::chem::health::geometry::coordinates(mol, carbon);
        const auto p3 = vallis::chem::health::geometry::coordinates(mol, nitrogen);
        const auto p4 = vallis::chem::health::geometry::coordinates(mol, alpha_j);
        // An undefined omega is not a measurement: skip it like a missing CA
        // rather than let NaN or atan2(0, 0) read as cis.
        if (!vallis::chem::health::geometry::torsion_defined(p1, p2, p3, p4)) {
            continue;
        }
        ++n_peptides;
        const double omega = vallis::chem::health::geometry::torsion_degrees(p1, p2, p3, p4);
        const double magnitude = std::fabs(omega);
        // Twisted includes both limits, within THRESHOLD_TOLERANCE as the other
        // checks' inclusive thresholds do: cis is strictly under 30 degrees and
        // trans strictly over 150.
        Finding finding;
        const char* label = nullptr;
        if (!meets_threshold(magnitude, CIS_LIMIT)) {
            if (second.name == "PRO") {
                ++n_cis_proline;
                finding.code = "cis_proline";
                finding.severity = Severity::INFO;
                label = "cis proline";
            } else {
                ++n_cis_general;
                finding.code = "cis_peptide";
                finding.severity = Severity::WARNING;
                label = "cis peptide";
            }
        } else if (magnitude <= TRANS_LIMIT + THRESHOLD_TOLERANCE) {
            ++n_twisted;
            finding.code = "twisted_peptide";
            finding.severity = Severity::ERROR;
            label = "twisted peptide";
        } else {
            continue;
        }
        finding.kind = FindingKind::TORSION;
        finding.atoms = {make_atom_ref(alpha_i), make_atom_ref(carbon), make_atom_ref(nitrogen),
                         make_atom_ref(alpha_j)};
        finding.observed = omega;
        finding.message =
            atom_path(finding.atoms) + " omega " + format_fixed(omega, 1) + " deg (" + label + ")";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_peptides", static_cast<double>(n_peptides)},
        {"n_cis_proline", static_cast<double>(n_cis_proline)},
        {"n_cis_general", static_cast<double>(n_cis_general)},
        {"n_twisted", static_cast<double>(n_twisted)},
    };
    if (n_peptides == 0) {
        result.status = Status::NOT_APPLICABLE;
        // Say which was missing, the atoms or a defined torsion through them.
        result.message =
            n_with_atoms == 0
                ? "no linked standard amino-acid residues with CA atoms to measure"
                : "no linked standard amino-acid residues with a defined omega torsion";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace vallis::bio::health
