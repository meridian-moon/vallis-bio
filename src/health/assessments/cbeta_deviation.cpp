#include "vallis/bio/health/assessments/cbeta_deviation.h"

#include "geometry/ideal_cbeta.h"
#include "vallis/chem/health/detail/common.h"
#include "vallis/chem/health/detail/measure.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace vallis::bio::health {

using namespace vallis::chem::health;

CbetaDeviationAssessment::CbetaDeviationAssessment(const CbetaDeviationOptions& options)
    : options_(options) {
    if (!std::isfinite(options_.warning_deviation) || options_.warning_deviation <= 0.0) {
        throw std::invalid_argument(
            "cbeta_deviation warning_deviation must be finite and positive");
    }
}

const CbetaDeviationOptions& CbetaDeviationAssessment::GetOptions() const { return options_; }

std::string CbetaDeviationAssessment::GetName() const { return "cbeta_deviation"; }

std::string CbetaDeviationAssessment::GetDescription() const {
    return "Reports CB atoms that deviate from their ideal position given the backbone.";
}

Result CbetaDeviationAssessment::Assess(const Context& ctx) const {
    Result result;
    result.assessment = GetName();

    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    std::size_t n_with_atoms = 0;
    std::size_t n_assessed = 0;
    std::size_t n_outliers = 0;
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        if (!residue.is_standard_amino_acid || residue.name == "GLY") {
            continue;
        }
        const OEChem::OEAtomBase* nitrogen = residue.FindAtom("N");
        const OEChem::OEAtomBase* alpha = residue.FindAtom("CA");
        const OEChem::OEAtomBase* carbon = residue.FindAtom("C");
        const OEChem::OEAtomBase* beta = residue.FindAtom("CB");
        if (nitrogen == nullptr || alpha == nullptr || carbon == nullptr || beta == nullptr) {
            continue;
        }
        ++n_with_atoms;
        const std::array<double, 3> n_xyz =
            vallis::chem::health::geometry::coordinates(mol, nitrogen);
        const std::array<double, 3> ca_xyz =
            vallis::chem::health::geometry::coordinates(mol, alpha);
        const std::array<double, 3> cb_xyz = vallis::chem::health::geometry::coordinates(mol, beta);
        const std::array<double, 3> ideal = geometry::ideal_cbeta(
            residue.name, n_xyz, ca_xyz, vallis::chem::health::geometry::coordinates(mol, carbon));
        const double deviation = vallis::chem::health::geometry::point_distance(cb_xyz, ideal);
        // Non-finite coordinates, or coincident or collinear N, CA, and C,
        // make the deviation NaN: skip it like a missing atom rather than
        // count a residue that was never measured.
        if (!std::isfinite(deviation)) {
            continue;
        }
        ++n_assessed;
        if (!meets_threshold(deviation, options_.warning_deviation)) {
            continue;
        }
        ++n_outliers;
        Finding finding;
        finding.code = "cbeta_deviation";
        finding.severity = Severity::WARNING;
        finding.kind = FindingKind::ATOM;
        finding.atoms = {make_atom_ref(alpha), make_atom_ref(beta)};
        finding.atoms[0].role = AtomRole::CONTEXT;
        finding.points = {{"ideal_cb", ideal[0], ideal[1], ideal[2]}};
        finding.deviation = deviation;
        // With CB on the line through CA and the ideal point (CB on top of CA,
        // say) the dihedral is undefined: report the deviation without it
        // rather than a value made of rounding noise.
        if (vallis::chem::health::geometry::torsion_defined(n_xyz, ca_xyz, ideal, cb_xyz)) {
            finding.details = {{"dihedral", vallis::chem::health::geometry::torsion_degrees(
                                                n_xyz, ca_xyz, ideal, cb_xyz)}};
        }
        finding.message = residue_label(finding.atoms[0]) + " CB deviates " +
                          format_fixed(deviation, 3) + " A from its ideal position";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_assessed", static_cast<double>(n_assessed)},
        {"n_outliers", static_cast<double>(n_outliers)},
    };
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        // Say which was missing, the atoms or a measurable value from them.
        result.message = n_with_atoms == 0
                             ? "no standard amino-acid residues with N, CA, C, and CB atoms"
                             : "no standard amino-acid residues with a finite CB deviation";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace vallis::bio::health
