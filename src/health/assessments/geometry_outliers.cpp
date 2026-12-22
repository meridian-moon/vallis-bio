#include "assessments/geometry_outliers.h"

#include "vallis/chem/health/detail/common.h"
#include "vallis/chem/health/detail/measure.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace vallis::bio::health {

using namespace vallis::chem::health;

Result assess_geometry_terms(const OEChem::OEMolBase& mol,
                             const std::vector<geometry::GeometryTerm>& terms,
                             const GeometryOutlierSettings& settings) {
    Result result;
    result.assessment = settings.assessment;
    if (terms.empty()) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid terms to assess";
        result.metrics = {{"n_assessed", 0.0}, {"n_outliers", 0.0}};
        return result;
    }

    std::size_t n_assessed = 0;
    double sum_z2 = 0.0;
    double max_abs_z = 0.0;
    for (const geometry::GeometryTerm& term : terms) {
        const auto& atoms = term.atoms;
        double observed = 0.0;
        if (atoms.size() == 2) {
            observed = vallis::chem::health::geometry::distance(mol, atoms[0], atoms[1]);
        } else {
            // An angle with a zero-length arm (coincident atoms) has no value;
            // atan2(0, 0) would report an arbitrary 0 or 180 degrees.
            if (!vallis::chem::health::geometry::angle_defined(
                    vallis::chem::health::geometry::coordinates(mol, atoms[0]),
                    vallis::chem::health::geometry::coordinates(mol, atoms[1]),
                    vallis::chem::health::geometry::coordinates(mol, atoms[2]))) {
                continue;
            }
            observed =
                vallis::chem::health::geometry::angle_degrees(mol, atoms[0], atoms[1], atoms[2]);
        }
        // A non-finite value (from non-finite coordinates) is not a measurement:
        // skip it like a missing atom rather than count it and make rmsz NaN.
        // A bond length of zero is a real measurement and stays an outlier.
        if (!std::isfinite(observed)) {
            continue;
        }
        ++n_assessed;
        const double z = (observed - term.ideal) / term.sigma;
        const double abs_z = std::fabs(z);
        sum_z2 += z * z;
        max_abs_z = std::max(max_abs_z, abs_z);

        if (!meets_threshold(abs_z, settings.warning_z)) {
            continue;
        }
        // validate_thresholds guarantees error_z >= warning_z, so an error implies a warning.
        const Severity severity =
            meets_threshold(abs_z, settings.error_z) ? Severity::ERROR : Severity::WARNING;

        Finding finding;
        finding.code = settings.code;
        finding.severity = severity;
        // Two-atom terms are bonds and three-atom terms are angles, as measured above.
        finding.kind = atoms.size() == 2 ? FindingKind::BOND : FindingKind::ANGLE;
        for (const OEChem::OEAtomBase* atom : atoms) {
            finding.atoms.push_back(make_atom_ref(atom));
        }
        finding.observed = observed;
        finding.expected = term.ideal;
        finding.deviation = z;
        finding.message = atom_path(finding.atoms) + " " +
                          format_fixed(observed, settings.decimals) + " " + settings.unit +
                          " (ideal " + format_fixed(term.ideal, settings.decimals) + ", Z " +
                          format_fixed(z, 1) + ")";
        result.findings.push_back(std::move(finding));
    }

    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid terms could be measured";
        result.metrics = {{"n_assessed", 0.0}, {"n_outliers", 0.0}};
        return result;
    }
    const auto total = static_cast<double>(n_assessed);
    result.metrics = {
        {"n_assessed", total},
        {"n_outliers", static_cast<double>(result.findings.size())},
        {"rmsz", std::sqrt(sum_z2 / total)},
        {"max_abs_z", max_abs_z},
    };
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace vallis::bio::health
