#include "vallis/bio/StructureHealth/assessments/missing_atoms.h"

#include "geometry/expected_atoms.h"
#include "vallis/chem/MolHealth/detail/common.h"

#include <algorithm>
#include <utility>

namespace Vallis::StructureHealth {

using namespace Vallis::MolHealth;

MissingAtomAssessment::MissingAtomAssessment(const MissingAtomOptions& options)
    : options_(options) {
    validate_severity("missing_atoms finding_severity", options_.finding_severity);
}

const MissingAtomOptions& MissingAtomAssessment::GetOptions() const { return options_; }

std::string MissingAtomAssessment::GetName() const { return "missing_atoms"; }

std::string MissingAtomAssessment::GetDescription() const {
    return "Reports heavy atoms missing from standard amino-acid residues.";
}

AssessmentResult MissingAtomAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    std::size_t n_checked = 0;
    std::size_t n_incomplete = 0;
    std::size_t n_missing = 0;
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        if (!residue.is_standard_amino_acid) {
            continue;
        }
        ++n_checked;
        std::vector<std::string> present;
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            if (atom->GetAtomicNum() > 1) {
                present.push_back(trimmed_atom_name(atom));
            }
        }
        const std::vector<std::string>& expected = geometry::expected_heavy_atoms(residue.name);
        std::vector<std::string> missing;
        for (const std::string& name : expected) {
            if (std::find(present.begin(), present.end(), name) == present.end()) {
                missing.push_back(name);
            }
        }
        if (missing.empty()) {
            continue;
        }
        ++n_incomplete;
        n_missing += missing.size();

        Finding finding;
        finding.code = "missing_atoms";
        finding.severity = options_.finding_severity;
        finding.kind = FindingKind::RESIDUE;
        AtomRef first = make_atom_ref(residue.atoms.front());
        first.role = AtomRole::CONTEXT;
        finding.atoms.push_back(first);
        finding.missing_atom_names = missing;
        finding.observed = static_cast<double>(expected.size() - missing.size());
        finding.expected = static_cast<double>(expected.size());
        finding.deviation = static_cast<double>(missing.size());
        std::string names;
        for (const std::string& name : missing) {
            names += (names.empty() ? "" : ", ") + name;
        }
        finding.message = residue_label(first) + " missing " + names;
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_residues_checked", static_cast<double>(n_checked)},
        {"n_residues_incomplete", static_cast<double>(n_incomplete)},
        {"n_atoms_missing", static_cast<double>(n_missing)},
    };
    if (n_checked == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid residues to check";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace Vallis::StructureHealth
