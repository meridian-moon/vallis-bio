#include "vallis/bio/StructureHealth/assessments/chain_breaks.h"

#include "vallis/bio/StructureHealth/detail/peptide.h"
#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/detail/measure.h"

#include <cmath>
#include <utility>

namespace Vallis::StructureHealth {

using namespace Vallis::MolHealth;

ChainBreakAssessment::ChainBreakAssessment(const ChainBreakOptions& options) : options_(options) {
    validate_severity("chain_breaks finding_severity", options_.finding_severity);
}

const ChainBreakOptions& ChainBreakAssessment::GetOptions() const { return options_; }

std::string ChainBreakAssessment::GetName() const { return "chain_breaks"; }

std::string ChainBreakAssessment::GetDescription() const {
    return "Reports consecutive standard amino-acid residues of a chain whose C and N atoms are "
           "not linked.";
}

AssessmentResult ChainBreakAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    const auto& residues = ctx.GetResidues();
    std::size_t n_with_atoms = 0;
    std::size_t n_checked = 0;
    std::size_t n_breaks = 0;
    for (std::size_t i = 0; i + 1 < residues.size(); ++i) {
        const ResidueInfo& first = residues[i];
        const ResidueInfo& second = residues[i + 1];
        if (!first.is_standard_amino_acid || !second.is_standard_amino_acid ||
            first.chain_id != second.chain_id) {
            continue;
        }
        const OEChem::OEAtomBase* carbon = first.FindAtom("C");
        const OEChem::OEAtomBase* nitrogen = second.FindAtom("N");
        if (carbon == nullptr || nitrogen == nullptr) {
            continue;
        }
        ++n_with_atoms;
        const double gap = MolHealth::geometry::distance(ctx.GetMolecule(), carbon, nitrogen);
        // A non-finite distance (from non-finite coordinates) is not a
        // measurement: skip it like a missing atom rather than call it a break.
        // Such a pair is then neither linked nor broken.
        if (!std::isfinite(gap)) {
            continue;
        }
        ++n_checked;
        // A plain comparison, without THRESHOLD_TOLERANCE, keeps this the exact
        // complement of peptide_successor for finite distances, so no pair is
        // both linked and broken.
        if (gap < PEPTIDE_BOND_CUTOFF) {
            continue;
        }
        ++n_breaks;
        Finding finding;
        finding.code = "chain_break";
        finding.severity = options_.finding_severity;
        finding.kind = FindingKind::LINK;
        finding.atoms = {make_atom_ref(carbon), make_atom_ref(nitrogen)};
        finding.observed = gap;
        finding.message =
            atom_path(finding.atoms) + " " + format_fixed(gap, 3) + " A apart (chain break)";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_links_checked", static_cast<double>(n_checked)},
        {"n_breaks", static_cast<double>(n_breaks)},
    };
    if (n_checked == 0) {
        result.status = Status::NOT_APPLICABLE;
        // Say which was missing, the atoms or a measurable distance between them.
        result.message =
            n_with_atoms == 0
                ? "no consecutive standard amino-acid residues with C and N atoms to check"
                : "no consecutive standard amino-acid residues with a finite C-N distance";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace Vallis::StructureHealth
