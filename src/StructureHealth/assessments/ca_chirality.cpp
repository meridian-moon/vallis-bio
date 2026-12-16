#include "vallis/bio/StructureHealth/assessments/ca_chirality.h"

#include "vallis/chem/MolHealth/detail/common.h"
#include "vallis/chem/MolHealth/detail/measure.h"

#include <cmath>
#include <utility>

namespace Vallis::StructureHealth {

using namespace Vallis::MolHealth;

CaChiralityAssessment::CaChiralityAssessment() = default;

std::string CaChiralityAssessment::GetName() const { return "ca_chirality"; }

std::string CaChiralityAssessment::GetDescription() const {
    return "Reports CA atoms of standard amino acids modeled with inverted (D) chirality.";
}

AssessmentResult CaChiralityAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    std::size_t n_with_atoms = 0;
    std::size_t n_assessed = 0;
    std::size_t n_inverted = 0;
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
        const double volume =
            MolHealth::geometry::chiral_volume(ctx.GetMolecule(), alpha, nitrogen, carbon, beta);
        // A non-finite volume (from non-finite coordinates) is not a
        // measurement: skip it like a missing atom rather than call it inverted.
        if (!std::isfinite(volume)) {
            continue;
        }
        ++n_assessed;
        if (volume >= 0.0) {
            continue;
        }
        ++n_inverted;
        Finding finding;
        finding.code = "ca_chirality_inverted";
        finding.severity = Severity::ERROR;
        finding.kind = FindingKind::ATOM;
        finding.atoms = {make_atom_ref(nitrogen), make_atom_ref(alpha), make_atom_ref(carbon),
                         make_atom_ref(beta)};
        // CA is the inverted centre; N, C and CB only define its chiral volume.
        finding.atoms[0].role = AtomRole::CONTEXT;
        finding.atoms[2].role = AtomRole::CONTEXT;
        finding.atoms[3].role = AtomRole::CONTEXT;
        finding.observed = volume;
        finding.message = residue_label(finding.atoms[1]) + " CA chiral volume " +
                          format_fixed(volume, 2) +
                          " A^3 is negative (D form modeled for an L amino acid)";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_assessed", static_cast<double>(n_assessed)},
        {"n_inverted", static_cast<double>(n_inverted)},
    };
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        // Say which was missing, the atoms or a measurable value from them.
        result.message = n_with_atoms == 0
                             ? "no standard amino-acid residues with N, CA, C, and CB atoms"
                             : "no standard amino-acid residues with a finite CA chiral volume";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace Vallis::StructureHealth
