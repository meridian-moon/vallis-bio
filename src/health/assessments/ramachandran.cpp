#include "vallis/bio/health/assessments/ramachandran.h"

#include "vallis/bio/health/detail/peptide.h"
#include "vallis/chem/health/detail/common.h"
#include "vallis/chem/health/detail/measure.h"

#include <oebio.h>

#include <algorithm>
#include <cmath>
#include <utility>

namespace vallis::bio::health {

using namespace vallis::chem::health;

namespace {

constexpr double RADIANS_TO_DEGREES = 180.0 / 3.14159265358979323846;

bool belongs_to(const ResidueInfo& residue, const OEChem::OEAtomBase* atom) {
    return std::find(residue.atoms.begin(), residue.atoms.end(), atom) != residue.atoms.end();
}

// Whether residue i's phi and psi are defined, checking each torsion whose atoms
// are found. OEBio reads an undefined torsion (coincident or collinear atoms) as
// an arbitrary angle, not necessarily 0 degrees, which would place the residue at
// an arbitrary point of the plot. A torsion whose atoms are not found is left to
// OEBio, which then returns Unknown, as before.
//
// OEBio finds the neighboring residue through bonds, so each torsion is also checked
// through a bonded C (phi) of the preceding residue and a bonded N (psi) of the next
// residue in the same chain, whatever their distance. The walk is limited to the
// adjacent residue because that is the neighbour OEBio pairs; an unrelated bond must
// not decide a defined torsion. The peptide_predecessor and peptide_successor lookups
// cover structures whose bonds were not perceived.
bool backbone_torsions_defined(const Context& ctx, std::size_t i) {
    const auto& residues = ctx.GetResidues();
    const ResidueInfo& residue = residues[i];
    const OEChem::OEAtomBase* nitrogen = residue.FindAtom("N");
    const OEChem::OEAtomBase* alpha = residue.FindAtom("CA");
    const OEChem::OEAtomBase* carbon = residue.FindAtom("C");
    if (nitrogen == nullptr || alpha == nullptr || carbon == nullptr) {
        return true;
    }
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    const auto n_xyz = vallis::chem::health::geometry::coordinates(mol, nitrogen);
    const auto ca_xyz = vallis::chem::health::geometry::coordinates(mol, alpha);
    const auto c_xyz = vallis::chem::health::geometry::coordinates(mol, carbon);
    // peptide_predecessor and peptide_successor guarantee C(h) and N(j) exist.
    if (const auto h = peptide_predecessor(ctx, i)) {
        const auto prev_c =
            vallis::chem::health::geometry::coordinates(mol, residues[*h].FindAtom("C"));
        if (!vallis::chem::health::geometry::torsion_defined(prev_c, n_xyz, ca_xyz, c_xyz)) {
            return false;
        }
    }
    if (const auto j = peptide_successor(ctx, i)) {
        const auto next_n =
            vallis::chem::health::geometry::coordinates(mol, residues[*j].FindAtom("N"));
        if (!vallis::chem::health::geometry::torsion_defined(n_xyz, ca_xyz, c_xyz, next_n)) {
            return false;
        }
    }
    if (i > 0 && residues[i - 1].chain_id == residue.chain_id) {
        const ResidueInfo& previous = residues[i - 1];
        for (OESystem::OEIter<const OEChem::OEAtomBase> bonded = nitrogen->GetAtoms(); bonded;
             ++bonded) {
            if (trimmed_atom_name(bonded) == "C" && belongs_to(previous, bonded) &&
                !vallis::chem::health::geometry::torsion_defined(
                    vallis::chem::health::geometry::coordinates(mol, bonded), n_xyz, ca_xyz,
                    c_xyz)) {
                return false;
            }
        }
    }
    if (i + 1 < residues.size() && residues[i + 1].chain_id == residue.chain_id) {
        const ResidueInfo& next = residues[i + 1];
        for (OESystem::OEIter<const OEChem::OEAtomBase> bonded = carbon->GetAtoms(); bonded;
             ++bonded) {
            if (trimmed_atom_name(bonded) == "N" && belongs_to(next, bonded) &&
                !vallis::chem::health::geometry::torsion_defined(
                    n_xyz, ca_xyz, c_xyz,
                    vallis::chem::health::geometry::coordinates(mol, bonded))) {
                return false;
            }
        }
    }
    return true;
}

} // namespace

RamachandranAssessment::RamachandranAssessment() = default;

std::string RamachandranAssessment::GetName() const { return "ramachandran"; }

std::string RamachandranAssessment::GetDescription() const {
    return "Classifies backbone phi/psi torsions of standard amino acids as favored, allowed, or "
           "outlier.";
}

Result RamachandranAssessment::Assess(const Context& ctx) const {
    Result result;
    result.assessment = GetName();

    std::size_t n_favored = 0;
    std::size_t n_allowed = 0;
    std::size_t n_outliers = 0;
    const auto& residues = ctx.GetResidues();
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const ResidueInfo& residue = residues[i];
        if (!residue.is_standard_amino_acid) {
            continue;
        }
        const OEChem::OEAtomBase* alpha = residue.FindAtom("CA");
        if (alpha == nullptr || !backbone_torsions_defined(ctx, i)) {
            continue;
        }
        // The (mol, residue) constructor agrees for structures without alternate locations
        // but scans the whole molecule on every call, which made large structures quadratic.
        // A residue with alternate CA atoms is classified from its first CA, as the bond and
        // angle checks use the first atom of each name; the old constructor skipped it.
        const OEBio::OERamachandranAnalysis analysis(alpha);
        // OEBio links a bonded neighbour that backbone_torsions_defined does not visit (one in
        // another chain, or not adjacent in the residue table) and, when that neighbour has an
        // infinite coordinate, reports a NaN angle that it files as an outlier.
        if (!std::isfinite(analysis.GetPhi()) || !std::isfinite(analysis.GetPsi())) {
            continue;
        }
        const unsigned int category = analysis.GetRamaCategory();
        if (category == OEBio::OERamaCategory::Favored) {
            ++n_favored;
        } else if (category == OEBio::OERamaCategory::Allowed) {
            ++n_allowed;
        } else if (category == OEBio::OERamaCategory::Outlier) {
            ++n_outliers;
            const double phi = analysis.GetPhi() * RADIANS_TO_DEGREES;
            const double psi = analysis.GetPsi() * RADIANS_TO_DEGREES;
            Finding finding;
            finding.code = "ramachandran_outlier";
            finding.severity = Severity::WARNING;
            finding.kind = FindingKind::RESIDUE;
            for (const char* name : {"N", "CA", "C"}) {
                if (const OEChem::OEAtomBase* atom = residue.FindAtom(name)) {
                    finding.atoms.push_back(make_atom_ref(atom));
                }
            }
            finding.observed = analysis.GetRamaScore();
            finding.details = {
                {"phi", phi},
                {"psi", psi},
                {"score", analysis.GetRamaScore()},
                {"rama_type", static_cast<double>(analysis.GetRamaType())},
            };
            finding.message = residue_label(make_atom_ref(alpha)) + " phi " + format_fixed(phi, 1) +
                              " psi " + format_fixed(psi, 1) + " (" +
                              OEBio::OEGetRamachandranTypeName(analysis.GetRamaType()) +
                              ") is a Ramachandran outlier";
            result.findings.push_back(std::move(finding));
        }
    }

    const std::size_t n_assessed = n_favored + n_allowed + n_outliers;
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid residues could be classified";
        result.metrics = {{"n_assessed", 0.0}};
        return result;
    }
    const auto total = static_cast<double>(n_assessed);
    result.metrics = {
        {"n_assessed", total},
        {"n_favored", static_cast<double>(n_favored)},
        {"n_allowed", static_cast<double>(n_allowed)},
        {"n_outliers", static_cast<double>(n_outliers)},
        {"pct_favored", 100.0 * static_cast<double>(n_favored) / total},
        {"pct_outliers", 100.0 * static_cast<double>(n_outliers) / total},
    };
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace vallis::bio::health
