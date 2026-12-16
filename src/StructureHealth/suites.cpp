#include "vallis/bio/StructureHealth/suites.h"
#include "vallis/chem/MolHealth/suite.h"

#include "vallis/bio/StructureHealth/assessments/bond_angles.h"
#include "vallis/bio/StructureHealth/assessments/bond_lengths.h"
#include "vallis/bio/StructureHealth/assessments/buried_unsatisfied_hbonds.h"
#include "vallis/bio/StructureHealth/assessments/ca_chirality.h"
#include "vallis/bio/StructureHealth/assessments/cbeta_deviation.h"
#include "vallis/bio/StructureHealth/assessments/chain_breaks.h"
#include "vallis/bio/StructureHealth/assessments/missing_atoms.h"
#include "vallis/bio/StructureHealth/assessments/peptide_omega.h"
#include "vallis/bio/StructureHealth/assessments/ramachandran.h"
#include "vallis/chem/MolHealth/assessments/atom_integrity.h"
#include "vallis/chem/MolHealth/assessments/clashes.h"
#include "vallis/chem/MolHealth/assessments/ligand_bond_lengths.h"
#include "vallis/chem/MolHealth/assessments/ligand_planarity.h"
#include "vallis/chem/MolHealth/assessments/valence.h"

#include <exception>
#include <stdexcept>
#include <utility>

namespace Vallis::StructureHealth {

using namespace Vallis::MolHealth;

AssessmentSuite::AssessmentSuite(std::string name, std::string description,
                                 std::vector<std::shared_ptr<Assessment>> children)
    : name_(std::move(name)), description_(std::move(description)), children_(std::move(children)) {
    if (name_.empty()) {
        throw std::invalid_argument("an assessment suite needs a name");
    }
    for (const auto& child : children_) {
        if (!child) {
            throw std::invalid_argument("assessment suite '" + name_ + "' has a null child");
        }
    }
}

std::string AssessmentSuite::GetName() const { return name_; }

std::string AssessmentSuite::GetDescription() const { return description_; }

const std::vector<std::shared_ptr<Assessment>>& AssessmentSuite::GetChildren() const {
    return children_;
}

AssessmentResult AssessmentSuite::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = name_;
    result.status = Status::NOT_APPLICABLE;
    if (children_.empty()) {
        result.message = "the suite has no assessments";
        return result;
    }
    for (const auto& child : children_) {
        AssessmentResult child_result;
        try {
            child_result = child->Assess(ctx);
        } catch (const std::exception& error) {
            child_result = AssessmentResult();
            child_result.assessment = child->GetName();
            child_result.status = Status::ERROR;
            child_result.message = error.what();
        }
        result.status = worst_status(result.status, child_result.status);
        result.children.push_back(std::move(child_result));
    }
    if (result.status == Status::NOT_APPLICABLE) {
        result.message = "no assessment in the suite applied";
    }
    return result;
}

std::shared_ptr<AssessmentSuite> make_protein_geometry_suite() {
    std::vector<std::shared_ptr<Assessment>> children = {
        std::make_shared<BondLengthAssessment>(),   std::make_shared<BondAngleAssessment>(),
        std::make_shared<ClashAssessment>(),        std::make_shared<ValenceAssessment>(),
        std::make_shared<RamachandranAssessment>(),
    };
    return std::make_shared<AssessmentSuite>("protein_geometry",
                                             "Bond lengths, bond angles, clashes, valence, and "
                                             "Ramachandran checks for protein structures.",
                                             std::move(children));
}

std::shared_ptr<AssessmentSuite> make_protein_health_suite(Severity completeness_severity) {
    MissingAtomOptions missing_atom_options;
    missing_atom_options.finding_severity = completeness_severity;
    ChainBreakOptions chain_break_options;
    chain_break_options.finding_severity = completeness_severity;
    std::vector<std::shared_ptr<Assessment>> children = {
        make_protein_geometry_suite(),
        std::make_shared<MissingAtomAssessment>(missing_atom_options),
        std::make_shared<AtomIntegrityAssessment>(),
        std::make_shared<ChainBreakAssessment>(chain_break_options),
        std::make_shared<PeptideOmegaAssessment>(),
        std::make_shared<CaChiralityAssessment>(),
        std::make_shared<CbetaDeviationAssessment>(),
        std::make_shared<BuriedUnsatisfiedHBondAssessment>(),
    };
    return std::make_shared<AssessmentSuite>(
        "protein_health",
        "Protein structure health: protein_geometry plus completeness, atom integrity, "
        "backbone checks, and buried polar atoms without hydrogen bonds.",
        std::move(children));
}

std::shared_ptr<AssessmentSuite> make_ligand_geometry_suite() {
    std::vector<std::shared_ptr<Assessment>> children = {
        std::make_shared<LigandBondLengthAssessment>(),
        std::make_shared<LigandPlanarityAssessment>(),
    };
    return std::make_shared<AssessmentSuite>("ligand_geometry",
                                             "Small-molecule geometry: bond lengths and planarity.",
                                             std::move(children));
}

} // namespace Vallis::StructureHealth
