#include "vallis/bio/StructureHealth/suites.h"
#include "vallis/chem/MolHealth/suite.h"

#include "vallis/bio/StructureHealth/assessments/bond_angles.h"
#include "vallis/bio/StructureHealth/assessments/bond_lengths.h"
#include "vallis/bio/StructureHealth/assessments/buried_unsatisfied_hbonds.h"
#include "vallis/bio/StructureHealth/assessments/ca_chirality.h"
#include "vallis/bio/StructureHealth/assessments/cbeta_deviation.h"
#include "vallis/bio/StructureHealth/assessments/chain_breaks.h"
#include "vallis/bio/StructureHealth/assessments/metal_coordination.h"
#include "vallis/bio/StructureHealth/assessments/metal_ligand_residues.h"
#include "vallis/bio/StructureHealth/assessments/missing_atoms.h"
#include "vallis/bio/StructureHealth/assessments/peptide_omega.h"
#include "vallis/bio/StructureHealth/assessments/ramachandran.h"
#include "vallis/chem/MolHealth/assessments/atom_integrity.h"
#include "vallis/chem/MolHealth/assessments/clashes.h"
#include "vallis/chem/MolHealth/assessments/valence.h"

#include <utility>

namespace Vallis::StructureHealth {

using namespace Vallis::MolHealth;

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
        std::make_shared<MetalCoordinationAssessment>(),
        std::make_shared<MetalLigandResidueAssessment>(),
    };
    return std::make_shared<AssessmentSuite>(
        "protein_health",
        "Protein structure health: protein_geometry plus completeness, atom integrity, "
        "backbone checks, buried polar atoms without hydrogen bonds, and metal coordination.",
        std::move(children));
}

} // namespace Vallis::StructureHealth
