// swig/StructureHealth.i
// SWIG interface file for the vallis.bio.StructureHealth Python bindings
%module(package="vallis.bio") _StructureHealth

%{
// The wrapper also names the imported MolHealth classes (in the shared_ptr
// casts SWIG emits for them), so it needs their full definitions.
#include "vallis/chem/MolHealth/MolHealth.h"
#include "vallis/bio/StructureHealth/StructureHealth.h"
#include <oechem.h>

#include <stdexcept>

using namespace Vallis::StructureHealth;
%}

// ============================================================================
// Support libraries, included before the %import
// ============================================================================
// SWIG reads each %include file once. MolHealth.i %includes these too, but
// under %import their %{ %} helper code would not be emitted into this
// wrapper, so they are included here first, in full.
%include "openeye_typemaps.i"
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_vector.i"
%include "std_shared_ptr.i"

// ============================================================================
// The MolHealth framework, from vallis-chem
// ============================================================================
// %import shares MolHealth's wrapped types instead of wrapping them again:
// the proxies subclass vallis.chem._MolHealth.Assessment, results are
// vallis.chem.MolHealth.AssessmentResult objects, and the shared_ptr casts
// registered here let chem's AssessmentSuite hold bio checks. Its %ignore
// directives, shared_ptr declarations and naturalvar feature carry over.
%import "MolHealth.i"

// ============================================================================
// Exception handling
// ============================================================================
// The same mapping as MolHealth: std::invalid_argument (bad options) becomes
// ValueError; every other C++ exception becomes RuntimeError.
%exception {
    try {
        $action
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

// ============================================================================
// Version macros
// ============================================================================
// SWIG does not follow the umbrella header's #include lines, so this wraps
// only its VALLIS_BIO_VERSION_* macros.
%include "vallis/bio/StructureHealth/StructureHealth.h"

// ============================================================================
// Wrapped API
// ============================================================================
// Each protein check is held by shared_ptr, like MolHealth's checks, so it
// can be a child of an AssessmentSuite.
%shared_ptr(Vallis::StructureHealth::BondLengthAssessment)
%shared_ptr(Vallis::StructureHealth::BondAngleAssessment)
%shared_ptr(Vallis::StructureHealth::RamachandranAssessment)
%shared_ptr(Vallis::StructureHealth::MissingAtomAssessment)
%shared_ptr(Vallis::StructureHealth::ChainBreakAssessment)
%shared_ptr(Vallis::StructureHealth::PeptideOmegaAssessment)
%shared_ptr(Vallis::StructureHealth::CaChiralityAssessment)
%shared_ptr(Vallis::StructureHealth::CbetaDeviationAssessment)
%shared_ptr(Vallis::StructureHealth::BuriedUnsatisfiedHBondAssessment)
%shared_ptr(Vallis::StructureHealth::MetalCoordinationAssessment)
%shared_ptr(Vallis::StructureHealth::MetalLigandResidueAssessment)

// MolHealth.i ignores Assessment::Assess, and the ignore reaches each
// override. With Assessment under %import, SWIG then takes the ignored
// override as missing and wraps the check as abstract, with no constructor
// (MolHealth's own checks, wrapped in full, are not affected). The checks
// are concrete in C++.
%feature("notabstract") Vallis::StructureHealth::BondLengthAssessment;
%feature("notabstract") Vallis::StructureHealth::BondAngleAssessment;
%feature("notabstract") Vallis::StructureHealth::RamachandranAssessment;
%feature("notabstract") Vallis::StructureHealth::MissingAtomAssessment;
%feature("notabstract") Vallis::StructureHealth::ChainBreakAssessment;
%feature("notabstract") Vallis::StructureHealth::PeptideOmegaAssessment;
%feature("notabstract") Vallis::StructureHealth::CaChiralityAssessment;
%feature("notabstract") Vallis::StructureHealth::CbetaDeviationAssessment;
%feature("notabstract") Vallis::StructureHealth::BuriedUnsatisfiedHBondAssessment;
%feature("notabstract") Vallis::StructureHealth::MetalCoordinationAssessment;
%feature("notabstract") Vallis::StructureHealth::MetalLigandResidueAssessment;

// Return options by copy: a reference into a temporary assessment would
// dangle once Python collects it.
%define STRUCTUREHEALTH_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::BondLengthOptions)
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::BondAngleOptions)
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::MissingAtomOptions)
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::ChainBreakOptions)
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::CbetaDeviationOptions)
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::BuriedUnsatisfiedHBondOptions)
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::MetalCoordinationOptions)
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::MetalLigandResidueOptions)

%include "vallis/bio/StructureHealth/assessments/bond_lengths.h"
%include "vallis/bio/StructureHealth/assessments/bond_angles.h"
%include "vallis/bio/StructureHealth/assessments/ramachandran.h"
%include "vallis/bio/StructureHealth/assessments/missing_atoms.h"
%include "vallis/bio/StructureHealth/assessments/chain_breaks.h"
%include "vallis/bio/StructureHealth/assessments/peptide_omega.h"
%include "vallis/bio/StructureHealth/assessments/ca_chirality.h"
%include "vallis/bio/StructureHealth/assessments/cbeta_deviation.h"
%include "vallis/bio/StructureHealth/assessments/buried_unsatisfied_hbonds.h"
%include "vallis/bio/StructureHealth/assessments/metal_coordination.h"
%include "vallis/bio/StructureHealth/assessments/metal_ligand_residues.h"
%include "vallis/bio/StructureHealth/suites.h"
