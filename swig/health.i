// swig/health.i
// SWIG interface file for the vallis.bio.health Python bindings
%module(package="vallis.bio") _health

// C++ methods are PascalCase; Python sees them as snake_case, as it does
// the vallis.chem.health classes these checks subclass.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
// The wrapper also names the imported vallis-chem health classes (in the
// shared_ptr casts SWIG emits for them), so it needs their full definitions.
#include "vallis/chem/health.h"
#include "vallis/bio/health.h"
#include <oechem.h>

#include <stdexcept>

using namespace vallis::bio::health;
%}

// ============================================================================
// Support libraries, included before the %import
// ============================================================================
// SWIG reads each %include file once. vallis-chem's health.i %includes these
// too, but under %import their %{ %} helper code would not be emitted into
// this wrapper, so they are included here first, in full.
%include "openeye_typemaps.i"
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_vector.i"
%include "std_shared_ptr.i"

// ============================================================================
// The health framework, from vallis-chem
// ============================================================================
// %import shares vallis-chem's wrapped health types instead of wrapping them
// again: the proxies subclass vallis.chem._health.Assessment, results are
// vallis.chem.health.Result objects, and the shared_ptr casts registered here
// let chem's Suite hold bio checks. Its %ignore directives, shared_ptr
// declarations, undercase rename and naturalvar feature carry over. This file
// has the same name; swig/CMakeLists.txt passes -I- so the %import finds
// vallis-chem's file rather than this one.
%import "health.i"

// ============================================================================
// Exception handling
// ============================================================================
// The same mapping as vallis-chem: std::invalid_argument (bad options) becomes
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
%include "vallis/bio/health.h"

// ============================================================================
// Wrapped API
// ============================================================================
// Each protein check is held by shared_ptr, like vallis-chem's checks, so it
// can be a child of a Suite.
%shared_ptr(vallis::bio::health::BondLengthAssessment)
%shared_ptr(vallis::bio::health::BondAngleAssessment)
%shared_ptr(vallis::bio::health::RamachandranAssessment)
%shared_ptr(vallis::bio::health::MissingAtomAssessment)
%shared_ptr(vallis::bio::health::ChainBreakAssessment)
%shared_ptr(vallis::bio::health::PeptideOmegaAssessment)
%shared_ptr(vallis::bio::health::CaChiralityAssessment)
%shared_ptr(vallis::bio::health::CbetaDeviationAssessment)
%shared_ptr(vallis::bio::health::BuriedUnsatisfiedHBondAssessment)
%shared_ptr(vallis::bio::health::MetalCoordinationAssessment)
%shared_ptr(vallis::bio::health::MetalLigandResidueAssessment)

// vallis-chem's health.i ignores Assessment::Assess, and the ignore reaches
// each override. With Assessment under %import, SWIG then takes the ignored
// override as missing and wraps the check as abstract, with no constructor
// (vallis-chem's own checks, wrapped in full, are not affected). The checks
// are concrete in C++.
%feature("notabstract") vallis::bio::health::BondLengthAssessment;
%feature("notabstract") vallis::bio::health::BondAngleAssessment;
%feature("notabstract") vallis::bio::health::RamachandranAssessment;
%feature("notabstract") vallis::bio::health::MissingAtomAssessment;
%feature("notabstract") vallis::bio::health::ChainBreakAssessment;
%feature("notabstract") vallis::bio::health::PeptideOmegaAssessment;
%feature("notabstract") vallis::bio::health::CaChiralityAssessment;
%feature("notabstract") vallis::bio::health::CbetaDeviationAssessment;
%feature("notabstract") vallis::bio::health::BuriedUnsatisfiedHBondAssessment;
%feature("notabstract") vallis::bio::health::MetalCoordinationAssessment;
%feature("notabstract") vallis::bio::health::MetalLigandResidueAssessment;

// Return options by copy: a reference into a temporary assessment would
// dangle once Python collects it.
%define VALLIS_BIO_HEALTH_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
VALLIS_BIO_HEALTH_RETURN_COPY(vallis::bio::health::BondLengthOptions)
VALLIS_BIO_HEALTH_RETURN_COPY(vallis::bio::health::BondAngleOptions)
VALLIS_BIO_HEALTH_RETURN_COPY(vallis::bio::health::MissingAtomOptions)
VALLIS_BIO_HEALTH_RETURN_COPY(vallis::bio::health::ChainBreakOptions)
VALLIS_BIO_HEALTH_RETURN_COPY(vallis::bio::health::CbetaDeviationOptions)
VALLIS_BIO_HEALTH_RETURN_COPY(vallis::bio::health::BuriedUnsatisfiedHBondOptions)
VALLIS_BIO_HEALTH_RETURN_COPY(vallis::bio::health::MetalCoordinationOptions)
VALLIS_BIO_HEALTH_RETURN_COPY(vallis::bio::health::MetalLigandResidueOptions)

%include "vallis/bio/health/assessments/bond_lengths.h"
%include "vallis/bio/health/assessments/bond_angles.h"
%include "vallis/bio/health/assessments/ramachandran.h"
%include "vallis/bio/health/assessments/missing_atoms.h"
%include "vallis/bio/health/assessments/chain_breaks.h"
%include "vallis/bio/health/assessments/peptide_omega.h"
%include "vallis/bio/health/assessments/ca_chirality.h"
%include "vallis/bio/health/assessments/cbeta_deviation.h"
%include "vallis/bio/health/assessments/buried_unsatisfied_hbonds.h"
%include "vallis/bio/health/assessments/metal_coordination.h"
%include "vallis/bio/health/assessments/metal_ligand_residues.h"
%include "vallis/bio/health/suites.h"
