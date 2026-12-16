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
// Each enabled protein check is held by shared_ptr, like MolHealth's checks,
// so it can be a child of an AssessmentSuite.
%shared_ptr(Vallis::StructureHealth::ChainBreakAssessment)

// MolHealth.i ignores Assessment::Assess, and the ignore reaches each
// override. With Assessment under %import, SWIG then takes the ignored
// override as missing and wraps the check as abstract, with no constructor
// (MolHealth's own checks, wrapped in full, are not affected). The checks
// are concrete in C++.
%feature("notabstract") Vallis::StructureHealth::ChainBreakAssessment;

// Return options by copy: a reference into a temporary assessment would
// dangle once Python collects it.
%define STRUCTUREHEALTH_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef
STRUCTUREHEALTH_RETURN_COPY(Vallis::StructureHealth::ChainBreakOptions)

%include "vallis/bio/StructureHealth/assessments/chain_breaks.h"

