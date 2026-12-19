// swig/annotation.i
// SWIG interface file for the vallis.bio.annotation Python bindings
%module(package="vallis.bio") _annotation

%{
// The wrapper names vallis-chem's annotation classes wherever a wrapped
// function takes or returns one, so it needs their full definitions.
#include "vallis/bio/annotation.h"

#include <stdexcept>
%}

// ============================================================================
// Support libraries, included before the %import
// ============================================================================
// SWIG reads each %include file once. vallis-chem's annotation.i %includes
// these too, but under %import their %{ %} helper code would not be emitted
// into this wrapper, so they are included here first, in full.
%include "openeye_typemaps.i"
%include "std_string.i"
%include "stdint.i"
%include "exception.i"
%include "std_vector.i"
%include "std_pair.i"

// ============================================================================
// The annotation types, from vallis-chem
// ============================================================================
// %import shares vallis-chem's wrapped annotation types instead of wrapping
// them again: functions here take and return vallis.chem.annotation objects.
// This file has the same name as vallis-chem's, so SWIG runs with -I-
// (swig/CMakeLists.txt): otherwise it searches this file's own directory
// first, finds this file, and skips the %import silently.
%import "annotation.i"

// ============================================================================
// Exception handling
// ============================================================================
// The same mapping as vallis-chem's annotation module: std::invalid_argument
// becomes ValueError and std::out_of_range IndexError; every other C++
// exception becomes RuntimeError. The out_of_range handler precedes the
// generic one because it is also a std::exception.
%exception {
    try {
        $action
    } catch (const std::invalid_argument& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::out_of_range& e) {
        SWIG_exception(SWIG_IndexError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}
