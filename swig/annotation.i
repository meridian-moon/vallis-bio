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

// ============================================================================
// Wrapped API
// ============================================================================
// Struct members are returned by value, not as views into a parent that Python
// may collect first.
%feature("naturalvar", "1");

// Return by copy for the same reason, as vallis-chem's ANNOTATION_RETURN_COPY
// does: a reference into a temporary would dangle once Python collects it.
%define BIO_ANNOTATION_RETURN_COPY(TYPE)
%typemap(out) const TYPE& {
    $result = SWIG_NewPointerObj(new TYPE(*$1), $descriptor(TYPE*), SWIG_POINTER_OWN);
}
%enddef

// The typemaps must precede the %template lines below so vector element access
// (a const reference into the vector) copies as well.
BIO_ANNOTATION_RETURN_COPY(vallis::bio::annotation::UniProtEvidence)
BIO_ANNOTATION_RETURN_COPY(vallis::bio::annotation::UniProtFeature)
BIO_ANNOTATION_RETURN_COPY(vallis::bio::annotation::UniProtIsoform)
BIO_ANNOTATION_RETURN_COPY(std::vector<vallis::bio::annotation::UniProtEvidence>)
BIO_ANNOTATION_RETURN_COPY(std::vector<vallis::bio::annotation::UniProtFeature>)
BIO_ANNOTATION_RETURN_COPY(std::vector<vallis::bio::annotation::UniProtIsoform>)
BIO_ANNOTATION_RETURN_COPY(vallis::bio::annotation::UniProtAnnotatorOptions)
BIO_ANNOTATION_RETURN_COPY(vallis::bio::annotation::AlignedChain)
BIO_ANNOTATION_RETURN_COPY(vallis::bio::annotation::SkippedChain)
BIO_ANNOTATION_RETURN_COPY(vallis::bio::annotation::SkippedFeature)
BIO_ANNOTATION_RETURN_COPY(vallis::bio::annotation::UniProtAnnotationReport)
BIO_ANNOTATION_RETURN_COPY(std::vector<vallis::bio::annotation::AlignedChain>)
BIO_ANNOTATION_RETURN_COPY(std::vector<vallis::bio::annotation::SkippedChain>)
BIO_ANNOTATION_RETURN_COPY(std::vector<vallis::bio::annotation::SkippedFeature>)
// AnnotationResult::set is read as a copy, so it outlives the result. vallis-chem does not
// list AnnotationSet in its own copies, since nothing there returns one by reference.
BIO_ANNOTATION_RETURN_COPY(vallis::chem::annotation::AnnotationSet)

// ============================================================================
// UniProtKB entries
// ============================================================================
// std::vector<std::string> is vallis-chem's StringVector, from the %import.
%template(UniProtEvidenceVector) std::vector<vallis::bio::annotation::UniProtEvidence>;
%template(UniProtFeatureVector) std::vector<vallis::bio::annotation::UniProtFeature>;
%template(UniProtIsoformVector) std::vector<vallis::bio::annotation::UniProtIsoform>;

%include "vallis/bio/annotation/uniprot_entry.h"

// ============================================================================
// UniProtKB annotator
// ============================================================================
%template(AlignedChainVector) std::vector<vallis::bio::annotation::AlignedChain>;
%template(SkippedChainVector) std::vector<vallis::bio::annotation::SkippedChain>;
%template(SkippedFeatureVector) std::vector<vallis::bio::annotation::SkippedFeature>;

// Python spells the molecule overloads as one, Annotate(mol, canonical, isoform=None): SWIG maps
// None to a null pointer, which a reference parameter cannot take.
%ignore vallis::bio::annotation::UniProtAnnotator::Annotate(
    const OEChem::OEMolBase&, const UniProtEntry&) const;
%ignore vallis::bio::annotation::UniProtAnnotator::Annotate(
    const OEChem::OEMolBase&, const UniProtEntry&, const UniProtEntry&) const;
%extend vallis::bio::annotation::UniProtAnnotator {
    vallis::bio::annotation::AnnotationResult Annotate(
        const OEChem::OEMolBase& mol, const vallis::bio::annotation::UniProtEntry& canonical,
        const vallis::bio::annotation::UniProtEntry* isoform = nullptr) const {
        return isoform == nullptr ? $self->Annotate(mol, canonical)
                                  : $self->Annotate(mol, canonical, *isoform);
    }
}

%include "vallis/bio/annotation/uniprot_annotator.h"
