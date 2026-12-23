// swig/density.i
// SWIG interface file for the vallis.bio.density Python bindings
%module(package="vallis.bio") _density

// C++ methods are PascalCase; Python sees them as snake_case, as it does the
// vallis.chem.grid classes density takes and returns.
%rename("%(undercase)s", %$isfunction, %$ismember) "";

%{
// The wrapper names the imported vallis-chem grid types (UnitCell, SymOp and
// the grid exceptions), so it needs their full definitions.
#include "vallis/chem/grid.h"
#include "vallis/bio/density.h"
#include <oechem.h>
#include <oegrid.h>

#include <map>
#include <string>
#include <vector>

/* Python exception objects, set on the first %init. Module-level statics: the
   interpreter owns the references for the life of the process.

   Sharing one set of classes across every interpreter makes this module unsafe
   under subinterpreters. That is a known, deliberate constraint, and these
   statics are only one reason for it -- the library also links OpenEye and
   OpenMP, neither of which is subinterpreter-safe either.

   The first two are this module's own classes. The other three are
   vallis.chem.grid's: density code throws the C++ grid exceptions, and they
   must reach Python as the classes vallis.chem.grid exports, not as look-alikes
   defined here. vallis-chem's grid.i names its own statics in its %exception,
   and those exist only in _grid_ext, which is why this file keeps its own
   references and its own %exception. */
static PyObject* g_density_base_error = NULL;
static PyObject* g_structure_error = NULL;
static PyObject* g_grid_error = NULL;
static PyObject* g_cell_error = NULL;
static PyObject* g_symop_error = NULL;

/* Create one exception class, or reuse the cached one, then bind it on the
   module being executed. Returns 0 on success, or -1 with a Python error
   already set.

   The NULL check is load-bearing rather than defensive. SWIG emits %init into
   a Py_mod_exec slot and gives the generated PyModuleDef an m_size of 0, so
   the slot can run more than once per process -- dropping the density keys
   from sys.modules and importing again is enough. Minting a fresh class on the
   second run would leave every earlier importer holding a superseded object,
   and the class %exception raises would no longer be the one their `except`
   clause names. Reusing the cached object is what keeps those identical, and
   what keeps StructureError sharing one Error base.

   PyModule_AddObjectRef does not steal, so the module takes its own reference
   and the static keeps the one PyErr_NewException returned -- %exception
   dereferences that static long after %init has returned. */
static int vallis_density_add_exception(PyObject* module, const char* qualified_name,
                                        const char* attribute_name, PyObject* base,
                                        PyObject** slot) {
    if (*slot == NULL) {
        /* The static keeps this reference for the life of the process; it is
           never released, because %exception dereferences it from arbitrary
           wrapper functions with no teardown hook to coordinate with. */
        *slot = PyErr_NewException(qualified_name, base, NULL);
        if (*slot == NULL) {
            return -1;
        }
    }
    return PyModule_AddObjectRef(module, attribute_name, *slot) < 0 ? -1 : 0;
}

/* Keep a reference to one of vallis.chem.grid's exception classes. Returns 0
   on success, or -1 with a Python error already set.

   Cached once, like the classes above: _grid_ext reuses its own classes across
   re-imports, so the object fetched first stays the one vallis.chem.grid
   exports. The reference is never released, for the reason given above. */
static int vallis_density_cache_grid_exception(PyObject* grid_module, const char* name,
                                               PyObject** slot) {
    if (*slot != NULL) {
        return 0;
    }
    PyObject* error_class = PyObject_GetAttrString(grid_module, name);
    if (error_class == NULL) {
        return -1;
    }
    /* PyErr_SetString needs an exception class; anything else would surface
       as a confusing failure at the first raise, far from its cause. */
    if (!PyExceptionClass_Check(error_class)) {
        Py_DECREF(error_class);
        PyErr_Format(PyExc_TypeError, "vallis.chem.grid.%s is not an exception class", name);
        return -1;
    }
    *slot = error_class;
    return 0;
}
%}

%init %{
    /* SWIG emits this block into SWIG_mod_exec, a Py_mod_exec slot returning
       int -- 0 for success, -1 for failure. Returning NULL here would be 0,
       i.e. a successful import with NULL exception statics. */
    if (vallis_density_add_exception(m, "vallis.bio.density.Error", "Error", NULL,
                                     &g_density_base_error) < 0) {
        return -1;
    }
    if (vallis_density_add_exception(m, "vallis.bio.density.StructureError", "StructureError",
                                     g_density_base_error, &g_structure_error) < 0) {
        return -1;
    }
    {
        /* Importing the package rather than vallis.chem._grid_ext keeps this
           on the same path a caller takes, so the package's runtime
           preparation has run before its extension loads. */
        PyObject* grid_module = PyImport_ImportModule("vallis.chem.grid");
        if (grid_module == NULL) {
            return -1;
        }
        int status = 0;
        if (vallis_density_cache_grid_exception(grid_module, "GridError", &g_grid_error) < 0 ||
            vallis_density_cache_grid_exception(grid_module, "CellError", &g_cell_error) < 0 ||
            vallis_density_cache_grid_exception(grid_module, "SymOpError", &g_symop_error) < 0) {
            status = -1;
        }
        Py_DECREF(grid_module);
        if (status < 0) {
            return -1;
        }
    }
%}

// ============================================================================
// Support libraries, included before the %import
// ============================================================================
// SWIG reads each %include file once. vallis-chem's grid.i %includes these
// too, but under %import their %{ %} helper code would not be emitted into
// this wrapper, so they are included here first, in full. openeye_typemaps.i
// in particular must be %included: its OESkewGrid out typemap draws on a
// %fragment that only an %include emits.
%include "openeye_typemaps.i"
%include "std_string.i"
%include "std_vector.i"
%include "std_map.i"
%include "std_array.i"
%include "stdint.i"
%include "exception.i"

// ============================================================================
// The grid types, from vallis-chem
// ============================================================================
// %import shares vallis-chem's wrapped grid types instead of wrapping them
// again: DensityCalculator takes vallis.chem.grid.UnitCell and SymOpVector
// objects. Its undercase rename and its MapOp and OriginSource typemaps carry
// over; its %exception is replaced below.
%import "grid.i"

// ============================================================================
// Exception handling
// ============================================================================
// maptitude's mapping: StructureError becomes this module's class, the three
// grid exceptions become vallis.chem.grid's classes, and every other C++
// exception, std::invalid_argument from an option setter included, becomes
// RuntimeError.
%exception {
    try {
        $action
    } catch (const vallis::bio::density::StructureError& e) {
        PyErr_SetString(g_structure_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::grid::GridError& e) {
        PyErr_SetString(g_grid_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::grid::SymOpError& e) {
        PyErr_SetString(g_symop_error, e.what());
        SWIG_fail;
    } catch (const vallis::chem::grid::CellError& e) {
        PyErr_SetString(g_cell_error, e.what());
        SWIG_fail;
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

%pythoncode %{
# The exception classes are created in the extension module's init function.
# SWIG's proxy module does not mirror arbitrary extension attributes, so alias
# them here; vallis/bio/density/__init__.py re-exports from this module.
Error = _density_ext.Error
StructureError = _density_ext.StructureError
%}

// ============================================================================
// Unwrapped API
// ============================================================================
// The Python surface is maptitude 0.6.5's: these are the C++ checks, limits and
// helpers its Python module never exposed.
// StructureError is the Python class created in %init, not a proxy class.
%ignore vallis::bio::density::StructureError;
%ignore vallis::bio::density::require_usable_resolution;
%ignore vallis::bio::density::detail::RequireDeclaredAtomRadius;
%ignore vallis::bio::density::detail::RequirePositiveFinite;
%ignore vallis::bio::density::detail::RequireAtMost;
%ignore vallis::bio::density::detail::RequireDeclaredRadialSampling;
%ignore vallis::bio::density::MIN_RADIAL_STEP;
%ignore vallis::bio::density::MAX_RADIUS_LIMIT;
%ignore vallis::bio::density::MAX_SHELLS;
%ignore vallis::bio::density::MAX_NUM_POINTS;
%ignore vallis::bio::density::MAX_TOTAL_SAMPLES;
%ignore vallis::bio::density::MAX_SCALE_SHELLS;
%ignore vallis::bio::density::MAX_MILLER_BOX_POINTS;
%ignore vallis::bio::density::MAX_FFT_GRID_POINTS;
%ignore vallis::bio::density::PAD_INTERVAL_COUNT_TOL;
// DensityCalculator is non-copyable; Python constructs it from a cell and
// operators only.
%ignore vallis::bio::density::DensityCalculator::DensityCalculator(DensityCalculator&&);
%ignore vallis::bio::density::DensityCalculator::operator=;
// The table goes to Python as a vector through the helper below.
%ignore vallis::bio::density::get_scattering_factor_table;
// The hash specialization serves C++ unordered containers; Python hashes
// Residue through the __hash__ below. SWIG reads a specialization only of a
// template it has seen, so the primary template is declared for it.
%ignore std::hash<vallis::bio::density::Residue>;
namespace std {
template <class T> struct hash;
}

// ============================================================================
// Container types
// ============================================================================
// Declared before the templates, so the element types exist when SWIG
// instantiates them.
namespace vallis::bio::density {
struct Residue;
struct ScatteringFactorEntry;
}

%template(ResidueDoubleMap) std::map<vallis::bio::density::Residue, double>;
%template(UIntDoubleMap) std::map<unsigned int, double>;

// ============================================================================
// Wrapped API
// ============================================================================
%include "vallis/bio/density/scattering_factors.h"
%include "vallis/bio/density/residue.h"
%include "vallis/bio/density/options.h"
%include "vallis/bio/density/result.h"
%include "vallis/bio/density/error.h"
%include "vallis/bio/density/density_calculator.h"
%include "vallis/bio/density/map_ops.h"
%include "vallis/bio/density/metric.h"

// get_scattering_factor_table returns a pointer and fills a count, which SWIG
// cannot hand to Python as a sequence; the package's
// get_scattering_factor_table() wraps this helper.
%inline %{
namespace vallis::bio::density {
std::vector<vallis::bio::density::ScatteringFactorEntry> _get_scattering_factor_table_vec() {
    size_t count = 0;
    const ScatteringFactorEntry* table = get_scattering_factor_table(count);
    return std::vector<ScatteringFactorEntry>(table, table + count);
}
}
%}

%template(ScatteringFactorEntryVector) std::vector<vallis::bio::density::ScatteringFactorEntry>;

// ============================================================================
// Python extensions for Residue
// ============================================================================
%extend vallis::bio::density::Residue {
%pythoncode %{
def __repr__(self):
    return f"Residue('{self.to_string()}')"

def __str__(self):
    return self.to_string()

def __hash__(self):
    return hash((self.name, self.number, self.chain, self.insert_code))
%}
}

// ============================================================================
// Python extensions for DensityScoreResult
// ============================================================================
%extend vallis::bio::density::DensityScoreResult {
%pythoncode %{
def __repr__(self):
    return self.to_string()
%}
}

// ============================================================================
// Python properties for the options classes
// ============================================================================
%extend vallis::bio::density::QScoreOptions {
%pythoncode %{
sigma = property(get_sigma, set_sigma)
radial_step = property(get_radial_step, set_radial_step)
max_radius = property(get_max_radius, set_max_radius)
num_points = property(get_num_points, set_num_points)
normalize_map = property(get_normalize_map, set_normalize_map)
isolate_points = property(get_isolate_points, set_isolate_points)
radial_sampling = property(get_radial_sampling, set_radial_sampling)
%}
}

%extend vallis::bio::density::RsccOptions {
%pythoncode %{
atom_radius_method = property(get_atom_radius_method, set_atom_radius_method)
fixed_atom_radius = property(get_fixed_atom_radius, set_fixed_atom_radius)
atom_radius_scaling = property(get_atom_radius_scaling, set_atom_radius_scaling)
%}
}

%extend vallis::bio::density::RsrOptions {
%pythoncode %{
atom_radius_method = property(get_atom_radius_method, set_atom_radius_method)
fixed_atom_radius = property(get_fixed_atom_radius, set_fixed_atom_radius)
atom_radius_scaling = property(get_atom_radius_scaling, set_atom_radius_scaling)
%}
}

%extend vallis::bio::density::CoverageOptions {
%pythoncode %{
sigma = property(get_sigma, set_sigma)
%}
}
