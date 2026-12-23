cmake_minimum_required(VERSION 3.26)

if(POLICY CMP0144)
    cmake_policy(SET CMP0144 NEW)
endif()

project(vallis_bio VERSION 0.3.0 LANGUAGES CXX)

# VallisChem::vallis_chem carries no language requirement, so C++17 is set
# here rather than inherited from vallis-chem.
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Options
option(VALLIS_BIO_BUILD_TESTS "Build tests" ON)
option(VALLIS_BIO_BUILD_PYTHON "Build Python bindings" ON)
option(VALLIS_BIO_UNIVERSAL2 "Build universal2 binary for macOS" OFF)
option(VALLIS_BIO_USE_STABLE_ABI "Use Python stable ABI" ON)

if(APPLE AND VALLIS_BIO_UNIVERSAL2)
    set(CMAKE_OSX_ARCHITECTURES "x86_64;arm64" CACHE STRING "Build architectures" FORCE)
elseif(APPLE)
    unset(CMAKE_OSX_ARCHITECTURES CACHE)
endif()

if(APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "11.0" CACHE STRING "Minimum macOS version")
endif()

# Dependencies
include(FetchContent)

FetchContent_Declare(
    cmake_openeye
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.3.0
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(cmake_openeye)
list(APPEND CMAKE_MODULE_PATH "${cmake_openeye_SOURCE_DIR}")

# nlohmann/json is header-only. libvallis_bio links it for the annotation
# module's JSON parsing, and the tests parse to_json output with it. It is the
# version libvallis_chem keeps private, declared here, before
# add_subdirectory(tests), so the library and the tests share one copy.
FetchContent_Declare(
    nlohmann_json
    GIT_REPOSITORY https://github.com/nlohmann/json.git
    GIT_TAG v3.11.3
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(nlohmann_json)

# nanoflann is header-only and used only by the density module's internal
# kd-tree (src/density/detail/spatial_index.h), so libvallis_bio links it
# PRIVATE.
FetchContent_Declare(
    nanoflann
    GIT_REPOSITORY https://github.com/jlblancoc/nanoflann.git
    GIT_TAG v1.5.5
    GIT_SHALLOW TRUE
)

# nanoflann's examples and unit tests are not this project's to build or run.
# Its tests also register with this project's ctest, and their build step names
# no configuration, so under a multi-config generator a Release ctest run
# reports nanoflann's unit_tests_run as Not Run. nanoflann declares CMake 3.5,
# under which option() ignores a plain variable unless CMP0077 defaults to NEW.
set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
set(NANOFLANN_BUILD_EXAMPLES OFF)
set(NANOFLANN_BUILD_TESTS OFF)
# Under its CMake 3.5 policies, nanoflann's export(PACKAGE) would otherwise add
# this build tree to the user's package registry (~/.cmake/packages) on every
# configure.
set(CMAKE_EXPORT_NO_PACKAGE_REGISTRY ON)
FetchContent_MakeAvailable(nanoflann)

if(VALLIS_BIO_BUILD_PYTHON)
    find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
    # vallis-bio's modules %import vallis-chem's interfaces, so both
    # repositories need the same SWIG, and vallis-chem requires 4.4.1.
    find_package(SWIG 4.4.1)
    # The bindings need SWIG, and wheel builds force VALLIS_BIO_BUILD_PYTHON
    # ON, so a too-old SWIG would otherwise fail later with a less useful
    # error. Fail here, as vallis-chem does.
    if(NOT SWIG_FOUND)
        message(FATAL_ERROR
            "VALLIS_BIO_BUILD_PYTHON is ON but no suitable SWIG was found "
            "(4.4.1 or newer is required, the same as vallis-chem; SWIG 4.4.0, "
            "which Ubuntu 26.04 ships, is too old). Install a newer SWIG (pip "
            "install swig==4.5.1) and pass -DSWIG_EXECUTABLE=<path>, deleting "
            "CMakeCache.txt first if an older SWIG is cached, or configure "
            "with -DVALLIS_BIO_BUILD_PYTHON=OFF for a C++-only build.")
    endif()
else()
    # vallis-chem is found through its Python package, and FindOpenEyePython
    # needs an interpreter, so even a C++-only build needs one.
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
endif()

# vallis-chem ships its headers, SWIG interfaces and CMake config inside its
# Python package (the SDK), so the interpreter that will import vallis.bio is
# the one asked where vallis-chem lives. Building against any other copy would
# link a libvallis_chem that Python does not load.
execute_process(
    COMMAND "${Python3_EXECUTABLE}" -c "import vallis.chem as c; print(c.get_cmake_dir())"
    RESULT_VARIABLE _VALLIS_CHEM_IMPORT_RESULT
    OUTPUT_VARIABLE VALLIS_CHEM_CMAKE_DIR
    ERROR_VARIABLE _VALLIS_CHEM_IMPORT_ERROR
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_STRIP_TRAILING_WHITESPACE
)
if(NOT _VALLIS_CHEM_IMPORT_RESULT EQUAL 0)
    message(FATAL_ERROR
        "vallis.chem could not be imported by ${Python3_EXECUTABLE}:\n"
        "${_VALLIS_CHEM_IMPORT_ERROR}\n"
        "Install vallis-chem there (uv pip install --config-settings editable_mode=compat "
        "-e ../vallis-chem/python), or fix the error above.")
endif()

execute_process(
    COMMAND "${Python3_EXECUTABLE}" -c "import vallis.chem as c; print(c.get_library_dir())"
    OUTPUT_VARIABLE VALLIS_CHEM_LIBRARY_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY
)

# vallis-chem's config accepts only its own exact version. Asking the package
# for it, instead of writing it here, keeps a vallis-chem version bump from
# breaking this configure while still requiring the SDK to match the package
# Python imports.
execute_process(
    COMMAND "${Python3_EXECUTABLE}" -c "import vallis.chem as c; print(c.__version__)"
    OUTPUT_VARIABLE VALLIS_CHEM_PACKAGE_VERSION
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY
)

find_package(VallisChem ${VALLIS_CHEM_PACKAGE_VERSION} EXACT CONFIG
    PATHS "${VALLIS_CHEM_CMAKE_DIR}"
    NO_DEFAULT_PATH
)
if(NOT VallisChem_FOUND)
    message(FATAL_ERROR
        "vallis-chem's SDK in ${VALLIS_CHEM_CMAKE_DIR} does not provide VallisChem "
        "${VALLIS_CHEM_PACKAGE_VERSION}, the version vallis.chem reports from "
        "${Python3_EXECUTABLE}; rebuild vallis-chem (cmake --build) so its SDK "
        "matches the installed package")
endif()

# libvallis_bio shares libvallis_chem's process with the openeye-toolkits
# wheel that Python imports, so it must load the same shared OpenEye
# libraries: the wheel is required and OPENEYE_USE_SHARED (which
# FindOpenEyePython sets on POSIX) must end up ON.
find_package(OpenEyePython REQUIRED)
if(NOT OPENEYE_USE_SHARED)
    message(FATAL_ERROR
        "vallis-bio must link the shared OpenEye libraries from the "
        "openeye-toolkits wheel; install openeye-toolkits into Python3_EXECUTABLE")
endif()

find_package(OpenEye REQUIRED)

# OpenMP parallelizes the density module's structure-factor accumulation. It is
# optional: without it DensityCalculator runs the same loops serially.
find_package(OpenMP)

# Library
#
# The protein suites (suites.cpp) nest every check, so the library always
# builds all of them.
set(VALLIS_BIO_SOURCES
    src/health/assessments/bond_angles.cpp
    src/health/assessments/bond_lengths.cpp
    src/health/assessments/buried_unsatisfied_hbonds.cpp
    src/health/assessments/ca_chirality.cpp
    src/health/assessments/cbeta_deviation.cpp
    src/health/assessments/chain_breaks.cpp
    src/health/assessments/geometry_outliers.cpp
    src/health/assessments/metal_coordination.cpp
    src/health/assessments/metal_ligand_residues.cpp
    src/health/assessments/missing_atoms.cpp
    src/health/assessments/peptide_omega.cpp
    src/health/assessments/ramachandran.cpp
    src/health/data/engh_huber_2001.cpp
    src/health/data/metalcoord_reference.cpp
    src/health/data/protor_radii.cpp
    src/health/detail/peptide.cpp
    src/health/geometry/expected_atoms.cpp
    src/health/geometry/ideal_cbeta.cpp
    src/health/geometry/targets.cpp
    src/health/hbond/criteria.cpp
    src/health/hbond/polar_atoms.cpp
    src/health/metal/counted_ligands.cpp
    src/health/metal/linalg.cpp
    src/health/metal/motifs.cpp
    src/health/metal/polyhedra.cpp
    src/health/metal/sites.cpp
    src/health/suites.cpp
    src/annotation/feature_mapping.cpp
    src/annotation/uniprot_annotator.cpp
    src/annotation/uniprot_entry.cpp
    src/density/density_calculator.cpp
    src/density/map_ops.cpp
    src/density/metric.cpp
    src/density/residue.cpp
    src/density/result.cpp
    src/density/scattering_factors.cpp
    src/density/spatial_index.cpp
)

add_library(vallis_bio SHARED ${VALLIS_BIO_SOURCES})

# In a wheel, libvallis_bio and the extension sit in site-packages/vallis/bio/,
# beside vallis/chem/ and two levels below the openeye package. The editable
# copies in python/vallis/bio/ also get the absolute vallis-chem package
# directory after build (swig/CMakeLists.txt). On macOS the build-tree test
# executable finds libvallis_chem and OpenEye through CMake's build RPATH on
# itself, because dyld searches every LC_RPATH in the load chain. On Linux the
# test executable links with --no-as-needed to the same end
# (tests/cpp/health/CMakeLists.txt). CI's test-cpp-linux job builds
# and runs the tests this way on Ubuntu, whose GCC passes --as-needed by default.
if(APPLE)
    set(_VALLIS_BIO_ORIGIN "@loader_path")
else()
    set(_VALLIS_BIO_ORIGIN "$ORIGIN")
endif()
set(VALLIS_BIO_PACKAGE_RPATH
    "${_VALLIS_BIO_ORIGIN};${_VALLIS_BIO_ORIGIN}/../chem;${_VALLIS_BIO_ORIGIN}/../../openeye/libs/${OpenEyePython_PLATFORM}")

set_target_properties(vallis_bio PROPERTIES
    OUTPUT_NAME vallis_bio
    POSITION_INDEPENDENT_CODE ON
    INSTALL_NAME_DIR "@rpath"
    INSTALL_RPATH "${VALLIS_BIO_PACKAGE_RPATH}"
    BUILD_WITH_INSTALL_RPATH TRUE
    # Keeps an import library available on Windows, as for vallis_chem.
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

# The checks' private helpers (data/, geometry/, hbond/,
# assessments/geometry_outliers.h) are included relative to
# src/health, as they were in oehealth's src/. The annotation
# module's private headers are included relative to src/annotation, and the
# density module's (detail/...) relative to src/density.
target_include_directories(vallis_bio
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src/health
        ${CMAKE_CURRENT_SOURCE_DIR}/src/annotation
        ${CMAKE_CURRENT_SOURCE_DIR}/src/density
)

# PocketFFT is a vendored single header (third_party/pocketfft, BSD-3-Clause)
# rather than a fetched or system dependency: it has no releases to pin and the
# wheel builds run with FetchContent disconnected. It is PRIVATE because no
# public header names it.
#
# Multithreading is off because DensityCalculator only ever asks for one
# thread. The threaded build would add a process-wide thread pool, a
# pthread_atfork handler and a hardware_concurrency() call at load time --
# exactly the kind of global FFT state that made the previous FFTW dependency
# collide with the copy OpenEye statically embeds in liboegrid.
target_include_directories(vallis_bio
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/third_party/pocketfft)
target_compile_definitions(vallis_bio PRIVATE POCKETFFT_NO_MULTITHREADING)

target_include_directories(vallis_bio
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

# VallisChem::vallis_chem carries no OpenEye link dependency, and the protein
# sources include oechem.h and oebio.h themselves. The density sources use
# OESkewGrid, hence OEGrid.
target_link_libraries(vallis_bio
    PUBLIC
        VallisChem::vallis_chem
        OpenEye::OEChem
        OpenEye::OEBio
        OpenEye::OEGrid
    PRIVATE
        # Included only by .cpp files. The BUILD_INTERFACE wrappers keep the
        # header-only json and nanoflann targets out of the installed export
        # set.
        $<BUILD_INTERFACE:nlohmann_json::nlohmann_json>
        $<BUILD_INTERFACE:nanoflann::nanoflann>
)

if(OpenMP_CXX_FOUND)
    target_link_libraries(vallis_bio PRIVATE OpenMP::OpenMP_CXX)
    target_compile_definitions(vallis_bio PRIVATE VALLIS_BIO_USE_OPENMP)
endif()

# OpenEye pulls in windows.h, whose wingdi.h defines an ERROR macro that breaks
# Severity::ERROR and Status::ERROR where the checks name them after OpenEye's
# headers. NOGDI is PRIVATE so downstream targets keep GDI.
target_compile_definitions(vallis_bio PRIVATE $<$<PLATFORM_ID:Windows>:NOGDI>)

# Tests
if(VALLIS_BIO_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Python bindings
if(VALLIS_BIO_BUILD_PYTHON)
    add_subdirectory(swig)
endif()

# Install
install(TARGETS vallis_bio
    EXPORT vallis_bio-targets
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin
)

install(DIRECTORY include/vallis DESTINATION include)

install(EXPORT vallis_bio-targets
    FILE VallisBioTargets.cmake
    NAMESPACE VallisBio::
    DESTINATION lib/cmake/vallis_bio
)

# Wheel contents. The "python" component is all scikit-build-core installs
# (pyproject sets install.components), so the C++ development rules above stay
# out of the wheel. Targets come from install(TARGETS), never from the
# editable copies in python/vallis/bio, so stale editable artifacts cannot
# reach the wheel. Nothing installs libvallis_chem: it belongs to the
# vallis-chem wheel and is found through ../chem at runtime.
if(VALLIS_BIO_BUILD_PYTHON)
    install(TARGETS vallis_bio
        LIBRARY DESTINATION vallis/bio COMPONENT python
        RUNTIME DESTINATION vallis/bio COMPONENT python
        ARCHIVE DESTINATION lib COMPONENT devel
    )

    # Pure-Python sources, minus everything generated by the build. The proxy
    # and _build_info.py are installed from the build tree by swig/CMakeLists.txt.
    install(DIRECTORY python/vallis/bio/
        DESTINATION vallis/bio
        COMPONENT python
        FILES_MATCHING
        PATTERN "__pycache__" EXCLUDE
        PATTERN "_health.py" EXCLUDE
        PATTERN "_annotation.py" EXCLUDE
        PATTERN "_density.py" EXCLUDE
        PATTERN "_build_info.py" EXCLUDE
        PATTERN "*.py"
        PATTERN "py.typed"
    )
endif()
