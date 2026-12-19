include(OpenEyeSWIG)

# Ask SWIG for the files the .i includes and imports, so editing a public
# header or one of vallis-chem's interfaces regenerates the wrapper.
set(SWIG_USE_SWIG_DEPENDENCIES TRUE)

# The extension, libvallis_bio and _build_info.py land here. libvallis_chem is
# not copied: VallisChem::vallis_chem is an imported target, so
# openeye_add_swig_module copies only vallis_bio, and the process loads the
# one libvallis_chem that vallis.chem ships.
set(VALLIS_BIO_PYTHON_OUTPUT_DIR "${CMAKE_SOURCE_DIR}/python/vallis/bio")
# A wheel build installs from the build tree and must not overwrite the
# checkout's editable copies with binaries whose RPATHs point into the build
# environment, which leaves the checkout importing two libvallis_chem images.
# Redirecting cmake-openeye's post-build copies keeps them in the build tree.
if(SKBUILD)
    set(VALLIS_BIO_PYTHON_OUTPUT_DIR "${CMAKE_CURRENT_BINARY_DIR}/editable")
endif()

# StructureHealth.i %imports MolHealth.i and annotation.i %imports
# vallis-chem's annotation.i, which %include vallis-chem's headers.
# cmake-openeye passes only SWIG_FLAGS to SWIG (target include directories
# reach the C++ compiler, not SWIG), so both SDK directories are named here.
# VallisChemConfig.cmake gives the same directories as
# vallis.chem.get_swig_dir() and get_include(), without another interpreter
# run.
get_target_property(_VALLIS_CHEM_INCLUDE_DIR VallisChem::vallis_chem
    INTERFACE_INCLUDE_DIRECTORIES)

# The union oeio and oehealth used, as in vallis-chem: the extension's
# dependency chain reaches every OpenEye library libvallis_chem links.
set(VALLIS_BIO_EXPECTED_LIB_VARS
    OECHEM_LIBRARY OESYSTEM_LIBRARY OEPLATFORM_LIBRARY
    OEMATH_LIBRARY OEZSTD_LIBRARY OEBIO_LIBRARY OEGRID_LIBRARY
    OEQUACPAC_LIBRARY OESZYBKI_LIBRARY OEMMFF_LIBRARY OEFF_LIBRARY
    OESMIRNOFF_LIBRARY OEAMBER_LIBRARY OEAM1BCC_LIBRARY OEAM1_LIBRARY
    OEMOLPOTENTIAL_LIBRARY OEOPT_LIBRARY
)

# Module naming, as in vallis-chem: StructureHealth.i declares
# %module(package="vallis.bio") _StructureHealth, and the compiled extension
# is _StructureHealth_ext, because SWIG's default low-level name,
# __StructureHealth, is name-mangled inside the proxy's class bodies. NAME
# _StructureHealth keeps the target name _StructureHealth_python and the
# proxy name _StructureHealth.py; -interface fixes the extension name the
# proxy imports, and OUTPUT_NAME must match it, since the extension's init
# function is PyInit_<interface>.
openeye_add_swig_module(
    NAME _StructureHealth
    SWIG_FILE StructureHealth.i
    LINK_LIBS vallis_bio VallisChem::vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_BIO_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_BIO_USE_STABLE_ABI}
    SWIG_FLAGS "-doxygen" "-interface" "_StructureHealth_ext"
        "-I${VallisChem_SWIG_DIR}" "-I${_VALLIS_CHEM_INCLUDE_DIR}"
        "-I${CMAKE_SOURCE_DIR}/include"
    EXPECTED_LIB_VARS ${VALLIS_BIO_EXPECTED_LIB_VARS}
    # windows.h, reached through OpenEye's headers, pulls in wingdi.h, whose
    # ERROR macro breaks the wrapper's uses of Severity::ERROR. NOGDI keeps
    # wingdi.h out, as for vallis_bio.
    COMPILE_DEFS $<$<PLATFORM_ID:Windows>:NOGDI>
)
# openeye_add_swig_module assumes the extension sits directly in
# site-packages/<pkg>/; it sits in site-packages/vallis/bio/, so the wheel
# RPATH is the one libvallis_bio uses (top-level CMakeLists.txt).
set_target_properties(_StructureHealth_python PROPERTIES
    OUTPUT_NAME _StructureHealth_ext
    INSTALL_RPATH "${VALLIS_BIO_PACKAGE_RPATH}"
)

# annotation.i %imports vallis-chem's annotation.i, a file of the same name.
# SWIG searches the directory of the file being processed before the -I
# directories, so the %import would find vallis-bio's own annotation.i and
# skip it as already read, leaving the module without vallis-chem's types and
# its proxy without `import vallis.chem._annotation`. -I- turns that directory
# search off; nothing in vallis-bio's swig/ is meant to be found by it.
openeye_add_swig_module(
    NAME _annotation
    SWIG_FILE annotation.i
    LINK_LIBS vallis_bio VallisChem::vallis_chem
    PYTHON_OUTPUT_DIR ${VALLIS_BIO_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${VALLIS_BIO_USE_STABLE_ABI}
    SWIG_FLAGS "-doxygen" "-interface" "_annotation_ext" "-I-"
        "-I${VallisChem_SWIG_DIR}" "-I${_VALLIS_CHEM_INCLUDE_DIR}"
        "-I${CMAKE_SOURCE_DIR}/include"
    EXPECTED_LIB_VARS ${VALLIS_BIO_EXPECTED_LIB_VARS}
    COMPILE_DEFS $<$<PLATFORM_ID:Windows>:NOGDI>
)
set_target_properties(_annotation_python PROPERTIES
    OUTPUT_NAME _annotation_ext
    INSTALL_RPATH "${VALLIS_BIO_PACKAGE_RPATH}"
)

# Every extension target copies libvallis_bio into the output directory after
# it links, and the editable step below then adds an RPATH to that copy.
# install_name_tool fails on an RPATH the file already has, so two targets
# working on the copy at once in a parallel build could break each other.
# Building the extensions one after another keeps each copy-then-add pair
# together.
add_dependencies(_annotation_python _StructureHealth_python)

# Editable development: vallis.chem is not beside vallis/bio/ but in the
# vallis-chem checkout, so the copies Python loads also search the absolute
# vallis.chem.get_library_dir(). The build-tree binaries keep the wheel RPATH
# only. cmake-openeye's own step has already added the absolute OpenEye
# directory to the extension copy.
# Under SKBUILD the copies are build-tree scratch, so no editable RPATH.
if(NOT SKBUILD)
    if(APPLE)
        find_program(INSTALL_NAME_TOOL install_name_tool)
        set(_VALLIS_BIO_RPATH_TOOL "${INSTALL_NAME_TOOL}")
    elseif(UNIX)
        find_program(PATCHELF patchelf)
        set(_VALLIS_BIO_RPATH_TOOL "${PATCHELF}")
    endif()
    # A missing tool only breaks importing from the checkout, not a wheel build,
    # so it is reported rather than fatal (cmake-openeye treats it the same way).
    if(UNIX AND NOT _VALLIS_BIO_RPATH_TOOL)
        message(STATUS "vallis-bio: no install_name_tool/patchelf; the editable "
            "copies in ${VALLIS_BIO_PYTHON_OUTPUT_DIR} will not find libvallis_chem")
    endif()
    # Each target's step covers its extension and the libvallis_bio copy it
    # has just made.
    foreach(_target IN ITEMS _StructureHealth_python _annotation_python)
        foreach(_copy IN ITEMS
                "${VALLIS_BIO_PYTHON_OUTPUT_DIR}/$<TARGET_FILE_NAME:${_target}>"
                "${VALLIS_BIO_PYTHON_OUTPUT_DIR}/$<TARGET_FILE_NAME:vallis_bio>")
            if(APPLE AND _VALLIS_BIO_RPATH_TOOL)
                # install_name_tool warns when it invalidates a full ad hoc
                # signature, such as the one cmake-openeye's step puts on the
                # extension (it stays quiet on a linker-signed file). Removing
                # the signature first leaves nothing to invalidate, so the
                # warning goes away; the file is then re-signed ad hoc, which
                # arm64 requires before dyld loads it.
                add_custom_command(TARGET ${_target} POST_BUILD
                    COMMAND codesign --remove-signature "${_copy}"
                    COMMAND ${_VALLIS_BIO_RPATH_TOOL} -add_rpath "${VALLIS_CHEM_LIBRARY_DIR}" "${_copy}"
                    COMMAND codesign -f -s - "${_copy}"
                    COMMENT "Adding the vallis-chem RPATH for editable development"
                    VERBATIM
                )
            elseif(UNIX AND _VALLIS_BIO_RPATH_TOOL)
                add_custom_command(TARGET ${_target} POST_BUILD
                    COMMAND ${_VALLIS_BIO_RPATH_TOOL} --add-rpath "${VALLIS_CHEM_LIBRARY_DIR}" "${_copy}"
                    COMMENT "Adding the vallis-chem RPATH for editable development"
                    VERBATIM
                )
            endif()
        endforeach()
    endforeach()
endif()

# Wheel contents. The proxy is installed from the build tree under its final
# name; the editable copies in python/vallis/bio are not used.
install(TARGETS _StructureHealth_python _annotation_python
    LIBRARY DESTINATION vallis/bio COMPONENT python
    RUNTIME DESTINATION vallis/bio COMPONENT python
)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/__StructureHealth.py"
    DESTINATION vallis/bio
    RENAME "_StructureHealth.py"
    COMPONENT python
)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/__annotation.py"
    DESTINATION vallis/bio
    RENAME "_annotation.py"
    COMPONENT python
)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/_build_info.py"
    DESTINATION vallis/bio
    COMPONENT python
)
