include(OpenEyeSWIG)

openeye_add_swig_module(
    NAME vallisbio
    SWIG_FILE vallisbio.i
    LINK_LIBS vallisbio
    PYTHON_OUTPUT_DIR ${CMAKE_SOURCE_DIR}/python/vallisbio
    STABLE_ABI ${VALLISBIO_USE_STABLE_ABI}
    SWIG_FLAGS "-doxygen"
    EXPECTED_LIB_VARS
        OECHEM_LIBRARY OESYSTEM_LIBRARY OEPLATFORM_LIBRARY
        OEMATH_LIBRARY OEZSTD_LIBRARY
    INIT_PY ${CMAKE_SOURCE_DIR}/python/vallisbio/__init__.py
)
