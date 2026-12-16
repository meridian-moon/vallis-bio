add_executable(vallis_bio_tests
    test_assessments_geometry.cpp
    test_buried_unsatisfied_hbonds.cpp
    test_ca_chirality.cpp
    test_cbeta_deviation.cpp
    test_chain_breaks.cpp
    test_context.cpp
    test_expected_atoms.cpp
    test_hbond_criteria.cpp
    test_index.cpp
    test_json.cpp
    test_missing_atoms.cpp
    test_peptide_omega.cpp
    test_polar_atoms.cpp
    test_protein_suite.cpp
    test_ramachandran.cpp
    test_reference_data.cpp
    test_sasa_reference.cpp
    test_targets.cpp
)

# Tests reach the checks' private headers under src/StructureHealth as well as
# the public API, and the shared helpers in tests/cpp.
target_include_directories(vallis_bio_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/StructureHealth
        ${CMAKE_CURRENT_SOURCE_DIR}/..
)

# VALLIS_BIO_CHECK_<CHECK> marks each compiled check, so a test that also runs
# another check (chain_breaks' MissingNitrogenIsNotABreak runs missing_atoms)
# is built only once that check's code is in the library.
set(_VALLIS_BIO_CHECK_DEFINITIONS)
foreach(_check IN LISTS VALLIS_BIO_CHECKS)
    string(TOUPPER "${_check}" _check_upper)
    list(APPEND _VALLIS_BIO_CHECK_DEFINITIONS "VALLIS_BIO_CHECK_${_check_upper}")
endforeach()

target_compile_definitions(vallis_bio_tests
    PRIVATE
        VALLIS_STRUCTUREHEALTH_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        ${_VALLIS_BIO_CHECK_DEFINITIONS}
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_bio_tests
    PRIVATE
        vallis_bio
        GTest::gtest_main
        nlohmann_json::nlohmann_json
)

gtest_discover_tests(vallis_bio_tests)
