# Only the tests of checks in VALLIS_BIO_CHECKS are compiled; the other test
# files are renamed but wait for their checks (Task 17 of the vallis migration).
add_executable(vallis_bio_tests
    test_chain_breaks.cpp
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
)

gtest_discover_tests(vallis_bio_tests)
