add_executable(vallis_bio_annotation_tests
    test_feature_mapping.cpp
    test_scaffold.cpp
    test_uniprot_annotator.cpp
    test_uniprot_entry.cpp
)

# Tests reach the module's private headers under src/annotation as well as
# the public API, and the shared helpers in tests/cpp.
target_include_directories(vallis_bio_annotation_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/annotation
        ${CMAKE_CURRENT_SOURCE_DIR}/..
)

target_compile_definitions(vallis_bio_annotation_tests
    PRIVATE
        VALLIS_BIO_ANNOTATION_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_bio_annotation_tests
    PRIVATE
        vallis_bio
        GTest::gtest_main
        nlohmann_json::nlohmann_json
)

# The same Linux link setup as vallis_bio_tests, for the same reason: the
# executable must keep libvallis_chem and OpenEye in its own NEEDED list so its
# build RUNPATH resolves them (tests/cpp/StructureHealth/CMakeLists.txt).
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_options(vallis_bio_annotation_tests PRIVATE "LINKER:--no-as-needed")
endif()

gtest_discover_tests(vallis_bio_annotation_tests)
