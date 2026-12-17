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
    test_metal_coordination.cpp
    test_metal_counted_ligands.cpp
    test_metal_ligand_residues.cpp
    test_metal_motifs.cpp
    test_metal_polyhedra.cpp
    test_metal_reference.cpp
    test_metal_sites.cpp
    test_metalcoord_reference.cpp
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

target_compile_definitions(vallis_bio_tests
    PRIVATE
        VALLIS_STRUCTUREHEALTH_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_bio_tests
    PRIVATE
        vallis_bio
        GTest::gtest_main
        nlohmann_json::nlohmann_json
)

# libvallis_bio is built with its install RPATH, so its RUNPATH holds only
# $ORIGIN-relative wheel entries, and the executable's DT_RUNPATH does not apply
# to libvallis_bio's own dependencies. The test binary must
# therefore keep libvallis_chem and OpenEye in its own NEEDED list so that its
# build RUNPATH resolves them; this also covers gtest_discover_tests, which runs
# the binary at build time. target_link_options precede the libraries on the
# link line, so this overrides a distribution default of --as-needed.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_options(vallis_bio_tests PRIVATE "LINKER:--no-as-needed")
endif()

gtest_discover_tests(vallis_bio_tests)
