add_executable(vallis_bio_density_tests
    test_density_calculator_characterization.cpp
    test_density_score_result.cpp
    test_grid_io.cpp
    test_grid_ops.cpp
    test_grid_ops_characterization.cpp
    test_input_validation.cpp
    test_metric_analytic.cpp
    test_metric_characterization.cpp
    test_residue.cpp
    test_scattering_factors.cpp
    test_scoring_helpers.cpp
    test_spatial_index.cpp
)

# Tests reach the module's private headers under src/density (the Miller-index
# cases call detail::generate_miller_indices) as well as the public API, and
# the shared helpers beside them.
target_include_directories(vallis_bio_density_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src/density
        ${CMAKE_CURRENT_SOURCE_DIR}
)

target_compile_definitions(vallis_bio_density_tests
    PRIVATE
        VALLIS_DENSITY_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data/density"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(vallis_bio_density_tests
    PRIVATE
        vallis_bio
        GTest::gtest_main
)

# The same Linux link setup as vallis_bio_tests, for the same reason: the
# executable must keep libvallis_chem and OpenEye in its own NEEDED list so its
# build RUNPATH resolves them (tests/cpp/health/CMakeLists.txt).
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_options(vallis_bio_density_tests PRIVATE "LINKER:--no-as-needed")
endif()

# Standalone: prints pin_values.h. Deliberately not part of
# vallis_bio_density_tests and not registered with ctest -- it writes the
# golden file the tests read.
add_executable(vallis_bio_density_pin_generator generate_pins.cpp)
target_include_directories(vallis_bio_density_pin_generator
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(vallis_bio_density_pin_generator
    PRIVATE
        $<$<PLATFORM_ID:Windows>:NOGDI>
)
target_link_libraries(vallis_bio_density_pin_generator PRIVATE vallis_bio)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_options(vallis_bio_density_pin_generator PRIVATE "LINKER:--no-as-needed")
endif()

# A per-test timeout keeps a hung test from stalling ctest indefinitely: a
# deadlocked FFT is indistinguishable from a slow test. The slowest density
# test takes a few seconds in a Debug build.
gtest_discover_tests(vallis_bio_density_tests PROPERTIES TIMEOUT 60)
