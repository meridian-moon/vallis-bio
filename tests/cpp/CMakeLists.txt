include(FetchContent)

FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.15.2
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(googletest)

add_executable(vallisbio_tests
    test_vallisbio.cpp
)

target_link_libraries(vallisbio_tests
    PRIVATE
        vallisbio
        GTest::gtest_main
)

include(GoogleTest)
gtest_discover_tests(vallisbio_tests)
