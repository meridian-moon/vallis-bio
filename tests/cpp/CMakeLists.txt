include(FetchContent)

FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.15.2
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(googletest)

# nlohmann_json::nlohmann_json, which the JSON tests use to parse to_json
# output, comes from the top-level CMakeLists.txt.

include(GoogleTest)

add_subdirectory(health)
add_subdirectory(annotation)
add_subdirectory(density)
