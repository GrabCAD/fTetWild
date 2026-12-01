# Download Catch2 unit test framework
float_tetwild_download_catch2()
list(APPEND CMAKE_MODULE_PATH ${FLOAT_TETWILD_EXTERNAL}/Catch2/contrib)

# Add catch2
add_subdirectory(${FLOAT_TETWILD_EXTERNAL}/Catch2 catch2)

set(test_sources
	tests.cpp
	test_predicates.cpp
	test_table.cpp
	# test_subdivision.cpp
	# test_tree.cpp
    # test_envelope.cpp
)

add_executable(unit_tests ${test_sources})

foreach(source IN ITEMS ${test_sources})
    source_group("tests" FILES "${source}")
endforeach()

target_link_libraries(unit_tests PUBLIC FloatTetwild Catch2::Catch2WithMain warnings::all)
target_compile_definitions(unit_tests PRIVATE TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    TEST_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}")

# set(DATA_DIR "${THIRD_PARTY_DIR}/data/")
# target_compile_definitions(unit_tests PUBLIC -DDATA_DIR=\"${DATA_DIR}\")

if(FLOAT_TETWILD_WITH_SANITIZERS)
	add_sanitizers(unit_tests)
endif()

# Register tests
set(PARSE_CATCH_TESTS_ADD_TO_CONFIGURE_DEPENDS ON)
include(Catch)
catch_discover_tests(unit_tests)

add_test(NAME skip-download
    COMMAND ${CMAKE_COMMAND}
        "-DFLOAT_TETWILD_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/test_skip_download.cmake")

if(FLOAT_TETWILD_TOPLEVEL_PROJECT AND FLOAT_TETWILD_ENABLE_TBB)
    add_test(NAME single-thread-cli-repeat
        COMMAND ${CMAKE_COMMAND}
            "-DMESHER=$<TARGET_FILE:FloatTetwild_bin>"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/test_repeat_mesh.cmake")
endif()
