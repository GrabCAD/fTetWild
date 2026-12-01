if(DEFINED TEST_DEPENDENCY OR TEST_FORWARD)
    list(APPEND CMAKE_MODULE_PATH "${FLOAT_TETWILD_SOURCE_DIR}/cmake")
    include(FloatTetwildDownloadExternal)
    if(TEST_FORWARD)
        function(download_project)
            cmake_parse_arguments(ARG "" "PROJ;GIT_TAG" "" ${ARGN})
            if(NOT ARG_PROJ STREQUAL "example")
                message(FATAL_ERROR "Dependency name was not forwarded")
            endif()
            set_property(GLOBAL APPEND PROPERTY test_forwarded_tags "${ARG_GIT_TAG}")
        endfunction()
        float_tetwild_download_project(example GIT_TAG first-pin)
        float_tetwild_download_project(example GIT_TAG changed-pin)
        get_property(tags GLOBAL PROPERTY test_forwarded_tags)
        if(NOT tags STREQUAL "first-pin;changed-pin")
            message(FATAL_ERROR "Dependency pins were not forwarded: ${tags}")
        endif()
        return()
    endif()
    set(FLOAT_TETWILD_SKIP_DOWNLOAD ON)
    float_tetwild_download_project("${TEST_DEPENDENCY}")
    return()
endif()

set(empty_root "${CMAKE_CURRENT_BINARY_DIR}/skip-download-test")
file(MAKE_DIRECTORY "${empty_root}/empty")

foreach(dependency missing empty)
    execute_process(
        COMMAND "${CMAKE_COMMAND}"
            "-DFLOAT_TETWILD_SOURCE_DIR=${FLOAT_TETWILD_SOURCE_DIR}"
            "-DFLOAT_TETWILD_EXTERNAL=${empty_root}"
            "-DTEST_DEPENDENCY=${dependency}"
            -P "${CMAKE_CURRENT_LIST_FILE}"
        RESULT_VARIABLE result
        ERROR_VARIABLE error)
    if(result EQUAL 0 OR NOT error MATCHES "Missing or empty dependency ${dependency}")
        message(FATAL_ERROR "Expected a missing dependency error for ${dependency}: ${error}")
    endif()
endforeach()

execute_process(
    COMMAND "${CMAKE_COMMAND}"
        "-DFLOAT_TETWILD_SOURCE_DIR=${FLOAT_TETWILD_SOURCE_DIR}"
        "-DFLOAT_TETWILD_EXTERNAL=${FLOAT_TETWILD_SOURCE_DIR}"
        -DTEST_DEPENDENCY=tests
        -P "${CMAKE_CURRENT_LIST_FILE}"
    RESULT_VARIABLE result
    ERROR_VARIABLE error)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "Existing dependency was rejected: ${error}")
endif()

execute_process(
    COMMAND "${CMAKE_COMMAND}"
        "-DFLOAT_TETWILD_SOURCE_DIR=${FLOAT_TETWILD_SOURCE_DIR}"
        -DTEST_FORWARD=ON
        -P "${CMAKE_CURRENT_LIST_FILE}"
    RESULT_VARIABLE result
    ERROR_VARIABLE error)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "Normal download arguments were not forwarded: ${error}")
endif()
