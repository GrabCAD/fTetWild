set(test_dir "${CMAKE_CURRENT_BINARY_DIR}/repeat-mesh-test")
file(MAKE_DIRECTORY "${test_dir}")
set(input "${test_dir}/input.off")
file(WRITE "${input}" "OFF\n4 4 0\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n3 0 2 1\n3 0 1 3\n3 0 3 2\n3 1 2 3\n")

execute_process(
    COMMAND "${MESHER}" -i "${input}" --epsr-tags "${input}"
    RESULT_VARIABLE removed_result OUTPUT_VARIABLE removed_stdout ERROR_VARIABLE removed_stderr)
if("${removed_result}" STREQUAL "0" OR NOT "${removed_stdout}${removed_stderr}" MATCHES "--epsr-tags")
    message(FATAL_ERROR "Mesher did not reject the removed exact-envelope option:\n${removed_stdout}\n${removed_stderr}")
endif()

execute_process(
    COMMAND "${MESHER}" -i "${input}" --max-threads 0
    RESULT_VARIABLE invalid_result OUTPUT_VARIABLE invalid_stdout ERROR_VARIABLE invalid_stderr)
if("${invalid_result}" STREQUAL "0" OR NOT invalid_stderr MATCHES "--max-threads")
    message(FATAL_ERROR "Mesher did not reject a zero thread limit:\n${invalid_stdout}\n${invalid_stderr}")
endif()

foreach(run 1 2)
    set(output "${test_dir}/output-${run}.msh")
    file(REMOVE "${output}" "${output}_.csv")
    execute_process(
        COMMAND "${MESHER}" -i "${input}" -o "${output}"
            --max-threads 1 --max-its 0 --no-binary --use-input-for-wn
        RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
    if(NOT "${result}" STREQUAL "0" OR NOT EXISTS "${output}")
        message(FATAL_ERROR "Mesher run ${run} failed (${result}):\n${stdout}\n${stderr}")
    endif()
    file(SHA256 "${output}" hash_${run})
endforeach()

if(NOT hash_1 STREQUAL hash_2)
    message(FATAL_ERROR "Repeated single-thread meshes differ: ${hash_1} != ${hash_2}")
endif()

set(output "${test_dir}/default-filter.msh")
set(tracked_surface "${output}__tracked_surface.stl")
file(REMOVE "${output}" "${tracked_surface}")
execute_process(
    COMMAND "${MESHER}" -i "${input}" -o "${output}"
        --max-threads 1 --max-its 0 --no-binary
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT "${result}" STREQUAL "0" OR NOT EXISTS "${output}")
    message(FATAL_ERROR "Default filtering failed (${result}):\n${stdout}\n${stderr}")
endif()
if(EXISTS "${tracked_surface}")
    message(FATAL_ERROR "Default filtering unexpectedly wrote ${tracked_surface}")
endif()

file(REMOVE "${input}" "${test_dir}/output-1.msh" "${test_dir}/output-2.msh"
            "${test_dir}/output-1.msh_.csv" "${test_dir}/output-2.msh_.csv"
            "${test_dir}/output-1.msh__sf.obj" "${test_dir}/output-2.msh__sf.obj"
            "${output}" "${output}_.csv" "${output}__sf.obj")
