################################################################################
# Prepare dependencies
################################################################################

# Download external dependencies
include(FloatTetwildDownloadExternal)

################################################################################
# Required libraries
################################################################################

# Sanitizers
if(FLOAT_TETWILD_WITH_SANITIZERS)
	float_tetwild_download_sanitizers()
	find_package(Sanitizers)
endif()

# CL11
if(FLOAT_TETWILD_TOPLEVEL_PROJECT AND NOT TARGET CLI11::CLI11)
	float_tetwild_download_cli11()
	add_subdirectory(${FLOAT_TETWILD_EXTERNAL}/cli11)
endif()

# fmt
if(NOT TARGET fmt::fmt)
	float_tetwild_download_fmt()
	add_subdirectory(${FLOAT_TETWILD_EXTERNAL}/fmt)
endif()

# spdlog
if(NOT TARGET spdlog::spdlog)
	float_tetwild_download_spdlog()

	# Create interface target
	add_library(spdlog INTERFACE)
	add_library(spdlog::spdlog ALIAS spdlog)
	target_include_directories(spdlog INTERFACE ${FLOAT_TETWILD_EXTERNAL}/spdlog/include)
	target_link_libraries(spdlog INTERFACE fmt::fmt)
	target_compile_definitions(spdlog INTERFACE SPDLOG_FMT_EXTERNAL)
endif()

# Libigl and Geogram
if(TARGET igl::core OR TARGET geogram::geogram OR TARGET geogram)
	message(FATAL_ERROR "fTetWild requires its bundled libigl and Geogram targets")
endif()

foreach(feature IN ITEMS
		LIBIGL_USE_STATIC_LIBRARY LIBIGL_EXPORT_TARGETS LIBIGL_WITH_CGAL
		LIBIGL_WITH_COMISO LIBIGL_WITH_CORK LIBIGL_WITH_EMBREE LIBIGL_WITH_MATLAB
		LIBIGL_WITH_MOSEK LIBIGL_WITH_OPENGL LIBIGL_WITH_OPENGL_GLFW
		LIBIGL_WITH_OPENGL_GLFW_IMGUI LIBIGL_WITH_PNG LIBIGL_WITH_TETGEN
		LIBIGL_WITH_TRIANGLE LIBIGL_WITH_XML LIBIGL_WITH_PYTHON)
	if(${feature})
		message(FATAL_ERROR "${feature} is unavailable in the bundled libigl")
	endif()
endforeach()
set(compact_libigl "${CMAKE_CURRENT_SOURCE_DIR}/src/external/trimmed/libigl")
if(NOT EXISTS "${compact_libigl}/cmake/libigl.cmake" OR
		NOT EXISTS "${compact_libigl}/include/igl/Timer.h")
	message(FATAL_ERROR "The bundled libigl is missing or incomplete")
endif()
if(NOT TARGET Eigen3::Eigen)
	if(NOT EXISTS "${compact_libigl}/external/eigen/Eigen/Core")
		message(FATAL_ERROR "The bundled Eigen is missing or incomplete")
	endif()
	add_library(floattetwild_compact_eigen INTERFACE)
	target_include_directories(floattetwild_compact_eigen SYSTEM INTERFACE
		"${compact_libigl}/external/eigen")
	add_library(Eigen3::Eigen ALIAS floattetwild_compact_eigen)
endif()
if(LIBIGL_WITH_PREDICATES AND NOT TARGET predicates)
	if(NOT EXISTS "${compact_libigl}/external/predicates/predicates.c")
		message(FATAL_ERROR "The bundled predicates are missing or incomplete")
	endif()
	add_subdirectory("${compact_libigl}/external/predicates" compact-predicates)
endif()
list(APPEND CMAKE_MODULE_PATH "${compact_libigl}/cmake")
include("${compact_libigl}/cmake/libigl.cmake")
include(geogram)


# TBB
if(FLOAT_TETWILD_ENABLE_TBB AND NOT TARGET tbb::tbb)
	float_tetwild_download_tbb()

	set(TBB_BUILD_STATIC ON CACHE BOOL " " FORCE)
	set(TBB_BUILD_SHARED OFF CACHE BOOL " " FORCE)
	set(TBB_BUILD_TBBMALLOC OFF CACHE BOOL " " FORCE)
	set(TBB_BUILD_TBBMALLOC_PROXY OFF CACHE BOOL " " FORCE)
	set(TBB_BUILD_TESTS OFF CACHE BOOL " " FORCE)
	set(TBB_NO_DATE ON CACHE BOOL " " FORCE)

	add_subdirectory(${FLOAT_TETWILD_EXTERNAL}/tbb tbb)
	set_target_properties(tbb_static PROPERTIES
		INTERFACE_INCLUDE_DIRECTORIES "${FLOAT_TETWILD_EXTERNAL}/tbb/include"
	)
	if(NOT MSVC)
		set_target_properties(tbb_static PROPERTIES
			COMPILE_FLAGS "-Wno-implicit-fallthrough -Wno-missing-field-initializers -Wno-unused-parameter -Wno-keyword-macro"
		)
		set_target_properties(tbb_static PROPERTIES POSITION_INDEPENDENT_CODE ON)
	endif()
	add_library(tbb::tbb ALIAS tbb_static)
endif()

# C++11 threads
find_package(Threads REQUIRED)


# Json
if(NOT TARGET json)
	float_tetwild_download_json()
	add_library(json INTERFACE)
	target_include_directories(json SYSTEM INTERFACE ${FLOAT_TETWILD_EXTERNAL}/json/include)
endif()



# winding number
#float_tetwild_download_windingnumber()
#set(windingnumber_SOURCES
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/SYS_Math.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/SYS_Types.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_Array.cpp
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_Array.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_ArrayImpl.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_BVH.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_BVHImpl.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_FixedVector.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_ParallelUtil.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_SmallArray.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_SolidAngle.cpp
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/UT_SolidAngle.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/VM_SIMD.h
#	${FLOAT_TETWILD_EXTERNAL}/windingnumber/VM_SSEFunc.h
#)
#
#add_library(fast_winding_number ${windingnumber_SOURCES})
##target_link_libraries(fast_winding_number PRIVATE tbb::tbb)
#target_compile_features(fast_winding_number PRIVATE ${CXX17_FEATURES})
#target_include_directories(fast_winding_number PUBLIC "${FLOAT_TETWILD_EXTERNAL}/")

if(FLOAT_TETWILD_WITH_EXACT_ENVELOPE)
	float_tetwild_download_exact_envelope()
	add_subdirectory(${FLOAT_TETWILD_EXTERNAL}/exact_envelope)
endif()