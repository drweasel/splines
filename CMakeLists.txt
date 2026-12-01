cmake_minimum_required(VERSION 3.10)
project(Splines LANGUAGES CXX VERSION 1.0.0 DESCRIPTION "Spline Approximation")

set(CMAKE_BUILD_TYPE Debug)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(ENABLE_ASAN "Enable address sanitizer" ON)
option(BUILD_GUI "Build the interactive BezierPolyLine GUI" OFF)

if (ENABLE_ASAN)
  add_compile_options(-fsanitize=address)
  add_link_options(-fsanitize=address)
endif (ENABLE_ASAN)

include(FetchContent)
FetchContent_Declare(
  Catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG 08092139210881f01a34e60c5f2fd6afa0ea4024 # v3.16.1
  )
FetchContent_MakeAvailable(Catch2)
list(APPEND CMAKE_MODULE_PATH "${catch2_SOURCE_DIR}/extras")

add_library(Splines INTERFACE)
add_library(Splines::Splines ALIAS Splines)

target_compile_features(Splines INTERFACE cxx_std_20)

set(SPLINES_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_include_directories(
  Splines
  INTERFACE $<BUILD_INTERFACE:${SPLINES_INCLUDE_DIR}>
            $<INSTALL_INTERFACE:include>
  )

target_sources(
  Splines
  INTERFACE
    ${SPLINES_INCLUDE_DIR}/BezierCurve.h
    ${SPLINES_INCLUDE_DIR}/BezierPolyLine.h
    ${SPLINES_INCLUDE_DIR}/ConstraintSet.h
    ${SPLINES_INCLUDE_DIR}/Curve.h
    ${SPLINES_INCLUDE_DIR}/FixedPoint.h
    ${SPLINES_INCLUDE_DIR}/Integration.h
    ${SPLINES_INCLUDE_DIR}/LeastSquares.h
    ${SPLINES_INCLUDE_DIR}/Lerp.h
    ${SPLINES_INCLUDE_DIR}/LinearMap.h
    ${SPLINES_INCLUDE_DIR}/LinearPartition.h
    ${SPLINES_INCLUDE_DIR}/NaturalSpline.h
    ${SPLINES_INCLUDE_DIR}/ParametricCurve.h
    ${SPLINES_INCLUDE_DIR}/Polynomials.h
    ${SPLINES_INCLUDE_DIR}/QR.h
    ${SPLINES_INCLUDE_DIR}/Vector.h
  )

add_custom_target(__prebuild__ ALL
  COMMAND ${CMAKE_COMMAND} -E create_symlink
    "${PROJECT_BINARY_DIR}/compile_commands.json"
    "${PROJECT_SOURCE_DIR}/compile_commands.json"
  )

enable_testing()
add_subdirectory(test)

if (BUILD_GUI)
  add_subdirectory(gui)
endif ()

