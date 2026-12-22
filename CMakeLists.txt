cmake_minimum_required(VERSION 3.18)
project(floorset_fp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Pass -DPython_EXECUTABLE=.venv/bin/python so pybind11 comes from the project venv.
find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
  OUTPUT_VARIABLE pybind11_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
# Windows pybind11 may print a quoted path; strip quotes so find_package can use it.
string(REPLACE "\"" "" pybind11_DIR "${pybind11_DIR}")
find_package(pybind11 CONFIG REQUIRED)

# HiGHS (MIT) for the exact LP compaction (SolveOptions::lp_exact). Static + PIC so it can
# be linked into the Python module.
include(FetchContent)
set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(ZLIB OFF CACHE BOOL "" FORCE)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
FetchContent_Declare(highs
  GIT_REPOSITORY https://github.com/ERGO-Code/HiGHS.git
  GIT_TAG v1.16.1
  GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(highs)

# Pure C++ core (no Python dependency) so it can also back a standalone CLI / tests.
add_library(fp_core STATIC
  src/bstar.cpp
  src/compaction.cpp
  src/feasibility.cpp
  src/global_place.cpp
  src/lp_compact.cpp
  src/metrics.cpp
  src/packing.cpp
  src/sa.cpp
  src/shape_model.cpp
  src/shapes.cpp
  src/shelf_packer.cpp
  src/solver.cpp
  src/tree_moves.cpp)
target_include_directories(fp_core PUBLIC src)
target_link_libraries(fp_core PRIVATE highs::highs)
set_target_properties(fp_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_options(fp_core PRIVATE -Wall -Wextra -Wpedantic)

pybind11_add_module(fpcore bindings/module.cpp)
target_link_libraries(fpcore PRIVATE fp_core)
target_compile_options(fpcore PRIVATE -Wall -Wextra)
