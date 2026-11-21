cmake_minimum_required(VERSION 3.16)
project(mora
  VERSION 0.1.0
  DESCRIPTION "MoRa: programs for finding Modes of Rayleigh waves"
  LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(MORA_NATIVE "Optimize for the CPU of this machine" ON)

# Header-only parts of Boost (root finding and minimization of Boost.Math).
find_package(Boost 1.71 REQUIRED)

add_library(mora_lib STATIC
  src/model.cpp
  src/elastic.cpp
  src/viscoelastic.cpp
  src/response.cpp
  src/curves.cpp)
set_target_properties(mora_lib PROPERTIES OUTPUT_NAME mora)
target_include_directories(mora_lib PUBLIC include)
target_link_libraries(mora_lib PUBLIC Boost::boost)
target_compile_options(mora_lib PRIVATE -Wall -Wextra -pedantic)

include(CheckCXXCompilerFlag)
# Complex products and quotients without the checks for NaN and infinity
# (the values here are finite and well scaled), which makes the complex
# secular function considerably faster.
check_cxx_compiler_flag(-fcx-limited-range MORA_HAS_CX_LIMITED_RANGE)
if(MORA_HAS_CX_LIMITED_RANGE)
  target_compile_options(mora_lib PRIVATE -fcx-limited-range)
endif()
if(MORA_NATIVE)
  check_cxx_compiler_flag(-march=native MORA_HAS_MARCH_NATIVE)
  if(MORA_HAS_MARCH_NATIVE)
    target_compile_options(mora_lib PRIVATE -march=native)
  endif()
endif()

add_executable(mora src/main.cpp)
target_link_libraries(mora PRIVATE mora_lib)
target_compile_options(mora PRIVATE -Wall -Wextra -pedantic)

include(CTest)
if(BUILD_TESTING)
  add_subdirectory(tests)
endif()
