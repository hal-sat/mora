cmake_minimum_required(VERSION 3.16)
project(swd_delta VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(SWD_DELTA_NATIVE "Optimize for the CPU of this machine" ON)

# Header-only parts of Boost (root finding and minimization of Boost.Math).
find_package(Boost 1.71 REQUIRED)

add_library(swd_delta_lib STATIC
  src/model.cpp
  src/elastic.cpp
  src/viscoelastic.cpp
  src/response.cpp
  src/curves.cpp)
set_target_properties(swd_delta_lib PROPERTIES OUTPUT_NAME swd_delta)
target_include_directories(swd_delta_lib PUBLIC include)
target_link_libraries(swd_delta_lib PUBLIC Boost::boost)
target_compile_options(swd_delta_lib PRIVATE -Wall -Wextra -pedantic)

include(CheckCXXCompilerFlag)
# Complex products and quotients without the checks for NaN and infinity
# (the values here are finite and well scaled), which makes the complex
# secular function considerably faster.
check_cxx_compiler_flag(-fcx-limited-range SWD_DELTA_HAS_CX_LIMITED_RANGE)
if(SWD_DELTA_HAS_CX_LIMITED_RANGE)
  target_compile_options(swd_delta_lib PRIVATE -fcx-limited-range)
endif()
if(SWD_DELTA_NATIVE)
  check_cxx_compiler_flag(-march=native SWD_DELTA_HAS_MARCH_NATIVE)
  if(SWD_DELTA_HAS_MARCH_NATIVE)
    target_compile_options(swd_delta_lib PRIVATE -march=native)
  endif()
endif()

add_executable(swd_delta src/main.cpp)
target_link_libraries(swd_delta PRIVATE swd_delta_lib)
target_compile_options(swd_delta PRIVATE -Wall -Wextra -pedantic)

include(CTest)
if(BUILD_TESTING)
  add_subdirectory(tests)
endif()
