cmake_minimum_required(VERSION 3.16)
project(po_rcs CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Keep a*b+c as two roundings everywhere so native, WebAssembly and the
# JavaScript reference evaluate the same expressions.
add_compile_options(-ffp-contract=off -Wall -Wextra)

add_library(po_rcs STATIC src/po_rcs.cpp src/native_host.cpp)
target_include_directories(po_rcs PUBLIC include PRIVATE src)
find_library(MATH_LIB m)
if(MATH_LIB)
  target_link_libraries(po_rcs PUBLIC ${MATH_LIB})
endif()

enable_testing()
add_executable(po_tests tests/test_po.cpp)
target_include_directories(po_tests PRIVATE src)
target_link_libraries(po_tests PRIVATE po_rcs)
add_test(NAME po_tests COMMAND po_tests)

add_executable(po_bench tests/bench_po.cpp)
target_link_libraries(po_bench PRIVATE po_rcs)

# Freestanding WebAssembly build (needs clang with the wasm32 target and wasm-ld).
add_custom_target(wasm
  COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/build_wasm.sh ${CMAKE_CURRENT_SOURCE_DIR}/../po.wasm
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  COMMENT "Building po.wasm")
