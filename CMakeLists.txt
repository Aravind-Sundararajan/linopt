cmake_minimum_required(VERSION 3.16)
project(linopt VERSION 1.0.0 LANGUAGES C CXX)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Build type
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Compiler flags
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0 -Wall -Wextra -DDEBUG")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -DLRS_QUIET")

# Find required packages
find_package(GMP REQUIRED)

# Include directories
include_directories(
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/lib
    ${CMAKE_SOURCE_DIR}/lrslib-071
)

# LRS library sources
set(LRS_SOURCES
    lrslib-071/lrslib.c
    lrslib-071/lrsdriver.c
    lrslib-071/lrsgmp.c
)

# Core library sources
set(CORE_SOURCES
    src/base.cpp
    src/util.cpp
    src/kvp.cpp
    src/vec.cpp
    src/mat.cpp
    src/polytope.cpp
    src/optim.cpp
    src/redund.cpp
    src/mapper.cpp
)

# Create LRS static library
add_library(lrs STATIC ${LRS_SOURCES})
target_compile_definitions(lrs PRIVATE GMP)
target_link_libraries(lrs GMP::GMP)

# Create main linopt library
add_library(linopt STATIC ${CORE_SOURCES})
target_compile_definitions(linopt PRIVATE GMP)
target_link_libraries(linopt lrs GMP::GMP)

# Utility programs
add_executable(f2r src/f2r.c)
target_link_libraries(f2r GMP::GMP)

add_executable(r2f src/rat2float.c)
target_link_libraries(r2f lrs GMP::GMP)

# Test programs
enable_testing()

# Vector tests
add_executable(vectest test/vec_unit_test.cpp)
target_link_libraries(vectest linopt lrs GMP::GMP)
add_test(NAME VectorTest COMMAND vectest)

# Matrix tests
add_executable(mattest test/mat_unit_test.cpp)
target_link_libraries(mattest linopt lrs GMP::GMP)
add_test(NAME MatrixTest COMMAND mattest)

# KVP tests
add_executable(kvptest test/kvp_unit_test.cpp)
target_link_libraries(kvptest linopt lrs GMP::GMP)
add_test(NAME KVPTest COMMAND kvptest)

# Optimization tests
add_executable(optimtest test/optim_unit_test.cpp)
target_link_libraries(optimtest linopt lrs GMP::GMP)
add_test(NAME OptimTest COMMAND optimtest)

# Installation
install(TARGETS linopt lrs
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin
)

install(FILES 
    src/base.h
    src/util.h
    src/kvp.h
    src/vec.h
    src/mat.h
    src/polytope.h
    src/optim.h
    src/redund.h
    src/mapper.h
    DESTINATION include/linopt
)

# Package configuration
include(CMakePackageConfigHelpers)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/linopt-config-version.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY AnyNewerVersion
)

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/linopt-config.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/linopt-config.cmake"
    INSTALL_DESTINATION lib/cmake/linopt
)

install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/linopt-config.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/linopt-config-version.cmake"
    DESTINATION lib/cmake/linopt
) 