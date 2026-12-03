cmake_minimum_required(VERSION 3.26)
# Date-based version, YEAR.MONTH.N. Builds take their version from the git
# release tag (vYEAR.MONTH.N, see cmake/git_commit.cmake); this one is only
# the fallback for builds without git, so set it when tagging a release.
project(flan VERSION 2026.12.0)

# ------------------------------------------------------------
# Build types (Debug, Release, RelWithDebInfo, MinSizeRel)
# ------------------------------------------------------------
set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the build type")
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "RelWithDebInfo" "MinSizeRel")

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")


# ------------------------------------------------------------
# Load dependency options (FLANSOFT, FLANROOT)
# ------------------------------------------------------------
set(INSTALL_DEPS_PATH "${CMAKE_CURRENT_SOURCE_DIR}/install-deps")
include("${INSTALL_DEPS_PATH}/build-opts.cmake" REQUIRED)

message(STATUS "FLANSOFT set to ${FLANSOFT}")
message(STATUS "FLANROOT set to ${FLANROOT}")

# ------------------------------------------------------------
# Version header
# ------------------------------------------------------------
message(STATUS "Flan fallback version: ${flan_VERSION} (the build uses the git tag)")
configure_file(config.h.in config.h)
include_directories(${CMAKE_BINARY_DIR})

# ------------------------------------------------------------
# Language standards
# ------------------------------------------------------------
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_CUDA_STANDARD 17)
set(CMAKE_CUDA_STANDARD_REQUIRED ON)

# ------------------------------------------------------------
# Optional CUDA support
# ------------------------------------------------------------
option(ENABLE_CUDA "Enable CUDA GPU acceleration" OFF)

if(ENABLE_CUDA)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)

    # Needed for atomicAdd(double*, double). Requires CUDA Toolkit 12, 13
	# abandonded support for these? Should address...
    #set(CMAKE_CUDA_ARCHITECTURES 60 70 80 86)
    set(CMAKE_CUDA_ARCHITECTURES 80 86)

    message(STATUS "NVIDIA GPU support enabled")
else()
    message(STATUS "NVIDIA GPU support disabled")
endif()

# ------------------------------------------------------------
# MPI + OpenMP
# ------------------------------------------------------------
find_package(MPI REQUIRED)
find_package(OpenMP REQUIRED)

# On Cray systems (e.g., Perlmutter) the compiler wrappers link Cray MPICH,
# which has to be launched with srun. FindMPI can instead pick up an mpiexec
# from elsewhere on the PATH (e.g., a conda env), which starts N separate
# 1-rank jobs instead of one N-rank job, so tests/test_mpi fails. Use srun
# for MPIEXEC_EXECUTABLE (used to run the MPI test) on Cray systems.
if(DEFINED ENV{CRAYPE_VERSION})
    find_program(FLAN_SRUN srun)
    if(FLAN_SRUN AND NOT MPIEXEC_EXECUTABLE STREQUAL FLAN_SRUN)
        message(STATUS "Cray system detected: using ${FLAN_SRUN} instead of "
            "${MPIEXEC_EXECUTABLE} to launch MPI tests")
        set(MPIEXEC_EXECUTABLE ${FLAN_SRUN} CACHE FILEPATH
            "Executable for running MPI programs" FORCE)
        set(MPIEXEC_NUMPROC_FLAG "-n" CACHE STRING
            "Flag used by MPI to specify the number of processes" FORCE)
    endif()
endif()

# ------------------------------------------------------------
# Source files
# ------------------------------------------------------------
file(GLOB CPU_SOURCES "src/*.cpp")

if(ENABLE_CUDA)
    file(GLOB CUDA_SOURCES "src/cuda/*.cu")
endif()

set(SOURCES ${CPU_SOURCES} ${CUDA_SOURCES})

# ------------------------------------------------------------
# Include directories
# ------------------------------------------------------------
include_directories(
    include
    ${FLANSOFT}/netcdf-cxx4/include
    ${FLANSOFT}/netcdf-c/include
    ${FLANSOFT}/hdf5/include
)

if(ENABLE_CUDA)
    include_directories(include/cuda)
endif()

# ------------------------------------------------------------
# Link directories
# ------------------------------------------------------------
link_directories(
    ${FLANSOFT}/netcdf-cxx4/lib
    ${FLANSOFT}/netcdf-cxx4/lib64
    ${FLANSOFT}/netcdf-c/lib
    ${FLANSOFT}/hdf5/lib
)

# ------------------------------------------------------------
# Linux shared library flags
# ------------------------------------------------------------
if(UNIX AND NOT APPLE)
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -Wl,--no-undefined")
endif()

# ------------------------------------------------------------
# Build library
# ------------------------------------------------------------
add_library(flan SHARED ${SOURCES})

# ------------------------------------------------------------
# Version and git commit, written on every build (see cmake/git_commit.cmake)
# ------------------------------------------------------------
set(GIT_COMMIT_CPP ${CMAKE_BINARY_DIR}/git_commit.cpp)
add_custom_target(git_commit ALL
    COMMAND ${CMAKE_COMMAND}
        -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DIN=${CMAKE_CURRENT_SOURCE_DIR}/cmake/git_commit.cpp.in
        -DOUT=${GIT_COMMIT_CPP}
        -DFALLBACK_VERSION=${PROJECT_VERSION}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/git_commit.cmake
    BYPRODUCTS ${GIT_COMMIT_CPP}
    COMMENT "Checking the version and git commit"
)
target_sources(flan PRIVATE ${GIT_COMMIT_CPP})
add_dependencies(flan git_commit)

# ------------------------------------------------------------
# CPU compile flags (per build type)
# ------------------------------------------------------------
target_compile_options(flan PRIVATE
    $<$<CONFIG:Release>:-O3 -Wall -fopenmp -march=native>
    $<$<CONFIG:RelWithDebInfo>:-O2 -g -Wall -fopenmp -march=native>
    $<$<CONFIG:Debug>:-O0 -g -Wall -fopenmp -march=native>
)

# ------------------------------------------------------------
# CUDA compile flags (per build type)
# ------------------------------------------------------------
if(ENABLE_CUDA)
    target_compile_definitions(flan PUBLIC USE_CUDA)
    target_link_libraries(flan PRIVATE CUDA::cudart)

    target_compile_options(flan PRIVATE
#        $<$<CONFIG:Release>:$<$<COMPILE_LANGUAGE:CUDA>:-arch=sm_86>>
#        $<$<CONFIG:RelWithDebInfo>:$<$<COMPILE_LANGUAGE:CUDA>:-arch=sm_86 -lineinfo>>
        $<$<CONFIG:Release>:$<$<COMPILE_LANGUAGE:CUDA>:>>
        $<$<CONFIG:RelWithDebInfo>:$<$<COMPILE_LANGUAGE:CUDA>:-lineinfo>>
        $<$<CONFIG:Debug>:$<$<COMPILE_LANGUAGE:CUDA>:-G -O0>>
    )

    set_target_properties(flan PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
endif()

# ------------------------------------------------------------
# GPU working precision (GpuReal in include/gpu_real.h): double or float.
# Only while the two are compared (docs-site/docs/developer/
# gpu-precision-plan.md); one is kept after that and the option removed.
# ------------------------------------------------------------
set(FLAN_GPU_REAL "double" CACHE STRING "GPU working precision: double or float")
set_property(CACHE FLAN_GPU_REAL PROPERTY STRINGS "double" "float")
if(FLAN_GPU_REAL STREQUAL "float")
    target_compile_definitions(flan PUBLIC FLAN_GPU_REAL_FLOAT)
elseif(NOT FLAN_GPU_REAL STREQUAL "double")
    message(FATAL_ERROR "FLAN_GPU_REAL must be double or float, not ${FLAN_GPU_REAL}")
endif()
message(STATUS "GPU working precision (FLAN_GPU_REAL): ${FLAN_GPU_REAL}")

# ------------------------------------------------------------
# Link libraries
# ------------------------------------------------------------
target_link_libraries(flan
    PRIVATE
        netcdf
        netcdf-cxx4
        hdf5
        OpenMP::OpenMP_CXX
)

# MPI must be public, since the input file (the executable) needs to call
# MPI_Init(). 
target_link_libraries(flan PUBLIC MPI::MPI_CXX)

# ------------------------------------------------------------
# RPATH for netCDF and HDF5
# ------------------------------------------------------------
set_target_properties(flan PROPERTIES
    BUILD_WITH_INSTALL_RPATH TRUE
    INSTALL_RPATH "${FLANSOFT}/netcdf-c/lib;${FLANSOFT}/netcdf-cxx4/lib;${FLANSOFT}/netcdf-cxx4/lib64;${FLANSOFT}/hdf5/lib"
)

# ------------------------------------------------------------
# Install library
# ------------------------------------------------------------
install(TARGETS flan
    EXPORT flan_targets
    LIBRARY DESTINATION ${CMAKE_CURRENT_SOURCE_DIR}/lib
    PUBLIC_HEADER DESTINATION ${CMAKE_CURRENT_SOURCE_DIR}/include
)

# ------------------------------------------------------------
# Define DEBUG compiler macro
# ------------------------------------------------------------
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
	message(STATUS "Defining DEBUG macro")
    target_compile_definitions(flan PRIVATE DEBUG)
endif()

# ------------------------------------------------------------
# Export config
# ------------------------------------------------------------
install(EXPORT flan_targets
    FILE flanConfig.cmake
    DESTINATION ${CMAKE_CURRENT_SOURCE_DIR}/lib/cmake/flan
)

# ------------------------------------------------------------
# Generate flan_setup.sh
# ------------------------------------------------------------
add_custom_command(
    OUTPUT script_output.txt
    COMMAND bash ${FLANROOT}/scripts/generate_flan_setup.sh ${FLANROOT} "${INSTALL_DEPS_PATH}/build-opts.sh"
    WORKING_DIRECTORY ${FLANROOT}/scripts
    COMMENT "Generating flan_setup.sh"
)

add_custom_command(
    OUTPUT flan_setup_copied
    DEPENDS script_output.txt
    COMMAND ${CMAKE_COMMAND} -E copy
            ${FLANROOT}/scripts/flan_setup.sh
            ${CMAKE_BINARY_DIR}/flan_setup.sh
    COMMENT "Copying flan_setup.sh to build directory"
)

add_custom_target(flan_setup ALL DEPENDS flan_setup_copied)

# ------------------------------------------------------------
# Enable unit tests
# ------------------------------------------------------------

# First get GoogleTest
include(FetchContent)
FetchContent_Declare(googletest
  URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.zip)

# For MSVC: avoid overriding runtime library settings
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)

set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
set(INSTALL_GMOCK OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

# Enable tests
enable_testing()
add_subdirectory(tests)

