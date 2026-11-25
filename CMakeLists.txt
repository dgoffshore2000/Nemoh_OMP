cmake_minimum_required(VERSION 3.10)

project(Nemoh Fortran)

message("EXECUTABLES_OUTPUT_DIR: " ${EXECUTABLES_OUTPUT_DIR})
if(DEFINED EXECUTABLES_OUTPUT_DIR)
    if(IS_ABSOLUTE ${EXECUTABLES_OUTPUT_DIR})
        set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${EXECUTABLES_OUTPUT_DIR})
    else()
        set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/${EXECUTABLES_OUTPUT_DIR})
    endif()
else()
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin)
endif()
message("CMAKE_RUNTIME_OUTPUT_DIRECTORY: " ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})

if(NOT DEFINED CMAKE_BUILD_TYPE)
    set (CMAKE_BUILD_TYPE "Release")
endif()

if ("${CMAKE_Fortran_COMPILER_ID}" MATCHES "Intel")
    set(CMAKE_Fortran_FLAGS "-cpp")
    # Other flags that may be useful: -r8 (force double-precision on all real numbers)
    add_definitions(-D_INTEL_FORTRAN_COMPILE_RULE_)
elseif("${CMAKE_Fortran_COMPILER_ID}" MATCHES "GNU")
    set(CMAKE_Fortran_FLAGS "-cpp -DGNUFORT -ffree-line-length-none -static-libgfortran")
    # Other flags that may be useful: -fdefault-real-8 (force double-precision on all real numbers)
    add_definitions(-D_GNU_FORTRAN_COMPILE_RULE_)
endif()

# Optional: force all default-kind REAL/COMPLEX to double precision.
# OFF by default -> existing single-precision behaviour is unchanged.
option(NEMOH_DOUBLE_PRECISION "Compile with double-precision default REAL/COMPLEX" OFF)
if(NEMOH_DOUBLE_PRECISION)
    if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
        # -fdefault-double-8 is required, otherwise DOUBLE PRECISION becomes 16-byte
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fdefault-real-8 -fdefault-double-8")
    else()
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -r8")
    endif()
    message(STATUS "NEMOH: double precision = ON")
    add_definitions(-DNEMOH_DOUBLE_PRECISION)
endif()

# OpenMP multithreading of the frequency loop in the BEM solver.
# ON by default since 1.75: the serial build is kept only for byte-for-byte
# regression work, which additionally needs OMP_NUM_THREADS=1 (and
# OPENBLAS_NUM_THREADS=1) at run time.  Configure with -DNEMOH_OPENMP=OFF to
# get the old serial executable back.
option(NEMOH_OPENMP "Enable OpenMP parallelisation (solver frequency loop)" ON)
if(NEMOH_OPENMP)
    if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fopenmp")
    else()
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -Qopenmp")
    endif()
    message(STATUS "NEMOH: OpenMP = ON")
    add_definitions(-DNEMOH_OPENMP)
endif()

set(COMMON_SRC_DIR ${PROJECT_SOURCE_DIR}/Common)
set(CORE_SRC_DIR ${PROJECT_SOURCE_DIR}/Solver/Core)
set(EXTERNAL_SRC_DIR ${PROJECT_SOURCE_DIR}/external)

# Stand-alone stage executables: mesh / preProc / solver / postProc and the
# three QTF stage tools.  OFF by default since 1.75 -- the deliverable is exactly
# NemohAll.exe + QTFall.exe, and both of them compile their own source lists, so
# nothing depends on these targets.  They are still available for stage-by-stage
# regression work: configure with -DNEMOH_STAGE_EXES=ON.
option(NEMOH_STAGE_EXES "Also build the stand-alone stage executables (mesh, preProc, solver, postProc, QTF stage tools)" OFF)

if(NEMOH_STAGE_EXES)
    add_subdirectory(Mesh)
    add_subdirectory(preProcessor)
    add_subdirectory(postProcessor)
    add_subdirectory(Solver)
endif()
# The three stages linked into one executable -- this is the program that ships.
add_subdirectory(SolverAll)

add_subdirectory(QTF)
