find_package(LAPACK REQUIRED)

# OpenBLAS runs its own pthread pool.  The solver sets the BLAS thread count to
# match the execution mode (see SELECT_MATRIX_MODE in NEMOH.f90); the symbol is
# only called when the linked LAPACK really is OpenBLAS.
if("${LAPACK_LIBRARIES}" MATCHES "[Oo]pen[Bb][Ll][Aa][Ss]")
    add_definitions(-DNEMOH_OPENBLAS)
    message(STATUS "NEMOH: OpenBLAS detected - BLAS thread count follows the solver mode")
endif()

set(SOLVER_SRC
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/cPackgmres.f
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/zPackgmres.f
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/blas_rot.f
    # core1.01: libDelhommeau (Apache-2.0), optional Green-function kernels.
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/float64.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/constants.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Green_Rankine.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Delhommeau_integrals.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Green_wave.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/matrices.f90
    ${CORE_SRC_DIR}/OUTPUT.f90
    ${CORE_SRC_DIR}/M_SOLVER.f90
    ${CORE_SRC_DIR}/GREEN_1.f90
    ${CORE_SRC_DIR}/M_GREEN_LIB.f90
    ${CORE_SRC_DIR}/INITIALIZE_GREEN.f90
    ${CORE_SRC_DIR}/GREEN_2.f90
    ${CORE_SRC_DIR}/SOLVE_BEM_DIRECT.f90
    ${CORE_SRC_DIR}/KOCHIN.f90
    ${CORE_SRC_DIR}/PANEL_VELOCITY.f90
    ${CORE_SRC_DIR}/FREESURFACE.f90
    ${CORE_SRC_DIR}/FORCES.f90
    ${COMMON_SRC_DIR}/Constants.f90
    ${COMMON_SRC_DIR}/MBinary.f90
    ${COMMON_SRC_DIR}/Logfile.f90
    ${COMMON_SRC_DIR}/Elementary_functions.f90
    ${COMMON_SRC_DIR}/Bodyconditions.f90
    ${COMMON_SRC_DIR}/Environment.f90
    ${COMMON_SRC_DIR}/Mesh.f90
    ${COMMON_SRC_DIR}/Face.f90
    NEMOH.f90
    # NEMOH.f90 is now SUBROUTINE RUN_SOLVER; this file supplies PROGRAM for
    # the standalone solver.exe (NemohAll calls the subroutine directly).
    EntrySolver.f90
    ${COMMON_SRC_DIR}/MDirectory.f90
    ${COMMON_SRC_DIR}/MConfig.f90
    ${COMMON_SRC_DIR}/MReport.f90
    ${COMMON_SRC_DIR}/MLog.f90)



add_executable(solver ${SOLVER_SRC})

# Private module directory: two targets sharing one build directory
# would otherwise write the same .mod files and race under "make -j".
set_target_properties(solver PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_solver)

target_link_libraries(solver ${LAPACK_LIBRARIES})
