#--------------------------------------------------------------------------------------
#   NemohAll - the three BEM stages linked into one executable
#
#   This target is the union of the preProc, solver and postProc source lists, plus
#   SolverAll/NemohMain.f90 as the driver.  Nothing numerical changed: stage 1 is
#   still preProcessor/Main.f90 (SUBROUTINE RUN_PRE), stage 2 is Solver/NEMOH.f90
#   (SUBROUTINE RUN_SOLVER) and stage 3 is postProcessor/Main.f90 (SUBROUTINE
#   RUN_POST); the three old executables keep their own small entry files and are
#   still built, so the merged binary can be checked against them file by file.
#
#   The only name clash in the union was the module MMesh: preProcessor/Mesh.f90
#   defines the preprocessing mesh (read from Nemoh.cal, holds panel connectivity),
#   Common/Mesh.f90 defines the solver mesh.  The first one is now MMeshPre, so both
#   live in the same program without shadowing each other.
#--------------------------------------------------------------------------------------

find_package(LAPACK REQUIRED)
if("${LAPACK_LIBRARIES}" MATCHES "[Oo]pen[Bb][Ll][Aa][Ss]")
    add_definitions(-DNEMOH_OPENBLAS)
    message(STATUS "NEMOH: OpenBLAS detected - BLAS thread count follows the solver mode")
endif()

set(NEMOHALL_SRC
    # --- fixed-form externals (GMRes), shared by the solver and the post-processor
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/cPackgmres.f
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/zPackgmres.f
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/blas_rot.f

    # --- core1.01: libDelhommeau (Apache-2.0), optional Green-function kernels.
    #     Inert unless NEMOH_GREEN_LIB requests them at run time; always linked.
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/float64.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/constants.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Green_Rankine.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Delhommeau_integrals.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Green_wave.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/matrices.f90

    # --- common modules
    ${COMMON_SRC_DIR}/Constants.f90
    ${COMMON_SRC_DIR}/MBinary.f90
    ${COMMON_SRC_DIR}/Elementary_functions.f90
    ${COMMON_SRC_DIR}/Identification.f90
    ${COMMON_SRC_DIR}/Environment.f90
    ${COMMON_SRC_DIR}/MNemohCal.f90
    ${COMMON_SRC_DIR}/Mesh.f90
    ${COMMON_SRC_DIR}/Face.f90
    ${COMMON_SRC_DIR}/Bodyconditions.f90
    ${COMMON_SRC_DIR}/Logfile.f90
    ${COMMON_SRC_DIR}/Results.f90
    ${COMMON_SRC_DIR}/MDirectory.f90
    ${COMMON_SRC_DIR}/MConfig.f90
    ${COMMON_SRC_DIR}/MReport.f90
    ${COMMON_SRC_DIR}/MLog.f90

    # --- solver core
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

    # --- stage 1: model check + hydrostatics (defines MMeshPre)
    ${PROJECT_SOURCE_DIR}/preProcessor/Mesh.f90
    ${PROJECT_SOURCE_DIR}/preProcessor/BodyConditions.f90
    ${PROJECT_SOURCE_DIR}/preProcessor/Integration.f90
    ${PROJECT_SOURCE_DIR}/preProcessor/Main.f90
    ${PROJECT_SOURCE_DIR}/Mesh/coque.f90
    ${PROJECT_SOURCE_DIR}/Mesh/hydre.f90
    ${PROJECT_SOURCE_DIR}/Mesh/hydrostatic_cal.f90

    # --- stage 2: BEM solve
    ${PROJECT_SOURCE_DIR}/Solver/NEMOH.f90

    # --- stage 3: RAO / far field / near field / IRF
    ${PROJECT_SOURCE_DIR}/postProcessor/MPP_ReadInputFiles.f90
    ${PROJECT_SOURCE_DIR}/postProcessor/MPP_Compute_RAOs.f90
    ${PROJECT_SOURCE_DIR}/postProcessor/MPP_FarField.f90
    ${PROJECT_SOURCE_DIR}/postProcessor/MPP_NearField.f90
    ${PROJECT_SOURCE_DIR}/postProcessor/MPP_DriftCombine.f90
    ${PROJECT_SOURCE_DIR}/postProcessor/IRF.f90
    ${PROJECT_SOURCE_DIR}/postProcessor/Plot_WaveElevation.f90
    ${PROJECT_SOURCE_DIR}/postProcessor/Main.f90

    # --- driver
    NemohMain.f90)

add_executable(NemohAll ${NEMOHALL_SRC})

# The preprocessing stage keeps a large automatic array on the stack; the MinGW
# default of 2 MB is not enough.  Same flag, same value as the preProc target.
if (WIN32 AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_link_options(NemohAll PRIVATE -Wl,--stack,134217728)
endif()

set_target_properties(NemohAll PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_NemohAll)
target_link_libraries(NemohAll ${LAPACK_LIBRARIES})
