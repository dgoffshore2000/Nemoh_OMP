find_package(LAPACK REQUIRED)

set(POSTPROC_SRC
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/cPackgmres.f
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/zPackgmres.f
    ${EXTERNAL_SRC_DIR}/GMRES_CERFACS/blas_rot.f
    ${CORE_SRC_DIR}/M_SOLVER.f90
    ${COMMON_SRC_DIR}/Constants.f90
    ${COMMON_SRC_DIR}/MBinary.f90
    ${COMMON_SRC_DIR}/Elementary_functions.f90
    ${COMMON_SRC_DIR}/Identification.f90
    ${COMMON_SRC_DIR}/Environment.f90
    ${COMMON_SRC_DIR}/Results.f90
    ${COMMON_SRC_DIR}/Mesh.f90
    ${COMMON_SRC_DIR}/MNemohCal.f90
    MPP_ReadInputFiles.f90
    MPP_Compute_RAOs.f90
    MPP_FarField.f90
    MPP_NearField.f90
    MPP_DriftCombine.f90
    IRF.f90
    Plot_WaveElevation.f90
    Main.f90
    # Main.f90 is now SUBROUTINE RUN_POST; this file supplies PROGRAM for
    # the standalone postProc.exe (NemohAll calls the subroutine directly).
    EntryPost.f90
    ${COMMON_SRC_DIR}/MDirectory.f90
    ${COMMON_SRC_DIR}/MConfig.f90
    ${COMMON_SRC_DIR}/MReport.f90
    ${COMMON_SRC_DIR}/MLog.f90)



add_executable(postProc ${POSTPROC_SRC})

# Private module directory: two targets sharing one build directory
# would otherwise write the same .mod files and race under "make -j".
set_target_properties(postProc PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_postProc)

target_link_libraries(postProc ${LAPACK_LIBRARIES})
