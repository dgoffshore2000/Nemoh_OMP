set(PREPROC_SRC
    ${COMMON_SRC_DIR}/Identification.f90
    ${COMMON_SRC_DIR}/MNemohCal.f90
    ${COMMON_SRC_DIR}/Environment.f90
    ${COMMON_SRC_DIR}/Constants.f90
    ${COMMON_SRC_DIR}/Elementary_functions.f90
    MQpostproc.f90
    Main.f90
    Standalone.f90
    ${COMMON_SRC_DIR}/MDirectory.f90
    ${COMMON_SRC_DIR}/MConfig.f90
    ${COMMON_SRC_DIR}/MReport.f90
    ${COMMON_SRC_DIR}/MLog.f90)

add_executable(QTFpostProc ${PREPROC_SRC})

# Private module directory: two targets sharing one build directory
# would otherwise write the same .mod files and race under "make -j".
set_target_properties(QTFpostProc PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_QTFpostProc)
