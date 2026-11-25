set(PREPROC_SRC
    # core1.01: libDelhommeau (Apache-2.0), optional Green-function kernels.
    # The second-order influence matrix is built by exactly the same
    # VAV/VNSINFD/VNSFD calls as the first-order one, so QTFpreProc inherits the
    # kernel selection automatically -- no numerical change on this side.
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/float64.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/constants.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Green_Rankine.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Delhommeau_integrals.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Green_wave.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/matrices.f90
    ${COMMON_SRC_DIR}/Identification.f90
    ${COMMON_SRC_DIR}/Logfile.f90
    ${COMMON_SRC_DIR}/Constants.f90
    ${COMMON_SRC_DIR}/Elementary_functions.f90
    ${COMMON_SRC_DIR}/Environment.f90
    ${COMMON_SRC_DIR}/MNemohCal.f90
    ${COMMON_SRC_DIR}/Mesh.f90
    ${COMMON_SRC_DIR}/Face.f90
    ${CORE_SRC_DIR}/GREEN_1.f90
    ${CORE_SRC_DIR}/M_GREEN_LIB.f90
    ${CORE_SRC_DIR}/INITIALIZE_GREEN.f90
    ${CORE_SRC_DIR}/GREEN_2.f90
    ${QTF_COMMON_SRC_DIR}/MFileDirectoryList.f90
    ${QTF_COMMON_SRC_DIR}/MReadInputFiles.f90
    MInfluenceMatrix.f90
    MQpreprocessor.f90
    Main.f90
    Standalone.f90
    ${COMMON_SRC_DIR}/MDirectory.f90
    ${COMMON_SRC_DIR}/MConfig.f90
    ${COMMON_SRC_DIR}/MReport.f90
    ${COMMON_SRC_DIR}/MLog.f90)



add_executable(QTFpreProc ${PREPROC_SRC})

# Private module directory: two targets sharing one build directory
# would otherwise write the same .mod files and race under "make -j".
set_target_properties(QTFpreProc PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_QTFpreProc)
