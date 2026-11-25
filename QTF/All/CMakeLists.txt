# Nemoh 1.6 - QTFall.exe: the whole second-order (QTF) chain in one process.
#
# Source list = union of the three legacy QTF targets.  Every Common/Core/QTF
# module appears exactly once, so there is only one set of .mod files and no
# duplicate symbol.  Standalone.f90 (the legacy PROGRAM wrappers) is NOT
# included: Main.f90 in this directory supplies the single PROGRAM QTFall.
#
# The three legacy targets are still built from the same stage subroutines;
# they remain available for byte-for-byte regression checks.

set(QTF_PRE_DIR  ${CMAKE_CURRENT_SOURCE_DIR}/../PreProcessor)
set(QTF_SOL_DIR  ${CMAKE_CURRENT_SOURCE_DIR}/../Solver)
set(QTF_POST_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../PostProcessor)

set(QTFALL_SRC
    ${COMMON_SRC_DIR}/Identification.f90
    ${COMMON_SRC_DIR}/Logfile.f90
    ${COMMON_SRC_DIR}/Constants.f90
    ${COMMON_SRC_DIR}/Elementary_functions.f90
    ${COMMON_SRC_DIR}/Environment.f90
    ${COMMON_SRC_DIR}/MNemohCal.f90
    ${COMMON_SRC_DIR}/Mesh.f90
    ${COMMON_SRC_DIR}/Face.f90
    ${EXTERNAL_SRC_DIR}/linear_interpolation_module.f90
    ${COMMON_SRC_DIR}/MCallInterp.f90
    ${EXTERNAL_SRC_DIR}/MROMBERG.f90
    ${EXTERNAL_SRC_DIR}/MBESSEL.f90
    # core1.01: libDelhommeau (Apache-2.0), optional Green-function kernels.
    # Inert unless NEMOH_GREEN_LIB requests them at run time; always linked.
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/float64.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/constants.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Green_Rankine.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Delhommeau_integrals.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/Green_wave.f90
    ${EXTERNAL_SRC_DIR}/libDelhommeau/src/matrices.f90
    ${CORE_SRC_DIR}/GREEN_1.f90
    ${CORE_SRC_DIR}/M_GREEN_LIB.f90
    ${CORE_SRC_DIR}/INITIALIZE_GREEN.f90
    ${CORE_SRC_DIR}/GREEN_2.f90
    ${QTF_COMMON_SRC_DIR}/MFileDirectoryList.f90
    ${QTF_COMMON_SRC_DIR}/MReadInputFiles.f90
    ${QTF_PRE_DIR}/MInfluenceMatrix.f90
    ${QTF_PRE_DIR}/MQpreprocessor.f90
    ${QTF_SOL_DIR}/MQSolverPreparation.f90
    ${QTF_SOL_DIR}/MQSolverOutputFiles.f90
    ${QTF_SOL_DIR}/MQSolverAsymp.f90
    ${QTF_SOL_DIR}/MQSolverPinkster.f90
    ${QTF_SOL_DIR}/MQSolver.f90
    ${QTF_POST_DIR}/MQpostproc.f90
    ${COMMON_SRC_DIR}/MDirectory.f90
    ${COMMON_SRC_DIR}/MConfig.f90
    ${COMMON_SRC_DIR}/MReport.f90
    ${COMMON_SRC_DIR}/MLog.f90
    ${QTF_PRE_DIR}/Main.f90
    ${QTF_SOL_DIR}/Main.f90
    ${QTF_POST_DIR}/Main.f90
    Main.f90)

add_executable(QTFall ${QTFALL_SRC})

# Private module directory: the four QTF targets share one build tree and
# would otherwise race over the same .mod files under "make -j".
set_target_properties(QTFall PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_QTFall)
