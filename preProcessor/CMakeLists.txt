set(PREPROC_SRC
    ${COMMON_SRC_DIR}/Constants.f90
    ${COMMON_SRC_DIR}/MBinary.f90
    ${COMMON_SRC_DIR}/Elementary_functions.f90
    ${COMMON_SRC_DIR}/Identification.f90
    ${COMMON_SRC_DIR}/Environment.f90
    ${COMMON_SRC_DIR}/MNemohCal.f90
    Mesh.f90
    BodyConditions.f90
    Integration.f90
    Main.f90
    # Standalone entry: Main.f90 is now SUBROUTINE RUN_PRE (the merged NemohAll
    # target calls it in-process), so this file supplies PROGRAM for preProc.exe.
    EntryPre.f90
    # Hydrostatic / inertia stage, called by Main at the end of the model check.
    # It used to be the separate hydrosCal executable.
    ${PROJECT_SOURCE_DIR}/Mesh/coque.f90
    ${PROJECT_SOURCE_DIR}/Mesh/hydre.f90
    ${PROJECT_SOURCE_DIR}/Mesh/hydrostatic_cal.f90
    ${COMMON_SRC_DIR}/MDirectory.f90
    ${COMMON_SRC_DIR}/MConfig.f90
    ${COMMON_SRC_DIR}/MReport.f90
    ${COMMON_SRC_DIR}/MLog.f90)



add_executable(preProc ${PREPROC_SRC})

# Large stack (MinGW): the hydrostatic stage (hydre.f90 + hydrostatic_cal.f90)
# keeps panel- and node-sized arrays in automatic storage.  With -O3 and
# -fopenmp (which implies -frecursive) those arrays land on the stack, and the
# 2 MB default Windows stack overflows for meshes above roughly 4000 panels -
# the process dies with 0xC00000FD (SIGSEGV, no Fortran message) right after
# the model check, which looks like a corrupt mesh.  128 MB removes the limit.
if (WIN32 AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_link_options(preProc PRIVATE -Wl,--stack,134217728)
endif()

# Private module directory: two targets sharing one build directory
# would otherwise write the same .mod files and race under "make -j".
set_target_properties(preProc PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_preProc)
