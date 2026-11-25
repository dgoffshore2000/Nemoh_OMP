
set(MESH_SRC
    ${COMMON_SRC_DIR}/Identification.f90
    calCol.f90
    coque.f90
    ExMaillage.f90
    hydre.f90
    Mailleur.f90
    mesh.f90
    ${COMMON_SRC_DIR}/MDirectory.f90
    ${COMMON_SRC_DIR}/MConfig.f90
    ${COMMON_SRC_DIR}/MReport.f90
    ${COMMON_SRC_DIR}/MLog.f90)



add_executable(mesh ${MESH_SRC})

# Private module directory: two targets sharing one build directory
# would otherwise write the same .mod files and race under "make -j".
set_target_properties(mesh PROPERTIES Fortran_MODULE_DIRECTORY
                      ${CMAKE_CURRENT_BINARY_DIR}/mod_mesh)

# hydrosCal is no longer a stand-alone executable: hydrostatic_cal.f90 is now a
# module (M_HYDROSTATIC) called by the preProcessor, so "model check + hydrostatics"
# is a single program.  coque.f90 / hydre.f90 stay here because mesh.f90 uses them.
