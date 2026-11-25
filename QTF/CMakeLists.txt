set(QTF_COMMON_SRC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/Common)

# The three stage targets are optional (NEMOH_STAGE_EXES, see the top-level
# CMakeLists): they exist only for byte-for-byte regression of the stages.
if(NEMOH_STAGE_EXES)
    add_subdirectory(PreProcessor)
    add_subdirectory(PostProcessor)
    add_subdirectory(Solver)
endif()

# 1.6: single-process QTF pipeline (QTFall.exe).  This is the program that ships.
add_subdirectory(All)
