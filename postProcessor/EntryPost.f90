!--------------------------------------------------------------------------------------
!   Standalone entry point for the post-processing stage.
!
!   Main.f90 used to be PROGRAM Main and now holds SUBROUTINE RUN_POST, so that the
!   merged NemohAll program can call it in-process.  This driver keeps postProc.exe
!   available as a separate executable.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH V1.0 (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.74, development of 1.75 (2026-11)
!
!   Changes in this file
!     - New file: six-line driver that keeps postProc.exe available
!       now that Main.f90 holds SUBROUTINE RUN_POST.
!--------------------------------------------------------------------------------------

PROGRAM POSTPROC

  IMPLICIT NONE

  INTERFACE
    SUBROUTINE RUN_POST()
    END SUBROUTINE RUN_POST
  END INTERFACE

  CALL RUN_POST()

END PROGRAM POSTPROC
