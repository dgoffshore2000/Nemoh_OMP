!--------------------------------------------------------------------------------------
!   Standalone entry point for the preprocessing stage.
!
!   Main.f90 used to be PROGRAM Main and now holds SUBROUTINE RUN_PRE, so that the
!   merged NemohAll program can call it in-process.  This six-line driver keeps
!   preProc.exe available as a separate executable: it is what the regression
!   tests compare against, and it is the fallback for anything that still calls
!   the three stages one by one.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH V1.0 (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.74, development of 1.75 (2026-11)
!
!   Changes in this file
!     - New file: six-line driver that keeps preProc.exe available
!       now that Main.f90 holds SUBROUTINE RUN_PRE.
!--------------------------------------------------------------------------------------

PROGRAM PREPROC

  IMPLICIT NONE

  INTERFACE
    SUBROUTINE RUN_PRE()
    END SUBROUTINE RUN_PRE
  END INTERFACE

  CALL RUN_PRE()

END PROGRAM PREPROC
