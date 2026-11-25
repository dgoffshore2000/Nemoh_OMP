!--------------------------------------------------------------------------------------
!   Standalone entry point for the BEM solving stage.
!
!   NEMOH.f90 used to be PROGRAM Main and now holds SUBROUTINE RUN_SOLVER, so that
!   the merged NemohAll program can call it in-process.  This driver keeps
!   solver.exe (Solver.exe on deployment) available as a separate executable.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH V1.0 (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.74, development of 1.75 (2026-11)
!
!   Changes in this file
!     - New file: six-line driver that keeps solver.exe available now
!       that NEMOH.f90 holds SUBROUTINE RUN_SOLVER.
!--------------------------------------------------------------------------------------

PROGRAM SOLVER

  IMPLICIT NONE

  INTERFACE
    SUBROUTINE RUN_SOLVER()
    END SUBROUTINE RUN_SOLVER
  END INTERFACE

  CALL RUN_SOLVER()

END PROGRAM SOLVER
