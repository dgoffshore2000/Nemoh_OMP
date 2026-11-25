!--------------------------------------------------------------------------------------
!
!    Copyright (C) 2026 - Gao Wei
!
!    Part of Nemoh_OMP, a fork of NEMOH
!    (NEMOH: Copyright (C) 2022 - LHEEA Lab., Ecole Centrale de Nantes, UMR CNRS 6598)
!
!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.
!
!    You should have received a copy of the GNU General Public License
!    along with this program.  If not, see <http://www.gnu.org/licenses/>.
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
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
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
