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
! Nemoh 1.6 - QTF stage wrapper.
!
! The stage body used to be "PROGRAM Main".  It is now the callable subroutine
! RUN_QTF_POSTPROCESSOR in Main.f90 so that QTFall.exe can run the whole QTF
! chain in one process.  This wrapper keeps the legacy QTFpostProc.exe target
! (and therefore the old three-exe chain) available for regression checks.
!
! No numerical code lives here.  The first command-line argument, when present,
! is still the case directory, read by ReadTID inside the stage.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New file: keeps the legacy QTFpostProc.exe entry point for the
!       old three-executable chain and for regression checks.
!--------------------------------------------------------------------------------------

PROGRAM Main
  IMPLICIT NONE
  INTEGER :: RC

  CALL RUN_QTF_POSTPROCESSOR(RC)
  IF (RC /= 0) THEN
    WRITE(*,'(A,I0)') ' [QTFpostProc] stage failed, rc = ', RC
    CALL EXIT(RC)
  END IF
END PROGRAM Main
