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
! Nemoh 1.6 - QTFall.exe : the complete second-order (QTF) pipeline in ONE process.
!
! Replaces the three-process chain
!     QTFpreProc.exe -> QTFsolver.exe -> QTFpostProc.exe
! The three stage bodies are the unchanged subroutines RUN_QTF_PREPROCESSOR,
! RUN_QTF_SOLVER and RUN_QTF_POSTPROCESSOR in their original directories; this
! driver only calls them in order.  Therefore:
!   * the working directory is still the case directory (cwd) and the optional
!     first command-line argument is still the case path (ReadTID);
!   * nemoh.conf / input_solver.txt are loaded exactly once (M_CONFIG is SAVE
!     based, LOAD_CONFIG returns on later calls);
!   * standard output is redirected at most once (M_LOG is SAVE based);
!   * every stage opens and closes its own files, so no Fortran unit leaks
!     across a stage boundary;
!   * the three stage banners stay in the log, one section per stage.
!
! Exit codes: 0 = success, 11 = QTFpreProc failed, 12 = QTFsolver failed,
! 13 = QTFpostProc failed.  A Fortran runtime error aborts the process; the
! last stage banner in the log then identifies the failing stage.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New file: QTFall.exe, the three QTF stages in one process.
!     - Calls RUN_QTF_PREPROCESSOR / RUN_QTF_SOLVER /
!       RUN_QTF_POSTPROCESSOR in order; the stage bodies are
!       unchanged, so the file contract between them is untouched.
!--------------------------------------------------------------------------------------

PROGRAM QTFall
  IMPLICIT NONE
  INTEGER :: RC

  WRITE(*,'(A)') '  QTF pipeline | QTFpreProc -> QTFsolver -> QTFpostProc (one process)'

  CALL RUN_QTF_PREPROCESSOR(RC)
  IF (RC /= 0) THEN
    WRITE(*,'(A,I0,A)') ' [QTFall] QTFpreProc failed (rc = ', RC, '), pipeline aborted.'
    CALL EXIT(11)
  END IF

  CALL RUN_QTF_SOLVER(RC)
  IF (RC /= 0) THEN
    WRITE(*,'(A,I0,A)') ' [QTFall] QTFsolver failed (rc = ', RC, '), pipeline aborted.'
    CALL EXIT(12)
  END IF

  CALL RUN_QTF_POSTPROCESSOR(RC)
  IF (RC /= 0) THEN
    WRITE(*,'(A,I0,A)') ' [QTFall] QTFpostProc failed (rc = ', RC, '), pipeline aborted.'
    CALL EXIT(13)
  END IF

END PROGRAM QTFall
