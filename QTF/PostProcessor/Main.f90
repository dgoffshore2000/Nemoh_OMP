!--------------------------------------------------------------------------------------
!    Copyright (C) 2022 - LHEEA Lab., Ecole Centrale de Nantes, UMR CNRS 6598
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
!   Contributors list:
!    - Ruddy Kurnia (ECN)
!--------------------------------------------------------------------------------------
!
!   NEMOH2 - second order (QTF) - Postprocessing module
!   MAIN PROGRAM
!   Description:  producing QTF output as the WAMIT QTF output format
!
!--------------------------------------------------------------------------------------
! 1.6 QTF merge: callable stage for QTFall.exe; Standalone.f90 keeps the
! legacy QTFpostProc.exe entry point.
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - PROGRAM Main became SUBROUTINE RUN_QTF_POSTPROCESSOR for QTFall;
!       Standalone.f90 keeps the legacy QTFpostProc.exe entry point.
!     - Directory tree, configuration and log stage set up at entry.
!--------------------------------------------------------------------------------------

SUBROUTINE RUN_QTF_POSTPROCESSOR(RC)
!       Used modules
        USE MIdentification
        USE MNemohCal,          ONLY: TNemCal,READ_TNEMOHCAL
        USE MQPostproc,         ONLY: READWRITE_QTFDATA
        USE M_DIRECTORY
        USE M_CONFIG, ONLY: LOAD_CONFIG
        USE M_LOG, ONLY: LOG_STAGE, LOG_NAME
!
        IMPLICIT NONE
        INTEGER, INTENT(OUT) :: RC       ! 0 = success
!
!       Variables declaration
        TYPE(TID)       :: ID
        TYPE(TNemCal)   :: inpNEMOHCAL
!
!       Read input files
        RC = 0
        CALL ReadTID(ID)
        CALL ENSURE_TREE_QTF(TRIM(ID%ID))
        CALL LOAD_CONFIG(TRIM(ID%ID))
        CALL LOG_STAGE(TRIM(ID%ID), 'QTFpostProc')
        CALL READ_TNEMOHCAL(TRIM(ID%ID),inpNEMOHCAL)
        CALL READWRITE_QTFDATA(inpNEMOHCAL,TRIM(ID%ID))

END SUBROUTINE RUN_QTF_POSTPROCESSOR
