!--------------------------------------------------------------------------------------
!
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
!
!   Contributors list:
!   - A. Babarit
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - ReadTID takes the first argument that does not start with "-",
!       so "--upto=pre" is not mistaken for the model directory.
!     - The historical "preProc.exe <dir>" usage is unchanged.
!--------------------------------------------------------------------------------------

MODULE MIdentification

  ! Definition of TYPE TID
  TYPE TID
    CHARACTER(LEN=80) :: ID
    INTEGER :: lID
  END TYPE TID

CONTAINS

  SUBROUTINE ReadTID(ID)
    ! Model directory from the command line.
    !
    ! The directory is the first argument that does not start with "-".  Options
    ! are skipped so that the merged program can be told which stages to run
    ! ("--upto=pre") without that word being mistaken for a directory name.  The
    ! historical "preProc.exe <dir>" usage is unchanged, and with no argument at
    ! all the current directory is used, exactly as before.

    IMPLICIT NONE
    TYPE(TID) :: ID
    INTEGER :: k, n, L
    CHARACTER(LEN=1024) :: arg

    ID%ID = "."
    n = COMMAND_ARGUMENT_COUNT()
    DO k = 1, n
      CALL GET_COMMAND_ARGUMENT(k, arg)
      arg = ADJUSTL(arg)
      L = LEN_TRIM(arg)
      IF (L == 0) CYCLE
      IF (arg(1:1) == '-') CYCLE          ! an option, not a directory
      ID%ID = arg(1:MIN(L, LEN(ID%ID)))
      EXIT
    END DO
    ID%lID = LEN(TRIM(ID%ID)) ! for legacy...

  END SUBROUTINE

END MODULE MIdentification
