!--------------------------------------------------------------------------------------
!
!    Copyright (C) 2026 - Gao Wei
!
!    Part of Nemoh_OMP, a fork of NEMOH.  This file does not exist upstream;
!    the routines it holds are either new or taken from NEMOH sources, and the
!    parts taken from NEMOH stay under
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
!--------------------------------------------------------------------------------------
!   Unified run log for the whole 8-stage chain.
!
!   Every executable prints a stage banner ("=== [stage] start ...") on its
!   standard output; the launcher (run_all.sh, run.bat, or your own wrapper) copies that stream
!   into <working dir>/logfile.txt, so a single file holds the full history of a
!   run, split into one section per stage, while the terminal / a web view
!   keeps receiving the live stream.
!
!   Public entry points:
!     LOG_NAME            file name of the unified log ('logfile.txt')
!     LOG_STAGE(wd, tag)  print a stage banner on stdout (and, with log = file,
!                         after pointing stdout at the log file)
!     LOG_NOTE(wd, text)  append one plain line directly to the log file
!     LOG_RESET(wd)       truncate the log (used by a driver at the start of a run)
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: stage banner, timestamps and logfile.txt handling.
!     - REDIRECT_STDOUT lets every stage append to the same log file,
!       with unit 6 pointed at it.
!--------------------------------------------------------------------------------------

MODULE M_LOG
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT
  USE M_CONFIG, ONLY: CFG_LOG
  USE M_REPORT, ONLY: REPORT_BANNER, REPORT_STARTUP
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: LOG_NAME
  PUBLIC :: LOG_STAGE
  PUBLIC :: LOG_NOTE
  PUBLIC :: LOG_RESET
  PUBLIC :: LOG_TIMESTAMP

  CHARACTER(LEN=*), PARAMETER :: LOG_NAME = 'logfile.txt'

  ! Set once the standard output has been pointed at the log file (log = file).
  LOGICAL, SAVE :: STDOUT_REDIRECTED = .FALSE.

CONTAINS

  !------------------------------------------------------------------------------------
  ! Stage banner: makes it obvious in one file where each executable started.
  ! It is written to the standard output only.  Every launcher (run_all.sh,
  ! run.bat or your own wrapper) copies that stream into logfile.txt, so the file keeps one
  ! banner per stage without a duplicate when stdout is already redirected to the
  ! very same file.  In "log = file" mode the standard output *is* the log file.
  !
  ! The layout itself lives in M_REPORT so that all three stages share one look.
  ! TITLE says what the stage does ("model check", "solve BEM", ...); without it
  ! only the executable name is shown.
  !------------------------------------------------------------------------------------
  SUBROUTINE LOG_STAGE(WD, TAG, TITLE)
    CHARACTER(LEN=*), INTENT(IN) :: WD, TAG   ! WD is kept for caller compatibility
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: TITLE
    LOGICAL :: FRESH

    CALL REDIRECT_STDOUT(WD)
    ! Identity block first: who wrote this, what it computes, and above all
    ! which directory is being solved.  Once per process, so the merged
    ! executable shows it above the first stage only.
    CALL REPORT_STARTUP(WD, FRESH)
    IF (PRESENT(TITLE)) THEN
      CALL REPORT_BANNER(TAG, TITLE, TOP=.NOT. FRESH)
    ELSE
      CALL REPORT_BANNER(TAG, TOP=.NOT. FRESH)
    END IF
  END SUBROUTINE LOG_STAGE

  !------------------------------------------------------------------------------------
  ! log = file: point stdout at the log so every WRITE(*,...) lands in the file.
  ! Only the standard output is redirected - diagnostics from ERROR STOP still go to
  ! stderr, so a crash never becomes invisible.  Failure to open is not fatal.
  !------------------------------------------------------------------------------------
  SUBROUTINE REDIRECT_STDOUT(WD)
    CHARACTER(LEN=*), INTENT(IN) :: WD
    INTEGER :: IOS

    IF (STDOUT_REDIRECTED) RETURN
    IF (CFG_LOG /= 1) RETURN

    OPEN(UNIT=OUTPUT_UNIT, FILE=TRIM(WD)//'/'//LOG_NAME, ACCESS='SEQUENTIAL', &
         FORM='FORMATTED', ACTION='WRITE', POSITION='APPEND', STATUS='UNKNOWN', IOSTAT=IOS)
    IF (IOS == 0) STDOUT_REDIRECTED = .TRUE.
  END SUBROUTINE REDIRECT_STDOUT

  !------------------------------------------------------------------------------------
  SUBROUTINE LOG_NOTE(WD, TEXT)
    CHARACTER(LEN=*), INTENT(IN) :: WD, TEXT
    CALL LOG_RAW(WD, TEXT)
  END SUBROUTINE LOG_NOTE

  !------------------------------------------------------------------------------------
  ! Start a fresh log for one run (a driver calls this before the first stage).
  ! A failure here is not fatal: the stages simply append to the existing file.
  !------------------------------------------------------------------------------------
  SUBROUTINE LOG_RESET(WD)
    CHARACTER(LEN=*), INTENT(IN) :: WD
    INTEGER :: U, IOS

    OPEN(NEWUNIT=U, FILE=TRIM(WD)//'/'//LOG_NAME, STATUS='REPLACE', &
         ACTION='WRITE', IOSTAT=IOS)
    IF (IOS == 0) CLOSE(U)
  END SUBROUTINE LOG_RESET

  !------------------------------------------------------------------------------------
  ! One line, open-append-close.  The file is never kept open, so the log can also be
  ! written by an external tee/copy running at the same time.
  !------------------------------------------------------------------------------------
  SUBROUTINE LOG_RAW(WD, LINE)
    CHARACTER(LEN=*), INTENT(IN) :: WD, LINE
    INTEGER :: U, IOS

    OPEN(NEWUNIT=U, FILE=TRIM(WD)//'/'//LOG_NAME, ACCESS='SEQUENTIAL', &
         FORM='FORMATTED', ACTION='WRITE', POSITION='APPEND', STATUS='UNKNOWN', IOSTAT=IOS)
    IF (IOS /= 0) RETURN
    WRITE(U,'(A)') TRIM(LINE)
    CLOSE(U)
  END SUBROUTINE LOG_RAW

  !------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------
  ! Public stamp for the run banners written by the stages.
  !------------------------------------------------------------------------------------
  FUNCTION LOG_TIMESTAMP() RESULT(S)
    CHARACTER(LEN=19) :: S
    S = NOW_TEXT()
  END FUNCTION LOG_TIMESTAMP

  FUNCTION NOW_TEXT() RESULT(S)
    CHARACTER(LEN=19) :: S
    INTEGER           :: V(8)

    CALL DATE_AND_TIME(VALUES=V)
    WRITE(S,'(I4.4,"-",I2.2,"-",I2.2," ",I2.2,":",I2.2,":",I2.2)') &
         V(1), V(2), V(3), V(5), V(6), V(7)
  END FUNCTION NOW_TEXT

END MODULE M_LOG
