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
!   Contributors list:
!   - R. Kurnia
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - A log file already held open by the caller no longer aborts
!       the stage with "Permission denied": the file write is skipped
!       and the terminal echo carries the text.
!     - Duplicated date/time lines on screen were removed.
!--------------------------------------------------------------------------------------

MODULE MLogFile

  IMPLICIT NONE

  PUBLIC       ::  WRITE_LOGFILE,START_RECORD_TIME
  !  CPU TIME
  INTEGER,parameter, public  :: IdAppend=1      !Append writing to a file
  INTEGER,parameter, public  :: IdStartLog=0    !Starting a new file
  INTEGER,parameter, public  :: IdprintTerm=1   !print to the terminal
  INTEGER,parameter, public  :: IdNoprintTerm=0 !Not print to the terminal
CONTAINS

  SUBROUTINE WRITE_LOGFILE(logfile,textToBeWritten,FlagW,FlagWTerm)

        CHARACTER(LEN=*) logfile,textToBeWritten
        INTEGER u,FlagW,FlagWTerm
        INTEGER :: IOS
        IF (FlagW==IdStartLog) THEN
                OPEN(NEWUNIT=u, FILE=logfile, ACTION='WRITE', IOSTAT=IOS)
        ELSE
                OPEN(NEWUNIT=u, FILE=logfile, ACTION='WRITE',POSITION='APPEND', IOSTAT=IOS)
        ENDIF
        ! The log file may already be held open by the caller: "prog >> logfile.txt"
        ! keeps the handle for the whole run, and a log=file configuration points
        ! unit 6 at the same path.  A failed OPEN used to abort the stage with a
        ! "Permission denied" runtime error; instead, skip the file write and let
        ! the terminal echo below carry the text (which lands in the same file when
        ! the caller redirected stdout to it).
        IF (IOS==0) THEN
                WRITE(u,*) textToBeWritten
                CLOSE(u)
        END IF
        IF (FlagWTerm == IdprintTerm) THEN
        WRITE(*,*) textToBeWritten
        END IF
  END SUBROUTINE

  SUBROUTINE START_RECORD_TIME(tcpu_start,logfile,FlagW)
        CHARACTER(LEN=*) logfile
        INTEGER,DIMENSION(8)    :: DATETIMEVAL
        CHARACTER(LEN=1000)     :: textToBeWritten
        INTEGER                 :: FlagW
        REAL                    :: tcpu_start

        CALL CPU_TIME(tcpu_start)
        CALL DATE_AND_TIME(VALUES=DATETIMEVAL)

        ! Log-file only (term flag 0): the stage banner already carries the
        ! start time on screen, and repeating the date and the time of day two
        ! lines below it was pure noise.  The log keeps it, because the log is
        ! append-only over many runs and each entry has to identify itself.
        CALL WRITE_LOGFILE(logfile,' STARTING TIME:',FlagW,0)
        WRITE(textToBeWritten,*)  ' Date: ',DATETIMEVAL(3),'-',DATETIMEVAL(2),'-',DATETIMEVAL(1)
        CALL WRITE_LOGFILE(logfile,TRIM(textToBeWritten),IDAppend,0)
        WRITE(textToBeWritten,*) ' Time: ',DATETIMEVAL(5),':',DATETIMEVAL(6),':',DATETIMEVAL(7)
        CALL WRITE_LOGFILE(logfile,TRIM(textToBeWritten),IDAppend,0)
  END SUBROUTINE

  !------------------------------------------------------------------------------------
  ! Close one timed section.
  !
  ! CPU_TIME returns the CPU seconds consumed by *every* thread added together, so on
  ! an n-thread run it is roughly n times the time the user actually waited.  Reporting
  ! it alone (as the original code did) made a 3-minute run look like a 50-minute one.
  ! When the caller passes the wall clock, both are written and the ratio is spelled
  ! out; the wall clock is the figure to quote.
  !------------------------------------------------------------------------------------
  SUBROUTINE END_RECORD_TIME(tcpu_start,logfile,wall_clock,Echo)
        CHARACTER(LEN=*) logfile
        INTEGER,DIMENSION(8)    :: DATETIMEVAL
        CHARACTER(LEN=1000)     :: textToBeWritten
        INTEGER                 :: FlagW
        REAL                    :: tcpu_start,tcpu_finish,comptime
        REAL,OPTIONAL,INTENT(IN):: wall_clock
        ! A stage that formats its own closing summary (the solver, which puts the
        ! two numbers in the timing table) passes Echo=.FALSE. so that they are not
        ! printed twice in two different layouts.
        LOGICAL,OPTIONAL,INTENT(IN) :: Echo
        INTEGER :: FlagTerm

        FlagTerm = IdprintTerm
        IF (PRESENT(Echo)) THEN
                IF (.NOT. Echo) FlagTerm = IdNoprintTerm
        END IF

        CALL CPU_TIME(tcpu_finish)
        comptime=tcpu_finish-tcpu_start
        IF (PRESENT(wall_clock)) THEN
                WRITE(textToBeWritten,'(A,F11.1,A)')                              &
                     '  Elapsed (wall clock)                 ', wall_clock, ' [s]'
                CALL WRITE_LOGFILE(logfile,TRIM(textToBeWritten),IDAppend,FlagTerm)
                WRITE(textToBeWritten,'(A,F11.1,A,F6.1,A)')                       &
                     '  Computation time (CPU, all threads)  ', comptime, &
                     ' [s]  = ', comptime/MAX(wall_clock,1.0), 'x wall'
        ELSE
                WRITE(textToBeWritten,'(A,F11.1,A)')                              &
                     '  Computation time (CPU, all threads)  ', comptime, ' [s]'
        END IF
        CALL WRITE_LOGFILE(logfile,TRIM(textToBeWritten),IDAppend,FlagTerm)
  END SUBROUTINE
END MODULE
