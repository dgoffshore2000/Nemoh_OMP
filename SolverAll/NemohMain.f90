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
!   NEMOH - single-process driver for the three BEM stages
!
!   Before this file existed the pipeline was three executables and three
!   processes: preProc.exe (model check + hydrostatics), Solver.exe (BEM solve)
!   and postProc.exe (RAO / derived quantities).  Each of them is now an external
!   subroutine - RUN_PRE, RUN_SOLVER, RUN_POST - and this program calls them in
!   order inside one process, sharing the working directory and one logfile.txt.
!
!   Usage:
!       nemoh                      all three stages (what three .exe files did)
!       nemoh --upto=pre           model check + hydrostatics, then stop
!       nemoh --upto=solver        ... and solve, but skip post-processing
!       nemoh --pre | --solver | --post     short forms
!       nemoh --help
!
!   The model directory is the first argument that does not start with "-", as it
!   always was for the three separate executables; without one the current
!   directory is used.  Options are skipped there (Common/Identification.f90), so
!   "--upto=pre" is never mistaken for a directory name.
!
!   "pre" is the hydrostatics-only run because the hydrostatic stage lives inside
!   the model check and has no entry of its own any more.  Whether hydrostatics
!   are actually computed is decided by the "--- Hydrostatic ---" switch in
!   Nemoh.cal, not here: with Hydrostatic = 0 the preprocessing stage still runs
!   and simply leaves mesh/Kh.dat and the inertia files alone, and with
!   Hydrostatic = 2 the run stops here whatever the command line asked for, so
!   that a model can be marked "hydrostatics only" once and for all.
!
!   Every stage prints its own banner through LOG_STAGE, so logfile.txt keeps the
!   same [preProc] / [solver] / [postProc] separation it had with three processes.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New file: NemohAll.exe runs the three BEM stages in one
!       process. --upto=pre|solver|post stops after the selected
!       stage, the default is the full chain.
!     - The stages still exchange data through the same files, so the
!       output is byte-identical to the three-executable chain.
!     - "Hydrostatic = 2" in Nemoh.cal stops the chain after preProc
!       (the flag arrives through MNemohCal%STOP_AFTER_PRE), which
!       makes "pre" reachable from the model file as well.
!--------------------------------------------------------------------------------------

PROGRAM NEMOH

  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT, ERROR_UNIT

  ! "Hydrostatic = 2" in Nemoh.cal: the model asks for the hydrostatic stage and
  ! nothing else.  The flag is set by the Nemoh.cal reader inside RUN_PRE (see
  ! Common/MNemohCal.f90) and only read here, which is why it is a module
  ! variable and not part of the argument list of the stages.
  USE MNemohCal, ONLY: STOP_AFTER_PRE

  IMPLICIT NONE

  INTERFACE
    SUBROUTINE RUN_PRE()
    END SUBROUTINE RUN_PRE
    SUBROUTINE RUN_SOLVER()
    END SUBROUTINE RUN_SOLVER
    SUBROUTINE RUN_POST()
    END SUBROUTINE RUN_POST
  END INTERFACE

  INTEGER, PARAMETER :: STAGE_PRE    = 1
  INTEGER, PARAMETER :: STAGE_SOLVER = 2
  INTEGER, PARAMETER :: STAGE_POST   = 3

  INTEGER :: upto, nargs, i
  CHARACTER(LEN=256) :: arg

  upto  = STAGE_POST
  nargs = COMMAND_ARGUMENT_COUNT()

  DO i = 1, nargs
    CALL GET_COMMAND_ARGUMENT(i, arg)
    arg = ADJUSTL(arg)

    SELECT CASE (UP(TRIM(arg)))
    CASE ('-H', '--HELP', 'HELP')
      CALL PRINT_USAGE()
      STOP
    CASE ('--PRE', '--HYDRO', '--UPTO=PRE')
      upto = STAGE_PRE
    CASE ('--SOLVER', '--UPTO=SOLVER')
      upto = STAGE_SOLVER
    CASE ('--POST', '--ALL', '--UPTO=POST')
      upto = STAGE_POST
    CASE ('--UPTO')
      CALL DIE('--upto takes its value in the same argument, e.g. --upto=pre')
    CASE DEFAULT
      ! A non-option argument is the model directory.  Each stage reads it
      ! through ReadTID, so this program deliberately ignores it here.
      IF (LEN_TRIM(arg) > 0 .AND. arg(1:1) /= '-') CYCLE
      CALL DIE('unknown option "'//TRIM(arg)//'" (try --help)')
    END SELECT
  END DO

  ! Plain sequential calls.  The stage order is fixed because each one consumes
  ! what the previous one wrote (Normalvelocities.dat, the mesh files, the result
  ! files), so there is nothing to schedule and no useful way to skip an early
  ! stage.
  IF (upto >= STAGE_PRE)    CALL RUN_PRE()
  IF (STOP_AFTER_PRE) THEN
    ! Hydrostatic = 2 in Nemoh.cal.  The model, not the command line, decides:
    ! a file asking for the hydrostatics only must not be solved further because
    ! somebody forgot to pass --upto=pre.  "pre" is the stricter of the two, so
    ! the two ways of asking for the same thing never disagree.
    WRITE(OUTPUT_UNIT,'(A)') ' -- Hydrostatic = 2 in Nemoh.cal: stopping after preProc '//REPEAT('-',20)
    CALL FLUSH(OUTPUT_UNIT)
    ! Plain STOP, not "STOP 0": gfortran echoes the stop code to the console, and
    ! "STOP 0" after a deliberate stop reads like a failure.  A bare STOP still
    ! returns 0 to the caller.
    STOP
  END IF
  IF (upto >= STAGE_SOLVER) CALL RUN_SOLVER()
  IF (upto >= STAGE_POST)   CALL RUN_POST()

CONTAINS

  ! Upper-case copy so the options are accepted in any case.
  FUNCTION UP(s) RESULT(r)
    CHARACTER(LEN=*), INTENT(IN) :: s
    CHARACTER(LEN=LEN(s))        :: r
    INTEGER :: k, c

    r = s
    DO k = 1, LEN(s)
      c = IACHAR(s(k:k))
      IF (c >= 97 .AND. c <= 122) r(k:k) = ACHAR(c - 32)
    END DO
  END FUNCTION UP

  SUBROUTINE PRINT_USAGE()
    WRITE(OUTPUT_UNIT,'(A)') 'nemoh - single-process BEM pipeline (pre -> solve -> post)'
    WRITE(OUTPUT_UNIT,'(A)') ''
    WRITE(OUTPUT_UNIT,'(A)') 'usage: nemoh [--upto=STAGE] [model directory]'
    WRITE(OUTPUT_UNIT,'(A)') ''
    WRITE(OUTPUT_UNIT,'(A)') '  --upto=pre       model check + hydrostatics, then stop'
    WRITE(OUTPUT_UNIT,'(A)') '  --upto=solver    model check + hydrostatics + BEM solve'
    WRITE(OUTPUT_UNIT,'(A)') '  --upto=post      the three stages (default)'
    WRITE(OUTPUT_UNIT,'(A)') ''
    WRITE(OUTPUT_UNIT,'(A)') '  --pre, --solver, --post are short for the above.'
    WRITE(OUTPUT_UNIT,'(A)') ''
    WRITE(OUTPUT_UNIT,'(A)') 'Without an option all three stages run in one process.'
    WRITE(OUTPUT_UNIT,'(A)') 'A non-option argument is the model directory (default: current).'
    WRITE(OUTPUT_UNIT,'(A)') 'Hydrostatics follow the "--- Hydrostatic ---" switch in Nemoh.cal:'
    WRITE(OUTPUT_UNIT,'(A)') '  0 = do not compute them, 1 = compute them and carry on,'
    WRITE(OUTPUT_UNIT,'(A)') '  2 = compute them and stop right after preProc.'
    WRITE(OUTPUT_UNIT,'(A)') 'A 2 in the model file wins over --upto=solver / --upto=post.'
  END SUBROUTINE PRINT_USAGE

  SUBROUTINE DIE(msg)
    CHARACTER(LEN=*), INTENT(IN) :: msg

    WRITE(ERROR_UNIT,'(A)') 'nemoh: '//TRIM(msg)
    CALL PRINT_USAGE()
    CALL FLUSH(6)   ! stdout first: the message above must not be lost
    ERROR STOP 2
  END SUBROUTINE DIE

END PROGRAM NEMOH
