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
!--------------------------------------------------------------------------------------
!
!   Directory creation, portable across Windows (MinGW) and Unix.
!
!   The original code created directories with SYSTEM('mkdir ...'), which is
!   unreliable under MinGW/Windows: the call may fail silently and every first
!   run on a fresh directory tree then crashes with an obscure error.  This
!   module replaces those calls with a direct C-library mkdir plus a small
!   recursive wrapper, so an executable can set up its own output tree.
!
!   Public entry points:
!     ENSURE_DIR(path)       create one directory, parents included; no-op if
!                            it already exists
!     ENSURE_TREE_HYDRO(wd)  hydrostatic stage  : Mechanics/, mesh/ (hydrosCal
!                            writes KH/GC/Inertia into mesh/ as well)
!     ENSURE_TREE_BEM(wd)    first-order BEM  : results/ + its subdirectories.
!                            Motion/ and mesh/ are created on demand by the
!                            code that actually writes into them.
!     ENSURE_TREE_QTF(wd)    second-order QTF : QTFPreprocOut/, results/QTF
!
!   Each executable only sets up the tree of its own stage, so a fresh run of
!   e.g. the QTF chain no longer creates directories it will never touch.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: ENSURE_DIR and ENSURE_TREE_* replace the directory
!       creation that went through SYSTEM("mkdir"), which failed
!       silently on Windows paths.
!--------------------------------------------------------------------------------------

MODULE M_DIRECTORY
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ENSURE_DIR
  PUBLIC :: ENSURE_TREE_HYDRO
  PUBLIC :: ENSURE_TREE_BEM
  PUBLIC :: ENSURE_TREE_QTF
  PUBLIC :: DELETE_IF_EXISTS

  INTERFACE
#ifdef _WIN32
    ! msvcrt _mkdir(const char *) - one argument
    FUNCTION C_MKDIR(PATH) BIND(C, NAME="_mkdir")
#else
    ! POSIX mkdir(const char *, mode_t) - second argument by value
    FUNCTION C_MKDIR(PATH, MODE) BIND(C, NAME="mkdir")
#endif
      IMPORT
      CHARACTER(KIND=C_CHAR), DIMENSION(*) :: PATH
      INTEGER(C_INT)                       :: C_MKDIR
    END FUNCTION C_MKDIR
  END INTERFACE

CONTAINS

  !------------------------------------------------------------------------------------
  ! Create PATH, including any missing parent.  Harmless no-op when it exists.
  !------------------------------------------------------------------------------------
  SUBROUTINE ENSURE_DIR(PATH_IN)
    CHARACTER(LEN=*), INTENT(IN) :: PATH_IN
    CHARACTER(LEN=LEN(PATH_IN)+4) :: PATH
    INTEGER :: I

    IF (LEN_TRIM(PATH_IN) == 0) RETURN

    PATH = PATH_IN
    ! A trailing separator would make the recursive walk re-create the parent:
    ! drop it ("path/" -> "path").
    I = LEN_TRIM(PATH)
    IF (I > 1 .AND. (PATH(I:I) == '/' .OR. PATH(I:I) == '\')) PATH(I:I) = ' '

    ! Walk from the left and create every missing level.  Starting at I=2 skips
    ! nothing that matters: "D:" and "/" both exist and MKDIR_ONE no-ops on them.
    DO I = 2, LEN_TRIM(PATH) - 1
      IF (PATH(I:I) == '/' .OR. PATH(I:I) == '\') CALL MKDIR_ONE(PATH(1:I-1))
    END DO
    CALL MKDIR_ONE(TRIM(PATH))

  END SUBROUTINE ENSURE_DIR

  !------------------------------------------------------------------------------------
  ! Delete a file if it exists (stale output from a previous run).  Failure to open
  ! (locked by another process, permission) is reported but not fatal: the program
  ! will overwrite the file later anyway; the cleanup only prevents a *stale* file
  ! from being mistaken for current output when a later stage of the chain crashes.
  !------------------------------------------------------------------------------------
  SUBROUTINE DELETE_IF_EXISTS(PATH)
    CHARACTER(LEN=*), INTENT(IN) :: PATH
    LOGICAL :: exists
    INTEGER :: u, ios

    INQUIRE(FILE=TRIM(PATH), EXIST=exists)
    IF (.NOT. exists) RETURN
    OPEN(NEWUNIT=u, FILE=TRIM(PATH), STATUS='OLD', ACTION='READWRITE', IOSTAT=ios)
    IF (ios == 0) THEN
      CLOSE(u, STATUS='DELETE', IOSTAT=ios)
      IF (ios /= 0) WRITE(*,'(A,A,A)') '  [warn]  could not delete stale file: ', TRIM(PATH)
    ELSE
      OPEN(NEWUNIT=u, FILE=TRIM(PATH), STATUS='OLD', ACTION='READ', IOSTAT=ios)
      IF (ios == 0) THEN
        CLOSE(u, STATUS='DELETE', IOSTAT=ios)
        IF (ios /= 0) WRITE(*,'(A,A,A)') '  [warn]  could not delete stale file: ', TRIM(PATH)
      ELSE
        WRITE(*,'(A,A,A)') '  [warn]  stale file is locked, left in place: ', TRIM(PATH)
      END IF
    END IF

  END SUBROUTINE DELETE_IF_EXISTS

  !------------------------------------------------------------------------------------
  ! Stage trees.  Every executable calls its own stage's routine once at
  ! start-up, which removes the "pre-create the directories by hand"
  ! requirement that existed because SYSTEM('mkdir') did not work on Windows.
  !------------------------------------------------------------------------------------

  ! Hydrostatic stage (hydrosCal): writes Mechanics/ and also KH/GC/Inertia
  ! files into mesh/.
  SUBROUTINE ENSURE_TREE_HYDRO(WD)
    CHARACTER(LEN=*), INTENT(IN) :: WD

    CALL ENSURE_DIR(TRIM(WD)//'/mesh')
    CALL ENSURE_DIR(TRIM(WD)//'/Mechanics')

  END SUBROUTINE ENSURE_TREE_HYDRO

  ! First-order BEM stage (preProc / solver / postProc): the results subtree.
  ! mesh/ is written by preProc (standardised L12/L10) and is ensured there;
  ! Motion/ (RAO output) is ensured by SAVE_RAO.
  SUBROUTINE ENSURE_TREE_BEM(WD)
    CHARACTER(LEN=*), INTENT(IN) :: WD

    CALL ENSURE_DIR(TRIM(WD)//'/results')
    CALL ENSURE_DIR(TRIM(WD)//'/results/Forces')
    ! no results/Kochin sub-directory any more: the Kochin spectra stay in memory
    ! and are handed over to postProc as the single file results/Kochin.dat
    CALL ENSURE_DIR(TRIM(WD)//'/results/freesurface')
    CALL ENSURE_DIR(TRIM(WD)//'/results/pressure')
    CALL ENSURE_DIR(TRIM(WD)//'/results/sources')

  END SUBROUTINE ENSURE_TREE_BEM

  ! Second-order QTF stage (QTFpreProc / QTFsolver / QTFpostProc).
  SUBROUTINE ENSURE_TREE_QTF(WD)
    CHARACTER(LEN=*), INTENT(IN) :: WD

    CALL ENSURE_DIR(TRIM(WD)//'/QTFPreprocOut')
    CALL ENSURE_DIR(TRIM(WD)//'/results/QTF')

  END SUBROUTINE ENSURE_TREE_QTF

  !------------------------------------------------------------------------------------
  ! One level of the tree.  Returns silently when the directory exists (the C
  ! mkdir reports EEXIST in that case, which is filtered here).
  !------------------------------------------------------------------------------------
  SUBROUTINE MKDIR_ONE(PATH)
    CHARACTER(LEN=*), INTENT(IN) :: PATH
    INTEGER(C_INT) :: STAT
    LOGICAL :: EXIST

    INQUIRE(FILE=TRIM(PATH)//'/.', EXIST=EXIST)
    IF (EXIST) RETURN

#ifdef _WIN32
    STAT = C_MKDIR(TRIM(PATH) // C_NULL_CHAR)
#else
    STAT = C_MKDIR(TRIM(PATH) // C_NULL_CHAR, INT(INT(Z'1ED',C_INT),C_INT)) ! 0755
#endif
    IF (STAT /= 0) THEN
      ! Re-check: another process may have created it between the INQUIRE and
      ! this call.  Anything else is a real problem the caller will hit anyway,
      ! so report it here where the path is known.
      INQUIRE(FILE=TRIM(PATH)//'/.', EXIST=EXIST)
      IF (.NOT. EXIST) THEN
        WRITE(*,'(A)')        ' [directory] WARNING: could not create '//TRIM(PATH)
        WRITE(*,'(A,I0,A)')   ' [directory]          mkdir exit status = ', STAT
      END IF
    END IF

  END SUBROUTINE MKDIR_ONE

END MODULE M_DIRECTORY
