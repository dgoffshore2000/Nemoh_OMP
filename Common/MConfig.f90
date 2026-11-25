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
! M_CONFIG - one place for the run-time options of the whole chain.
!
! Historically the solver options were positional lines in input_solver.txt while the
! run-time switches were environment variables (NEMOH_MATRIX_MODE, NEMOH_PROGRESS, ...).
! Both are now merged into one optional key = value file, nemoh.conf, which is the
! control file of the WHOLE chain (preProc, solver, postProc, QTF*).  One file governs
! every executable; which one is used is printed by the start-up banner.
!
! Where it is looked for, first hit wins:
!     1) $NEMOH_CONF                  - explicit path, for scripts / CI
!     2) <working dir>/nemoh.conf      - the case folder (holds Nemoh.cal / mesh/)
!     3) <exe dir>/nemoh.conf          - "install next to the program" (shared control)
!
! Note 2 and 3 may be the same directory; it is then read once.  A nemoh.conf sitting
! beside the executables therefore applies to every case, while a case-local one
! overrides it.  Both are optional: without any file the built-in defaults apply.
!
!     ! nemoh.conf - comments start with ! or #
!     threads         = 8          ! OpenMP threads; 0/absent = keep OMP_NUM_THREADS
!     gq_order        = 2          ! Gauss quadrature order N, 1..4  (N*N points per panel)
!     eps_zmin        = 0.001      ! zmin = eps_zmin * body diameter
!     green_max_kr    = 99.7       ! tabulated kR limit of the 2nd Green function part;
!                                  ! pairs beyond it use the asymptotic form.  Lowering it
!                                  ! trades accuracy for speed - measured on the FPU mesh:
!                                  ! kR=10 gave no speed-up at all (very few pairs qualify),
!                                  ! so leave it at the default unless re-benchmarked.
!     solver          = lu         ! lu | gauss (same kernel: LU once + solve every RHS)
!                                  ! invert: legacy explicit inverse, 3-4x slower, only to
!                                  !         reproduce pre-2026 output (gmres disabled)
!     gmres_restart   = 10         ! only meaningful for the (disabled) gmres path
!     gmres_tol       = 1e-5
!     gmres_maxit     = 1000
!     matrix          = auto       ! auto | shared | private   (influence-matrix storage)
!     matrix_limit_mb = 512        ! auto picks "shared" above this many MB
!     progress        = plain      ! plain | bar | off
!     log             = console    ! console (stdout, driver captures it) | file (append to logfile.txt)
!
! Precedence, later wins:
!     built-in defaults  <  input_solver.txt  <  environment  <  nemoh.conf
!
! So an existing case with only input_solver.txt behaves exactly as before, scripts that
! export NEMOH_* still work, and nemoh.conf (when present) has the last word.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: nemoh.conf, one key = value file for the whole
!       chain (preProc, solver, postProc and every QTF stage).
!     - Layer order: default < input_solver.txt < environment <
!       nemoh.conf. LOAD_CONFIG / PRINT_CONFIG report which file won.
!--------------------------------------------------------------------------------------

MODULE M_CONFIG
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT
#ifdef _OPENMP
  USE OMP_LIB, ONLY: OMP_SET_NUM_THREADS, OMP_GET_MAX_THREADS
#endif
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: LOAD_CONFIG, PRINT_CONFIG
  PUBLIC :: CFG_THREADS, CFG_GQ_ORDER, CFG_EPS_ZMIN, CFG_SOLVER_ID
  PUBLIC :: CFG_GMRES_M, CFG_GMRES_TOL, CFG_GMRES_MAXIT
  PUBLIC :: CFG_MATRIX_MODE, CFG_MATRIX_LIMIT_MB, CFG_PROGRESS, CFG_LOG
  PUBLIC :: CFG_GREEN_MAX_KR
  PUBLIC :: CFG_FOUND, CFG_SRC

  ! OpenMP threads; 0 means "leave whatever OMP_NUM_THREADS says".
  INTEGER :: CFG_THREADS = 0

  ! Gauss quadrature order N (the code uses N*N points per panel).
  INTEGER :: CFG_GQ_ORDER = 2

  ! Minimum z of flow/source points, relative to the body diameter.
  REAL    :: CFG_EPS_ZMIN = 1.0E-3

  ! Upper kR of the tabulated region of the second Green function part; pairs
  ! with kR above it use the Hankel asymptotic expansion.  The default 99.7 is
  ! the historical value (the table is built out to that range).  Lowering it
  ! (e.g. 10) speeds the assembly up noticeably but changes the results by the
  ! asymptotic-versus-table difference: only use after validating against a
  ! reference (AQWA or the default run).
  REAL    :: CFG_GREEN_MAX_KR = 99.7

  ! 0 = Gauss elimination, 1 = LU, 2 = GMRES (disabled)
  INTEGER :: CFG_SOLVER_ID = 0
  INTEGER :: CFG_GMRES_M = 10
  REAL    :: CFG_GMRES_TOL = 1.0E-5
  INTEGER :: CFG_GMRES_MAXIT = 1000

  ! Influence-matrix storage: 0 = auto, 1 = shared, 2 = private
  INTEGER :: CFG_MATRIX_MODE = 0
  REAL    :: CFG_MATRIX_LIMIT_MB = 512.0

  ! Progress reporting: 0 = off, 1 = one line per 5 %, 2 = in-place bar
  INTEGER :: CFG_PROGRESS = 2   ! 0 = off, 1 = one line per step, 2 = in-place bar (default)

  ! Where the program output goes: 0 = console/stdout (default, so a driver such as
  ! run_all.sh or your own launcher can still capture it live), 1 = append straight to logfile.txt
  ! (silent run; the terminal stays empty but the file gets every line).
  INTEGER :: CFG_LOG = 0

  ! .TRUE. once either nemoh.conf or input_solver.txt has been found.
  LOGICAL :: CFG_FOUND = .FALSE.

  ! Where the values came from, for the start-up banner: the resolved file name and,
  ! when it is not the case-local one, its path.
  CHARACTER(LEN=260) :: CFG_SRC = 'built-in defaults'

  LOGICAL :: already_loaded = .FALSE.

CONTAINS

  !------------------------------------------------------------------------------------
  ! Read the configuration once.  Safe to call from every executable: the second and
  ! later calls return immediately.
  !------------------------------------------------------------------------------------
  SUBROUTINE LOAD_CONFIG(WD)
    CHARACTER(LEN=*), INTENT(IN) :: WD
    CHARACTER(LEN=1024) :: path, conf_path
    LOGICAL :: ex, legacy

    IF (already_loaded) RETURN
    already_loaded = .TRUE.

    ! 1) legacy positional file -------------------------------------------------------
    legacy = .FALSE.
    path = TRIM(WD)//'/input_solver.txt'
    INQUIRE(FILE=TRIM(path), EXIST=ex)
    IF (ex) THEN
      CALL READ_LEGACY(TRIM(path))
      legacy = .TRUE.
      CFG_FOUND = .TRUE.
      CFG_SRC = 'input_solver.txt'
    END IF

    ! 2) environment (still honoured, lower priority than nemoh.conf) ------------------
    CALL READ_ENV()

    ! 3) key = value file, highest priority -------------------------------------------
    !    Search order: $NEMOH_CONF, case directory, executable directory.  The first
    !    one that exists is used; a file next to the executables makes nemoh.conf a
    !    single control file shared by every case, a case-local one overrides it.
    CALL FIND_CONF_FILE(WD, conf_path)
    IF (LEN_TRIM(conf_path) > 0) THEN
      CALL READ_KV(TRIM(conf_path))
      CFG_FOUND = .TRUE.
      CFG_SRC = 'nemoh.conf'
      ! Say which one, unless it is the plain case-local file the user expects.
      IF (INDEX(TRIM(conf_path), TRIM(WD)//'/nemoh.conf') /= 1) THEN
        CFG_SRC = 'nemoh.conf  ('//TRIM(conf_path)//')'
      END IF
      IF (legacy) CFG_SRC = TRIM(CFG_SRC)//'  + input_solver.txt'
    END IF

    ! 4) apply the thread count (overrides OMP_NUM_THREADS for this process) ----------
    !    threads = 0 means "keep OMP_NUM_THREADS"; whatever is left is then resolved to
    !    the thread count actually used, so the banner and the memory estimate agree.
#ifdef _OPENMP
    IF (CFG_THREADS > 0) CALL OMP_SET_NUM_THREADS(CFG_THREADS)
    CFG_THREADS = OMP_GET_MAX_THREADS()
#else
    CFG_THREADS = 1
#endif

  END SUBROUTINE LOAD_CONFIG

  !------------------------------------------------------------------------------------
  ! Which nemoh.conf is in force?  Empty result means "none, use the defaults".
  !   1) $NEMOH_CONF   2) <case dir>   3) <exe dir>
  !------------------------------------------------------------------------------------
  SUBROUTINE FIND_CONF_FILE(WD, PATH)
    CHARACTER(LEN=*), INTENT(IN)  :: WD
    CHARACTER(LEN=*), INTENT(OUT) :: PATH

    CHARACTER(LEN=1024) :: cand, here
    CHARACTER(LEN=512)  :: env
    LOGICAL :: ex

    PATH = ''

    ! 1) explicit override, for scripts and CI runs
    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_CONF', env)
    IF (LEN_TRIM(env) > 0) THEN
      INQUIRE(FILE=TRIM(env), EXIST=ex)
      IF (ex) THEN
        PATH = TRIM(env)
        RETURN
      END IF
      WRITE(OUTPUT_UNIT,'(A,A)') &
        '  [conf]  WARNING: NEMOH_CONF is set but the file does not exist: ', TRIM(env)
      WRITE(OUTPUT_UNIT,'(A)')   '  [conf]  WARNING: falling back to the search order.'
    END IF

    ! 2) the case folder - a per-case control file always wins
    cand = TRIM(WD)//'/nemoh.conf'
    INQUIRE(FILE=TRIM(cand), EXIST=ex)
    IF (ex) THEN
      PATH = TRIM(cand)
      RETURN
    END IF

    ! 3) next to the executables - one control file for the whole installation
    here = CONF_EXE_DIR()
    IF (LEN_TRIM(here) > 0) THEN
      cand = TRIM(here)//'/nemoh.conf'
      INQUIRE(FILE=TRIM(cand), EXIST=ex)
      IF (ex) PATH = TRIM(cand)
    END IF

  END SUBROUTINE FIND_CONF_FILE

  !------------------------------------------------------------------------------------
  ! Directory holding this executable, '' when it cannot be told.  On Windows argv[0]
  ! is normally the full path, so "nemoh.conf beside the program" resolves reliably.
  !------------------------------------------------------------------------------------
  FUNCTION CONF_EXE_DIR() RESULT(DIR)
    CHARACTER(LEN=1024) :: DIR
    CHARACTER(LEN=1024) :: a0
    INTEGER :: n, k, q1, q2

    DIR = ''
    CALL GET_COMMAND_ARGUMENT(0, a0, n)
    IF (n <= 0) RETURN
    a0 = a0(1:MIN(n, LEN(a0)))

    ! A quoted invocation (paths with spaces) keeps the quotes out of the way.
    q1 = INDEX(a0, '"')
    IF (q1 > 0) a0 = ADJUSTL(a0(q1+1:))
    q2 = INDEX(a0, '"', BACK=.TRUE.)
    IF (q2 > 0) a0 = a0(:q2-1)

    ! Drop the program name: keep what is left of the last separator.
    k = MAX(INDEX(a0, '\', BACK=.TRUE.), INDEX(a0, '/', BACK=.TRUE.))
    IF (k > 1) DIR = a0(:k-1)

  END FUNCTION CONF_EXE_DIR

  !------------------------------------------------------------------------------------
  ! Start-up banner.  Printed by every stage; FULL=true is used by preProc, the first
  ! executable of the chain, so that the merged configuration is spelled out once and
  ! the other two stages only confirm it on a single line.
  !
  ! The three config layers (default < input_solver.txt < env < nemoh.conf) make it
  ! easy to run with a setting you did not intend, so the effective values - not the
  ! file contents - are what appears here.
  !------------------------------------------------------------------------------------
  SUBROUTINE PRINT_CONFIG(FULL)
    LOGICAL, INTENT(IN), OPTIONAL :: FULL

    LOGICAL :: det
    CHARACTER(LEN=56) :: smat, sprog, ssol
    CHARACTER(LEN=8)  :: smat_s, ssol_s
    CHARACTER(LEN=200) :: line
    ! Fixed-width pieces for the two-column layout.  A character assignment is
    ! left-aligned and blank-padded, which is what A-w would do but is portable
    ! everywhere (A- is Fortran 2008 and not every compiler here accepts it).
    ! The key field must be wider than the longest key ("   green_max_kr", 15);
    ! at 15 the value of that row was glued to the key.
    CHARACTER(LEN=17) :: K1, K2
    CHARACTER(LEN=15) :: V1
    CHARACTER(LEN=12) :: T
    CHARACTER(LEN=44) :: V2

    det = .FALSE.
    IF (PRESENT(FULL)) det = FULL

    SELECT CASE (CFG_MATRIX_MODE)
    CASE (1)  ; smat = 'shared (single matrix, memory-light)'  ; smat_s = 'shared'
    CASE (2)  ; smat = 'private (one matrix per worker)'       ; smat_s = 'private'
    CASE DEFAULT ; smat = 'auto'                                ; smat_s = 'auto'
    END SELECT

    SELECT CASE (CFG_PROGRESS)
    CASE (0)  ; sprog = 'off'
    CASE (2)  ; sprog = 'bar (in-place)'
    CASE DEFAULT ; sprog = 'plain'
    END SELECT

    SELECT CASE (CFG_SOLVER_ID)
    CASE (3)  ; ssol = 'invert (legacy, slow)'        ; ssol_s = 'invert'
    CASE (2)  ; ssol = 'GMRES'                        ; ssol_s = 'gmres'
    CASE DEFAULT ; ssol = 'LU, factorised once'              ; ssol_s = 'LU'
    END SELECT

    IF (.NOT. det) THEN
      ! One line: solver and postProc share the same file as preProc, repeating the
      ! whole block three times per run was the main reason the console looked noisy.
      !
      ! It has to stay under 78 characters or it wraps and looks worse than the block
      ! it replaces, so the matrix mode is left out: the solver repeats it in section 1
      ! ("matrix" row) and preProc shows it in the full block.
      WRITE(OUTPUT_UNIT,'(A)')   ' -- Configuration '//REPEAT('-',59)
      WRITE(line,'(A,A,A,I0,A,I0,A,ES8.2,A,A,A,A)')                            &
           '   config  ', TRIM(CFG_SRC),                                       &
           '  threads=', CFG_THREADS, '  gq=', CFG_GQ_ORDER,                    &
           '  eps=', CFG_EPS_ZMIN, '  ', TRIM(ssol_s),                          &
           '  progress=', TRIM(SPROG_SHORT())
      WRITE(OUTPUT_UNIT,'(A)') TRIM(line)
      RETURN
    END IF

    WRITE(OUTPUT_UNIT,'(A)') ' -- Configuration '//REPEAT('-',60)
    K1 = '   source'
    WRITE(OUTPUT_UNIT,'(A,A)') K1, TRIM(CFG_SRC)

    K1 = '   threads'
    WRITE(T,'(I0)') CFG_THREADS
    V1 = TRIM(T)
    K2 = '   gq_order'
    WRITE(V2,'(I0,A,I0,A)') CFG_GQ_ORDER, ' (', CFG_GQ_ORDER**2, ' pts)'
    WRITE(OUTPUT_UNIT,'(A,A,A,A)') K1, V1, K2, TRIM(V2)

    K1 = '   eps_zmin'
    WRITE(T,'(ES9.2)') CFG_EPS_ZMIN
    V1 = TRIM(ADJUSTL(T))
    K2 = '   solver'
    WRITE(OUTPUT_UNIT,'(A,A,A,A)') K1, V1, K2, TRIM(ssol)

    K1 = '   matrix'
    V1 = TRIM(smat_s)
    K2 = '   progress'
    WRITE(OUTPUT_UNIT,'(A,A,A,A)') K1, V1, K2, TRIM(sprog)

    K1 = '   green_max_kr'
    WRITE(T,'(F0.2)') CFG_GREEN_MAX_KR
    V1 = TRIM(T)
    K2 = '   log'
    IF (CFG_LOG == 1) THEN
      WRITE(OUTPUT_UNIT,'(A,A,A,A)') K1, V1, K2, 'file (appended to logfile.txt)'
    ELSE
      WRITE(OUTPUT_UNIT,'(A,A,A,A)') K1, V1, K2, 'console'
    END IF
  END SUBROUTINE PRINT_CONFIG

  !------------------------------------------------------------------------------------
  ! Legacy input_solver.txt: four positional lines, unchanged semantics.
  !------------------------------------------------------------------------------------
  SUBROUTINE READ_LEGACY(PATH)
    CHARACTER(LEN=*), INTENT(IN) :: PATH
    INTEGER :: u, ios, n, m, mi
    REAL    :: x, tol

    OPEN(NEWUNIT=u, FILE=TRIM(PATH), STATUS='OLD', ACTION='READ', IOSTAT=ios)
    IF (ios /= 0) RETURN

    READ(u,*,IOSTAT=ios) n
    IF (ios == 0) CFG_GQ_ORDER = n

    READ(u,*,IOSTAT=ios) x
    IF (ios == 0) CFG_EPS_ZMIN = x

    READ(u,*,IOSTAT=ios) n
    IF (ios == 0) CFG_SOLVER_ID = n

    IF (CFG_SOLVER_ID == 2) THEN
      READ(u,*,IOSTAT=ios) m, tol, mi
      IF (ios == 0) THEN
        CFG_GMRES_M = m
        CFG_GMRES_TOL = tol
        CFG_GMRES_MAXIT = mi
      END IF
    END IF

    CLOSE(u)
  END SUBROUTINE READ_LEGACY

  !------------------------------------------------------------------------------------
  ! Environment layer: the switches that used to be exported by hand.
  !------------------------------------------------------------------------------------
  SUBROUTINE READ_ENV()
    CHARACTER(LEN=64) :: val, key
    INTEGER :: ios, n
    REAL    :: x

    CALL GET_ENVIRONMENT_VARIABLE('OMP_NUM_THREADS', val)
    IF (LEN_TRIM(val) > 0) THEN
      READ(val,*,IOSTAT=ios) n
      IF ((ios == 0).AND.(n > 0)) CFG_THREADS = n
    END IF

    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_MATRIX_LIMIT_MB', val)
    IF (LEN_TRIM(val) > 0) THEN
      READ(val,*,IOSTAT=ios) x
      IF ((ios == 0).AND.(x > 0.0)) CFG_MATRIX_LIMIT_MB = x
    END IF

    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_MATRIX_MODE', val)
    IF (LEN_TRIM(val) > 0) THEN
      key = LOWERCASE(TRIM(val))
      SELECT CASE (TRIM(key))
      CASE ('auto')    ; CFG_MATRIX_MODE = 0
      CASE ('shared')  ; CFG_MATRIX_MODE = 1
      CASE ('private') ; CFG_MATRIX_MODE = 2
      END SELECT
    END IF

    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_PROGRESS', val)
    IF (LEN_TRIM(val) > 0) THEN
      key = LOWERCASE(TRIM(val))
      SELECT CASE (TRIM(key))
      CASE ('off','0')   ; CFG_PROGRESS = 0
      CASE ('bar')       ; CFG_PROGRESS = 2
      CASE ('plain')     ; CFG_PROGRESS = 1
      END SELECT
    END IF

    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_LOG', val)
    IF (LEN_TRIM(val) > 0) THEN
      key = LOWERCASE(TRIM(val))
      SELECT CASE (TRIM(key))
      CASE ('file','1','logfile') ; CFG_LOG = 1
      CASE ('console','stdout','0'); CFG_LOG = 0
      END SELECT
    END IF

  END SUBROUTINE READ_ENV

  !------------------------------------------------------------------------------------
  ! key = value file.  Blank lines, ! and # comments and unknown keys are tolerated
  ! (unknown keys get a warning so a typo does not go unnoticed).
  !------------------------------------------------------------------------------------
  SUBROUTINE READ_KV(PATH)
    CHARACTER(LEN=*), INTENT(IN) :: PATH
    INTEGER :: u, ios, ieq
    CHARACTER(LEN=512) :: line, key, val

    OPEN(NEWUNIT=u, FILE=TRIM(PATH), STATUS='OLD', ACTION='READ', IOSTAT=ios)
    IF (ios /= 0) RETURN

    DO
      READ(u,'(A)',IOSTAT=ios) line
      IF (ios /= 0) EXIT

      line = STRIP_COMMENT(line)
      IF (LEN_TRIM(line) == 0) CYCLE

      ieq = INDEX(line, '=')
      IF (ieq <= 1) CYCLE                      ! not a "key = value" line

      key = LOWERCASE(TRIM(ADJUSTL(line(:ieq-1))))
      val = TRIM(ADJUSTL(line(ieq+1:)))
      CALL SET_KEY(TRIM(key), TRIM(val))
    END DO

    CLOSE(u)
  END SUBROUTINE READ_KV

  !------------------------------------------------------------------------------------
  SUBROUTINE SET_KEY(KEY, VAL)
    CHARACTER(LEN=*), INTENT(IN) :: KEY, VAL
    INTEGER :: ios, n
    REAL    :: x
    CHARACTER(LEN=32) :: v

    v = LOWERCASE(TRIM(VAL))

    SELECT CASE (TRIM(KEY))

    CASE ('threads','thread','omp_num_threads')
      READ(val,*,IOSTAT=ios) n
      ! 0 is the documented "keep OMP_NUM_THREADS", so it must not overwrite the
      ! environment value parsed earlier; only a positive number takes effect.
      IF (ios /= 0) THEN
        CALL WARN_KV(KEY, VAL)
      ELSE IF (n > 0) THEN
        CFG_THREADS = n
      END IF

    CASE ('gq_order','gq','np_gq')
      READ(val,*,IOSTAT=ios) n
      IF (ios == 0) THEN
        CFG_GQ_ORDER = n
      ELSE
        CALL WARN_KV(KEY, VAL)
      END IF

    CASE ('eps_zmin','zmin')
      READ(val,*,IOSTAT=ios) x
      IF ((ios == 0).AND.(x > 0.0)) THEN
        CFG_EPS_ZMIN = x
      ELSE
        CALL WARN_KV(KEY, VAL)
      END IF

    CASE ('green_max_kr','max_kr')
      READ(val,*,IOSTAT=ios) x
      IF ((ios == 0).AND.(x > 1.0)) THEN
        CFG_GREEN_MAX_KR = x
      ELSE
        CALL WARN_KV(KEY, VAL)
      END IF

    CASE ('solver','linear_solver')
      SELECT CASE (TRIM(v))
      CASE ('gauss','gauss_elimination','0') ; CFG_SOLVER_ID = 0
      CASE ('lu','lu_decomposition','1')     ; CFG_SOLVER_ID = 1
      CASE ('gmres','2')                     ; CFG_SOLVER_ID = 2
      ! Explicit inverse + MATMUL: the pre-2026 behaviour of "gauss".
      ! Only useful to reproduce old output; 3-4x slower than the default.
      CASE ('invert','inverse','3')          ; CFG_SOLVER_ID = 3
      CASE DEFAULT
        CALL WARN_KV(KEY, VAL)
      END SELECT

    CASE ('gmres_restart','gmres_m')
      READ(val,*,IOSTAT=ios) n
      IF ((ios == 0).AND.(n > 0)) THEN
        CFG_GMRES_M = n
      ELSE
        CALL WARN_KV(KEY, VAL)
      END IF

    CASE ('gmres_tol','gmres_tolerance')
      READ(val,*,IOSTAT=ios) x
      IF ((ios == 0).AND.(x > 0.0)) THEN
        CFG_GMRES_TOL = x
      ELSE
        CALL WARN_KV(KEY, VAL)
      END IF

    CASE ('gmres_maxit','gmres_max_iter')
      READ(val,*,IOSTAT=ios) n
      IF ((ios == 0).AND.(n > 0)) THEN
        CFG_GMRES_MAXIT = n
      ELSE
        CALL WARN_KV(KEY, VAL)
      END IF

    CASE ('matrix','matrix_mode')
      SELECT CASE (TRIM(v))
      CASE ('auto')    ; CFG_MATRIX_MODE = 0
      CASE ('shared')  ; CFG_MATRIX_MODE = 1
      CASE ('private') ; CFG_MATRIX_MODE = 2
      CASE DEFAULT
        CALL WARN_KV(KEY, VAL)
      END SELECT

    CASE ('matrix_limit_mb','matrix_limit')
      READ(val,*,IOSTAT=ios) x
      IF ((ios == 0).AND.(x > 0.0)) THEN
        CFG_MATRIX_LIMIT_MB = x
      ELSE
        CALL WARN_KV(KEY, VAL)
      END IF

    CASE ('progress','progress_mode')
      SELECT CASE (TRIM(v))
      CASE ('off','0')   ; CFG_PROGRESS = 0
      CASE ('plain')     ; CFG_PROGRESS = 1
      CASE ('bar')       ; CFG_PROGRESS = 2
      CASE DEFAULT
        CALL WARN_KV(KEY, VAL)
      END SELECT

    CASE ('log','logfile','log_output')
      SELECT CASE (TRIM(v))
      CASE ('console','stdout','0')  ; CFG_LOG = 0
      CASE ('file','logfile','1')    ; CFG_LOG = 1
      CASE DEFAULT
        CALL WARN_KV(KEY, VAL)
      END SELECT

    CASE DEFAULT
      WRITE(OUTPUT_UNIT,'(A,A,A)') '  [conf]  WARNING: unknown key "', TRIM(KEY), &
           '" in nemoh.conf - ignored.'
    END SELECT

  END SUBROUTINE SET_KEY

  SUBROUTINE WARN_KV(KEY, VAL)
    CHARACTER(LEN=*), INTENT(IN) :: KEY, VAL
    WRITE(OUTPUT_UNIT,'(A,A,A,A,A)') '  [conf]  WARNING: cannot use ', TRIM(KEY), &
         ' = "', TRIM(VAL), '" - default kept.'
  END SUBROUTINE WARN_KV

  !------------------------------------------------------------------------------------
  FUNCTION STRIP_COMMENT(L) RESULT(R)
    CHARACTER(LEN=*), INTENT(IN) :: L
    CHARACTER(LEN=LEN(L)) :: R
    INTEGER :: i

    R = L
    DO i = 1, LEN_TRIM(L)
      IF ((L(i:i) == '!').OR.(L(i:i) == '#')) THEN
        R = L(:i-1)
        RETURN
      END IF
    END DO
  END FUNCTION STRIP_COMMENT

  !------------------------------------------------------------------------------------
  FUNCTION LOWERCASE(S) RESULT(R)
    CHARACTER(LEN=*), INTENT(IN) :: S
    CHARACTER(LEN=LEN(S)) :: R
    INTEGER :: i, ic

    R = S
    DO i = 1, LEN(S)
      ic = ICHAR(S(i:i))
      IF ((ic >= ICHAR('A')).AND.(ic <= ICHAR('Z'))) R(i:i) = ACHAR(ic + 32)
    END DO
  END FUNCTION LOWERCASE

  !------------------------------------------------------------------------------------
  ! Progress mode, three characters wide, for the one-line configuration summary.
  ! The full block spells it out ("bar (in-place)"); the one-liner has no room.
  !------------------------------------------------------------------------------------
  FUNCTION SPROG_SHORT() RESULT(S)
    CHARACTER(LEN=8) :: S

    SELECT CASE (CFG_PROGRESS)
    CASE (0)  ; S = 'off'
    CASE (2)  ; S = 'bar'
    CASE DEFAULT ; S = 'plain'
    END SELECT
  END FUNCTION SPROG_SHORT

END MODULE M_CONFIG
