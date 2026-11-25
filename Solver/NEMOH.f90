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
!   - G. Delhommeau
!   - P. Guével
!   - J.C. Daubisse
!   - J. Singh
!   - A. Babarit
!	  - R. Kurnia
!--------------------------------------------------------------------------------------
!
!   NEMOH V1.0 - BVP solver - January 2014
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - PROGRAM Main became SUBROUTINE RUN_SOLVER (called by NemohAll).
!     - Matrix mode selection (SELECT_MATRIX_MODE): one shared matrix
!       with row-parallel assembly, or one matrix per thread.
!     - Kochin spectra cached per frequency group and dumped once.
!     - Panel velocities dumped once (PANEL_VELOCITY) for the near
!       field, instead of one file per problem.
!     - OpenBLAS thread pool sized explicitly so that it cannot
!       oversubscribe the machine; phases are timed and printed.
!--------------------------------------------------------------------------------------

SUBROUTINE RUN_SOLVER

  USE Constants
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT, INT32
  USE MBinary,              ONLY: BIN_WRITE_HEAD, BIN_WRITE_END, BIN_CSIZE
  USE M_DIRECTORY
  USE M_CONFIG,             ONLY: LOAD_CONFIG, PRINT_CONFIG, CFG_THREADS,           &
                                  CFG_MATRIX_MODE, CFG_MATRIX_LIMIT_MB, CFG_PROGRESS,&
                                  CFG_GREEN_MAX_KR
  USE M_LOG, ONLY: LOG_STAGE, LOG_NAME, LOG_NOTE, LOG_TIMESTAMP
  USE M_REPORT, ONLY: REPORT_SECTION, REPORT_KV, REPORT_ITEM, REPORT_TAG,      &
                      REPORT_BLANK, REPORT_LINE, REPORT_RULE,                  &
                      PROGRESS_RESET, PROGRESS_BAR, PROGRESS_FINISH
  USE MMesh,                ONLY: TMesh,           ReadTMesh
  USE MEnvironment,         ONLY: TEnvironment,    ReadTEnvironment
  USE MBodyConditions,      ONLY: TBodyConditions, ReadTBodyConditions
  USE M_Solver,             ONLY: TSolver,         ReadTSolver, ID_GMRES, ID_INVERT,   &
                                  GAUSSZ_PARALLEL
  USE MLogFile              !
  ! Preprocessing and initialization
  USE MFace,                ONLY: TVFace, Prepare_FaceMesh
  USE M_INITIALIZE_GREEN,   ONLY: TGREEN, INITIALIZE_GREEN
  USE Elementary_functions, ONLY: X0

  ! Resolution
  USE SOLVE_BEM_DIRECT,     ONLY: SOLVE_POTENTIAL_DIRECT, ASSEMBLY_PARALLEL,   &
                                  T_BEM_ASM, T_BEM_INV, T_BEM_SOLVE, T_BEM_LISC
  ! Post processing and output
  USE OUTPUT,               ONLY: WRITE_DATA_ON_MESH,WRITE_SOURCES
  USE FORCES,               ONLY: COMPUTE_AND_WRITE_FORCES,                     &
                                  INITIALIZE_FORCE_PARAMETERS, COMPUTE_MOMENTUM, &
                                  OPEN_FORCE_FILE, WRITE_FORCE_LINE, Nintegration
  USE KOCHIN,               ONLY: LOAD_KOCHIN_GRID, COMPUTE_KOCHIN_SPECTRUM,  &
                                  KOCHIN_THETA, PREPARE_KOCHIN_CACHE,          &
                                  COMPUTE_KOCHIN_SPECTRUM_FAST
  USE FREESURFACE,          ONLY: COMPUTE_AND_WRITE_FREE_SURFACE_ELEVATION
  USE M_PANEL_VELOCITY,     ONLY: COMPUTE_PANEL_VELOCITY, COMPUTE_PANEL_VELOCITY_GROUP, &
                                  NF_CACHE_ALLOC, NF_CACHE_FREE, NF_GEMM
#ifdef NEMOH_OPENMP
  USE OMP_LIB,              ONLY: OMP_GET_MAX_THREADS
#endif

  IMPLICIT NONE

  ! OpenBLAS sizes its own pthread pool from OPENBLAS_NUM_THREADS and defaults to
  ! every core of the machine.  That default is wrong in the per-thread-matrix
  ! mode, where the frequency loop already occupies all cores: it would
  ! oversubscribe the machine by the thread count squared.  The interface is only
  ! compiled when CMake detected that the linked LAPACK is OpenBLAS.
#ifdef NEMOH_OPENBLAS
  INTERFACE
    SUBROUTINE OPENBLAS_SET_NUM_THREADS(N) BIND(C,NAME='openblas_set_num_threads')
      USE ISO_C_BINDING
      INTEGER(C_INT), VALUE :: N
    END SUBROUTINE OPENBLAS_SET_NUM_THREADS
  END INTERFACE
#endif

  CHARACTER(LEN=1000)   :: wd             ! Working directory path (max length: 1000 characters, increase if necessary)
  INTEGER               :: i_arg          ! argv scan for the model directory
  CHARACTER(LEN=1000)   :: arg_txt
  TYPE(TMesh)           :: Mesh           ! Mesh of the floating body
  TYPE(TBodyConditions) :: BodyConditions ! Physical conditions on the floating body
  TYPE(TEnvironment)    :: Env            ! Physical conditions of the environment
  TYPE(TSolver)         :: SolverOpt      ! Solver Option, specified by user in input_solver.txt

  INTEGER                            :: i_problem          ! Index of the current problem
  INTEGER                            :: uForce             ! Unit of results/Forces.dat
  INTEGER                            :: i_group            ! Index of the current frequency group
  INTEGER                            :: Ngroup             ! Number of distinct frequencies
  INTEGER                            :: ip                 ! Problem cursor while grouping
  INTEGER, ALLOCATABLE, DIMENSION(:) :: GroupFirst, GroupLast ! Problem range of each frequency
  INTEGER :: n_group_done = 0   ! logged progress counter (see the BEM loop)
  INTEGER :: ck_log = 0, ck_log_rate = 1
  REAL                               :: omega, wavenumber  ! Wave frequency and wavenumber
  COMPLEX, DIMENSION(:), ALLOCATABLE     :: ZIGB, ZIGS     ! Computed source distribution
  COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: V, Vinv,S      ! Influece coefficients
  COMPLEX, DIMENSION(:), ALLOCATABLE :: Potential          ! Computed potential
  COMPLEX, DIMENSION(:), ALLOCATABLE :: Momentum           ! Generalised forces of one problem
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: MomentumAll      ! (Nintegration, Nproblems)
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: KochinAll        ! (Ntheta, Nproblems) Kochin spectra
  ! Kochin kernels of the current wave frequency: (Npanels, Ntheta) for the body
  ! and for its y-mirror.  Built once per frequency group, reused by every
  ! problem of that group (see PREPARE_KOCHIN_CACHE).
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: KZP, KZM
  INTEGER                            :: ck_bem0, ck_bem1, ck_bem_rate ! BEM-loop clock
  REAL(8)                            :: T_BEM_WALL = 0.D0  ! wall time of the BEM loop
  REAL                               :: T_WALL_RUN = 0.0   ! wall time of the whole run
  ! The two jobs that hid inside the "Kochin+output" residual: the group pass
  ! that builds the near-field panel velocities (a second N^2 sweep of the same
  ! Green function the assembly already evaluated) and the Kochin spectra.
  ! Timed separately so that the breakdown adds up to the BEM loop wall.
  REAL(8)                            :: T_NF_WALL = 0.D0, T_KOC_WALL = 0.D0
  INTEGER                            :: ck_nf0, ck_nf1
  INTEGER                            :: ck_run0, ck_run_rate  ! whole-run wall clock
  ! Size of one complex value, for the memory messages only.
#ifdef NEMOH_DOUBLE_PRECISION
  REAL(8), PARAMETER :: BYTES_PER_COMPLEX = 16.D0
#else
  REAL(8), PARAMETER :: BYTES_PER_COMPLEX = 8.D0
#endif
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: VelAll           ! (3*Npanels, Nproblems) panel velocities
  ! Sources / potential of every problem of the frequency group currently being
  ! solved.  Kept until the group is over so that the N^2 Green coefficients of
  ! COMPUTE_PANEL_VELOCITY_GROUP are built once for the whole group instead of
  ! once per problem (15 problems per frequency on a typical run).
  COMPLEX, DIMENSION(:,:), ALLOCATABLE :: ZBall, ZSall, PotAll
  REAL,    DIMENSION(:),   ALLOCATABLE :: PhiErrGrp
  INTEGER                            :: Ngmax              ! max problems per frequency group
  INTEGER                            :: i_local            ! index of the problem inside its group
  INTEGER                            :: NthetaK            ! directions of the Kochin grid
  LOGICAL                            :: DoKochin           ! some problem asks for Kochin
  LOGICAL                            :: DoNearfield        ! near-field (pressure integration) requested
  REAL                               :: PhiErrNear         ! |phi(VNSFD) - phi(BEM)| / |phi(BEM)|, first problem
  REAL,DIMENSION(3)                  :: NOINPUT             ! unused but has to be declared
  TYPE(TVFACE)                       :: VFace              ! Face Mesh structure variable
  TYPE(TGREEN)                       :: IGreen             ! Initial Green variables
  LOGICAL                            :: SharedMatrix       ! matrix allocation mode
  LOGICAL                            :: UseInfTables       ! build infinite-depth Green tables
  INTEGER                            :: ProgressMode       ! 0 = off, 1 = one line per step, 2 = in-place bar
  INTEGER                            :: n_done             ! problems finished (progress counter)
  REAL(8)                            :: prog_t0            ! progress timing origin
  INTEGER                            :: ck_tick0, ck_tickrate ! clock snapshots for prog_t0
  REAL                               :: tcpu_start, tcpu_end
  CHARACTER(LEN=1000)                :: LogTextToBeWritten
  REAL(8)                            :: MAT_MB             ! matrix memory, from SELECT_MATRIX_MODE
  REAL                               :: NF_CACHED_MB       ! near-field kernel cache size, <0 = none
  INTEGER                            :: BLAS_N             ! OpenBLAS pool size, 0 = reference BLAS
  CHARACTER(LEN=8)                   :: THR_TXT            ! " thread" / " threads"
  CHARACTER(LEN=200)                 :: MSG                ! report lines

  ! Initialization ---------------------------------------------------------------------

  CALL PRINT_PHASE_TIME('start')
  CALL SYSTEM_CLOCK(ck_run0, ck_run_rate)

  ! Get working directory from command line argument
  !
  ! The first argument that does not start with "-": the merged driver passes
  ! "--upto=solver" and the model directory in either order, and taking argv(1)
  ! unconditionally made "--upto=solver" the working directory (the run then
  ! died on "--upto=solver/mesh/L10.dat").  This is the same rule as
  ! Common/Identification.f90:ReadTID, which the pre/post stages already used -
  ! the solver had its own copy of the logic and was missed.
  wd = "."
  DO i_arg = 1, COMMAND_ARGUMENT_COUNT()
    CALL GET_COMMAND_ARGUMENT(i_arg, arg_txt)
    arg_txt = ADJUSTL(arg_txt)
    IF (LEN_TRIM(arg_txt) == 0) CYCLE
    IF (arg_txt(1:1) == '-') CYCLE
    wd = arg_txt
    EXIT
  END DO

  ! Create the output tree if missing (was a manual step on Windows).
  CALL ENSURE_TREE_BEM(TRIM(wd))
  ! Forces.dat is the coupling file postProc reads against preProc's index.dat;
  ! a stale one left by an aborted run would look like current output.
  CALL DELETE_IF_EXISTS(TRIM(wd)//'/results/Forces.dat')

  ! Unified run-time configuration: nemoh.conf > environment > input_solver.txt.
  ! Done before the first parallel region so that "threads" in nemoh.conf takes effect.
  CALL LOAD_CONFIG(TRIM(wd))
  CALL WARN_UNFINISHED_PREVIOUS_RUN(TRIM(wd))
  CALL LOG_STAGE(TRIM(wd), 'solver', 'solve BEM problems')
  CALL PRINT_CONFIG()
  ! Opening rule of this run's block.  Everything that follows - phase times,
  ! progress lines, the end marker - belongs to this entry, which is what makes an
  ! append-only log readable across dozens of runs.
  CALL LOG_NOTE(TRIM(wd), '')
  CALL LOG_NOTE(TRIM(wd), REPEAT('-',78))
  CALL LOG_NOTE(TRIM(wd), '=== [solver] start '//LOG_TIMESTAMP()//'   '//TRIM(wd))

  CALL ReadTMesh(Mesh, TRIM(wd)//'/mesh/')

  CALL ReadTBodyConditions                &
  ( BodyConditions,                                &
    Mesh%Npanels*2**Mesh%Isym,        &
    TRIM(wd)//'/Normalvelocities.dat'    )

  ! Kochin spectra are accumulated in memory and dumped once after the loop, so
  ! the theta grid has to be known before the arrays are sized.  READ_KOCHIN_*
  ! used to be called from inside the problem routine, i.e. once per problem.
  DoKochin = ANY(BodyConditions%Switch_Kochin(1:BodyConditions%Nproblems) == 1)
  NthetaK  = 0
  IF (DoKochin) THEN
    NthetaK = LOAD_KOCHIN_GRID(TRIM(wd)//'/mesh/Kochin.dat')
    IF (NthetaK > 0) THEN
      ALLOCATE(KochinAll(NthetaK, BodyConditions%Nproblems))
      KochinAll = CZERO
      ! The grid size and the kernel cache size are reported once, in section 1.
      ! They used to be printed here, four lines above the progress bar, which is
      ! why the start of a run was unreadable.
    ELSE
      DoKochin = .FALSE.
    END IF
  END IF

  ! Near-field (pressure integration) drift force: the post-processing needs the
  ! first-order velocity on every panel, which only the solver can provide (it owns
  ! the Green function tables).  Kept in memory and dumped once, like the Kochin
  ! spectra.  The flag comes from mesh/Nearfield.dat, written by preProc; a missing
  ! file means "off".
  DoNearfield = READ_NEARFIELD_FLAG(TRIM(wd)//'/mesh/Nearfield.dat')
  PhiErrNear  = 0.
  IF (DoNearfield) THEN
    ALLOCATE(VelAll(4*Mesh%NPanels*2**Mesh%Isym, BodyConditions%Nproblems))
    VelAll = CZERO
  END IF

  CALL ReadTEnvironment(Env, file=TRIM(wd)//'/Nemoh.cal')

  CALL ReadTSolver(SolverOpt,TRIM(wd))

  CALL Prepare_FaceMesh(Mesh,SolverOpt%NP_GQ,VFace)
  CALL PRINT_PHASE_TIME('Prepare_FaceMesh')

  ! The infinite-depth part-1 Green tables (FSP1_INF & co) are only read when
  ! some frequency satisfies omega^2*depth/g >= 20.  On finite-depth runs where
  ! that never happens they cost half the VAV loop and half the IGreen memory,
  ! so decide once here from the full frequency list.  The outcome is reported in
  ! section 1 as the "green" row.
  UseInfTables = .TRUE.
  IF (Env%depth /= INFINITE_DEPTH .AND. BodyConditions%Nproblems > 0) THEN
    UseInfTables = ANY(BodyConditions%omega(1:BodyConditions%Nproblems)**2 * Env%depth / Env%g >= 20.0)
  END IF

  CALL INITIALIZE_GREEN(VFace,Mesh,Env%depth,NOINPUT,0,SolverOpt%eps_zmin,IGreen, &
                        USE_INF=UseInfTables,MAX_KR_IN=CFG_GREEN_MAX_KR)
  CALL PRINT_PHASE_TIME('INITIALIZE_GREEN')

  ! Gauss order and eps_zmin are already in the configuration block above: sending
  ! them to the log file only (flag 0 = do not echo on the terminal) keeps the
  ! screen free of a second copy of the same two numbers.
  WRITE(LogTextToBeWritten,*) 'NP Gauss Quadrature Integ.: ', SolverOpt%NP_GQ
  CALL WRITE_LOGFILE(trim(wd)//'/logfile.txt',TRIM(LogTextToBeWritten),IdAppend,0)
  WRITE(LogTextToBeWritten,*) 'EPS min z                 : ', SolverOpt%eps_zmin
  CALL WRITE_LOGFILE(trim(wd)//'/logfile.txt',TRIM(LogTextToBeWritten),IdAppend,0)

  ! Solve BVPs and calculate forces ----------------------------------------------------
  WRITE(LogTextToBeWritten,*) 'Linear Solver: ', SolverOpt%SNAME
  CALL WRITE_LOGFILE(trim(wd)//'/logfile.txt',TRIM(LogTextToBeWritten),IdAppend,0)
  CALL START_RECORD_TIME(tcpu_start,trim(wd)//'/logfile.txt',IdAppend)

  ! -----------------------------------------------------------------------------------
  ! Group problems by wave frequency.
  ! S and V only depend on omega, and the serial version reused the previous matrix
  ! whenever the frequency had not changed.  Making that grouping explicit allows the
  ! frequency loop to be distributed over OpenMP threads (one frequency per task) while
  ! keeping the "assemble once per frequency" saving.
  ! -----------------------------------------------------------------------------------
  ALLOCATE(GroupFirst(BodyConditions%Nproblems), GroupLast(BodyConditions%Nproblems))
  Ngroup = 0
  ip     = 1
  DO WHILE (ip <= BodyConditions%Nproblems)
    Ngroup             = Ngroup + 1
    GroupFirst(Ngroup) = ip
    DO WHILE (ip < BodyConditions%Nproblems)
      IF (BodyConditions%omega(ip+1) /= BodyConditions%omega(GroupFirst(Ngroup))) EXIT
      ip = ip + 1
    END DO
    GroupLast(Ngroup) = ip
    ip = ip + 1
  END DO

  ! The force file is created (and truncated) once, before the threads start.
  ! This also sets Nintegration, needed to size the arrays below.
  CALL INITIALIZE_FORCE_PARAMETERS(TRIM(wd)//'/mesh/Integration.dat', &
                                   Mesh, TRIM(wd)//'/results/Forces.dat')

  ALLOCATE(MomentumAll(Nintegration, BodyConditions%Nproblems))

  ! -----------------------------------------------------------------------------------
  ! Run header in logfile.txt.  The log is append-only across runs, so every entry has
  ! to identify itself: without it a 20-run history is one unreadable block and a run
  ! that was killed looks exactly like lost data.
  ! -----------------------------------------------------------------------------------
  WRITE(LogTextToBeWritten,'(A,I0,A,I0,A)') '  mesh        ', Mesh%Npanels, &
       ' panels x', 2**Mesh%Isym, ' (symmetry factored)'
  CALL LOG_NOTE(TRIM(wd), TRIM(LogTextToBeWritten))
  WRITE(LogTextToBeWritten,'(A,I0,A,I0,A)') '  collocation ', Mesh%Npanels*2**Mesh%Isym, &
       ', problems  ', BodyConditions%Nproblems, ''
  CALL LOG_NOTE(TRIM(wd), TRIM(LogTextToBeWritten))
  WRITE(LogTextToBeWritten,'(A,I0,A,I0,A,I0,A)') '  groups      ', Ngroup, &
       ' frequencies x ', BodyConditions%Nproblems/MAX(Ngroup,1), ' problems, ', &
       Nintegration, ' force DOF'
  CALL LOG_NOTE(TRIM(wd), TRIM(LogTextToBeWritten))
  WRITE(LogTextToBeWritten,'(A,I0,A,I0,A)') '  setup       threads ', CFG_THREADS, &
       ', gauss points ', SolverOpt%NP_GQ, ', LU factorised once per frequency'
  CALL LOG_NOTE(TRIM(wd), TRIM(LogTextToBeWritten))
  CALL LOG_NOTE(TRIM(wd), REPEAT('-',78))

  ! Group buffers for the near-field panel velocities: ZB/ZS/potential of every
  ! problem of the frequency group currently being solved.  Small (Ngmax x Npanels
  ! complex, ~1.5 MB for 15 problems on 2120 panels), and the only reason the N^2
  ! Green coefficients can be built once per frequency instead of once per problem.
  !
  ! The buffers are ALLOCATED IN THE BRANCH, not here: in PRIVATE mode they are
  ! private to each thread of the parallel region, and a private allocatable that
  ! is already allocated on entry cannot be allocated again ("Attempting to
  ! allocate already allocated variable").  That is what made every PRIVATE-mode
  ! run with the near field on die at the first group.
  IF (DoNearfield) THEN
    Ngmax = MAXVAL(GroupLast(1:Ngroup) - GroupFirst(1:Ngroup) + 1)
  END IF

  ! -----------------------------------------------------------------------------------
  ! Two execution modes, selected from the size of the influence matrices.
  !
  !   PRIVATE : one frequency group per thread, each thread owns S/V/Vinv.
  !             Fastest, because nothing synchronises inside the inversion, but
  !             the matrix memory is multiplied by the thread count.
  !   SHARED  : one frequency group at a time on a single set of matrices, with
  !             the assembly parallel over rows and the inversion parallel over
  !             columns.  Matrix memory divided by the thread count.
  !
  ! Both modes write bit-identical output; they only differ in memory and time.
  ! The choice is automatic (512 MB of matrices by default) and can be forced
  ! with NEMOH_MATRIX_MODE=shared|private, or NEMOH_MATRIX_LIMIT_MB=<n>.
  ! -----------------------------------------------------------------------------------
  CALL SELECT_MATRIX_MODE(SharedMatrix, MAT_MB)

  ! Near-field kernel cache ------------------------------------------------------------
  ! The pressure integration needs grad(phi) on every wetted panel, whose kernel is
  ! exactly what the assembly already builds.  In SHARED mode the assembly and the
  ! group pass see the same frequency one after the other, so the kernel can be kept
  ! (6*Npanels^2 complex values) and the second N^2 sweep disappears.  PRIVATE mode
  ! would need one copy per thread, so it keeps the historical per-pair pass.
  NF_CACHED_MB = -1.
  IF (DoNearfield .AND. SharedMatrix .AND. NF_CACHE_WANTED()) THEN
    CALL NF_CACHE_ALLOC(Mesh%NPanels, Mesh%ISym)
    IF (NF_GEMM) THEN
      NF_CACHED_MB = REAL(3.D0*REAL(Mesh%NPanels,8)**2*(Mesh%ISym+1)*BYTES_PER_COMPLEX/1048576.D0,4)
    END IF
  END IF

  ! -----------------------------------------------------------------------------------
  ! Section 1: everything the solver is about to do, in one block.  Assembled here
  ! rather than printed piecemeal during initialisation: the Kochin cache, the
  ! near-field cache, the matrix mode and the problem count used to appear in four
  ! separate places above the progress line, which made the start of a run unreadable.
  !
  ! The BLAS pool is set before the block is written, so that its size is part of the
  ! same table instead of being announced from inside a SUBROUTINE.
  ! -----------------------------------------------------------------------------------
  CALL SET_BLAS_THREADS(SharedMatrix)

  CALL REPORT_BLANK()
  CALL REPORT_SECTION(1, 'Setup')
  WRITE(MSG,'(I0,A,I0,A)') Mesh%Npanels, ' panels x ', 2**Mesh%Isym, ' (symmetry) collocation points'
  CALL REPORT_KV('mesh', TRIM(MSG))
  WRITE(MSG,'(I0,A,I0,A,I0,A)') BodyConditions%Nproblems, ' problems in ', Ngroup, &
       ' frequency groups (', BodyConditions%Nproblems/MAX(Ngroup,1), ' each)'
  CALL REPORT_KV('problems', TRIM(MSG))
  WRITE(MSG,'(A,A,I0,A)') TRIM(SolverOpt%SNAME), ', ', SolverOpt%NP_GQ**2, ' Gauss points per panel'
  CALL REPORT_KV('linear', TRIM(MSG))
  IF (Env%depth == INFINITE_DEPTH) THEN
    WRITE(MSG,'(A)') 'infinite depth, INF tables in use'
  ELSE IF (UseInfTables) THEN
    WRITE(MSG,'(A,F0.1,A)') 'finite depth ', Env%depth, ' m, kD >= 20 reached, INF tables kept'
  ELSE
    WRITE(MSG,'(A,F0.1,A)') 'finite depth ', Env%depth, ' m, max kD < 20, INF tables skipped'
  END IF
  CALL REPORT_KV('green', TRIM(MSG))
  IF (BLAS_N > 0) THEN
    IF (SharedMatrix) THEN
      WRITE(MSG,'(A,I0,A)') 'OpenBLAS ', BLAS_N, ' thread(s), one frequency at a time'
    ELSE
      WRITE(MSG,'(A)') 'OpenBLAS 1 thread (one frequency per worker)'
    END IF
  ELSE
    WRITE(MSG,'(A)') 'reference BLAS, single-threaded'
  END IF
  CALL REPORT_KV('blas', TRIM(MSG))
  IF (DoKochin) THEN
    WRITE(MSG,'(I0,A,F0.1,A)') NthetaK, ' directions, ',                  &
         REAL(2*NthetaK,8)*REAL(Mesh%NPanels,8)*16.D0/1048576.D0, ' MB kernel per worker'
    CALL REPORT_KV('kochin', TRIM(MSG))
  END IF
  IF (DoNearfield) THEN
    IF (NF_CACHED_MB > 0.) THEN
      WRITE(MSG,'(A,F0.1,A,I0,A)') 'panel velocities + gradient kernel ', NF_CACHED_MB, &
           ' MB, ', Ngmax, ' problems per frequency'
    ELSE
      WRITE(MSG,'(A,I0,A)') 'panel velocities, per-pair gradient pass, ', Ngmax, ' per frequency'
    END IF
    CALL REPORT_KV('nearfield', TRIM(MSG))
  END IF
  ! "1 threads" reads like a bug; pick the singular when there is only one worker.
  IF (CFG_THREADS == 1) THEN
    THR_TXT = ' thread'
  ELSE
    THR_TXT = ' threads'
  END IF
  IF (SharedMatrix) THEN
    WRITE(MSG,'(A,F0.1,A,I0,A)') 'shared, ', MAT_MB/REAL(MAX(1,CFG_THREADS),8),    &
         ' MB per matrix x ', CFG_THREADS, TRIM(THR_TXT)
  ELSE
    WRITE(MSG,'(A,F0.1,A,I0,A)') 'private, ', MAT_MB/REAL(MAX(1,CFG_THREADS),8),   &
         ' MB per matrix x ', CFG_THREADS, TRIM(THR_TXT)
  END IF
  CALL REPORT_KV('matrix', TRIM(MSG))
  CALL REPORT_BLANK()

  ! Progress reporting ----------------------------------------------------------------
  ! The BEM loop is the only part of the run that can last minutes on a large mesh.
  ! One pip-style line refreshed in place replaces the twenty "5 % done" lines.
  CALL READ_PROGRESS_MODE()
  n_done = 0
  CALL SYSTEM_CLOCK(ck_tick0, ck_tickrate)
  prog_t0 = REAL(ck_tick0,8)/REAL(ck_tickrate,8)
  CALL REPORT_SECTION(2, 'Solve')
  IF (ProgressMode /= 0) CALL PROGRESS_RESET()
  CALL PROGRESS_BAR(0, BodyConditions%Nproblems)

  IF (SharedMatrix) THEN

    ! ---------------------------- SHARED ----------------------------------------
    ALLOCATE(ZIGB(Mesh%NPanels), ZIGS(Mesh%NPanels))
    ALLOCATE(Potential(Mesh%NPanels*2**Mesh%Isym))
    ALLOCATE(Momentum(Nintegration))
    ALLOCATE(S(Mesh%NPanels,Mesh%NPanels,2**Mesh%Isym))
    ALLOCATE(V(Mesh%NPanels,Mesh%NPanels,2**Mesh%Isym))
    ALLOCATE(Vinv(Mesh%NPanels,Mesh%NPanels,2**Mesh%Isym))
    IF (DoKochin) THEN
      ALLOCATE(KZP(Mesh%NPanels,NthetaK), KZM(Mesh%NPanels,NthetaK))
    END IF
    ! Near-field group buffers (single set, as the whole loop is serial here).
    IF (DoNearfield) THEN
      ALLOCATE(ZBall(Mesh%NPanels,Ngmax), ZSall(Mesh%NPanels,Ngmax))
      ALLOCATE(PotAll(Mesh%NPanels*2**Mesh%Isym,Ngmax))
      ALLOCATE(PhiErrGrp(Ngmax))
    END IF

    CALL SYSTEM_CLOCK(ck_bem0, ck_bem_rate)

    DO i_group = 1, Ngroup

      omega = BodyConditions%omega(GroupFirst(i_group)) ! Wave frequency
      ! Compute wave number
      IF ((Env%depth == INFINITE_DEPTH) .OR. (omega**2*Env%depth/Env%g >= 20)) THEN
        wavenumber = omega**2/Env%g
      ELSE
        wavenumber = X0(omega**2*Env%depth/Env%g)/Env%depth
        ! X0(y) returns the solution of y = x * tanh(x)
      END IF

      ! The Kochin kernels depend on (wavenumber, theta, geometry) only, so they
      ! are built once here and shared by all the problems of this frequency.
      IF (DoKochin) CALL PREPARE_KOCHIN_CACHE(Mesh, wavenumber, Env, KZP, KZM)

      DO i_problem = GroupFirst(i_group), GroupLast(i_group)
        i_local = i_problem - GroupFirst(i_group) + 1
        CALL PROCESS_PROBLEM(i_problem, omega, wavenumber,                   &
                             ZIGB, ZIGS, Potential, Momentum, S, V, Vinv,    &
                             KZP, KZM, i_local)
      END DO

      ! Near-field panel velocities: one pass over the N^2 Green coefficients for
      ! the whole group -- they depend on the wavenumber and the geometry only.
      IF (DoNearfield) THEN
        CALL RUN_NF_PASS(i_group, omega, wavenumber)
        ! PhiErrNear is a shared scalar inside the parallel region.  Today the
        ! near-field pass forces the SHARED matrix mode, which makes this frequency
        ! loop serial, so the update happens to be safe - but nothing in this file
        ! enforces that, and a future "near field + private matrix" combination
        ! would silently under-report the error estimate.  The critical section
        ! costs one lock per frequency group.
        !$OMP CRITICAL(phi_err_near)
        PhiErrNear = MAX(PhiErrNear, MAXVAL(PhiErrGrp))
        !$OMP END CRITICAL(phi_err_near)
      END IF

      ! One line per frequency in the log: a run that takes minutes has to show that
      ! it is progressing, otherwise it gets killed as "hung".  Inside CRITICAL so
      ! that the lines and the counter stay ordered (both branches use this text).
      !$OMP CRITICAL(log_progress)
      n_group_done = n_group_done + 1
      CALL SYSTEM_CLOCK(ck_log, ck_log_rate)
      WRITE(LogTextToBeWritten,'(A,I0,A,I0,A,F8.4,A,F8.1,A,F8.1,A)')         &
           '  [prog] freq ', n_group_done, '/', Ngroup, '  w=', omega,        &
           '  wall=', REAL(ck_log-ck_bem0,8)/REAL(ck_log_rate,8),             &
           ' s  eta=', REAL(ck_log-ck_bem0,8)/REAL(ck_log_rate,8)             &
           *REAL(Ngroup-n_group_done,8)/REAL(MAX(n_group_done,1),8), ' s'
      CALL LOG_NOTE(TRIM(wd), TRIM(LogTextToBeWritten))
      !$OMP END CRITICAL(log_progress)
    END DO

    CALL SYSTEM_CLOCK(ck_bem1, ck_bem_rate)
    T_BEM_WALL = REAL(ck_bem1-ck_bem0,8)/REAL(ck_bem_rate,8)

    DEALLOCATE(ZIGB, ZIGS, S, V, Vinv, Potential, Momentum)
    IF (DoKochin) DEALLOCATE(KZP, KZM)

  ELSE

    ! ---------------------------- PRIVATE ---------------------------------------
    CALL SYSTEM_CLOCK(ck_bem0, ck_bem_rate)

    !$OMP PARALLEL DEFAULT(SHARED)                                    &
    !$OMP& PRIVATE(i_group, omega, wavenumber, i_problem, i_local)    &
    !$OMP& PRIVATE(ZIGB, ZIGS, S, V, Vinv, Potential, Momentum)       &
    !$OMP& PRIVATE(KZP, KZM)                                          &
    !$OMP& PRIVATE(ZBall, ZSall, PotAll, PhiErrGrp)

    ALLOCATE(ZIGB(Mesh%NPanels), ZIGS(Mesh%NPanels))
    ALLOCATE(Potential(Mesh%NPanels*2**Mesh%Isym))
    ALLOCATE(Momentum(Nintegration))
    ALLOCATE(S(Mesh%NPanels,Mesh%NPanels,2**Mesh%Isym))
    ALLOCATE(V(Mesh%NPanels,Mesh%NPanels,2**Mesh%Isym))
    ALLOCATE(Vinv(Mesh%NPanels,Mesh%NPanels,2**Mesh%Isym))
    IF (DoKochin) ALLOCATE(KZP(Mesh%NPanels,NthetaK), KZM(Mesh%NPanels,NthetaK))
    IF (DoNearfield) THEN
      ALLOCATE(ZBall(Mesh%NPanels,Ngmax), ZSall(Mesh%NPanels,Ngmax))
      ALLOCATE(PotAll(Mesh%NPanels*2**Mesh%Isym,Ngmax))
      ALLOCATE(PhiErrGrp(Ngmax))
    END IF

    !$OMP DO SCHEDULE(DYNAMIC,1)
    DO i_group = 1, Ngroup

      omega = BodyConditions%omega(GroupFirst(i_group)) ! Wave frequency
      ! Compute wave number
      IF ((Env%depth == INFINITE_DEPTH) .OR. (omega**2*Env%depth/Env%g >= 20)) THEN
        wavenumber = omega**2/Env%g
      ELSE
        wavenumber = X0(omega**2*Env%depth/Env%g)/Env%depth
      END IF

      IF (DoKochin) CALL PREPARE_KOCHIN_CACHE(Mesh, wavenumber, Env, KZP, KZM)

      DO i_problem = GroupFirst(i_group), GroupLast(i_group)
        i_local = i_problem - GroupFirst(i_group) + 1
        CALL PROCESS_PROBLEM(i_problem, omega, wavenumber,                   &
                             ZIGB, ZIGS, Potential, Momentum, S, V, Vinv,    &
                             KZP, KZM, i_local)
      END DO

      ! Same group pass as in the SHARED branch.  This code already runs inside a
      ! parallel region, so COMPUTE_PANEL_VELOCITY_GROUP does not fork again: the
      ! Ngrp reuse applies, the row loop stays serial.
      IF (DoNearfield) THEN
        CALL RUN_NF_PASS(i_group, omega, wavenumber)
        PhiErrNear = MAX(PhiErrNear, MAXVAL(PhiErrGrp))
      END IF

      ! One line per frequency in the log: a run that takes minutes has to show that
      ! it is progressing, otherwise it gets killed as "hung".  Inside CRITICAL so
      ! that the lines and the counter stay ordered (both branches use this text).
      !$OMP CRITICAL(log_progress)
      n_group_done = n_group_done + 1
      CALL SYSTEM_CLOCK(ck_log, ck_log_rate)
      WRITE(LogTextToBeWritten,'(A,I0,A,I0,A,F8.4,A,F8.1,A,F8.1,A)')         &
           '  [prog] freq ', n_group_done, '/', Ngroup, '  w=', omega,        &
           '  wall=', REAL(ck_log-ck_bem0,8)/REAL(ck_log_rate,8),             &
           ' s  eta=', REAL(ck_log-ck_bem0,8)/REAL(ck_log_rate,8)             &
           *REAL(Ngroup-n_group_done,8)/REAL(MAX(n_group_done,1),8), ' s'
      CALL LOG_NOTE(TRIM(wd), TRIM(LogTextToBeWritten))
      !$OMP END CRITICAL(log_progress)
    END DO
    !$OMP END DO

    DEALLOCATE(ZIGB, ZIGS, S, V, Vinv, Potential, Momentum)
    IF (DoKochin) DEALLOCATE(KZP, KZM)
    IF (DoNearfield) DEALLOCATE(ZBall, ZSall, PotAll, PhiErrGrp)
    !$OMP END PARALLEL

    CALL SYSTEM_CLOCK(ck_bem1, ck_bem_rate)
    T_BEM_WALL = REAL(ck_bem1-ck_bem0,8)/REAL(ck_bem_rate,8)

  END IF

  ! Close the in-place progress bar so that the timing block starts on a fresh line.
  CALL PROGRESS_FINISH(BodyConditions%Nproblems, BodyConditions%Nproblems)
  CALL REPORT_BLANK()

  CALL PRINT_PHASE_TIME('BEM loop')

  ! -----------------------------------------------------------------------------------
  ! Section 3: where the time went.  One aligned table instead of the nine
  ! "[time] ... s" lines that used to be interleaved with the section headers,
  ! because the breakdown only matters when a run is slower than expected.
  ! -----------------------------------------------------------------------------------
  CALL REPORT_SECTION(3, 'Timing')
  CALL TIMING_ROW('setup (pre-loop)', REAL(ck_bem0-ck_run0,8)/REAL(MAX(ck_run_rate,1),8))
  CALL TIMING_ROW('BEM loop', T_BEM_WALL)
  CALL TIMING_ROW('  matrix assembly', T_BEM_ASM)
  IF (T_BEM_LISC > 0.005D0) CALL TIMING_ROW('    of which LISC', T_BEM_LISC)
  CALL TIMING_ROW('  LU inversion', T_BEM_INV)
  CALL TIMING_ROW('  solve + potential', T_BEM_SOLVE)
  ! Whatever is left of the loop wall time is the per-problem output work, of
  ! which the Kochin spectrum is the only non-negligible part.
  CALL TIMING_ROW('  Kochin + output', MAX(0.D0, T_BEM_WALL-T_BEM_ASM-T_BEM_INV-T_BEM_SOLVE))
  IF (DoNearfield) CALL TIMING_ROW('    of which near-field', T_NF_WALL)
  IF (DoKochin)    CALL TIMING_ROW('    of which Kochin', T_KOC_WALL)
  CALL REPORT_BLANK()

  ! Serial write of the force file, in the original problem order.
  ! The file is opened once: opening it per problem dominated the serial tail.
  CALL OPEN_FORCE_FILE(TRIM(wd)//'/results/Forces.dat', uForce)
  DO i_problem = 1, BodyConditions%Nproblems
    CALL WRITE_FORCE_LINE(uForce,                                           &
                          BodyConditions%Switch_type(i_problem),            &
                          BodyConditions%omega(i_problem),                  &
                          MomentumAll(:, i_problem))
  END DO
  CLOSE(uForce)
  CALL PRINT_PHASE_TIME('force write')

  ! Single aggregated Kochin dump (one file for the whole run, read by the
  ! far-field post-processing).  Written serially in the original problem order.
  IF (DoKochin) THEN
    CALL WRITE_KOCHIN_ALL(TRIM(wd)//'/results/Kochin.dat')
    CALL PRINT_PHASE_TIME('kochin write')
  END IF

  ! Single aggregated dump of the panel velocities (near-field input for postProc).
  IF (DoNearfield) THEN
    CALL WRITE_PANEL_VELOCITY_ALL(TRIM(wd)//'/results/PanelVelocity.dat')
    CALL PRINT_PHASE_TIME('nearfield write')
  END IF

  ! The phi check belongs with the outputs it validates, not in the timing table.
  CALL REPORT_SECTION(4, 'Output')
  WRITE(MSG,'(I0,A)') BodyConditions%Nproblems, ' lines, one per problem, read by postProc'
  CALL REPORT_KV('Forces.dat', TRIM(MSG))
  IF (DoKochin)    CALL REPORT_KV('Kochin.dat', 'far-field hand-over')
  IF (DoNearfield) THEN
    CALL REPORT_KV('PanelVelocity.dat', 'near-field hand-over')
    WRITE(MSG,'(A,ES10.3)') 'max rel. diff vs BEM ', PhiErrNear
    CALL REPORT_KV('phi check', TRIM(MSG))
  END IF

  ! Closing summary.  END_RECORD_TIME writes the wall clock and the accumulated
  ! CPU time to the log in its own layout (that is the historical contract), but is
  ! asked not to echo them: on this toolchain CPU_TIME reports well below the wall
  ! clock even single-threaded, so putting the two numbers side by side on the
  ! console invites reading them as a speed-up factor that is not there.
  CALL SYSTEM_CLOCK(ck_nf1, ck_run_rate)
  T_WALL_RUN = REAL(ck_nf1-ck_run0,8)/REAL(ck_run_rate,8)
  CALL CPU_TIME(tcpu_end)
  CALL END_RECORD_TIME(tcpu_start, TRIM(wd)//'/logfile.txt', T_WALL_RUN, Echo=.FALSE.)

  CALL REPORT_RULE()
  CALL TIMING_ROW('wall clock', REAL(T_WALL_RUN,8))
  CALL REPORT_BLANK()

  CALL LOG_NOTE(TRIM(wd), '=== [solver] end   '//LOG_TIMESTAMP()//'   OK   wall '  &
       //TRIM(ADJUSTL(REAL_TXT(T_WALL_RUN)))//' s')
  CALL FLUSH(OUTPUT_UNIT)
  ! Finalize ---------------------------------------------------------------------------

  DEALLOCATE(IGreen%FSP1,IGreen%FSM1,IGreen%VSP1,IGREEN%VSM1)
  ! The _INF tables exist only when some frequency satisfies kD >= 20
  ! (see UseInfTables above); guard the deallocation accordingly.
  IF (IGreen%USE_INF) THEN
    DEALLOCATE(IGreen%FSP1_INF,IGreen%FSM1_INF,IGreen%VSP1_INF,IGREEN%VSM1_INF)
  END IF
  DEALLOCATE(IGreen%XR,IGreen%XZ)
  DEALLOCATE(IGreen%APD1X,IGREEN%APD2X,IGREEN%APD1Z,IGREEN%APD2Z)
  DEALLOCATE(GroupFirst, GroupLast, MomentumAll)
  CALL NF_CACHE_FREE()
  IF (ALLOCATED(KochinAll)) DEALLOCATE(KochinAll)
  IF (ALLOCATED(VelAll))    DEALLOCATE(VelAll)
  IF (ALLOCATED(ZBall))     DEALLOCATE(ZBall, ZSall, PotAll, PhiErrGrp)

CONTAINS

  SUBROUTINE SELECT_MATRIX_MODE (shared, mb_out)
    ! Decide whether the influence matrices are shared between threads or
    ! duplicated per thread, and switch the two stage-level parallel switches
    ! accordingly.  All three inputs (thread count, threshold, forced mode) come
    ! from M_CONFIG, i.e. nemoh.conf, the environment or the defaults.
    LOGICAL, INTENT(OUT) :: shared
    REAL(8), INTENT(OUT), OPTIONAL :: mb_out
    REAL(8) :: mb, limit_mb, mmat
    INTEGER :: nthr

    nthr = MAX(1, CFG_THREADS)

    ! S and V (plus Vinv only on the legacy explicit-inverse path), each
    ! Npanels^2 complex entries.
    mmat = 2.D0
    IF (SolverOpt%ID == ID_INVERT) mmat = 3.D0
    ! BIN_CSIZE is the size of a COMPLEX in this build (8 or 16 bytes).  A
    ! hardcoded 16 doubled the reported figure in a single-precision build,
    ! which is what the "matrix limit" switching decision is based on.
    mb = mmat*REAL(Mesh%Npanels,8)**2*REAL(BIN_CSIZE,8)*REAL(nthr,8)/1048576.D0

    limit_mb = REAL(CFG_MATRIX_LIMIT_MB,8)

    SELECT CASE (CFG_MATRIX_MODE)
    CASE (1)    ; shared = .TRUE.
    CASE (2)    ; shared = .FALSE.
    CASE DEFAULT; shared = (mb > limit_mb)
    END SELECT

    ! The near-field hand-over keeps the source strengths of a whole frequency
    ! group in ZBall/ZSall/PotAll, which are PRIVATE in the PRIVATE mode.  Those
    ! contained routines (PROCESS_PROBLEM, RUN_NF_PASS) reach the buffers by host
    ! association, and an OpenMP private copy is not visible there: they read the
    ! master thread's copy instead, which is unallocated -> segfault on the first
    ! group.  The near field also only gets its kernel cache (and the BLAS-3 pass)
    ! in SHARED mode, so SHARED is both the correct and the faster choice here.
    IF (DoNearfield .AND. .NOT. shared) THEN
      CALL REPORT_TAG('info', 'near field needs SHARED matrices: mode forced to shared')
      shared = .TRUE.
    END IF

    ASSEMBLY_PARALLEL = shared
    GAUSSZ_PARALLEL   = shared

    ! The memory figure is reported once, in the "Setup" section: printing it here
    ! put it above the section header, where it read as a stray line.
    IF (PRESENT(mb_out)) mb_out = mb
  END SUBROUTINE SELECT_MATRIX_MODE

  SUBROUTINE PROCESS_PROBLEM (iprob, om, wn, ZB, ZS, Pot, Mom, SS, VV, VI, KZP, KZM, igrp)
    ! Solve one problem and write its post-processing outputs.
    INTEGER, INTENT(IN) :: iprob
    REAL,    INTENT(IN) :: om, wn
    COMPLEX, DIMENSION(Mesh%Npanels),               INTENT(OUT)   :: ZB, ZS
    COMPLEX, DIMENSION(Mesh%Npanels*2**Mesh%Isym),  INTENT(OUT)   :: Pot
    COMPLEX, DIMENSION(Nintegration),               INTENT(OUT)   :: Mom
    COMPLEX, DIMENSION(Mesh%Npanels,Mesh%Npanels,2**Mesh%Isym), &
                                                    INTENT(INOUT) :: SS, VV, VI
    ! Kochin kernels of the current frequency, built once by the caller.  They
    ! are absent when the Kochin calculation is switched off.
    COMPLEX, DIMENSION(:,:), OPTIONAL, INTENT(IN) :: KZP, KZM
    ! Position of this problem inside its frequency group, used to park its
    ! sources in the group buffers for the near-field pass (see
    ! COMPUTE_PANEL_VELOCITY_GROUP).  Absent when the near field is off.
    INTEGER, OPTIONAL, INTENT(IN) :: igrp
    INTEGER :: ck_k0, ck_k1, ck_kr   ! local: private to the calling thread by construction

    !===============
    ! BEM Resolution
    !===============
    CALL SOLVE_POTENTIAL_DIRECT                                              &
    !==========================
    ( VFace, Mesh, Env, om, wn, IGreen,                                      &
      BodyConditions%NormalVelocity(1:Mesh%Npanels*2**Mesh%Isym, iprob),     &
      SS, VV, VI, ZB, ZS,                                                    &
      Pot, SolverOpt, TRIM(wd))

    !===========================
    ! Post processing and output
    !===========================

    ! Forces are only accumulated here: the shared file is written afterwards,
    ! serially, so the output stays identical to the serial run.
    CALL COMPUTE_MOMENTUM(Mesh, Env%rho, Pot, Mom)
    MomentumAll(:, iprob) = Mom(:)

    ! Per-problem field files live in their own sub-directory (created by
    ! ENSURE_TREE_BEM): 1100 problems x 1.8 MB of pressure fields is the bulk of
    ! a large run, and keeping them out of results/ makes the delivered files in
    ! results/ readable at a glance.  The file NAME keeps its "pressure." /
    ! "freesurface." prefix so that anything matching by basename still works.
    IF (BodyConditions%Switch_Potential(iprob) == 1) THEN
      CALL WRITE_DATA_ON_MESH                                        &
      !=======================
      ( Mesh,                                                        &
        Env%rho*II*om*Pot,                                           &
        TRIM(wd)//'/results/pressure/pressure.'//string(iprob)//'.dat' &
        )
    END IF

    ! Kochin spectrum: kept in memory, written once for the whole run (see the
    ! single aggregated dump after the frequency loop).  Each problem owns its
    ! own column, so the parallel loop needs no critical section here.
    IF (BodyConditions%Switch_Kochin(iprob) == 1) THEN
      IF (DoKochin .AND. PRESENT(KZP)) THEN
        CALL SYSTEM_CLOCK(ck_k0, ck_kr)
        CALL COMPUTE_KOCHIN_SPECTRUM_FAST(Mesh, ZB, ZS, KZP, KZM, KochinAll(:, iprob))
        CALL SYSTEM_CLOCK(ck_k1, ck_kr)
        !$OMP ATOMIC UPDATE
        T_KOC_WALL = T_KOC_WALL + REAL(ck_k1-ck_k0,8)/REAL(ck_kr,8)
      END IF
    END IF

    ! Near-field input: first-order velocity on the panels.  The velocity pass is
    ! NOT done here -- the (I,J) Green coefficients it needs are the same for every
    ! problem of the frequency, so the sources are parked in the group buffers and
    ! the caller runs one shared pass over N^2 when the group is finished.
    IF (DoNearfield .AND. PRESENT(igrp)) THEN
      ZBall(:, igrp) = ZB(:)
      ZSall(:, igrp) = ZS(:)
      PotAll(:, igrp) = Pot(:)
    END IF

    IF (BodyConditions%Switch_FreeSurface(iprob) == 1) THEN
      CALL COMPUTE_AND_WRITE_FREE_SURFACE_ELEVATION                &
      !============================================
      ( TRIM(wd)//'/mesh/Freesurface.dat', IGreen, VFace,          &
        Mesh, Env, om, wn, ZB, ZS,                                 &
        TRIM(wd)//'/results/freesurface/freesurface.'//string(iprob)//'.dat' &
        )
    END IF

    IF (BodyConditions%Switch_SourceDistr(iprob) == 1) THEN
      CALL WRITE_SOURCES(ZB, ZS, Mesh%Npanels,                     &
       TRIM(wd)//'/results/sources/sources.'//string(iprob)//'.dat')
    END IF

    ! Progress is reported last, so that the number printed really means
    ! "problem finished", output files included.
    CALL PROGRESS_TICK(om)

  END SUBROUTINE PROCESS_PROBLEM

  !------------------------------------------------------------------------------------
  ! One call per solved problem.  The counter is updated atomically, so the same
  ! routine serves both execution modes: in PRIVATE mode several threads report
  ! concurrently and the order is arbitrary, but the count is always exact.
  !
  ! Printing is throttled to every 5 % of the problems.  A line per problem would
  ! flood the log, and on a small mesh it would cost more than the solve itself.
  !------------------------------------------------------------------------------------
  !------------------------------------------------------------------------------------
  ! One near-field group pass, timed.  The clock variables are locals, so the
  ! routine is safe to call from inside the parallel frequency loop (PRIVATE
  ! mode); only the accumulator is shared, and it is updated atomically.
  !------------------------------------------------------------------------------------
  SUBROUTINE RUN_NF_PASS (ig, om, wn)
    INTEGER, INTENT(IN) :: ig
    REAL,    INTENT(IN) :: om, wn
    INTEGER :: c0, c1, rt

    CALL SYSTEM_CLOCK(c0, rt)
    CALL COMPUTE_PANEL_VELOCITY_GROUP(GroupLast(ig)-GroupFirst(ig)+1, &
         GroupFirst(ig), Mesh, VFace, IGreen, om, wn, Env,                &
         ZBall, ZSall, PotAll, VelAll, PhiErrGrp, S)
    CALL SYSTEM_CLOCK(c1, rt)
    !$OMP ATOMIC UPDATE
    T_NF_WALL = T_NF_WALL + REAL(c1-c0,8)/REAL(rt,8)
  END SUBROUTINE RUN_NF_PASS

  LOGICAL FUNCTION NF_CACHE_WANTED ()
    ! NEMOH_NF_GEMM=0 keeps the historical per-pair kernel evaluation, which is the
    ! reference to compare a new build against.
    CHARACTER(LEN=8) :: v
    INTEGER :: n
    NF_CACHE_WANTED = .TRUE.
    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_NF_GEMM', v, n)
    IF (n > 0) THEN
      IF (TRIM(ADJUSTL(v)) == '0') NF_CACHE_WANTED = .FALSE.
    END IF
  END FUNCTION NF_CACHE_WANTED

  SUBROUTINE PROGRESS_TICK (om)
    REAL, INTENT(IN) :: om
    INTEGER :: done
    CHARACTER(LEN=24) :: note

    IF (ProgressMode == 0) RETURN

    !$OMP ATOMIC UPDATE
    n_done = n_done + 1
    done   = n_done

    ! A bar redrawn on every problem would spend more time in the terminal than in
    ! the maths, so it refreshes on 1 % steps only (plus the final one).  That is
    ! still far finer than the old 5 % line, and with a single line on screen.
    IF (MOD(done, MAX(1, BodyConditions%Nproblems/100)) /= 0 .AND. &
        done /= BodyConditions%Nproblems) RETURN

    ! The wave frequency is only meaningful while the problems are solved one at a
    ! time.  In PRIVATE mode several frequencies run concurrently, so the value
    ! would jump up and down and suggest a wrong ordering: it is left out there.
    note = ''
    IF (SharedMatrix) THEN
      ! "F7.4" alone would print "w= 0.1282" (the sign position is always there),
      ! so the number is left-trimmed before it is glued to the label.
      WRITE(note,'(A,F7.4)') 'w=', om
      note = 'w='//TRIM(ADJUSTL(note(3:)))
    END IF

    !$OMP CRITICAL(NEMOH_PROGRESS)
    CALL PROGRESS_BAR(done, BodyConditions%Nproblems, TRIM(note))
    !$OMP END CRITICAL(NEMOH_PROGRESS)
  END SUBROUTINE PROGRESS_TICK

  SUBROUTINE WRITE_KOCHIN_ALL (filename)
    ! One dump of every Kochin spectrum computed in this run.
    ! This file is the hand-over to postProcessor (MPP_FarField), which combines
    ! the spectra with the RAOs to get the mean drift force.  It is written once
    ! and removed by the post-processing once it has been used, so the results
    ! directory ends up with Farfield_Force.tec only.
    !
    !   line 1 : Ntheta  Nrecords
    !   record : <problem index>
    !            Ntheta lines  theta(rad)  |H|  phase(rad)
    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER :: u, i, ip, ndata

    ndata = 0
    DO ip = 1, BodyConditions%Nproblems
      IF (BodyConditions%Switch_Kochin(ip) == 1) ndata = ndata + 1
    END DO

    OPEN(NEWUNIT=u, FILE=filename, ACTION='WRITE')
    WRITE(u,*) NthetaK, ndata
    DO ip = 1, BodyConditions%Nproblems
      IF (BodyConditions%Switch_Kochin(ip) /= 1) CYCLE
      WRITE(u,*) ip
      DO i = 1, NthetaK
        WRITE(u,'(3(X,E16.8))') KOCHIN_THETA(i), ABS(KochinAll(i,ip)), &
                                ATAN2(AIMAG(KochinAll(i,ip)), REAL(KochinAll(i,ip)))
      END DO
    END DO
    CLOSE(u)

  END SUBROUTINE WRITE_KOCHIN_ALL

  SUBROUTINE WRITE_PANEL_VELOCITY_ALL (filename)
    ! One dump of the panel velocities computed in this run (near-field hand-over).
    !
    !   Unformatted stream container (Common/MBinary.f90), tag 'PVEL'.  Payload:
    !     int32   nrow, nprob, nnod          (nnod = 0: no mesh blocks)
    !     real    XM(3,nrow)                 panel centres, image panels included
    !     real    NRM(3,nrow)                panel normals (n_y mirrored for images)
    !     real    AREA(nrow)
    !     int32   CPan(nrow)                 body index of each panel
    !     real    XN(3,nnod)                 mesh nodes the connectivities refer to
    !     int32   PConn(4,nrow)              cyclically ordered, 1-based node index
    !     complex VelAll(4*nrow,nprob)       (phi, vx, vy, vz) per panel, per problem
    !
    !   The content is the one the ASCII version carried, only not formatted: on
    !   the FPU case 148 MB instead of 577 MB, written in ~1 s instead of 22-29 s,
    !   and read back by postProc without 6.5 million formatted conversions.
    !
    ! nrow is NPanels*2**Isym: for a Y-symmetric mesh the image panels follow the
    ! physical ones, exactly as in the potential / force arrays.
    ! postProcessor (MPP_NearField) removes the file once it has been read, and
    ! still accepts the ASCII layout written by an older solver.
    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER :: u, i, j, irow, nrow, nnod
    REAL,    ALLOCATABLE :: XMw(:,:), NRMw(:,:), ARea(:), XNw(:,:)
    INTEGER, ALLOCATABLE :: CP(:), PC(:,:)

    nrow = Mesh%NPanels*2**Mesh%Isym
    nnod = Mesh%Npoints*2**Mesh%Isym

    ! Geometry, image panels/nodes included, in the same order as the velocities.
    ALLOCATE(XMw(3,nrow), NRMw(3,nrow), ARea(nrow), CP(nrow), &
             XNw(3,nnod), PC(4,nrow))
    DO irow = 1, nrow
      i = MOD(irow-1, Mesh%NPanels) + 1
      XMw(1,irow) = Mesh%XM(1,i)
      NRMw(1,irow) = Mesh%N(1,i)
      XMw(3,irow) = Mesh%XM(3,i)
      NRMw(3,irow) = Mesh%N(3,i)
      IF (irow <= Mesh%NPanels) THEN
        XMw(2,irow)  =  Mesh%XM(2,i)
        NRMw(2,irow) =  Mesh%N(2,i)
        PC(:,irow)   =  Mesh%P(:,i)
      ELSE
        ! image panel (Y symmetry): same centre/area with y and n_y mirrored
        XMw(2,irow)  = -Mesh%XM(2,i)
        NRMw(2,irow) = -Mesh%N(2,i)
        PC(:,irow)   =  Mesh%P(:,i) + Mesh%Npoints
      END IF
      ARea(irow) = Mesh%A(i)
      CP(irow)   = Mesh%cPanel(i)
    END DO
    DO i = 1, Mesh%Npoints
      XNw(:,i) = Mesh%X(:,i)
    END DO
    DO i = Mesh%Npoints+1, nnod
      j = i - Mesh%Npoints
      XNw(1,i) =  Mesh%X(1,j)
      XNw(2,i) = -Mesh%X(2,j)
      XNw(3,i) =  Mesh%X(3,j)
    END DO

    OPEN(NEWUNIT=u, FILE=filename, ACCESS='STREAM', FORM='UNFORMATTED', &
         ACTION='WRITE', STATUS='REPLACE')
    CALL BIN_WRITE_HEAD(u,'PVEL')
    WRITE(u) INT(nrow,INT32), INT(BodyConditions%Nproblems,INT32), INT(nnod,INT32)
    WRITE(u) XMw, NRMw, ARea, CP
    WRITE(u) XNw, PC
    WRITE(u) VelAll
    CALL BIN_WRITE_END(u)
    CLOSE(u)

    DEALLOCATE(XMw, NRMw, ARea, CP, XNw, PC)

  END SUBROUTINE WRITE_PANEL_VELOCITY_ALL

  LOGICAL FUNCTION READ_NEARFIELD_FLAG (filename) RESULT(flag)
    ! mesh/Nearfield.dat holds a single integer written by preProc (1 = compute the
    ! near-field drift force, 0 = do not).  A missing file means off, so old working
    ! directories and old Nemoh.cal files keep running exactly as before.
    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER :: u, v, ios
    LOGICAL :: exists

    flag = .FALSE.
    INQUIRE(FILE=filename, EXIST=exists)
    IF (.NOT. exists) RETURN

    OPEN(NEWUNIT=u, FILE=filename, ACTION='READ')
    READ(u, *, IOSTAT=ios) v
    CLOSE(u)
    IF (ios == 0 .AND. v == 1) flag = .TRUE.

  END FUNCTION READ_NEARFIELD_FLAG

  SUBROUTINE READ_PROGRESS_MODE ()
    ! Value comes from M_CONFIG (nemoh.conf > NEMOH_PROGRESS > default).
    ProgressMode = CFG_PROGRESS
  END SUBROUTINE READ_PROGRESS_MODE

  SUBROUTINE SET_BLAS_THREADS (shared)
    ! Match the BLAS thread pool to the way the solver is parallelised.
    !   SHARED  : one frequency at a time, the factorisation is the only work
    !             in flight -> BLAS may use every thread.
    !   PRIVATE : one frequency per thread, every core is already busy ->
    !             a multi-threaded BLAS would oversubscribe by threads^2.
    ! Done here, and not left to the OPENBLAS_NUM_THREADS environment variable,
    ! because the default (all cores) silently degrades the private mode.
    ! The resulting pool size is not printed here: it is a row of section 1, so the
    ! value is handed back through BLAS_N and reported with the rest of the setup.
    LOGICAL, INTENT(IN) :: shared
#ifdef NEMOH_OPENBLAS
    INTEGER :: n, nthr
    nthr = CFG_THREADS
    IF (nthr <= 0) THEN
      !$ nthr = OMP_GET_MAX_THREADS()
      IF (nthr <= 0) nthr = 1
    END IF
    n = 1
    IF (shared) n = MAX(1, nthr)
    CALL OPENBLAS_SET_NUM_THREADS(n)
    BLAS_N = n
#else
    BLAS_N = 0
#endif
  END SUBROUTINE SET_BLAS_THREADS

  SUBROUTINE TIMING_ROW (label, sec)
    ! One row of the timing table: label left-justified in a fixed field, seconds
    ! right-justified in one column.  The label has to go through a variable: an A
    ! edit descriptor on a character *constant* pads on the LEFT, which right-aligns
    ! every label and destroys the table.
    CHARACTER(LEN=*), INTENT(IN) :: label
    REAL(8),          INTENT(IN) :: sec
    CHARACTER(LEN=24) :: l

    l = label
    WRITE(MSG,'(A,F9.2,A)') l, sec, ' s'
    CALL REPORT_LINE(TRIM(MSG))
  END SUBROUTINE TIMING_ROW

  SUBROUTINE PRINT_PHASE_TIME (label)
    ! Mirror the wall-clock time elapsed since the previous call into logfile.txt.
    ! The terminal copy is gone: nine "[time] ... s Prepare_FaceMesh" lines
    ! interleaved with the section headers were the main source of noise at the top
    ! of the run.  Section 3 presents the breakdown that matters, in one table.
    CHARACTER(LEN=*), INTENT(IN) :: label
    INTEGER, SAVE :: tprev = -1
    INTEGER :: tnow, irate
    REAL    :: dt

    CALL SYSTEM_CLOCK(tnow, irate)
    IF (tprev < 0) THEN
      dt = 0.0
    ELSE
      dt = REAL(tnow-tprev)/REAL(irate)
    END IF
    ! The first call happens before the working directory is read from the command
    ! line, so it must not be logged.
    IF (tprev >= 0) THEN
      WRITE(LogTextToBeWritten,'(A,F9.2,A,A)') '  [time] ', dt, ' s  ', TRIM(label)
      CALL LOG_NOTE(TRIM(wd), TRIM(LogTextToBeWritten))
    END IF
    tprev = tnow
  END SUBROUTINE PRINT_PHASE_TIME

  FUNCTION REAL_TXT(x) RESULT(s)
    REAL, INTENT(IN) :: x
    CHARACTER(LEN=16) :: s
    WRITE(s,'(F0.1)') x
  END FUNCTION REAL_TXT

  SUBROUTINE WARN_UNFINISHED_PREVIOUS_RUN(wd)
    ! The log is append-only, so an aborted run leaves a half-written entry with no
    ! end marker.  Say it out loud instead of letting it look like missing data.
    CHARACTER(LEN=*), INTENT(IN) :: wd
    INTEGER :: u, ios
    CHARACTER(LEN=512) :: line, lastline
    LOGICAL :: ex

    INQUIRE(FILE=TRIM(wd)//'/logfile.txt', EXIST=ex)
    IF (.NOT. ex) RETURN
    OPEN(NEWUNIT=u, FILE=TRIM(wd)//'/logfile.txt', ACTION='READ', IOSTAT=ios)
    IF (ios /= 0) RETURN
    lastline = ' '
    DO
      READ(u,'(A)',IOSTAT=ios) line
      IF (ios /= 0) EXIT
      IF (LEN_TRIM(line) > 0) lastline = line
    END DO
    CLOSE(u)
    IF (INDEX(lastline,'[solver] end') > 0) RETURN
    IF (INDEX(lastline,'Computation time') > 0) RETURN   ! older log, finished run
    IF (LEN_TRIM(lastline) == 0) RETURN
    CALL LOG_NOTE(TRIM(wd), '  [warn] the previous solver entry did not reach its end')
    CALL LOG_NOTE(TRIM(wd), '         (killed or crashed) last line was: '//TRIM(lastline))
  END SUBROUTINE WARN_UNFINISHED_PREVIOUS_RUN

  FUNCTION string (i) result (s)
    ! For example 5 -> "00005"
    INTEGER :: i
    CHARACTER(LEN=5) :: s
    WRITE(s, '(I0.5)') i
  END FUNCTION

END SUBROUTINE RUN_SOLVER
