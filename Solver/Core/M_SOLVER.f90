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
!   - R. Kurnia (2022), added LU decomp and GMRES solver
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - LU inversion parallelised over the columns; the driver selects
!       between one frequency at a time and one frequency per thread.
!     - Relative pivot check after LU_FACTORIZE (one warning per
!       process, LU_FACTORIZE runs once per frequency).
!     - GAUSSZ kept as a numerical-regression path that reproduces
!       the pre-2026 explicit inverse.
!--------------------------------------------------------------------------------------

MODULE M_SOLVER
  USE M_CONFIG
  IMPLICIT NONE

  PUBLIC :: GAUSSZ,LU_INVERS_MATRIX,LU_FACTORIZE,LU_SOLVE,GMRES_SOLVER,ReadTSolver,TSolver
  ! Set by the driver.  .TRUE.  -> one frequency at a time, the inversion
  ! parallelises itself over columns.  .FALSE. -> one frequency per thread, the
  ! inversion must stay serial or the barriers would be paid per thread.
  LOGICAL, SAVE, PUBLIC :: GAUSSZ_PARALLEL = .TRUE.
  INTEGER, PARAMETER, PUBLIC ::  ID_GAUSS=0
  INTEGER, PARAMETER, PUBLIC ::  ID_LU=1
  INTEGER, PARAMETER, PUBLIC ::  ID_GMRES=2
  ! Numerical-regression only: rebuild the explicit inverse and multiply by it,
  ! which is what ID_GAUSS used to do.  Same algebra, ~4x the work, negligible
  ! difference in the results - kept to reproduce pre-2026 output exactly.
  INTEGER, PARAMETER, PUBLIC ::  ID_INVERT=3

  ! One warning per process, not one per frequency (LU_FACTORIZE runs Nf times).
  LOGICAL, SAVE :: LU_PIVOT_WARNED = .FALSE.

  ! Definition of TYPE TSolver
  TYPE TSolver
    INTEGER       :: NP_GQ   !0= GAUSS, 1=LU, 2=GMRES
    INTEGER       :: ID      !0= GAUSS, 1=LU, 2=GMRES
    INTEGER       :: mRestart,MaxIter
    REAL          :: Tolerance
    REAL          :: eps_zmin
    CHARACTER(20) :: SNAME
  END TYPE TSolver


  CONTAINS

  ! Error exit that flushes the console first.  Everything printed before an
  ! abort goes to stdout, which is block-buffered when the run is redirected to
  ! a file, while "ERROR STOP" itself goes to stderr, which is not: the marker
  ! therefore lands ABOVE the lines that explain it (measured: 45 lines above,
  ! which read exactly like a crash in an unrelated stage).  Flushing inside the
  ! stop is cheaper than remembering to flush before every call site.
  SUBROUTINE STOP_FLUSHED()
    USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT
    CALL FLUSH(OUTPUT_UNIT)
    ERROR STOP 1
  END SUBROUTINE STOP_FLUSHED

  !---------------------------------------------------------------------------!

  SUBROUTINE ReadTSolver(SolverOpt,wd)

   ! The values come from M_CONFIG, which merges nemoh.conf, the environment and
   ! the legacy positional input_solver.txt (in that order of priority).
   TYPE(TSolver) :: SolverOpt
   CHARACTER(LEN=*) :: wd
   INTEGER       :: NPGQ

   CALL LOAD_CONFIG(wd)
   IF (.NOT.CFG_FOUND) THEN
     WRITE(*,*) ''
     WRITE(*,*) ' ERROR: no configuration found.'
     WRITE(*,*) '        Expected "nemoh.conf" or "input_solver.txt" in the working directory:'
     WRITE(*,*) '          ', TRIM(wd)
     WRITE(*,*) '        Minimal nemoh.conf:  gq_order = 2 / eps_zmin = 1e-3 / solver = gauss'
     CALL STOP_FLUSHED()
   END IF

   NPGQ              = CFG_GQ_ORDER
   SolverOpt%eps_zmin= CFG_EPS_ZMIN
   SolverOpt%ID      = CFG_SOLVER_ID
   SolverOpt%mRestart= CFG_GMRES_M
   SolverOpt%Tolerance = CFG_GMRES_TOL
   SolverOpt%MaxIter = CFG_GMRES_MAXIT
   IF (NPGQ<1 .OR. NPGQ>4) THEN
           WRITE(*,*) ''
           WRITE(*,*) 'Specify gq_order = N (1..4) in nemoh.conf, or N on line 1 of input_solver.txt'
           WRITE(*,*) 'for Gauss Quadrature with N in (1,4)'
       CALL STOP_FLUSHED()
   END IF
   SolverOpt%NP_GQ=NPGQ**2

   IF (SolverOpt%ID == ID_GAUSS .OR. SolverOpt%ID == ID_LU) THEN
            ! Both names now select the same kernel: factorise once with
            ! LAPACK GETRF and solve every right-hand side with GETRS.
            ! "gauss" keeps its historical meaning (direct elimination); the
            ! explicit inverse it used to build was never needed.
            SolverOpt%SNAME='LU FACTORISATION + SOLVE (LAPACK)'
   ELSE IF (SolverOpt%ID == ID_INVERT) THEN
            SolverOpt%SNAME='GAUSS-JORDAN INVERSE (legacy, 3-4x slower)'
   ELSE
            SolverOpt%SNAME='GMRES'
			  WRITE(*,*) ''
			  WRITE(*,*) 'ERROR: the GMRES solver is disabled for the BEM system in this build.'
			  WRITE(*,*) '       Set "solver = gauss" in nemoh.conf (or 0 on line 3 of input_solver.txt).'
			  CALL FLUSH(6)   ! stdout first: the message above must not be lost
			  ERROR STOP 1
          !  IF (SolverOpt%mRestart < 1) THEN
          !          WRITE(*,*) 'Specify in input_solver.txt, the restart parameter for GMRES, m>0 and m<Npanels'
          !          STOP
          !  END IF
    END IF

	END SUBROUTINE
!
!	
!	
!	
!	
  SUBROUTINE GAUSSZ(A,N, Ainv)

    ! Input
    INTEGER,                  INTENT(IN)   :: N
    COMPLEX, DIMENSION(N, N), INTENT(IN)   :: A
    ! Output
    COMPLEX, DIMENSION(N, N), INTENT(OUT)  :: Ainv

    ! Local variables
    INTEGER :: I, J, K, KK, L, IL, IP, LP
    COMPLEX :: C, P
    COMPLEX, ALLOCATABLE :: WS(:,:) ! Working matrix
    ! Pivot tests are RELATIVE to the matrix scale now.  The old absolute
    ! EPS=1E-20 could never trigger on a real influence matrix, so an
    ! ill-conditioned system used to produce silently wrong results.  Both
    ! thresholds are scaled by ANORM = max|A(i,j)|:
    !   pivot < PIVOT_WARN*ANORM : matrix nearly singular, results unreliable
    !                              (warned once per inversion)
    !   pivot < PIVOT_STOP*ANORM : numerically singular, abort
    ! On a well-conditioned mesh neither test fires and the arithmetic is
    ! untouched, so results stay bit-identical to the previous version.
    REAL, PARAMETER :: EPS=1E-20, PIVOT_WARN=1E-8, PIVOT_STOP=1E-15
    REAL :: ANORM
    LOGICAL :: WARNED

    ! Initialize working matrix
    ALLOCATE(WS(N,2*N))
    WS(:, 1:N)     = A
    WS(:, N+1:2*N) = CMPLX(0., 0.)
    DO I = 1, N
      WS(I, N+I) = CMPLX(1., 0.)
    END DO

    ! Scale of the system, used by the relative pivot tests below
    ANORM = MAXVAL(ABS(WS(:, 1:N)))
    IF (ANORM <= 0.0) THEN
      WRITE(*,'(A)') ' GAUSSZ: the influence matrix is identically zero.'
      CALL FLUSH(6)   ! stdout first: the message above must not be lost
      ERROR STOP 1
    END IF
    WARNED = .FALSE.


    ! ---------------------------------------------------------------------
    ! Gauss-Jordan inversion with partial pivoting.
    !
    ! Right-looking elimination parallel over the columns KK of the work
    ! matrix.  Once the pivot row J is fixed, column KK only reads WS(:,J) and
    ! WS(J,J) and writes WS(:,KK), so the columns are independent and the
    ! summation order along I is unchanged: the result is bit-identical to the
    ! serial elimination.  In Fortran column-major order the inner loop over I
    ! is the contiguous direction, so it also vectorises.
    !
    ! GAUSSZ_PARALLEL is .FALSE. when the caller already runs one frequency per
    ! thread: the per-iteration fork/join would then cost more than the
    ! elimination itself on a small mesh.
    ! ---------------------------------------------------------------------
    DO J = 1, N-1
      K = J
      DO IP = J+1, N
        IF ((ABS(WS(K, J))-ABS(WS(IP, J))) <= 0.0) K = IP
      END DO
      IF (K <= J) THEN
        DO LP = J, 2*N
          C = WS(J, LP)
          WS(J, LP) = WS(K, LP)
          WS(K, LP) = C
        END DO
      ELSE
        CALL CHECK_PIVOT(ABS(WS(J, J)))
      END IF
      ! The IF clause alone is not enough: when GAUSSZ_PARALLEL is false this
      ! routine is called from inside an OMP DO (one frequency per thread) and a
      ! PARALLEL DO may not be closely nested in another worksharing region.
      ! The body is duplicated on purpose: wrapping it in an internal
      ! subroutine costs ~1 us per column, and this loop is entered O(N^2)
      ! times per inversion - that alone tripled the inversion time.
      IF (GAUSSZ_PARALLEL .AND. (2*N-J)*(N-J) > 20000) THEN
        !$OMP PARALLEL DO SCHEDULE(DYNAMIC,8) PRIVATE(P)
        DO KK = J+1, 2*N
          P = WS(J, KK)/WS(J, J)
          DO I = J+1, N
            WS(I, KK) = WS(I, KK) - WS(I, J)*P
          END DO
        END DO
        !$OMP END PARALLEL DO
      ELSE
        DO KK = J+1, 2*N
          P = WS(J, KK)/WS(J, J)
          DO I = J+1, N
            WS(I, KK) = WS(I, KK) - WS(I, J)*P
          END DO
        END DO
      END IF
    END DO
    CALL CHECK_PIVOT(ABS(WS(N, N)))
    ! Back substitution: every column IL of the right-hand block is independent.
    IF (GAUSSZ_PARALLEL) THEN
      !$OMP PARALLEL DO SCHEDULE(STATIC)
      DO IL = N+1, 2*N
        DO J = N, 1, -1
          WS(J, IL) = WS(J, IL)/WS(J, J)
          DO I = 1, J-1
            WS(I, IL) = WS(I, IL) - WS(I, J)*WS(J, IL)
          END DO
        END DO
      END DO
      !$OMP END PARALLEL DO
    ELSE
      DO IL = N+1, 2*N
        DO J = N, 1, -1
          WS(J, IL) = WS(J, IL)/WS(J, J)
          DO I = 1, J-1
            WS(I, IL) = WS(I, IL) - WS(I, J)*WS(J, IL)
          END DO
        END DO
      END DO
    END IF

    ! Extract output
    Ainv(:, :) = WS(:, N+1:2*N)
    DEALLOCATE(WS)

CONTAINS

    SUBROUTINE CHECK_PIVOT(PIV)
      ! Relative pivot test, shared by the elimination loop and the final
      ! diagonal element.  ANORM/WARNED are host-associated.
      REAL, INTENT(IN) :: PIV

      IF (PIV <= MAX(EPS, PIVOT_STOP*ANORM)) THEN
        WRITE(*,'(A,ES10.3,A,ES10.3)') ' GAUSSZ: pivot |A(j,j)| =', PIV,        &
             ' is below the singularity threshold ', MAX(EPS, PIVOT_STOP*ANORM)
        WRITE(*,'(A)') '          (threshold is relative to max|A|).'
        WRITE(*,'(A)') '          The BEM system is numerically singular - aborting.'
        WRITE(*,'(A)') '          Check the mesh for duplicate/degenerate panels.'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      END IF
      IF (.NOT. WARNED .AND. PIV < PIVOT_WARN*ANORM) THEN
        WARNED = .TRUE.
        WRITE(*,'(A,ES10.3,A,ES10.3)') ' [pivots] WARNING: small pivot |A(j,j)| =', &
             PIV, '  (matrix scale max|A| =', ANORM
        WRITE(*,'(A)') '          ).  The BEM matrix is nearly singular;'
        WRITE(*,'(A)') '          results for this frequency may be inaccurate.'
      END IF
    END SUBROUTINE CHECK_PIVOT

	END SUBROUTINE
    !
	!
	!
   SUBROUTINE LU_INVERS_MATRIX(A,N,Ainv)
   ! ------------------------------------------------------------------
   ! Inversion of a general complex matrix through the LAPACK LU
   ! factorisation: GETRF (factorise, partial pivoting) + GETRI (invert).
   !
   ! The original NEMOH release shipped this routine with a bare STOP and
   ! the implementation commented out, because the single/double precision
   ! LAPACK symbols were selected at run time by CHECK_DOUBLE_PRECISION,
   ! a routine that does not exist in this version.  The selection is made
   ! at compile time instead, through the NEMOH_DOUBLE_PRECISION macro that
   ! CMake already defines, so both build flavours work.
   !
   ! This routine is required by the post-processor (RAO computation):
   ! without it postProc aborted before writing any RAO file.
   ! ------------------------------------------------------------------
    ! Input
    INTEGER,                  INTENT(IN)   :: N
    COMPLEX, DIMENSION(N, N), INTENT(IN)   :: A
    ! Output
    COMPLEX, DIMENSION(N, N), INTENT(OUT)  :: Ainv
    ! Local variables
    INTEGER :: INFO, LWORK
    INTEGER, DIMENSION(N) :: IPIV
    COMPLEX, ALLOCATABLE, DIMENSION(:) :: WORK

    IF (N < 1) THEN
       WRITE(*,*) 'LU_INVERS_MATRIX: matrix size must be positive'
       CALL FLUSH(6)   ! stdout first: the message above must not be lost
       ERROR STOP 1
    END IF

    Ainv = A
    ! GETRI is fastest with a blocked work array (nb is typically 32-64).
    ! The extra memory is negligible compared with the N*N matrices.
    LWORK = MAX(1, 64*N)
    ALLOCATE(WORK(LWORK))

#ifdef NEMOH_DOUBLE_PRECISION
    ! Double precision build: complex(8) -> ZGETRF / ZGETRI
    CALL ZGETRF(N, N, Ainv, N, IPIV, INFO)
    IF (INFO /= 0) THEN
       DEALLOCATE(WORK)
       WRITE(*,'(A,I0)') 'LU_INVERS_MATRIX: ZGETRF failed, INFO=',INFO
       CALL FLUSH(6)   ! stdout first: the message above must not be lost
       ERROR STOP 1
    END IF
    CALL ZGETRI(N, Ainv, N, IPIV, WORK, LWORK, INFO)
    IF (INFO /= 0) THEN
       DEALLOCATE(WORK)
       WRITE(*,'(A,I0)') 'LU_INVERS_MATRIX: ZGETRI failed, INFO=',INFO
       CALL FLUSH(6)   ! stdout first: the message above must not be lost
       ERROR STOP 1
    END IF
#else
    ! Single precision build (default): complex(4) -> CGETRF / CGETRI
    CALL CGETRF(N, N, Ainv, N, IPIV, INFO)
    IF (INFO /= 0) THEN
       DEALLOCATE(WORK)
       WRITE(*,'(A,I0)') 'LU_INVERS_MATRIX: CGETRF failed, INFO=',INFO
       CALL FLUSH(6)   ! stdout first: the message above must not be lost
       ERROR STOP 1
    END IF
    CALL CGETRI(N, Ainv, N, IPIV, WORK, LWORK, INFO)
    IF (INFO /= 0) THEN
       DEALLOCATE(WORK)
       WRITE(*,'(A,I0)') 'LU_INVERS_MATRIX: CGETRI failed, INFO=',INFO
       CALL FLUSH(6)   ! stdout first: the message above must not be lost
       ERROR STOP 1
    END IF
#endif

    DEALLOCATE(WORK)
    RETURN

	END SUBROUTINE
    !
    !
	!
   SUBROUTINE LU_FACTORIZE(A,N,IPIV)
   ! ------------------------------------------------------------------
   ! In-place LU factorisation of the influence matrix (LAPACK GETRF).
   !
   ! This replaces the "invert then MATMUL" pattern of the original
   ! NEMOH for the BEM solve.  Two reasons:
   !
   !   1. Cost.  The explicit inverse (Gauss-Jordan, or GETRF+GETRI) is
   !      ~2n^3 to 8/3 n^3 complex operations, while the factorisation
   !      alone is 2/3 n^3: a factor 3 to 4 in the dominant term of the
   !      whole run.
   !   2. BLAS-3.  GETRF is blocked and hits the cache-friendly Level-3
   !      kernels of the linked BLAS, whereas the hand written elimination
   !      is Level-2 (one rank-1 update per pivot) and is limited by
   !      memory bandwidth.
   !
   ! A is overwritten by its factors; IPIV holds the row interchanges and
   ! must be kept between the factorisation and every LU_SOLVE call.
   ! ------------------------------------------------------------------
    INTEGER,                  INTENT(IN)    :: N
    COMPLEX, DIMENSION(N, N), INTENT(INOUT) :: A
    INTEGER, DIMENSION(N),    INTENT(OUT)   :: IPIV
    INTEGER :: INFO
    INTEGER :: K
    REAL    :: ANORM, PIVMIN

#ifdef NEMOH_DOUBLE_PRECISION
    CALL ZGETRF(N, N, A, N, IPIV, INFO)
#else
    CALL CGETRF(N, N, A, N, IPIV, INFO)
#endif

    IF (INFO /= 0) THEN
       WRITE(*,'(A,I0)') ' LU_FACTORIZE: GETRF failed, INFO=',INFO
       IF (INFO > 0) WRITE(*,'(A,I0,A)') '              U(',INFO,',',INFO,') is exactly zero.'
       CALL STOP_FLUSHED()
    END IF

    ! --- relative pivot test ------------------------------------------------
    ! INFO > 0 only means "a pivot was EXACTLY zero".  The interesting case is a
    ! nearly singular matrix - duplicate panels, a very thin gap, an irregular
    ! frequency - where every pivot is merely small: GETRF returns 0 and the
    ! solve returns a plausible-looking set of numbers.  The Gauss-Jordan path
    ! has had this test for a long time, but it is only reachable with
    ! solver = invert; "lu" and "gauss" both land here.  Same idea, applied to
    ! the U diagonal that GETRF left in A.
    !
    ! Warning only, deliberately: the threshold cannot tell a genuinely
    ! ill-conditioned but usable model (a long thin hull, two close bodies) from
    ! a broken one, and turning a working model into a hard failure is worse
    ! than printing one line.  The pivot is reported once per process.
    IF (.NOT. LU_PIVOT_WARNED) THEN
       ANORM  = MAXVAL(ABS(A(:,1:N)))
       PIVMIN = MINVAL(ABS([(A(K,K),K=1,N)]))
       IF (ANORM > 0.) THEN
          IF (PIVMIN < MAX(1.0E-8, 4.0*EPSILON(1.0))*ANORM) THEN
             LU_PIVOT_WARNED = .TRUE.
             WRITE(*,'(A,ES10.3,A,ES10.3)') ' [pivots] WARNING: small relative pivot ', &
                  PIVMIN/ANORM, ' after LU factorisation (min|U(i,i)|/max|A|).'
             WRITE(*,'(A)') '          The BEM matrix is close to singular; the results at the'
             WRITE(*,'(A)') '          affected frequencies may be inaccurate.  A duplicate or a'
             WRITE(*,'(A)') '          degenerate panel is the usual cause.'
          END IF
       END IF
    END IF

   END SUBROUTINE
    !
	!
   SUBROUTINE LU_SOLVE(A,N,IPIV,B,X)
   ! ------------------------------------------------------------------
   ! X = A^-1 * B for a matrix already factorised by LU_FACTORIZE.
   ! GETRS costs 4 n^2 flops for one right-hand side, i.e. about three
   ! orders of magnitude less than the factorisation on a large mesh, so
   ! every wave direction of a frequency reuses the same factors.
   ! ------------------------------------------------------------------
    INTEGER,                  INTENT(IN)  :: N
    COMPLEX, DIMENSION(N, N), INTENT(IN)  :: A
    INTEGER, DIMENSION(N),    INTENT(IN)  :: IPIV
    COMPLEX, DIMENSION(N),    INTENT(IN)  :: B
    COMPLEX, DIMENSION(N),    INTENT(OUT) :: X
    INTEGER :: INFO

    X = B
#ifdef NEMOH_DOUBLE_PRECISION
    CALL ZGETRS('N', N, 1, A, N, IPIV, X, N, INFO)
#else
    CALL CGETRS('N', N, 1, A, N, IPIV, X, N, INFO)
#endif

    IF (INFO /= 0) THEN
       WRITE(*,'(A,I0)') ' LU_SOLVE: GETRS failed, INFO=',INFO
       CALL STOP_FLUSHED()
    END IF

   END SUBROUTINE
    !
	!
    SUBROUTINE GMRES_SOLVER(A,B,ZOL_GMRES,nD,SolverOpt)
    ! Input
    INTEGER,                    INTENT(IN)   :: nD
    COMPLEX, DIMENSION(nD, nD), INTENT(IN)   :: A
   COMPLEX, DIMENSION(nD),     INTENT(IN)   :: B
   Type(TSolver),              INTENT(IN)   :: SolverOpt
   ! Output
   COMPLEX, DIMENSION(nD),     INTENT(OUT)  :: ZOL_GMRES
  
   INTEGER ID_DP
  
  !   For GMRES variables and parameters
   integer mD  ! dimension for othonormal basis mD, and the matrix size nD x nD
   integer i,j,lda, lwork, ldstrt
   integer revcom, colx, coly, colz, nbscal
   integer irc(5), icntl(8), info(3)
   integer matvec, precondLeft, precondRight, dotProd
   parameter (matvec=1, precondLeft=2, precondRight=3, dotProd=4)
   integer nout
   complex, dimension(:), allocatable :: work
   real  cntl(5), rinfo(2)
   complex ZERO, ONE
   parameter (ZERO = (0.0e0, 0.0e0), ONE = (1.0e0, 0.0e0))
  
   CALL CHECK_DOUBLE_PRECISION(ID_DP)
  
   mD=SolverOpt%mRestart
  
   lda=nD
   ldstrt = mD
   !lwork = ldstrt**2 + ldstrt*(lda+5) + 5*lda + 1
   lwork = ldstrt**2 + ldstrt*(lda+5) + 6*lda + 2      !if Icntl(5)=0 or 1 and Icntl(8)=1
   allocate(work(lwork))
   !write(*,*) lwork
  
	WRITE(*,'(A)') ' ERROR: the GMRES solver is disabled in this build.'
	WRITE(*,'(A)') '        Use "solver = gauss" or "solver = lu" in nemoh.conf.'
	CALL STOP_FLUSHED()
   
   !if (nD.gt.lda) then
   !    STOP
   !endif
  
  ! !***************************************
  ! ! setting up the RHS
  !      work(nD+1:2*nD)=B(1:nD)
  ! !*****************************************
  ! !** Reverse communication implementation
  ! !*
  !
  ! !*******************************************************
  ! !** Initialize the control parameters to default value
  ! !*******************************************************
  ! !*
  ! IF (ID_DP.EQ.1) THEN
  !       call init_zgmres(icntl,cntl)
  ! ELSE
  !       call init_cgmres(icntl,cntl)
  ! ENDIF
  ! !*
  ! !*************************
  ! !*c Tune some parameters
  ! !*************************
  ! !*The tolerance
  !       icntl(1)=SolverOpt%Tolerance
  ! !* Save the convergence history on standard output
  !       icntl(3) = 40
  ! !* Maximum number of iterations
  !       icntl(7) =SolverOpt%MaxIter
  ! !*
  ! !* preconditioner location
  !       icntl(4) = 1
  ! !* orthogonalization scheme
  !       icntl(5)=0
  ! !* initial guess
  !       icntl(6) = 0
  ! !* residual calculation strategy at restart
  !       icntl(8) = 1
  ! !****************************************
  ! !*
  !
  ! IF (ID_DP.EQ.1) THEN
  ! 10     call drive_zgmres(nD,nD,mD,lwork,work,irc,icntl,cntl,info,rinfo)
  !                revcom = irc(1)
  !                colx   = irc(2)
  !                coly   = irc(3)
  !                colz   = irc(4)
  !                nbscal = irc(5)
  !         !*
  !         IF (revcom.eq.matvec) then
  !         !* perform the matrix vector product
  !         !*        work(colz) <-- A * work(colx)
  !                 call zgemv('N',nD,nD,ONE,A,lda,work(colx),1,ZERO,work(colz),1)
  !                 goto 10
  !         !*
  !         ELSE IF (revcom.eq.precondLeft) then
  !         !* perform the left preconditioning
  !         !*         work(colz) <-- M^{-1} * work(colx)
  !
  !                  call zcopy(nD,work(colx),1,work(colz),1)
  !                  call ztrsm('L','L','N','N',nD,1,ONE,A,lda,work(colz),nD)
  !                  goto 10
  !         !*
  !         ELSE IF (revcom.eq.precondRight) then
  !         !* perform the right preconditioning
  !
  !                  call zcopy(nD,work(colx),1,work(colz),1)
  !                  call ztrsm('L','U','N','N',nD,1,ONE,A,lda,work(colz),nD)
  !                  goto 10
  !         !*
  !         ELSE IF (revcom.eq.dotProd) then
  !         !*      perform the scalar product
  !         !*      work(colz) <-- work(colx) work(coly)
  !         !*
  !
  !                  call zgemv('C',nD,nbscal,ONE,work(colx),nD,work(coly),1,ZERO,work(colz),1)
  !                  goto 10
  !         END IF
  ! ELSE
  ! 12     call drive_cgmres(nD,nD,mD,lwork,work,irc,icntl,cntl,info,rinfo)
  !                revcom = irc(1)
  !                colx   = irc(2)
  !                coly   = irc(3)
  !                colz   = irc(4)
  !                nbscal = irc(5)
  !         !*
  !         IF (revcom.eq.matvec) then
  !         !* perform the matrix vector product
  !         !*        work(colz) <-- A * work(colx)
  !                 call cgemv('N',nD,nD,ONE,A,lda,work(colx),1,ZERO,work(colz),1)
  !                 goto 12
  !         !*
  !         ELSE IF (revcom.eq.precondLeft) then
  !         !* perform the left preconditioning
  !         !*         work(colz) <-- M^{-1} * work(colx)
  !
  !                  call ccopy(nD,work(colx),1,work(colz),1)
  !                  call ctrsm('L','L','N','N',nD,1,ONE,A,lda,work(colz),nD)
  !                  goto 12
  !         !*
  !         ELSE IF (revcom.eq.precondRight) then
  !         !* perform the right preconditioning
  !
  !                  call ccopy(nD,work(colx),1,work(colz),1)
  !                  call ctrsm('L','U','N','N',nD,1,ONE,A,lda,work(colz),nD)
  !                  goto 12
  !         !*
  !         ELSE IF (revcom.eq.dotProd) then
  !         !*      perform the scalar product
  !         !*      work(colz) <-- work(colx) work(coly)
  !         !*
  !
  !                  call cgemv('C',nD,nbscal,ONE,work(colx),nD,work(coly),1,ZERO,work(colz),1)
  !                  goto 12
  !         END IF
  ! END IF
  ! !*
  ! if (info(1).eq.0) then
  !     write(*,*) ' Normal exit'
  !     write(*,*) ' Convergence after ', info(2),' iterations'
  !     write(*,*) ' '
  !    ! write(*,*) ' Backward error - preconditioned system', rinfo(1)
  !    ! write(*,*) ' Backward error - unpreconditioned system', rinfo(2)
  !    ! write(*,*) ' Solution : '
  !     ZOL_GMRES(:)=work(1:nD)
  !    ! write(*,*) ' Optimal size for workspace ', info(3)
  ! else if (info(1).eq.-1) then
  !     write(*,*) ' Bad value of n'
  ! else if (info(1).eq.-2) then
  !     write(*,*) ' Bad value of m'
  ! else if (info(1).eq.-3) then
  !     write(*,*) ' Too small workspace. '
  !     write(*,*) ' Minimal value should be ', info(2)
  ! else if (info(1).eq.-4) then
  !     write(*,*) ' No convergence after ', icntl(7), ' iterations'
  !     write(*,*) ' switched to LU decomposition solver'
  !     write(*,*) ' '
  !     CALL LU_SOLVER(A,B,ZOL_GMRES,nD,nD,1)
  !  else if (info(1).eq.-5) then
  !     write(*,*) ' Type of preconditioner not specified'
  !  endif
!*!*****************************
  !    deallocate(work)
  END SUBROUTINE

    SUBROUTINE CHECK_DOUBLE_PRECISION(ID_DP)
    INTEGER ID_DP
    REAL testREAL

    IF (KIND(testREAL)==KIND(1.d0)) THEN
        ID_DP=1
    ELSE
        ID_DP=0
    END IF
    !    print*,'ID_DP=', ID_DP, '      '
    RETURN
    END SUBROUTINE

END MODULE
