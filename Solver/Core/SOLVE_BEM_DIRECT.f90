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
!   - J. Singh
!   - P. Guével
!   - J.C. Daubisse
!   - R. Kurnia (2020)
!--------------------------------------------------------------------------------------
!
! Resolution of the boundary elements problem
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - Assembly parallelised over the row index when the matrix is
!       shared; serial inside each thread when there is one matrix per
!       thread (the barriers would be paid per thread otherwise).
!     - The gradient kernel is kept in a THREADPRIVATE cache for the
!       near-field integration instead of being discarded.
!--------------------------------------------------------------------------------------

MODULE SOLVE_BEM_DIRECT

  USE Constants
  USE MMesh,              ONLY: TMesh
  USE MFace,              ONLY: TVFace
  USE MEnvironment,       ONLY: TEnvironment

  ! Green functions
  USE M_INITIALIZE_GREEN, ONLY: TGREEN, LISC
  USE GREEN_2,            ONLY: VNSINFD, VNSFD

  ! Solver for linear problem
  USE M_SOLVER,           ONLY:GAUSSZ,LU_INVERS_MATRIX,LU_FACTORIZE,LU_SOLVE, &
                               GMRES_SOLVER,ID_GAUSS,ID_LU,ID_GMRES,ID_INVERT,TSolver
  ! Near-field kernel cache: the gradient kernel built here is the one the near-field
  ! pressure integration needs, so it is kept instead of being thrown away.
  USE M_PANEL_VELOCITY,   ONLY: NF_GEMM, NKX, NKY, NKZ, NKMX, NKMY, NKMZ
 
  IMPLICIT NONE

  PUBLIC :: SOLVE_POTENTIAL_DIRECT
  PUBLIC :: T_BEM_ASM, T_BEM_INV, T_BEM_SOLVE, T_BEM_LISC, RESET_BEM_TIMERS
  ! .TRUE.  -> the frequency loop runs one frequency at a time and the assembly
  !            is parallelised over the row index (shared influence matrices).
  ! .FALSE. -> one frequency per thread, the assembly must stay serial inside
  !            each thread (per-thread influence matrices).
  LOGICAL, SAVE, PUBLIC :: ASSEMBLY_PARALLEL = .TRUE.

  PRIVATE
  ! Those variables will be conserved between calls of the subroutine.
  ! THREADPRIVATE is mandatory: in per-thread-matrix mode each thread handles a
  ! different frequency group, and a shared cache would be overwritten by the
  ! other threads, forcing every problem to reassemble its matrix (~11x slower).
  ! In shared-matrix mode only one thread walks the frequencies, so the private
  ! copy is simply the only one used.
  REAL :: Omega_previous = -1.0
  !$OMP THREADPRIVATE(Omega_previous)

  ! Pivot indices of the LU factors of the two influence matrices
  ! (symmetric case).  They must survive between the problems that share a
  ! frequency: the factors are built once and reused by every wave direction.
  ! THREADPRIVATE for the same reason as Omega_previous.
  INTEGER, ALLOCATABLE, SAVE :: IPIV1(:), IPIV2(:)
  !$OMP THREADPRIVATE(IPIV1, IPIV2)
  LOGICAL, SAVE :: FACTORISED = .FALSE.
  !$OMP THREADPRIVATE(FACTORISED)

  ! Wall-clock accumulators for the three stages of one frequency group.
  ! The frequency loop is serial, so these are plain wall-clock totals.
  REAL(8), SAVE :: T_BEM_ASM = 0.D0    ! influence matrix assembly + LISC
  REAL(8), SAVE :: T_BEM_LISC = 0.D0   ! LISC only (subset of T_BEM_ASM)
  REAL(8), SAVE :: T_BEM_INV = 0.D0    ! factorization / inversion of V
  REAL(8), SAVE :: T_BEM_SOLVE = 0.D0  ! back-substitution + potential on body


CONTAINS

  SUBROUTINE SOLVE_POTENTIAL_DIRECT              &
  ( VFace, Mesh, Env, omega, wavenumber, IGreen, &
    NVel, S,V,Vinv,ZIGB, ZIGS,Potential,SolverOpt,wd)

  ! Input/output
  TYPE(TVFace),                                   INTENT(IN)    :: VFace
  TYPE(TMesh),                                    INTENT(IN)    :: Mesh
  TYPE(TEnvironment),                             INTENT(IN)    :: Env
  REAL,                                           INTENT(IN)    :: omega, wavenumber
  TYPE(TGREEN),                                   INTENT(INOUT) :: IGreen
  TYPE(TSolver),                                  INTENT(IN)    :: SolverOpt
  COMPLEX, DIMENSION(Mesh%Npanels*2**Mesh%Isym),  INTENT(IN)    :: NVel
  COMPLEX, DIMENSION(Mesh%Npanels),               INTENT(OUT)   :: ZIGB, ZIGS ! Source distribution
  COMPLEX, DIMENSION(Mesh%Npanels,Mesh%Npanels,2**Mesh%Isym),                     &
                                                  INTENT(INOUT) :: V,S,Vinv ! Influence Coef

  COMPLEX, DIMENSION(Mesh%Npanels*2**Mesh%Isym),  INTENT(OUT)   :: Potential

  INTEGER :: I, J,FLAG_CAL,ITERLID
  ! Stage timers
  INTEGER :: ck_t0, ck_t1, ck_rate
  REAL(8) :: dt_t
  ! Return of GREEN_1 module
  REAL :: FSP, FSM
  REAL, DIMENSION(3) :: VSXP, VSXM

  ! Return of GREEN_2 module
  COMPLEX :: SP, SM
  COMPLEX, DIMENSION(3) :: VSP, VSM

  COMPLEX, DIMENSION(Mesh%NPanels, 2**Mesh%ISym) :: ZOL
  COMPLEX, DIMENSION(Mesh%Npanels) :: RHS ! temporary variable
  ! Work vectors for the symmetric potential reconstruction (two BLAS-2
  ! products instead of four MATMULs over built-temporary matrices).
  COMPLEX, DIMENSION(Mesh%NPanels) :: ZSUM, ZDIF, PSUM, PDIF

  CHARACTER(LEN=*),                               INTENT(IN)  :: wd

  ! IF (ABS(Omega) <= 1.E-4) THEN
  !   WRITE(*,*)'ABS(Omega)  = ',ABS(Omega),' < 1.E-4'
  !   STOP
  ! END IF

  ! TODO: Clean up those warning messages...
  ! IF (AMH-AKH <= 1e-3) THEN
  !   PRINT*, 'Depth is almost infinite: the infinite depth solver might be more efficient'
  ! END IF
  ! IF (omega**2*depth/g <= 0.1) THEN
  !   PRINT*, 'Depth is too low for the given wavelength'
  ! END IF
  FLAG_CAL=0
  !=====================================
  ! Construction of the influence matrix
  !=====================================
  !OPEN(200, FILE=wd//'/LinearSystem_temp.txt', ACTION='WRITE')

  IF (omega /= omega_previous) THEN
      CALL SYSTEM_CLOCK(ck_t0,ck_rate)
      ! Do not recompute if the same frequency is studied twice
      omega_previous = omega
      FLAG_CAL=1
      ! Initialization of the Green function computations.
      ! The LISC coefficients are THREADPRIVATE, so every thread that will read
      ! them through GET_LISC has to run LISC at least once.  In shared-matrix
      ! mode the call is wrapped in a PARALLEL region so that all threads are
      ! initialised for this frequency; in per-thread-matrix mode the caller is
      ! already inside a parallel region and each thread initialises its own
      ! copy when it reaches its own frequency.
      ! (IGreen is written concurrently with identical values; the solver no
      ! longer reads those fields.)
      IF (.NOT. Env%depth == INFINITE_DEPTH) THEN
        CALL SYSTEM_CLOCK(ck_t0,ck_rate)
        IF (ASSEMBLY_PARALLEL) THEN
          !$OMP PARALLEL
          CALL LISC(omega**2*Env%depth/Env%g, wavenumber*Env%depth,IGreen)
          !$OMP END PARALLEL
        ELSE
          CALL LISC(omega**2*Env%depth/Env%g, wavenumber*Env%depth,IGreen)
        END IF
        CALL SYSTEM_CLOCK(ck_t1,ck_rate)
        T_BEM_LISC=T_BEM_LISC+REAL(ck_t1-ck_t0,8)/REAL(ck_rate,8)
      END IF
      ITERLID=0
      ! Assembly is parallel over the COLUMN index J.
      !
      ! The original loop was parallel over rows with J innermost.  Every array
      ! touched by the inner loop is stored column-major: S(:,J), V(:,J),
      ! IGreen%FSP1(:,J) and IGreen%VSP1(:,J,:).  With J innermost each panel
      ! therefore strided through memory by N, and the panel J itself was
      ! re-extracted from VFace once per row, i.e. N^2 times per frequency.
      ! Swapping the two loops makes both the reads and the writes contiguous
      ! and reduces the face extraction to one per column.  Every element of
      ! S and V is computed independently from the same operands in the same
      ! order, so the result is bit-identical to the row-major version.
      !
      ! The two branches exist for a formal reason: a PARALLEL DO may not be
      ! closely nested inside another worksharing region, and in per-thread
      ! mode this routine is called from inside an OMP DO.  Relying on the IF
      ! clause there is undefined behaviour and libgomp silently serialises.
      IF (ASSEMBLY_PARALLEL) THEN
        !$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(STATIC)
        DO J = 1, Mesh%NPanels
          CALL ASSEMBLE_COLUMN(J)
        END DO
        !$OMP END PARALLEL DO
      ELSE
        DO J = 1, Mesh%NPanels
          CALL ASSEMBLE_COLUMN(J)
        END DO
      END IF
      CALL SYSTEM_CLOCK(ck_t1,ck_rate)
      dt_t=REAL(ck_t1-ck_t0,8)/REAL(ck_rate,8)
      !$OMP ATOMIC UPDATE
      T_BEM_ASM=T_BEM_ASM+dt_t
    END IF
  !=========================
  ! Solve the linear problem
  !=========================
   CALL SYSTEM_CLOCK(ck_t0,ck_rate)
   IF (FLAG_CAL==1 .AND. (SolverOpt%ID .NE. ID_GMRES) ) THEN
      IF (SolverOpt%ID == ID_INVERT) THEN
         ! Regression path only: explicit Gauss-Jordan inverse (~2 n^3), then
         ! MATMUL.  This is what "gauss" used to do; it is kept so that the old
         ! results can still be reproduced for comparison.
         CALL GAUSSZ(V(:,:,1),Mesh%NPanels, Vinv(:,:,1))
         IF (Mesh%ISym == Y_SYMMETRY) THEN
              CALL GAUSSZ(V(:,:,2),Mesh%NPanels, Vinv(:,:,2))
         END IF
         FACTORISED = .FALSE.
      ELSE
         ! Default path (both "gauss" and "lu"): one LU factorisation
         ! (~2/3 n^3, blocked BLAS-3) reused by every right-hand side of this
         ! frequency.  Solving with the factors instead of the inverse is the
         ! same elimination, just without materialising the inverse.
         ! V itself is overwritten by the factors; it is reassembled at the
         ! next frequency anyway, so no separate copy is needed.
         IF (.NOT. ALLOCATED(IPIV1)) ALLOCATE(IPIV1(Mesh%NPanels))
         CALL LU_FACTORIZE(V(:,:,1),Mesh%NPanels, IPIV1)
         IF (Mesh%ISym == Y_SYMMETRY) THEN
              IF (.NOT. ALLOCATED(IPIV2)) ALLOCATE(IPIV2(Mesh%NPanels))
              CALL LU_FACTORIZE(V(:,:,2),Mesh%NPanels, IPIV2)
         END IF
         FACTORISED = .TRUE.
      END IF
   END IF
  CALL SYSTEM_CLOCK(ck_t1,ck_rate)
  dt_t=REAL(ck_t1-ck_t0,8)/REAL(ck_rate,8)
  !$OMP ATOMIC UPDATE
  T_BEM_INV=T_BEM_INV+dt_t
  CALL SYSTEM_CLOCK(ck_t0,ck_rate)

  IF (Mesh%ISym == NO_Y_SYMMETRY) THEN
    ! NOTE: the GMRES branch has never been validated under the current parallel
    ! structure (shared/private matrix modes, 2026-11).  It is kept for
    ! compatibility; until it passes the byte-identical regression again,
    ! "solver = lu" (or gauss) is the only supported option.
    IF (SolverOpt%ID .EQ. ID_GMRES) THEN
        CALL GMRES_SOLVER(V(:,:,1),NVEL(1:Mesh%NPanels), ZIGB(:), Mesh%NPanels,SolverOpt)
    ELSE IF (FACTORISED) THEN
        CALL LU_SOLVE(V(:,:,1),Mesh%NPanels,IPIV1,                    &
                      NVEL(1:Mesh%NPanels), ZIGB(:))
    ELSE
        ZIGB(:) = MATMUL(Vinv(:, :,1), NVEL(1:Mesh%NPanels))
    ENDIF
        ZIGS(:) = CZERO
  ELSE IF (Mesh%ISym == Y_SYMMETRY) THEN
    IF (SolverOpt%ID .EQ. ID_GMRES) THEN
        RHS(:)=(NVEL(1:Mesh%NPanels) + NVEL(Mesh%NPanels+1:2*Mesh%NPanels))/2
        IF (ANY(ABS(RHS)>0.)) THEN
           CALL GMRES_SOLVER(V(:,:,1),RHS(:),ZOL(:, 1),Mesh%NPanels,SolverOpt)
        ELSE
           ZOL(:, 1)=0
        ENDIF
        RHS(:)=(NVEL(1:Mesh%NPanels) - NVEL(Mesh%NPanels+1:2*Mesh%NPanels))/2
        IF (ANY(ABS(RHS)>0.)) THEN
           CALL GMRES_SOLVER(V(:,:,2),RHS(:),ZOL(:, 2),  Mesh%NPanels,SolverOpt)
         ELSE
           ZOL(:, 2)=0
        ENDIF
    ELSE IF (FACTORISED) THEN
        ! Same two systems as before (symmetric and antisymmetric part of the
        ! normal velocity), but solved against the stored LU factors instead
        ! of a stored inverse.
        RHS(:) = (NVEL(1:Mesh%NPanels) + NVEL(Mesh%NPanels+1:2*Mesh%NPanels))/2
        CALL LU_SOLVE(V(:,:,1),Mesh%NPanels,IPIV1, RHS, ZOL(:, 1))
        RHS(:) = (NVEL(1:Mesh%NPanels) - NVEL(Mesh%NPanels+1:2*Mesh%NPanels))/2
        CALL LU_SOLVE(V(:,:,2),Mesh%NPanels,IPIV2, RHS, ZOL(:, 2))
    ELSE
    ZOL(:, 1) = MATMUL(                                              &
      Vinv(:, :,1),                                                  &
      (NVEL(1:Mesh%NPanels) + NVEL(Mesh%NPanels+1:2*Mesh%NPanels))/2 &
      )
    ZOL(:, 2) = MATMUL(                                              &
      Vinv(:, :,2),                                                  &
      (NVEL(1:Mesh%NPanels) - NVEL(Mesh%NPanels+1:2*Mesh%NPanels))/2 &
      )
    ENDIF

    ZIGB(:) = ZOL(:, 1) + ZOL(:, 2)
    ZIGS(:) = ZOL(:, 1) - ZOL(:, 2)
  END IF

  !=============================================================
  ! Computation of potential phi = S*source on the floating body
  !=============================================================
  ! MATMUL with a matrix expression (S1+S2) as argument makes gfortran build a
  ! full n x n temporary and then use the unblocked internal product: that was
  ! four n^2 contractions plus two n^2 copies.  Rewritten with the same algebra,
  !   (S1+S2)ZB/2 + (S1-S2)ZS/2 = ( S1(ZB+ZS) + S2(ZB-ZS) )/2
  !   (S1-S2)ZB/2 + (S1+S2)ZS/2 = ( S1(ZB+ZS) - S2(ZB-ZS) )/2
  ! only two BLAS-2 products and no temporary matrix are needed.

  IF (Mesh%ISym == NO_Y_SYMMETRY) THEN
#ifdef NEMOH_DOUBLE_PRECISION
    CALL ZGEMV('N', Mesh%NPanels, Mesh%NPanels, (1.D0,0.D0), S(:,:,1), &
               Mesh%NPanels, ZIGB, 1, (0.D0,0.D0), Potential, 1)
#else
    CALL CGEMV('N', Mesh%NPanels, Mesh%NPanels, (1.0,0.0), S(:,:,1), &
               Mesh%NPanels, ZIGB, 1, (0.0,0.0), Potential, 1)
#endif

  ELSE IF (Mesh%ISym == Y_SYMMETRY) THEN
     ZSUM(:) = ZIGB(:) + ZIGS(:)
     ZDIF(:) = ZIGB(:) - ZIGS(:)
#ifdef NEMOH_DOUBLE_PRECISION
     CALL ZGEMV('N', Mesh%NPanels, Mesh%NPanels, (1.D0,0.D0), S(:,:,1), &
                Mesh%NPanels, ZSUM, 1, (0.D0,0.D0), PSUM, 1)
     CALL ZGEMV('N', Mesh%NPanels, Mesh%NPanels, (1.D0,0.D0), S(:,:,2), &
                Mesh%NPanels, ZDIF, 1, (0.D0,0.D0), PDIF, 1)
#else
     CALL CGEMV('N', Mesh%NPanels, Mesh%NPanels, (1.0,0.0), S(:,:,1), &
                Mesh%NPanels, ZSUM, 1, (0.0,0.0), PSUM, 1)
     CALL CGEMV('N', Mesh%NPanels, Mesh%NPanels, (1.0,0.0), S(:,:,2), &
                Mesh%NPanels, ZDIF, 1, (0.0,0.0), PDIF, 1)
#endif
     Potential(1:Mesh%NPanels) =              (PSUM + PDIF)/2
     Potential(Mesh%NPanels+1:2*Mesh%NPanels) = (PSUM - PDIF)/2
  END IF

  CALL SYSTEM_CLOCK(ck_t1,ck_rate)
  dt_t=REAL(ck_t1-ck_t0,8)/REAL(ck_rate,8)
  !$OMP ATOMIC UPDATE
  T_BEM_SOLVE=T_BEM_SOLVE+dt_t

  RETURN

CONTAINS

  !----------------------------------------------------------------------------------
  ! Fill column J of the influence matrices S and V for the current frequency.
  ! Called from the column-parallel assembly loop; every temporary is local to the
  ! call, so no PRIVATE clause is needed.
  !
  ! J is the outer index on purpose: S(:,J), V(:,J), IGreen%FSP1(:,J) and
  ! IGreen%VSP1(:,J,:) are then walked contiguously, and the source panel is
  ! extracted from VFace once per column instead of once per (I,J) pair.
  ! Two conditions were also evaluated inside the inner loop on every panel:
  ! the deep-water test recomputed omega^2*d/g twice per element.
  !----------------------------------------------------------------------------------
  SUBROUTINE ASSEMBLE_COLUMN (Jcol)
    INTEGER, INTENT(IN) :: Jcol
    INTEGER :: I
    REAL :: FSP, FSM
    REAL, DIMENSION(3) :: VSXP, VSXM
    ! Must be COMPLEX: VSX is real, VSP is complex, so the sum is complex and
    ! the normal gradient has both parts.  A real temporary silently dropped
    ! the imaginary part.
    COMPLEX, DIMENSION(3) :: N2I1
    COMPLEX :: SP, SM
    COMPLEX, DIMENSION(3) :: VSP, VSM
    LOGICAL :: DEEP
    REAL    :: KH

    ! Frequency-only quantities, hoisted out of the n-panel loop.
    KH   = omega**2*Env%depth/Env%g
    DEEP = (Env%depth == INFINITE_DEPTH) .OR. (KH >= 20.)

      DO I = 1, Mesh%NPanels

        ! First part of the Green function
        ! These output are independent of omega and computed only once in INITIALIZE_GREEN().
          FSP=IGreen%FSP1(I,Jcol)
          FSM=IGreen%FSM1(I,Jcol)
          VSXP=IGreen%VSP1(I,Jcol,:)
          VSXM=IGreen%VSM1(I,Jcol,:)

        ! Second part of the Green function
        IF (DEEP) THEN
          IF (KH >= 20.) THEN
          ! First part of the Green function
          FSP=IGreen%FSP1_INF(I,Jcol)
          FSM=IGreen%FSM1_INF(I,Jcol)
          VSXP=IGreen%VSP1_INF(I,Jcol,:)
          VSXM=IGreen%VSM1_INF(I,Jcol,:)
          ENDIF
          CALL VNSINFD                                      &
          (I, wavenumber, Mesh%XM(:, I), Jcol, VFace, Mesh,  &
            IGreen, SP, SM, VSP, VSM                        &
            )
        ELSE
          CALL VNSFD                                        &
          (I, wavenumber, Mesh%XM(:, I), Jcol, VFace,  Mesh, &
              IGreen,Env%depth, SP, SM, VSP, VSM            &
            )
        END IF

        ! Store into influence matrix
        S(I, Jcol, 1) = FSP + SP                              ! Green function
        N2I1(1) = VSXP(1) + VSP(1)                            ! normal gradient, kept in
        N2I1(2) = VSXP(2) + VSP(2)                            ! scalars to avoid the
        N2I1(3) = VSXP(3) + VSP(3)                            ! temporaries of DOT_PRODUCT
        V(I, Jcol, 1) = Mesh%N(1,I)*N2I1(1)                   &
                      + Mesh%N(2,I)*N2I1(2)                   &
                      + Mesh%N(3,I)*N2I1(3)

        IF (Mesh%ISym == Y_SYMMETRY) THEN
          S(I, Jcol, 2) = FSM + SM
          N2I1(1) = VSXM(1) + VSM(1)
          N2I1(2) = VSXM(2) + VSM(2)
          N2I1(3) = VSXM(3) + VSM(3)
          V(I, Jcol, 2) = Mesh%N(1,I)*N2I1(1)                 &
                        + Mesh%N(2,I)*N2I1(2)                 &
                        + Mesh%N(3,I)*N2I1(3)
        ENDIF

        ! Near-field kernel cache (no-op unless the pressure integration is on):
        ! the three components of the gradient kernel that V projects onto n, and
        ! the mirrored ones.  Two extra stores per element instead of a second
        ! N^2 sweep of VNSFD in COMPUTE_PANEL_VELOCITY_GROUP.
        IF (NF_GEMM) THEN
          NKX(I,Jcol) = VSXP(1) + VSP(1)
          NKY(I,Jcol) = VSXP(2) + VSP(2)
          NKZ(I,Jcol) = VSXP(3) + VSP(3)
          IF (Mesh%ISym == Y_SYMMETRY) THEN
            NKMX(I,Jcol) = VSXM(1) + VSM(1)
            NKMY(I,Jcol) = VSXM(2) + VSM(2)
            NKMZ(I,Jcol) = VSXM(3) + VSM(3)
          END IF
        END IF

      END DO

  END SUBROUTINE ASSEMBLE_COLUMN

  END SUBROUTINE SOLVE_POTENTIAL_DIRECT

  SUBROUTINE RESET_BEM_TIMERS()
    T_BEM_ASM=0.D0; T_BEM_INV=0.D0; T_BEM_SOLVE=0.D0; T_BEM_LISC=0.D0
  END SUBROUTINE RESET_BEM_TIMERS

END MODULE
