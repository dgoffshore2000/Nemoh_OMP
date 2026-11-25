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
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: panel velocity and near-field kernel cache.
!     - COMPUTE_PANEL_VELOCITY_GROUP evaluates one frequency group and
!       keeps the kernel that the near-field pressure integration
!       needs.
!--------------------------------------------------------------------------------------

MODULE M_PANEL_VELOCITY
  ! First-order potential and velocity on the body panels.
  !
  ! These are the missing ingredients for the near-field (pressure integration)
  ! mean drift force.  The quadratic Bernoulli term -rho/2*|grad(phi)|^2 needs the
  ! full velocity vector, not only its normal component: the normal part is the
  ! boundary condition of the solved problem, the tangential part is not known
  ! a priori.
  !
  ! They are obtained here the same way the potential is obtained in
  ! SOLVE_BEM_DIRECT:
  !
  !     grad(phi)(x_i) = sum_j  [ integral over S_j of grad_x G(x_i,x) dS ] sigma_j
  !
  ! with the influence coefficients evaluated by the same VNSFD / VNSINFD pair used
  ! by the BEM assembly, so the normal component of the result reproduces the
  ! imposed boundary condition to solver accuracy.  This is checked at run time
  ! (PHI_ERR below): the potential is recomputed from the very same coefficients
  ! and compared with the one the solver already has.
  !
  ! Accuracy notes (the near-field force is a non-negative quadratic form, so its
  ! errors do NOT cancel the way first-order force errors do):
  !   * the gradient is integrated over each panel by VNSFD, i.e. it is a panel
  !     average of a smooth kernel, not a finite difference of panel potentials --
  !     this keeps the scheme first order in the panel size instead of degrading
  !     near corners;
  !   * self-panel terms (I = J) use the analytic treatment inside VNSFD, so no
  !     singular quadrature is introduced here;
  !   * lid panels (X3 >= 0) are skipped exactly as in COMPUTE_MOMENTUM.
  !
  ! Work layout (one column per problem, the caller owns the array):
  !   Work(1        : Nrow,     icol) = phi
  !   Work(Nrow+1   : 4*Nrow,   icol) = vx, vy, vz  (3 components per panel)
  ! with Nrow = NPanels*(Isym+1).
  !--------------------------------------------------------------------------------------

  USE Constants
  USE MMesh,                ONLY: TMesh
  USE MEnvironment,         ONLY: TEnvironment
  USE MFace,                ONLY: TVFace
  USE M_INITIALIZE_GREEN,   ONLY: TGreen
  USE GREEN_2,              ONLY: VNSFD, VNSINFD
  USE OMP_LIB,              ONLY: OMP_IN_PARALLEL

  IMPLICIT NONE

  PUBLIC  :: COMPUTE_PANEL_VELOCITY, COMPUTE_PANEL_VELOCITY_GROUP
  PUBLIC  :: PANEL_VELOCITY_NROW
  PUBLIC  :: NF_CACHE_ALLOC, NF_CACHE_FREE, NF_GEMM, NKX, NKY, NKZ, NKMX, NKMY, NKMZ
  PRIVATE

  !--------------------------------------------------------------------------------------
  ! Near-field kernel cache (SHARED matrix mode only).
  !
  ! The gradient kernel  K_c(I,J) = [integral over panel J of dG/dx_c (x_I, .)]  is the
  ! expensive part of the near-field pass, and it is EXACTLY the quantity the BEM
  ! assembly already evaluates for every (I,J) when it builds V = n(I).K.  The assembly
  ! threw it away (it only keeps the normal projection), so the near-field pass had to
  ! redo the whole N^2 sweep of VNSFD/VNSINFD -- a second Green-function pass per
  ! frequency, i.e. ~40 % of the BEM loop.
  !
  ! Here the three components of the physical kernel and (for a Y-symmetric mesh) the
  ! three components of the mirrored kernel are kept while the assembly runs.  The
  ! near-field accumulation then becomes five BLAS-3 products (zgemm) over the source
  ! strengths, independent of the panel count in the same way a matrix-vector product
  ! is: no Green function is evaluated a second time.
  !
  ! Cost: 6*Npanels^2 complex values (216 MB on 2120 panels, symmetric mesh).  The
  ! cache is only allocated in SHARED mode; in PRIVATE mode every thread would need
  ! its own copy, so the historical per-pair pass is kept there.
  !--------------------------------------------------------------------------------------
  COMPLEX, ALLOCATABLE, SAVE :: NKX(:,:), NKY(:,:), NKZ(:,:)       ! physical kernel
  COMPLEX, ALLOCATABLE, SAVE :: NKMX(:,:), NKMY(:,:), NKMZ(:,:)    ! mirrored kernel
  LOGICAL, SAVE              :: NF_GEMM = .FALSE.                  ! cache valid + wanted

CONTAINS

  !--------------------------------------------------------------------------------------
  ! Allocate (and clear) the kernel cache.  NF_GEMM is left .FALSE. when the allocation
  ! fails, so a memory-constrained run silently keeps the historical path.
  !--------------------------------------------------------------------------------------
  SUBROUTINE NF_CACHE_ALLOC (Npanels, Isym)
    INTEGER, INTENT(IN) :: Npanels, Isym
    INTEGER :: ierr

    CALL NF_CACHE_FREE()
    ALLOCATE(NKX(Npanels,Npanels), NKY(Npanels,Npanels), NKZ(Npanels,Npanels), STAT=ierr)
    IF (ierr /= 0) RETURN
    NKX = CZERO ; NKY = CZERO ; NKZ = CZERO
    IF (Isym == Y_SYMMETRY) THEN
      ALLOCATE(NKMX(Npanels,Npanels), NKMY(Npanels,Npanels), NKMZ(Npanels,Npanels), STAT=ierr)
      IF (ierr /= 0) THEN
        CALL NF_CACHE_FREE()
        RETURN
      END IF
      NKMX = CZERO ; NKMY = CZERO ; NKMZ = CZERO
    END IF
    NF_GEMM = .TRUE.
  END SUBROUTINE NF_CACHE_ALLOC

  SUBROUTINE NF_CACHE_FREE ()
    IF (ALLOCATED(NKX))  DEALLOCATE(NKX, NKY, NKZ)
    IF (ALLOCATED(NKMX)) DEALLOCATE(NKMX, NKMY, NKMZ)
    NF_GEMM = .FALSE.
  END SUBROUTINE NF_CACHE_FREE

  INTEGER FUNCTION PANEL_VELOCITY_NROW(Mesh) RESULT(Nrow)
    USE Constants, ONLY: Y_SYMMETRY
    TYPE(TMesh), INTENT(IN) :: Mesh
    Nrow = Mesh%NPanels*(Mesh%Isym+1)
  END FUNCTION PANEL_VELOCITY_NROW

  SUBROUTINE COMPUTE_PANEL_VELOCITY                                     &
      (Mesh, VFace, IGreen, omega, wavenumber, Env, ZB, ZS, PotRef,     &
       Work, icol, PhiErr)

    TYPE(TMesh),                        INTENT(IN)    :: Mesh
    TYPE(TVFACE),                       INTENT(IN)    :: VFace
    TYPE(TGreen),                       INTENT(IN)    :: IGreen
    REAL,                               INTENT(IN)    :: omega
    REAL,                               INTENT(IN)    :: wavenumber
    TYPE(TEnvironment),                 INTENT(IN)    :: Env
    COMPLEX, DIMENSION(Mesh%NPanels),   INTENT(IN)    :: ZB, ZS
    COMPLEX, DIMENSION(Mesh%NPanels*(Mesh%Isym+1)), INTENT(IN) :: PotRef
    COMPLEX, DIMENSION(:,:),            INTENT(INOUT) :: Work
    INTEGER,                            INTENT(IN)    :: icol
    REAL,                               INTENT(OUT)   :: PhiErr

    ! Local variables
    INTEGER                :: I, J, Nrow, KV
    REAL                   :: FSP, FSM, KH
    REAL,    DIMENSION(3)  :: VSXP, VSXM
    COMPLEX                :: SP, SM
    COMPLEX, DIMENSION(3)  :: VSP, VSM
    COMPLEX, DIMENSION(Mesh%NPanels)               :: ZSUM, ZDIF
    COMPLEX, DIMENSION(3)  :: GRAD, VIMG
    LOGICAL                :: DEEP
    REAL                   :: ERR, REF

    Nrow = Mesh%NPanels*(Mesh%Isym+1)

    Work(:,icol) = CZERO
    PhiErr = 0.

    KH   = omega**2*Env%depth/Env%g
    DEEP = (Env%depth == INFINITE_DEPTH) .OR. (KH >= 20.)

    ! Symmetric / antisymmetric source combinations, same algebra as SOLVE_BEM_DIRECT:
    !   potential_1 = [ S1 (ZB+ZS) + S2 (ZB-ZS) ] / 2      (panel and its image)
    ZSUM(:) = ZB(:) + ZS(:)
    ZDIF(:) = ZB(:) - ZS(:)

    DO I = 1, Mesh%NPanels

      ! Lid panels carry no physical pressure and would pollute the integral.
      IF (Mesh%XM(3,I) >= 0.) CYCLE

      KV = Nrow + 3*(I-1) + 1  ! first velocity component of panel I

      DO J = 1, Mesh%NPanels

        ! Frequency-independent part of the Green function (cached at init).
        FSP  = IGreen%FSP1(I,J)
        FSM  = IGreen%FSM1(I,J)
        VSXP = IGreen%VSP1(I,J,:)
        VSXM = IGreen%VSM1(I,J,:)

        ! Frequency-dependent part.
        IF (DEEP) THEN
          IF (KH >= 20.) THEN
            FSP  = IGreen%FSP1_INF(I,J)
            FSM  = IGreen%FSM1_INF(I,J)
            VSXP = IGreen%VSP1_INF(I,J,:)
            VSXM = IGreen%VSM1_INF(I,J,:)
          END IF
          CALL VNSINFD(I, wavenumber, Mesh%XM(:,I), J, VFace, Mesh,      &
                       IGreen, SP, SM, VSP, VSM)
        ELSE
          CALL VNSFD  (I, wavenumber, Mesh%XM(:,I), J, VFace, Mesh,      &
                       IGreen, Env%depth, SP, SM, VSP, VSM)
        END IF

        IF (Mesh%ISym == NO_Y_SYMMETRY) THEN

          Work(KV:KV+2, icol) = Work(KV:KV+2, icol) + (VSXP + VSP)*ZB(J)
          Work(I,       icol) = Work(I,       icol) + (FSP  + SP )*ZB(J)

        ELSE

          ! Vel(1:N)   = [ S1 (ZB+ZS) + S2 (ZB-ZS) ] / 2
          ! Vel(N+1:2N)= [ S1 (ZB+ZS) - S2 (ZB-ZS) ] / 2
          ! phi (scalar): panel = (PSUM+PDIF)/2, mirror = (PSUM-PDIF)/2 -- the
          ! mirror combination below is the vector analogue, but the velocity
          ! lives at the REFLECTED evaluation point x' = (x,-y,z).  VNSFD /
          ! VNSINFD already return the image gradient with its y-component
          ! negated (reflection of the output vector), which is correct for
          ! the ORIGINAL panel only.  For the mirror panel the whole gradient
          ! must be mapped through M = diag(1,-1,1):
          !   vel(panel)  =  VS1*ZSUM/2 + VS2*ZDIF/2
          !   vel(mirror) = (VS1*ZSUM/2 - VS2*ZDIF/2) with y-component negated
          GRAD = (VSXP + VSP)*ZSUM(J)*0.5          ! direct part at panel I
          VIMG = (VSXM + VSM)*ZDIF(J)*0.5          ! image  part at panel I
          Work(KV:KV+2, icol)              = Work(KV:KV+2, icol) + GRAD + VIMG
          Work(KV+3*Mesh%NPanels,   icol)  = Work(KV+3*Mesh%NPanels,   icol)  &
                                           + GRAD(1) - VIMG(1)
          Work(KV+3*Mesh%NPanels+1, icol)  = Work(KV+3*Mesh%NPanels+1, icol)  &
                                           - GRAD(2) + VIMG(2)
          Work(KV+3*Mesh%NPanels+2, icol)  = Work(KV+3*Mesh%NPanels+2, icol)  &
                                           + GRAD(3) - VIMG(3)

          Work(I, icol)                = Work(I, icol)                &
                                       + (FSP+SP+FSM+SM)*0.5*ZB(J)    &
                                       + (FSP+SP-FSM-SM)*0.5*ZS(J)
          Work(I+Mesh%NPanels, icol)   = Work(I+Mesh%NPanels, icol)   &
                                       + (FSP+SP-FSM-SM)*0.5*ZB(J)    &
                                       + (FSP+SP+FSM+SM)*0.5*ZS(J)

        END IF

      END DO

    END DO

    ! ---- consistency check: the same coefficients must reproduce the solver potential
    ERR = 0.
    REF = 0.
    DO I = 1, Nrow
      IF (Mesh%XM(3,MOD(I-1,Mesh%NPanels)+1) >= 0.) CYCLE
      ERR = MAX(ERR, ABS(Work(I,icol)-PotRef(I)))
      REF = MAX(REF, ABS(PotRef(I)))
    END DO
    IF (REF > 0.) PhiErr = ERR/REF

  END SUBROUTINE COMPUTE_PANEL_VELOCITY

  !--------------------------------------------------------------------------------------
  ! Group version: all the problems of one wave frequency at once.
  !
  ! The (I,J) influence coefficients below depend on the wavenumber and on the
  ! geometry only, never on the problem being solved: the problem only enters
  ! through the source strengths ZB/ZS.  Solving one problem at a time therefore
  ! rebuilt the same N^2 Green-function coefficients once per problem, so a
  ! frequency with 9 diffraction + 6 radiation problems paid for them 15 times,
  ! single-threaded.  On the FPU mesh (2120 panels) that is 22.8 s per problem,
  ! i.e. 5.7 min for one frequency and several hours for the run.
  !
  ! Here the coefficients of an (I,J) pair are evaluated once and the accumulation
  ! is repeated over the group's columns.  The I loop is also distributed over the
  ! OpenMP threads -- the routine is called from the serial frequency loop in
  ! SHARED matrix mode, so those threads are idle at that point.
  !
  ! The summation order over J is unchanged for every problem, so the result is
  ! bit-identical to the per-problem version.
  !--------------------------------------------------------------------------------------
  SUBROUTINE COMPUTE_PANEL_VELOCITY_GROUP                                 &
      (Ngrp, icol0, Mesh, VFace, IGreen, omega, wavenumber, Env,           &
       ZBall, ZSall, PotAll, VelAll, PhiErr, SPOT)

    INTEGER,                            INTENT(IN)    :: Ngrp
    INTEGER,                            INTENT(IN)    :: icol0
    TYPE(TMesh),                        INTENT(IN)    :: Mesh
    TYPE(TVFACE),                       INTENT(IN)    :: VFace
    TYPE(TGreen),                       INTENT(IN)    :: IGreen
    REAL,                               INTENT(IN)    :: omega
    REAL,                               INTENT(IN)    :: wavenumber
    TYPE(TEnvironment),                 INTENT(IN)    :: Env
    COMPLEX, DIMENSION(Mesh%NPanels,Ngrp),              INTENT(IN)    :: ZBall, ZSall
    COMPLEX, DIMENSION(Mesh%NPanels*(Mesh%Isym+1),Ngrp),INTENT(IN)    :: PotAll
    COMPLEX, DIMENSION(:,:),            INTENT(INOUT) :: VelAll
    REAL,    DIMENSION(Ngrp),           INTENT(OUT)   :: PhiErr
    ! Influence matrix S of the current frequency (the potential kernel).  Present
    ! only when the kernel cache is active; it is used by the BLAS-3 path to build
    ! the potential without touching the Green function again.
    COMPLEX, DIMENSION(Mesh%NPanels,Mesh%NPanels,2**Mesh%Isym), &
                               OPTIONAL, INTENT(IN)   :: SPOT

    INTEGER               :: I, J, G, KV, Nrow
    REAL                  :: FSP, FSM, KH
    REAL,    DIMENSION(3) :: VSXP, VSXM
    COMPLEX               :: SP, SM, ZSUM, ZDIF
    COMPLEX, DIMENSION(3) :: VSP, VSM, GRAD, VIMG, VS1, VS2
    COMPLEX, DIMENSION(Ngrp)   :: ACP, ACM
    COMPLEX, DIMENSION(3,Ngrp) :: ACV, ACVM
    LOGICAL               :: DEEP, inpar
    REAL                  :: ERR, REF

    Nrow = Mesh%NPanels*(Mesh%Isym+1)

    KH   = omega**2*Env%depth/Env%g
    DEEP = (Env%depth == INFINITE_DEPTH) .OR. (KH >= 20.)

    DO G = 1, Ngrp
      VelAll(:, icol0+G-1) = CZERO
    END DO

    ! ---- BLAS-3 path: the gradient kernel is already in the cache ---------------
    ! The assembly evaluated it for every (I,J) of this frequency, so the whole
    ! N^2 sweep below is replaced by a handful of matrix products.
    IF (NF_GEMM .AND. PRESENT(SPOT)) THEN
      CALL NF_GEMM_GROUP(Mesh, Ngrp, icol0, SPOT, ZBall, ZSall, VelAll)
      CALL NF_PHI_CHECK(Mesh, Ngrp, icol0, PotAll, VelAll, PhiErr)
      RETURN
    END IF

    ! Nested here means "called from the PRIVATE matrix mode", where the frequency
    ! loop already runs inside a parallel region.  Forking again is not allowed
    ! there, so the loop falls back to one thread (the Ngrp reuse still applies).
    inpar = .FALSE.
    !$ inpar = OMP_IN_PARALLEL()

    !$OMP PARALLEL DEFAULT(SHARED)                                          &
    !$OMP& PRIVATE(I, J, G, KV, FSP, FSM, VSXP, VSXM, SP, SM, ZSUM, ZDIF,    &
    !$OMP&         VSP, VSM, GRAD, VIMG, VS1, VS2, ACP, ACM, ACV, ACVM)      &
    !$OMP& IF (.NOT. inpar)
    !$OMP DO SCHEDULE(DYNAMIC,4)
    DO I = 1, Mesh%NPanels

      ! Lid panels carry no physical pressure and would pollute the integral.
      IF (Mesh%XM(3,I) >= 0.) CYCLE

      KV = Nrow + 3*(I-1) + 1  ! first velocity component of panel I

      ACP(:)    = CZERO
      ACM(:)    = CZERO
      ACV(:,:)  = CZERO
      ACVM(:,:) = CZERO

      DO J = 1, Mesh%NPanels

        ! Frequency-independent part of the Green function (cached at init).
        FSP  = IGreen%FSP1(I,J)
        FSM  = IGreen%FSM1(I,J)
        VSXP = IGreen%VSP1(I,J,:)
        VSXM = IGreen%VSM1(I,J,:)

        ! Frequency-dependent part -- the expensive part, evaluated ONCE here and
        ! reused by every problem of the group.
        IF (DEEP) THEN
          IF (KH >= 20.) THEN
            FSP  = IGreen%FSP1_INF(I,J)
            FSM  = IGreen%FSM1_INF(I,J)
            VSXP = IGreen%VSP1_INF(I,J,:)
            VSXM = IGreen%VSM1_INF(I,J,:)
          END IF
          CALL VNSINFD(I, wavenumber, Mesh%XM(:,I), J, VFace, Mesh,      &
                       IGreen, SP, SM, VSP, VSM)
        ELSE
          CALL VNSFD  (I, wavenumber, Mesh%XM(:,I), J, VFace, Mesh,      &
                       IGreen, Env%depth, SP, SM, VSP, VSM)
        END IF

        IF (Mesh%ISym == NO_Y_SYMMETRY) THEN

          DO G = 1, Ngrp
            ACV(:,G) = ACV(:,G) + (VSXP + VSP)*ZBall(J,G)
            ACP(G)   = ACP(G)   + (FSP  + SP )*ZBall(J,G)
          END DO

        ELSE

          VS1 = (VSXP + VSP)*0.5
          VS2 = (VSXM + VSM)*0.5
          DO G = 1, Ngrp
            ZSUM = ZBall(J,G) + ZSall(J,G)
            ZDIF = ZBall(J,G) - ZSall(J,G)
            GRAD = VS1*ZSUM
            VIMG = VS2*ZDIF
            ACV(:,G) = ACV(:,G) + GRAD + VIMG
            ACVM(1,G) = ACVM(1,G) + GRAD(1) - VIMG(1)
            ACVM(2,G) = ACVM(2,G) - GRAD(2) + VIMG(2)
            ACVM(3,G) = ACVM(3,G) + GRAD(3) - VIMG(3)
            ACP(G) = ACP(G) + (FSP+SP+FSM+SM)*0.5*ZBall(J,G)              &
                            + (FSP+SP-FSM-SM)*0.5*ZSall(J,G)
            ACM(G) = ACM(G) + (FSP+SP-FSM-SM)*0.5*ZBall(J,G)              &
                            + (FSP+SP+FSM+SM)*0.5*ZSall(J,G)
          END DO

        END IF

      END DO

      IF (Mesh%ISym == NO_Y_SYMMETRY) THEN
        DO G = 1, Ngrp
          VelAll(I, icol0+G-1)       = ACP(G)
          VelAll(KV:KV+2, icol0+G-1) = ACV(:,G)
        END DO
      ELSE
        DO G = 1, Ngrp
          VelAll(I, icol0+G-1)             = ACP(G)
          VelAll(I+Mesh%NPanels, icol0+G-1) = ACM(G)
          VelAll(KV:KV+2, icol0+G-1)       = ACV(:,G)
          VelAll(KV+3*Mesh%NPanels:KV+3*Mesh%NPanels+2, icol0+G-1) = ACVM(:,G)
        END DO
      END IF

    END DO
    !$OMP END DO
    !$OMP END PARALLEL

    ! ---- consistency check: the same coefficients must reproduce the solver potential
    CALL NF_PHI_CHECK(Mesh, Ngrp, icol0, PotAll, VelAll, PhiErr)

  END SUBROUTINE COMPUTE_PANEL_VELOCITY_GROUP

  !--------------------------------------------------------------------------------------
  ! |phi(VNSFD) - phi(BEM)| / |phi(BEM)| on the wetted panels, for every problem of the
  ! group.  In the per-pair path it validates the Green coefficients against the solver;
  ! in the BLAS-3 path it validates the cached potential kernel S against the solver.
  !--------------------------------------------------------------------------------------
  SUBROUTINE NF_PHI_CHECK (Mesh, Ngrp, icol0, PotAll, VelAll, PhiErr)
    TYPE(TMesh),  INTENT(IN)  :: Mesh
    INTEGER,      INTENT(IN)  :: Ngrp, icol0
    COMPLEX,      INTENT(IN)  :: PotAll(:,:), VelAll(:,:)
    REAL,         INTENT(OUT) :: PhiErr(:)
    INTEGER :: I, G, Nrow
    REAL :: ERR, REF

    Nrow = Mesh%NPanels*(Mesh%Isym+1)
    DO G = 1, Ngrp
      ERR = 0.
      REF = 0.
      DO I = 1, Nrow
        IF (Mesh%XM(3,MOD(I-1,Mesh%NPanels)+1) >= 0.) CYCLE
        ERR = MAX(ERR, ABS(VelAll(I,icol0+G-1)-PotAll(I,G)))
        REF = MAX(REF, ABS(PotAll(I,G)))
      END DO
      PhiErr(G) = 0.
      IF (REF > 0.) PhiErr(G) = ERR/REF
    END DO
  END SUBROUTINE NF_PHI_CHECK

  !--------------------------------------------------------------------------------------
  ! Near-field accumulation with the cached kernel, as BLAS-3 products.
  !
  ! With  A_c = K_c . ZSUM   and  B_c = KM_c . ZDIF   (c = x,y,z),  the per-pair path
  ! accumulates
  !     v_c   = 0.5 (A_c + B_c)
  !     v'_1  = 0.5 (A_1 - B_1),   v'_2 = -0.5 (A_2 - B_2),   v'_3 = 0.5 (A_3 - B_3)
  ! for the image panels, and
  !     phi   = 0.5 (S1 . ZSUM + S2 . ZDIF)
  !     phi'  = 0.5 (S1 . ZDIF + S2 . ZSUM)
  ! ZSUM/ZDIF are the symmetric/antisymmetric source combinations.  Every product is a
  ! (N x N) . (N x Ngrp) matrix product, so one call covers all the wave directions and
  ! radiation DOFs of the frequency at once.
  !--------------------------------------------------------------------------------------
  SUBROUTINE NF_GEMM_GROUP (Mesh, Ngrp, icol0, SPOT, ZBall, ZSall, VelAll)
    TYPE(TMesh), INTENT(IN)    :: Mesh
    INTEGER,     INTENT(IN)    :: Ngrp, icol0
    COMPLEX,     INTENT(IN)    :: SPOT(:,:,:)
    COMPLEX,     INTENT(IN)    :: ZBall(:,:), ZSall(:,:)
    COMPLEX,     INTENT(INOUT) :: VelAll(:,:)

    INTEGER :: N, Nrow, I, G, KV
    COMPLEX, ALLOCATABLE :: ZS(:,:), ZD(:,:), A1(:,:), A2(:,:), A3(:,:)
    COMPLEX, ALLOCATABLE :: B1(:,:), B2(:,:), B3(:,:), P1(:,:), P2(:,:), RHS(:,:)
    COMPLEX :: HALF, ONE, ZERO

    HALF = CMPLX(0.5,0.0)
    ONE  = CMPLX(1.0,0.0)
    ZERO = CMPLX(0.0,0.0)
    N    = Mesh%NPanels
    Nrow = N*(Mesh%Isym+1)

    ALLOCATE(ZS(N,Ngrp), ZD(N,Ngrp))
    DO G = 1, Ngrp
      ZS(:,G) = ZBall(:,G) + ZSall(:,G)
      ZD(:,G) = ZBall(:,G) - ZSall(:,G)
    END DO

    ALLOCATE(A1(N,Ngrp), A2(N,Ngrp), A3(N,Ngrp), P1(N,Ngrp), P2(N,Ngrp))

    IF (Mesh%ISym == NO_Y_SYMMETRY) THEN
      ! no image body: v = K . ZB, phi = S . ZB
      CALL NF_MM(N, Ngrp, N, N, NKX, N, ZBall, N, A1)
      CALL NF_MM(N, Ngrp, N, N, NKY, N, ZBall, N, A2)
      CALL NF_MM(N, Ngrp, N, N, NKZ, N, ZBall, N, A3)
      CALL NF_MM(N, Ngrp, N, N, SPOT(:,:,1), N, ZBall, N, P1)
      DO G = 1, Ngrp
        DO I = 1, N
          IF (Mesh%XM(3,I) >= 0.) CYCLE
          KV = Nrow + 3*(I-1)
          VelAll(I, icol0+G-1)     = P1(I,G)
          VelAll(KV+1, icol0+G-1)  = A1(I,G)
          VelAll(KV+2, icol0+G-1)  = A2(I,G)
          VelAll(KV+3, icol0+G-1)  = A3(I,G)
        END DO
      END DO
      DEALLOCATE(ZS, ZD, A1, A2, A3, P1, P2)
      RETURN
    END IF

    ALLOCATE(B1(N,Ngrp), B2(N,Ngrp), B3(N,Ngrp), RHS(N,Ngrp))

    ! physical kernel against ZSUM (columns 1..N of the cache) and mirrored kernel
    ! against ZDIF (columns N+1..2N) -- same column-major block, leading dimension N.
    CALL NF_MM(N, Ngrp, N, N, NKX,  N, ZS, N, A1)
    CALL NF_MM(N, Ngrp, N, N, NKY,  N, ZS, N, A2)
    CALL NF_MM(N, Ngrp, N, N, NKZ,  N, ZS, N, A3)
    CALL NF_MM(N, Ngrp, N, N, NKMX, N, ZD, N, B1)
    CALL NF_MM(N, Ngrp, N, N, NKMY, N, ZD, N, B2)
    CALL NF_MM(N, Ngrp, N, N, NKMZ, N, ZD, N, B3)

    ! potentials: phi = 0.5 (S1.ZSUM + S2.ZDIF), phi' = 0.5 (S1.ZSUM - S2.ZDIF)
    RHS = ZS
    CALL NF_MM(N, Ngrp, N, N, SPOT(:,:,1), N, RHS, N, P1)
    RHS = ZD
    CALL NF_MM(N, Ngrp, N, N, SPOT(:,:,2), N, RHS, N, P2)

    DO G = 1, Ngrp
      DO I = 1, N
        IF (Mesh%XM(3,I) >= 0.) CYCLE
        KV = Nrow + 3*(I-1)
        VelAll(I,       icol0+G-1) = HALF*(P1(I,G) + P2(I,G))
        VelAll(I+N,     icol0+G-1) = HALF*(P1(I,G) - P2(I,G))
        VelAll(KV+1,    icol0+G-1) = HALF*(A1(I,G) + B1(I,G))
        VelAll(KV+2,    icol0+G-1) = HALF*(A2(I,G) + B2(I,G))
        VelAll(KV+3,    icol0+G-1) = HALF*(A3(I,G) + B3(I,G))
        KV = KV + 3*N
        VelAll(KV+1,    icol0+G-1) = HALF*(A1(I,G) - B1(I,G))
        VelAll(KV+2,    icol0+G-1) = -HALF*(A2(I,G) - B2(I,G))
        VelAll(KV+3,    icol0+G-1) = HALF*(A3(I,G) - B3(I,G))
      END DO
    END DO

    DEALLOCATE(ZS, ZD, A1, A2, A3, B1, B2, B3, P1, P2, RHS)
  END SUBROUTINE NF_GEMM_GROUP

  !--------------------------------------------------------------------------------------
  ! C = A . B with A (n x k, leading dimension lda) and B (k x m, ldb), both complex(4)
  ! or complex(8) depending on the build.  The dummies are assumed-SIZE on purpose: the
  ! BLAS is called without an explicit interface, so the arrays must be passed by
  ! address, never as an assumed-shape descriptor.
  !--------------------------------------------------------------------------------------
  SUBROUTINE NF_MM (n, m, k, lda, A, ldb, B, ldc, C)
    INTEGER, INTENT(IN)    :: n, m, k, lda, ldb, ldc
    COMPLEX, INTENT(IN)    :: A(lda,*), B(ldb,*)
    COMPLEX, INTENT(OUT)   :: C(ldc,*)
#ifdef NEMOH_DOUBLE_PRECISION
    CALL ZGEMM('N','N', n, m, k, (1.D0,0.D0), A, lda, B, ldb, (0.D0,0.D0), C, ldc)
#else
    CALL CGEMM('N','N', n, m, k, (1.0,0.0), A, lda, B, ldb, (0.0,0.0), C, ldc)
#endif
  END SUBROUTINE NF_MM

END MODULE M_PANEL_VELOCITY
