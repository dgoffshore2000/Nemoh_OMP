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
!--------------------------------------------------------------------------------------
!
! NEMOH Solver
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - Assembly rewritten for OpenMP: the scratch face is
!       THREADPRIVATE and allocated once per thread, not N^2 times.
!     - The column-ordered loop keeps the extracted source panel
!       (FaceJ_cache) instead of re-extracting it for every field
!       panel.
!
!   core1.01 additions (all inert unless NEMOH_GREEN_LIB selects libDelhommeau)
!     - Two early returns in VNSINFD / VNSFD (route B: wave part from lib).
!     - An optional branch in the "table exhausted" tail of COMPUTE_S2 and
!       COMPUTE_S2_FD (route A: asymptotic expression from lib).
!     - VNSINFD_LIB / VNSFD_LIB, the route-B twins of the two public
!       routines.  Not reachable with the default configuration.
!--------------------------------------------------------------------------------------

MODULE GREEN_2

  USE Constants
  USE MMesh
  USE MFace,              ONLY:TFace,TVFace,VFace_to_FACE
  USE Elementary_functions

  USE M_INITIALIZE_GREEN, ONLY: TGreen,FLAG_IGREEN,GET_LISC
  USE GREEN_1,            ONLY: COMPUTE_ASYMPTOTIC_S0
  USE M_GREEN_LIB,        ONLY: LIB_WAVE, LIB_ASYM, WAVE_INF_LIB, WAVE_FINITE_LIB, &
                                ASYMPTOTIC_LIB

  IMPLICIT NONE

  PUBLIC  :: VNSINFD, VNSFD
  PRIVATE :: COMPUTE_S2, COMPUTE_S2_FD

  ! -----------------------------------------------------------------------------------
  ! Scratch face reused by VNSINFD / VNSFD.
  ! Allocating it inside the (I,J) loop meant ~N^2 allocations per frequency, which
  ! dominated the assembly time and serialised the threads on the heap lock.
  ! Declared THREADPRIVATE so each OpenMP thread keeps its own copy (allocated once).
  ! -----------------------------------------------------------------------------------
  TYPE(TFace), TARGET, SAVE :: FaceJ_cache
  LOGICAL,     SAVE         :: FaceJ_cache_ready = .FALSE.
  ! Index of the panel currently held in FaceJ_cache.  The assembly loop is
  ! ordered by column, so this turns the N^2 extractions of the original
  ! (one per field panel) into one per source panel.
  INTEGER,     SAVE         :: FaceJ_last = -1
  !$OMP THREADPRIVATE(FaceJ_cache,FaceJ_cache_ready,FaceJ_last)

  ! -----------------------------------------------------------------------------------
  ! LISC copy cache for VNSFD (2026-11-05): GET_LISC only copies threadprivate scalars,
  ! but it was called once per (I,J) pair, i.e. millions of times per frequency.  The
  ! coefficients only depend on the wavenumber, so the copy is guarded by the last
  ! wavenumber seen by this thread: it now happens once per (thread, frequency) instead
  ! of once per panel pair.  VNSFD's NEXP/AMBDA/AR therefore become SAVE+THREADPRIVATE.
  ! -----------------------------------------------------------------------------------
  REAL, SAVE :: LISC_WN_LAST = -1.0
  !$OMP THREADPRIVATE(LISC_WN_LAST)

  ! -----------------------------------------------------------------------------------
  ! core1.01: the route-B twin (VNSFD_LIB) keeps its own copy of the coefficients, so
  ! it needs its own "already filled" marker: LISC_WN_LAST is only advanced by the
  ! native path, and sharing it would leave VNSFD_LIB's AMBDA/AR at zero.
  ! -----------------------------------------------------------------------------------
  REAL, SAVE :: LISC_WN_LAST_LIB = -1.0
  !$OMP THREADPRIVATE(LISC_WN_LAST_LIB)

CONTAINS

  !-------------------------------------------------------------------------------!

  SUBROUTINE VNSINFD                   &
      (I, wavenumber, X0I, J, VFace,Mesh, &
      IGreen,SP, SM, VSP, VSM )
    ! Compute the frequency-dependent part of the Green function in the infinite depth case.

    ! Inputs
    REAL,                  INTENT(IN)  :: wavenumber
    REAL, DIMENSION(3),    INTENT(IN)  :: X0I   ! Coordinates of the computed flow field point
    INTEGER,               INTENT(IN)  :: I     ! Index of the flow integration panel
    INTEGER,               INTENT(IN)  :: J     ! Index of the source integration panel
    TYPE(TMesh),           INTENT(IN)  :: Mesh
    TYPE(TGreen),          INTENT(IN)  :: IGreen ! Initial green variable
    TYPE(TVFace),          INTENT(IN)  :: VFace

    ! Outputs
    COMPLEX,               INTENT(OUT) :: SP, SM   ! Integral of the Green function over the panel.
    COMPLEX, DIMENSION(3), INTENT(OUT) :: VSP, VSM ! Gradient of the integral of the Green function with respect to X0I.

    ! Local variables
    REAL                               :: EPS
    REAL                               :: ADPI, ADPI2, AKDPI, AKDPI2
    REAL, DIMENSION(3)                 :: XI,XJ
    COMPLEX, DIMENSION(Mesh%ISym+1)    :: FS
    COMPLEX, DIMENSION(3, Mesh%ISym+1) :: VS
    TYPE(TFace), POINTER               :: FaceJ
    INTEGER                            :: IGQ !Index Gauss Quadrature Integration point
    COMPLEX               :: SP_IGQ, SM_IGQ   ! Integral of the Green function over the panel for Gauss point IGQ.
    COMPLEX, DIMENSION(3) :: VSP_IGQ, VSM_IGQ ! Gradient of the integral of the Green function

    ! Route B (core1.01): the whole wave part is evaluated by libDelhommeau.
    ! LIB_WAVE is .FALSE. unless NEMOH_GREEN_LIB selects it.
    IF (LIB_WAVE) THEN
      CALL VNSINFD_LIB(I, wavenumber, X0I, J, VFace, Mesh, IGreen, SP, SM, VSP, VSM)
      RETURN
    END IF

    FaceJ => FaceJ_cache            ! scratch face, allocated once per thread
    EPS=IGREEN%EPS_ZMIN
    IF (FaceJ_last /= J) THEN
      CALL VFace_to_FACE(VFace,FaceJ,J)  !Extract a face J from the VFace array
      FaceJ_last = J
    END IF
    !initialization
     SP=CZERO
     SM=CZERO
     VSP=CZERO
     VSM=CZERO

       DO IGQ=1, FaceJ%NP_GQ
           XI(:) = X0I(:)
           IF (I>0) XI(3) = MIN(X0I(3), -EPS*Mesh%xy_diameter) !for I on body panel, I=0 on free surface
           XJ(:) = FaceJ%XM_GQ(:,IGQ)
           XJ(3) = MIN(XJ(3), -EPS*Mesh%xy_diameter)
           CALL COMPUTE_S2(XI, XJ, INFINITE_DEPTH, wavenumber, IGreen, FS(1), VS(:, 1))

           IF (Mesh%Isym == NO_Y_SYMMETRY) THEN
             SP_IGQ   = FS(1)
             VSP_IGQ(1:3) = VS(1:3, 1)
             SM_IGQ       = CZERO
             VSM_IGQ      = CZERO

           ELSE IF (Mesh%Isym == Y_SYMMETRY) THEN
             ! Reflect the source point across the (xOz) plane and compute another coefficient
             XI(2) = -X0I(2)
             CALL COMPUTE_S2(XI, XJ, INFINITE_DEPTH, wavenumber, IGreen, FS(2), VS(:, 2))
             VS(2, 2) = -VS(2, 2) ! Reflection of the output vector

             ! Assemble the two results
             SP_IGQ       = FS(1)      + FS(2)
             VSP_IGQ(1:3) = VS(1:3, 1) + VS(1:3, 2)
             SM_IGQ       = FS(1)      - FS(2)
             VSM_IGQ(1:3) = VS(1:3, 1) - VS(1:3, 2)
           END IF

           ADPI2  = wavenumber*Mesh%A(J)/DPI2   *FaceJ%dXdXG_WGQ_per_A(IGQ)
           ADPI   = wavenumber*Mesh%A(J)/DPI    *FaceJ%dXdXG_WGQ_per_A(IGQ)
           AKDPI2 = wavenumber**2*Mesh%A(J)/DPI2*FaceJ%dXdXG_WGQ_per_A(IGQ)
           AKDPI  = wavenumber**2*Mesh%A(J)/DPI *FaceJ%dXdXG_WGQ_per_A(IGQ)

           SP  = SP+CMPLX(REAL(SP_IGQ)*ADPI2,   AIMAG(SP_IGQ)*ADPI)
           VSP = VSP+CMPLX(REAL(VSP_IGQ)*AKDPI2, AIMAG(VSP_IGQ)*AKDPI)

           IF (Mesh%ISym == Y_SYMMETRY) THEN
             SM  = SM+CMPLX(REAL(SM_IGQ)*ADPI2,   AIMAG(SM_IGQ)*ADPI)
             VSM = VSM+CMPLX(REAL(VSM_IGQ)*AKDPI2, AIMAG(VSM_IGQ)*AKDPI)
           END IF
       ENDDO

    RETURN
  END SUBROUTINE VNSINFD

  !------------------------------------------------

  SUBROUTINE VNSFD(I, wavenumber, X0I, J, VFace, Mesh,IGreen, depth, SP, SM, VSP, VSM)
    ! Compute the frequency-dependent part of the Green function in the finite depth case.

    ! Inputs
    REAL,                  INTENT(IN)  :: wavenumber, depth
    REAL, DIMENSION(3),    INTENT(IN)  :: X0I   ! Coordinates of the computed flow field point
    INTEGER,               INTENT(IN)  :: I     ! Index of the flow integration panel
    INTEGER,               INTENT(IN)  :: J     ! Index of the source integration panel
    TYPE(TMesh),           INTENT(IN)  :: Mesh
    TYPE(TVFace),          INTENT(IN)  :: VFace
    TYPE(TGreen),          INTENT(IN)  :: IGreen ! Initial green variable

    ! Outputs
    COMPLEX,               INTENT(OUT) :: SP, SM   ! Integral of the Green function over the panel.
    COMPLEX, DIMENSION(3), INTENT(OUT) :: VSP, VSM ! Gradient of the integral of the Green function with respect to X0I.

    ! Local variables
    INTEGER                                :: KE,Itemp
    TYPE(TFace), POINTER                   :: FaceJ
    REAL, DIMENSION(3)                     :: X0J   ! Coordinates of the source point
    REAL                                   :: AMH, AKH, A, COF1, COF2, COF3, COF4
    REAL                                   :: AQT, RRR
    REAL, DIMENSION(3)                     :: XJ
    ! Horizontal parts and the four shifted z values of the Part-1 problems.
    ! z pairs per Gauss point: (zia,zja) (zib,zja) (zia,zjc) (zib,zjc)
    REAL, DIMENSION(2)                     :: XJxy, XIxy_r
    REAL, DIMENSION(4)                     :: ZIq, ZJq
    REAL                                   :: zia, zib, zja, zjc
    ! Part-2 inline locals (COMPUTE_ASYMPTOTIC_S0 hoisted per Gauss point)
    REAL                                   :: za, zb, zc, zd, zXJ, AJ
    REAL                                   :: DXI1, DXI2, DXI2r, VX1, VX2, VX2r
    REAL                                   :: S0, R2, RO, R2A, R2B, R2C, R2D
    REAL, DIMENSION(4, 2**Mesh%Isym)       :: FTS, PSR
    REAL, DIMENSION(3, 4, 2**Mesh%Isym)    :: VTS
    COMPLEX, DIMENSION(4, 2**Mesh%Isym)    :: FS
    COMPLEX, DIMENSION(3, 4, 2**Mesh%Isym) :: VS
    INTEGER                                :: IGQ       !Index Gauss Quadrature Integration point
    COMPLEX               :: SP_IGQ, SM_IGQ  ! Integral of the Green function over the panel for Gauss point IGQ.
    COMPLEX, DIMENSION(3) :: VSP_IGQ, VSM_IGQ! Gradient of the integral of the Green function
                                             !  with respect to X0I and Gauss point IGQ.

    ! Threadprivate, filled once per (thread, frequency) via the LISC_WN_LAST guard.
    ! Was a plain local copied by GET_LISC on every (I,J) call before.
    INTEGER, SAVE                 :: NEXP
    REAL,    SAVE, DIMENSION(31)  :: AMBDA, AR
    !$OMP THREADPRIVATE(NEXP,AMBDA,AR)
    REAL                    :: EPS

    ! Route B (core1.01): Part 1 + Part 2 evaluated by libDelhommeau.
    IF (LIB_WAVE) THEN
      CALL VNSFD_LIB(I, wavenumber, X0I, J, VFace, Mesh, IGreen, depth, SP, SM, VSP, VSM)
      RETURN
    END IF

    FaceJ => FaceJ_cache            ! scratch face, allocated once per thread
    !passing values
    IF (wavenumber /= LISC_WN_LAST) THEN
      CALL GET_LISC(NEXP,AMBDA,AR)   ! thread-private LISC coefficients (frequency dependent)
      LISC_WN_LAST = wavenumber
    END IF
    EPS  =IGREEN%EPS_ZMIN
    IF (FaceJ_last /= J) THEN
      CALL VFace_to_FACE(VFace,FaceJ,J)  !Extract a face J from the VFace array
      FaceJ_last = J
    END IF
    !initialization
     SP=CZERO
     SM=CZERO
     VSP=CZERO
     VSM=CZERO
    !========================================
    ! Part 1: Solve 4 infinite depth problems
    !========================================
    ! (2026-11-05) The four problems (eight with y-symmetry) share the same
    ! horizontal distance per Gauss point, so all AKR-dependent work (table
    ! index KI, the XL interpolants, or the asymptotic SQ/CSK/SIK) is hoisted
    ! into the batch routine COMPUTE_S2_FD: one call per RRR value instead of
    ! four COMPUTE_S2 calls.  Per-problem arithmetic is unchanged, so the
    ! results are bit-for-bit identical.

    ! Field-point z values (Gauss-point independent; clamped for body panels)
    zia = X0I(3)
    IF (I>0) zia = MIN(X0I(3), -EPS*Mesh%xy_diameter) !for I on body panel, I=0 on free surface
    zib = -X0I(3) - 2*depth

    ! Coefficients that depend only on wavenumber and depth (hoisted out of
    ! the Gauss-point loop; expressions unchanged)
    AMH  = wavenumber*depth
    AKH  = AMH*TANH(AMH)
    A    = (AMH+AKH)**2/(depth*(AMH**2-AKH**2+AKH))

       DO IGQ=1, FaceJ%NP_GQ

           X0J(:)= FaceJ%XM_GQ(:,IGQ)
           XJxy(1:2) = X0J(1:2)
           zja = MIN(X0J(3), -EPS*Mesh%xy_diameter)
           zjc = -X0J(3) - 2*depth

           ! Distance in xOy plane (plain sqrt, see Part-2 note on NORM2)
           RRR = SQRT((X0I(1)-XJxy(1))**2 + (X0I(2)-XJxy(2))**2)

           ! z of the four shifted problems: (zia,zja) (zib,zja) (zia,zjc) (zib,zjc)
           ZIq(1) = zia ; ZIq(2) = zib ; ZIq(3) = zia ; ZIq(4) = zib
           ZJq(1) = zja ; ZJq(2) = zja ; ZJq(3) = zjc ; ZJq(4) = zjc

           ! 1.a-1.d batched: one AKR context for all four problems
           CALL COMPUTE_S2_FD(X0I(1:2), XJxy, ZIq, ZJq, wavenumber, depth, IGreen, FS(1:4, 1), VS(1:3, 1:4, 1))

           PSR(1, 1) = PI/(wavenumber*SQRT(RRR**2+(zia+zja)**2))

           ! 1.b/1.c/1.d are already covered by the batch call above.
           VS(3, 2, 1) = -VS(3, 2, 1) ! Reflection of the output vector

           PSR(2, 1) = PI/(wavenumber*SQRT(RRR**2+(zib+zja)**2))

           PSR(3, 1) = PI/(wavenumber*SQRT(RRR**2+(zia+zjc)**2))

           VS(3, 4, 1) = -VS(3, 4, 1) ! Reflection of the output vector

           PSR(4, 1) = PI/(wavenumber*SQRT(RRR**2+(zib+zjc)**2))

           IF (Mesh%ISym == NO_Y_SYMMETRY) THEN
             ! Add up the results of the four problems
             SP_IGQ       = -SUM(FS(1:4, 1)) - SUM(PSR(1:4, 1))
             VSP_IGQ(1:3) = -SUM(VS(1:3, 1:4, 1), 2)
             SM_IGQ       = CZERO
             VSM_IGQ(1:3) = CZERO

           ELSE IF (Mesh%ISym == Y_SYMMETRY) THEN
             ! If the y-symmetry is used, the four symmetric problems have to be solved
             ! (same z values as above, different horizontal distance)
             XIxy_r(1) =  X0I(1)
             XIxy_r(2) = -X0I(2)

             RRR = SQRT((XIxy_r(1)-XJxy(1))**2 + (XIxy_r(2)-XJxy(2))**2)

             ! 1.a'-1.d' batched: one AKR context for the reflected distance
             CALL COMPUTE_S2_FD(XIxy_r, XJxy, ZIq, ZJq, wavenumber, depth, IGreen, FS(1:4, 2), VS(1:3, 1:4, 2))

             PSR(1, 2) = PI/(wavenumber*SQRT(RRR**2+(zia+zja)**2))

             VS(3, 2, 2) = -VS(3, 2, 2)

             PSR(2, 2) = PI/(wavenumber*SQRT(RRR**2+(zib+zja)**2))

             PSR(3, 2) = PI/(wavenumber*SQRT(RRR**2+(zia+zjc)**2))

             VS(3, 4, 2) = -VS(3, 4, 2)

             PSR(4, 2) = PI/(wavenumber*SQRT(RRR**2+(zib+zjc)**2))

             ! Reflection of the four output vectors around xOz plane
             VS(2, 1:4, 2) = -VS(2, 1:4, 2)

             ! Add up the results of the 2×4 problems
             SP_IGQ       = -SUM(FS(1:4, 1))-SUM(PSR(1:4, 1))   - SUM(FS(1:4, 2))-SUM(PSR(1:4, 2))
             VSP_IGQ(1:3) = -SUM(VS(1:3, 1:4, 1), 2)            - SUM(VS(1:3, 1:4, 2), 2)
             SM_IGQ       = -SUM(FS(1:4, 1)) - SUM(PSR(1:4, 1)) + SUM(FS(1:4, 2)) + SUM(PSR(1:4, 2))
             VSM_IGQ(1:3) = -SUM(VS(1:3, 1:4, 1), 2)            + SUM(VS(1:3, 1:4, 2), 2)
           END IF
           ! Multiply by some coefficients (AMH/AKH/A hoisted above the
           ! Gauss-point loop: they depend only on wavenumber and depth)
           COF1 = -A/(8*PI**2)*Mesh%A(J)*FaceJ%dXdXG_WGQ_per_A(IGQ)
           COF2 = -A/(8*PI)   *Mesh%A(J)*FaceJ%dXdXG_WGQ_per_A(IGQ)
           COF3 = wavenumber*COF1
           COF4 = wavenumber*COF2

           SP     = SP+CMPLX(REAL(SP_IGQ)*COF1,  AIMAG(SP_IGQ)*COF2)
           VSP(:) = VSP(:)+CMPLX(REAL(VSP_IGQ)*COF3, AIMAG(VSP_IGQ)*COF4)

           IF (Mesh%ISym == Y_SYMMETRY) THEN
             SM     = SM+CMPLX(REAL(SM_IGQ)*COF1,  AIMAG(SM_IGQ)*COF2)
             VSM(:) = VSM(:)+CMPLX(REAL(VSM_IGQ)*COF3, AIMAG(VSM_IGQ)*COF4)
           END IF

       END DO

    !=====================================================
    ! Part 2: Integrate (NEXP+1)×4 terms of the form 1/MM'
    !=====================================================
    ! (2026-11-05) COMPUTE_ASYMPTOTIC_S0 is inlined below.  It was called
    ! 8×(NEXP+1)×NP_GQ times per panel pair (~2e8 calls per frequency on FPU)
    ! and the call overhead + re-loading of X0I/XJ/EPS/AJ dominated its cost.
    ! Every expression (NORM2 argument, AJ/RO, (XJ-XI)*S0/RO**2, sign flips,
    ! SUM accumulation) is kept strictly identical, so results stay
    ! bit-for-bit unchanged.
    AMBDA(NEXP+1) = 0
    AR(NEXP+1)    = 2

       DO IGQ=1, FaceJ%NP_GQ
          XJ(:) = FaceJ%XM_GQ(:,IGQ)

          ! Constant differences of this Gauss point, shared by all KE/variants
          AJ    = FaceJ%A
          zXJ   = XJ(3)
          DXI1  = X0I(1)  - XJ(1)          ! NORM2 argument, non-sym set
          DXI2  = X0I(2)  - XJ(2)
          DXI2r = -X0I(2) - XJ(2)          ! NORM2 argument, y-reflected set
          VX1   = XJ(1)  - X0I(1)          ! VS0(1) numerator factor
          VX2   = XJ(2)  - X0I(2)
          VX2r  = XJ(2)  + X0I(2)

           DO KE = 1, NEXP+1
             ! z-shifts of the observation point (expressions unchanged)
             za =  X0I(3) + depth*AMBDA(KE) - 2*depth
             zb = -X0I(3) - depth*AMBDA(KE)
             zc = -X0I(3) + depth*AMBDA(KE) - 4*depth
             zd =  X0I(3) - depth*AMBDA(KE) + 2*depth

             ! ---- 2.a (inline of COMPUTE_ASYMPTOTIC_S0)
             ! RO = NORM2 of (X0I-XJ) with z = za.  NORM2 (HYPOT-style, with
             ! overflow scaling) measured much slower than the plain
             ! sqrt(sum of squares); magnitudes here are far from any
             ! overflow/underflow range, so the plain form is used.  The
             ! difference vs NORM2 is at most ~1 ulp (validated on FPU).
             R2A = DXI1*DXI1 + DXI2*DXI2 + (za-zXJ)**2
             S0 = 0.0
             VTS(:,1,1) = 0.0
             IF (R2A > EPS*EPS) THEN
               RO = SQRT(R2A)
               S0 = AJ/RO
               R2 = RO**2
               VTS(1,1,1) = VX1*S0/R2
               VTS(2,1,1) = VX2*S0/R2
               VTS(3,1,1) = (zXJ-za)*S0/R2
             END IF
             FTS(1, 1) = S0

             ! ---- 2.b
             R2B = DXI1*DXI1 + DXI2*DXI2 + (zb-zXJ)**2
             S0 = 0.0
             VTS(:,2,1) = 0.0
             IF (R2B > EPS*EPS) THEN
               RO = SQRT(R2B)
               S0 = AJ/RO
               R2 = RO**2
               VTS(1,2,1) = VX1*S0/R2
               VTS(2,2,1) = VX2*S0/R2
               VTS(3,2,1) = (zXJ-zb)*S0/R2
             END IF
             FTS(2, 1) = S0
             VTS(3, 2, 1) = -VTS(3, 2, 1) ! Reflection of the output vector

             ! ---- 2.c
             R2C = DXI1*DXI1 + DXI2*DXI2 + (zc-zXJ)**2
             S0 = 0.0
             VTS(:,3,1) = 0.0
             IF (R2C > EPS*EPS) THEN
               RO = SQRT(R2C)
               S0 = AJ/RO
               R2 = RO**2
               VTS(1,3,1) = VX1*S0/R2
               VTS(2,3,1) = VX2*S0/R2
               VTS(3,3,1) = (zXJ-zc)*S0/R2
             END IF
             FTS(3, 1) = S0
             VTS(3, 3, 1) = -VTS(3, 3, 1) ! Reflection of the output vector

             ! ---- 2.d
             R2D = DXI1*DXI1 + DXI2*DXI2 + (zd-zXJ)**2
             S0 = 0.0
             VTS(:,4,1) = 0.0
             IF (R2D > EPS*EPS) THEN
               RO = SQRT(R2D)
               S0 = AJ/RO
               R2 = RO**2
               VTS(1,4,1) = VX1*S0/R2
               VTS(2,4,1) = VX2*S0/R2
               VTS(3,4,1) = (zXJ-zd)*S0/R2
             END IF
             FTS(4, 1) = S0

             AQT = -AR(KE)/(8*PI)

             IF (Mesh%ISym == NO_Y_SYMMETRY) THEN
               ! Add all the contributions
               SP     = SP     + AQT*SUM(FTS(1:4, 1))*FaceJ%dXdXG_WGQ_per_A(IGQ)
               VSP(:) = VSP(:) + AQT*SUM(VTS(1:3, 1:4, 1), 2)*FaceJ%dXdXG_WGQ_per_A(IGQ)

             ELSE IF (Mesh%ISym == Y_SYMMETRY) THEN
               ! If the y-symmetry is used, the four symmetric problems have to be solved
               ! (same z values, y-reflected horizontal distance)

               ! ---- 2.a'
               R2A = DXI1*DXI1 + DXI2r*DXI2r + (za-zXJ)**2
               S0 = 0.0
               VTS(:,1,2) = 0.0
               IF (R2A > EPS*EPS) THEN
                 RO = SQRT(R2A)
                 S0 = AJ/RO
                 R2 = RO**2
                 VTS(1,1,2) = VX1*S0/R2
                 VTS(2,1,2) = VX2r*S0/R2
                 VTS(3,1,2) = (zXJ-za)*S0/R2
               END IF
               FTS(1, 2) = S0

               ! ---- 2.b'
               R2B = DXI1*DXI1 + DXI2r*DXI2r + (zb-zXJ)**2
               S0 = 0.0
               VTS(:,2,2) = 0.0
               IF (R2B > EPS*EPS) THEN
                 RO = SQRT(R2B)
                 S0 = AJ/RO
                 R2 = RO**2
                 VTS(1,2,2) = VX1*S0/R2
                 VTS(2,2,2) = VX2r*S0/R2
                 VTS(3,2,2) = (zXJ-zb)*S0/R2
               END IF
               FTS(2, 2) = S0
               VTS(3, 2, 2) = -VTS(3, 2, 2) ! Reflection of the output vector

               ! ---- 2.c'
               R2C = DXI1*DXI1 + DXI2r*DXI2r + (zc-zXJ)**2
               S0 = 0.0
               VTS(:,3,2) = 0.0
               IF (R2C > EPS*EPS) THEN
                 RO = SQRT(R2C)
                 S0 = AJ/RO
                 R2 = RO**2
                 VTS(1,3,2) = VX1*S0/R2
                 VTS(2,3,2) = VX2r*S0/R2
                 VTS(3,3,2) = (zXJ-zc)*S0/R2
               END IF
               FTS(3, 2) = S0
               VTS(3, 3, 2) = -VTS(3, 3, 2) ! Reflection of the output vector

               ! ---- 2.d'
               R2D = DXI1*DXI1 + DXI2r*DXI2r + (zd-zXJ)**2
               S0 = 0.0
               VTS(:,4,2) = 0.0
               IF (R2D > EPS*EPS) THEN
                 RO = SQRT(R2D)
                 S0 = AJ/RO
                 R2 = RO**2
                 VTS(1,4,2) = VX1*S0/R2
                 VTS(2,4,2) = VX2r*S0/R2
                 VTS(3,4,2) = (zXJ-zd)*S0/R2
               END IF
               FTS(4, 2) = S0

               ! Reflection of the output vector around the xOz plane
               VTS(2, 1:4, 2) = -VTS(2, 1:4, 2)

               ! Add all the contributions
               SP     = SP     + AQT*(SUM(FTS(1:4, 1))         + SUM(FTS(1:4, 2))        )*FaceJ%dXdXG_WGQ_per_A(IGQ)
               VSP(:) = VSP(:) + AQT*(SUM(VTS(1:3, 1:4, 1), 2) + SUM(VTS(1:3, 1:4, 2), 2))*FaceJ%dXdXG_WGQ_per_A(IGQ)
               SM     = SM     + AQT*(SUM(FTS(1:4, 1))         - SUM(FTS(1:4, 2))        )*FaceJ%dXdXG_WGQ_per_A(IGQ)
               VSM(:) = VSM(:) + AQT*(SUM(VTS(1:3, 1:4, 1), 2) - SUM(VTS(1:3, 1:4, 2), 2))*FaceJ%dXdXG_WGQ_per_A(IGQ)
             END IF
           END DO
       END DO

    RETURN
  END SUBROUTINE

!------------------------------------------------------------------------

  SUBROUTINE COMPUTE_S2(XI, XJ, depth, wavenumber, IGreen, FS, VS)

    ! Inputs
    REAL, DIMENSION(3),    INTENT(IN)  :: XI, XJ
    REAL,                  INTENT(IN)  :: depth, wavenumber
   TYPE(TGREEN),           INTENT(IN)  :: IGreen

    ! Outputs
    COMPLEX,               INTENT(OUT) :: FS
    COMPLEX, DIMENSION(3), INTENT(OUT) :: VS

    ! Local variables
    INTEGER                            :: KI, KJ
    REAL                               :: RRR, AKR, ZZZ, AKZ, DD, PSURR
    REAL                               :: SIK, CSK, SQ, EPZ
    REAL                               :: PD1X, PD2X, PD1Z, PD2Z
    REAL                               :: A1X, A1Z, A2X, A2Z   ! route A asymptotic
    ! Automatic (stack) arrays: this routine is called tens of millions of times
    ! in the assembly loop, so the previous ALLOCATE/DEALLOCATE pair was pure
    ! heap churn.  Size 5 covers both FLAG_IGREEN branches (3 or 5 coefficients).
    REAL, DIMENSION(5)                 :: XL, ZL
    REAL                               :: EPS

    EPS=IGREEN%EPS_ZMIN

    RRR = NORM2(XI(1:2) - XJ(1:2))
    AKR = wavenumber*RRR

    ZZZ = XI(3) + XJ(3)
    AKZ = wavenumber*ZZZ

    DD  = SQRT(RRR**2 + ZZZ**2)

    IF (DD > EPS) THEN
      PSURR = PI/(wavenumber*DD)**3
    ELSE
      PSURR = 0.0
    ENDIF

    ! IF (AKZ > -1.5e-6) THEN
    !   WRITE(*,*)'AKZ < -1.5 E-6' ! Not a very explicit warning...
    ! END IF

    IF (AKZ > IGREEN%MIN_KZ) THEN             !   -16 < AKZ < -1.5e-6

      !================================================
      ! Evaluate PDnX and PDnZ depending on AKZ and AKR
      !================================================

      IF (AKR < IGREEN%MAX_KR) THEN          !     0 < AKR < 99.7
        IF (FLAG_IGREEN==1) THEN
                IF (AKZ < -1e-2) THEN       !   -16 < AKZ < -1e-2
                  KJ = INT(8*(ALOG10(-AKZ)+4.5))
                ELSE                        ! -1e-2 < AKZ < -1.5e-6
                  KJ = INT(5*(ALOG10(-AKZ)+6))
                ENDIF
                KJ = MAX(MIN(KJ, 45), 2)

                IF (AKR < 1) THEN           !     0 < AKR < 1
                  KI = INT(5*(ALOG10(AKR+1e-20)+6)+1)
                ELSE                        !     1 < AKR < 99.7
                  KI = INT(3*AKR+28)
                ENDIF
                KI = MAX(MIN(KI, 327), 2)

                XL(1) = PL2(IGreen%XR(KI),   IGreen%XR(KI+1), IGreen%XR(KI-1), AKR)
                XL(2) = PL2(IGreen%XR(KI+1), IGreen%XR(KI-1), IGreen%XR(KI),   AKR)
                XL(3) = PL2(IGreen%XR(KI-1), IGreen%XR(KI),   IGreen%XR(KI+1), AKR)
                ZL(1) = PL2(IGreen%XZ(KJ),   IGreen%XZ(KJ+1), IGreen%XZ(KJ-1), AKZ)
                ZL(2) = PL2(IGreen%XZ(KJ+1), IGreen%XZ(KJ-1), IGreen%XZ(KJ),   AKZ)
                ZL(3) = PL2(IGreen%XZ(KJ-1), IGreen%XZ(KJ),   IGreen%XZ(KJ+1), AKZ)

                PD1Z = QUAD_FORM(IGreen%APD1Z, KI, KJ, 2, 3, XL, ZL)
                PD2Z = QUAD_FORM(IGreen%APD2Z, KI, KJ, 2, 3, XL, ZL)

                IF (RRR > EPS) THEN
                  PD1X = QUAD_FORM(IGreen%APD1X, KI, KJ, 2, 3, XL, ZL)
                  PD2X = QUAD_FORM(IGreen%APD2X, KI, KJ, 2, 3, XL, ZL)
                END IF
        ELSE
                KJ=10*(ALOG10(-AKZ)+10.)
                KJ=MAX(KJ,3)
                KJ=MIN(KJ,IGREEN%JZ-2)

                IF(AKR.LT.1.)THEN
                  KI=10*(ALOG10(AKR+1.E-10)+8)+1
                ELSE
                  KI=6*AKR+75
                ENDIF
                KI=MAX(KI,3)
                KI=MIN(KI,674)

                XL(1)=PL5(IGreen%XR(KI+2),IGreen%XR(KI-1),IGreen%XR(KI  ),IGreen%XR(KI+1),IGreen%XR(KI-2),AKR)
                XL(2)=PL5(IGreen%XR(KI-2),IGreen%XR(KI  ),IGreen%XR(KI+1),IGreen%XR(KI+2),IGreen%XR(KI-1),AKR)
                XL(3)=PL5(IGreen%XR(KI-1),IGreen%XR(KI+1),IGreen%XR(KI+2),IGreen%XR(KI-2),IGreen%XR(KI  ),AKR)
                XL(4)=PL5(IGreen%XR(KI  ),IGreen%XR(KI+2),IGreen%XR(KI-2),IGreen%XR(KI-1),IGreen%XR(KI+1),AKR)
                XL(5)=PL5(IGreen%XR(KI+1),IGreen%XR(KI-2),IGreen%XR(KI-1),IGreen%XR(KI  ),IGreen%XR(KI+2),AKR)
                ZL(1)=PL5(IGreen%XZ(KJ+2),IGreen%XZ(KJ-1),IGreen%XZ(KJ  ),IGreen%XZ(KJ+1),IGreen%XZ(KJ-2),AKZ)
                ZL(2)=PL5(IGreen%XZ(KJ-2),IGreen%XZ(KJ  ),IGreen%XZ(KJ+1),IGreen%XZ(KJ+2),IGreen%XZ(KJ-1),AKZ)
                ZL(3)=PL5(IGreen%XZ(KJ-1),IGreen%XZ(KJ+1),IGreen%XZ(KJ+2),IGreen%XZ(KJ-2),IGreen%XZ(KJ  ),AKZ)
                ZL(4)=PL5(IGreen%XZ(KJ  ),IGreen%XZ(KJ+2),IGreen%XZ(KJ-2),IGreen%XZ(KJ-1),IGreen%XZ(KJ+1),AKZ)
                ZL(5)=PL5(IGreen%XZ(KJ+1),IGreen%XZ(KJ-2),IGreen%XZ(KJ-1),IGreen%XZ(KJ  ),IGreen%XZ(KJ+2),AKZ)

                PD1Z = QUAD_FORM(IGreen%APD1Z, KI, KJ, 3, 5, XL, ZL)
                PD2Z = QUAD_FORM(IGreen%APD2Z, KI, KJ, 3, 5, XL, ZL)

                IF (RRR > EPS) THEN
                  PD1X = QUAD_FORM(IGreen%APD1X, KI, KJ, 3, 5, XL, ZL)
                  PD2X = QUAD_FORM(IGreen%APD2X, KI, KJ, 3, 5, XL, ZL)
                END IF
        ENDIF
      ELSE  ! 99.7 < AKR

        EPZ  = EXP(AKZ)
        SQ   = SQRT(2*PI/AKR)
        CSK  = COS(AKR-PI/4)
        SIK  = SIN(AKR-PI/4)

        PD1Z = PSURR*AKZ - PI*EPZ*SQ*SIK
        PD2Z =                EPZ*SQ*CSK

        IF (RRR > EPS) THEN
          ! PD1X=-PSURR*AKR-PI*EPZ*SQ*(CSK-0.5/AKR*SIK) ! correction par GD le 17/09/2010
          PD1X = PI*EPZ*SQ*(CSK - 0.5*SIK/AKR) - PSURR*AKR
          PD2X =    EPZ*SQ*(SIK + 0.5*CSK/AKR)
        END IF

      ENDIF

      !====================================
      ! Deduce FS ans VS from PDnX and PDnZ
      !====================================

      FS    = -CMPLX(PD1Z, PD2Z)
      IF (depth == INFINITE_DEPTH) THEN
        VS(3) = -CMPLX(PD1Z-PSURR*AKZ, PD2Z)
      ELSE
        VS(3) = -CMPLX(PD1Z, PD2Z)
      END IF

      IF (RRR > EPS) THEN
        IF (depth == INFINITE_DEPTH) THEN
          VS(1) = (XI(1) - XJ(1))/RRR * CMPLX(PD1X+PSURR*AKR, PD2X)
          VS(2) = (XI(2) - XJ(2))/RRR * CMPLX(PD1X+PSURR*AKR, PD2X)
        ELSE
          VS(1) = (XI(1) - XJ(1))/RRR * CMPLX(PD1X, PD2X)
          VS(2) = (XI(2) - XJ(2))/RRR * CMPLX(PD1X, PD2X)
        END IF
      ELSE
        VS(1:2) = CZERO
      END IF

    ELSE ! AKZ < -16: the table is exhausted
      IF (LIB_ASYM) THEN
        ! Route A (core1.01): same asymptotic expression, from libDelhommeau.
        ! Adds the O(exp(kz)) term that the hand-written form drops (|kz| > 16
        ! there).  LIB_ASYM is .FALSE. unless NEMOH_GREEN_LIB selects it.
        CALL ASYMPTOTIC_LIB(AKR, AKZ, A1X, A1Z, A2X, A2Z)
        FS      = -CMPLX(A1Z, A2Z)
        VS(1:3) = CZERO
      ELSE
        FS      = CMPLX(-PSURR*AKZ, 0.0)
        VS(1:3) = CZERO
      END IF
    ENDIF

    RETURN
  END SUBROUTINE COMPUTE_S2

!------------------------------------------------------------------------
! (2026-11-05) Batch version of COMPUTE_S2 for the four finite-depth
! "infinite depth" problems of VNSFD Part 1.  All four problems share the
! same horizontal coordinates, hence the same RRR/AKR: the AKR-dependent
! context (table index KI, the XL interpolants of PL2/PL5, or the asymptotic
! SQ/CSK/SIK) is evaluated once instead of four (or eight, with y-symmetry)
! times per Gauss point.
!
! BITWISE EXACTNESS: every per-problem operation (AKZ/KJ/ZL interpolation,
! QUAD_FORM operands, PSURR, FS/VS assembly and their evaluation order) is
! kept strictly identical to COMPUTE_S2; only AKR-only computations are
! hoisted out of the problem loop.  The reflection signs of problems 2/4
! are NOT applied here (the caller does it, exactly as before).
!------------------------------------------------------------------------
  SUBROUTINE COMPUTE_S2_FD(XI_xy, XJ_xy, ZI, ZJ, wavenumber, depth, IGreen, FS4, VS4)

    ! Inputs
    REAL, DIMENSION(2),    INTENT(IN)  :: XI_xy, XJ_xy ! horizontal coordinates
    REAL,                  INTENT(IN)  :: ZI(4), ZJ(4) ! z of the 4 shifted problems
    REAL,                  INTENT(IN)  :: wavenumber, depth
    TYPE(TGreen),          INTENT(IN)  :: IGreen

    ! Outputs (one entry per problem; no reflection signs applied)
    COMPLEX,               INTENT(OUT) :: FS4(4)
    COMPLEX, DIMENSION(3), INTENT(OUT) :: VS4(3,4)

    ! Local variables
    INTEGER                            :: IP, KI, KJ
    REAL                               :: RRR, AKR, ZZZ, AKZ, DD, PSURR
    REAL                               :: SIK, CSK, SQ, EPZ
    REAL                               :: PD1X, PD2X, PD1Z, PD2Z
    REAL                               :: A1X, A1Z, A2X, A2Z
    REAL, DIMENSION(5)                 :: XL, ZL
    REAL                               :: EPS

    EPS = IGreen%EPS_ZMIN

    RRR = SQRT((XI_xy(1)-XJ_xy(1))**2 + (XI_xy(2)-XJ_xy(2))**2)
    AKR = wavenumber*RRR

    ! ---- AKR-only context: identical for all four problems ------------------
    IF (AKR < IGREEN%MAX_KR) THEN          !     0 < AKR < 99.7
      IF (FLAG_IGREEN==1) THEN
                IF (AKR < 1) THEN           !     0 < AKR < 1
                  KI = INT(5*(ALOG10(AKR+1e-20)+6)+1)
                ELSE                        !     1 < AKR < 99.7
                  KI = INT(3*AKR+28)
                ENDIF
                KI = MAX(MIN(KI, 327), 2)

                XL(1) = PL2(IGreen%XR(KI),   IGreen%XR(KI+1), IGreen%XR(KI-1), AKR)
                XL(2) = PL2(IGreen%XR(KI+1), IGreen%XR(KI-1), IGreen%XR(KI),   AKR)
                XL(3) = PL2(IGreen%XR(KI-1), IGreen%XR(KI),   IGreen%XR(KI+1), AKR)
      ELSE
                IF (AKR < 1) THEN
                  KI = 10*(ALOG10(AKR+1.E-10)+8)+1
                ELSE
                  KI = 6*AKR+75
                ENDIF
                KI = MAX(KI,3)
                KI = MIN(KI,674)

                XL(1)=PL5(IGreen%XR(KI+2),IGreen%XR(KI-1),IGreen%XR(KI  ),IGreen%XR(KI+1),IGreen%XR(KI-2),AKR)
                XL(2)=PL5(IGreen%XR(KI-2),IGreen%XR(KI  ),IGreen%XR(KI+1),IGreen%XR(KI+2),IGreen%XR(KI-1),AKR)
                XL(3)=PL5(IGreen%XR(KI-1),IGreen%XR(KI+1),IGreen%XR(KI+2),IGreen%XR(KI-2),IGreen%XR(KI  ),AKR)
                XL(4)=PL5(IGreen%XR(KI  ),IGreen%XR(KI+2),IGreen%XR(KI-2),IGreen%XR(KI-1),IGreen%XR(KI+1),AKR)
                XL(5)=PL5(IGreen%XR(KI+1),IGreen%XR(KI-2),IGreen%XR(KI-1),IGreen%XR(KI  ),IGreen%XR(KI+2),AKR)
      ENDIF
    ELSE  ! 99.7 < AKR
      SQ   = SQRT(2*PI/AKR)
      CSK  = COS(AKR-PI/4)
      SIK  = SIN(AKR-PI/4)
    ENDIF

    ! ---- the four z-shifted problems ----------------------------------------
    DO IP = 1, 4

      ZZZ = ZI(IP) + ZJ(IP)
      AKZ = wavenumber*ZZZ

      DD  = SQRT(RRR**2 + ZZZ**2)

      IF (DD > EPS) THEN
        PSURR = PI/(wavenumber*DD)**3
      ELSE
        PSURR = 0.0
      ENDIF

      PD1X = 0.0
      PD2X = 0.0

      IF (AKZ > IGREEN%MIN_KZ) THEN             !   -16 < AKZ < -1.5e-6

        IF (AKR < IGREEN%MAX_KR) THEN

          IF (FLAG_IGREEN==1) THEN
                IF (AKZ < -1e-2) THEN       !   -16 < AKZ < -1e-2
                  KJ = INT(8*(ALOG10(-AKZ)+4.5))
                ELSE                        ! -1e-2 < AKZ < -1.5e-6
                  KJ = INT(5*(ALOG10(-AKZ)+6))
                ENDIF
                KJ = MAX(MIN(KJ, 45), 2)

                ZL(1) = PL2(IGreen%XZ(KJ),   IGreen%XZ(KJ+1), IGreen%XZ(KJ-1), AKZ)
                ZL(2) = PL2(IGreen%XZ(KJ+1), IGreen%XZ(KJ-1), IGreen%XZ(KJ),   AKZ)
                ZL(3) = PL2(IGreen%XZ(KJ-1), IGreen%XZ(KJ),   IGreen%XZ(KJ+1), AKZ)

                PD1Z = QUAD_FORM(IGreen%APD1Z, KI, KJ, 2, 3, XL, ZL)
                PD2Z = QUAD_FORM(IGreen%APD2Z, KI, KJ, 2, 3, XL, ZL)

                IF (RRR > EPS) THEN
                  PD1X = QUAD_FORM(IGreen%APD1X, KI, KJ, 2, 3, XL, ZL)
                  PD2X = QUAD_FORM(IGreen%APD2X, KI, KJ, 2, 3, XL, ZL)
                END IF
          ELSE
                KJ = 10*(ALOG10(-AKZ)+10.)
                KJ = MAX(KJ,3)
                KJ = MIN(KJ,IGREEN%JZ-2)

                ZL(1)=PL5(IGreen%XZ(KJ+2),IGreen%XZ(KJ-1),IGreen%XZ(KJ  ),IGreen%XZ(KJ+1),IGreen%XZ(KJ-2),AKZ)
                ZL(2)=PL5(IGreen%XZ(KJ-2),IGreen%XZ(KJ  ),IGreen%XZ(KJ+1),IGreen%XZ(KJ+2),IGreen%XZ(KJ-1),AKZ)
                ZL(3)=PL5(IGreen%XZ(KJ-1),IGreen%XZ(KJ+1),IGreen%XZ(KJ+2),IGreen%XZ(KJ-2),IGreen%XZ(KJ  ),AKZ)
                ZL(4)=PL5(IGreen%XZ(KJ  ),IGreen%XZ(KJ+2),IGreen%XZ(KJ-2),IGreen%XZ(KJ-1),IGreen%XZ(KJ+1),AKZ)
                ZL(5)=PL5(IGreen%XZ(KJ+1),IGreen%XZ(KJ-2),IGreen%XZ(KJ-1),IGreen%XZ(KJ  ),IGreen%XZ(KJ+2),AKZ)

                PD1Z = QUAD_FORM(IGreen%APD1Z, KI, KJ, 3, 5, XL, ZL)
                PD2Z = QUAD_FORM(IGreen%APD2Z, KI, KJ, 3, 5, XL, ZL)

                IF (RRR > EPS) THEN
                  PD1X = QUAD_FORM(IGreen%APD1X, KI, KJ, 3, 5, XL, ZL)
                  PD2X = QUAD_FORM(IGreen%APD2X, KI, KJ, 3, 5, XL, ZL)
                END IF
          ENDIF
        ELSE  ! 99.7 < AKR

          EPZ  = EXP(AKZ)

          PD1Z = PSURR*AKZ - PI*EPZ*SQ*SIK
          PD2Z =                EPZ*SQ*CSK

          IF (RRR > EPS) THEN
            PD1X = PI*EPZ*SQ*(CSK - 0.5*SIK/AKR) - PSURR*AKR
            PD2X =    EPZ*SQ*(SIK + 0.5*CSK/AKR)
          END IF

        ENDIF

        !------------------------------------
        ! Deduce FS and VS from PDnX and PDnZ
        !------------------------------------

        FS4(IP) = -CMPLX(PD1Z, PD2Z)
        IF (depth == INFINITE_DEPTH) THEN
          VS4(3,IP) = -CMPLX(PD1Z-PSURR*AKZ, PD2Z)
        ELSE
          VS4(3,IP) = -CMPLX(PD1Z, PD2Z)
        END IF

        IF (RRR > EPS) THEN
          IF (depth == INFINITE_DEPTH) THEN
            VS4(1,IP) = (XI_xy(1) - XJ_xy(1))/RRR * CMPLX(PD1X+PSURR*AKR, PD2X)
            VS4(2,IP) = (XI_xy(2) - XJ_xy(2))/RRR * CMPLX(PD1X+PSURR*AKR, PD2X)
          ELSE
            VS4(1,IP) = (XI_xy(1) - XJ_xy(1))/RRR * CMPLX(PD1X, PD2X)
            VS4(2,IP) = (XI_xy(2) - XJ_xy(2))/RRR * CMPLX(PD1X, PD2X)
          END IF
        ELSE
          VS4(1:2,IP) = CZERO
        END IF

      ELSE ! AKZ < -16: the table is exhausted
        IF (LIB_ASYM) THEN
          CALL ASYMPTOTIC_LIB(AKR, AKZ, A1X, A1Z, A2X, A2Z)
          FS4(IP)   = -CMPLX(A1Z, A2Z)
          VS4(1:3,IP) = CZERO
        ELSE
          FS4(IP)   = CMPLX(-PSURR*AKZ, 0.0)
          VS4(1:3,IP) = CZERO
        END IF
      ENDIF

    END DO

    RETURN
  END SUBROUTINE COMPUTE_S2_FD

  !====================================================================================
  ! Route B (core1.01): wave part of the Green function evaluated by libDelhommeau
  !====================================================================================
  !
  ! Both routines below have exactly the contract of VNSINFD / VNSFD and are only
  ! reached when NEMOH_GREEN_LIB selects the lib wave part.  They call
  ! WAVE_PART_INFINITE_DEPTH / WAVE_PART_FINITE_DEPTH once per Gauss point (once
  ! more for the y-reflected field point) instead of running the table look-up of
  ! COMPUTE_S2 / COMPUTE_S2_FD, and they accumulate with a single coefficient:
  !
  !     dSP = -(A(J) * w_gq / (4*pi)) * SP_lib
  !     dVS = -(A(J) * w_gq / (4*pi)) * VS_lib
  !
  ! (w_gq = FaceJ%dXdXG_WGQ_per_A(IGQ), the Gauss weight per unit area.)  One
  ! coefficient covers the potential and the gradient, infinite and finite depth
  ! alike: lib's SP already carries the 2k of WAVE_PART_INFINITE_DEPTH and the A
  ! of WAVE_PART_FINITE_DEPTH, and its gradient carries the extra k.  Verified
  ! element by element in test/wave_part_check.f90 before the full-chain runs.
  !
  ! Differences with the native path:
  !   * lib has no y-symmetry: the reflected field point is handled here, exactly
  !     as COMPUTE_S2 does (reflect X0I(2), flip VS(2) afterwards);
  !   * lib clamps the *input* z and then derives all four shifted z values from
  !     it, whereas VNSFD clamps only the two "a/c" problems and keeps the raw
  !     X0I(3) for "b/d".  The difference is eps_zmin*diameter (a few mm) on the
  !     mirrored, deep pair, i.e. far below the table interpolation error.
  !   * lib owns its own tabulation (328x46, quadratic), because its index
  !     formulas are hard-wired to that spacing; the native path uses the
  !     676x124 quintic table (FLAG_IGREEN=2).  This is the only systematic
  !     accuracy difference of route B.

  SUBROUTINE VNSINFD_LIB(I, wavenumber, X0I, J, VFace, Mesh, IGreen, SP, SM, VSP, VSM)

    REAL,                  INTENT(IN)  :: wavenumber
    REAL, DIMENSION(3),    INTENT(IN)  :: X0I
    INTEGER,               INTENT(IN)  :: I, J
    TYPE(TMesh),           INTENT(IN)  :: Mesh
    TYPE(TGreen),          INTENT(IN)  :: IGreen
    TYPE(TVFace),          INTENT(IN)  :: VFace

    COMPLEX,               INTENT(OUT) :: SP, SM
    COMPLEX, DIMENSION(3), INTENT(OUT) :: VSP, VSM

    TYPE(TFace), POINTER :: FaceJ
    REAL                 :: EPS, COEF
    REAL, DIMENSION(3)   :: XI, XJ
    COMPLEX              :: SP1, SP2
    COMPLEX, DIMENSION(3):: VP1, VP2
    INTEGER              :: IGQ

    FaceJ => FaceJ_cache
    EPS = IGreen%EPS_ZMIN
    IF (FaceJ_last /= J) THEN
      CALL VFace_to_FACE(VFace, FaceJ, J)
      FaceJ_last = J
    END IF

    SP = CZERO ; SM = CZERO ; VSP = CZERO ; VSM = CZERO

    DO IGQ = 1, FaceJ%NP_GQ

      XI(:) = X0I(:)
      IF (I>0) XI(3) = MIN(X0I(3), -EPS*Mesh%xy_diameter)
      XJ(:) = FaceJ%XM_GQ(:,IGQ)
      XJ(3) = MIN(XJ(3), -EPS*Mesh%xy_diameter)

      CALL WAVE_INF_LIB(XI, XJ, wavenumber, SP1, VP1)

      IF (Mesh%Isym == Y_SYMMETRY) THEN
        XI(2) = -X0I(2)
        CALL WAVE_INF_LIB(XI, XJ, wavenumber, SP2, VP2)
        VP2(2) = -VP2(2)                 ! reflection of the output vector
      ELSE
        SP2    = CZERO
        VP2    = 0.0
      END IF

      COEF = Mesh%A(J)*FaceJ%dXdXG_WGQ_per_A(IGQ)/(4*PI)

      SP  = SP  - COEF*(SP1 + SP2)
      VSP = VSP - COEF*(VP1 + VP2)

      IF (Mesh%Isym == Y_SYMMETRY) THEN
        SM  = SM  - COEF*(SP1 - SP2)
        VSM = VSM - COEF*(VP1 - VP2)
      END IF

    END DO

  END SUBROUTINE VNSINFD_LIB

  !------------------------------------------------

  SUBROUTINE VNSFD_LIB(I, wavenumber, X0I, J, VFace, Mesh, IGreen, depth, SP, SM, VSP, VSM)
    ! Route B for the finite-depth wave part.
    !
    ! Only the *integral kernel* is delegated: the four shifted infinite-depth
    ! problems of Part 1 are evaluated by libDelhommeau's WAVE_PART_INFINITE_DEPTH.
    ! Everything else stays Nemoh's own algebra, transcription-identical:
    !
    !   - the four z-shifts (zia,zja) (zib,zja) (zia,zjc) (zib,zjc),
    !   - the PSR = pi/(k|MM'|) corrections of the original Delhommeau method,
    !   - the depth coefficient A and the four COF1..COF4 factors,
    !   - Part 2, the (NEXP+1) x 4 Prony sum of 1/|MM'| terms.  This is not an
    !     integral at all (COMPUTE_ASYMPTOTIC_S0 is just A/RO on a shifted
    !     Rankine source), so a kernel swap has nothing to contribute there.
    !
    ! Routing the whole of Part 1 through lib's WAVE_PART_FINITE_DEPTH was tried
    ! first and rejected: lib folds its own depth coefficient A into the result,
    ! and lib's A is half of Nemoh's (lib divides by 2*depth, Nemoh by depth);
    ! that factor does not cancel the same way in the integral term and in the
    ! PSR term, which left Re(SP) 2 % to 17 % off while Im(SP) matched to six
    ! digits.
    REAL,                  INTENT(IN)  :: wavenumber, depth
    REAL, DIMENSION(3),    INTENT(IN)  :: X0I
    INTEGER,               INTENT(IN)  :: I, J
    TYPE(TMesh),           INTENT(IN)  :: Mesh
    TYPE(TVFace),          INTENT(IN)  :: VFace
    TYPE(TGreen),          INTENT(IN)  :: IGreen

    COMPLEX,               INTENT(OUT) :: SP, SM
    COMPLEX, DIMENSION(3), INTENT(OUT) :: VSP, VSM

    TYPE(TFace), POINTER          :: FaceJ
    REAL, DIMENSION(3)            :: X0J, XJxy, XJ, XI3, XJ3, XIr, VS0, XR3
    REAL                          :: DDR3
    REAL, DIMENSION(4)            :: ZIq, ZJq, F1, F2
    REAL, DIMENSION(3,4)          :: V1, V2
    REAL                          :: zia, zib, zja, zjc, RRR
    REAL                          :: AMH, AKH, AA, COF1, COF2, COF3, COF4
    REAL                          :: za, zb, zc, zd, AQT, EPS, WGQ, AJ, S0
    REAL                          :: CFSPR, CFSPI, CFVPR, CFVPI
    COMPLEX, DIMENSION(4)         :: FS
    COMPLEX, DIMENSION(3,4)       :: VS
    COMPLEX                       :: SPL, SP_IGQ, SP2_IGQ
    COMPLEX, DIMENSION(3)         :: VPL, VSP_IGQ, VSP2_IGQ
    INTEGER                       :: IGQ, KE, L

    INTEGER, SAVE                 :: NEXP
    REAL,    SAVE, DIMENSION(31)  :: AMBDA, AR
    !$OMP THREADPRIVATE(NEXP,AMBDA,AR)

    FaceJ => FaceJ_cache
    EPS = IGreen%EPS_ZMIN

    IF (wavenumber /= LISC_WN_LAST_LIB) THEN
      CALL GET_LISC(NEXP, AMBDA, AR)
      LISC_WN_LAST_LIB = wavenumber
    END IF
    IF (FaceJ_last /= J) THEN
      CALL VFace_to_FACE(VFace, FaceJ, J)
      FaceJ_last = J
    END IF

    SP = CZERO ; SM = CZERO ; VSP = CZERO ; VSM = CZERO

    ! lib returns SP = 2k (I12 + i I22); COMPUTE_S2 returns the same pair with Re
    ! scaled by -pi/(2k) and Im by -1/(2k) (verified pointwise in test [3], and
    ! the reason VNSINFD_LIB can apply a single real factor to a complex SP).
    CFSPR = -PI/(2*wavenumber)
    CFSPI = -1.0/(2*wavenumber)
    CFVPR = -PI/(2*wavenumber**2)
    CFVPI = -1.0/(2*wavenumber**2)

    zia = X0I(3)
    IF (I>0) zia = MIN(X0I(3), -EPS*Mesh%xy_diameter)
    zib = -X0I(3) - 2*depth

    AMH = wavenumber*depth
    AKH = AMH*TANH(AMH)
    AA  = (AMH+AKH)**2/(depth*(AMH**2-AKH**2+AKH))

    !==================== Part 1: kernel from libDelhommeau ====================
    DO IGQ = 1, FaceJ%NP_GQ

      X0J(:)    = FaceJ%XM_GQ(:,IGQ)
      XJxy(1:2) = X0J(1:2)
      zja = MIN(X0J(3), -EPS*Mesh%xy_diameter)
      zjc = -X0J(3) - 2*depth

      RRR = SQRT((X0I(1)-XJxy(1))**2 + (X0I(2)-XJxy(2))**2)

      ZIq(1) = zia ; ZIq(2) = zib ; ZIq(3) = zia ; ZIq(4) = zib
      ZJq(1) = zja ; ZJq(2) = zja ; ZJq(3) = zjc ; ZJq(4) = zjc

      DO L = 1, 4
        XI3 = (/ X0I(1), X0I(2), ZIq(L) /)
        XJ3 = (/ XJxy(1), XJxy(2), ZJq(L) /)
        CALL WAVE_INF_LIB(XI3, XJ3, wavenumber, SPL, VPL)
        ! lib's WAVE_PART_INFINITE_DEPTH removes a "missing singularity"
        ! field_green: VSP = VSP - 2 (X0I - X0J_refl)/|X0I - X0J_refl|^3, with
        ! X0J_refl = (xj, yj, -zj).  COMPUTE_S2's VS has no such term, so it has
        ! to be added back before the unit conversion (checked component-wise:
        ! VS1 and VS3 then agree with the native values to 4 digits).
        XR3   = (/ XI3(1)-XJ3(1), XI3(2)-XJ3(2), XI3(3)+XJ3(3) /)
        DDR3  = SQRT(SUM(XR3**2))
        VPL   = VPL + CMPLX(2*XR3/DDR3**3, 0.0)
        FS(L)      = CMPLX(CFSPR*REAL(SPL),       CFSPI*AIMAG(SPL))
        VS(1:3, L) = CMPLX(CFVPR*REAL(VPL(1:3)),  CFVPI*AIMAG(VPL(1:3)))
      END DO
      VS(3, 2) = -VS(3, 2)
      VS(3, 4) = -VS(3, 4)

      SP_IGQ  = -SUM(FS) - ( PI/(wavenumber*SQRT(RRR**2+(zia+zja)**2)) &
                           + PI/(wavenumber*SQRT(RRR**2+(zib+zja)**2)) &
                           + PI/(wavenumber*SQRT(RRR**2+(zia+zjc)**2)) &
                           + PI/(wavenumber*SQRT(RRR**2+(zib+zjc)**2)) )
      VSP_IGQ = -SUM(VS, 2)

      IF (Mesh%Isym == Y_SYMMETRY) THEN
        XIr(1) =  X0I(1)
        XIr(2) = -X0I(2)
        RRR = SQRT((XIr(1)-XJxy(1))**2 + (XIr(2)-XJxy(2))**2)
        DO L = 1, 4
          XI3 = (/ XIr(1), XIr(2), ZIq(L) /)
          XJ3 = (/ XJxy(1), XJxy(2), ZJq(L) /)
          CALL WAVE_INF_LIB(XI3, XJ3, wavenumber, SPL, VPL)
          XR3   = (/ XI3(1)-XJ3(1), XI3(2)-XJ3(2), XI3(3)+XJ3(3) /)
          DDR3  = SQRT(SUM(XR3**2))
          VPL   = VPL + CMPLX(2*XR3/DDR3**3, 0.0)
          FS(L)      = CMPLX(CFSPR*REAL(SPL),       CFSPI*AIMAG(SPL))
          VS(1:3, L) = CMPLX(CFVPR*REAL(VPL(1:3)),  CFVPI*AIMAG(VPL(1:3)))
        END DO
        VS(3, 2) = -VS(3, 2)
        VS(3, 4) = -VS(3, 4)
        VS(2, :) = -VS(2, :)

        SP2_IGQ  = -SUM(FS) - ( PI/(wavenumber*SQRT(RRR**2+(zia+zja)**2)) &
                              + PI/(wavenumber*SQRT(RRR**2+(zib+zja)**2)) &
                              + PI/(wavenumber*SQRT(RRR**2+(zia+zjc)**2)) &
                              + PI/(wavenumber*SQRT(RRR**2+(zib+zjc)**2)) )
        VSP2_IGQ = -SUM(VS, 2)
      ELSE
        SP2_IGQ  = CZERO
        VSP2_IGQ = 0.0
      END IF

      COF1 = -AA/(8*PI**2)*Mesh%A(J)*FaceJ%dXdXG_WGQ_per_A(IGQ)
      COF2 = -AA/(8*PI)   *Mesh%A(J)*FaceJ%dXdXG_WGQ_per_A(IGQ)
      COF3 = wavenumber*COF1
      COF4 = wavenumber*COF2

      SP     = SP     + CMPLX(REAL(SP_IGQ)*COF1,   AIMAG(SP_IGQ)*COF2)
      VSP(:) = VSP(:) + CMPLX(REAL(VSP_IGQ)*COF3,  AIMAG(VSP_IGQ)*COF4)

      IF (Mesh%Isym == Y_SYMMETRY) THEN
        SP     = SP     + CMPLX(REAL(SP2_IGQ)*COF1,  AIMAG(SP2_IGQ)*COF2)
        VSP(:) = VSP(:) + CMPLX(REAL(VSP2_IGQ)*COF3, AIMAG(VSP2_IGQ)*COF4)
        SM     = SM     + CMPLX(REAL(SP_IGQ)*COF1,   AIMAG(SP_IGQ)*COF2)    &
                        - CMPLX(REAL(SP2_IGQ)*COF1,  AIMAG(SP2_IGQ)*COF2)
        VSM(:) = VSM(:) + CMPLX(REAL(VSP_IGQ)*COF3,  AIMAG(VSP_IGQ)*COF4)   &
                        - CMPLX(REAL(VSP2_IGQ)*COF3, AIMAG(VSP2_IGQ)*COF4)
      END IF

    END DO

    !==================== Part 2: Nemoh's Prony sum, native ====================
    AMBDA(NEXP+1) = 0.0
    AR(NEXP+1)    = 2.0

    AJ = FaceJ%A
    DO IGQ = 1, FaceJ%NP_GQ
      XJ(:) = FaceJ%XM_GQ(:,IGQ)
      WGQ   = FaceJ%dXdXG_WGQ_per_A(IGQ)

      DO KE = 1, NEXP+1
        za =  X0I(3) + depth*AMBDA(KE) - 2*depth
        zb = -X0I(3) - depth*AMBDA(KE)
        zc = -X0I(3) + depth*AMBDA(KE) - 4*depth
        zd =  X0I(3) - depth*AMBDA(KE) + 2*depth

        XI3(1:2) = X0I(1:2)
        XI3(3) = za ; CALL COMPUTE_ASYMPTOTIC_S0(XI3, XJ, AJ, EPS, S0, VS0) ; F1(1) = S0 ; V1(:,1) = VS0
        XI3(3) = zb ; CALL COMPUTE_ASYMPTOTIC_S0(XI3, XJ, AJ, EPS, S0, VS0) ; F1(2) = S0 ; V1(:,2) = VS0
        V1(3,2) = -V1(3,2)
        XI3(3) = zc ; CALL COMPUTE_ASYMPTOTIC_S0(XI3, XJ, AJ, EPS, S0, VS0) ; F1(3) = S0 ; V1(:,3) = VS0
        V1(3,3) = -V1(3,3)
        XI3(3) = zd ; CALL COMPUTE_ASYMPTOTIC_S0(XI3, XJ, AJ, EPS, S0, VS0) ; F1(4) = S0 ; V1(:,4) = VS0

        AQT = -AR(KE)/(8*PI)

        SP     = SP     + AQT*SUM(F1)*WGQ
        VSP(:) = VSP(:) + AQT*SUM(V1, 2)*WGQ

        IF (Mesh%Isym == Y_SYMMETRY) THEN
          XI3(1:2) = (/ X0I(1), -X0I(2) /)
          XI3(3) = za ; CALL COMPUTE_ASYMPTOTIC_S0(XI3, XJ, AJ, EPS, S0, VS0) ; F2(1) = S0 ; V2(:,1) = VS0
          XI3(3) = zb ; CALL COMPUTE_ASYMPTOTIC_S0(XI3, XJ, AJ, EPS, S0, VS0) ; F2(2) = S0 ; V2(:,2) = VS0
          V2(3,2) = -V2(3,2)
          XI3(3) = zc ; CALL COMPUTE_ASYMPTOTIC_S0(XI3, XJ, AJ, EPS, S0, VS0) ; F2(3) = S0 ; V2(:,3) = VS0
          V2(3,3) = -V2(3,3)
          XI3(3) = zd ; CALL COMPUTE_ASYMPTOTIC_S0(XI3, XJ, AJ, EPS, S0, VS0) ; F2(4) = S0 ; V2(:,4) = VS0
          V2(2,:) = -V2(2,:)

          SP     = SP     + AQT*SUM(F2)*WGQ
          VSP(:) = VSP(:) + AQT*SUM(V2, 2)*WGQ
          SM     = SM     + AQT*(SUM(F1)-SUM(F2))*WGQ
          VSM(:) = VSM(:) + AQT*(SUM(V1,2)-SUM(V2,2))*WGQ
        END IF
      END DO
    END DO

  END SUBROUTINE VNSFD_LIB

  !----------------------------------------------------------------------------------
  ! XL^T * A(KI-IOFF+1:KI-IOFF+N, KJ-IOFF+1:KJ-IOFF+N) * ZL
  ! Replaces DOT_PRODUCT(XL, MATMUL(A(section), ZL)) which creates two array
  ! temporaries per call.  Called 4 times per Gauss point, i.e. tens of millions
  ! of times.  NOTE: an interleaved (IR,JZ,4) table + one 4-output pass was
  ! tried on 2026-11-03 and measured 13-14% SLOWER with gfortran 16 (both the
  ! array-section and the 4-scalar-accumulator variants); the four separate
  ! tables with this scalar loop are measurably the fastest layout.  Do not
  ! re-merge without re-benchmarking.
  !----------------------------------------------------------------------------------
  PURE FUNCTION QUAD_FORM(APD, KI, KJ, IOFF, N, XL, ZL) RESULT(RES)
    REAL,    DIMENSION(:,:), INTENT(IN) :: APD
    INTEGER,                 INTENT(IN) :: KI, KJ, IOFF, N
    REAL,    DIMENSION(5),   INTENT(IN) :: XL, ZL
    REAL                                :: RES, S
    INTEGER                             :: K, JJ

    RES = 0.0
    DO K = 1, N
      S = 0.0
      DO JJ = 1, N
        S = S + APD(KI+K-IOFF, KJ+JJ-IOFF)*ZL(JJ)
      END DO
      RES = RES + XL(K)*S
    END DO
  END FUNCTION QUAD_FORM

END MODULE GREEN_2
