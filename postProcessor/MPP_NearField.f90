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
!   Mean drift force by the near-field (pressure integration) formulation.
!
!   Pinkster (1980).  For the MEAN (difference frequency = 0) part the second-order
!   potential drops out because d(phi2)/dt has no steady component, so only
!   first-order quantities are needed:
!
!     II : <p2> = -1/4 rho |grad phi|^2                (velocity-square term)
!     III: <p3> = +1/2 rho w Im( d . grad(phi)* )      (motion x pressure-gradient)
!     I  : F_I  = -1/4 rho g Int_WL |zeta_r|^2 n dl    (waterline relative elevation;
!          n = FULL 3-D hull normal -> on flared sections this term also feeds
!          Fz, Mx and My, not only Fx/Fy/Mz)
!
!     F_k = - Int_S ( <p2> + <p3> ) n_k dS  +  F_I,k        (n points INTO the fluid)
!
!   with phi the TOTAL first-order potential
!
!       phi = phi_inc + phi_D + sum_j (i w X_j) phi_Rj ,
!
!   where the radiation potentials are normalised to UNIT VELOCITY (Nemoh convention:
!   their boundary condition is v.n = n_j), so the motion of displacement amplitude
!   X_j contributes i w X_j * phi_Rj.  d is the rigid-body displacement of the panel
!   (translation + Direction x (r - Axis) for the rotations, axes from Nemoh.cal).
!   The relative wave elevation on the waterline is
!
!       zeta_r = (i w / g) phi(z=0) - [displacement_z],
!
!   with phi(z=0) evaluated on the waterline itself (v2): the disturbance
!   potential (diffraction + radiation) is extrapolated to the free surface
!   ALONG THE HULL SURFACE with a quadratic/linear Lagrange formula on the panel
!   chain below each waterline edge, and the incident wave is taken exactly at
!   the integration point; each edge is integrated with 2 Gauss points.  The
!   time-average convention
!   is <a b> = 1/2 Re(a b*) for complex amplitudes and the incident amplitude is
!   a = 1 m (multiply every result by a^2).  The IV (inertia) term has zero mean
!   for a harmonic motion and is therefore not included.
!
!   Conventions validated against an independent Python implementation and against
!   the far-field momentum formulation on a circular cylinder (agreement of Fx
!   within a few percent away from sharp resonances):
!     * incident wave   phi_inc = -i g/w Z(z) exp(i k (x cos b + y sin b)), e^{-iwt}
!     * problem order per frequency: diffraction first, then radiation
!     * term II with -1/4 rho |v|^2 (NOT -1/2), term III with +1/2 rho w Im(d.v*)
!     * the far-field radiation Kochin enters as -w X_j H_Rj (see MPP_FarField)
!
!   The first-order potential and velocity on the panels are computed by the solver
!   (results/PanelVelocity.dat, see Solver/Core/PANEL_VELOCITY.f90): the far-field
!   and the near-field results therefore share the same BEM solution and can be
!   compared term by term.
!
!   Difference with the far field: the near field gives ALL SIX components
!   (Fx, Fy, Fz, Mx, My, Mz), not only the three horizontal ones.
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: near-field (pressure integration) drift force,
!       second order mean, multi-body capable.
!     - Reads the solver panel-velocity dump; writes Tecplot output.
!--------------------------------------------------------------------------------------

MODULE MPP_NearField

  USE Constants,      ONLY: PI, CZERO, II
  USE MResults,       ONLY: TResults
  USE MEnvironment,   ONLY: TEnvironment, Fun_inverseDispersion
  USE MNemohCal,      ONLY: TNemCal
  USE M_DIRECTORY,    ONLY: DELETE_IF_EXISTS
  USE MBinary,        ONLY: BIN_OPEN_READ, BIN_CHECK_END, BIN_OK, BIN_CORRUPT

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: COMPUTE_AND_WRITE_NEARFIELD
  ! The combined output (MPP_DriftCombine) needs the SAME moment reference point
  ! as Nearfield_Force.tec, so it re-reads the DOF geometry through this routine
  ! instead of duplicating the "rotational DOF axis = COG" rule.
  PUBLIC :: SETUP_DOF_GEOMETRY

CONTAINS

  !----------------------------------------------------------------------------------
  !  Read the panel-velocity dump written by the solver, combine it with the RAOs
  !  and write results/Nearfield_Force.tec.
  !
  !  If the file is missing (post-processing restarted after it has been consumed)
  !  the routine only warns: the other post-processing outputs are already written
  !  and must not be lost.  In that case DRIFT_OUT is left unallocated, which is
  !  how the caller learns that the combined output cannot be produced.
  !----------------------------------------------------------------------------------
  SUBROUTINE COMPUTE_AND_WRITE_NEARFIELD(namedir, pv_file, Results, RAOs, Env, InpNEMOHCAL, &
                                         DRIFT_OUT)

    CHARACTER(LEN=*),    INTENT(IN) :: namedir, pv_file
    TYPE(TResults),      INTENT(IN) :: Results
    COMPLEX, DIMENSION(Results%Nradiation,Results%Nw,Results%Nbeta), &
                         INTENT(IN) :: RAOs
    TYPE(TEnvironment),  INTENT(IN) :: Env
    TYPE(TNemCal),       INTENT(IN) :: InpNEMOHCAL
    ! Optional hand-over of the 6*Nbody solution for the combined output
    ! (Nemoh.cal near-field = 2).  Absent = plain near-field run, in which case
    ! this routine behaves exactly as before.
    REAL, ALLOCATABLE, DIMENSION(:,:,:), INTENT(OUT), OPTIONAL :: DRIFT_OUT

    INTEGER :: nrow, nprob, Nbody, NprobExpected
    LOGICAL :: exists, hasmesh, okread
    REAL,    ALLOCATABLE, DIMENSION(:,:)   :: XM, NRM
    REAL,    ALLOCATABLE, DIMENSION(:)     :: AREA
    INTEGER, ALLOCATABLE, DIMENSION(:)     :: CPan
    REAL,    ALLOCATABLE, DIMENSION(:,:)   :: XN
    INTEGER, ALLOCATABLE, DIMENSION(:,:)   :: PConn
    COMPLEX, ALLOCATABLE, DIMENSION(:,:)   :: Phi     ! (nrow, nprob)
    COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: Vel     ! (3, nrow, nprob)
    REAL,    ALLOCATABLE, DIMENSION(:,:,:) :: Drift   ! (6*Nbody, Nw, Nbeta)

    ! Number of bodies actually present in the force table: 6 components each.
    Nbody = MAX(1, MAXVAL(Results%IndxForce(:,2)))

    INQUIRE(FILE=pv_file, EXIST=exists)
    IF (.NOT. exists) THEN
      WRITE(*,*) '  [skip]  near-field drift force not computed: ', TRIM(pv_file)
      WRITE(*,*) '          is missing (run the solver with the near-field switch on).'
      RETURN
    END IF

    CALL READ_PANEL_VELOCITY(pv_file, nrow, nprob, XM, NRM, AREA, CPan, &
                             hasmesh, XN, PConn, Phi, Vel, okread)
    IF (.NOT. okread) RETURN

    NprobExpected = Results%Nw*(Results%Nbeta+Results%Nradiation)
    IF (nprob /= NprobExpected) THEN
      WRITE(*,'(A,I0,A,I0)') '  [warn]  near-field: file holds ', nprob, &
           ' problems, index.dat expects ', NprobExpected
    END IF

    ALLOCATE(Drift(6*Nbody, Results%Nw, Results%Nbeta))
    CALL COMPUTE_NEARFIELD_DRIFT(Results, RAOs, Env, InpNEMOHCAL, &
                                 nrow, nprob, XM, NRM, AREA, CPan, &
                                 hasmesh, XN, PConn, Phi, Vel, Nbody, Drift)

    CALL WRITE_NEARFIELD_TEC(TRIM(namedir)//'/Nearfield_Force.tec', Drift, Results, &
                             InpNEMOHCAL, Nbody)

    ! Hand the solution over BEFORE the buffers go: the combined writer
    ! (near-field = 2) reuses these numbers instead of re-parsing the .tec.
    IF (PRESENT(DRIFT_OUT)) THEN
      ALLOCATE(DRIFT_OUT(6*Nbody, Results%Nw, Results%Nbeta))
      DRIFT_OUT = Drift
    END IF

    DEALLOCATE(XM, NRM, AREA, CPan, Phi, Vel, Drift)
    IF (ALLOCATED(XN)) DEALLOCATE(XN)
    IF (ALLOCATED(PConn)) DEALLOCATE(PConn)
    CALL DELETE_IF_EXISTS(pv_file)

  END SUBROUTINE COMPUTE_AND_WRITE_NEARFIELD

  !----------------------------------------------------------------------------------
  !  Read the panel-velocity dump written by the solver.
  !
  !  Two layouts are accepted:
  !
  !    * binary  - the current one (Common/MBinary.f90, tag 'PVEL').  The driver
  !                creates the file with WRITE_PANEL_VELOCITY_ALL in Solver/NEMOH.f90,
  !                which documents the payload.  Read here with one statement per
  !                array: 148 MB on the FPU case instead of 577 MB of ASCII and
  !                15 s of formatted conversion.
  !    * ASCII   - what Nemoh <= 1.51 wrote (GEOMETRY / NODES / PANELS blocks and
  !                one record per problem).  Kept so a working directory prepared
  !                by an older solver can still be post-processed.
  !
  !  On a failed read everything allocated so far is released and ok = .FALSE.;
  !  the caller then leaves the other post-processing outputs untouched.
  !----------------------------------------------------------------------------------
  SUBROUTINE READ_PANEL_VELOCITY(pv_file, nrow, nprob, XM, NRM, AREA, CPan, &
                                 hasmesh, XN, PConn, Phi, Vel, ok)

    CHARACTER(LEN=*),     INTENT(IN)  :: pv_file
    INTEGER,              INTENT(OUT) :: nrow, nprob
    REAL,    ALLOCATABLE, INTENT(OUT) :: XM(:,:), NRM(:,:), AREA(:)
    INTEGER, ALLOCATABLE, INTENT(OUT) :: CPan(:)
    LOGICAL,              INTENT(OUT) :: hasmesh
    REAL,    ALLOCATABLE, INTENT(OUT) :: XN(:,:)
    INTEGER, ALLOCATABLE, INTENT(OUT) :: PConn(:,:)
    COMPLEX, ALLOCATABLE, INTENT(OUT) :: Phi(:,:), Vel(:,:,:)
    LOGICAL,              INTENT(OUT) :: ok

    INTEGER :: u, ios, istat, nfmat, ip, i, k, nnod
    CHARACTER(LEN=8) :: tag
    REAL :: g(8), xyz(3), pvr(8)
    COMPLEX, ALLOCATABLE :: VBuf(:)

    ok      = .FALSE.
    hasmesh = .FALSE.
    nrow    = 0
    nprob   = 0
    u       = -1

    CALL BIN_OPEN_READ(pv_file, u, tag, istat)
    IF (istat == BIN_CORRUPT) GOTO 900

    IF (istat == BIN_OK) THEN
      !---------------------------------------------------------------- binary --
      IF (TRIM(tag) /= 'PVEL') THEN
        WRITE(*,'(3A)') '  [skip]  near-field: ', TRIM(pv_file), &
                        ' is not a panel-velocity dump'
        GOTO 900
      END IF

      READ(u,IOSTAT=ios) nrow, nprob, nnod
      IF (ios /= 0 .OR. nrow < 1 .OR. nprob < 1 .OR. nnod < 0) THEN
        WRITE(*,'(3A)') '  [skip]  near-field: unreadable header in ', TRIM(pv_file), ''
        GOTO 900
      END IF

      ALLOCATE(XM(3,nrow), NRM(3,nrow), AREA(nrow), CPan(nrow))
      READ(u,IOSTAT=ios) XM, NRM, AREA
      IF (ios == 0) READ(u,IOSTAT=ios) CPan
      IF (ios /= 0) GOTO 900

      IF (nnod > 0) THEN
        ALLOCATE(XN(3,nnod), PConn(4,nrow))
        READ(u,IOSTAT=ios) XN
        IF (ios == 0) READ(u,IOSTAT=ios) PConn
        IF (ios /= 0) GOTO 900
        hasmesh = .TRUE.
      END IF

      ALLOCATE(Phi(nrow,nprob), Vel(3,nrow,nprob), VBuf(4*nrow))
      DO k = 1, nprob
        READ(u,IOSTAT=ios) VBuf
        IF (ios /= 0) EXIT
        ! Payload layout: phi(1..nrow) first, then one (vx,vy,vz) triplet per
        ! panel - i.e. VBuf(nrow+3*(i-1)+1:...) for panel i, not three separate
        ! component blocks.  The strided sections below unpack exactly that.
        Phi(:,k)   = VBuf(1:nrow)
        Vel(1,:,k) = VBuf(nrow+1:4*nrow:3)
        Vel(2,:,k) = VBuf(nrow+2:4*nrow:3)
        Vel(3,:,k) = VBuf(nrow+3:4*nrow:3)
      END DO
      DEALLOCATE(VBuf)
      IF (ios /= 0) THEN
        WRITE(*,'(3A)') '  [skip]  near-field: truncated dump ', TRIM(pv_file), ''
        GOTO 900
      END IF
      ! A sentinel that is not where it should be means the payload was not what
      ! this reader expects; stopping here is what keeps a truncated file from
      ! turning into NaN in the drift force.
      IF (.NOT. BIN_CHECK_END(u,pv_file)) GOTO 900

      ok = .TRUE.
      GOTO 900
    END IF

    !------------------------------------------------------ legacy ASCII dump --
    OPEN(NEWUNIT=u, FILE=pv_file, ACTION='READ')
    READ(u,*,IOSTAT=ios) nrow, nprob, nfmat
    IF (ios /= 0) THEN
      WRITE(*,*) '  [skip]  near-field: unreadable header in ', TRIM(pv_file)
      GOTO 900
    END IF
    READ(u,*) tag
    IF (TRIM(tag) /= 'GEOMETRY') THEN
      WRITE(*,*) '  [skip]  near-field: GEOMETRY block expected, found "', TRIM(tag), '"'
      GOTO 900
    END IF

    ALLOCATE(XM(3,nrow), NRM(3,nrow), AREA(nrow), CPan(nrow))
    CPan = 1
    DO i = 1, nrow
      IF (nfmat >= 4) THEN
        READ(u,*) g(1:8)
        CPan(i) = NINT(g(8))
      ELSE
        READ(u,*) g(1:7)
      END IF
      XM(1,i)=g(1); XM(2,i)=g(2); XM(3,i)=g(3)
      NRM(1,i)=g(4); NRM(2,i)=g(5); NRM(3,i)=g(6)
      AREA(i)=g(7)
    END DO

    IF (nfmat >= 4) THEN
      ! mesh blocks written by the solver (format 4): nodes and panel
      ! connectivities, image nodes/panels appended for a Y-symmetric mesh.
      READ(u,*) tag
      IF (TRIM(tag) == 'NODES') THEN
        READ(u,*) nnod
        ALLOCATE(XN(3,nnod))
        DO i = 1, nnod
          READ(u,*) xyz(1:3)
          XN(1,i)=xyz(1); XN(2,i)=xyz(2); XN(3,i)=xyz(3)
        END DO
        READ(u,*) tag
        IF (TRIM(tag) == 'PANELS') THEN
          ALLOCATE(PConn(4,nrow))
          DO i = 1, nrow
            READ(u,*) PConn(1,i), PConn(2,i), PConn(3,i), PConn(4,i)
          END DO
          hasmesh = .TRUE.
        END IF
      END IF
      IF (.NOT. hasmesh) THEN
        WRITE(*,*) '  [warn]  near-field: mesh blocks missing/invalid, terms III and I skipped'
      END IF
    END IF

    ALLOCATE(Phi(nrow,nprob), Vel(3,nrow,nprob))
    Phi = CZERO
    Vel = CZERO
    DO k = 1, nprob
      READ(u,*) ip
      IF (ip < 1 .OR. ip > nprob) THEN
        WRITE(*,*) '  [skip]  near-field: bad problem index in ', TRIM(pv_file)
        GOTO 900
      END IF
      DO i = 1, nrow
        READ(u,*) pvr(1:8)
        Phi(i,ip)     = CMPLX(pvr(1), pvr(2))
        Vel(1,i,ip)   = CMPLX(pvr(3), pvr(4))
        Vel(2,i,ip)   = CMPLX(pvr(5), pvr(6))
        Vel(3,i,ip)   = CMPLX(pvr(7), pvr(8))
      END DO
    END DO
    ok = .TRUE.

    !------------------------------------------------------ single exit point --
900 CONTINUE
    ! NEWUNIT returns a negative unit, so "u > 0" would never close anything -
    ! and an open handle is exactly what makes the Windows DELETE below fail.
    IF (u /= -1) CLOSE(u)
    IF (ALLOCATED(VBuf)) DEALLOCATE(VBuf)
    IF (.NOT. ok) THEN
      IF (ALLOCATED(XM))    DEALLOCATE(XM)
      IF (ALLOCATED(NRM))   DEALLOCATE(NRM)
      IF (ALLOCATED(AREA))  DEALLOCATE(AREA)
      IF (ALLOCATED(CPan))  DEALLOCATE(CPan)
      IF (ALLOCATED(XN))    DEALLOCATE(XN)
      IF (ALLOCATED(PConn)) DEALLOCATE(PConn)
      IF (ALLOCATED(Phi))   DEALLOCATE(Phi)
      IF (ALLOCATED(Vel))   DEALLOCATE(Vel)
    END IF

  END SUBROUTINE READ_PANEL_VELOCITY

  !----------------------------------------------------------------------------------
  !  Pressure integration for every (frequency, heading).
  !
  !  Total first-order field of the actual wave (unit incident amplitude):
  !    phi = phi_inc + phi_D + sum_j (i w X_j) phi_Rj
  !  The BEM diffraction solution is the SCATTERING potential only (its boundary
  !  condition is -d(phi_inc)/dn), so the incident wave has to be added explicitly.
  !----------------------------------------------------------------------------------
  SUBROUTINE COMPUTE_NEARFIELD_DRIFT(Results, RAOs, Env, InpNEMOHCAL, nrow, nprob, &
                                     XM, NRM, AREA, CPan, hasmesh, XN, PConn, &
                                     Phi, Vel, Nbody, Drift)

    TYPE(TResults),      INTENT(IN)  :: Results
    TYPE(TEnvironment),  INTENT(IN)  :: Env
    TYPE(TNemCal),       INTENT(IN)  :: InpNEMOHCAL
    INTEGER,             INTENT(IN)  :: nrow, nprob, Nbody
    COMPLEX, DIMENSION(Results%Nradiation,Results%Nw,Results%Nbeta), INTENT(IN) :: RAOs
    REAL,    DIMENSION(3,nrow),      INTENT(IN)  :: XM, NRM
    REAL,    DIMENSION(nrow),        INTENT(IN)  :: AREA
    INTEGER, DIMENSION(nrow),        INTENT(IN)  :: CPan
    LOGICAL,                         INTENT(IN)  :: hasmesh
    REAL,    DIMENSION(:,:),         INTENT(IN)  :: XN        ! (3, nnod)
    INTEGER, DIMENSION(:,:),         INTENT(IN)  :: PConn     ! (4, nrow)
    COMPLEX, DIMENSION(nrow,nprob),  INTENT(IN)  :: Phi
    COMPLEX, DIMENSION(3,nrow,nprob),INTENT(IN)  :: Vel
    REAL,    DIMENSION(6*Nbody,Results%Nw,Results%Nbeta), INTENT(OUT) :: Drift

    INTEGER :: iw, ib, j, p, ipD, ipR, m, nwseg, e, n1, n2, b
    INTEGER :: eq, eq2, g
    REAL    :: w, rho, k, beta, tol, dl, nhn, fz, pR, p3r, pR2, p3t, p3v
    REAL    :: xa, ya, xb, yb
    REAL    :: tg, wxp, wyp, du, s1, s2, s3, al2, al3, sl, w1, w2, w3, al_min
    REAL,    DIMENSION(3)   :: c1, c2, c3, uh, mid1, mid2
    INTEGER                 :: wlparm, lgp, ios
    CHARACTER(LEN=256)      :: env_parm
    COMPLEX, DIMENSION(3)   :: gt, rvec, rvecT, rvecR
    COMPLEX                 :: phit, xjw, zeta, dz, phid
    REAL,    DIMENSION(3)   :: dr
    REAL,    DIMENSION(3)   :: FvII, FvIII, FvIIIt, FvIIIr  ! term II / III split (diagnostic)
    LOGICAL                 :: do_split
    INTEGER                 :: u_split
    CHARACTER(LEN=256)      :: env_split
    REAL,    DIMENSION(3)   :: refM        ! moment reference point of one body
    REAL    :: Fxt, Fyt, Fzt
    ! ---- correction term  +<alpha x F1>  (rotated normal, WAMIT eq. 12.44 N = n + alpha x n)
    COMPLEX, DIMENSION(3)   :: accP, F1h, alphav
    REAL,    DIMENSION(3)   :: Falpha, FalphaF, Malpha
    LOGICAL                 :: do_alpha, do_alpha_dump, do_alpha_mom
    INTEGER                 :: alpha_mode, u_alpha, u_alpha2, i1, k1
    CHARACTER(LEN=256)      :: env_alpha, env_alpha_mom
    REAL,    ALLOCATABLE, DIMENSION(:,:) :: dirdof      ! (3, Nrd)
    REAL,    ALLOCATABLE, DIMENSION(:,:) :: axisdof     ! (3, Nrd)
    INTEGER, ALLOCATABLE, DIMENSION(:)   :: casedof     ! 1 = translation, 2 = rotation
    INTEGER, ALLOCATABLE, DIMENSION(:)   :: bodydof
    ! ---- per-body accumulators -------------------------------------------------
    REAL,    ALLOCATABLE, DIMENSION(:,:) :: Fbody, Mbody, FIbody
    COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: accPbody, alphavb
    COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: accTbody   ! (3,3,Nbody) Int phi r_k n_i dS
    COMPLEX, ALLOCATABLE, DIMENSION(:)     :: accS0body  ! Int phi (r.n) dS
    REAL,    ALLOCATABLE, DIMENSION(:,:) :: refBody     ! (3, Nbody)
    LOGICAL, ALLOCATABLE, DIMENSION(:)   :: hasRefBody
    REAL,    ALLOCATABLE, DIMENSION(:)   :: wlx, wly, wldl, wlnx, wlny, wlnz
    INTEGER, ALLOCATABLE, DIMENSION(:)   :: wlp
    INTEGER, ALLOCATABLE, DIMENSION(:)   :: wln1, wln2, wle, wlq1, wlq2
    INTEGER, ALLOCATABLE, DIMENSION(:,:) :: wlmod       ! (2,nwseg): 0=exp(-kz) 1=linear 2=quadratic
    REAL,    ALLOCATABLE, DIMENSION(:,:,:) :: wlw      ! (3,2,nwseg): Lagrange weights
    ! ---- diagnostic: NEMOH_NF_WLDIAG=1 dumps the per-segment waterline budget
    LOGICAL                 :: do_wldiag
    INTEGER                 :: u_wl
    REAL                    :: wlz2
    REAL, DIMENSION(3)      :: wlF
    CHARACTER(LEN=256)      :: env_wl

    rho   = Env%rho
    Drift = 0.

    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_NF_WLDIAG', env_wl)
    do_wldiag = LEN_TRIM(env_wl) > 0
    IF (do_wldiag) THEN
      OPEN(NEWUNIT=u_wl, FILE='nf_wldiag.dat', STATUS='REPLACE', ACTION='WRITE')
      WRITE(u_wl,'(A)') '# w beta seg x y dl nx ny nz zeta2 FIx FIy FIz'
    END IF

    ! ---- waterline-chain POSITION PARAMETER of the term-I extrapolation ---------
    !  0 (default) : s_i = projection of (P - c_i) on the chord direction uh.
    !                This is the 1.70-1.73 behaviour and is kept bit-identical.
    !  1           : s_i = the WALL-TANGENTIAL polyline arc length
    !                P -> c1 -> mid(shared edge) -> c2 -> mid(shared edge) -> c3,
    !                i.e. the distance measured ALONG THE HULL SURFACE instead of
    !                along a straight chord that leaves the wall on flared sections.
    !                The chord projection under-estimates the wall distance by
    !                ~9% (median) on MPV, ~8-10% on SEMI/CFPSO, so the quadratic
    !                Lagrange formula was being fed a distorted abscissa.
    !  The incident wave is unaffected (it is evaluated exactly at the point).
    !  NB: GET_ENVIRONMENT_VARIABLE leaves VALUE undefined when the variable does
    !      not exist -- the returned LENGTH is the only reliable "is it set" test
    !      (LEN_TRIM on the undefined VALUE can read leftover storage).
    !  Option bits:
    !    1 = wall-tangential ARC LENGTH as the chain abscissa  (DEFAULT 1.74+)
    !    2 = relax the collinearity gate al>=0.7 to al>=0
    !  so 0 = legacy chord abscissa (1.73 behaviour), 1 = arc,
    !     2 = relaxed gate on the chord abscissa, 3 = arc + relaxed gate.
    !  !! DO NOT USE bit 2, i.e. NEMOH_NF_WLPARM = 2 or 3. !!
    !  Offline the relaxed gate looks harmless (MPV quadratic coverage goes
    !  68% -> 100% and max|w| only 2.51 -> 3.43 < 4), but MEASURED it degrades
    !  near/AQWA Fx from 2.684% to 5.367% and near/far Fx from 3.285% to
    !  6.382%.  A small weight magnitude does NOT imply the extrapolation
    !  direction is right: the al gate carries physical meaning.  Bit 2 is
    !  kept only for diagnostics.
    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_NF_WLPARM', env_parm, lgp)
    wlparm = 1
    IF (lgp > 0) THEN
      READ(env_parm(1:lgp),*,IOSTAT=ios) wlparm
      IF (ios /= 0) wlparm = 1
      IF (wlparm < 0 .OR. wlparm > 3) wlparm = 1
    END IF
    al_min = 0.7
    IF (IAND(wlparm,2) /= 0) al_min = -1.0

    ! ---- diagnostic: split of the near-field force into pressure term II and
    !      term III (enabled by setting any value in NEMOH_NF_SPLIT).  Off by
    !      default; writes ./nf_split.dat in the working directory.
    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_NF_SPLIT', env_split)
    do_split = LEN_TRIM(env_split) > 0
    IF (do_split) THEN
      OPEN(NEWUNIT=u_split, FILE='nf_split.dat', STATUS='REPLACE', ACTION='WRITE')
      WRITE(u_split,'(A)') '# w beta   Fx_II  Fx_III   Fy_II  Fy_III   Fz_II  Fz_III' // &
                           '   Fz_III_trans  Fz_III_rot'
    END IF

    ! ---- second-order correction from the ROTATED NORMAL -------------------------
    !   The first-order pressure acts on the instantaneous wetted surface, whose
    !   normal is N = n + alpha x n (WAMIT eq. 12.44).  Integrating the first-order
    !   pressure over that rotated normal leaves the mean term
    !        F_alpha = < alpha(t) x F1(t) > = 1/2 Re( alpha^ x F1^* )
    !   with F1 = -i rho w Int phi n dS the first-order DYNAMIC pressure force (the
    !   hydrostatic part of the first-order force comes from the change of the
    !   wetted surface, not from the pressure acting on S0, so it does not belong
    !   here).  The classical NEMOH near-field formulation uses the mean normal n
    !   only and misses this term.
    !
    !   It is the rotation-induced partner of the translation-induced term that is
    !   already contained in term III.  Its own companion, p^(1) (d . grad) n, needs
    !   the surface curvature and is NOT evaluated by this code, so the term cannot
    !   be used as a whole: which components are retainable is decided by the phase
    !   structure of the products (verified on MPV)
    !
    !     Fz  = alpha_x F1y - alpha_y F1x : both factors are HORIZONTAL.  In the
    !         long-wave limit the horizontal first-order force is inertia dominated
    !         and follows the wave while the rotation lags it, so the product is
    !         coherent: cos(dphi) = 0.9996 at T = 30 s.  The term carries 99.96% of
    !         the product and it is what brings Fz from 7.7% to 1.0% of the AQWA
    !         value.  KEPT.
    !     Fx  = alpha_y F1z - alpha_z F1y,  Fy = alpha_z F1x - alpha_x F1z : the
    !         VERTICAL first-order force times a horizontal rotation.  In the same
    !         limit the pair is exactly orthogonal (cos(dphi) = -0.0016 at T = 30 s)
    !         so the term carries no mean force at all, and at short waves, where the
    !         orthogonality is lost, it only amplifies discretisation noise.  On MPV
    !         (9 headings) including it degrades Fx from 3.6% to 7.9% MAE and Fy from
    !         8.2% to 17.9% in 9/9 headings, and it breaks the horizontal momentum
    !         balance against the far field (Fx 2.9-10.4% -> 8.0-21.7%, Fy 8.5-10.6%
    !         -> 35.8-38.7%).  Unlike Fz, the horizontal drift force has an exact
    !         independent reference - the far-field momentum flux - and that
    !         reference rejects the term.  DROPPED by default.
    !
    !   alpha_mode : 0 = no correction, 1 = vertical component only (default),
    !                2 = all three components (behaviour of the 1.7x series)
    !   NEMOH_NF_ALPHA = 0 (off) | 1 (default) | 2 (default + diagnostic dump)
    !                  | 3 (legacy all) | 4 (legacy all + diagnostic dump)
    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_NF_ALPHA', env_alpha)
    alpha_mode    = 1
    do_alpha_dump = .FALSE.
    IF (LEN_TRIM(env_alpha) > 0) THEN
      SELECT CASE (TRIM(ADJUSTL(env_alpha)))
      CASE ('0')
        alpha_mode = 0
      CASE ('3')
        alpha_mode = 2
      CASE ('4')
        alpha_mode = 2 ; do_alpha_dump = .TRUE.
      CASE ('2')
        do_alpha_dump = .TRUE.
      CASE DEFAULT
        alpha_mode = 1
      END SELECT
    END IF
    do_alpha = (alpha_mode > 0)
    ! ---- companion of the force term on the MOMENT side -------------------------
    !   The same rotated normal also changes the moment arm product r x N:
    !        M_alpha = -Int p^(1) [ alpha (r.n) - n (r.alpha) ] dS
    !   which the force term <alpha x F1> does NOT replace (that one is purely a
    !   force).  Without it the retained F_alpha acts, in the moment equation, as if
    !   it were applied at the reference point instead of on the hull.  Off by
    !   default, enabled with NEMOH_NF_ALPHA_MOM=1 (see the validation note).
    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_NF_ALPHA_MOM', env_alpha_mom)
    do_alpha_mom = .FALSE.
    IF (LEN_TRIM(env_alpha_mom) > 0) &
      do_alpha_mom = .NOT. (TRIM(ADJUSTL(env_alpha_mom)) == '0')
    do_alpha_mom = do_alpha_mom .AND. do_alpha
    IF (do_alpha_dump) THEN
      OPEN(NEWUNIT=u_alpha, FILE='nf_alpha_diag.dat', STATUS='REPLACE', ACTION='WRITE')
      WRITE(u_alpha,'(A)') '# w beta  F1x_re F1x_im F1y_re F1y_im F1z_re F1z_im' // &
                           '  ax_re ax_im ay_re ay_im az_re az_im  Fa_x Fa_y Fa_z' // &
                           '  Fret_x Fret_y Fret_z'
    END IF

    ! ---- degrees of freedom: direction and rotation axis of every RAO index -------
    ALLOCATE(dirdof(3,Results%Nradiation), axisdof(3,Results%Nradiation))
    ALLOCATE(casedof(Results%Nradiation), bodydof(Results%Nradiation))
    CALL SETUP_DOF_GEOMETRY(InpNEMOHCAL, Results%Nradiation, &
                            casedof, dirdof, axisdof, bodydof)

    ! ---- per-body accumulators ---------------------------------------------------
    ALLOCATE(Fbody(3,Nbody), Mbody(3,Nbody), FIbody(6,Nbody))
    ALLOCATE(accPbody(3,Nbody), alphavb(3,Nbody))
    ALLOCATE(accTbody(3,3,Nbody), accS0body(Nbody))
    ALLOCATE(refBody(3,Nbody), hasRefBody(Nbody))
    Fbody = 0. ; Mbody = 0. ; FIbody = 0. ; accPbody = (0.,0.) ; alphavb = (0.,0.)
    accTbody = (0.,0.) ; accS0body = (0.,0.)

    ! ---- moment reference point, ONE PER BODY -----------------------------------
    ! Every term below (pressure, waterline) is integrated about the MESH ORIGIN
    ! (z = 0).  The rotational DOFs declared in Nemoh.cal (force cases 4-6) - and
    ! therefore the radiation/diffraction moments and any RAO-based post-processing
    ! - are taken about the point written on those lines (the COG).  The two differ
    ! by r_ref x F, which is NOT negligible: for the FPU it is 0.5*Fx on My and
    ! -0.5*Fy on Mx, i.e. up to ~30 % of My around T=4 s.
    ! The moments of body b are therefore shifted to ITS OWN reference point
    ! (M_C = M_O - r_ref x F), so that every 6-component block of
    ! Nearfield_Force.tec is directly comparable with AQWA (which reports drift
    ! moments about the COG) and with Mx/My of the first-order force files.
    refBody    = 0.
    hasRefBody = .FALSE.
    DO j = 1, Results%Nradiation
      IF (casedof(j) /= 2) CYCLE
      b = bodydof(j)
      IF (b < 1 .OR. b > Nbody) CYCLE
      IF (hasRefBody(b)) CYCLE
      refBody(:,b)  = axisdof(:,j)
      hasRefBody(b) = .TRUE.
    END DO
    DO b = 1, Nbody
      IF (hasRefBody(b) .AND. SUM(ABS(refBody(:,b))) < 1.E-9) hasRefBody(b) = .FALSE.
    END DO

    ! ---- diagnostic (NEMOH_NF_ALPHA=2): DOF geometry and normal sums -----------
    IF (do_alpha_dump) THEN
      OPEN(NEWUNIT=u_alpha2, FILE='nf_dof_diag.dat', STATUS='REPLACE', ACTION='WRITE')
      WRITE(u_alpha2,'(A,I3,A,I3,A,I3)') ' number of wetted panels below z=0 :', &
            COUNT(XM(3,1:nrow) < 0.), ' of', nrow, '   Nbody =', Nbody
      c1 = 0.
      DO p = 1, nrow
        IF (XM(3,p) >= 0.) CYCLE
        c1(1:3) = c1(1:3) + NRM(1:3,p)*AREA(p)
      END DO
      WRITE(u_alpha2,'(A,3ES15.6)') ' sum n*A over wetted panels =', c1(1:3)
      WRITE(u_alpha2,'(A)') ' dof  case body    dir(1:3)              axis(1:3)'
      DO j = 1, Results%Nradiation
        WRITE(u_alpha2,'(A,I3,A,I3,A,I3,3F9.4,A,3F9.4)') ' dof', j, ' case', casedof(j), &
             ' body', bodydof(j), dirdof(1:3,j), '  axis', axisdof(1:3,j)
      END DO
      CLOSE(u_alpha2)
    END IF

    ! ---- waterline segments (edge with both nodes on the free surface) ------------
    nwseg = 0
    IF (hasmesh) THEN
      tol = 1.E-4
      DO p = 1, nrow
        DO e = 1, 4
          n1 = PConn(e,p)
          n2 = PConn(MOD(e,4)+1,p)
          IF (ABS(XN(3,n1)) < tol .AND. ABS(XN(3,n2)) < tol) THEN
            xa = XN(1,n1); ya = XN(2,n1)
            xb = XN(1,n2); yb = XN(2,n2)
            dl = SQRT((xb-xa)**2 + (yb-ya)**2)
            IF (dl > 1.E-6) nwseg = nwseg + 1
          END IF
        END DO
      END DO
    END IF
    ALLOCATE(wlx(MAX(nwseg,1)), wly(MAX(nwseg,1)), wldl(MAX(nwseg,1)))
    ALLOCATE(wlnx(MAX(nwseg,1)), wlny(MAX(nwseg,1)), wlnz(MAX(nwseg,1)), wlp(MAX(nwseg,1)))
    ALLOCATE(wln1(MAX(nwseg,1)), wln2(MAX(nwseg,1)), wle(MAX(nwseg,1)))
    ALLOCATE(wlq1(MAX(nwseg,1)), wlq2(MAX(nwseg,1)))
    ALLOCATE(wlmod(2,MAX(nwseg,1)), wlw(3,2,MAX(nwseg,1)))
    nwseg = 0
    IF (hasmesh) THEN
      DO p = 1, nrow
        ! 2-D (horizontal) unit normal of the owning panel
        nhn = SQRT(NRM(1,p)**2 + NRM(2,p)**2)
        IF (nhn < 0.1) CYCLE      ! nearly horizontal panel: no waterline edge
        DO e = 1, 4
          n1 = PConn(e,p)
          n2 = PConn(MOD(e,4)+1,p)
          IF (ABS(XN(3,n1)) < tol .AND. ABS(XN(3,n2)) < tol) THEN
            xa = XN(1,n1); ya = XN(2,n1)
            xb = XN(1,n2); yb = XN(2,n2)
            dl = SQRT((xb-xa)**2 + (yb-ya)**2)
            IF (dl > 1.E-6) THEN
              nwseg    = nwseg + 1
              wlx(nwseg)    = 0.5*(xa+xb)
              wly(nwseg)    = 0.5*(ya+yb)
              wldl(nwseg)   = dl
              wlnx(nwseg)   = NRM(1,p)
              wlny(nwseg)   = NRM(2,p)
              wlnz(nwseg)   = NRM(3,p)
              wlp(nwseg)    = p
              wln1(nwseg)   = n1
              wln2(nwseg)   = n2
              wle(nwseg)    = e
            END IF
          END IF
        END DO
      END DO
    END IF

    ! ---- panel chain below each waterline edge + surface-extrapolation weights ---
    !  For every waterline edge the owning panel p and the (up to) two panels
    !  below it (sharing its bottom edge, then the next one) form a chain used to
    !  extrapolate the disturbance potential to the free surface ALONG THE HULL
    !  SURFACE (quadratic / linear Lagrange).  Weights are geometry-only and are
    !  computed once for the two Gauss points of each edge.  Degenerate chains
    !  (non-monotone, skewed, or extrapolation weights too large) fall back to
    !  the panel-centre exp(-k z) scheme (wlmod = 0).
    wlq1  = 0
    wlq2  = 0
    wlmod = 0
    wlw   = 0.
    DO m = 1, nwseg
      p = wlp(m)
      e = wle(m)
      CALL FIND_EDGE_NEIGHBOUR(PConn, nrow, p, MOD(e+1,4)+1, wlq1(m), eq)
      IF (wlq1(m) > 0) THEN
        CALL FIND_EDGE_NEIGHBOUR(PConn, nrow, wlq1(m), MOD(eq+1,4)+1, wlq2(m), eq2)
      END IF
      DO g = 1, 2
        tg  = MERGE(0.2113248654E0, 0.7886751346E0, g == 1)
        wxp = XN(1,wln1(m)) + tg*(XN(1,wln2(m))-XN(1,wln1(m)))
        wyp = XN(2,wln1(m)) + tg*(XN(2,wln2(m))-XN(2,wln1(m)))
        c1(:) = XM(:,p)
        uh(:) = (/wxp, wyp, 0./) - c1(:)
        du = SQRT(SUM(uh**2))
        IF (du < 1.E-9) CYCLE
        uh = uh/du
        s1 = du
        IF (wlq1(m) <= 0) CYCLE
        c2(:) = XM(:,wlq1(m))
        s2 = SUM(((/wxp, wyp, 0./)-c2(:))*uh)
        sl = SQRT(SUM((c2-c1)**2))
        al2 = -SUM((c2-c1)*uh)/(sl+1.E-12)
        IF (IAND(wlparm,1) /= 0) THEN
          ! arc length ALONG THE WALL: the shared edge between p and q1 is a
          ! point of the hull surface, so P -> c1 -> mid -> c2 follows the wall
          mid1(:) = 0.5*( XN(:,PConn(eq ,wlq1(m))) &
                        + XN(:,PConn(MOD(eq ,4)+1,wlq1(m))) )
          s2 = s1 + SQRT(SUM((c1-mid1)**2)) + SQRT(SUM((c2-mid1)**2))
        END IF
        IF (s2 <= s1+1.E-6 .OR. al2 < al_min) CYCLE
        sl = s2 - s1
        wlmod(g,m) = 1
        wlw(1,g,m) =  s2/sl
        wlw(2,g,m) = -s1/sl
        IF (wlq2(m) <= 0) CYCLE
        c3(:) = XM(:,wlq2(m))
        s3 = SUM(((/wxp, wyp, 0./)-c3(:))*uh)
        sl = SQRT(SUM((c3-c2)**2))
        al3 = -SUM((c3-c2)*uh)/(sl+1.E-12)
        IF (IAND(wlparm,1) /= 0) THEN
          mid2(:) = 0.5*( XN(:,PConn(eq2,wlq2(m))) &
                        + XN(:,PConn(MOD(eq2,4)+1,wlq2(m))) )
          s3 = s2 + SQRT(SUM((c2-mid2)**2)) + SQRT(SUM((c3-mid2)**2))
        END IF
        IF (s3 <= s2+1.E-6 .OR. al3 < al_min) CYCLE
        w1 = s2*s3/((s2-s1)*(s3-s1))
        w2 = s1*s3/((s1-s2)*(s3-s2))
        w3 = s1*s2/((s1-s3)*(s2-s3))
        IF (ABS(w2) < 4. .AND. ABS(w3) < 4. .AND. w1 < 4.) THEN
          wlmod(g,m) = 2
          wlw(1,g,m) = w1
          wlw(2,g,m) = w2
          wlw(3,g,m) = w3
        END IF
      END DO
    END DO

    DO iw = 1, Results%Nw
      w = Results%w(iw)
      k = Fun_inverseDispersion(w, Env%depth, Env%g)
      DO ib = 1, Results%Nbeta

        ! Results%beta is stored in radians (same convention as MPP_FarField)
        beta = Results%beta(ib)

        ipD = (iw-1)*(Results%Nbeta+Results%Nradiation) + ib

        Fbody  = 0.
        Mbody  = 0.
        FIbody = 0.
        FvII = 0.
        FvIII = 0.
        FvIIIt = 0.
        FvIIIr = 0.
        accPbody = (0.,0.)
        alphavb  = (0.,0.)
        accTbody = (0.,0.)
        accS0body = (0.,0.)

        ! rigid-body rotation vector alpha of this (iw, ib) problem, PER BODY:
        ! mixing the rotations of two bodies into a single vector would apply
        ! body 2's rotation to body 1's first-order force.
        IF (do_alpha) THEN
          DO j = 1, Results%Nradiation
            IF (casedof(j) /= 1) THEN
              b = bodydof(j)
              IF (b >= 1 .AND. b <= Nbody) &
                alphavb(1:3,b) = alphavb(1:3,b) + RAOs(j,iw,ib)*dirdof(1:3,j)
            END IF
          END DO
        END IF

        DO p = 1, nrow

          ! Lid panels (above the still water level) carry no pressure.
          IF (XM(3,p) >= 0.) CYCLE

          ! Body this panel belongs to: every panel contributes to its OWN body,
          ! so the 6 components of each body come out separately.
          b = CPan(p)
          IF (b < 1 .OR. b > Nbody) b = 1

          ! ---- total first-order potential and velocity at this panel.
          phit = Phi(p, ipD) + INCIDENT_POT(k, beta, Env%depth, Env%g, w, XM(:,p))
          gt   = Vel(:, p, ipD) + INCIDENT_VEL(k, beta, Env%depth, Env%g, w, XM(:,p))

          ! ---- rigid-body displacement of this panel (term III), and the
          !      -i w X_j factor of the radiation contributions (unit-velocity
          !      normalisation of the radiation potentials; harmonic time
          !      convention exp(-i w t), velocity amplitude = -i w X).
          !
          !      ALL radiation potentials contribute to the potential and the
          !      velocity at this panel: the motion of body 2 also radiates onto
          !      body 1.  Only the RIGID-BODY DISPLACEMENT (rvec, term III) and
          !      the rotation vector alpha are per body - a panel of body 1 is
          !      not displaced by body 2's motion.
          rvec(:) = CZERO
          rvecT(:) = CZERO
          rvecR(:) = CZERO
          DO j = 1, Results%Nradiation
            xjw = -II*w*RAOs(j, iw, ib)
            ipR = (iw-1)*(Results%Nbeta+Results%Nradiation) + Results%Nbeta + j
            phit = phit + xjw*Phi(p, ipR)
            gt   = gt   + xjw*Vel(:, p, ipR)
            IF (bodydof(j) /= CPan(p)) CYCLE
            IF (casedof(j) == 1) THEN
              rvec(1:3) = rvec(1:3) + RAOs(j,iw,ib)*dirdof(1:3,j)
              rvecT(1:3) = rvecT(1:3) + RAOs(j,iw,ib)*dirdof(1:3,j)
            ELSE
              dr = dirdof(1:3,j)
              rvec(1) = rvec(1) + RAOs(j,iw,ib)* &
                        ( dr(2)*(XM(3,p)-axisdof(3,j)) - dr(3)*(XM(2,p)-axisdof(2,j)) )
              rvec(2) = rvec(2) + RAOs(j,iw,ib)* &
                        ( dr(3)*(XM(1,p)-axisdof(1,j)) - dr(1)*(XM(3,p)-axisdof(3,j)) )
              rvec(3) = rvec(3) + RAOs(j,iw,ib)* &
                        ( dr(1)*(XM(2,p)-axisdof(2,j)) - dr(2)*(XM(1,p)-axisdof(1,j)) )
              rvecR(1) = rvecR(1) + RAOs(j,iw,ib)* &
                        ( dr(2)*(XM(3,p)-axisdof(3,j)) - dr(3)*(XM(2,p)-axisdof(2,j)) )
              rvecR(2) = rvecR(2) + RAOs(j,iw,ib)* &
                        ( dr(3)*(XM(1,p)-axisdof(1,j)) - dr(1)*(XM(3,p)-axisdof(3,j)) )
              rvecR(3) = rvecR(3) + RAOs(j,iw,ib)* &
                        ( dr(1)*(XM(2,p)-axisdof(2,j)) - dr(2)*(XM(1,p)-axisdof(1,j)) )
            END IF
          END DO

          ! ---- first-order dynamic pressure force, for the alpha x F1 correction
          IF (do_alpha) THEN
            accPbody(1:3,b) = accPbody(1:3,b) + phit*NRM(1:3,p)*AREA(p)
            IF (do_alpha_mom) THEN
              accS0body(b) = accS0body(b) + phit*( XM(1,p)*NRM(1,p) + XM(2,p)*NRM(2,p) &
                                                 + XM(3,p)*NRM(3,p) )*AREA(p)
              DO i1 = 1, 3
                DO k1 = 1, 3
                  accTbody(k1,i1,b) = accTbody(k1,i1,b) + phit*XM(k1,p)*NRM(i1,p)*AREA(p)
                END DO
              END DO
            END IF
          END IF

          ! ---- term II : <p2> = -1/4 rho |grad phi|^2
          ! ---- term III: <p3> = +1/2 rho w Im( d . grad(phi)* )
          p3r = 0.5*rho*w*AIMAG( rvec(1)*CONJG(gt(1)) &
                               + rvec(2)*CONJG(gt(2)) &
                               + rvec(3)*CONJG(gt(3)) )
          pR2 = -0.25*rho*REAL(SUM(ABS(gt)**2))
          pR  = pR2 + p3r
          IF (do_split) THEN
            p3t = 0.5*rho*w*AIMAG( rvecT(1)*CONJG(gt(1)) &
                                 + rvecT(2)*CONJG(gt(2)) &
                                 + rvecT(3)*CONJG(gt(3)) )
            p3v = 0.5*rho*w*AIMAG( rvecR(1)*CONJG(gt(1)) &
                                 + rvecR(2)*CONJG(gt(2)) &
                                 + rvecR(3)*CONJG(gt(3)) )
            FvII(1:3)  = FvII(1:3)  - pR2*NRM(1:3,p)*AREA(p)
            FvIII(1:3) = FvIII(1:3) - p3r*NRM(1:3,p)*AREA(p)
            FvIIIt(1:3) = FvIIIt(1:3) - p3t*NRM(1:3,p)*AREA(p)
            FvIIIr(1:3) = FvIIIr(1:3) - p3v*NRM(1:3,p)*AREA(p)
          END IF

          ! ---- accumulate force and moment on the mean wetted surface, PER BODY
          !      F = - Int p n dS   (n points into the fluid)
          Fbody(1,b) = Fbody(1,b) - pR*NRM(1,p)*AREA(p)
          Fbody(2,b) = Fbody(2,b) - pR*NRM(2,p)*AREA(p)
          Fbody(3,b) = Fbody(3,b) - pR*NRM(3,p)*AREA(p)

          Mbody(1,b) = Mbody(1,b) - pR*AREA(p)*( XM(2,p)*NRM(3,p) - XM(3,p)*NRM(2,p) )
          Mbody(2,b) = Mbody(2,b) - pR*AREA(p)*( XM(3,p)*NRM(1,p) - XM(1,p)*NRM(3,p) )
          Mbody(3,b) = Mbody(3,b) - pR*AREA(p)*( XM(1,p)*NRM(2,p) - XM(2,p)*NRM(1,p) )

        END DO

        ! ---- term I : waterline, F_I = -1/4 rho g Int |zeta_r|^2 n dl --------------
        !  v2: the DISTURBANCE potential (diffraction + radiation) is extrapolated
        !  to the free surface ALONG THE HULL SURFACE with a quadratic (3 panels)
        !  or linear (2 panels) Lagrange formula on the panel chain below the
        !  waterline edge; the incident wave is evaluated exactly at the
        !  integration point.  2-point Gauss quadrature along every edge.
        !  Degenerate chains fall back to the panel-centre exp(-k z) scheme.
        !  (The incident part of the old scheme was already exact:
        !   exp(k zc)*exp(-k zc) = 1; the gain concerns the disturbance part,
        !  whose panel centre is offset from the waterline point both vertically
        !  and horizontally - decisive on flared hull sections.)
        DO m = 1, nwseg
          p = wlp(m)
          IF (XM(3,p) >= 0.) CYCLE
          b = CPan(p)
          IF (b < 1 .OR. b > Nbody) b = 1
          n1 = wln1(m)
          n2 = wln2(m)
          wlz2 = 0.
          wlF  = 0.
          DO g = 1, 2
            tg  = MERGE(0.2113248654E0, 0.7886751346E0, g == 1)
            wxp = XN(1,n1) + tg*(XN(1,n2)-XN(1,n1))
            wyp = XN(2,n1) + tg*(XN(2,n2)-XN(2,n1))
            SELECT CASE (wlmod(g,m))
            CASE (2)
              phid = wlw(1,g,m)*PANEL_PHI(p)   + wlw(2,g,m)*PANEL_PHI(wlq1(m)) &
                   + wlw(3,g,m)*PANEL_PHI(wlq2(m))
            CASE (1)
              phid = wlw(1,g,m)*PANEL_PHI(p)   + wlw(2,g,m)*PANEL_PHI(wlq1(m))
            CASE DEFAULT
              IF (Env%depth <= 0. .OR. k*Env%depth >= 20.) THEN
                fz = EXP(-k*XM(3,p))
              ELSE
                fz = COSH(k*Env%depth)/COSH(k*(XM(3,p)+Env%depth))
              END IF
              phid = fz*PANEL_PHI(p)
            END SELECT
            phit = phid + INCIDENT_POT(k, beta, Env%depth, Env%g, w, (/wxp, wyp, 0./))
            ! vertical rigid-body displacement at the integration point
            dz = CZERO
            DO j = 1, Results%Nradiation
              IF (bodydof(j) /= CPan(p)) CYCLE
              IF (casedof(j) == 1) THEN
                dz = dz + RAOs(j,iw,ib)*dirdof(3,j)
              ELSE
                dr = dirdof(1:3,j)
                dz = dz + RAOs(j,iw,ib)* &
                     ( dr(1)*(wyp-axisdof(2,j)) - dr(2)*(wxp-axisdof(1,j)) )
              END IF
            END DO
            zeta = (II*w/Env%g)*phit - dz
            pR   = 0.25*rho*Env%g*REAL(zeta*CONJG(zeta))
            ! dF = -pR * n dl with the FULL 3-D unit normal of the hull at the
            ! waterline (n_z /= 0 on flared sections -> vertical force and its
            ! moments about the COG-level origin via r x F with r=(x,y,0)):
            !   Mx = y*Fz - z*Fy = y*Fz,   My = z*Fx - x*Fz = -x*Fz
            FIbody(1,b) = FIbody(1,b) - 0.5*pR*wlnx(m)*wldl(m)
            FIbody(2,b) = FIbody(2,b) - 0.5*pR*wlny(m)*wldl(m)
            FIbody(3,b) = FIbody(3,b) - 0.5*pR*wlnz(m)*wldl(m)
            FIbody(4,b) = FIbody(4,b) - 0.5*pR*wyp*wlnz(m)*wldl(m)
            FIbody(5,b) = FIbody(5,b) + 0.5*pR*wxp*wlnz(m)*wldl(m)
            FIbody(6,b) = FIbody(6,b) - 0.5*pR*(wxp*wlny(m) - wyp*wlnx(m))*wldl(m)
            IF (do_wldiag) THEN
              wlz2    = wlz2 + 0.5*REAL(zeta*CONJG(zeta))
              wlF(1)  = wlF(1) - 0.5*pR*wlnx(m)*wldl(m)
              wlF(2)  = wlF(2) - 0.5*pR*wlny(m)*wldl(m)
              wlF(3)  = wlF(3) - 0.5*pR*wlnz(m)*wldl(m)
            END IF
          END DO
          IF (do_wldiag) WRITE(u_wl,'(2I5,I6,10ES14.6)') iw, ib, m, wlx(m), wly(m), &
               wldl(m), wlnx(m), wlny(m), wlnz(m), wlz2, wlF(1), wlF(2), wlF(3)
        END DO

        ! ---- F_alpha = < alpha x F1 >  (rotated normal, see declaration block),
        !      one correction per body: it only mixes that body's rotation with
        !      that body's own first-order force.
        IF (do_alpha) THEN
          DO b = 1, Nbody
            F1h = -II*rho*w*accPbody(1:3,b)
            FalphaF(1) = 0.5*REAL( alphavb(2,b)*CONJG(F1h(3)) - alphavb(3,b)*CONJG(F1h(2)) )
            FalphaF(2) = 0.5*REAL( alphavb(3,b)*CONJG(F1h(1)) - alphavb(1,b)*CONJG(F1h(3)) )
            FalphaF(3) = 0.5*REAL( alphavb(1,b)*CONJG(F1h(2)) - alphavb(2,b)*CONJG(F1h(1)) )
            ! ---- which components survive: see the header block.  The horizontal
            !      ones need the curvature companion p^(1)(d.grad)n, which is not
            !      available, and their mean contribution is zero in the regime
            !      where the expansion is trustworthy.
            Falpha    = 0.
            Falpha(3) = FalphaF(3)
            IF (alpha_mode == 2) Falpha(1:2) = FalphaF(1:2)
            Fbody(1:3,b) = Fbody(1:3,b) + Falpha(1:3)
            ! ---- moment companion of the rotated normal (see the header block):
            !      M_alpha = -Int p1 [ alpha (r.n) - n (r.alpha) ] dS, with
            !      p1 = i rho w phi and < X Y > = 1/2 Re( X^ Y^* ).
            IF (do_alpha_mom) THEN
              DO i1 = 1, 3
                Malpha(i1) = -0.5*REAL( II*rho*w*accS0body(b)*CONJG(alphavb(i1,b)) )
                DO k1 = 1, 3
                  Malpha(i1) = Malpha(i1) + 0.5*REAL( II*rho*w*accTbody(k1,i1,b) &
                                                     *CONJG(alphavb(k1,b)) )
                END DO
              END DO
              Mbody(1:3,b) = Mbody(1:3,b) + Malpha(1:3)
            END IF
            IF (do_alpha_dump) THEN
              WRITE(u_alpha,'(2F9.4,6ES16.8,6ES16.8,3ES16.8,3ES16.8)') w, beta*180./PI, &
                   REAL(F1h(1)), AIMAG(F1h(1)), REAL(F1h(2)), AIMAG(F1h(2)), &
                   REAL(F1h(3)), AIMAG(F1h(3)), &
                   REAL(alphavb(1,b)), AIMAG(alphavb(1,b)), &
                   REAL(alphavb(2,b)), AIMAG(alphavb(2,b)), &
                   REAL(alphavb(3,b)), AIMAG(alphavb(3,b)), &
                   FalphaF(1), FalphaF(2), FalphaF(3), Falpha(1), Falpha(2), Falpha(3)
            END IF
          END DO
        END IF

        ! ---- assemble the 6*Nbody output block ------------------------------------
        DO b = 1, Nbody
          Drift(6*(b-1)+1:6*(b-1)+3, iw, ib) = Fbody(1:3,b) + FIbody(1:3,b)
          Drift(6*(b-1)+4:6*(b-1)+6, iw, ib) = Mbody(1:3,b) + FIbody(4:6,b)

          ! Shift this body's moments from the mesh origin to its own reference
          ! point:  M_C = M_O - r_ref x F
          IF (hasRefBody(b)) THEN
            refM = refBody(:,b)
            Fxt = Drift(6*(b-1)+1, iw, ib)
            Fyt = Drift(6*(b-1)+2, iw, ib)
            Fzt = Drift(6*(b-1)+3, iw, ib)
            Drift(6*(b-1)+4, iw, ib) = Drift(6*(b-1)+4, iw, ib) - (refM(2)*Fzt - refM(3)*Fyt)
            Drift(6*(b-1)+5, iw, ib) = Drift(6*(b-1)+5, iw, ib) - (refM(3)*Fxt - refM(1)*Fzt)
            Drift(6*(b-1)+6, iw, ib) = Drift(6*(b-1)+6, iw, ib) - (refM(1)*Fyt - refM(2)*Fxt)
          END IF
        END DO

        IF (do_split) WRITE(u_split,'(2F8.2,6ES15.6,2ES15.6)') w, beta*180./PI, &
             FvII(1), FvIII(1), FvII(2), FvIII(2), FvII(3), FvIII(3), &
             FvIIIt(3), FvIIIr(3)

      END DO
    END DO

    IF (do_split) CLOSE(u_split)
    IF (do_wldiag) CLOSE(u_wl)
    IF (do_alpha_dump) CLOSE(u_alpha)

    DEALLOCATE(dirdof, axisdof, casedof, bodydof, wlx, wly, wldl, wlnx, wlny, wlp)
    DEALLOCATE(wln1, wln2, wle, wlq1, wlq2, wlmod, wlw, wlnz)
    DEALLOCATE(Fbody, Mbody, FIbody, accPbody, alphavb, refBody, hasRefBody)
    DEALLOCATE(accTbody, accS0body)

  CONTAINS

    !------------------------------------------------------------------------------
    !  Total DISTURBANCE potential (diffraction + radiation, no incident wave)
    !  at a panel centre, for the current (iw, ib) problem.
    !------------------------------------------------------------------------------
    COMPLEX FUNCTION PANEL_PHI(pan)
      INTEGER, INTENT(IN) :: pan
      INTEGER             :: jj, ipRl
      COMPLEX             :: xjl
      PANEL_PHI = Phi(pan, ipD)
      ! All radiation problems, not only those of this panel's body: the
      ! disturbance potential at a point is the sum over every moving body.
      DO jj = 1, Results%Nradiation
        xjl  = -II*w*RAOs(jj, iw, ib)
        ipRl = (iw-1)*(Results%Nbeta+Results%Nradiation) + Results%Nbeta + jj
        PANEL_PHI = PANEL_PHI + xjl*Phi(pan, ipRl)
      END DO
    END FUNCTION PANEL_PHI

  END SUBROUTINE COMPUTE_NEARFIELD_DRIFT

  !----------------------------------------------------------------------------------
  !  Panel sharing edge number eo of panel p (unordered node match); returns the
  !  panel index q and the edge index eq of the shared edge within q (0 if none).
  !----------------------------------------------------------------------------------
  SUBROUTINE FIND_EDGE_NEIGHBOUR(PConn, nrow, p, eo, q, eq)

    INTEGER, INTENT(IN)  :: nrow, p, eo
    INTEGER, INTENT(IN)  :: PConn(4,nrow)
    INTEGER, INTENT(OUT) :: q, eq

    INTEGER :: r, f, a, b, m1, m2

    q  = 0
    eq = 0
    a  = MIN(PConn(eo,p), PConn(MOD(eo,4)+1,p))
    b  = MAX(PConn(eo,p), PConn(MOD(eo,4)+1,p))
    DO r = 1, nrow
      IF (r == p) CYCLE
      DO f = 1, 4
        m1 = PConn(f,r)
        m2 = PConn(MOD(f,4)+1,r)
        IF (MIN(m1,m2) == a .AND. MAX(m1,m2) == b) THEN
          q  = r
          eq = f
          RETURN
        END IF
      END DO
    END DO

  END SUBROUTINE FIND_EDGE_NEIGHBOUR

  !----------------------------------------------------------------------------------
  !  Direction / rotation axis of every radiation DOF, from Nemoh.cal.
  !  Fallback when thecal input is unavailable: surge/sway/heave translations
  !  about the global axes and roll/pitch/yaw about the origin.
  !----------------------------------------------------------------------------------
  SUBROUTINE SETUP_DOF_GEOMETRY(InpNEMOHCAL, Nrd, casedof, dirdof, axisdof, bodydof)

    TYPE(TNemCal), INTENT(IN)  :: InpNEMOHCAL
    INTEGER,       INTENT(IN)  :: Nrd
    INTEGER,       INTENT(OUT) :: casedof(Nrd), bodydof(Nrd)
    REAL,          INTENT(OUT) :: dirdof(3,Nrd), axisdof(3,Nrd)

    INTEGER :: j, b, jg, nrb
    LOGICAL :: ok

    ! fallback first
    DO j = 1, Nrd
      bodydof(j) = 1
      dirdof(:,j) = 0.
      axisdof(:,j) = 0.
      IF (j <= 3) THEN
        casedof(j)    = 1
        dirdof(j,j)   = 1.
      ELSE
        casedof(j)    = 2
        ! cyclic x/y/z default axis: works for ANY number of bodies (the old
        ! 'dirdof(j-3,j)' assumed 6 DOFs in total and wrote out of bounds for
        ! j > 6 as soon as the model has more than one body)
        dirdof(MOD(j-4,3)+1,j) = 1.
      END IF
    END DO

    ok = ALLOCATED(InpNEMOHCAL%bodyinput)
    IF (ok) THEN
      jg = 0
      DO b = 1, InpNEMOHCAL%Nbodies
        nrb = InpNEMOHCAL%bodyinput(b)%NRadiation
        DO j = 1, nrb
          jg = jg + 1
          IF (jg > Nrd) EXIT
          bodydof(jg) = b
          casedof(jg) = InpNEMOHCAL%bodyinput(b)%RadCase(j)%ICase
          dirdof(1:3,jg) = InpNEMOHCAL%bodyinput(b)%RadCase(j)%Direction(1:3)
          axisdof(1:3,jg)= InpNEMOHCAL%bodyinput(b)%RadCase(j)%Axis(1:3)
        END DO
      END DO
      ok = (jg == Nrd)
    END IF
    IF (.NOT. ok) THEN
      WRITE(*,*) '  [warn]  near-field: radiation DOF axes not read from Nemoh.cal,', &
                 ' using default global axes'
    END IF

  END SUBROUTINE SETUP_DOF_GEOMETRY

  !----------------------------------------------------------------------------------
  SUBROUTINE WRITE_NEARFIELD_TEC(filename, Drift, Results, InpNEMOHCAL, Nbody)

    CHARACTER(LEN=*),       INTENT(IN) :: filename
    TYPE(TResults),         INTENT(IN) :: Results
    TYPE(TNemCal),          INTENT(IN) :: InpNEMOHCAL
    INTEGER,                INTENT(IN) :: Nbody
    REAL, DIMENSION(6*Nbody, Results%Nw, Results%Nbeta), INTENT(IN) :: Drift

    INTEGER :: iw, ib, u, k, Ncol, jb, d
    REAL    :: freq
    REAL, DIMENSION(Results%Nw) :: freqVar
    CHARACTER(LEN=23)  :: FreqVar_text
    CHARACTER(LEN=65535) :: HEADER
    CHARACTER(LEN=16)  :: LBL(6)
    CHARACTER(LEN=64)  :: TMP
    REAL, DIMENSION(6*Nbody) :: ROW

    SELECT CASE (InpNEMOHCAL%OptOUTPUT%FreqType)
    CASE (2)
      FreqVar_text = 'VARIABLES="f (Hz)"'
      freqVar      = Results%w/2./PI
    CASE (3)
      FreqVar_text = 'VARIABLES="T (s)"'
      freqVar      = 2.*PI/Results%w
    CASE DEFAULT
      FreqVar_text = 'VARIABLES="w (rad/s)"'
      freqVar      = Results%w
    END SELECT

    LBL = (/ 'Fx (N)      ', 'Fy (N)      ', 'Fz (N)      ', &
             'Mx (N.m)    ', 'My (N.m)    ', 'Mz (N.m)    ' /)

    HEADER = TRIM(FreqVar_text)
    DO k = 1, 6*Nbody
      IF (Nbody == 1) THEN
        TMP = '"'//TRIM(LBL(k))//'"'
      ELSE
        WRITE(TMP,'(A,A,A,I0,A)') '"', TRIM(LBL(MOD(k-1,6)+1)), '_b', (k-1)/6 + 1, '"'
      END IF
      HEADER = TRIM(HEADER)//' '//TRIM(TMP)
    END DO

    OPEN(NEWUNIT=u, FILE=filename, ACTION='WRITE')

    WRITE(u,'(A)') 'TITLE = "NEMOH near-field (pressure integration) mean drift force - per metre of incident amplitude (a = 1 m)"'
    IF (Nbody == 1) THEN
      WRITE(u,'(A)') TRIM(FreqVar_text)//' "Fx (N)" "Fy (N)" "Fz (N)" "Mx (N.m)" "My (N.m)" "Mz (N.m)"'
    ELSE
      WRITE(u,'(A)') TRIM(HEADER)
    END IF
    WRITE(u,'(A)') '# Near-field (Pinkster): term II -rho/4 |grad phi|^2, term III'
    WRITE(u,'(A)') '# +rho/2 w Im(d.grad(phi)*) and the waterline term I -rho/4 g |zeta_r|^2.'
    IF (Nbody == 1) THEN
      WRITE(u,'(A)') '# Fx, Fy, Mz are directly comparable with Farfield_Force.tec.'
    ELSE
      WRITE(u,'(A,I0,A)') '# ', Nbody, ' bodies: one 6-component block per body, in the body order of'
      WRITE(u,'(A)') '# Nemoh.cal. The far-field file gives the TOTAL force on all bodies'
      WRITE(u,'(A)') '# (momentum balance through one control surface), so compare it with the'
      WRITE(u,'(A)') '# SUM of the per-body blocks, not with a single block.'
    END IF
    WRITE(u,'(A)') '# Fz, Mx, My have no far-field counterpart (momentum balance gives 3 components only).'
    WRITE(u,'(A)') '# Mx/My/Mz are taken about the reference point written on the rotational DOFs'
    WRITE(u,'(A)') '# of Nemoh.cal (force cases 4-6, i.e. the COG of each body), NOT about the mesh origin.'
    WRITE(u,'(A)') '# For a wave of amplitude a multiply every column by a*a.'

    Ncol = 6*Nbody
    DO ib = 1, Results%Nbeta
      WRITE(u,'(A,F7.3,A)') 'Zone T="beta = ', Results%beta(ib)*180./PI, ' deg"'
      DO iw = 1, Results%Nw
        freq = freqVar(iw)
        DO k = 1, Ncol
          ROW(k) = Drift(k, iw, ib)
        END DO
        WRITE(u,'(10000(X,E14.7))') freq, (ROW(k), k=1,Ncol)
      END DO
    END DO

    CLOSE(u)

    ! Multi-body readability: additionally one compact 7-column file per body
    ! (width independent of the body count; the body count only adds files).
    k = INDEX(filename, '/Nearfield_Force.tec', BACK=.TRUE.)
    IF (Nbody > 1 .AND. k > 0) THEN
      DO jb = 1, Nbody
        WRITE(TMP,'(A,I0,A)') '/Nearfield_b', jb, '.tec'
        OPEN(NEWUNIT=u, FILE=filename(1:k-1)//TRIM(TMP), ACTION='WRITE')
        WRITE(u,'(A)') 'TITLE = "NEMOH near-field (pressure integration) mean drift' // &
            ' force - per metre of incident amplitude (a = 1 m)"'
        WRITE(u,'(A)') TRIM(FreqVar_text)//' "Fx (N)" "Fy (N)" "Fz (N)" "Mx (N.m)" "My (N.m)" "Mz (N.m)"'
        WRITE(u,'(A)') '# Per-body split of Nearfield_Force.tec: drift force on THIS body only,'
        WRITE(u,'(A)') '# constant 7 columns whatever the body count (Pinkster terms as in that file).'
        WRITE(u,'(A)') '# Moments are taken about the reference point of this body (Nemoh.cal force cases 4-6).'
        WRITE(u,'(A)') '# For a wave of amplitude a multiply every column by a*a.'
        DO ib = 1, Results%Nbeta
          WRITE(u,'(A,F7.3,A)') 'Zone T="beta = ', Results%beta(ib)*180./PI, ' deg"'
          DO iw = 1, Results%Nw
            WRITE(u,'(10000(X,E14.7))') freqVar(iw), &
                (Drift((jb-1)*6+d, iw, ib), d=1,6)
          END DO
        END DO
        CLOSE(u)
      END DO
    END IF

  END SUBROUTINE WRITE_NEARFIELD_TEC

  !----------------------------------------------------------------------------------
  !  Incident wave at a point, unit amplitude (a = 1 m), time convention e^{-i w t}
  !  (same as the solver: the pressure written by the solver is +i rho w phi).
  !
  !      phi_inc = -i g/w * Z(z) * exp( i k (x cos b + y sin b) )
  !      Z(z)    = cosh(k(z+h))/cosh(k h)      (e^{k z} in deep water)
  !
  !  The BEM diffraction potential is the scattering potential only, so these two
  !  functions are what turns it into the total first-order field.
  !----------------------------------------------------------------------------------
  FUNCTION INCIDENT_POT(k, beta, depth, g, omega, XM) RESULT(phi)

    REAL,    INTENT(IN) :: k, beta, depth, g, omega
    REAL,    INTENT(IN) :: XM(3)
    COMPLEX             :: phi
    REAL                :: Z
    COMPLEX             :: ex

    IF (depth <= 0. .OR. k*depth >= 20.) THEN
      Z = EXP(k*XM(3))
    ELSE
      Z = COSH(k*(XM(3)+depth))/COSH(k*depth)
    END IF
    ex  = EXP(II*k*(XM(1)*COS(beta) + XM(2)*SIN(beta)))
    phi = -II*(g/omega)*Z*ex

  END FUNCTION INCIDENT_POT

  FUNCTION INCIDENT_VEL(k, beta, depth, g, omega, XM) RESULT(v)

    REAL,    INTENT(IN) :: k, beta, depth, g, omega
    REAL,    INTENT(IN) :: XM(3)
    COMPLEX             :: v(3)
    REAL                :: Z, dZ
    COMPLEX             :: ex

    IF (depth <= 0. .OR. k*depth >= 20.) THEN
      Z  = EXP(k*XM(3))
      dZ = k*Z
    ELSE
      Z  = COSH(k*(XM(3)+depth))/COSH(k*depth)
      dZ = k*SINH(k*(XM(3)+depth))/COSH(k*depth)
    END IF
    ex  = EXP(II*k*(XM(1)*COS(beta) + XM(2)*SIN(beta)))

    v(1) =      (g/omega)*k*COS(beta)*Z*ex
    v(2) =      (g/omega)*k*SIN(beta)*Z*ex
    v(3) = -II*(g/omega)*dZ*ex

  END FUNCTION INCIDENT_VEL

END MODULE MPP_NearField
