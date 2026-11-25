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
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module in core1.01; no part of it is upstream NEMOH code.
!     - Adapter between the Nemoh Green-function layer and libDelhommeau: the
!       four run-time switches LIB_RANKINE / LIB_APD / LIB_ASYM / LIB_WAVE
!       choose whether the Rankine part, the APD tables, the asymptotic form
!       and the wave part come from the native code or from the library, so
!       that one binary can A/B the two implementations on the same case.
!     - Normalisation and the panel / quadrature factors are derived and then
!       checked element by element against the native code: one coefficient,
!       1/(4*pi) times panel area times the Gauss weight, for the potential
!       and for the gradient alike, finite and infinite depth alike.
!     - Default selection is the NATIVE kernel: with NEMOH_GREEN_LIB unset the
!       results are byte-identical to Nemoh_OMP 1.75.
!--------------------------------------------------------------------------------------
!
! M_GREEN_LIB -- adapter between the Nemoh Green-function layer and libDelhommeau
!
! Part of the "Nemoh换核" experiment (2026-11-06), merged into Nemoh_OMP_core1.01
! (2026-11-25) on top of the 1.75 code base.  Three of the four numerical
! kernels of the Delhommeau Green function can be taken from the Apache-2.0
! library libDelhommeau (M. Ancellin / Capytaine) instead of the GPL copy that
! ships with Nemoh:
!
!   route A  RANKINE_S0_LIB     COMPUTE_S0  ->  COMPUTE_INTEGRAL_OF_RANKINE_SOURCE
!            APD_TABLE_LIB      APD1X..APD2Z  ->  numerical_integration(r,z,251)
!            ASYMPTOTIC_LIB     |kz|>table  ->  asymptotic_approximations
!   route B  WAVE_INF_LIB       COMPUTE_S2  ->  WAVE_PART_INFINITE_DEPTH
!            WAVE_FINITE_LIB    VNSFD part1+2 ->  WAVE_PART_FINITE_DEPTH
!
! LISC is deliberately left alone (same algorithm in both codes).
!
! The switches are runtime, not compile-time, so that one binary can be used to
! A/B the two implementations on the same case.  Selection (see
! GREEN_LIB_INIT):
!
!   NEMOH_GREEN_LIB            unset  -> nothing from lib: native Nemoh (default)
!                              none/0 -> same as unset
!                              A      -> rankine + apd + asym
!                              B      -> all four
!                              rankine,apd,asym,wave (free combination)
!
! IMPORTANT (Nemoh_OMP_core1.01): the default is the NATIVE kernel.  The
! 2026-11-06 experimental tree defaulted to .TRUE., i.e. "unset" silently ran
! route B; that is deliberately reverted here so that a plain run reproduces
! Nemoh_OMP 1.75 byte for byte.
!   NEMOH_GREEN_TABLE_POINTS   Simpson points used to build lib's own table
!                              (default 251, the value Nemoh uses)
!
! Normalisation.  Every output of libDelhommeau has to be divided by 4*pi (the
! 1/4pi of Nemoh's Green function) and multiplied by the panel area and the
! Gauss weight.  This was verified element by element against the native code:
!
!   SP_nemoh = -(A(J)*w_gq/(4*pi)) * SP_lib          (both depths)
!   VS_nemoh = -(A(J)*w_gq/(4*pi)) * VS_lib          (both depths)
!
! i.e. one single coefficient for the potential and the gradient, infinite and
! finite depth alike.  The pi and k bookkeeping that COMPUTE_S2 does on its
! table entries (APD1X = pi*I11, APD2Z = I22, ...) is internal to lib here.
!
!--------------------------------------------------------------------------------------
MODULE M_GREEN_LIB

  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT

  USE Constants,                ONLY: PI
  USE FLOATING_POINT_PRECISION, ONLY: PRE

  USE GREEN_RANKINE,        ONLY: COMPUTE_INTEGRAL_OF_RANKINE_SOURCE
  USE DELHOMMEAU_INTEGRALS, ONLY: numerical_integration, asymptotic_approximations, &
                                  construct_tabulation, default_r_spacing, default_z_spacing
  USE GREEN_WAVE,           ONLY: WAVE_PART_INFINITE_DEPTH, WAVE_PART_FINITE_DEPTH

  IMPLICIT NONE

  ! ---- kernel selection (runtime, set once by GREEN_LIB_INIT) --------------
  ! Default: everything native (Nemoh_OMP 1.75 behaviour).  Select route A/B
  ! with NEMOH_GREEN_LIB=A / B -- see the header.
  LOGICAL, SAVE, PUBLIC :: LIB_RANKINE = .FALSE.  ! route A - COMPUTE_S0
  LOGICAL, SAVE, PUBLIC :: LIB_APD     = .FALSE.  ! route A - APD1X..APD2Z
  LOGICAL, SAVE, PUBLIC :: LIB_ASYM    = .FALSE.  ! route A - asymptotic tail
  LOGICAL, SAVE, PUBLIC :: LIB_WAVE    = .FALSE.  ! route B - COMPUTE_S2/VNSFD
  LOGICAL, SAVE, PUBLIC :: LIB_NOTAB   = .FALSE.  ! route B - bypass lib's table

  PUBLIC :: GREEN_LIB_INIT, GREEN_LIB_STATUS, GREEN_LIB_ANY
  PUBLIC :: RANKINE_S0_LIB, APD_TABLE_LIB, APD_TABLE_LIB_N, ASYMPTOTIC_LIB
  PUBLIC :: WAVE_INF_LIB, WAVE_FINITE_LIB

  PRIVATE

  COMPLEX(PRE), PARAMETER :: CZERO_C = (0.0_PRE, 0.0_PRE)

  ! ---- libDelhommeau's own tabulation of the Delhommeau integrals ----------
  ! lib looks the integrals up with index formulas that are hard-wired to the
  ! spacing of default_r_spacing / default_z_spacing (328 x 46 in Capytaine).
  ! A denser Nemoh grid (FLAG_IGREEN=2, 676 x 124) cannot be handed over: the
  ! index formulas would silently pick the wrong nodes.  So lib gets its own
  ! table, built once at start-up, and route B inherits the 328x46 resolution.
  INTEGER,   PARAMETER          :: TAB_NR = 328
  INTEGER,   PARAMETER          :: TAB_NZ = 46
  INTEGER,   SAVE               :: TAB_NP = 251
  REAL(PRE), ALLOCATABLE, SAVE  :: TAB_R(:), TAB_Z(:), TAB_I(:,:,:,:)
  LOGICAL,   SAVE               :: TAB_READY = .FALSE.

  ! Single-element stand-ins: lib treats "table of one node" as "no table" and
  ! integrates every (r,z) on the spot with 500 Simpson points
  ! (Green_wave.f90, first branch of COLLECT_DELHOMMEAU_INTEGRALS).
  REAL(PRE), SAVE :: NTAB_R(1) = 0.0_PRE
  REAL(PRE), SAVE :: NTAB_Z(1) = -1.0_PRE
  REAL(PRE), SAVE :: NTAB_I(1,1,2,2) = 0.0_PRE

CONTAINS

  !------------------------------------------------------------------------------------
  LOGICAL FUNCTION GREEN_LIB_ANY() RESULT(ANY_LIB)
    ! True when at least one kernel comes from libDelhommeau.
    ANY_LIB = LIB_RANKINE .OR. LIB_APD .OR. LIB_ASYM .OR. LIB_WAVE
  END FUNCTION GREEN_LIB_ANY

  !------------------------------------------------------------------------------------
  SUBROUTINE GREEN_LIB_INIT()
    ! Read NEMOH_GREEN_LIB / NEMOH_GREEN_TABLE_POINTS, build lib's table when
    ! the wave part is delegated, and echo the selection.
    CHARACTER(LEN=256) :: ENV
    INTEGER            :: STATUS, NB

    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_GREEN_LIB', ENV, STATUS=STATUS)
    IF (STATUS == 0) CALL PARSE_ROUTE(ENV)

    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_GREEN_TABLE_POINTS', ENV, STATUS=STATUS)
    IF (STATUS == 0) THEN
      READ(ENV,*,IOSTAT=NB) TAB_NP
      IF (NB /= 0 .OR. TAB_NP < 51) TAB_NP = 251
      IF (TAB_NP /= 251) TAB_NP = 2*(TAB_NP/2) + 1   ! Simpson needs an odd count
    END IF

    IF (LIB_WAVE .AND. .NOT. LIB_NOTAB) CALL BUILD_TABLE()
    CALL GREEN_LIB_STATUS()
  END SUBROUTINE GREEN_LIB_INIT

  !------------------------------------------------------------------------------------
  SUBROUTINE PARSE_ROUTE(ENV)
    CHARACTER(LEN=*), INTENT(IN) :: ENV
    CHARACTER(LEN=256) :: S
    CHARACTER(LEN=32)  :: TOK
    INTEGER            :: I, I0, N

    S = LOWERCASE(TRIM(ADJUSTL(ENV)))

    SELECT CASE (TRIM(S))
    CASE ('none','0','off','no','native')
      LIB_RANKINE = .FALSE. ; LIB_APD = .FALSE. ; LIB_ASYM = .FALSE. ; LIB_WAVE = .FALSE.
      RETURN
    CASE ('a')
      LIB_RANKINE = .TRUE.  ; LIB_APD = .TRUE.  ; LIB_ASYM = .TRUE.  ; LIB_WAVE = .FALSE.
      RETURN
    CASE ('b','all','1','on','yes')
      LIB_RANKINE = .TRUE.  ; LIB_APD = .TRUE.  ; LIB_ASYM = .TRUE.  ; LIB_WAVE = .TRUE.
      RETURN
    CASE ('bfine','b-fine','bref','reference')
      ! Route B without lib's 328x46 table: every (r,z) is integrated directly
      ! with 500 Simpson points.  Slow, but it isolates the table error.
      LIB_RANKINE = .TRUE.  ; LIB_APD = .TRUE.  ; LIB_ASYM = .TRUE.  ; LIB_WAVE = .TRUE.
      LIB_NOTAB   = .TRUE.
      RETURN
    END SELECT

    ! Free combination: comma (or '+') separated list, starting from "nothing".
    LIB_RANKINE = .FALSE. ; LIB_APD = .FALSE. ; LIB_ASYM = .FALSE. ; LIB_WAVE = .FALSE.
    N = LEN_TRIM(S)
    I0 = 1
    DO I = 1, N + 1
      IF (I == N + 1 .OR. S(I:I) == ',' .OR. S(I:I) == '+') THEN
        TOK = ADJUSTL(S(I0:MIN(I-1,N)))
        SELECT CASE (TRIM(TOK))
        CASE ('rankine','s0','green1') ; LIB_RANKINE = .TRUE.
        CASE ('apd','table')           ; LIB_APD     = .TRUE.
        CASE ('asym','asymptotic')     ; LIB_ASYM    = .TRUE.
        CASE ('wave','s2','green2')    ; LIB_WAVE    = .TRUE.
        CASE ('notab','notable','direct') ; LIB_NOTAB = .TRUE. ; LIB_WAVE = .TRUE.
        END SELECT
        I0 = I + 1
      END IF
    END DO
  END SUBROUTINE PARSE_ROUTE

  !------------------------------------------------------------------------------------
  PURE FUNCTION LOWERCASE(S) RESULT(T)
    CHARACTER(LEN=*), INTENT(IN) :: S
    CHARACTER(LEN=LEN(S))        :: T
    INTEGER                      :: I, IC
    T = S
    DO I = 1, LEN(S)
      IC = IACHAR(T(I:I))
      IF (IC >= 65 .AND. IC <= 90) T(I:I) = ACHAR(IC + 32)
    END DO
  END FUNCTION LOWERCASE

  !------------------------------------------------------------------------------------
  SUBROUTINE BUILD_TABLE()
    INTEGER :: C0, C1, CR
    REAL(8) :: T

    IF (TAB_READY) RETURN

    ALLOCATE(TAB_R(TAB_NR), TAB_Z(TAB_NZ), TAB_I(TAB_NR,TAB_NZ,2,2))
    TAB_R = default_r_spacing(TAB_NR)
    TAB_Z = default_z_spacing(TAB_NZ)

    CALL SYSTEM_CLOCK(C0, CR)
    TAB_I = construct_tabulation(TAB_R, TAB_Z, TAB_NP)
    CALL SYSTEM_CLOCK(C1, CR)
    T = REAL(C1-C0,8)/REAL(CR,8)

    TAB_READY = .TRUE.
    WRITE(OUTPUT_UNIT,'(A,I0,A,I0,A,I0,A,F6.2,A)') &
      ' [green-lib] Delhommeau table ', TAB_NR, ' x ', TAB_NZ, ' (', TAB_NP, &
      ' Simpson points) built in', T, ' s'
  END SUBROUTINE BUILD_TABLE

  !------------------------------------------------------------------------------------
  PURE FUNCTION KNAME(L) RESULT(S)
    LOGICAL, INTENT(IN) :: L
    CHARACTER(LEN=6)    :: S
    IF (L) THEN
      S = 'LIB'
    ELSE
      S = 'native'
    END IF
  END FUNCTION KNAME

  !------------------------------------------------------------------------------------
  SUBROUTINE GREEN_LIB_STATUS()
    IF (.NOT. GREEN_LIB_ANY()) THEN
      WRITE(OUTPUT_UNIT,'(A)') ' [green-lib] kernel = native Nemoh (nothing from libDelhommeau)'
      RETURN
    END IF
    WRITE(OUTPUT_UNIT,'(A,8A)')                                              &
      ' [green-lib] kernel = ', KNAME(LIB_RANKINE), ' / ', KNAME(LIB_APD),    &
      ' / ', KNAME(LIB_ASYM), ' / ', KNAME(LIB_WAVE)
    WRITE(OUTPUT_UNIT,'(A)') '             (rankine / apd-table / asymptotic / wave-part)'
    IF (LIB_WAVE) THEN
      IF (LIB_NOTAB) THEN
        WRITE(OUTPUT_UNIT,'(A)') ' [green-lib] wave part = direct integration, 500 points, no table'
      ELSE
        WRITE(OUTPUT_UNIT,'(A,I0,A,I0,A,I0,A)') ' [green-lib] wave part = lib table ', &
          TAB_NR, ' x ', TAB_NZ, ' (', TAB_NP, ' Simpson points)'
      END IF
    END IF
  END SUBROUTINE GREEN_LIB_STATUS

  !====================================================================================
  ! Route A - Rankine part of the Green function (COMPUTE_S0)
  !====================================================================================
  SUBROUTINE RANKINE_S0_LIB(M, X4, XC, NRM, AREA, RAD, S0, VS0)
    ! Same contract as GREEN_1::COMPUTE_S0, but evaluated by libDelhommeau.
    !   M     field point
    !   X4    the four vertices of the source panel, X4(1:3,1:4)
    !   XC    panel centre, NRM panel normal, AREA panel area, RAD panel radius
    REAL, INTENT(IN)  :: M(3), X4(3,4), XC(3), NRM(3), AREA, RAD
    REAL, INTENT(OUT) :: S0, VS0(3)

    REAL(PRE) :: MD(3), ND(4,3), CD(3), NDOT(3), S0D, VD(3)
    INTEGER   :: K

    MD   = REAL(M,   PRE)
    CD   = REAL(XC,  PRE)
    NDOT = REAL(NRM, PRE)
    DO K = 1, 4
      ND(K,1:3) = REAL(X4(1:3,K), PRE)
    END DO

    CALL COMPUTE_INTEGRAL_OF_RANKINE_SOURCE(MD, ND, CD, NDOT, REAL(AREA,PRE), REAL(RAD,PRE), S0D, VD)

    S0    = REAL(S0D)
    VS0   = REAL(VD)
  END SUBROUTINE RANKINE_S0_LIB

  !====================================================================================
  ! Route A - tabulated Delhommeau integrals (APD1X, APD1Z, APD2X, APD2Z)
  !====================================================================================
  SUBROUTINE APD_TABLE_LIB(R, Z, A1X, A1Z, A2X, A2Z)
    ! r, z are the *scaled* coordinates (k*r_xy, k*(zi+zj)), exactly as the table
    ! indices XR/XZ of INITIALIZE_GREEN2.  Returns the four integrals in Nemoh's
    ! table units:
    !   A1X = pi*I11   A1Z = pi*I12   A2X = I21   A2Z = I22
    ! (the pi sits on the two entries that contain the 1/zeta subtraction).
    REAL, INTENT(IN)  :: R, Z
    REAL, INTENT(OUT) :: A1X, A1Z, A2X, A2Z

    REAL(PRE) :: I(2,2)

    I = numerical_integration(REAL(R,PRE), REAL(Z,PRE), TAB_NP)

    A1X = REAL(PI*I(1,1))
    A1Z = REAL(PI*I(1,2))
    A2X = REAL(I(2,1))
    A2Z = REAL(I(2,2))
  END SUBROUTINE APD_TABLE_LIB

  !------------------------------------------------------------------------------------
  SUBROUTINE APD_TABLE_LIB_N(R, Z, NPTS, A1X, A1Z, A2X, A2Z)
    ! Same as APD_TABLE_LIB but with an explicit number of Simpson points: used by
    ! the cross-check driver to build a "truth" reference (e.g. NPTS = 2001).
    REAL,    INTENT(IN)  :: R, Z
    INTEGER, INTENT(IN)  :: NPTS
    REAL,    INTENT(OUT) :: A1X, A1Z, A2X, A2Z

    REAL(PRE) :: I(2,2)

    I = numerical_integration(REAL(R,PRE), REAL(Z,PRE), NPTS)

    A1X = REAL(PI*I(1,1))
    A1Z = REAL(PI*I(1,2))
    A2X = REAL(I(2,1))
    A2Z = REAL(I(2,2))
  END SUBROUTINE APD_TABLE_LIB_N

  !====================================================================================
  ! Route A - beyond the table: asymptotic expression
  !====================================================================================
  SUBROUTINE ASYMPTOTIC_LIB(R, Z, A1X, A1Z, A2X, A2Z)
    ! Same return convention as APD_TABLE_LIB.
    REAL, INTENT(IN)  :: R, Z
    REAL, INTENT(OUT) :: A1X, A1Z, A2X, A2Z

    REAL(PRE) :: I(2,2)

    I = asymptotic_approximations(MAX(REAL(R,PRE), 1.0E-10_PRE), REAL(Z,PRE))

    A1X = REAL(PI*I(1,1))
    A1Z = REAL(PI*I(1,2))
    A2X = REAL(I(2,1))
    A2Z = REAL(I(2,2))
  END SUBROUTINE ASYMPTOTIC_LIB

  !====================================================================================
  ! Route B - infinite depth wave part (replaces COMPUTE_S2)
  !====================================================================================
  SUBROUTINE WAVE_INF_LIB(XI, XJ, WAVENUMBER, SP, VSP)
    ! XI field point, XJ source (Gauss) point.  Both are already clamped by the
    ! caller (XI(3) <= -eps*D, XJ(3) <= -eps*D); the guard below is only there to
    ! stay clear of lib's hard "z > -1e-8 -> ERROR STOP".
    REAL,    INTENT(IN)  :: XI(3), XJ(3), WAVENUMBER
    COMPLEX, INTENT(OUT) :: SP, VSP(3)

    REAL(PRE)    :: XID(3), XJD(3), KD, SPD, VPD(3)
    COMPLEX(PRE) :: SPC, VPC(3)

    IF (.NOT. LIB_NOTAB) THEN
      IF (.NOT. TAB_READY) CALL BUILD_TABLE()
    END IF

    KD  = REAL(WAVENUMBER, PRE)
    XID = REAL(XI, PRE)
    XJD = REAL(XJ, PRE)
    CALL GUARD_FREE_SURFACE(XID, XJD, KD)

    IF (LIB_NOTAB) THEN
      CALL WAVE_PART_INFINITE_DEPTH(XID, XJD, KD, NTAB_R, NTAB_Z, NTAB_I, SPC, VPC)
    ELSE
      CALL WAVE_PART_INFINITE_DEPTH(XID, XJD, KD, TAB_R, TAB_Z, TAB_I, SPC, VPC)
    END IF

    SPD = REAL(SPC)
    SP  = CMPLX(SPD, REAL(AIMAG(SPC)))
    VPD = REAL(VPC)
    VSP = CMPLX(VPD, REAL(AIMAG(VPC)))
  END SUBROUTINE WAVE_INF_LIB

  !====================================================================================
  ! Route B - finite depth wave part (replaces COMPUTE_S2_FD + PSR + part 2)
  !====================================================================================
  SUBROUTINE WAVE_FINITE_LIB(XI, XJ, WAVENUMBER, DEPTH, NEXP, AMBDA, AR, SP, VSP)
    ! Returns the *full* gradient (lib's VSP_SYM + VSP_ANTISYM), i.e. the sum over
    ! the four/four shifted problems, for a single field point.  The y-symmetry
    ! reflection stays in the caller (Nemoh reflects the field point, lib has no
    ! notion of a symmetry plane).
    !
    ! NEXP must already include the extra (lambda=0, A=2) term that Nemoh appends
    ! after LISC: AQT = AR/2 in lib is Nemoh's AQT = -AR/(8*pi) times -4*pi, and
    ! the -4*pi is exactly the coefficient applied by the caller.
    REAL,    INTENT(IN)  :: XI(3), XJ(3), WAVENUMBER, DEPTH
    INTEGER, INTENT(IN)  :: NEXP
    REAL,    INTENT(IN)  :: AMBDA(:), AR(:)
    COMPLEX, INTENT(OUT) :: SP, VSP(3)

    ! Automatic (stack) arrays: this routine is called once per Gauss point and
    ! panel pair, so no ALLOCATE in here.  31 is the LISC ceiling (NEXP <= 30).
    REAL(PRE)              :: XID(3), XJD(3), KD, DD, SPD
    REAL(PRE)              :: AMBDAD(31), ARD(31)
    COMPLEX(PRE)           :: SPC, SYMC(3), ANTC(3)
    COMPLEX(PRE)           :: VPC(3)

    ! NEXP = 0 asks lib for Part 1 only (its Prony loop then does not run).
    ! Part 2 of Nemoh's finite-depth form is a plain 1/|MM'| sum, not an integral,
    ! so it stays in the caller -- delegating it would only pull in lib's depth
    ! coefficient A, which carries an extra 2 in the denominator.
    IF (NEXP < 0 .OR. NEXP > 31) THEN
      WRITE(OUTPUT_UNIT,'(A,I0)') ' [green-lib] bad NEXP in WAVE_FINITE_LIB: ', NEXP
      SP = CZERO_C ; VSP = CZERO_C
      RETURN
    END IF

    IF (.NOT. LIB_NOTAB) THEN
      IF (.NOT. TAB_READY) CALL BUILD_TABLE()
    END IF

    KD  = REAL(WAVENUMBER, PRE)
    DD  = REAL(DEPTH,       PRE)
    XID = REAL(XI, PRE)
    XJD = REAL(XJ, PRE)
    CALL GUARD_FREE_SURFACE(XID, XJD, KD)

    AMBDAD(1:NEXP) = REAL(AMBDA(1:NEXP), PRE)
    ARD(1:NEXP)    = REAL(AR(1:NEXP),     PRE)

    IF (LIB_NOTAB) THEN
      CALL WAVE_PART_FINITE_DEPTH(XID, XJD, KD, DD, NTAB_R, NTAB_Z, NTAB_I, &
                                  NEXP, AMBDAD, ARD, SPC, SYMC, ANTC)
    ELSE
      CALL WAVE_PART_FINITE_DEPTH(XID, XJD, KD, DD, TAB_R, TAB_Z, TAB_I, &
                                  NEXP, AMBDAD, ARD, SPC, SYMC, ANTC)
    END IF
    SPD = REAL(SPC)
    SP  = CMPLX(SPD, REAL(AIMAG(SPC)))
    VPC = SYMC + ANTC
    VSP = CMPLX(REAL(REAL(VPC)), REAL(AIMAG(VPC)))
  END SUBROUTINE WAVE_FINITE_LIB

  !------------------------------------------------------------------------------------
  PURE SUBROUTINE GUARD_FREE_SURFACE(XI, XJ, K)
    ! lib refuses z >= -1e-8 (scaled).  Nemoh's clamping (eps_zmin*diameter,
    ! typically 1e-3*diameter) is far below that, but the sum k*(zi+zj) can still
    ! land above the threshold for a panel lying on z=0 with a very small k.
    ! Lower the field point by the missing amount: a ~1e-8 m nudge, invisible in
    ! the result, and it keeps the ERROR STOP unreachable.
    REAL(PRE), INTENT(INOUT) :: XI(3)
    REAL(PRE), INTENT(IN)    :: XJ(3), K
    REAL(PRE)                :: ZS

    ZS = K*(XI(3) + XJ(3))
    IF (ZS > -2.0E-8_PRE) XI(3) = -2.0E-8_PRE/K - XJ(3)
  END SUBROUTINE GUARD_FREE_SURFACE

END MODULE M_GREEN_LIB
