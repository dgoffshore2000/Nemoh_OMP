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
!   - R. Kurnia
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - The Kochin spectrum is no longer written problem by problem:
!       the whole theta-spectrum is kept and dumped once at the end
!       for the far-field post-processing (MPP_FarField).
!     - The theta grid is read once (READ_KOCHIN_PARAMETERS).
!--------------------------------------------------------------------------------------

MODULE KOCHIN

  USE Constants
  USE MMesh,        ONLY: TMesh
  USE MEnvironment, ONLY: TEnvironment
  USE Elementary_functions,       ONLY: DOT_PRODUCT_COMPLEX

  IMPLICIT NONE

  !  The Kochin function is no longer written problem by problem.  The solver
  !  keeps the whole theta-spectrum of every problem in one array and dumps it
  !  once, at the end of the run, for the far-field post-processing
  !  (see MPP_FarField in postProcessor).  Consequences:
  !    - no more results/Kochin.00001.dat ... one file per problem;
  !    - the theta grid is read once, not once per problem.
  PUBLIC  :: LOAD_KOCHIN_GRID, COMPUTE_KOCHIN_SPECTRUM, KOCHIN_NTHETA, KOCHIN_THETA, &
             PREPARE_KOCHIN_CACHE, COMPUTE_KOCHIN_SPECTRUM_FAST
  PRIVATE :: READ_KOCHIN_PARAMETERS, COMPUTE_ZS

  PRIVATE
  INTEGER                         :: Ntheta = 0
  REAL, DIMENSION(:), ALLOCATABLE :: Thetas

CONTAINS

  !-------------------------------------------
  !  Read mesh/Kochin.dat (number of directions + the angles in radians) once.
  !  Returns Ntheta; a return value of 0 means "no Kochin calculation".
  !-------------------------------------------

  INTEGER FUNCTION LOAD_KOCHIN_GRID(parameters_file) RESULT(Nth)

    CHARACTER(LEN=*), INTENT(IN) :: parameters_file

    CALL READ_KOCHIN_PARAMETERS(parameters_file)
    Nth = Ntheta

  END FUNCTION LOAD_KOCHIN_GRID

  !-------------------------------------------

  INTEGER FUNCTION KOCHIN_NTHETA() RESULT(Nth)
    Nth = Ntheta
  END FUNCTION KOCHIN_NTHETA

  !-------------------------------------------

  REAL FUNCTION KOCHIN_THETA(i) RESULT(th)
    INTEGER, INTENT(IN) :: i
    th = Thetas(i)
  END FUNCTION KOCHIN_THETA

  !-------------------------------------------
  !  H(theta) of one solved problem, for every theta of the grid.
  !  ZIGB / ZIGS are the source and dipole distributions of that problem.
  !-------------------------------------------

  SUBROUTINE COMPUTE_KOCHIN_SPECTRUM(Mesh, wavenumber, Env, ZIGB, ZIGS, HKochin)

    TYPE(TMesh),                      INTENT(IN)  :: Mesh
    REAL,                             INTENT(IN)  :: wavenumber
    TYPE(TEnvironment),               INTENT(IN)  :: Env
    COMPLEX, DIMENSION(Mesh%NPanels), INTENT(IN)  :: ZIGB, ZIGS
    COMPLEX, DIMENSION(Ntheta),       INTENT(OUT) :: HKochin

    ! Local variables
    INTEGER                          :: i
    COMPLEX, DIMENSION(Mesh%NPanels) :: ZS

    DO i = 1, NTheta
      CALL COMPUTE_ZS(Mesh, wavenumber, Env, Thetas(i), 1, ZS)
      Hkochin(i) = DOT_PRODUCT_COMPLEX(ZIGB, ZS,Mesh%NPanels)

      IF (Mesh%ISym == Y_SYMMETRY) THEN
        CALL COMPUTE_ZS(Mesh, wavenumber, Env, Thetas(i), -1, ZS)
        Hkochin(i) = Hkochin(i) + DOT_PRODUCT_COMPLEX(ZIGS, ZS,Mesh%NPanels)
      END IF

      HKochin(i) = HKochin(i)/(4*PI)
    END DO

  END SUBROUTINE COMPUTE_KOCHIN_SPECTRUM

  !-------------------------------------------
  !  Cached path: the expensive half of H(theta).
  !
  !  COMPUTE_ZS returns the "ZS" vector, which is the Kochin kernel sampled on
  !  the panels.  Its definition
  !
  !      ZS(theta) = f( wavenumber, theta, panel geometry, node coordinates )
  !
  !  contains no reference to the problem being solved: the problem only enters
  !  through the dot product with (ZIGB, ZIGS).  The plain path above therefore
  !  rebuilds the same 2*Ntheta kernels once per problem, i.e. 15 times per wave
  !  frequency on a standard 9-heading + 6-mode set (9 diffraction + 6 radiation).
  !
  !  PREPARE_KOCHIN_CACHE builds the whole table once per frequency, and
  !  COMPUTE_KOCHIN_SPECTRUM_FAST reduces every problem to a dot product.  The
  !  arithmetic of each entry is bit-for-bit the same as before (same COMPUTE_ZS,
  !  same accumulation order, same DOT_PRODUCT_COMPLEX), so the spectra and the
  !  far-field forces are unchanged - only the redundant evaluation disappears.
  !
  !  Storage: 2 * Ntheta * Npanels complex values, i.e. 4.9 MB for 73 directions
  !  and 2120 panels.  The table lives as long as one frequency group and is
  !  private to the thread that owns that group.
  !-------------------------------------------

  SUBROUTINE PREPARE_KOCHIN_CACHE(Mesh, wavenumber, Env, ZP, ZM)

    TYPE(TMesh),                                          INTENT(IN)  :: Mesh
    REAL,                                                 INTENT(IN)  :: wavenumber
    TYPE(TEnvironment),                                   INTENT(IN)  :: Env
    COMPLEX, DIMENSION(Mesh%NPanels, Ntheta),             INTENT(OUT) :: ZP
    COMPLEX, DIMENSION(Mesh%NPanels, Ntheta),             INTENT(OUT) :: ZM

    INTEGER :: i

    ! ZP: mSym = +1 (the body itself).  ZM: mSym = -1 (the mirrored body), only
    ! used when the mesh is a half mesh with Y symmetry.
    !$OMP PARALLEL DO SCHEDULE(STATIC) IF(Ntheta > 8)
    DO i = 1, Ntheta
      CALL COMPUTE_ZS(Mesh, wavenumber, Env, Thetas(i), 1, ZP(:, i))
    END DO
    !$OMP END PARALLEL DO

    IF (Mesh%ISym == Y_SYMMETRY) THEN
      !$OMP PARALLEL DO SCHEDULE(STATIC) IF(Ntheta > 8)
      DO i = 1, Ntheta
        CALL COMPUTE_ZS(Mesh, wavenumber, Env, Thetas(i), -1, ZM(:, i))
      END DO
      !$OMP END PARALLEL DO
    END IF

  END SUBROUTINE PREPARE_KOCHIN_CACHE

  !-------------------------------------------
  !  H(theta) of one problem, from the cached kernels: one dot product per
  !  direction, plus a second one for the mirrored source distribution when the
  !  mesh is symmetric.
  !-------------------------------------------

  SUBROUTINE COMPUTE_KOCHIN_SPECTRUM_FAST(Mesh, ZIGB, ZIGS, ZP, ZM, HKochin)

    TYPE(TMesh),                                          INTENT(IN)  :: Mesh
    COMPLEX, DIMENSION(Mesh%NPanels),                     INTENT(IN)  :: ZIGB, ZIGS
    COMPLEX, DIMENSION(Mesh%NPanels, Ntheta),             INTENT(IN)  :: ZP, ZM
    COMPLEX, DIMENSION(Ntheta),                           INTENT(OUT) :: HKochin

    INTEGER :: i
    COMPLEX :: h

    !$OMP PARALLEL DO SCHEDULE(STATIC) IF(Ntheta > 8) PRIVATE(h)
    DO i = 1, Ntheta
      h = DOT_PRODUCT_COMPLEX(ZIGB, ZP(:, i), Mesh%NPanels)

      IF (Mesh%ISym == Y_SYMMETRY) THEN
        h = h + DOT_PRODUCT_COMPLEX(ZIGS, ZM(:, i), Mesh%NPanels)
      END IF

      HKochin(i) = h/(4*PI)
    END DO
    !$OMP END PARALLEL DO

  END SUBROUTINE COMPUTE_KOCHIN_SPECTRUM_FAST

  !-------------------------------------------
  !-------------------------------------------
  !-------------------------------------------

  SUBROUTINE READ_KOCHIN_PARAMETERS(filename)
    ! Load data from parameter files into array Thetas.

    CHARACTER(LEN=*), INTENT(IN) :: filename

    INTEGER :: i, u

    !$OMP CRITICAL(kochin_init)
    IF (.NOT. ALLOCATED(Thetas)) THEN
      OPEN(NEWUNIT=u, FILE=filename, STATUS='OLD', ACTION='READ')
      READ(u, *) Ntheta
      ALLOCATE(Thetas(Ntheta))
      DO i = 1, Ntheta
        READ(u, *) Thetas(i)
      END DO
      CLOSE(u)
    ELSE
      ! A file has already been loaded.
      ! We assume only one file should be used for each run of the program.
      ! Thus nothing happens.
    END IF
    !$OMP END CRITICAL(kochin_init)

  END SUBROUTINE READ_KOCHIN_PARAMETERS

  !-------------------------------------------
  !-------------------------------------------
  !-------------------------------------------

  SUBROUTINE COMPUTE_ZS(Mesh, wavenumber, Env, theta, mSym, ZS)

    ! Inputs
    TYPE(TMesh),        INTENT(IN) :: Mesh
    REAL,               INTENT(IN) :: wavenumber, theta
    TYPE(TEnvironment), INTENT(IN) :: Env
    INTEGER,            INTENT(IN) :: mSym ! for y-symetry trick

    ! Output
    COMPLEX, DIMENSION(Mesh%NPanels), INTENT(OUT) :: ZS

    ! Locals
    INTEGER                          :: I, K, L
    COMPLEX, DIMENSION(Mesh%NPoints) :: CEP, CEM, ZJ
    INTEGER, DIMENSION(5)            :: KK
    COMPLEX                          :: ZMS, ZNS, ZCS, ZC, ZHS, ZHD

    DO k = 1, Mesh%Npoints
      ZJ(k) = wavenumber*(                         &
        Mesh%X(3, k)                               &
        - II*(     Mesh%X(1, k) - Env%Xeff)*COS(Theta) &
        - II*(mSym*Mesh%X(2, k) - Env%Yeff)*SIN(Theta) &
        )

      IF (REAL(ZJ(k)) < -18.0) THEN
        CEP(k) = CZERO
      ELSE
        CEP(k) = CEXP(ZJ(k))
      END IF

      IF ((REAL(-ZJ(k)-2*wavenumber*Env%depth) < -18.0) .OR. (-wavenumber*Env%depth >= 0.0)) THEN
        CEM(k) = CZERO
      ELSE
        CEM(k) = CEXP(-ZJ(k)-2*wavenumber*Env%depth)
      END IF
    END DO

    DO i = 1, Mesh%NPanels
      KK(1:4) = Mesh%P(1:4, i)
      KK(5) = KK(1)

      ZNS =      Mesh%N(1, i) - II*Mesh%N(3, i)*COS(Theta)
      ZMS = mSym*Mesh%N(2, i) - II*Mesh%N(3, i)*SIN(Theta)

      ZS(i) = CZERO
      DO L = 1, 4

        ZCS =       ZMS*(Mesh%X(1, KK(L+1)) - Mesh%X(1, KK(L))) &
              -mSym*ZNS*(Mesh%X(2, KK(L+1)) - Mesh%X(2, KK(L)))
        ZC = ZJ(KK(L+1)) - ZJ(KK(L))

        IF ((ABS(AIMAG(ZC)) < 1.E-04) .AND. (ABS(REAL(ZC)) < 1.E-04)) THEN
          ZHS = 0.5*(CEP(KK(L+1)) + CEP(KK(L)))
          ZHD = -0.5*(CEM(KK(L+1)) + CEM(KK(L)))
        ELSE
          ZHS = (CEP(KK(L+1)) - CEP(KK(L)))/ZC
          ZHD = (CEM(KK(L+1)) - CEM(KK(L)))/ZC
        ENDIF

        ZS(i) = ZS(i) + ZCS*ZHS + CONJG(ZCS*ZHD)

      END DO

      IF ((wavenumber*Env%depth > 18.0) .OR. (wavenumber*Env%depth <= 0.0)) THEN
        ZS(i) = mSym*ZS(i)/wavenumber
      ELSE
        ZS(i) = mSym*0.5*ZS(i)*EXP(wavenumber*Env%depth)/(SINH(wavenumber*Env%depth)*wavenumber)
      END IF
    END DO

  END SUBROUTINE COMPUTE_ZS

  !-------------------------------------------

END MODULE KOCHIN
