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
!   Contributors list:
!   - A. Babarit
!
!--------------------------------------------------------------------------------------
!
!   NEMOH V1.0 - postProcessor - January 2014
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module.  Writes results/Drift_Force_unified.tec, the six-component
!       mean drift force assembled from the two estimates NEMOH already makes:
!       Fx, Fy, Mz from the far field (Kochin / momentum flux) and Fz, Mx, My
!       from the near field (Pinkster pressure integration).  Requested by
!       Nemoh.cal "Near-field = 2" (combine far and near result).
!     - Reason: measured on MPV against AQWA, the far field is good to 0.1-0.2 %
!       while the near field is ill conditioned in its three nearly cancelling
!       terms (waterline I, |grad phi|^2 II, d.grad(phi) III); the vertical and
!       roll/pitch components have no far-field counterpart and must stay near
!       field.  The same combination can also be reproduced offline from the
!       two .tec files if another convention is wanted.
!     - Nearfield_Force.tec and Farfield_Force.tec are NEVER modified: the
!       byte-exact regression baseline is untouched, the combination is an
!       additional file.
!--------------------------------------------------------------------------------------

  MODULE MPP_DriftCombine

  USE Constants,     ONLY: PI
  USE MResults,      ONLY: TResults
  USE MNemohCal,     ONLY: TNemCal
  USE MPP_NearField, ONLY: SETUP_DOF_GEOMETRY

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: WRITE_COMBINED_DRIFT

CONTAINS

  !----------------------------------------------------------------------------------
  !  results/Drift_Force_unified.tec
  !
  !      Fx, Fy, Mz  <- far field      (Farfield_Force.tec, Kochin spectra)
  !      Fz, Mx, My  <- near field     (Nearfield_Force.tec, pressure integration)
  !
  !  MOMENT REFERENCE POINT
  !    The far field reports Mz about the MESH ORIGIN (x,y) = (0,0); every
  !    near-field moment is about the body COG, i.e. the point written on the
  !    rotational DOFs of Nemoh.cal.  Copying Mz across without a shift is wrong
  !    by  Mz_O - Mz_C = x_c Fy - y_c Fx  (0.06 m on MPV, 80 m on a two-body
  !    case).  The shift is applied here,  M_C = M_O - r x F,  with the
  !    FAR-FIELD Fx/Fy, so that the six columns form one consistent force system
  !    about the COG -- the same convention as Nearfield_Force.tec and AQWA.
  !
  !  MULTI-BODY
  !    The far field is one global value (it sums the Kochin function of every
  !    body), so per-body horizontal forces cannot be recovered from it.  The
  !    output is then a single TOTAL six-component block, moments about the mesh
  !    origin, with Fz/Mx/My summed from the per-body near-field blocks.  A
  !    warning is printed.
  !----------------------------------------------------------------------------------
  SUBROUTINE WRITE_COMBINED_DRIFT(filename, NearDrift, FarDrift, Results, InpNEMOHCAL)

    CHARACTER(LEN=*),                              INTENT(IN) :: filename
    TYPE(TResults),                                INTENT(IN) :: Results
    TYPE(TNemCal),                                 INTENT(IN) :: InpNEMOHCAL
    REAL, DIMENSION(:,:,:),                        INTENT(IN) :: NearDrift   ! (6*Nbody,Nw,Nbeta)
    REAL, DIMENSION(3, Results%Nw, Results%Nbeta),  INTENT(IN) :: FarDrift

    INTEGER :: Nbody, Nrd, j, b, iw, ib, u
    INTEGER, ALLOCATABLE :: casedof(:), bodydof(:)
    REAL,    ALLOCATABLE :: dirdof(:,:), axisdof(:,:)
    REAL,    ALLOCATABLE :: refBody(:,:)
    LOGICAL, ALLOCATABLE :: hasRefBody(:)

    REAL, DIMENSION(6)          :: ROW
    REAL, DIMENSION(Results%Nw) :: freqVar
    REAL    :: freq, fx, fy, fz, mx, my, mz, d
    REAL    :: dmax, dmax_at
    REAL, DIMENSION(6) :: pk
    CHARACTER(LEN=23)  :: FreqVar_text
    CHARACTER(LEN=240) :: msg

    Nbody = MAX(1, SIZE(NearDrift,1)/6)

    ! ---- moment reference point of every body (same rule as Nearfield_Force) -----
    ALLOCATE(refBody(3,Nbody), hasRefBody(Nbody))
    refBody = 0.
    hasRefBody = .FALSE.

    Nrd = Results%Nradiation
    IF (Nrd > 0) THEN
      ALLOCATE(casedof(Nrd), bodydof(Nrd))
      ALLOCATE(dirdof(3,Nrd), axisdof(3,Nrd))
      CALL SETUP_DOF_GEOMETRY(InpNEMOHCAL, Nrd, casedof, dirdof, axisdof, bodydof)
      DO j = 1, Nrd
        IF (casedof(j) /= 2) CYCLE          ! only rotations carry the reference point
        b = bodydof(j)
        IF (b < 1 .OR. b > Nbody) CYCLE
        IF (hasRefBody(b)) CYCLE
        refBody(:,b)  = axisdof(:,j)
        hasRefBody(b) = .TRUE.
      END DO
      DO b = 1, Nbody
        IF (hasRefBody(b) .AND. SUM(ABS(refBody(:,b))) < 1.E-9) hasRefBody(b) = .FALSE.
      END DO
      DEALLOCATE(casedof, bodydof, dirdof, axisdof)
    END IF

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

    ! ---- assemble -----------------------------------------------------------------
    pk   = 0.
    dmax = 0.
    dmax_at = 0.

    OPEN(NEWUNIT=u, FILE=filename, ACTION='WRITE')

    WRITE(u,'(A)') 'TITLE = "NEMOH unified mean drift force - Fx,Fy,Mz far field + '// &
                   'Fz,Mx,My near field - per metre of incident amplitude (a = 1 m)"'
    WRITE(u,'(A)') TRIM(FreqVar_text)//' "Fx (N)" "Fy (N)" "Fz (N)" "Mx (N.m)" "My (N.m)" "Mz (N.m)"'
    WRITE(u,'(A)') '# Combined output: Nemoh.cal "Near-field (pressure integration)" = 2.'
    WRITE(u,'(A)') '#   Fx, Fy, Mz  <- far field    (Kochin spectra / momentum flux, Maruo-Delhommeau)'
    WRITE(u,'(A)') '#   Fz, Mx, My  <- near field   (Pinkster pressure integration)'
    WRITE(u,'(A)') '# The near-field pressure integral is ill conditioned: its waterline (I),'
    WRITE(u,'(A)') '# |grad phi|^2 (II) and d.grad(phi) (III) terms nearly cancel, so the'
    WRITE(u,'(A)') '# horizontal force is taken from the far field, which has no such'
    WRITE(u,'(A)') '# cancellation.  Fz/Mx/My have no far-field counterpart at all.'
    IF (Nbody == 1) THEN
      WRITE(u,'(A)') '# Moments are taken about the COG of the body (Nemoh.cal force cases 4-6):'
      WRITE(u,'(A)') '# the far-field Mz, which is about the mesh origin, has been shifted with'
      WRITE(u,'(A)') '# M_C = M_O - r x F, i.e. the same reference as Nearfield_Force.tec/AQWA.'
    ELSE
      WRITE(u,'(A,I0,A)') '# ', Nbody, ' bodies: ONE total block, moments about the MESH ORIGIN (0,0,0).'
      WRITE(u,'(A)') '# The far field sums every body''s Kochin function, so the horizontal force'
      WRITE(u,'(A)') '# cannot be split per body; Fz/Mx/My are summed from the per-body'
      WRITE(u,'(A)') '# near-field blocks after translating each one to the origin.'
    END IF
    WRITE(u,'(A)') '# The raw Nearfield_Force.tec / Farfield_Force.tec are left untouched.'
    WRITE(u,'(A)') '# For a wave of amplitude a multiply every column by a*a.'

    DO ib = 1, Results%Nbeta

      WRITE(u,'(A,F9.3,A)') 'Zone T="beta = ', Results%beta(ib)*180./PI, ' deg"'

      DO iw = 1, Results%Nw

        fx = FarDrift(1,iw,ib)
        fy = FarDrift(2,iw,ib)
        mz = FarDrift(3,iw,ib)

        IF (Nbody == 1) THEN
          fz = NearDrift(3,iw,ib)
          mx = NearDrift(4,iw,ib)
          my = NearDrift(5,iw,ib)
          IF (hasRefBody(1)) THEN
            ! Mz about the COG, with the far-field horizontal force it belongs to
            d  = refBody(1,1)*fy - refBody(2,1)*fx
            mz = mz - d
            IF (ABS(d) > dmax) THEN
              dmax    = ABS(d)
              dmax_at = Results%beta(ib)*180./PI
            END IF
          END IF
        ELSE
          ! total: vertical triple summed from the per-body blocks, about the origin
          fz = 0. ; mx = 0. ; my = 0.
          DO b = 1, Nbody
            fz = fz + NearDrift(6*(b-1)+3, iw, ib)
            mx = mx + NearDrift(6*(b-1)+4, iw, ib)
            my = my + NearDrift(6*(b-1)+5, iw, ib)
            IF (hasRefBody(b)) THEN
              ! M_O = M_C + r x F on the near-field force of this body
              mx = mx + (refBody(2,b)*NearDrift(6*(b-1)+3, iw, ib) &
                       - refBody(3,b)*NearDrift(6*(b-1)+2, iw, ib))
              my = my + (refBody(3,b)*NearDrift(6*(b-1)+1, iw, ib) &
                       - refBody(1,b)*NearDrift(6*(b-1)+3, iw, ib))
            END IF
          END DO
        END IF

        ROW = (/ fx, fy, fz, mx, my, mz /)
        DO j = 1, 6
          pk(j) = MAX(pk(j), ABS(ROW(j)))
        END DO

        freq = freqVar(iw)
        WRITE(u,'(F14.6,6(X,E14.7))') freq, ROW(1), ROW(2), ROW(3), ROW(4), ROW(5), ROW(6)

      END DO
    END DO

    CLOSE(u)

    DEALLOCATE(refBody, hasRefBody)

    ! ---- console summary ---------------------------------------------------------
    WRITE(*,'(A)') '  [combine] far field (Fx,Fy,Mz) + near field (Fz,Mx,My) written'
    WRITE(msg,'(A,6(A,ES10.3))') '  [combine] peak |Fx|,|Fy|,|Fz|,|Mx|,|My|,|Mz| =', &
         ' ',pk(1), ' ',pk(2), ' ',pk(3), ' ',pk(4), ' ',pk(5), ' ',pk(6)
    WRITE(*,'(A)') TRIM(msg)
    IF (Nbody == 1) THEN
      IF (dmax > 0.) THEN
        WRITE(msg,'(A,ES10.3,A,F7.2,A)') '  [combine] Mz moved from the mesh origin to the COG: '// &
             'max |x_c Fy - y_c Fx| = ', dmax, ' N.m (beta =', dmax_at, ' deg)'
        WRITE(*,'(A)') TRIM(msg)
      ELSE
        WRITE(*,'(A)') '  [combine] Mz needs no reference shift (COG on the z axis)'
      END IF
    ELSE
      WRITE(*,'(A)') '  [combine] multi-body: TOTAL only, moments about the mesh origin'
    END IF

  END SUBROUTINE WRITE_COMBINED_DRIFT

  END MODULE MPP_DriftCombine
