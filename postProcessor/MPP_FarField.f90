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
!   Mean drift force by the far-field (momentum) formulation.
!
!   Maruo (1960), Newman (1967), formula (2.169) of G. Delhommeau's PhD thesis;
!   the same expressions as the validated MATLAB routine of the ECN / Aalborg
!   validation report "Validation of Mean Drift Forces Computed with the BEM Code
!   NEMOH" (J.B. Thomsen, DCE Technical Report No. 215, 2017, eq. 2.1-2.2).
!
!   The total Kochin function is rebuilt from the diffraction and radiation
!   spectra computed by the solver and from the RAOs computed here:
!
!       H(theta) = i*H_D(theta) - sum_j  omega * X_j(beta) * H_Rj(theta)
!
!   (the scattered field is phi_D + sum_j i*omega*X_j*phi_Rj because the radiation
!   potentials are normalised to unit velocity; the overall i of the force formula
!   turns the radiation part into -omega*X_j*H_Rj -- eq. 2.2 with the incident
!   amplitude a = 1 m.  Everything is therefore given for one metre of incident
!   amplitude; multiply by a^2 for amplitude a.  The minus sign is validated
!   against the near-field pressure integration, see MPP_NearField.f90.)
!
!   Mean force in the horizontal plane, per metre of amplitude:
!
!       Fx = -2 pi rho omega cos(beta) Im[H(beta)]
!            + C2 * Int |H(theta)|^2 cos(theta) dtheta
!       Fy = -2 pi rho omega sin(beta) Im[H(beta)]
!            + C2 * Int |H(theta)|^2 sin(theta) dtheta
!       C2 = -2 pi rho k (k0 h)^2 / ( h [ (k h)^2 - (k0 h)^2 + k0 h ] )
!          -> -2 pi rho k in deep water
!
!   The far field is restricted to the three horizontal components (surge, sway,
!   yaw).  Heave, roll and pitch enter only through the RAOs.  The yaw moment is
!   the same momentum balance taken about the vertical axis, but with two
!   differences with respect to the force:
!
!     * the |H|^2 term becomes a phase-gradient (angular momentum) integral,
!       with one power of k removed (the moment arm is a theta-derivative);
!     * there is a contribution at the incident direction beta coming from the
!       interference of the incident wave with the scattered field, which is
!       what makes Mz depend on the choice of the vertical reference axis.
!
!       Mz = (2 pi rho omega / k) Re[ dH/dtheta (beta) ]
!            + (C2 / k) Int Im[ H(theta) dH*/dtheta ] dtheta
!
!   This is eq. (59) of the Capytaine theory manual (B. de Leffe et al.), i.e.
!   eq. (13) of the OrcaWave theory manual and the Newman (1967) far-field form,
!   rewritten in the normalisation of eq. (2.1) here (both coefficients are the
!   force coefficients divided by k, as required by the extra 1/k of a moment).
!   Note that both terms vanish at beta = 0 for a body symmetric about the
!   x-axis, as they must.  The AQWA validation of both terms is summarised in
!   CHANGELOG.md.
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: far-field drift force from the Kochin spectra.
!     - COMPUTE_AND_WRITE_FARFIELD / COMPUTE_DH_DTHETA plus a Tecplot
!       writer.
!--------------------------------------------------------------------------------------

MODULE MPP_FarField

    USE Constants,      ONLY: PI, CZERO, II
    USE MResults,       ONLY: TResults
    USE MEnvironment,   ONLY: TEnvironment, Fun_inverseDispersion
    USE MNemohCal,      ONLY: TNemCal
    USE M_DIRECTORY,    ONLY: DELETE_IF_EXISTS

    IMPLICIT NONE

    PRIVATE
    PUBLIC :: COMPUTE_AND_WRITE_FARFIELD

CONTAINS

    !----------------------------------------------------------------------------------
    !  Read the Kochin dump written by the solver, combine the spectra with the RAOs
    !  and write results/Farfield_Force.tec.
    !
    !  If kochin_file is missing (post-processing restarted after the file has been
    !  consumed) the routine only warns: the other post-processing outputs are
    !  already written and must not be lost.  In that case DRIFT_OUT stays
    !  unallocated, which is how the caller learns that the combined output
    !  (Nemoh.cal near-field = 2) cannot be produced.
    !----------------------------------------------------------------------------------
    SUBROUTINE COMPUTE_AND_WRITE_FARFIELD(namedir, kochin_file, Results, RAOs, Env, InpNEMOHCAL, &
                                          DRIFT_OUT)

        CHARACTER(LEN=*),    INTENT(IN) :: namedir, kochin_file
        TYPE(TResults),      INTENT(IN) :: Results
        COMPLEX, DIMENSION(Results%Nradiation,Results%Nw,Results%Nbeta), &
                             INTENT(IN) :: RAOs
        TYPE(TEnvironment),  INTENT(IN) :: Env
        TYPE(TNemCal),       INTENT(IN) :: InpNEMOHCAL
        ! Optional hand-over of the (3, Nw, Nbeta) far-field solution for the
        ! combined output (Fx, Fy, Mz take the far-field value there).
        REAL, ALLOCATABLE, DIMENSION(:,:,:), INTENT(OUT), OPTIONAL :: DRIFT_OUT

        ! Local variables
        INTEGER                          :: Ntheta, Np, Nrec, iw, ib, j, i, k, u, ios, nbad, ud
        COMPLEX, DIMENSION(:,:), ALLOCATABLE :: HKochin      ! (Ntheta, Nproblems)
        COMPLEX, DIMENSION(:),   ALLOCATABLE :: Htot, dHdt   ! on the theta grid
        COMPLEX                              :: Hbeta, Hpbeta
        REAL,    DIMENSION(:),   ALLOCATABLE :: Theta
        REAL,    DIMENSION(:,:,:), ALLOCATABLE :: Drift      ! (3, Nw, Nbeta): Fx, Fy, Mz
        REAL                                 :: w, kwave, k0, depth, Dfac, C1, C2, C3, C4, amp, ph, thd
        REAL                                 :: beta, span
        CHARACTER(LEN=200)                   :: msg

        Ntheta = Results%Ntheta
        nbad   = 0
        IF (Ntheta <= 0) RETURN

        ! ---- Read the Kochin spectra -------------------------------------------------
        OPEN(NEWUNIT=u, FILE=kochin_file, STATUS='OLD', ACTION='READ', IOSTAT=ios)
        IF (ios /= 0) THEN
            WRITE(*,'(A)') '  [warn]  far-field drift force skipped: '//TRIM(kochin_file)//' not found'
            WRITE(*,'(A)') '          (it is written by the solver and removed once used - rerun the solver)'
            RETURN
        END IF

        READ(u,*) Ntheta, Nrec
        IF (Ntheta /= Results%Ntheta) THEN
            WRITE(*,'(A,I0,A,I0,A)') '  [warn]  far-field drift force skipped: Kochin grid has ', &
                 Ntheta, ' directions, index.dat has ', Results%Ntheta
            CLOSE(u)
            RETURN
        END IF

        Np = Results%Nw*(Results%Nbeta + Results%Nradiation)
        ALLOCATE(HKochin(Ntheta, MAX(Np,1)), Theta(Ntheta))
        HKochin = CZERO
        Theta   = Results%Theta(1:Ntheta)

        DO k = 1, Nrec
            READ(u,*,IOSTAT=ios) i
            IF (ios /= 0) EXIT
            IF (i < 1 .OR. i > Np) THEN
                WRITE(*,'(A,I0)') '  [warn]  far-field: unexpected problem index in Kochin dump: ', i
                EXIT
            END IF
            DO iw = 1, Ntheta
                READ(u,*,IOSTAT=ios) thd, amp, ph
                IF (ios /= 0) EXIT
                ! the grid of index.dat is the reference (preProc writes both)
                IF (ABS(thd - Theta(iw)) > 1.0E-04) nbad = nbad + 1
                HKochin(iw,i) = amp*CEXP(II*ph)
            END DO
            IF (ios /= 0) EXIT
        END DO
        CLOSE(u)

        IF (nbad > 0) &
            WRITE(*,'(A,I0,A)') '  [warn]  far-field: ', nbad, &
                 ' Kochin angles differ from index.dat; index.dat used'
        IF (Nrec < Np) &
            WRITE(*,'(A,I0,A,I0,A)') '  [warn]  far-field: only ', Nrec, ' of ', Np, &
                 ' problems have a Kochin spectrum (is the Kochin switch on for every problem?)'

        ! ---- Sanity check on the theta sweep ----------------------------------------
        span = Theta(Ntheta) - Theta(1)
        IF (ABS(span - 2*PI) > 1.0E-02) THEN
            WRITE(*,'(A,F7.1,A)') '  [warn]  Kochin directions cover only ', span*180./PI, &
                 ' deg; the far-field integral needs a full 360 deg sweep'
            WRITE(*,'(A)') '          (set the Kochin block in Nemoh.cal to e.g. "73 0. 360.")'
        END IF

        ! ---- Far-field force, frequency by frequency --------------------------------
        ALLOCATE(Drift(3, Results%Nw, Results%Nbeta))
        Drift = 0.
        ALLOCATE(Htot(Ntheta), dHdt(Ntheta))

        depth = Env%Depth
        IF (depth == 0.) depth = 0.          ! 0 = infinite depth (INFINITE_DEPTH)

        DO iw = 1, Results%Nw
            w = Results%w(iw)
            kwave = Fun_inverseDispersion(w, depth, Env%g)
            k0 = w*w/Env%g

            ! Second constant of eq. (2.1).  Deep water is the limit h -> infinity,
            ! where (m0h)^2 - (k0h)^2 -> 0 and the depth factor collapses to k^2
            ! (NOT k: the remaining k0 h term in the denominator is what is left).
            ! The limit is written explicitly because h = 0 would divide by zero.
            IF (depth == 0. .OR. kwave*depth >= 20.) THEN
                Dfac = kwave**2
            ELSE
                Dfac = kwave*(k0*depth)**2 / (depth*((kwave*depth)**2 - (k0*depth)**2 + k0*depth))
            END IF
            C1 = -2.*PI*Env%rho*w
            C2 = -2.*PI*Env%rho*Dfac
            ! The yaw coefficients are the force ones divided by k: the moment
            ! integral carries dH/dtheta (one 1/length less) and its incident
            ! term is evaluated on the derivative of H (see the header).
            C3 = C2/kwave                     ! integral of Im[H dH*/dtheta]
            C4 = -C1/kwave                    ! Re[dH/dtheta] at beta

            DO ib = 1, Results%Nbeta
                beta = Results%beta(ib)

                ! Total Kochin function for this incoming direction.
                !
                ! The scattered wave field is  phi_scat = phi_D - sum_j (i w X_j) phi_Rj
                ! (the radiation potentials are normalised to UNIT VELOCITY; with the
                !  harmonic convention exp(-i w t) the velocity amplitude of a motion
                !  of displacement amplitude X_j is -i w X_j, hence the radiated
                !  potential is -i w X_j * phi_Rj).
                ! In the convention of the force formula below (an overall factor i on
                ! the Kochin spectrum) this reads, in solver units:
                !       Htot = i*H_D + w * sum_j X_j H_Rj
                ! (validated against the near-field pressure integration on a fine
                !  bottom-seated cylinder: unit-motion surge/pitch increments match
                !  within a few percent with this sign; the opposite sign diverges).
                Htot = II*HKochin(:, (iw-1)*(Results%Nbeta+Results%Nradiation) + ib)
                DO j = 1, Results%Nradiation
                    Htot = Htot + w*RAOs(j,iw,ib) &
                         * HKochin(:, (iw-1)*(Results%Nbeta+Results%Nradiation) + Results%Nbeta + j)
                END DO

                CALL COMPUTE_DH_DTHETA(Theta, Htot, Ntheta, dHdt)
                Hbeta = INTERPOLATE_H(Theta, Htot, Ntheta, beta)

                Drift(1,iw,ib) = C1*COS(beta)*AIMAG(Hbeta) &
                               + C2*TRAPZ_WEIGHTED(Theta, ABS(Htot)**2*COS(Theta), Ntheta)
                Drift(2,iw,ib) = C1*SIN(beta)*AIMAG(Hbeta) &
                               + C2*TRAPZ_WEIGHTED(Theta, ABS(Htot)**2*SIN(Theta), Ntheta)
                ! Yaw: the incident-direction term needs dH/dtheta at beta, the
                ! integral one the phase gradient Im[H dH*/dtheta] over theta.
                Hpbeta = INTERPOLATE_H(Theta, dHdt, Ntheta, beta)
                Drift(3,iw,ib) = C4*REAL(Hpbeta) &
                               + C3*TRAPZ_WEIGHTED(Theta, AIMAG(Htot*CONJG(dHdt)), Ntheta)
            END DO
        END DO

        DEALLOCATE(Htot, dHdt)

        ! ---- Output -----------------------------------------------------------------
        CALL WRITE_FARFIELD_TEC(TRIM(namedir)//'/Farfield_Force.tec', Drift, Results, InpNEMOHCAL)

        ! Hand the solution over before the buffer goes: the combined writer
        ! (near-field = 2) takes Fx, Fy and Mz from here.
        IF (PRESENT(DRIFT_OUT)) THEN
            ALLOCATE(DRIFT_OUT(3, Results%Nw, Results%Nbeta))
            DRIFT_OUT = Drift
        END IF

        ! The Kochin dump is an internal hand-over: once the far-field file exists it
        ! has no further use and results/ keeps only the final product.
        CALL DELETE_IF_EXISTS(kochin_file)

        WRITE(msg,'(A,ES11.3,A,ES11.3,A,ES11.3,A)') '  [farfield] drift force written (last case: Fx=', &
             Drift(1,Results%Nw,1), ' N, Fy=', Drift(2,Results%Nw,1), ' N, Mz=', Drift(3,Results%Nw,1)
        WRITE(*,'(A)') TRIM(msg)//' N.m  per m of amplitude)'

        DEALLOCATE(HKochin, Theta, Drift)

    END SUBROUTINE COMPUTE_AND_WRITE_FARFIELD

    !----------------------------------------------------------------------------------
    !  dH/dtheta by central differences on the (periodic) theta grid.
    !  A closed grid (theta(N) = theta(1) + 2 pi) repeats its first point at the
    !  end; the difference there is taken across the period.
    !----------------------------------------------------------------------------------
    SUBROUTINE COMPUTE_DH_DTHETA(Theta, H, N, dH)

        INTEGER,            INTENT(IN)  :: N
        REAL, DIMENSION(N), INTENT(IN)  :: Theta
        COMPLEX, DIMENSION(N), INTENT(IN)  :: H
        COMPLEX, DIMENSION(N), INTENT(OUT) :: dH

        INTEGER :: i, im, ip
        REAL    :: tm, tp, d
        LOGICAL :: closed

        ! A closed grid repeats its first point at the end (0 ... 360 deg):
        ! points 1..N-1 already form the full period, so the ends wrap on N-1.
        closed = ABS(Theta(N) - Theta(1) - 2.*PI) < 1.0E-03

        IF (closed) THEN
            DO i = 1, N-1
                IF (i == 1) THEN
                    im = N - 1
                    tm = Theta(i) - Theta(N-1) + 2.*PI
                ELSE
                    im = i - 1
                    tm = Theta(i) - Theta(i-1)
                END IF
                IF (i == N-1) THEN
                    ip = 1
                    tp = Theta(1) + 2.*PI - Theta(i)
                ELSE
                    ip = i + 1
                    tp = Theta(i+1) - Theta(i)
                END IF
                dH(i) = (H(ip) - H(im))/(tp + tm)
            END DO
            dH(N) = dH(1)
        ELSE
            DO i = 1, N
                IF (i == 1) THEN
                    d = Theta(2) - Theta(1)
                    dH(i) = (H(2) - H(1))/d
                ELSE IF (i == N) THEN
                    d = Theta(N) - Theta(N-1)
                    dH(i) = (H(N) - H(N-1))/d
                ELSE
                    dH(i) = (H(i+1) - H(i-1))/(Theta(i+1) - Theta(i-1))
                END IF
            END DO
        END IF

    END SUBROUTINE COMPUTE_DH_DTHETA

    !----------------------------------------------------------------------------------
    !  Complex value of H at angle x, linearly interpolated on the periodic grid.
    !  Real and imaginary parts are interpolated separately, so a phase jump of the
    !  atan2 representation cannot spoil the result.
    !----------------------------------------------------------------------------------
    COMPLEX FUNCTION INTERPOLATE_H(Theta, H, N, x) RESULT(hx)

        INTEGER,            INTENT(IN) :: N
        REAL, DIMENSION(N), INTENT(IN) :: Theta
        COMPLEX, DIMENSION(N), INTENT(IN) :: H
        REAL,               INTENT(IN) :: x

        INTEGER :: i
        REAL    :: xx, t

        ! bring x into [Theta(1), Theta(1)+2pi)
        xx = x
        DO WHILE (xx < Theta(1))
            xx = xx + 2.*PI
        END DO
        DO WHILE (xx >= Theta(1) + 2.*PI)
            xx = xx - 2.*PI
        END DO

        ! last segment wraps to the first point of the next period
        IF (xx >= Theta(N)) THEN
            t  = (xx - Theta(N))/(Theta(1) + 2.*PI - Theta(N))
            hx = H(N) + (H(1) - H(N))*t
            RETURN
        END IF

        DO i = 1, N-1
            IF (xx >= Theta(i) .AND. xx <= Theta(i+1)) THEN
                t  = (xx - Theta(i))/(Theta(i+1) - Theta(i))
                hx = H(i) + (H(i+1) - H(i))*t
                RETURN
            END IF
        END DO

        hx = H(1)      ! cannot happen for a monotonic grid

    END FUNCTION INTERPOLATE_H

    !----------------------------------------------------------------------------------
    !  Trapezoidal rule on the (possibly non uniform) theta grid.
    !----------------------------------------------------------------------------------
    REAL FUNCTION TRAPZ_WEIGHTED(Theta, F, N) RESULT(s)

        INTEGER,            INTENT(IN) :: N
        REAL, DIMENSION(N), INTENT(IN) :: Theta, F
        INTEGER :: i
        REAL    :: d

        s = 0.
        DO i = 1, N-1
            d = Theta(i+1) - Theta(i)
            s = s + 0.5*(F(i) + F(i+1))*d
        END DO
        IF (N == 1) s = F(1)*2.*PI

    END FUNCTION TRAPZ_WEIGHTED

    !----------------------------------------------------------------------------------
    !  results/Farfield_Force.tec
    !----------------------------------------------------------------------------------
    SUBROUTINE WRITE_FARFIELD_TEC(filename, Drift, Results, InpNEMOHCAL)

        CHARACTER(LEN=*),       INTENT(IN) :: filename
        TYPE(TResults),         INTENT(IN) :: Results
        TYPE(TNemCal),          INTENT(IN) :: InpNEMOHCAL
        REAL, DIMENSION(3, Results%Nw, Results%Nbeta), INTENT(IN) :: Drift

        INTEGER :: iw, ib, u
        REAL    :: freq
        REAL, DIMENSION(Results%Nw) :: freqVar
        CHARACTER(LEN=23) :: FreqVar_text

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

        OPEN(NEWUNIT=u, FILE=filename, ACTION='WRITE')
        WRITE(u,'(A)') 'TITLE = "NEMOH far-field mean drift force - per metre of incident amplitude (a = 1 m)"'
        WRITE(u,'(A)') TRIM(FreqVar_text)//' "Fx (N)" "Fy (N)" "Mz (N.m)"'
        WRITE(u,'(A)') '# Far-field (Maruo/Delhommeau, Newman for Mz). For a wave of amplitude a, multiply by a*a.'
        WRITE(u,'(A)') '# Fx, Fy: horizontal drift force; Mz: yaw drift moment (Rz) about the vertical'
        WRITE(u,'(A)') '# axis through (x,y) = (0,0), i.e. the origin of the mesh coordinates.'
        WRITE(u,'(A)') '# Excitation force and RAOs must be consistent: the far-field needs the RAO (Switch_RAO = 1).'

        DO ib = 1, Results%Nbeta
            WRITE(u,'(A,F9.3,A,I6,A)') 'Zone t="beta = ', Results%beta(ib)*180./PI, &
                 ' deg",I=', Results%Nw, ',F=POINT'
            DO iw = 1, Results%Nw
                freq = freqVar(iw)
                WRITE(u,'(F14.6,3(X,E14.7))') freq, Drift(1,iw,ib), Drift(2,iw,ib), Drift(3,iw,ib)
            END DO
        END DO
        CLOSE(u)

    END SUBROUTINE WRITE_FARFIELD_TEC

END MODULE MPP_FarField
