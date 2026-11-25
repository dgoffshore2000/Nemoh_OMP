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
!   - A. Babarit / Ecole Centrale de Nantes
!   - C. Peyrard / EDF R&D
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - SaveTResults rewritten: per-(body, dof) column labels,
!       dof_map.dat and one split file per body for multi-body cases;
!       the single-body layout is kept byte-identical.
!     - The NaN scan now runs before the first file is written and
!       covers the whole matrix, not only the diagonal; a NaN is an
!       error, not a warning.
!     - SCAN_HYDRO_RESULTS added for the hydrostatic summary.
!--------------------------------------------------------------------------------------

    MODULE MResults

    USE M_REPORT, ONLY: REPORT_TAG, REPORT_ITEM, REPORT_LINE
    USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT

    TYPE TResults
        INTEGER :: Nw,Nbeta,Nradiation,Nintegration
        REAL,DIMENSION(:),ALLOCATABLE :: w
        INTEGER,DIMENSION(:,:),ALLOCATABLE :: IndxForce
        INTEGER,DIMENSION(:,:),ALLOCATABLE :: IndxRadiation
        REAL,DIMENSION(:),ALLOCATABLE :: beta
        COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: DiffractionForce
        COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: FroudeKrylovForce
        REAL,DIMENSION(:,:,:),ALLOCATABLE :: AddedMass
        REAL,DIMENSION(:,:,:),ALLOCATABLE :: RadiationDamping
        INTEGER :: Ntheta
        REAL,DIMENSION(:),ALLOCATABLE :: Theta
        COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: HKochinDiffraction
        COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: HKochinRadiation
    END TYPE TResults
!
    CONTAINS
!
!       Operators for creation, copy, initialisation and destruction
!
        SUBROUTINE CreateTResults(Results,Nw,Nbeta,Nradiation,Nintegration,Ntheta)
        IMPLICIT NONE
        TYPE(TResults) :: Results
        INTEGER :: Nw,Nbeta,Nradiation,Nintegration,Ntheta
        Results%Nw=Nw
        Results%Nbeta=Nbeta
        Results%Nradiation=Nradiation
        Results%Nintegration=Nintegration
        ALLOCATE(Results%w(Nw),Results%IndxForce(Nintegration,3),Results%beta(Nbeta),Results%IndxRadiation(Nintegration,3))
        ALLOCATE(Results%DiffractionForce(Nw,Nbeta,Nintegration),Results%FroudeKrylovForce(Nw,Nbeta,Nintegration))
        ALLOCATE(Results%AddedMass(Nw,Nradiation,Nintegration),Results%RadiationDamping(Nw,Nradiation,Nintegration))
        Results%Ntheta=Ntheta
        IF (Results%Ntheta.GT.0) THEN
            ALLOCATE(Results%Theta(Ntheta),Results%HKochinDiffraction(Nw,Nbeta,Ntheta),Results%HKochinRadiation(Nw,Nradiation,Ntheta))
        END IF
        END SUBROUTINE CreateTResults
!       ---
        SUBROUTINE CopyTResults(ResultsTarget,ResultsSource)
        IMPLICIT NONE
        INTEGER :: i,j,k
        TYPE(TResults) :: ResultsTarget,ResultsSource
        CALL CreateTResults(ResultsTarget,ResultsSource%Nw,ResultsSource%Nbeta,ResultsSource%Nradiation,ResultsSource%Nintegration,ResultsSource%Ntheta)
        DO i=1,ResultsTarget%Nw
            ResultsTarget%w(i)=ResultsSource%w(i)
        END DO
        DO i=1,ResultsTarget%Nbeta
            ResultsTarget%beta(i)=ResultsSource%beta(i)
        END DO
        DO i=1,ResultsTarget%Nintegration
            DO j=1,3
                ResultsTarget%IndxForce(i,j)=ResultsSource%IndxForce(i,j)
                ResultsTarget%IndxRadiation(i,j)=ResultsSource%IndxRadiation(i,j)
            END DO
        END DO
        DO j=1,ResultsTarget%Nw
            DO i=1,ResultsTarget%Nbeta
                DO k=1,ResultsTarget%Nintegration
                    ResultsTarget%DiffractionForce(j,i,k)=ResultsSource%DiffractionForce(j,i,k)
                    ResultsTarget%FroudeKrylovForce(j,i,k)=ResultsSource%FroudeKrylovForce(j,i,k)
                END DO
            END DO
            DO i=1,ResultsTarget%Nradiation
                DO k=1,ResultsTarget%Nintegration
                    ResultsTarget%AddedMass(j,i,k)=ResultsSource%AddedMass(j,i,k)
                    ResultsTarget%RadiationDamping(j,i,k)=ResultsSource%RadiationDamping(j,i,k)
                END DO
            END DO
        END DO
        DO k=1,ResultsTarget%Ntheta
            ResultsTarget%Theta(k)=ResultsSource%Theta(k)
            DO j=1,ResultsTarget%Nw
                DO i=1,ResultsTarget%Nbeta
                    ResultsTarget%HKochinDiffraction(j,i,k)=ResultsSource%HKochinDiffraction(j,i,k)
                END DO
                DO i=1,ResultsTarget%Nradiation
                    ResultsTarget%HKochinRadiation(j,i,k)=ResultsSource%HKochinRadiation(j,i,k)
                END DO
            END DO
        END DO
        END SUBROUTINE CopyTResults
!       ---
        SUBROUTINE ReadTResults(Results,namefile,nameindex,namefileFK)
        IMPLICIT NONE
        TYPE(TResults) :: Results
        CHARACTER(LEN=*) :: namefile,nameindex,namefileFK
        INTEGER :: Nw,Nbeta,Nradiation,Nintegration,Ntheta
        INTEGER :: i,j,k,c
        REAL,DIMENSION(:),ALLOCATABLE :: line
        OPEN(10,FILE=nameindex)
        READ(10,*) Nw,Nbeta,Nradiation,Nintegration,Ntheta
        CALL CreateTResults(Results,Nw,Nbeta,Nradiation,Nintegration,Ntheta)
        READ(10,*)
        DO k=1,Nintegration
            READ(10,*) Results%IndxForce(k,1),Results%IndxForce(k,2),Results%IndxForce(k,3)
        END DO
        READ(10,*)
        DO k=1,Nradiation
            READ(10,*) Results%IndxRadiation(k,1),Results%IndxRadiation(k,2),Results%IndxRadiation(k,3)
        END DO
        READ(10,*) (Results%beta(k),k=1,Nbeta)
        READ(10,*) (Results%w(k),k=1,Nw)
        READ(10,*) (Results%theta(k),k=1,Ntheta)
        CLOSE(10)

        ALLOCATE(line(2*Nintegration))
        OPEN(10,FILE=namefile)
        READ(10,*)
            DO i=1,Nw
                 DO j=1,Nbeta
                    READ(10,*) (line(c),c=1,2*Nintegration)
                    DO k=1,Nintegration
                        Results%DiffractionForce(i,j,k)=line(2*k-1)*CEXP(CMPLX(0.,1.)*line(2*k))
                    END DO
                 END DO
                 DO j=1,Nradiation
                    READ(10,*) (line(c),c=1,2*Nintegration)
                    DO k=1,Nintegration
                        Results%AddedMass(i,j,k)=line(2*k-1)
                        Results%RadiationDamping(i,j,k)=line(2*k)
                    END DO
                 END DO
            END DO
        CLOSE(10)
        DEALLOCATE(line)
        ALLOCATE(line(2*Nintegration+1))
        OPEN(10,FILE=namefileFK)
        READ(10,*)
        DO k=1,Nintegration
            READ(10,*)
        END DO
        DO j=1,Nbeta
            READ(10,*)
            DO i=1,Nw
                READ(10,*) (line(k),k=1,1+2*Nintegration)
                c=2
                DO k=1,Nintegration
                    Results%FroudeKrylovForce(i,j,k)=line(c)*CEXP(CMPLX(0.,1.)*line(c+1))
                    c=c+2
                END DO
            END DO
        END DO
        CLOSE(10)
        DEALLOCATE(line)
        END SUBROUTINE ReadTResults
!       ---
        SUBROUTINE SaveTResults(Results,namedir,InpNEMOHCAL)
        USE MNemohCal,              ONLY:TNemCal
        USE MEnvironment,           ONLY:Phase_Ref_Shift,Shifted_Phase
        IMPLICIT NONE
        TYPE(TResults) :: Results
        TYPE(TNemCal)  :: InpNEMOHCAL
        REAL,DIMENSION(Results%Nw)::freqVar
        CHARACTER(LEN=*) :: namedir
        CHARACTER(LEN=23) :: FreqVar_text
        INTEGER :: i,j,k,l
        INTEGER :: Nbody,kdof
        CHARACTER(LEN=65535) :: HEADER
        CHARACTER(LEN=80) :: TMP
        CHARACTER(LEN=64) :: FMTSTR
        CHARACTER(LEN=6) :: XYZD
        REAL :: PI
        ! Phase reference of the complex results (Nemoh.cal: 0 = origin,
        ! 1 = COG of each body) and the row buffer the shifted phases are
        ! assembled in.
        REAL, ALLOCATABLE :: DPH(:,:,:)
        REAL, ALLOCATABLE :: ROWV(:)
        COMPLEX :: ZEX
        INTEGER :: ib
        PI=4.*ATAN(1.0)
!       Multi-body readability: every output file labels its columns with the
!       (body, dof) pair taken from results/index.dat.  For a single body the
!       historical layout and header text are kept byte-identical.
        Nbody = MAXVAL(Results%IndxForce(:,2))

        ! ---- phase reference of the first-order complex results ------------
        ! DPH is always allocated and stays 0 for the origin reference, so the
        ! write statements below need no branch and the default run keeps
        ! producing the historical bytes.  0 = origin is also what every
        ! Nemoh.cal without the optional line asks for.
        ALLOCATE(DPH(Results%Nw,Results%Nbeta,MAX(Nbody,1)))
        DPH = 0.
        IF (InpNEMOHCAL%OptOUTPUT%PhaseRef == 1) THEN
          DO ib=1,MIN(Nbody,SIZE(InpNEMOHCAL%bodyinput))
            DO i=1,Results%Nw
              DO j=1,Results%Nbeta
                DPH(i,j,ib) = Phase_Ref_Shift(InpNEMOHCAL%Env,Results%w(i),    &
                                              Results%beta(j),                 &
                                              InpNEMOHCAL%bodyinput(ib)%COG(1),&
                                              InpNEMOHCAL%bodyinput(ib)%COG(2))
              END DO
            END DO
          END DO
        END IF
        ALLOCATE(ROWV(2*Results%Nintegration))

        ! The sanity scan runs BEFORE the first file is written: a NaN in the
        ! database used to be reported after CA.dat and the .tec files had
        ! already been written, i.e. the run produced a full set of plausible
        ! looking results and a one-line warning.  Now nothing is written when
        ! the database is invalid.
        CALL SCAN_HYDRO_RESULTS(Results)

        IF (InpNEMOHCAL%OptOUTPUT%FreqType==1) THEN
            FreqVar_text='VARIABLES="w (rad/s)"'
            freqVar=Results%w
        ELSEIF (InpNEMOHCAL%OptOUTPUT%FreqType==2) THEN
            FreqVar_text='VARIABLES="f (Hz)"'
            freqVar=Results%w/2/PI
        ELSEIF (InpNEMOHCAL%OptOUTPUT%FreqType==3) THEN
            FreqVar_text='VARIABLES="T (s)"'
            freqVar=2*PI/Results%w
        ENDIF


        OPEN(10,FILE=namedir//'/RadiationCoefficients.tec')
        WRITE(10,'(A)') FreqVar_text
        IF (Nbody <= 1) THEN
            DO k=1,Results%Nintegration
                WRITE(10,'(A,I4,I4,A,I4,I4,A)') '"A',Results%IndxForce(k,2),Results%IndxForce(k,3),'" "B',Results%IndxForce(k,2),Results%IndxForce(k,3),'"'
            END DO
        ELSE
            ! Multi-body: tag every variable with its body and DOF number, e.g.
            ! "A_b2_d3" = added mass of body 2 in heave due to motion of body 2.
            DO k=1,Results%Nintegration
                WRITE(10,'(A,I0,A,I0,A,I0,A,I0,A)') '"A_b',Results%IndxForce(k,2),'_d',Results%IndxForce(k,3), &
                    '" "B_b',Results%IndxForce(k,2),'_d',Results%IndxForce(k,3),'"'
            END DO
        END IF
        DO j=1,Results%Nradiation
            WRITE(10,'(A,I4,A,I4,A,I6,A)') 'Zone t="Motion of body ',Results%IndxRadiation(j,2),' in DoF',Results%IndxRadiation(j,3),'",I=',Results%Nw,',F=POINT'
            DO i=1,Results%Nw
                WRITE(10,'(10000(X,E14.7))') freqVar(i),(Results%AddedMass(i,j,k),Results%RadiationDamping(i,j,k),k=1,Results%Nintegration)
            END DO
        END DO
        CLOSE(10)
        OPEN(10,FILE=namedir//'/DiffractionForce.tec')
        WRITE(10,'(A)') FreqVar_text
        IF (Nbody <= 1) THEN
            DO k=1,Results%Nintegration
                WRITE(10,'(A,I4,I4,A,I4,I4,A)') '"abs(F',Results%IndxForce(k,2),Results%IndxForce(k,3),')" "angle(F',Results%IndxForce(k,2),Results%IndxForce(k,3),')"'
            END DO
        ELSE
            DO k=1,Results%Nintegration
                WRITE(10,'(A,I0,A,I0,A,I0,A,I0,A)') '"abs(F_b',Results%IndxForce(k,2),'_d',Results%IndxForce(k,3), &
                    ')" "angle(F_b',Results%IndxForce(k,2),'_d',Results%IndxForce(k,3),')"'
            END DO
        END IF
        DO j=1,Results%Nbeta
            WRITE(10,'(A,F7.3,A,I6,A)') 'Zone t="Diffraction force - beta = ',Results%beta(j)*180./(4.*ATAN(1.0)),' deg",I=',Results%Nw,',F=POINT'
            DO i=1,Results%Nw
                DO k=1,Results%Nintegration
                    ROWV(2*k-1) = ABS(Results%DiffractionForce(i,j,k))
                    ROWV(2*k)   = Shifted_Phase(Results%DiffractionForce(i,j,k), &
                                                DPH(i,j,Results%IndxForce(k,2)))
                END DO
                WRITE(10,'(10000(X,E14.7))') freqVar(i),(ROWV(k),k=1,2*Results%Nintegration)
            END DO
        END DO
        CLOSE(10)
        OPEN(10,FILE=namedir//'/ExcitationForce.tec')
        WRITE(10,'(A)') FreqVar_text
        IF (Nbody <= 1) THEN
            DO k=1,Results%Nintegration
                WRITE(10,'(A,I4,I4,A,I4,I4,A)') '"abs(F',Results%IndxForce(k,2),Results%IndxForce(k,3),')" "angle(F',Results%IndxForce(k,2),Results%IndxForce(k,3),')"'
            END DO
        ELSE
            DO k=1,Results%Nintegration
                WRITE(10,'(A,I0,A,I0,A,I0,A,I0,A)') '"abs(F_b',Results%IndxForce(k,2),'_d',Results%IndxForce(k,3), &
                    ')" "angle(F_b',Results%IndxForce(k,2),'_d',Results%IndxForce(k,3),')"'
            END DO
        END IF
        DO j=1,Results%Nbeta
            WRITE(10,'(A,F7.3,A,I6,A)') 'Zone t="Excitation force - beta = ',Results%beta(j)*180./(4.*ATAN(1.0)),' deg",I=',Results%Nw,',F=POINT'
            DO i=1,Results%Nw
                DO k=1,Results%Nintegration
                    ZEX = Results%DiffractionForce(i,j,k)+Results%FroudeKrylovForce(i,j,k)
                    ROWV(2*k-1) = ABS(ZEX)
                    ROWV(2*k)   = Shifted_Phase(ZEX,DPH(i,j,Results%IndxForce(k,2)))
                END DO
!       Adrien Combourieu: in ExcitationForce.tec, the phase is given in radians.
                WRITE(10,'(10000(X,E14.7))') freqVar(i),(ROWV(k),k=1,2*Results%Nintegration)
            END DO
        END DO
        CLOSE(10)
!       Added by Christophe Peyrard
!       Save hydrodynamic database with Aquaplus format
        OPEN(10,FILE=namedir//'/CA.dat')
        WRITE(10,'(A,I5)') 'Nb de frequency : ',Results%Nw
        DO l=1,Results%Nw
          WRITE(10,'(F7.4)') Results%w(l)
          DO j=1,Results%Nradiation
!             One line per radiating DOF.  The old '(6(...))' format relied on
!             Nintegration=6; with N bodies the extra values silently spilled
!             onto continuation lines (format reversion) and broke the layout.
              WRITE(10,'(10000(X,E13.6))') (Results%RadiationDamping(l,j,k),k=1,Results%Nintegration)
          END DO
        END DO
        CLOSE(10)
        OPEN(10,FILE=namedir//'/CM.dat')
        WRITE(10,'(A,I5)') 'Nb de frequency : ',Results%Nw
        DO l=1,Results%Nw
          WRITE(10,'(F7.4)') Results%w(l)
          DO j=1,Results%Nradiation
              WRITE(10,'(10000(X,E13.6))') (Results%AddedMass(l,j,k),k=1,Results%Nintegration)
          END DO
        END DO
        CLOSE(10)
        OPEN(10,FILE=namedir//'/Fe.dat')
        IF (Nbody <= 1) THEN
            WRITE(10,'(A)') 'VARIABLES="Frequency (rad/s)" "|Fx| (N/m)" "|Fy| (N/m)" "|Fz| (N/m)" "|Cx| (N)" "|Cy| (N)" "|Cz| (N)" "ang(Fx) (°)" "ang(Fy) (°)" "ang(Fz) (°)" "ang(Cx) (°)" "ang(Cy) (°)" "ang(Cz) (°)"'
            WRITE(10,'(A,I2,A)') 'Zone t="Corps ',1,'"'
        ELSE
            ! Multi-body: the historical 13-variable header described one body
            ! only, while the data lines carry 6*Nbody force components.  Build
            ! the header from index.dat so every column is labelled, e.g.
            ! "|Fz_b2_d3| (N/m)" / "ang(Fz_b2_d3) (deg)".
            HEADER = TRIM(FreqVar_text)
            DO k=1,Results%Nintegration
                kdof = Results%IndxForce(k,3)
                IF (kdof <= 3) THEN
                    XYZD = 'F'//ACHAR(119+kdof)  ! Fx / Fy / Fz
                    WRITE(TMP,'(A,A,A,I0,A,I0,A)') '"|',TRIM(XYZD),'_b',Results%IndxForce(k,2), &
                        '_d',kdof,'| (N/m)"'
                ELSE
                    XYZD = 'C'//ACHAR(119+kdof-3) ! Cx / Cy / Cz
                    WRITE(TMP,'(A,A,A,I0,A,I0,A)') '"|',TRIM(XYZD),'_b',Results%IndxForce(k,2), &
                        '_d',kdof,'| (N)"'
                END IF
                HEADER = TRIM(HEADER)//' '//TRIM(TMP)
            END DO
            DO k=1,Results%Nintegration
                kdof = Results%IndxForce(k,3)
                IF (kdof <= 3) THEN
                    XYZD = 'F'//ACHAR(119+kdof)
                ELSE
                    XYZD = 'C'//ACHAR(119+kdof-3)
                END IF
                WRITE(TMP,'(A,A,A,I0,A,I0,A)') '"ang(',TRIM(XYZD),'_b',Results%IndxForce(k,2), &
                    '_d',kdof,') (deg)"'
                HEADER = TRIM(HEADER)//' '//TRIM(TMP)
            END DO
            WRITE(10,'(A)') TRIM(HEADER)
        END IF
        DO j=1,Results%Nbeta
            WRITE(10,'(A,F7.3,A,I6,A)') 'Zone t="Excitation force - beta = ',Results%beta(j)*180./PI,' deg",I=',Results%Nw,',F=POINT'
            DO l=1,Results%Nw
!           Be careful of the phase referential when comparing with Aquaplus
!           In Nemoh, PHI = -g/w * CIH CEXP(k.x), so ETA= i w/g * PHI = -i CEXP(k.x)
!           Thus, in time domain ETA = sin(k.x -wt)
!           Forces/Phase shift in Fe.dat are given with the following form : F= Force * sin(-wt-phase), so a phase shift of -PI/2 is necessary
!           The historical '(6(...),6(...))' format relied on Nintegration=6:
!           with more DOFs the format reversed and the row split across two
!           records.  Build the format string from Nintegration so the row is
!           always one record, and identical to the old bytes for one body.
                WRITE(FMTSTR,'(A,I0,A,I0,A)') '(F7.4,',Results%Nintegration, &
                    '(X,E13.6),',Results%Nintegration,'(X,F7.2))'
                DO k=1,Results%Nintegration
                    ZEX = Results%DiffractionForce(l,j,k)+Results%FroudeKrylovForce(l,j,k)
                    ROWV(k)                        = ABS(ZEX)
                    ROWV(Results%Nintegration+k)   = 180.D0/PI*                       &
                        Shifted_Phase(ZEX,DPH(l,j,Results%IndxForce(k,2)))
                END DO
                WRITE(10,FMTSTR) Results%w(l),(ROWV(k),k=1,Results%Nintegration),  &
                                 (ROWV(Results%Nintegration+k),k=1,Results%Nintegration)

            END DO
        END DO
        CLOSE(10)
!       End of addition
!       Sanity scan of the hydrodynamic database (negative damping, NaN,
!       frequency jumps).  These defects used to be found by plotting by hand;
!       catching them here puts the warning straight into the console/logfile.
!       Machine-readable DOF map: joins the column order of every result file
!       to (body, dof) pairs without parsing index.dat.
        CALL WRITE_DOF_MAP(Results,namedir)
!       Multi-body readability: additionally write one compact file per body
!       (column width independent of the body count).  No-op for one body.
        IF (Nbody > 1) CALL WRITE_MULTIBODY_SPLIT(Results,namedir,InpNEMOHCAL,DPH)
        DEALLOCATE(DPH,ROWV)
        END SUBROUTINE SaveTResults
!       ---
!       Write results/dof_map.dat: one line per global DOF, giving the body and
!       the DOF-within-body it corresponds to.  This is the column order of
!       Forces.dat (complex pairs), CA.dat/CM.dat (columns), the .tec files,
!       Fe.dat and RAO.dat; Nearfield_Force.tec uses 6 consecutive columns per
!       body in the same body order.
        SUBROUTINE WRITE_DOF_MAP(Results,namedir)
        IMPLICIT NONE
        TYPE(TResults) :: Results
        CHARACTER(LEN=*) :: namedir
        INTEGER :: k
        CHARACTER(LEN=12) :: NM(6)
        NM = (/ 'Surge (X)   ','Sway (Y)    ','Heave (Z)   ', &
                'Roll (phi)  ','Pitch(theta)','Yaw (psi)   ' /)
        OPEN(10,FILE=namedir//'/dof_map.dat')
        WRITE(10,'(A)') '# Global DOF order = the "--- Force ---" block of results/index.dat.'
        WRITE(10,'(A)') '# Column order of: Forces.dat (real/imag pairs), CA.dat & CM.dat (columns),'
        WRITE(10,'(A)') '# RadiationCoefficients.tec, Diffraction/ExcitationForce.tec, Fe.dat, RAO.dat.'
        WRITE(10,'(A)') '# Nearfield_Force.tec uses 6 consecutive columns per body, same body order.'
        WRITE(10,'(A)') '# global_dof  body  dof_in_body  label'
        DO k=1,Results%Nintegration
            WRITE(10,'(3(I6,X),A)') k, Results%IndxForce(k,2), Results%IndxForce(k,3), &
                TRIM(NM(Results%IndxForce(k,3)))
        END DO
        CLOSE(10)
        END SUBROUTINE WRITE_DOF_MAP
!       ---
!       Multi-body readability: the wide .tec tables grow by 12 columns per
!       body, which makes them impractical to read beyond two bodies.  These
!       per-body companions keep a CONSTANT width (13 columns) whatever the
!       body count - the body count only adds files, never columns:
!         Excitation_b<k>.tec    - excitation force on body k (lossless split
!                                  of ExcitationForce.tec, phase in radians)
!         RadiationDiag_b<k>.tec - DIAGONAL of the radiation matrices of body k
!                                  (A_dd, B_dd for its 6 DOFs), quick glance
!                                  only - the complete entries are in the two
!                                  files below.
!         Radiation_b<k>.dat     - COMPLETE coupling of body k to every body j,
!                                  printed as 6x6 A/B blocks (constant width)
!         RadiationMatrix.dat    - COMPLETE matrices as a long table
!                                  (w, rad_body, rad_dof, force_body, force_dof,
!                                  A, B); no width growth, any body count.
        SUBROUTINE WRITE_MULTIBODY_SPLIT(Results,namedir,InpNEMOHCAL,DPH)
        USE MNemohCal,              ONLY:TNemCal
        USE MEnvironment,           ONLY:Shifted_Phase
        IMPLICIT NONE
        TYPE(TResults) :: Results
        TYPE(TNemCal)  :: InpNEMOHCAL
        CHARACTER(LEN=*) :: namedir
        ! Phase offset per (frequency, heading, body), built by SaveTResults.
        REAL, INTENT(IN) :: DPH(Results%Nw,Results%Nbeta,*)
        INTEGER :: Nbody,i,j,b,d,jb,dd,jr,kf,iw,Ndv,Nrv
        INTEGER,ALLOCATABLE :: GLOB(:,:),JRAD(:,:)
        REAL,DIMENSION(12) :: ROWV
        COMPLEX :: ZEX
        REAL,DIMENSION(Results%Nw) :: freqVar
        CHARACTER(LEN=23) :: FreqVar_text
        CHARACTER(LEN=256):: FNB
        CHARACTER(LEN=65535):: HEADER
        CHARACTER(LEN=64) :: TMP
        REAL :: PI
        PI=4.*ATAN(1.0)
        Nbody=MAXVAL(Results%IndxForce(:,2))
        Ndv=MAXVAL(Results%IndxForce(:,3))
        Nrv=MAXVAL(Results%IndxRadiation(:,3))
        ALLOCATE(GLOB(Nbody,Ndv),JRAD(Nbody,Nrv))
        GLOB=0 ; JRAD=0
        DO i=1,Results%Nintegration
            GLOB(Results%IndxForce(i,2),Results%IndxForce(i,3))=i
        END DO
        DO j=1,Results%Nradiation
            JRAD(Results%IndxRadiation(j,2),Results%IndxRadiation(j,3))=j
        END DO
        IF (InpNEMOHCAL%OptOUTPUT%FreqType==2) THEN
            FreqVar_text='VARIABLES="f (Hz)"' ; freqVar=Results%w/2/PI
        ELSEIF (InpNEMOHCAL%OptOUTPUT%FreqType==3) THEN
            FreqVar_text='VARIABLES="T (s)"'  ; freqVar=2*PI/Results%w
        ELSE
            FreqVar_text='VARIABLES="w (rad/s)"' ; freqVar=Results%w
        ENDIF
!       --- COMPLETE matrices, long (tidy) layout ---------------------------
!       RadiationCoefficients.tec already holds every entry, but at N bodies it
!       is 2*6*N columns wide (3615 characters per line at 20 bodies).  This
!       file carries the same numbers one entry per line, so the width never
!       depends on the body count and any language can read it:
!           w   rad_body  rad_dof  force_body  force_dof   A   B
!       It is written for ANY body count (no 64-body split limit).
        OPEN(11,FILE=namedir//'/RadiationMatrix.dat')
        WRITE(11,'(A)') '# NEMOH radiation matrices, COMPLETE (every radiating DOF x force DOF).'
        WRITE(11,'(A)') '# A = added mass [kg, or kg.m2 for rotations], B = radiation damping [kg/s, kg.m2/s].'
        WRITE(11,'(A)') '# Line format: w[rad/s]  rad_body  rad_dof  force_body  force_dof        A        B'
        WRITE(11,'(A)') '# radiating = motion applied, force = force/moment measured.  dof 1..6 ='
        WRITE(11,'(A)') '# surge, sway, heave, roll, pitch, yaw (same numbering as results/dof_map.dat).'
        WRITE(11,'(A)') '# The matrices are symmetric: A(i,j)=A(j,i), B(i,j)=B(j,i).'
        WRITE(11,'(A)') '# Rows are grouped by (radiating DOF, force DOF); the frequency runs innermost.'
        DO b=1,Nbody
          DO d=1,Nrv
            jr=JRAD(b,d)
            IF (jr.LE.0) CYCLE
            DO jb=1,Nbody
              DO dd=1,Ndv
                kf=GLOB(jb,dd)
                IF (kf.LE.0) CYCLE
                DO iw=1,Results%Nw
                  WRITE(11,'(E14.7,2X,I4,2X,I4,2X,I4,2X,I4,2X,E14.7,2X,E14.7)') &
                      freqVar(iw),b,d,jb,dd, &
                      Results%AddedMass(iw,jr,kf),Results%RadiationDamping(iw,jr,kf)
                END DO
              END DO
            END DO
          END DO
        END DO
        CLOSE(11)
        IF (Nbody.GT.64) THEN
            WRITE(*,'(A,I0,A)') '  [warn]  ',Nbody, &
                ' bodies: per-body split files skipped (limit 64); the complete matrices are in results/RadiationMatrix.dat'
            RETURN
        END IF
        DO b=1,Nbody
!       --- Excitation_b<k>.tec : 13 columns, one zone per heading -----------
            WRITE(FNB,'(A,I0,A)') namedir//'/Excitation_b',b,'.tec'
            OPEN(10,FILE=TRIM(FNB))
            HEADER=TRIM(FreqVar_text)
            DO d=1,6
                WRITE(TMP,'(A,I0,A,I0,A)') '"|F_b',b,'_d',d,'|"'
                HEADER=TRIM(HEADER)//' '//TRIM(TMP)
            END DO
            DO d=1,6
                WRITE(TMP,'(A,I0,A,I0,A)') '"ang(F_b',b,'_d',d,')"'
                HEADER=TRIM(HEADER)//' '//TRIM(TMP)
            END DO
            WRITE(10,'(A)') TRIM(HEADER)
            WRITE(10,'(A)') '# Per-body split of ExcitationForce.tec: excitation force on this body'
            WRITE(10,'(A)') '# only.  Phase in radians, same convention as ExcitationForce.tec.'
            IF (MINVAL(GLOB(b,:)).GT.0) THEN
                DO j=1,Results%Nbeta
                    WRITE(10,'(A,F7.3,A,I6,A)') 'Zone t="Excitation force - beta = ', &
                        Results%beta(j)*180./(4.*ATAN(1.0)),' deg",I=',Results%Nw,',F=POINT'
                    DO i=1,Results%Nw
!                       (row buffer: keeps every source line under the 132
!                        character free-form limit)
                        DO d=1,6
                            ZEX = Results%DiffractionForce(i,j,GLOB(b,d)) &
                                +Results%FroudeKrylovForce(i,j,GLOB(b,d))
                            ROWV(d)=ABS(ZEX)
                            ROWV(6+d)=Shifted_Phase(ZEX,DPH(i,j,b))
                        END DO
                        WRITE(10,'(10000(X,E14.7))') freqVar(i),(ROWV(d),d=1,12)
                    END DO
                END DO
            END IF
            CLOSE(10)
!       --- RadiationDiag_b<k>.tec : 13 columns, diagonal of body k ---------
            IF (MINVAL(JRAD(b,:)).GT.0) THEN
                WRITE(FNB,'(A,I0,A)') namedir//'/RadiationDiag_b',b,'.tec'
                OPEN(10,FILE=TRIM(FNB))
                HEADER=TRIM(FreqVar_text)
                DO d=1,6
                    WRITE(TMP,'(A,I0,A,I0,A)') '"A_b',b,'_d',d,'"'
                    HEADER=TRIM(HEADER)//' '//TRIM(TMP)
                END DO
                DO d=1,6
                    WRITE(TMP,'(A,I0,A,I0,A)') '"B_b',b,'_d',d,'"'
                    HEADER=TRIM(HEADER)//' '//TRIM(TMP)
                END DO
                WRITE(10,'(A)') TRIM(HEADER)
                WRITE(10,'(A)') '# DIAGONAL of the radiation matrices of this body only (A_dd, B_dd).'
                WRITE(10,'(A)') '# Full matrices: RadiationCoefficients.tec, CA.dat, CM.dat.'
                WRITE(10,'(A,I6,A,I6,A)') 'Zone t="body ',b,' diagonal",I=',Results%Nw,',F=POINT'
                DO i=1,Results%Nw
                    WRITE(10,'(10000(X,E14.7))') freqVar(i), &
                        (Results%AddedMass(i,JRAD(b,d),Results%IndxRadiation(JRAD(b,d),1)),d=1,6), &
                        (Results%RadiationDamping(i,JRAD(b,d),Results%IndxRadiation(JRAD(b,d),1)),d=1,6)
                END DO
                CLOSE(10)
            END IF
!       --- Radiation_b<k>.dat : COMPLETE 6x6 coupling blocks of body k ------
!       The diagonal file answers "how does body k respond to its own motion";
!       this one answers "how does body k couple to body j" for EVERY j, as
!       readable 6x6 matrices (6 columns, ~100 characters, whatever Nbody is).
            IF (Nrv.GE.6 .AND. Ndv.GE.6) THEN
                WRITE(FNB,'(A,I0,A)') namedir//'/Radiation_b',b,'.dat'
                OPEN(12,FILE=TRIM(FNB))
                WRITE(12,'(A,I0,A)') '# NEMOH radiation coupling of radiating body ',b,' - COMPLETE'
                WRITE(12,'(A)') '# One record per (frequency, force body), rows = radiating DOF of this body,'
                WRITE(12,'(A)') '# columns = force DOF of the force body.  d1..d6 = surge, sway, heave,'
                WRITE(12,'(A)') '# roll, pitch, yaw (same numbering as results/dof_map.dat).'
                WRITE(12,'(A)') '# A = added mass, B = radiation damping.  Tidy equivalent: RadiationMatrix.dat'
                DO i=1,Results%Nw
                    DO jb=1,Nbody
                        IF (MINVAL(JRAD(b,:)).LE.0 .OR. MINVAL(GLOB(jb,:)).LE.0) CYCLE
                        WRITE(12,'(A,E14.7,A,I4,A,I4)') '# w = ',freqVar(i), &
                            ' rad/s    radiating body ',b,' -> force body ',jb
                        WRITE(12,'(A)') '# A (added mass)'
                        DO d=1,6
                            WRITE(TMP,'(A,I1)') 'd',d
                            WRITE(12,'(4X,A,6(1X,E14.7))') TRIM(TMP), &
                                (Results%AddedMass(i,JRAD(b,d),GLOB(jb,dd)),dd=1,6)
                        END DO
                        WRITE(12,'(A)') '# B (radiation damping)'
                        DO d=1,6
                            WRITE(TMP,'(A,I1)') 'd',d
                            WRITE(12,'(4X,A,6(1X,E14.7))') TRIM(TMP), &
                                (Results%RadiationDamping(i,JRAD(b,d),GLOB(jb,dd)),dd=1,6)
                        END DO
                    END DO
                END DO
                CLOSE(12)
            END IF
        END DO
        END SUBROUTINE WRITE_MULTIBODY_SPLIT
!       ---
!       Scan AddedMass/RadiationDamping for the three defect classes that
!       historically indicated a broken mesh or a corrupted run:
!         1. NaN anywhere (value /= value is the portable NaN test);
!         2. negative radiation damping on the DIAGONAL (off-diagonal entries
!            may legitimately be negative, a negative diagonal is not physical
!            without added linear damping being applied outside the code);
!         3. a jump of more than one order of magnitude between consecutive
!            frequencies on the diagonal (usually a failed Green-function
!            evaluation at one frequency, or an unphysical mesh region).
!       Non-fatal: prints [warn] lines that the drivers tee into logfile.txt.
        SUBROUTINE SCAN_HYDRO_RESULTS(Results)
        ! Sanity scan of the hydrodynamic database.
        !
        ! The three defect classes (NaN, negative diagonal damping, damping jump of
        ! more than one order of magnitude between consecutive frequencies) used to
        ! be printed one line per occurrence.  On a real model that is 30-40 lines
        ! in the middle of the run, which buried the result summary, and not one of
        ! them was more useful than "27 cases, worst -9.78E+02 at w=2.285 (yaw)".
        ! They are counted and summarised instead; the count is enough to decide
        ! whether to look at the mesh, and the worst case shows where to look.
        IMPLICIT NONE
        TYPE(TResults) :: Results
        INTEGER :: i,j,k,klag,kd
        CHARACTER(LEN=6) :: dofname
        CHARACTER(LEN=200) :: msg
        REAL :: a,b,ratio
        INTEGER :: nNaN, nNeg, nJump, bNeg, bJump
        REAL    :: minNeg, wNeg, maxRat, wJ0, wJ1
        CHARACTER(LEN=6) :: dNeg, dJump
        REAL    :: wNaN, bNaN
        CHARACTER(LEN=6) :: dNaN

        nNaN = 0 ; nNeg = 0 ; nJump = 0
        minNeg = 0. ; wNeg = 0. ; bNeg = 0 ; dNeg = '  -   '
        maxRat = 0. ; wJ0 = 0. ; wJ1 = 0. ; bJump = 0 ; dJump = '  -   '
        wNaN = 0. ; bNaN = 0 ; dNaN = '  -   '

        ! ------------------------------------------------------------------
        ! Pass 1 - NaN, over the WHOLE database.
        !
        ! The old scan only looked at the diagonal entry of each 6x6 block,
        ! so a fully NaN matrix was counted as 300 hits out of 1800 values and
        ! reported as if 1500 entries were fine.  A NaN never has a physical
        ! meaning here: it is always the signature of a division by zero in the
        ! Green function or in the wavenumber.  It is not a warning, it makes
        ! every file written from this database unusable, so it aborts.
        ! ------------------------------------------------------------------
        DO j=1,Results%Nradiation
          DO i=1,Results%Nw
            DO kd=1,Results%Nintegration
              IF ((Results%AddedMass(i,j,kd)      /= Results%AddedMass(i,j,kd)) .OR. &
                  (Results%RadiationDamping(i,j,kd) /= Results%RadiationDamping(i,j,kd))) THEN
                nNaN = nNaN + 1
                IF (nNaN == 1) THEN
                  wNaN = Results%w(i)
                  bNaN = Results%IndxRadiation(j,2)
                END IF
              END IF
            END DO
          END DO
        END DO

        IF (nNaN > 0) THEN
          WRITE(msg,'(A,I0,A,ES10.3)') ' ', nNaN, ' NaN in added mass or damping, first at w=', wNaN
          CALL REPORT_TAG(' err', TRIM(msg))
          WRITE(msg,'(A,I0,A)') '     body ', INT(bNaN), ': the hydrodynamic database is invalid'
          CALL REPORT_LINE(TRIM(msg))
          CALL REPORT_LINE('     a NaN never has a physical meaning - the mesh, the frequency table')
          CALL REPORT_LINE('     or the environment values of Nemoh.cal are the usual causes')
          CALL REPORT_LINE('     (see the [warn] lines above for the geometry checks)')
          CALL FLUSH(OUTPUT_UNIT)
          ERROR STOP 1
        END IF

        ! ------------------------------------------------------------------
        ! Pass 2 - negative damping and frequency jumps, on the diagonal only.
        ! Both can be legitimate on a real model (a negative added damping at a
        ! single frequency is common enough that 26 of them occur on the
        ! reference cylinder), so they stay warnings.
        ! ------------------------------------------------------------------
        DO j=1,Results%Nradiation
          k=Results%IndxRadiation(j,3)
          SELECT CASE (k)
            CASE (1); dofname='surge '
            CASE (2); dofname='sway  '
            CASE (3); dofname='heave '
            CASE (4); dofname='roll  '
            CASE (5); dofname='pitch '
            CASE (6); dofname='yaw   '
            CASE DEFAULT; WRITE(dofname,'(I6)') k
          END SELECT
          ! diagonal element of radiation case j in the 6x6 blocks
          klag=Results%IndxRadiation(j,1)

          DO i=1,Results%Nw
            a = Results%RadiationDamping(i,j,klag)
            IF (a < 0.0) THEN
              nNeg = nNeg + 1
              IF (a < minNeg) THEN
                minNeg = a
                wNeg   = Results%w(i)
                bNeg   = Results%IndxRadiation(j,2)
                dNeg   = dofname
              END IF
            END IF
          END DO

          DO i=1,Results%Nw
            a = Results%RadiationDamping(i,j,klag)
            IF (a < 0.0) THEN
              nNeg = nNeg + 1
              IF (a < minNeg) THEN
                minNeg = a
                wNeg   = Results%w(i)
                bNeg   = Results%IndxRadiation(j,2)
                dNeg   = dofname
              END IF
            END IF
          END DO

          DO i=2,Results%Nw
            a = ABS(Results%RadiationDamping(i,j,klag))
            b = ABS(Results%RadiationDamping(i-1,j,klag))
            IF (a > 10.*MAX(b,1e-30)) THEN
              nJump = nJump + 1
              ratio = a/MAX(b,1e-30)
              IF (ratio > maxRat) THEN
                maxRat = ratio
                wJ0    = Results%w(i-1)
                wJ1    = Results%w(i)
                bJump  = Results%IndxRadiation(j,2)
                dJump  = dofname
              END IF
            END IF
          END DO
        END DO

        IF (nNeg+nJump == 0) THEN
          CALL REPORT_TAG('  ok', 'hydrodynamic database: no NaN, positive damping, no jumps')
          RETURN
        END IF

        ! The detail rows of a warning are indented under the [warn] tag (8 columns
        ! in total), not to the value column of the key/value tables: at 23 columns
        ! the "negative CA, worst ..." rows overflowed the 78-column console.
        WRITE(msg,'(I0,A)') nNeg+nJump, ' warnings - the mesh is the first suspect'
        CALL REPORT_TAG('warn', TRIM(msg))
        IF (nNeg > 0) THEN
          WRITE(msg,'(A,I0,A,ES10.2,A,F7.4,A,I0,A,A)') '     ', nNeg, ' negative CA, worst ', &
               minNeg, ' at w=', wNeg, ' (body ', bNeg, ', '//TRIM(ADJUSTL(dNeg))//')'
          CALL REPORT_LINE(TRIM(msg))
        END IF
        IF (nJump > 0) THEN
          WRITE(msg,'(A,I0,A,F6.1,A,F7.4,A,F7.4,A,I0,A,A)') '     ', nJump, ' damping jumps x', &
               maxRat, ' at w=', wJ0, ' -> ', wJ1, ' (body ', bJump, ', '//TRIM(ADJUSTL(dJump))//')'
          CALL REPORT_LINE(TRIM(msg))
        END IF
        CALL REPORT_LINE('     negative damping without external damping is not physical')
        END SUBROUTINE SCAN_HYDRO_RESULTS
!       ---
        SUBROUTINE DeleteTResults(Results)
        IMPLICIT NONE
        TYPE(TResults) :: Results
        DEALLOCATE(Results%w,Results%beta,Results%IndxForce,Results%IndxRadiation)
        DEALLOCATE(Results%DiffractionForce,Results%FroudeKrylovForce,Results%AddedMass,Results%RadiationDamping)
        IF (Results%Ntheta.GT.0) DEALLOCATE(Results%Theta,Results%HKochinRadiation,Results%HKochinDiffraction)
        END SUBROUTINE DeleteTResults
!       ---
END MODULE
