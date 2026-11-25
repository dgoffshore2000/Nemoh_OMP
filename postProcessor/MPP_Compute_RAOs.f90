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
!   - R. Kurnia (2022)
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - Multi-body: the columns are grouped per body (6 magnitudes then
!       6 phases) and every label carries its body number; dof_map.dat
!       gives the (body, dof) of each column.
!     - One compact 13-column file per body added.
!--------------------------------------------------------------------------------------

MODULE MPP_Compute_RAOs

    USE CONSTANTS,          ONLY:II,PI
    USE M_DIRECTORY
    USE MResults
    USE MPP_ReadInputFiles, ONLY:TMech
    USE M_SOLVER,           ONLY:LU_INVERS_MATRIX
    USE MNemohCal,          ONLY:TNemCal
    USE MEnvironment,       ONLY:Phase_Ref_Shift,Shifted_Phase
!
    IMPLICIT NONE


CONTAINS
    SUBROUTINE Compute_RAOs(RAOS,Results,MechCoef)
!
!
!   Inputs/outputs
    TYPE(TResults),             INTENT(IN) :: Results
    TYPE(TMech),                INTENT(IN) :: MechCoef
    COMPLEX,DIMENSION(Results%Nintegration,Results%Nw,Results%Nbeta) :: RAOs
!   Locals
    INTEGER :: Iw,Ibeta
    REAL    :: w
    COMPLEX,DIMENSION(Results%Nradiation,Results%Nintegration):: MAT_A,invMAT_A
    COMPLEX,DIMENSION(Results%Nintegration)                   :: ExcitForce
!
   DO Iw=1,Results%Nw
      w= Results%w(Iw)
      MAT_A=-(MechCoef%MassMat+Results%AddedMass(Iw,:,:))*w*w                   &
            -II*w*(Results%RadiationDamping(Iw,:,:)+MechCoef%DampCoefMat_EXT)   &
            +MechCoef%StiffMat+MechCoef%StiffMat_EXT
      CALL LU_INVERS_MATRIX(MAT_A,Results%Nradiation, invMAT_A)
      DO Ibeta=1,Results%Nbeta
       ExcitForce=Results%DiffractionForce(Iw,Ibeta,:)+Results%FroudeKrylovForce(Iw,Ibeta,:)
       RAOs(:,Iw,Ibeta)=MATMUL(invMAT_A,ExcitForce)
      ENDDO
   ENDDO

    END SUBROUTINE Compute_RAOs

    SUBROUTINE SAVE_RAO(RAOs,w,beta,Nintegration,Nw,Nbeta,IndxForce,dirname,filename,InpNEMOHCAL)
    CHARACTER(LEN=*),                   INTENT(IN) :: filename,dirname
    TYPE(TNemCal),                      INTENT(IN) :: InpNEMOHCAL
    INTEGER,                            INTENT(IN) :: Nintegration,Nw, Nbeta
    REAL, DIMENSION(Nw),                INTENT(IN) :: w
    REAL, DIMENSION(Nbeta),             INTENT(IN) :: beta
    INTEGER,DIMENSION(Nintegration,3),  INTENT(IN) :: IndxForce
    COMPLEX,DIMENSION(Nintegration,Nw,Nbeta),&
                                        INTENT(IN) :: RAOs
    INTEGER :: Iw, Ibeta,Iinteg,u,Ninteg2,Nbody
    INTEGER :: Nbody_idx,Nbody_dof,d
    INTEGER,DIMENSION(64) :: ubody
    REAL,DIMENSION(Nintegration*2) ::wRAOS
    REAL                           ::RAOSphase
    ! Phase offset per (frequency, heading, body): 0 for the origin reference
    ! (the default), k*r_c when Nemoh.cal asks for the COG reference.  Only the
    ! phase column moves; the magnitude is written untouched.
    REAL, ALLOCATABLE :: DPH(:,:,:)
    CHARACTER(LEN=23) :: FreqVar_text,FreqVar_text2
    REAL,DIMENSION(Nw)::freqVar
    CHARACTER(LEN=16) :: LBL(12)
    CHARACTER(LEN=64) :: TMP
    CHARACTER(LEN=65535):: HEADER

    IF (InpNEMOHCAL%OptOUTPUT%FreqType==1.OR.InpNEMOHCAL%OptOUTPUT%Switch_SourceDistr==1) THEN
        FreqVar_text='VARIABLES="w (rad/s)"'
        freqVar=w
        FreqVar_text2='Number of pulsation= '
    ELSEIF (InpNEMOHCAL%OptOUTPUT%FreqType==2) THEN
        FreqVar_text='VARIABLES="f (Hz)"'
        freqVar=w/2/PI
        FreqVar_text2='Number of frequency= '
    ELSEIF (InpNEMOHCAL%OptOUTPUT%FreqType==3) THEN
        FreqVar_text='VARIABLES="T (s)"'
        freqVar=2*PI/w
        FreqVar_text2='Number of periode= '
    ENDIF


    CALL make_directory(dirname)
    Ninteg2=2*Nintegration
    IF (Ninteg2.GT.10000) THEN
      PRINT*,'Increase the value used in the following write command'
      CALL FLUSH(6)   ! stdout first: the message above must not be lost
      ERROR STOP 1
    ENDIF
    OPEN(NEWUNIT=u, FILE=TRIM(dirname)//TRIM(filename),ACTION='WRITE')
    Nbody = (Nintegration + 5)/6

    ! ---- phase reference (Nemoh.cal: 0 = origin, 1 = COG) ------------------
    ! DPH stays 0 for the origin reference, and Shifted_Phase returns the plain
    ! ATAN2 unchanged when the offset is exactly zero, so a default run keeps
    ! producing the historical file byte for byte.
    ! Sized on the body index carried by index.dat, not on Nintegration/6: a
    ! body may have fewer than six force DOF, which would make that quotient
    ! too small and index DPH out of bounds.
    ALLOCATE(DPH(Nw,Nbeta,MAX(MAXVAL(IndxForce(:,2)),1)))
    DPH = 0.
    IF (InpNEMOHCAL%OptOUTPUT%PhaseRef == 1) THEN
      DO Iinteg=1,MAXVAL(IndxForce(:,2))
        IF (Iinteg > SIZE(InpNEMOHCAL%bodyinput)) CYCLE
        DO Iw=1,Nw
          DO Ibeta=1,Nbeta
            DPH(Iw,Ibeta,Iinteg) = Phase_Ref_Shift(InpNEMOHCAL%Env,w(Iw),beta(Ibeta), &
                 InpNEMOHCAL%bodyinput(Iinteg)%COG(1),InpNEMOHCAL%bodyinput(Iinteg)%COG(2))
          END DO
        END DO
      END DO
    END IF
    IF (Nbody <= 1) THEN
    WRITE(u,'(13(A,X))') FreqVar_text, '|X| (m/m)','|Y| (m/m)',' |Z| (m/m)',  &
                '|phi| (deg)',' |theta| (deg)',' |psi| (deg)', &
                 'ang(x) (deg)',' ang(y) (deg)',' ang(z) (deg)', &
                 'ang(phi) (deg)',' ang(theta) (deg)',' ang(psi) (deg)'
    ELSE
      ! Multi-body: the data columns are grouped PER BODY - for each body the
      ! 6 magnitudes followed by the 6 phases - so a reader never has to jump
      ! across bodies to collect one motion.  Every label carries its body
      ! number, and results/dof_map.dat gives the (body, dof) of each column.
      LBL = (/ '|X| (m/m)       ', '|Y| (m/m)       ', '|Z| (m/m)       ', &
               '|phi| (deg)     ', '|theta| (deg)   ', '|psi| (deg)     ', &
               'ang(x) (deg)    ', 'ang(y) (deg)    ', 'ang(z) (deg)    ', &
               'ang(phi) (deg)  ', 'ang(theta) (deg)', 'ang(psi) (deg)  ' /)
      HEADER = TRIM(FreqVar_text)
      DO Iw = 1, Nbody
        DO Iinteg = 1, 6
          WRITE(TMP,'(A,A,A,I0,A)') '"', TRIM(LBL(Iinteg)), '_b', Iw, '"'
          HEADER = TRIM(HEADER)//' '//TRIM(TMP)
        END DO
        DO Iinteg = 1, 6
          WRITE(TMP,'(A,A,A,I0,A)') '"', TRIM(LBL(6+Iinteg)), '_b', Iw, '"'
          HEADER = TRIM(HEADER)//' '//TRIM(TMP)
        END DO
      END DO
      WRITE(u,'(A)') TRIM(HEADER)
    END IF
    WRITE(u,*) 'Number of column (Nvariables*Nbody)=',Nintegration
!   Multi-body readability: additionally one compact 13-column file per body
!   (width independent of the body count; the body count only adds files).
    IF (Nbody > 1 .AND. Nbody <= UBOUND(ubody,1)) THEN
      DO Iinteg=1,Nbody
        WRITE(TMP,'(A,I0,A)') 'RAO_b',Iinteg,'.dat'
        OPEN(NEWUNIT=ubody(Iinteg), FILE=TRIM(dirname)//TRIM(TMP),ACTION='WRITE')
        WRITE(ubody(Iinteg),'(13(A,X))') FreqVar_text, '|X| (m/m)','|Y| (m/m)','|Z| (m/m)',  &
                    '|phi| (deg)','|theta| (deg)','|psi| (deg)', &
                    'ang(x) (deg)','ang(y) (deg)','ang(z) (deg)', &
                    'ang(phi) (deg)','ang(theta) (deg)','ang(psi) (deg)'
      END DO
    END IF
    DO Ibeta=1,Nbeta
    WRITE(u,'((A,X),F10.3,2(A,X),I4)') 'beta=',beta(Ibeta)*180/PI,'(deg),',FreqVar_text2,Nw
    IF (Nbody > 1 .AND. Nbody <= UBOUND(ubody,1)) THEN
      DO Iinteg=1,Nbody
        WRITE(ubody(Iinteg),'((A,X),F10.3,2(A,X),I4)') 'beta=',beta(Ibeta)*180/PI,'(deg),',FreqVar_text2,Nw
      END DO
    END IF
        DO Iw=1,Nw
             wRAOS = 0.
             DO Iinteg=1,Nintegration
                IF (Nbody <= 1) THEN
                  ! Single body: all magnitudes first, then all phases
                  ! (historical layout, kept byte-identical).
                  wRAOS(Iinteg)=ABS(RAOs(Iinteg,Iw,Ibeta))
                  IF (IndxForce(Iinteg,3).GT.3) wRAOS(Iinteg)=wRAOS(Iinteg)*180/PI
                  RAOSphase=Shifted_Phase(RAOs(Iinteg,Iw,Ibeta), &
                                          DPH(Iw,Ibeta,IndxForce(Iinteg,2)))
                  wRAOS(Iinteg+Nintegration)=180/PI*RAOSphase
                ELSE
                  ! Multi body: per-body block, see the header comment above.
                  Nbody_dof = MOD(Iinteg-1,6)+1
                  Nbody_idx = (Iinteg-1)/6+1
                  wRAOS((Nbody_idx-1)*12+Nbody_dof)=ABS(RAOs(Iinteg,Iw,Ibeta))
                  IF (IndxForce(Iinteg,3).GT.3) &
                      wRAOS((Nbody_idx-1)*12+Nbody_dof)=wRAOS((Nbody_idx-1)*12+Nbody_dof)*180/PI
                  RAOSphase=Shifted_Phase(RAOs(Iinteg,Iw,Ibeta), &
                                          DPH(Iw,Ibeta,IndxForce(Iinteg,2)))
                  wRAOS((Nbody_idx-1)*12+6+Nbody_dof)=180/PI*RAOSphase
                END IF
             ENDDO
             WRITE(u,'((F10.3,X),10000(E14.7,X))') freqVar(Iw),(wRAOS(Iinteg),Iinteg=1,Ninteg2)
             IF (Nbody > 1 .AND. Nbody <= UBOUND(ubody,1)) THEN
               DO Iinteg=1,Nbody
                 WRITE(ubody(Iinteg),'((F10.3,X),10000(E14.7,X))') freqVar(Iw), &
                     (wRAOS((Iinteg-1)*12+d),d=1,6),(wRAOS((Iinteg-1)*12+6+d),d=1,6)
               END DO
             END IF
        ENDDO
    ENDDO
    CLOSE(u)
    IF (Nbody > 1 .AND. Nbody <= UBOUND(ubody,1)) THEN
      DO Iinteg=1,Nbody
        CLOSE(ubody(Iinteg))
      END DO
    END IF
    DEALLOCATE(DPH)

    END SUBROUTINE

   SUBROUTINE  make_directory(dirname)
          CHARACTER(LEN=*),       INTENT(IN) ::dirname
          LOGICAL                            ::existdir
          !INQUIRE (DIRECTORY=dirname, EXIST=existdir) !this is Intel-specific
          CALL ENSURE_DIR(TRIM(dirname))
   END SUBROUTINE

END MODULE
