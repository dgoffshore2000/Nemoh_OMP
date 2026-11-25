!-----------------------------------------------------------------------------------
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
!-------------------------------------------------------------------------------------
!   Contributors list:
!   - Gerard Delhommeau (13/11/2014, d'apres LA VERSION 1.1 d'AVRIL 1991
!     PROGRAMME StOK LABORATOIRE D'HYDRODYNAMIQUE NAVALE DE L'E.N.S.M. DE NANTES & SIREHNA )
!   - Adrien Combourieu, INNOSEA (adrien.combourieu@innosea.fr)  Version 2014
!   - Ruddy Kurnia (LHEEA,ECN) 2022
!--------------------------------------------------------------------------------------
!
!   NEMOH2 - second order (QTF) - May 2022
!
!--------------------------------------------------------------------------------------

! 1.6 QTF merge: the former PROGRAM body is now a callable stage so that
! QTFall.exe can run all three QTF stages in one process.  Standalone.f90
! supplies the PROGRAM entry point for the legacy QTFpreProc.exe target.
!-----------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - PROGRAM Main became SUBROUTINE RUN_QTF_PREPROCESSOR for QTFall.
!     - The point and panel counts of every body are checked against
!       the mesh before the read, instead of failing deep in the
!       pipeline with a cryptic read error.
!     - Free-surface output files are created with their final record
!       count, so no growth/reallocation is needed later.
!-----------------------------------------------------------------------------------

SUBROUTINE RUN_QTF_PREPROCESSOR(RC)
!
USE M_DIRECTORY
USE M_CONFIG, ONLY: LOAD_CONFIG
USE M_LOG, ONLY: LOG_STAGE, LOG_NAME
USE MIdentification
USE MNemohCal,          ONLY:TNemCal,READ_TNEMOHCAL,Tqtfinput,               &
                             Discretized_Omega_and_Beta
USE MMesh
USE MFace,              ONLY:TVFace, Prepare_FaceMesh,TWLine,Prepare_Waterline
USE MReadInputFiles,    ONLY:Read_NP_GaussQuad,Read_Mechanical_Coefs,TMech,  &
                             Read_FirstOrderLoad,TLoad1,Read_Motion,TSource, &
                             Read_SourceDistribution,Read_Eps_Zmin,          &
                             TMeshFS,Read_Prepare_FreeSurface_Mesh
USE M_INITIALIZE_GREEN, ONLY: TGREEN, INITIALIZE_GREEN
USE MQpreprocessor
USE MLogFile


IMPLICIT NONE
  INTEGER, INTENT(OUT) :: RC       ! 0 = success
!
!Declaration variables
!
        TYPE(TID)                       :: ID
        TYPE(TMesh)                     :: Mesh
        TYPE(TMeshFS)                   :: MeshFS
        TYPE(TNemCal)                   :: inpNEMOHCAL
        TYPE(Tqtfinput)                 :: QTFinputNem
        INTEGER                         :: Nw,Nbeta           ! Number of Freq,direction
        REAL, ALLOCATABLE,DIMENSION(:)  :: w,beta             ! vector of freq [rad/s],
                                                              ! direction angle [rad]
        TYPE(TWLine)  :: WLine          ! Waterline
        TYPE(TVFace)  :: VFace          ! Face of body panel
        TYPE(TMech)   :: MechCoef       ! MechCoef
        TYPE(TLoad1)  :: Forces1        ! First order forces
        INTEGER       :: NP_GQ          ! Number of point for Gauss Quad. Integration
        INTEGER       :: Nintegration   ! Number of excitation force integration
        INTEGER       :: Nradiation     ! Number of radiation problem
        COMPLEX,ALLOCATABLE,DIMENSION(:,:,:) :: Motion
        TYPE(TSource) :: SOURCEDISTR                            !First order NEMOH solution
        TYPE(TGREEN)                         :: IGreen          ! Initial Green variables for body
        TYPE(TGREEN)                         :: IGreenFS        ! Initial Green variables for free surface
        REAL                                 :: EPS_ZMIN
        INTEGER       :: I,J,uFile
        CHARACTER(LEN=1000)                :: LogTextToBeWritten
        REAL                               :: tcpu_start
        ! --- wall-clock profiling (feasibility study) ---
        INTEGER(8)                         :: clk_rate,ck0,ck1,ck2
        REAL(8)                            :: t_loop,t_read,t_body,t_fs,t_maxw
!
!   --- Initialize and read input datas -----------------------------------------------
!
        RC = 0
        CALL ReadTID(ID)
    CALL ENSURE_TREE_QTF(TRIM(ID%ID))
    CALL LOAD_CONFIG(TRIM(ID%ID))
    CALL LOG_STAGE(TRIM(ID%ID), 'QTFpreProc')
        CALL ReadTMesh(Mesh,TRIM(ID%ID)//'/mesh/')
        CALL READ_TNEMOHCAL(TRIM(ID%ID),InpNEMOHCAL)
    !   Consistency check: the point/panel counts of every body in Nemoh.cal must
    !   add up to what the mesh file contains.  A mismatch used to surface later as
    !   a cryptic read error (or a crash) deep inside the pipeline.
        IF (SUM(InpNEMOHCAL%bodyinput(:)%Npoints) > 0) THEN
          IF (SUM(InpNEMOHCAL%bodyinput(:)%Npoints) /= Mesh%Npoints .OR.        &
              SUM(InpNEMOHCAL%bodyinput(:)%NPanels ) /= Mesh%Npanels) THEN
          WRITE(*,'(A)')         ' WARNING: Nemoh.cal does not match the mesh file(s):'
          WRITE(*,'(A,I0,A,I0)') '   Nemoh.cal  points/panels = ',               &
               SUM(InpNEMOHCAL%bodyinput(:)%Npoints), '/',                       &
               SUM(InpNEMOHCAL%bodyinput(:)%NPanels)
          WRITE(*,'(A,I0,A,I0)') '   mesh file   points/panels = ',              &
               Mesh%Npoints, '/', Mesh%Npanels
          END IF
        END IF
        CALL Read_Mechanical_Coefs(TRIM(ID%ID),InpNEMOHCAL%Nbodies,MechCoef)
!
        Nw          =InpNEMOHCAL%waveinput%NFreq
        Nbeta       =InpNEMOHCAL%waveinput%NBeta
        Nintegration=InpNEMOHCAL%Nintegtot
        Nradiation  =InpNEMOHCAL%Nradtot
        QTFinputNem =InpNEMOHCAL%qtfinput
        CALL Read_FirstOrderLoad(TRIM(ID%ID),Nw,Nbeta,Nintegration,Nradiation,Forces1)
        ALLOCATE(Motion(Nw,Nradiation,Nbeta))
        CALL Read_Motion(TRIM(ID%ID),Nw,Nbeta,Nradiation,Motion)!RAO
!
        ALLOCATE(w(Nw),beta(Nbeta))
        CALL Discretized_Omega_and_Beta(1,InpNEMOHCAL%waveinput,Nw,Nbeta,w,beta)
!
        NP_GQ=Read_NP_GaussQuad(TRIM(ID%ID))
        EPS_ZMIN=Read_Eps_Zmin(TRIM(ID%ID))
!       Prepare Body Mesh
        CALL Prepare_FaceMesh(Mesh,NP_GQ,VFace)
        CALL Prepare_Waterline(VFace,EPS_ZMIN,Mesh%xy_diameter,Mesh%Npanels,WLine)
!
        CALL INITIALIZE_GREEN(VFace,Mesh,InpNEMOHCAL%Env%depth, &
                              WLine%XM,WLine%NWlineseg,EPS_ZMIN,IGreen)
!       -------------------------------------
!       Prepare Free-surface mesh
        IF  (InpNEMOHCAL%qtfinput%Ncontrib==4) THEN
          CALL Read_Prepare_FreeSurface_Mesh(TRIM(ID%ID),MeshFS,QTFinputNem)
          CALL INITIALIZE_GREEN_FS(IGreen,IGreenFS)
        ENDIF
!       --------------------------------------
!
        IF  (InpNEMOHCAL%qtfinput%Ncontrib==4) THEN
        CALL WRITE_QTFLOGFILE(TRIM(ID%ID),beta,Nbeta,w,Nw,NP_GQ,EPS_ZMIN,                      &
                InpNEMOHCAL%Nbodies,InpNEMOHCAL%Env%depth,Mesh%Npanels,MeshFS%Mesh%Npanels)
        ELSE
        CALL WRITE_QTFLOGFILE(TRIM(ID%ID),beta,Nbeta,w,Nw,NP_GQ,EPS_ZMIN,                      &
                InpNEMOHCAL%Nbodies,InpNEMOHCAL%Env%depth,Mesh%Npanels,0)
        ENDIF

        CALL START_RECORD_TIME(tcpu_start,TRIM(ID%ID)//'/'//LogFILE,IdAppend)
        WRITE(LogTextToBeWritten,*) '-------'
        CALL WRITE_LOGFILE(TRIM(ID%ID)//'/'//LogFILE,TRIM(LogTextToBeWritten),IdAppend,IdprintTerm)

        ALLOCATE(SOURCEDISTR%ZIGB(Mesh%Npanels,Nradiation+Nbeta))
        ALLOCATE(SOURCEDISTR%ZIGS(Mesh%Npanels,Nradiation+Nbeta))

        CALL make_directory(TRIM(ID%ID)//'/'//PreprocDir)

        IF  (InpNEMOHCAL%qtfinput%Ncontrib==4) THEN
             IF (ID_DEBUG==1) CALL INITIALIZE_POTVELFS_OUTPUT_FILES                         &
                                (ID%ID,MeshFS%Mesh%Npanels,MeshFS%Mesh%XM,MeshFS%Mesh%ISym, &
                                 MeshFS%BdyLine%NWlineseg,MeshFS%BdyLine%XM)
        ENDIF
! ------Computing potentials and velocities--------------------------------------------------
!       Create the free-surface output files with their final number of records, so that
!       the parallel section below only overwrites existing records (see
!       PRECREATE_QTF_FS_FILES).  Must be done before the OpenMP loop.
        CALL PRECREATE_QTF_PREPROC_FILES(TRIM(ID%ID),                                       &
                     (Mesh%NPanels+WLine%NWlineseg)*2**Mesh%Isym,                           &
                     (MeshFS%Mesh%NPanels+MeshFS%BdyLine%NWlineseg)*2**Mesh%Isym,           &
                     Nw,Nbeta,Nradiation,InpNEMOHCAL%qtfinput%Ncontrib)
        CALL SYSTEM_CLOCK(ck0,clk_rate)
        !$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(DYNAMIC,1) PRIVATE(I)
        DO I=1,Nw
            CALL PROCESS_FREQUENCY(I)
        ENDDO
        !$OMP END PARALLEL DO
        WRITE(LogTextToBeWritten,*) '-------'
        CALL WRITE_LOGFILE(TRIM(ID%ID)//'/'//LogFILE,TRIM(LogTextToBeWritten),IdAppend,IdprintTerm)
        CALL SYSTEM_CLOCK(ck2,clk_rate)
        t_loop=REAL(ck2-ck0)/REAL(clk_rate)
        WRITE(*,'(A,F9.2,A)') ' [time] frequency loop =',t_loop,' s'
        CALL END_RECORD_TIME(tcpu_start,TRIM(ID%ID)//'/'//LogFILE)
        WRITE(LogTextToBeWritten,*) '---- DONE ---'
        CALL WRITE_LOGFILE(TRIM(ID%ID)//'/'//LogFILE,TRIM(LogTextToBeWritten),IdAppend,IdprintTerm)
! ----- Finalize ---------------------------------------------------------------------------
!       DEALOCATING variables
        DEALLOCATE(w,beta)
        DO I=1,InpNEMOHCAL%Nbodies
                DEALLOCATE(inpNEMOHCAL%bodyinput(I)%RadCase)
                DEALLOCATE(inpNEMOHCAL%bodyinput(I)%IntCase)
        ENDDO
        DEALLOCATE(inpNEMOHCAL%bodyinput)

        DEALLOCATE(VFace%X,VFace%XM,VFace%N,VFace%A,VFace%tDis)
        DEALLOCATE(VFace%dXdXG_WGQ_per_A,VFace%XM_GQ)
        DEALLOCATE(WLine%XM,WLine%SegLength,WLine%IndexPanel)
        DEALLOCATE(MechCoef%MassMat,MechCoef%StiffMat)
        DEALLOCATE(MechCoef%StiffMat_EXT,MechCoef%DampCoefMat_EXT)
        DEALLOCATE(Forces1%addedmass,Forces1%dampcoef)
        DEALLOCATE(Forces1%excitation)
        DEALLOCATE(Motion)
        DEALLOCATE(SOURCEDISTR%ZIGB,SOURCEDISTR%ZIGS)
        DEALLOCATE(IGreen%FSP1,IGreen%FSM1,IGreen%VSP1,IGreen%VSM1)
        DEALLOCATE(IGreen%FSP1_INF,IGreen%FSM1_INF,IGreen%VSP1_INF,IGreen%VSM1_INF)
        DEALLOCATE(IGreen%XR,IGreen%XZ)
        DEALLOCATE(IGreen%APD1X,IGreen%APD2X,IGreen%APD1Z,IGreen%APD2Z)
        IF  (InpNEMOHCAL%qtfinput%Ncontrib==4) THEN
        DEALLOCATE(IGreenFS%XR,IGreenFS%XZ)
        DEALLOCATE(IGreenFS%APD1X,IGreenFS%APD2X,IGreenFS%APD1Z,IGreenFS%APD2Z)
        END IF
CONTAINS

    SUBROUTINE PROCESS_FREQUENCY(Iw)
        ! One frequency = one independent task. All Green-function coefficients are
        ! thread-private (see GET_LISC in M_INITIALIZE_GREEN), and the four direct-access
        ! .bin files are written inside a named critical section.
        INTEGER,        INTENT(IN) :: Iw
        TYPE(TSource)              :: Src
        CHARACTER(LEN=1000)        :: LogTxt
        CHARACTER(LEN=8)           :: EnvBuf
        INTEGER                    :: EnvSt, iLid, NLid
        LOGICAL, SAVE              :: LidMsgDone = .FALSE.

        ALLOCATE(Src%ZIGB(Mesh%Npanels,Nradiation+Nbeta))
        ALLOCATE(Src%ZIGS(Mesh%Npanels,Nradiation+Nbeta))

        CALL Read_SourceDistribution(TRIM(ID%ID),Iw,Nw,Nradiation,Nbeta,Mesh%Npanels,Src)

        ! ---- Lid panels carry no physical source --------------------------------
        ! They exist only to close the inner domain so that the irregular
        ! frequencies move away from the range of interest.  Their source is an
        ! artefact of the collocation shift (z = -eps*zmin), so it must not enter
        ! any physical sum: not the body terms used by Pinkster, and not the
        ! free-surface / waterline terms used by HASFS.  Excluding them here is
        ! enough, because every downstream DOT_PRODUCT takes its coefficients
        ! from this array.
        ! Off by default: this changes the QTF by tens of percent on meshes
        ! where the lid is a large part of the panel count, and the direction
        ! of the change is not yet validated against a reference.  Enable it
        ! explicitly with NEMOH_QTF_EXCLUDE_LID=1.
        CALL GET_ENVIRONMENT_VARIABLE('NEMOH_QTF_EXCLUDE_LID', EnvBuf, STATUS=EnvSt)
        IF (EnvSt == 0) THEN
          NLid = 0
          DO iLid=1,Mesh%Npanels
            IF (Mesh%XM(3,iLid) >= 0.) THEN
              Src%ZIGB(iLid,:) = (0.,0.)
              Src%ZIGS(iLid,:) = (0.,0.)
              NLid = NLid + 1
            END IF
          END DO
          IF (NLid > 0) THEN
            !$OMP CRITICAL(NEMOH_LOG)
            IF (.NOT. LidMsgDone) THEN
              WRITE(LogTxt,'(A,I0,A,I0,A)') 'Lid panels: ',NLid,' of ',          &
                   Mesh%Npanels,' excluded from the QTF source sums.'
              CALL WRITE_LOGFILE(TRIM(ID%ID)//'/'//LogFILE,TRIM(LogTxt),         &
                                 IdAppend,IdprintTerm)
              LidMsgDone = .TRUE.
            END IF
            !$OMP END CRITICAL(NEMOH_LOG)
          END IF
        END IF

        CALL COMPUTE_POTENTIALS_AND_VELOCITIES(TRIM(ID%ID),                             &
                     Iw,w(Iw),beta,Nbeta,Nradiation,InpNEMOHCAL%Env,Mesh,              &
                     VFace,WLine,IGreen,Src,Motion(Iw,:,:))

        IF  (InpNEMOHCAL%qtfinput%Ncontrib==4) THEN
            CALL COMPUTE_POTENTIALS_AND_VELOCITIES_FS(TRIM(ID%ID),                      &
                     Iw,w(Iw),beta,Nbeta,Nradiation,InpNEMOHCAL%Env,Mesh,              &
                     VFace,IGreenFS,Src,Motion(Iw,:,:),MeshFS)
        ENDIF

        IF ((InpNEMOHCAL%Env%depth == INFINITE_DEPTH).OR.                               &
                (w(Iw)**2*InpNEMOHCAL%Env%depth/InpNEMOHCAL%Env%g.GE.20)) THEN
            WRITE(LogTxt,'(A,F7.3,A)') 'Omega= ', w(Iw),' [rad/s],                       &
                  Green Fun: Infinite-Depth. DONE!'
        ELSE
            WRITE(LogTxt,'(A,F7.3,A)') 'Omega= ', w(Iw),' [rad/s],                       &
                  Green Fun: Finite-Depth. DONE!'
        ENDIF
        !$OMP CRITICAL(NEMOH_LOG)
        CALL WRITE_LOGFILE(TRIM(ID%ID)//'/'//LogFILE,TRIM(LogTxt),IdAppend,IdprintTerm)
        !$OMP END CRITICAL(NEMOH_LOG)

        DEALLOCATE(Src%ZIGB,Src%ZIGS)
    END SUBROUTINE PROCESS_FREQUENCY

END SUBROUTINE RUN_QTF_PREPROCESSOR
