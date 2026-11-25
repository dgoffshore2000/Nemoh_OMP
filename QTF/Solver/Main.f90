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
!   Contributors list:
!   - Gerard Delhommeau (13/11/2014, d'apres LA VERSION 1.1 d'AVRIL 1991
!     PROGRAMME StOK LABORATOIRE D'HYDRODYNAMIQUE NAVALE DE L'E.N.S.M. DE NANTES & SIREHNA )
!     THESE DE CHEN XIAO-BO(1988)
!   - Adrien Combourieu, INNOSEA (adrien.combourieu@innosea.fr)  Version 2014
!   - Ruddy Kurnia (LHEEA,ECN) 2022
!--------------------------------------------------------------------------------------
!
!   NEMOH2 - second order (QTF) - May 2022
!   SOLVER
!
!--------------------------------------------------------------------------------------
! 1.6 QTF merge: callable stage for QTFall.exe; Standalone.f90 keeps the
! legacy QTFsolver.exe entry point.  The numerical kernel is untouched.
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - PROGRAM Main became SUBROUTINE RUN_QTF_SOLVER for QTFall; the
!       numerical kernel is untouched.
!     - Contrib modes and an OpenMP task table over the frequency
!       pairs.
!     - The body counts are checked against the mesh at entry.
!     - Reports how many pairs have omega1+omega2 beyond the
!       first-order table, because their sum-frequency terms are set
!       to zero and the output would otherwise look complete.
!--------------------------------------------------------------------------------------

SUBROUTINE RUN_QTF_SOLVER(RC)
!
USE M_DIRECTORY
USE M_CONFIG, ONLY: LOAD_CONFIG
USE M_LOG, ONLY: LOG_STAGE, LOG_NAME
USE MIdentification
USE MNemohCal,          ONLY:TNemCal,READ_TNEMOHCAL,Tqtfinput,                &
                             IntegrationAXIS_FROM_MNEMOHCAL,QTF_FREQUENCY_TABLE,&
                             QTF_CONTRIB_LABEL
USE MMesh
USE MFace,              ONLY:TVFace, Prepare_FaceMesh,TWLine,Prepare_Waterline
USE MReadInputFiles,    ONLY:Read_NP_GaussQuad,Read_Mechanical_Coefs,TMech,   &
                             Read_FirstOrderLoad,TLoad1,Read_Motion,TSource,  &
                             READ_POTENTIALS_VELOCITIES,TpotVel,              &
                             READ_GENERALIZED_NORMAL_BODY_dAREA,Read_Eps_Zmin,&
                             TMeshFS,Read_Prepare_FreeSurface_Mesh
USE MEnvironment,       ONLY: TEnvironment,FunVect_inverseDispersion
USE MLogFile
USE Constants,          ONLY: CZERO
USE MQSolverPreparation !CONTAINS:TQfreq,PREPARE_POTENTIAL_VELOCITIES
                        !PREPARE_BODY_DISPLACEMENT,DISCRETIZED_OMEGA_WAVENUMBER_FOR_QTF
                        !PREPARE_INERTIA_FORCE
                        !CALC_GENERALIZED_NORMAL_WATERLINE_dSEGMENT
                        !WRITE_QTFSOLVERLOGFILE
USE MQSolver            !CONTAINS:COMPUTATION_QTF_QUADRATIC,...
USE MQSolverPinkster    !CONTAINS:COMPUTATION_QTF_PINKSTER (Contrib=2)
USE MQSolverOutputFiles !CONTAINS: OutFileDM,OutFileDP,...
                        !INITIALIZE_OUTPUT_FILE,WRITE_QTF_DATA

IMPLICIT NONE
  INTEGER, INTENT(OUT) :: RC       ! 0 = success
!
INTEGER,parameter :: ID_DEBUG=0 ! for debugging, each QTFs terms will be saved
!
! ------Declaration variables
        TYPE(TID)                       :: ID
        TYPE(TMesh)                     :: Mesh
        TYPE(TMeshFS)                   :: MeshFS
        TYPE(TNemCal)                   :: inpNEMOHCAL
        TYPE(Tqtfinput)                 :: QTFinputNem
        TYPE(TEnvironment)              :: Env
        INTEGER                         :: Nw,Nbeta,Nbeta2    ! Number of Freq,direction
        REAL, ALLOCATABLE,DIMENSION(:)  :: w,kw,beta          ! vector of freq [rad/s],
                                                              ! wave numbers [rad/m],
                                                              ! direction angle [rad]
        REAL, ALLOCATABLE,DIMENSION(:)  :: wQbase             ! QTF omega table before
                                                              ! forward-speed shift
        TYPE(TWLine)  :: WLine          ! Waterline
        TYPE(TVFace)  :: VFace          ! Face of body panel
        TYPE(TVFace)  :: VFaceFS        ! Face of free surface panel
        TYPE(TMech)   :: MechCoef       ! Mechanical Coef
        TYPE(TLoad1)  :: Forces1        ! First order forces
        TYPE(TASYMP)  :: ASYMP_PARAM    ! parameters for asymptotic free surface force
        TYPE(TSourceQ):: SOURCEDISTRQ   ! perturbion and radiation source distribution
        INTEGER       :: NP_GQ          ! Number of point for Gauss Quad. Integration
        INTEGER       :: Nintegration   ! Number of excitation force integration
        INTEGER       :: Nradiation     ! Number of radiation problem
        INTEGER       :: Nbodies        ! Number of bodies
        COMPLEX,ALLOCATABLE,DIMENSION(:,:,:)    :: Motion       ! Complex RAO
        TYPE(TPotVel)                           :: datPotVel    ! data Pot & vel
        TYPE(TPotVel)                           :: datPotVelQ    ! data Pot & vel for QTF
        TYPE(TPotVel)                           :: datPotVelFS   ! data Pot & vel (FreeSurface)
        TYPE(TPotVel)                           :: datPotVelQFS  ! data Pot & vel for QTF (FreeSurface)

        INTEGER                                 :: I,Ibeta1,Ibeta2,Iinteg,Ipanel,Ibeta2temp
        INTEGER                                 :: Iw1,Iw2,IwQ
        INTEGER                                 :: NPFlow        ! Number of flow points
        INTEGER                                 :: NPFlowFS      ! Number of flow points (Free-surface)
        REAL,ALLOCATABLE,DIMENSION(:,:)         :: genNormal_dS  ! generalized Normal on panel
                                                           ! time the area of the panel
        REAL,ALLOCATABLE,DIMENSION(:,:)         :: genNormalWLine_dGamma! generalized Normal
                                                   !on wLine segment time the segm. length
        REAL,ALLOCATABLE,DIMENSION(:,:)         :: IntegAxis,StiffMat
        COMPLEX,ALLOCATABLE,DIMENSION(:,:,:,:)  :: BDisplaceQ!Body displacement
        COMPLEX,ALLOCATABLE,DIMENSION(:,:,:)    :: InertiaForceQ
        COMPLEX,ALLOCATABLE,DIMENSION(:,:,:)    :: RotAnglesQ,TransMotionQ
        !freq related variables For QTF computation
        TYPE(TQfreq)                            :: Qfreq
        REAL                                    :: winputQ(3), BForwardSpeed,delwiter
        INTEGER                                 :: NwQ    ! Number of wave freq
        !---------
        INTEGER                                 :: SwitchQuadHM,SwitchBiDir
        REAL                                    :: EPS_ZMIN
        ! ---- what Contrib asks for (see SET_QTF_CONTRIB in MNemohCal) ----
        LOGICAL                                 :: LDUOK,LPinkster,LHASBO,LHASFS
        COMPLEX, ALLOCATABLE,DIMENSION(:,:,:)   :: QTF_DUOK ,QTF_HASBO
        COMPLEX, ALLOCATABLE,DIMENSION(:,:,:)   :: QTF_HASFS,QTF_HASFS_ASYMP
        INTEGER                                 :: Iterm,ufile
        CHARACTER(LEN=1)                        :: strI
        !
        CHARACTER(LEN=1000)                :: LogTextToBeWritten
        REAL                               :: tcpu_start
        ! --- wall-clock profiling (feasibility study) ---
        INTEGER(8)                         :: clk_rate,ck0,ck1,ck2,ckA,ckB
        REAL(8)                            :: t_prep,t_loop,t_duok,t_hasbo,t_write,t_compute
        ! task table / result buffers (OpenMP over frequency pairs)
        INTEGER                            :: itask,Npairs,Ntasks,NsumOut
        INTEGER, ALLOCATABLE               :: TLIST(:,:)
        COMPLEX, ALLOCATABLE               :: RES_DUOK(:,:,:,:),RES_HASBO(:,:,:,:)
        COMPLEX, ALLOCATABLE               :: RES_HASFS(:,:,:,:),RES_ASYMP(:,:,:,:)
        COMPLEX, ALLOCATABLE               :: RES_PINKSTER(:,:,:,:)
        INTEGER                            :: uDM,uDP,uHM,uHP,uSM,uSP,uAM,uAP,uPK
        REAL(8)                            :: t_pinkster


!
!   --- Initialize and read input datas -----------------------------------------------
!
        RC = 0
        CALL SYSTEM_CLOCK(ck0,clk_rate)
        t_duok=0.D0; t_hasbo=0.D0; t_write=0.D0; t_pinkster=0.D0
        WRITE(*,*) 'QTF Solver preparation...'
        CALL ReadTID(ID)
    CALL ENSURE_TREE_QTF(TRIM(ID%ID))
    CALL LOAD_CONFIG(TRIM(ID%ID))
    CALL LOG_STAGE(TRIM(ID%ID), 'QTFsolver')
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
        !
        QTFinputNem  =InpNEMOHCAL%qtfinput
        Env          =InpNEMOHCAL%Env
        Nw           =InpNEMOHCAL%waveinput%NFreq
        Nbeta        =InpNEMOHCAL%waveinput%NBeta
        Nbodies      =InpNEMOHCAL%Nbodies
        Nintegration =InpNEMOHCAL%Nintegtot
        Nradiation   =InpNEMOHCAL%Nradtot
        winputQ      =InpNEMOHCAL%qtfinput%omega
        SwitchQuadHM =InpNEMOHCAL%qtfinput%switch_quadHM
        SwitchBiDir  =InpNEMOHCAL%qtfinput%bidirection
        NwQ          =winputQ(1)
        BForwardSpeed=InpNEMOHCAL%qtfinput%body_forward_speed
        NP_GQ        =Read_NP_GaussQuad(TRIM(ID%ID))
        EPS_ZMIN     =Read_Eps_Zmin(TRIM(ID%ID))
        !
        LDUOK     = InpNEMOHCAL%qtfinput%LDUOK
        LPinkster = InpNEMOHCAL%qtfinput%LPinkster
        LHASBO    = InpNEMOHCAL%qtfinput%LHASBO
        LHASFS    = InpNEMOHCAL%qtfinput%LHASFS
        WRITE(*,'(A,I0,A)') ' [QTF] Contrib = ',InpNEMOHCAL%qtfinput%Ncontrib, &
              ' -> '//TRIM(QTF_CONTRIB_LABEL(InpNEMOHCAL%qtfinput%Ncontrib))
        !
        CALL Prepare_FaceMesh(Mesh,NP_GQ,VFace)
        CALL Prepare_Waterline(VFace,EPS_ZMIN,Mesh%xy_diameter,Mesh%Npanels,WLine)
        !
        NPFlow   =(Mesh%Npanels+WLine%NWLineSeg)*2**Mesh%Isym !Number of flow point
        !
!       -------------------------------------
!       Prepare Free-surface mesh (Full QTF only, Contrib=4)
        IF  (LHASFS) THEN
          CALL Read_Prepare_FreeSurface_Mesh(TRIM(ID%ID),MeshFS,QTFinputNem)
          CALL Prepare_FaceMesh(MeshFS%Mesh,NP_GQ,VFaceFS)
          NPFlowFS   =(MeshFS%Mesh%Npanels+MeshFS%BdyLine%NWLineSeg)*2**MeshFS%Mesh%Isym !Number of flow point
        ENDIF
!       --------------------------------------

        !Dynamic Memory allocation
        ALLOCATE(IntegAxis(3,Nintegration))
        ALLOCATE(StiffMat(Nintegration,Nintegration))
        ALLOCATE(Motion(Nw,Nradiation,Nbeta))

        ALLOCATE(w(Nw),kw(Nw),beta(Nbeta))
        ALLOCATE(genNormal_dS(Nintegration,Mesh%Npanels*2**Mesh%Isym))
        ALLOCATE(genNormalWLine_dGamma(Nintegration,Wline%NWLineseg*2**Mesh%Isym))
        ALLOCATE(InertiaForceQ(NwQ,Nbeta,Nintegration))
        ALLOCATE(RotAnglesQ(NwQ,Nbeta,3*Nbodies))
        ALLOCATE(TransMotionQ(NwQ,Nbeta,Nradiation))
        ALLOCATE(QTF_DUOK(Nintegration,2,7))!2 is for QTF- and QTF+, 7 for all the terms
        ALLOCATE(QTF_HASBO(Nintegration,2,7))

        IF  (LHASFS) THEN
        ALLOCATE(QTF_HASFS(Nintegration,2,10))!2 is for QTF- and QTF+, 7 for all the terms
        ALLOCATE(QTF_HASFS_ASYMP(Nintegration,2,3))
        ENDIF

        !
        IntegAxis=IntegrationAXIS_FROM_MNEMOHCAL(InpNEMOHCAL)
        !
        CALL Read_Mechanical_Coefs(TRIM(ID%ID),Nradiation,MechCoef)
        StiffMat=MechCoef%StiffMat+MechCoef%StiffMat_EXT
        !
        CALL Read_FirstOrderLoad(TRIM(ID%ID),Nw,Nbeta,Nintegration,Nradiation,Forces1)
        CALL Read_Motion(TRIM(ID%ID),Nw,Nbeta,Nradiation,Motion)!Complex RAO
        CALL READ_POTENTIALS_VELOCITIES(TRIM(ID%ID),Nw,Nbeta,NRadiation,                 &
                NPFlow,datPotVel,w,kw,beta,ID_BODY)
        IF (ANY(datPotVel%TotPot /= datPotVel%TotPot)) WRITE(*,*) ' [DBG] NaN in RAW TotPot'
        IF (ANY(datPotVel%TotVel /= datPotVel%TotVel)) WRITE(*,*) ' [DBG] NaN in RAW TotVel'
        WRITE(*,'(A,ES12.4)') ' [DBG] max|RAW TotPot| =',MAXVAL(ABS(datPotVel%TotPot))

        CALL READ_GENERALIZED_NORMAL_BODY_dAREA(TRIM(ID%ID),Mesh%Npanels*2**Mesh%Isym,   &
                                                          Nintegration,genNormal_dS)
        CALL CALC_GENERALIZED_NORMAL_WATERLINE_dSEGMENT(Mesh,Nintegration,WLine,         &
                                                InpNEMOHCAL, genNormalWLine_dGamma)
        !READ Free-surface potentials and velocities
        IF  (LHASFS) THEN
          CALL READ_POTENTIALS_VELOCITIES(TRIM(ID%ID),Nw,Nbeta,NRadiation,               &
                NPFlowFS,datPotVelFS,w,kw,beta,ID_FREESURFACE)
        ENDIF

        ! QTF is computed on the load-case omega table itself: w(:) is the
        ! first-order table read from the potential files above (rad/s, after
        ! any Hz/period conversion), so both grids are identical by
        ! construction.  A legacy explicit QTF list still overrides it.
        ALLOCATE(wQbase(NwQ))
        CALL QTF_FREQUENCY_TABLE(InpNEMOHCAL%qtfinput, NwQ, wQbase, w)
        IF (InpNEMOHCAL%qtfinput%InheritLoadCase) THEN
          WRITE(*,'(A,I0,A,F9.4,A,F9.4,A)')                                  &
            ' [grid] QTF frequencies follow the load-case table (NwQ = Nw = ',  &
            NwQ, ', ', wQbase(1), ' .. ', wQbase(NwQ), ' rad/s).'
        END IF
        CALL Discretized_omega_wavenumber_for_QTF(Nw,w,kw,NwQ,wQbase,Nbeta,beta,   &
                                                  BForwardSpeed,Env%depth,Env%g,Qfreq)
        DEALLOCATE(wQbase)


        CALL PREPARE_POTENTIAL_VELOCITIES(Qfreq,Nw,w,Nbeta,beta,NPFlow,                  &
                Nradiation,datPotVel,datPotVelQ,ID_BODY)
        IF (ANY(datPotVelQ%TotPot /= datPotVelQ%TotPot)) WRITE(*,*) ' [DBG] NaN after INTERP TotPot'
        IF (ANY(datPotVelQ%TotVel /= datPotVelQ%TotVel)) WRITE(*,*) ' [DBG] NaN after INTERP TotVel'
        WRITE(*,'(A,ES12.4)') ' [DBG] max|INTERP TotPot| =',MAXVAL(ABS(datPotVelQ%TotPot))
        IF (ANY(datPotVelQ%RadPot /= datPotVelQ%RadPot)) WRITE(*,*) ' [DBG] NaN in RadPot'
        IF (ANY(datPotVelQ%RadVel /= datPotVelQ%RadVel)) WRITE(*,*) ' [DBG] NaN in RadVel'

        IF  (LHASFS) THEN
         WRITE(*,*) 'QTF Solver preparation, Free-Surface mesh...'
         CALL PREPARE_POTENTIAL_VELOCITIES(Qfreq,Nw,w,Nbeta,beta,NPFlowFS,               &
                Nradiation,datPotVelFS,datPotVelQFS,ID_FREESURFACE)
         CALL PREPARE_ASYMP_PARAM(MeshFS%Radius_Ext,MeshFS%NpointsR,                     &
                                                        MeshFS%NBessel,ASYMP_PARAM)
         CALL PREPARE_SOURCE_DISTRIBUTION(TRIM(ID%ID),Qfreq,Nw,w,Nbeta,beta,             &
                 Mesh%Npanels,Nradiation,Motion,SOURCEDISTRQ)
        ENDIF

        CALL PREPARE_BODY_DISPLACEMENT(Qfreq,Nw,w,Nbeta,Nradiation,NPFlow,Nbodies,       &
                                        Mesh,WLine,InpNEMOHCAL,Motion,BdisplaceQ)

        CALL PREPARE_INERTIA_FORCES(MechCoef,Motion,Nw,Nbeta,Nradiation,Nintegration,    &
                                        w,Qfreq,Forces1,InertiaForceQ)
        CALL PREPARE_ROTATION_ANGLES(Motion,Nw,Nbeta,Nradiation,Nbodies,                 &
                                        w,Qfreq,RotAnglesQ)
        CALL PREPARE_TRANSLATION_MOTION(Motion,Nw,Nbeta,Nradiation,Nbodies,              &
                                        w,Qfreq,TransMotionQ)

       CALL  INITIALIZE_OUTPUT_FILES(TRIM(ID%ID),LPinkster,LHASBO,LHASFS,ID_DEBUG)

       CALL SYSTEM_CLOCK(ck1,clk_rate)
       t_prep=REAL(ck1-ck0)/REAL(clk_rate)
       WRITE(*,'(A,F8.2,A)') ' [time] preparation =',t_prep,' s'

       WRITE(*,*) 'QTF Solver preparation, Done!'
       CALL WRITE_QTFSOLVERLOGFILE(TRIM(ID%ID),Nbeta,beta,Qfreq)
       CALL START_RECORD_TIME(tcpu_start,TRIM(ID%ID)//'/'//LogFILE,IdAppend)

        Nbeta2=Nbeta
        IF (SwitchBiDir==0) Nbeta2=1

        !==================================================================================
        ! Build the list of independent tasks (one task = one pair of frequencies).
        ! The order is identical to the original nested loops, so the serial write-back
        ! below produces byte-identical output files.
        !==================================================================================
        Npairs=NwQ*(NwQ+1)/2
        Ntasks=Nbeta*Nbeta2*Npairs
        ALLOCATE(TLIST(4,Ntasks))
        itask=0
        DO Ibeta1=1,Nbeta
           DO Ibeta2temp=1,Nbeta2
              IF (SwitchBiDir==0) Ibeta2=Ibeta1
              IF (SwitchBiDir==1) Ibeta2=Ibeta2temp
              DO IwQ=0,NwQ-1
                 DO Iw1=IwQ+1,NwQ
                    itask=itask+1
                    TLIST(1,itask)=Ibeta1
                    TLIST(2,itask)=Ibeta2
                    TLIST(3,itask)=Iw1
                    TLIST(4,itask)=Iw1-IwQ
                 ENDDO
              ENDDO
           ENDDO
        ENDDO
        WRITE(*,'(A,I7,A,I4,A,I3,A)') ' QTF tasks =',Ntasks,'  (NwQ=',NwQ,', Nbeta=',Nbeta,')'

        !----------------------------------------------------------------------------------
        ! Frequency pairs whose sum frequency lies outside the first-order table lose their
        ! sum-frequency terms: INTERP_RADIATION_* in MQSolver zero the omega1+omega2 half
        ! for those pairs.  OUT_QTFP_N still comes out finite, so the loss is invisible
        ! unless it is reported here.  Counting the pairs before the solve starts shows
        ! how much of the output is affected - one line from inside the loop cannot tell
        ! 1 pair from all of them.
        !----------------------------------------------------------------------------------
        NsumOut=0
        DO itask=1,Ntasks
           IF (Qfreq%wQ(TLIST(3,itask),1)+Qfreq%wQ(TLIST(4,itask),1)              &
               .GT.Qfreq%wQ(NwQ,1)) NsumOut=NsumOut+1
        ENDDO
        ! Only HASBO / HASFS / ASYMP interpolate at omega1+omega2; DUOK never does, so a
        ! DUOK-only run must stay silent.
        IF (NsumOut.GT.0 .AND. (LHASBO .OR. LHASFS)) THEN
           WRITE(*,'(A,I6,A,I6,A,ES11.4,A)') ' [warn] ',NsumOut,' of ',Ntasks,      &
                ' frequency pairs have omega1+omega2 > first-order table max (',   &
                Qfreq%wQ(NwQ,1),' rad/s)'
           WRITE(*,'(A)') '        their sum-frequency terms (HASBO/HASFS/ASYMP) '// &
                'are set to ZERO'
           WRITE(*,'(A)') '        difference-frequency terms are NOT affected'
           WRITE(*,'(A,ES11.4,A)') '        fix: raise the Nemoh.cal load-case '//  &
                'omega upper limit to at least ', 2.0*MAXVAL(Qfreq%wQ), ' rad/s'
           CALL FLUSH(6)
        END IF

        ! Result buffers: all terms are kept so that ID_DEBUG files can also be written
        ! afterwards, in the original order.
        ALLOCATE(RES_DUOK(Nintegration,2,7,Ntasks))
        ALLOCATE(RES_HASBO(Nintegration,2,7,Ntasks))
        RES_DUOK=0; RES_HASBO=0
        IF (LPinkster) THEN
           ! One term only, so a single slot instead of the 7 used by DUOK:
           ! 6x2x1xNtasks complex is 28 MB on the FPU grid, not 200.
           ALLOCATE(RES_PINKSTER(Nintegration,2,1,Ntasks))
           RES_PINKSTER=0
        ENDIF
        IF (LHASFS) THEN
           ALLOCATE(RES_HASFS(Nintegration,2,10,Ntasks))
           ALLOCATE(RES_ASYMP(Nintegration,2,3,Ntasks))
           RES_HASFS=0; RES_ASYMP=0
        ENDIF

        CALL SYSTEM_CLOCK(ck1,clk_rate)

        !$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(DYNAMIC,1)                              &
        !$OMP   PRIVATE(itask,Ibeta1,Ibeta2,Iw1,Iw2,ckA,ckB)
        DO itask=1,Ntasks
           Ibeta1=TLIST(1,itask)
           Ibeta2=TLIST(2,itask)
           Iw1   =TLIST(3,itask)
           Iw2   =TLIST(4,itask)

           IF (LDUOK) THEN
              CALL SYSTEM_CLOCK(ckA,clk_rate)
              CALL COMPUTATION_QTF_QUADRATIC(Iw1,Iw2,Ibeta1,Ibeta2,Nintegration,&
                      Mesh,VFace,WLine,NwQ,Nbeta,NPFlow,Nbodies,Env%rho,Env%g,  &
                      datPotVelQ,BdisplaceQ,genNormal_dS,genNormalWLine_dGamma, &
                      Qfreq%wQ,beta,InertiaForceQ,RotAnglesQ,IntegAxis,         &
                      StiffMat,TransMotionQ,SwitchQuadHM,RES_DUOK(:,:,:,itask))
              CALL SYSTEM_CLOCK(ckB,clk_rate)
              !$OMP ATOMIC UPDATE
              t_duok=t_duok+REAL(ckB-ckA)/REAL(clk_rate)
           ENDIF

           IF (LPinkster) THEN
              CALL SYSTEM_CLOCK(ckA,clk_rate)
              CALL COMPUTATION_QTF_PINKSTER(Qfreq%wQ(Iw1,Ibeta1),                &
                      Qfreq%wQ(Iw2,Ibeta2),Qfreq%kQ(Iw1,Ibeta1),                 &
                      Qfreq%kQ(Iw2,Ibeta2),Env%g,Env%depth,Nw,w,                 &
                      Forces1%excitation(:,:,Ibeta1),Nintegration,               &
                      RES_PINKSTER(:,:,1,itask))
              CALL SYSTEM_CLOCK(ckB,clk_rate)
              !$OMP ATOMIC UPDATE
              t_pinkster=t_pinkster+REAL(ckB-ckA)/REAL(clk_rate)
           ENDIF

           IF (LHASBO) THEN
              CALL SYSTEM_CLOCK(ckA,clk_rate)
              CALL COMPUTATION_QTF_POTENTIAL_BODYFORCE(Iw1,Iw2,Ibeta1,Ibeta2,   &
                      Nintegration,Mesh,VFace,WLine,NwQ,Nbeta,NPFlow,Nbodies,   &
                      Env, datPotVelQ,BdisplaceQ,genNormal_dS,                  &
                      Nw, w,Qfreq,beta,RotAnglesQ,RES_HASBO(:,:,:,itask))
              CALL SYSTEM_CLOCK(ckB,clk_rate)
              !$OMP ATOMIC UPDATE
              t_hasbo=t_hasbo+REAL(ckB-ckA)/REAL(clk_rate)
           ENDIF

           IF (LHASFS) THEN
              CALL COMPUTATION_QTF_POTENTIAL_FREESURFACEFORCE(Iw1,Iw2,Ibeta1,   &
                      Ibeta2,Nintegration,MeshFS,NwQ,Nbeta,NPFlowFS,Nbodies,    &
                      Env,datPotVelQFS,Nw,w,Qfreq,beta,RES_HASFS(:,:,:,itask))

              CALL COMPUTATION_QTF_POTENTIAL_FREESURFACEFORCE_ASYMP(Iw1,Iw2,    &
                      Ibeta1,Ibeta2,Nintegration,NwQ,Nbeta,Env,Nw,w,Qfreq,      &
                      beta,Mesh,ASYMP_PARAM,SOURCEDISTRQ,RES_ASYMP(:,:,:,itask))
           ENDIF
        ENDDO
        !$OMP END PARALLEL DO

        CALL SYSTEM_CLOCK(ck2,clk_rate)
        t_compute=REAL(ck2-ck1)/REAL(clk_rate)

        !==================================================================================
        ! Serial write-back in the original order (identical files, no append races).
        ! Each file is opened once and kept open: the per-pair open/close sequence used
        ! to dominate I/O time on Windows (~2.4 s of 7.4 s for 210 pairs).
        !==================================================================================
        CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFileDM,uDM)
        CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFileDP,uDP)
        IF (LPinkster) THEN
           CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFilePKM,uPK)
        ENDIF
        IF (LHASBO) THEN
           CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFileHBM,uHM)
           CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFileHBP,uHP)
        ENDIF
        IF (LHASFS) THEN
           CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFileHFSM,uSM)
           CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFileHFSP,uSP)
           CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFileASYM,uAM)
           CALL OPEN_QTF_APPEND(TRIM(ID%ID)//OutQTFDir//OutFileASYP,uAP)
        ENDIF

        DO itask=1,Ntasks
           Ibeta1=TLIST(1,itask)
           Ibeta2=TLIST(2,itask)
           Iw1   =TLIST(3,itask)
           Iw2   =TLIST(4,itask)

           IF (LDUOK) THEN
              CALL WRITE_QTF_ROWS(uDM,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,1,RES_DUOK(:,:,7,itask))
              CALL WRITE_QTF_ROWS(uDP,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,2,RES_DUOK(:,:,7,itask))
           ENDIF
           IF (LPinkster) THEN
              ! Difference frequency only: the term is a slow-drift model, so it
              ! has no sum-frequency counterpart and no "P" file is written.
              CALL WRITE_QTF_ROWS(uPK,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,1,RES_PINKSTER(:,:,1,itask))
           ENDIF
           IF (LHASBO) THEN
              CALL WRITE_QTF_ROWS(uHM,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,1,RES_HASBO(:,:,7,itask))
              CALL WRITE_QTF_ROWS(uHP,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,2,RES_HASBO(:,:,7,itask))
           ENDIF
           IF (LHASFS) THEN
              CALL WRITE_QTF_ROWS(uSM,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,1,RES_HASFS(:,:,10,itask))
              CALL WRITE_QTF_ROWS(uSP,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,2,RES_HASFS(:,:,10,itask))
              CALL WRITE_QTF_ROWS(uAM,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,1,RES_ASYMP(:,:,3,itask))
              CALL WRITE_QTF_ROWS(uAP,Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),  &
                     beta(Ibeta1),beta(Ibeta2),Nintegration,2,RES_ASYMP(:,:,3,itask))
           ENDIF
        ENDDO
        CLOSE(uDM); CLOSE(uDP)
        IF (LPinkster) CLOSE(uPK)
        IF (LHASBO) THEN
           CLOSE(uHM); CLOSE(uHP)
        ENDIF
        IF (LHASFS) THEN
           CLOSE(uSM); CLOSE(uSP); CLOSE(uAM); CLOSE(uAP)
        ENDIF

        ! Per-term debug files (ID_DEBUG=1) keep the original one-open-per-pair path.
        IF (ID_DEBUG==1) THEN
           DO itask=1,Ntasks
              Ibeta1=TLIST(1,itask)
              Ibeta2=TLIST(2,itask)
              Iw1   =TLIST(3,itask)
              Iw2   =TLIST(4,itask)
              IF (LDUOK) THEN
                 DO Iterm=1,6
                    WRITE(strI,'(I0.1)') Iterm
                    CALL WRITE_QTF_DATA(TRIM(ID%ID),OutFileDM_term//strI//'.dat',  &
                            OutFileDP_term//strI//'.dat',Nintegration,             &
                            Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),             &
                            beta(Ibeta1),beta(Ibeta2),RES_DUOK(:,:,Iterm,itask))
                 ENDDO
              ENDIF
              IF (LHASBO) THEN
                 DO Iterm=1,6
                    WRITE(strI,'(I0.1)') Iterm
                    CALL WRITE_QTF_DATA(TRIM(ID%ID),OutFileHBM_term//strI//'.dat', &
                            OutFileHBP_term//strI//'.dat',Nintegration,            &
                            Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),             &
                            beta(Ibeta1),beta(Ibeta2),RES_HASBO(:,:,Iterm,itask))
                 ENDDO
              ENDIF
              IF (LHASFS) THEN
                 DO Iterm=1,9
                    WRITE(strI,'(I0.1)') Iterm
                    CALL WRITE_QTF_DATA(TRIM(ID%ID),OutFileHFSM_term//strI//'.dat', &
                            OutFileHFSP_term//strI//'.dat',Nintegration,            &
                            Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),              &
                            beta(Ibeta1),beta(Ibeta2),RES_HASFS(:,:,Iterm,itask))
                 ENDDO
                 DO Iterm=1,2
                    WRITE(strI,'(I0.1)') Iterm
                    CALL WRITE_QTF_DATA(TRIM(ID%ID),OutFileASYM_term//strI//'.dat', &
                            OutFileASYP_term//strI//'.dat',Nintegration,            &
                            Qfreq%wQ(Iw1,Ibeta1),Qfreq%wQ(Iw2,Ibeta2),              &
                            beta(Ibeta1),beta(Ibeta2),RES_ASYMP(:,:,Iterm,itask))
                 ENDDO
              ENDIF
           ENDDO
        ENDIF

        CALL SYSTEM_CLOCK(ck2,clk_rate)
        t_write=REAL(ck2-ck1)/REAL(clk_rate)-t_compute
        DEALLOCATE(TLIST,RES_DUOK,RES_HASBO)
        IF (LPinkster) DEALLOCATE(RES_PINKSTER)
        IF (LHASFS) DEALLOCATE(RES_HASFS,RES_ASYMP)

        CALL SYSTEM_CLOCK(ck2,clk_rate)
        t_loop=REAL(ck2-ck0)/REAL(clk_rate)
        WRITE(*,'(A,F9.2,A)') ' [time] loop total   =',t_loop,' s'
        WRITE(*,'(A,F9.2,A)') ' [time]   DUOK        =',t_duok,' s'
        IF (LPinkster)                                                        &
        WRITE(*,'(A,F9.2,A)') ' [time]   PINKSTER    =',t_pinkster,' s'
        IF (LHASBO)                                                           &
        WRITE(*,'(A,F9.2,A)') ' [time]   HASBO       =',t_hasbo,' s'
        WRITE(*,'(A,F9.2,A)') ' [time]   IO/other    =',                       &
              t_loop-t_duok-t_hasbo-t_pinkster,' s'

        CALL END_RECORD_TIME(tcpu_start,TRIM(ID%ID)//'/'//LogFILE)
        WRITE(LogTextToBeWritten,*) '---- DONE ---'
        CALL WRITE_LOGFILE(TRIM(ID%ID)//'/'//LogFILE,TRIM(LogTextToBeWritten),IdAppend,IdprintTerm)

! ----- Finalize ---------------------------------------------------------------------------
!       DEALOCATING variables
        DEALLOCATE(w,kw,beta)
        DO I=1,InpNEMOHCAL%Nbodies
                DEALLOCATE(inpNEMOHCAL%bodyinput(I)%RadCase)
                DEALLOCATE(inpNEMOHCAL%bodyinput(I)%IntCase)
        ENDDO
        DEALLOCATE(inpNEMOHCAL%bodyinput,IntegAxis)
        DEALLOCATE(Motion,StiffMat,TransMotionQ,RotAnglesQ)
        DEALLOCATE(VFace%X,VFace%XM,VFace%N,VFace%A,VFace%tDis)
        DEALLOCATE(VFace%dXdXG_WGQ_per_A,VFace%XM_GQ)
        DEALLOCATE(datPotVelQ%TotPot,datPotVelQ%TotVel)
        DEALLOCATE(datPotVelQ%RadPot,datPotVelQ%RadVel)
        DEALLOCATE(Qfreq%wQ,Qfreq%kQ)
        DEALLOCATE(Qfreq%diffwQ,Qfreq%sumwQ)
        DEALLOCATE(Qfreq%InterpPotSwitch)
        DEALLOCATE(genNormal_dS,genNormalWLine_dGamma)
        DEALLOCATE(BDisplaceQ)
        DEALLOCATE(InertiaForceQ)
        DEALLOCATE(QTF_DUOK,QTF_HASBO)
        IF  (LHASFS) THEN
          DEALLOCATE(datPotVelQFS%IncPot)
          DEALLOCATE(datPotVelQFS%IncVel)
          DEALLOCATE(datPotVelQFS%TotPot)
          DEALLOCATE(datPotVelQFS%TotVel)
          DEALLOCATE(datPotVelQFS%RadPot)
          DEALLOCATE(datPotVelQFS%RadVel)
          DEALLOCATE(QTF_HASFS)
          DEALLOCATE(QTF_HASFS_ASYMP)
          DEALLOCATE(SOURCEDISTRQ%ZIGB_Per)
          DEALLOCATE(SOURCEDISTRQ%ZIGS_Per)
          DEALLOCATE(SOURCEDISTRQ%ZIGB_Rad)
          DEALLOCATE(SOURCEDISTRQ%ZIGS_Rad)
        ENDIF

END SUBROUTINE RUN_QTF_SOLVER
