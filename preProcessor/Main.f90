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
!   - A. Babarit
!   - R. Kurnia
!--------------------------------------------------------------------------------------
!
!   NEMOH V1.0 - preProcessor - January 2014
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - PROGRAM Main became SUBROUTINE RUN_PRE so that NemohAll can
!       call the stage in-process; preProc.exe is kept by EntryPre.
!     - Body conditions are also written as a binary container.
!     - The effective configuration is echoed at start-up.
!     - Outputs of a previous run are removed first: a stale
!       results/index.dat made postProc fail with "End of file".
!     - Waterline clip summary printed in section 2 when the mesh had to
!       be cut at z = 0 (the cut itself is done in MMeshPre::ReadTMesh).
!--------------------------------------------------------------------------------------

    SUBROUTINE RUN_PRE
!
    USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT32
    USE M_DIRECTORY
    USE M_CONFIG, ONLY: LOAD_CONFIG, PRINT_CONFIG
    USE M_LOG, ONLY: LOG_STAGE, LOG_NAME
    USE M_REPORT, ONLY: REPORT_SECTION, REPORT_KV, REPORT_ITEM, REPORT_TAG, &
                        REPORT_BLANK
    USE MBinary, ONLY: BIN_WRITE_HEAD, BIN_WRITE_END
    USE M_HYDROSTATIC, ONLY: RUN_HYDROSTATIC
    USE Constants
    USE Elementary_functions
    USE MEnvironment
    USE MIdentification
    USE MNemohCal,              ONLY:TNemCal,READ_TNEMOHCAL,IdFreqHz,IdPeriod, &
                                     Discretized_Omega_and_Beta
    USE MMeshPre
    USE BodyConditions
    USE Integration
!
    IMPLICIT NONE
!
    TYPE(TID) :: ID                     ! Calculation identification data
    TYPE(TMesh) :: Mesh                 ! Mesh data
    TYPE(TEnvironment) :: Environment   ! Environment data
    TYPE(TNemCal)      :: inpNEMOHCAL
!   Wave frequencies
    INTEGER :: Nw
    REAL :: wmin,wmax
    REAL,DIMENSION(:),ALLOCATABLE :: w
!   Radiation cases
    INTEGER :: Nradiation
    COMPLEX,DIMENSION(:),ALLOCATABLE :: NVEL
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: NormalVelocity
!   Diffraction cases
    INTEGER :: Nbeta
    REAL :: betamin,betamax
    REAL,DIMENSION(:),ALLOCATABLE :: beta
    COMPLEX,DIMENSION(:),ALLOCATABLE :: Pressure
!   Force integration cases
    INTEGER :: Switch_Potential
    INTEGER :: Nintegration
    REAL,DIMENSION(:),ALLOCATABLE :: NDS
    REAL,DIMENSION(:,:),ALLOCATABLE :: FNDS
!   Froude Krylov forces
    COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: FKforce
    REAL,DIMENSION(4,3) :: P
    INTEGER  :: IMN,jj
    REAL :: ZMN
!   Free surface visualisation
    INTEGER :: Switch_FreeSurface
    INTEGER :: Nx,Ny
    REAL :: Lx,Ly
!   Kochin function
    INTEGER :: Switch_Kochin
    INTEGER :: NTheta
    REAL :: Thetamin,Thetamax
!   Source distribution
    INTEGER :: Switch_SourceDistr
!   Other local variables
    INTEGER :: M
    INTEGER :: i,j,c,k,IdBody,IdMode,indsum
!   Text helpers for the layout
    CHARACTER(LEN=200) :: msg, lin
!   Names of the six degrees of freedom, in the order of the 0/1 mask
    CHARACTER(LEN=6),DIMENSION(6),PARAMETER :: DOFNAME = &
         (/'surge ','sway  ','heave ','roll  ','pitch ','yaw   '/)
!   Binary dump of the body conditions (see the block that writes it)
    INTEGER :: NPtot,Nrow,ipID,jpID,fsz
    INTEGER,DIMENSION(:),ALLOCATABLE :: IType
!
!   --- Initialize and read input datas ----------------------------------------------------------------------------------------
!
    CALL ReadTID(ID)
    CALL ENSURE_TREE_BEM(TRIM(ID%ID))
    CALL LOAD_CONFIG(TRIM(ID%ID))
    CALL LOG_STAGE(TRIM(ID%ID), 'preProc', 'model check + hydrostatics')
!   Echo the merged run-time configuration so that a suspicious result can be
!   traced back to the settings that produced it without reverse-engineering
!   the three config layers (default < input_solver.txt < env < nemoh.conf).
!   The solver and postProc read the same file; they print it on one line only.
    CALL PRINT_CONFIG(.TRUE.)
!   Remove the files this program writes from a previous run.  A stale
!   results/index.dat is what made postProc crash with 'End of file' when the
!   chain was re-run on a changed mesh without cleaning results/ by hand.
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/index.dat')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/FKForce.dat')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/FKForce.tec')
!   Nemoh.cal first: ReadTMesh needs the body list (mesh file names), and the
!   point/panel counts now come from the .dat files themselves.
    CALL READ_TNEMOHCAL(TRIM(ID%ID),InpNEMOHCAL)
    CALL ReadTMesh(Mesh,InpNEMOHCAL,TRIM(ID%ID))
!   Normal-orientation diagnostics are printed in section 2, after the case
!   summary, so that the console reads case -> check -> files written.
!   ----------- passing inputs ------------------------------------------
    Environment =InpNEMOHCAL%Env
    Nradiation  =InpNEMOHCAL%Nradtot
    Nintegration=InpNEMOHCAL%Nintegtot
    Nw          =InpNEMOHCAL%waveinput%NFreq
    Nbeta       =InpNEMOHCAL%waveinput%NBeta
    ALLOCATE(w(Nw))
    ALLOCATE(beta(Nbeta))
    ! Frequencies/directions may be given as a range or as an explicit list;
    ! Discretized_Omega_and_Beta handles both and converts to rad/s and radians.
    CALL Discretized_Omega_and_Beta(0,InpNEMOHCAL%waveinput,Nw,Nbeta,w,beta)
    Switch_Potential  =InpNEMOHCAL%OptOUTPUT%Switch_POTENTIAL
    Switch_Kochin     =InpNEMOHCAL%OptOUTPUT%Kochin%Switch
    Ntheta            =InpNEMOHCAL%OptOUTPUT%Kochin%Ntheta
    thetamin          =InpNEMOHCAL%OptOUTPUT%Kochin%min_theta
    thetamax          =InpNEMOHCAL%OptOUTPUT%Kochin%max_theta
    Switch_FreeSurface=InpNEMOHCAL%OptOUTPUT%Freesurface%Switch
    Nx                =InpNEMOHCAL%OptOUTPUT%Freesurface%Nx
    Ny                =InpNEMOHCAL%OptOUTPUT%Freesurface%Ny
    Lx                =InpNEMOHCAL%OptOUTPUT%Freesurface%Lx
    Ly                =InpNEMOHCAL%OptOUTPUT%Freesurface%Ly
    Switch_SourceDistr=InpNEMOHCAL%OptOUTPUT%Switch_SourceDistr
! ---------------------------------------------------------------------------
!   Section 1: what is going to be solved.
!   The per-body geometry (nodes, panels, symmetry) is reported once here and is
!   therefore NOT repeated by the hydrostatic summary that follows.
    CALL REPORT_BLANK()
    CALL REPORT_SECTION(1, 'Case')

    ! "." means the program was started inside the model directory: the mesh
    ! file name identifies the model better than a dot.
    IF (TRIM(ID%ID) == '.') THEN
      CALL REPORT_KV('model', TRIM(InpNEMOHCAL%bodyinput(1)%meshfile))
    ELSE
      CALL REPORT_KV('model', TRIM(ID%ID))
    END IF
    IF (Mesh%Isym == 1) THEN
      WRITE(msg,'(I0,A,I0,A,I0,A)') Mesh%Npoints, ' nodes, ', Mesh%Npanels,   &
           ' panels -> ', Mesh%Npanels*2, ' unknowns (ISYM=1)'
    ELSE
      WRITE(msg,'(I0,A,I0,A,I0,A)') Mesh%Npoints, ' nodes, ', Mesh%Npanels,   &
           ' panels -> ', Mesh%Npanels, ' unknowns (full body)'
    END IF
    CALL REPORT_KV('mesh', TRIM(msg))

!   Density and gravity are the two numbers every force in the run is scaled by,
!   and neither used to appear anywhere on the console: a run at rho = 1000
!   instead of 1025 produced a log that looked identical to the correct one.
    WRITE(msg,'(F0.3,A)') Environment%RHO, ' kg/m^3'
    CALL REPORT_KV('density', TRIM(msg))
    WRITE(msg,'(F0.3,A)') Environment%G, ' m/s^2'
    CALL REPORT_KV('gravity', TRIM(msg))

    IF (Environment%Depth.GT.0.) THEN
      WRITE(msg,'(F0.2,A)') Environment%Depth, ' m'
    ELSE
      WRITE(msg,'(A)') 'infinite'
    END IF
    CALL REPORT_KV('depth', TRIM(msg))

    IF (Environment%Xeff /= 0. .OR. Environment%Yeff /= 0.) THEN
      WRITE(msg,'(F0.3,A,F0.3,A)') Environment%Xeff, ', ', Environment%Yeff, ' m'
      CALL REPORT_KV('wave probe', TRIM(msg))
    END IF

!   --- what the body block actually switched on --------------------------------
!   The COG line and the two 0/1 masks are the whole of the simplified body
!   block, and none of the three was echoed.  A body with roll masked out read
!   exactly like a 6-DOF run until the RAO file came out with a silent zero row,
!   and a COG typed with the wrong sign moved the rotation centre of roll, pitch
!   and yaw without a single word in the log.  Both change the answer, so both
!   are printed with the case summary rather than left to be re-derived from the
!   .cal file.
    DO IdBody=1,InpNEMOHCAL%Nbodies
      IF (InpNEMOHCAL%bodyinput(IdBody)%HAS_COG) THEN
        WRITE(msg,'(F6.3,A,F6.3,A,F6.3,A)')                                &
             InpNEMOHCAL%bodyinput(IdBody)%COG(1), ', ',                    &
             InpNEMOHCAL%bodyinput(IdBody)%COG(2), ', ',                    &
             InpNEMOHCAL%bodyinput(IdBody)%COG(3), ' m'
      ELSE
        WRITE(msg,'(A)') 'not given (classic one-line-per-DOF layout)'
      END IF
      IF (InpNEMOHCAL%Nbodies == 1) THEN
        CALL REPORT_KV('COG', TRIM(msg))
      ELSE
        WRITE(lin,'(A,I0)') 'COG body ', IdBody
        CALL REPORT_KV(TRIM(lin), TRIM(msg))
      END IF
    END DO

!   Active degrees of freedom, by name: the mask is a row of six 0/1 values in
!   the .cal file, which is easy to write and impossible to read back at a
!   glance once the file is a week old.  RadCase() stores the DOF as the pair
!   (ICase, Direction) inherited from the classic layout -- ICase = 1 means a
!   translation along Direction, 2 a rotation about it -- so the name is
!   reconstructed from the two of them rather than from the entry index.
    lin = ' '
    DO IdBody=1,InpNEMOHCAL%Nbodies
      DO IdMode=1,InpNEMOHCAL%bodyinput(IdBody)%NRadiation
        c = InpNEMOHCAL%bodyinput(IdBody)%RadCase(IdMode)%ICase
        j = 0
        IF (ABS(InpNEMOHCAL%bodyinput(IdBody)%RadCase(IdMode)%Direction(1) - 1.) &
            < 1.E-6) THEN
          j = 1
        ELSE IF (ABS(InpNEMOHCAL%bodyinput(IdBody)%RadCase(IdMode)%Direction(2) - 1.) &
            < 1.E-6) THEN
          j = 2
        ELSE IF (ABS(InpNEMOHCAL%bodyinput(IdBody)%RadCase(IdMode)%Direction(3) - 1.) &
            < 1.E-6) THEN
          j = 3
        END IF
        IF ((j > 0) .AND. (c == 1)) lin = TRIM(lin)//' '//TRIM(DOFNAME(j))
        IF ((j > 0) .AND. (c == 2)) lin = TRIM(lin)//' '//TRIM(DOFNAME(j+3))
      END DO
    END DO
    WRITE(msg,'(I0,A,I0,A)') Nradiation, ' motion, ', Nintegration, ' force'
    CALL REPORT_KV('DOF', TRIM(msg))
    IF ((InpNEMOHCAL%Nbodies == 1) .AND. (LEN_TRIM(lin) > 0)) THEN
      CALL REPORT_KV('DOF active', TRIM(ADJUSTL(lin)))
    END IF

    SELECT CASE (InpNEMOHCAL%Switch_Hydrostatic)
    CASE (0)
      CALL REPORT_KV('hydrostatic', 'off (flag 0 in Nemoh.cal)')
    CASE (2)
      CALL REPORT_KV('hydrostatic', 'on (flag 2: hydrostatics only)')
      CALL REPORT_ITEM('the BEM solve and the post-processing are skipped')
    CASE DEFAULT
      CALL REPORT_KV('hydrostatic', 'on')
    END SELECT

!   Frequencies and periods, in full.  The list used to be collapsed to
!   "0.1257 .. 1.7952 rad/s": enough for a glance, but it says nothing about the
!   spacing (log in omega, log in T, or irregular) and hides which index a
!   suspicious RAO belongs to.  Both quantities are printed because the wave
!   input is written in periods as often as in omega, and two (omega, T) pairs
!   per row keep the whole table inside the 78-column console.  The unit of the
!   omega column is spelled out in the header and the unit the .cal file used is
!   echoed above it, so a table of 0.13 ... 1.80 cannot be mistaken for Hz.
    SELECT CASE (InpNEMOHCAL%waveinput%FreqType)
    CASE (IdPeriod)
      WRITE(msg,'(I0,A)') Nw, ' values, given as periods T [s]  (Freq type 3)'
    CASE (IdFreqHz)
      WRITE(msg,'(I0,A)') Nw, ' values, given as frequencies f [Hz]  (Freq type 2)'
    CASE DEFAULT
      WRITE(msg,'(I0,A)') Nw, ' values, given as omega [rad/s]  (Freq type 1)'
    END SELECT
    CALL REPORT_KV('frequencies', TRIM(msg))
    CALL REPORT_ITEM('omega = angular frequency in rad/s, f [Hz] = omega/2/pi')
    WRITE(lin,'(A3,2X,A12,2X,A6,2X,A3,2X,A12,2X,A6)') 'idx','omega[rad/s]',       &
         'T[s]','idx','omega[rad/s]','T[s]'
    CALL REPORT_ITEM(TRIM(lin))
    DO j=1,Nw,2
      IF (j+1 <= Nw) THEN
        WRITE(lin,'(I3,2X,F12.5,2X,F6.2,2X,I3,2X,F12.5,2X,F6.2)') j, w(j),      &
             DPI/w(j), j+1, w(j+1), DPI/w(j+1)
      ELSE
        WRITE(lin,'(I3,2X,F12.5,2X,F6.2)') j, w(j), DPI/w(j)
      END IF
      CALL REPORT_ITEM(TRIM(lin))
    END DO

!   Directions, in full as well: the heading index is what the .cal file, the
!   diffraction cases and the RAO plots refer to, so the list is never replaced
!   by a range.  Six per row at nine characters stays inside the console width.
    WRITE(msg,'(I0,A)') Nbeta, ' values, deg'
    CALL REPORT_KV('directions', TRIM(msg))
    DO j=1,Nbeta,6
      WRITE(lin,'(6F9.2)') beta(j:MIN(j+5,Nbeta))*180./PI
      CALL REPORT_ITEM(TRIM(lin))
    END DO

    WRITE(msg,'(I0,A,I0,A,I0,A,I0,A)') (Nbeta+Nradiation)*Nw, '  =  ', Nw,         &
         ' freq x (', Nbeta, ' waves + ', Nradiation, ' radiation)'
    CALL REPORT_KV('problems', TRIM(msg))
    IF (Nintegration /= Nradiation) THEN
      WRITE(msg,'(I0,A)') Nintegration, ' force integration cases'
      CALL REPORT_KV('forces', TRIM(msg))
    END IF

!   --- what the run is going to write ------------------------------------------
!   The post-processing block is nine switches deep and none was echoed, so
!   "why is there no Kochin.dat" could only be answered by re-opening the .cal
!   file and counting lines.  They are printed here as four words on one row,
!   always in the same order, so two runs can be compared by eye.
!   Switches are printed as the same 0/1 the .cal file uses, so the row can be
!   checked against the file without translating words back into numbers.
    lin = 'RAO '                                                          &
          //MERGE('1','0',InpNEMOHCAL%OptOUTPUT%Switch_RAO /= 0)          &
          //', far '//MERGE('1','0',Switch_Kochin /= 0)                    &
          //', near '//MERGE('1','0',InpNEMOHCAL%OptOUTPUT%Switch_Nearfield /= 0) &
          //', pressure '//MERGE('1','0',Switch_Potential /= 0)
    CALL REPORT_KV('post', TRIM(lin))

    IF (InpNEMOHCAL%OptOUTPUT%IRF%Switch /= 0) THEN
      WRITE(msg,'(A,F0.4,A,F0.1,A)') 'dt ',                             &
           InpNEMOHCAL%OptOUTPUT%IRF%time_step, ' s over ',              &
           InpNEMOHCAL%OptOUTPUT%IRF%duration, ' s'
    ELSE
      WRITE(msg,'(A)') 'off'
    END IF
    CALL REPORT_KV('IRF', TRIM(msg))

    IF (InpNEMOHCAL%OptOUTPUT%Freesurface%Switch /= 0) THEN
      WRITE(msg,'(I0,A,I0,A,F0.2,A,F0.2,A)') Nx, ' x ', Ny, ' points over ', &
           Lx, ' x ', Ly, ' m'
    ELSE
      WRITE(msg,'(A)') 'off'
    END IF
    CALL REPORT_KV('free surface', TRIM(msg))

!   The QTF block: nine lines that are read only when the flag on its first
!   line is 1.  A file can therefore carry a completely stale QTF block that
!   nothing reads, which is exactly what happened in the FPU case: its Contrib
!   line still says "2 = DUOK+HASBO" from the pre-1.7 numbering, while the
!   current reader turns 2 into DUOK + Pinkster.  Printing the label the reader
!   actually built is the only way that mismatch becomes visible.
    IF (InpNEMOHCAL%OptOUTPUT%Switch_SourceDistr /= 0) THEN
      IF (InpNEMOHCAL%qtfinput%InheritLoadCase) THEN
        WRITE(msg,'(A,I0,A)') 'on, ', NINT(InpNEMOHCAL%qtfinput%omega(1)), &
             ' values inherited from the load case'
      ELSE
        WRITE(msg,'(A,I0,A,F0.4,A,F0.4,A)') 'on, ',                       &
             NINT(InpNEMOHCAL%qtfinput%omega(1)), ' values, ',            &
             InpNEMOHCAL%qtfinput%omega(2), ' .. ',                       &
             InpNEMOHCAL%qtfinput%omega(3), ' rad/s'
      END IF
      CALL REPORT_KV('QTF', TRIM(msg))

      WRITE(lin,'(A,I0,A)') 'Contrib ', InpNEMOHCAL%qtfinput%NContrib, ' ='
      IF (InpNEMOHCAL%qtfinput%LHASFS) THEN
        lin = TRIM(lin)//' DUOK+HASBO+HASFS+ASYMP'
      ELSE IF (InpNEMOHCAL%qtfinput%LHASBO) THEN
        lin = TRIM(lin)//' DUOK+HASBO'
      ELSE IF (InpNEMOHCAL%qtfinput%LPinkster) THEN
        lin = TRIM(lin)//' DUOK+Pinkster'
      ELSE
        lin = TRIM(lin)//' DUOK'
      END IF
      IF (InpNEMOHCAL%qtfinput%bidirection /= 0) THEN
        lin = TRIM(lin)//', bi-directional'
      ELSE
        lin = TRIM(lin)//', unidirectional'
      END IF
      CALL REPORT_KV('QTF mode', TRIM(lin))

      lin = ' '
      IF (InpNEMOHCAL%qtfinput%switch_qtfduok  /= 0) lin = 'DUOK '
      IF (InpNEMOHCAL%qtfinput%switch_qtfhasbo /= 0) lin = TRIM(lin)//'+HASBO '
      IF (InpNEMOHCAL%qtfinput%switch_qtfhasfs /= 0) lin = TRIM(lin)//'+HASFS '
      IF (LEN_TRIM(lin) == 0) lin = 'total only'
      IF (InpNEMOHCAL%qtfinput%switch_quadHM /= 0) THEN
        lin = TRIM(lin)//', quad. hydrostatic on'
      ELSE
        lin = TRIM(lin)//', quad. hydrostatic off'
      END IF
      CALL REPORT_KV('QTF output', TRIM(lin))
    ELSE
      CALL REPORT_KV('QTF', 'off (flag 0: the QTF block is not read)')
    END IF
!
!   --- Section 2: did the model read correctly? ---------------------------------
!   CHECK_NORMALS prints its own [warn]/[ok] rows under the value column, so the
!   whole check reads as one block instead of a paragraph that interrupts the case
!   summary (it used to be printed during ReadTMesh, before anything else).
    CALL REPORT_BLANK()
    CALL REPORT_SECTION(2, 'Model check')
    SELECT CASE (InpNEMOHCAL%CalFormat)
    CASE (2)
      CALL REPORT_KV('Nemoh.cal', 'simplified layout (COG + DOF masks)')
    CASE (3)
      CALL REPORT_KV('Nemoh.cal', 'mixed layout (bodies differ, both read)')
    CASE DEFAULT
      CALL REPORT_KV('Nemoh.cal', 'classic layout (one line per DOF)')
    END SELECT
    WRITE(msg,'(I0,A)') InpNEMOHCAL%Nbodies, ' body(ies) in the mesh'
    CALL REPORT_KV('bodies', TRIM(msg))
    CALL CHECK_NORMALS(Mesh)
    CALL CHECK_GEOMETRY(Mesh)
    CALL REPORT_WATERLINE_CLIP()
!
!   --- Generate force integration file ----------------------------------------------------------------------------------------
!
    ALLOCATE(FNDS(Nintegration,Mesh%Npanels*2**Mesh%Isym))
    ALLOCATE(NDS(Mesh%Npanels*2**Mesh%Isym))
    indsum=1
    DO IdBody=1,InpNEMOHCAL%Nbodies
        DO IdMode=1,InpNEMOHCAL%bodyinput(IdBody)%NIntegration
        CALL ComputeNDS(Mesh,IdBody,InpNEMOHCAL%bodyinput(IdBody)%IntCase(IdMode)%ICase,&
                InpNEMOHCAL%bodyinput(IdBody)%IntCase(IdMode)%Direction(1:3),           &
                InpNEMOHCAL%bodyinput(IdBody)%IntCase(IdMode)%Axis(1:3),NDS)
                DO c=1,Mesh%Npanels*2**Mesh%Isym
                FNDS(indsum,c)=NDS(c)
                END DO
                indsum=indsum+1
        END DO
    END DO
    DEALLOCATE(NDS)
    OPEN(11,FILE=TRIM(ID%ID)//'/mesh/Integration.dat')
    WRITE(11,*) Nintegration
    DO j=1,Nintegration
        WRITE(11,*) (FNDS(j,c),c=1,Mesh%Npanels*2**Mesh%Isym)
    END DO
    CLOSE(11)
!
!   --- Generate body conditions and calculate FK forces ----------------------------------------------------------------------------------------
!
    ALLOCATE(NVEL(Mesh%Npanels*2**Mesh%Isym))
    ALLOCATE(PRESSURE(Mesh%Npanels*2**Mesh%Isym))
    ALLOCATE(FKForce(Nw,Nbeta,Nintegration))
    ALLOCATE(NormalVelocity(Mesh%Npanels*2**Mesh%Isym,(Nbeta+Nradiation)*Nw))
    DO i=1,Nw
        DO j=1,Nbeta
            CALL ComputeDiffractionCondition(Mesh,w(i),Beta(j),Environment,PRESSURE,NVEL)
            DO c=1,Mesh%Npanels*2**Mesh%Isym
                NormalVelocity(c,j+(i-1)*(Nbeta+Nradiation))=NVEL(c)
            END DO
!           Calculate the corresponding FK forces
            DO k=1,Nintegration
                FKForce(i,j,k)=0.
                DO c=1,Mesh%nPanels*2**Mesh%Isym
                    FKForce(i,j,k)=FKForce(i,j,k)-PRESSURE(c)*FNDS(k,c)
                END DO
            END DO
        END DO
        indsum=1
        DO IdBody=1,InpNEMOHCAL%Nbodies
                DO IdMode=1,InpNEMOHCAL%bodyinput(IdBody)%NRadiation
                CALL ComputeRadiationCondition(Mesh,IdBody,                     &
                        InpNEMOHCAL%bodyinput(IdBody)%RadCase(IdMode)%ICase,         &
                        InpNEMOHCAL%bodyinput(IdBody)%RadCase(IdMode)%Direction(1:3),&
                        InpNEMOHCAL%bodyinput(IdBody)%RadCase(IdMode)%Axis(1:3),NVEL)
                     DO c=1,Mesh%Npanels*2**Mesh%Isym
                        NormalVelocity(c,indsum+Nbeta+(i-1)*(Nbeta+Nradiation))=NVEL(c)
                     END DO
                indsum=indsum+1
                END DO
        END DO
    END DO
    CLOSE(11)
    DEALLOCATE(PRESSURE,NVEL,FNDS)
!
!   --- Save body conditions ----------------------------------------------------------------------------------------
!   Unformatted (Common/MBinary.f90): this is Npanels*2**Isym x Nproblems complex
!   numbers - 37 MB instead of the 158 MB of the ASCII version on the FPU case -
!   and the solver reloads it with one statement per array instead of 4.6 million
!   list-directed reads (73.8 s of cold start-up).
!
!   Payload, after the 20-byte header:
!     int32   Nproblems, int32 Nrow
!     real    Omega(Nproblems)          w(i) repeated (Nbeta+Nradiation) times
!     int32   Switch_Type(Nproblems)    DIFFRACTION first, then RADIATION
!     int32   Switch_Potential  (Nproblems)
!     int32   Switch_FreeSurface(Nproblems)
!     int32   Switch_Kochin     (Nproblems)
!     int32   Switch_SourceDistr(Nproblems)
!     complex NormalVelocity(Nrow,Nproblems)
!
    NPtot = (Nbeta+Nradiation)*Nw
    Nrow  = Mesh%Npanels*2**Mesh%Isym
    ALLOCATE(IType(NPtot))
    ipID = 0
    DO i=1,Nw
      DO jpID=1,Nbeta
        ipID = ipID+1
        IType(ipID) = DIFFRACTION_PROBLEM
      END DO
      DO jpID=1,Nradiation
        ipID = ipID+1
        IType(ipID) = RADIATION_PROBLEM
      END DO
    END DO
    OPEN(11,FILE=TRIM(ID%ID)//'/Normalvelocities.dat',ACCESS='STREAM', &
         FORM='UNFORMATTED',STATUS='REPLACE')
    CALL BIN_WRITE_HEAD(11,'NVEL')
    WRITE(11) INT(NPtot,INT32), INT(Nrow,INT32)
    WRITE(11) ((w(i),j=1,Nbeta+Nradiation),i=1,Nw)
    WRITE(11) IType
    WRITE(11) (Switch_Potential,  i=1,NPtot)
    WRITE(11) (Switch_FreeSurface,i=1,NPtot)
    WRITE(11) (Switch_Kochin,     i=1,NPtot)
    WRITE(11) (Switch_SourceDistr,i=1,NPtot)
    WRITE(11) NormalVelocity
    CALL BIN_WRITE_END(11)
    CLOSE(11)
    INQUIRE(FILE=TRIM(ID%ID)//'/Normalvelocities.dat', SIZE=fsz)
    ! Reported in section 3, together with every other file this stage writes:
    ! printing it here split the file list in two and landed in the middle of the
    ! case summary.
    DEALLOCATE(IType)
    DEALLOCATE(NormalVelocity)
!
!   --- Save FK forces ----------------------------------------------------------------------------------------
!
    OPEN(10,FILE=TRIM(ID%ID)//'/results/FKForce.tec')
    WRITE(10,'(A)') 'VARIABLES="w (rad/s)"'
    indsum=1
    DO IdBody=1,InpNEMOHCAL%Nbodies
        DO IdMode=1,InpNEMOHCAL%bodyinput(IdBody)%NIntegration
        WRITE(10,'(A,I4,I4,A,I4,I4,A)') '"abs(F',IdBody,indsum,')" "angle(F',IdBody,indsum,')"'
        indsum=indsum+1
        END DO
    END DO
    DO c=1,Nbeta
        WRITE(10,'(A,F7.3,A,I6,A)') 'Zone t="FKforce - beta = ',beta(c)*180./PI,'",I=',Nw,',F=POINT'
        DO i=1,Nw
            WRITE(10,'(80(X,E14.7))') w(i),(ABS(FKForce(i,c,k)),ATAN2(IMAG(FKForce(i,c,k)),REAL(FKForce(i,c,k))),k=1,Nintegration)
        END DO
    END DO
    CLOSE(10)
    OPEN(10,FILE=TRIM(ID%ID)//'/results/FKForce.dat')
    DO k=1,Nintegration
        WRITE(10,*) ((ABS(FKForce(i,c,k)),ATAN2(IMAG(FKForce(i,c,k)),REAL(FKForce(i,c,k))),c=1,Nbeta),(0.*c,0.*c,c=1,Nradiation),i=1,Nw)
    END DO
    CLOSE(10)
    DEALLOCATE(FKForce)
!
!   --- Generate Free Surface visualisation file ----------------------------------------------------------------------
!
    OPEN(11,FILE=TRIM(ID%ID)//'/mesh/Freesurface.dat')
    WRITE(11,*) Nx*Ny,(Nx-1)*(Ny-1)
    DO i=1,Nx
        DO j=1,Ny
            WRITE(11,'(3(X,E14.7))') -0.5*Lx+Lx*(i-1)/(Nx-1),-0.5*Ly+Ly*(j-1)/(Ny-1),0.
        END DO
    END DO
    DO i=1,Nx-1
        DO j=1,Ny-1
            WRITE(11,'(4(X,I7))') j+(i-1)*Ny,j+1+(i-1)*Ny,j+1+i*Ny,j+i*Ny
        END DO
    END DO
    CLOSE(11)
!
!   --- Generate Kochin file ----------------------------------------------------------------------------------------
!
    OPEN(11,FILE=TRIM(ID%ID)//'/mesh/Kochin.dat')
    WRITE(11,*) NTheta
    IF (Ntheta.GT.0) THEN
        IF (NTheta.GT.1) THEN
            DO j=1,NTheta
                WRITE(11,*) (Thetamin+(Thetamax-Thetamin)*(j-1)/(NTheta-1))*PI/180.
            END DO
        ELSE
            WRITE(11,*) Thetamin*PI/180.
        END IF
    END IF
    CLOSE(11)
!
!   --- Near-field switch ----------------------------------------------------------------------------------------
!   The solver does not parse Nemoh.cal itself (it reads Normalvelocities.dat), so the
!   near-field flag is handed over as a one-line file next to the Kochin grid.  A
!   missing file means "off", which keeps old working directories valid.
!
    OPEN(11,FILE=TRIM(ID%ID)//'/mesh/Nearfield.dat')
    !  /= 0 (not) == 1 (was): the near-field switch can now be 2 = "near field
    !  + combined output", and the solver must still dump the panel velocities
    !  in that case -- the combined file needs the near-field integrals.
    WRITE(11,'(I1)') MERGE(1, 0, InpNEMOHCAL%OptOUTPUT%Switch_Nearfield /= 0)
    CLOSE(11)
!
!   --- Save index of cases ----------------------------------------------------------------------------------------------
!
    OPEN(10,FILE=TRIM(ID%ID)//'/results/index.dat')
    WRITE(10,*) Nw,Nbeta,Nradiation,Nintegration,Ntheta
    WRITE(10,*) '--- Force ---'
    indsum=1
    DO IdBody=1,InpNEMOHCAL%Nbodies
        DO IdMode=1,InpNEMOHCAL%bodyinput(IdBody)%NIntegration
        WRITE(10,*) indsum,IdBody,IdMode
        indsum=indsum+1
        END DO
    END DO
    WRITE(10,*) '--- Motion ---'
    indsum=1
    DO IdBody=1,InpNEMOHCAL%Nbodies
        DO IdMode=1,InpNEMOHCAL%bodyinput(IdBody)%NRadiation
        WRITE(10,*) indsum,IdBody,IdMode
        indsum=indsum+1
        END DO
    END DO

    WRITE(10,*) (Beta(k),k=1,Nbeta)
    WRITE(10,*) (w(k),k=1,Nw)
!   postProc does READ(10,*) (theta(k),k=1,Ntheta), i.e. it always consumes one
!   record.  With NTheta=1 the expression below used to evaluate
!   (k-1)/(NTheta-1) = 0/0 and write NaN into index.dat; emit the single angle
!   (or a blank record when there are none) instead - the Kochin.dat block above
!   already guards this case.
    IF (Ntheta.GT.1) THEN
        WRITE(10,*) ((Thetamin+(Thetamax-Thetamin)*(k-1)/(NTheta-1))*PI/180.,k=1,Ntheta)
    ELSE IF (Ntheta.EQ.1) THEN
        WRITE(10,*) Thetamin*PI/180.
    ELSE
        WRITE(10,*)
    END IF
    CLOSE(10)
!
!   --- Model check finished; run the hydrostatic / inertia stage -------------
!   The two stages used to be two executables (preProc.exe, hydrosCal.exe).
!   They are now one program: the model check (Nemoh.cal + .dat files, see
!   ReadTMesh) and the hydrostatics below.  The hydrostatic stage writes its
!   own banner, so logfile.txt still shows [preProc] and [hydrosCal] as
!   separate sections.
!
!   --- Section 3: what landed on disk -------------------------------------------
!   One block instead of a line per file scattered through the run.
    CALL REPORT_BLANK()
    CALL REPORT_SECTION(3, 'Files written')
    WRITE(msg,'(I0,A,I0,A,F0.1,A)') Nrow, ' x ', NPtot, ' complex, ',          &
         REAL(fsz)/1048576., ' MB'
    CALL REPORT_KV('Normalvelocities', TRIM(msg))
    CALL REPORT_KV('results', 'index.dat  FKForce.dat  FKForce.tec')
    IF (Ntheta > 0) THEN
      CALL REPORT_KV('mesh', 'Integration.dat  Freesurface.dat  Kochin.dat  Nearfield.dat')
    ELSE
      CALL REPORT_KV('mesh', 'Integration.dat  Freesurface.dat  Nearfield.dat')
    END IF
!
!   --- Run the hydrostatic / inertia stage -------------------------------------
!   The two stages used to be two executables (preProc.exe, hydrosCal.exe).
!   They are now one program: the model check (Nemoh.cal + .dat files, see
!   ReadTMesh) and the hydrostatics below.  The hydrostatic stage prints its own
!   banner, so the console still separates "model check" from "hydrostatics".
!
!   Whether it actually computes anything is decided inside RUN_HYDROSTATIC from
!   the "--- Hydrostatic ---" switch of Nemoh.cal (0 = skip, leaving the existing
!   mesh/Kh.dat, mesh/Inertia*.dat and mesh/Hydrostatics.dat untouched); the
!   switch is checked there so that no caller can bypass it.
    CALL RUN_HYDROSTATIC(TRIM(ID%ID))
!
!   "Hydrostatic = 2" means the hydrostatic stage is the whole run.  Saying so
!   here, right after the stage, keeps the reason next to the thing it explains;
!   the actual stop is the driver's (SolverAll/NemohMain.f90), because a RETURN
!   from this subroutine would look to the driver like an ordinary preProc run.
    IF (InpNEMOHCAL%Switch_Hydrostatic == 2) THEN
      CALL REPORT_TAG('info', 'Hydrostatic = 2: the run stops after this stage')
      CALL REPORT_ITEM('solver and postProc are not started; nothing else is written')
    END IF
!
!   --- Finalize ----------------------------------------------------------------------------------------------------
!
    DEALLOCATE(w,Beta)
    DO IdBody=1,InpNEMOHCAL%Nbodies
      DEALLOCATE(inpNEMOHCAL%bodyinput(IdBody)%RadCase)
      DEALLOCATE(inpNEMOHCAL%bodyinput(IdBody)%IntCase)
    ENDDO
      DEALLOCATE(inpNEMOHCAL%bodyinput)
 !
    END SUBROUTINE RUN_PRE
