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
!   - R. Kurnia
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - Nemoh.cal reader rewritten (READ_TNEMOHCAL, 20+ helpers).
!     - Classic and simplified layout both accepted, plus explicit
!       frequency and direction lists.
!     - Per-body DOF masks, far-field and near-field switches, load
!       cases. QTF block: Contrib renumbered, explicit grid, Pinkster.
!     - rho, g and depth are checked against their physical domain.
!     - Every parse error now names the line and what was expected.
!     - "--- Hydrostatic ---" takes 0, 1 or 2 (skip / compute / compute
!       and stop after preProc); 2 is published through STOP_AFTER_PRE
!       for the stage driver.  CHECK_SWITCH grew an optional upper bound
!       so the other 0/1 switches keep their exact behaviour.
!--------------------------------------------------------------------------------------

        MODULE MNemohCal

          USE M_DIRECTORY

          USE Constants
          USE MEnvironment, only: TEnvironment
          USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT
          IMPLICIT NONE

          PUBLIC      :: READ_TNEMOHCAL

          ! True when Nemoh.cal asks for "Hydrostatic = 2", i.e. the hydrostatic
          ! stage runs and nothing else.  Set while the file is parsed and read by
          ! the stage driver (SolverAll/NemohMain.f90), which stops after RUN_PRE.
          ! It is a module variable rather than a component of TNemCal because the
          ! driver never sees the parsed file: it only calls RUN_PRE / RUN_SOLVER /
          ! RUN_POST and has no way to ask the stages what they read.
          LOGICAL, SAVE :: STOP_AFTER_PRE = .FALSE.

          INTEGER, PARAMETER :: IdRadFreq=1     !unit rad/s
          INTEGER, PARAMETER :: IdFreqHz =2     !unit Hz
          INTEGER, PARAMETER :: IdPeriod =3     !unit s

          ! Direction grid used when the far-field line only carries the 0/1 flag
          ! (1 = compute the Kochin spectra).  73 directions = 5 deg over 0..360,
          ! the resolution the drift-force studies of this project are calibrated on.
          ! A different grid can still be forced with the legacy three-value line.
          INTEGER, PARAMETER :: NTHETA_DEFAULT = 73
          REAL,    PARAMETER :: THETAMIN_DEFAULT = 0., THETAMAX_DEFAULT = 360.

          TYPE Twaveinput
              INTEGER  :: FreqType
              INTEGER  :: NFreq,NBeta
              REAL     :: Freq1,Freq2,Beta1,Beta2
              ! Explicit lists (alternative to the Freq1/Freq2 / Beta1/Beta2 range).
              ! When allocated they hold the frequencies (in the unit selected by
              ! FreqType) and the wave directions (in degrees) exactly as written in
              ! Nemoh.cal; the range values above are then unused.
              REAL, ALLOCATABLE :: FreqList(:)
              REAL, ALLOCATABLE :: BetaList(:)
          END TYPE Twaveinput

          TYPE TIRF
              INTEGER  :: Switch
              REAL     :: time_step,duration
          END TYPE TIRF

          TYPE TKochin
              INTEGER  :: Switch,Ntheta
              REAL     :: min_theta,max_theta   !degree
          END TYPE TKochin

          TYPE TFreesurface
              INTEGER     :: Switch
              INTEGER     :: NX,NY      !Number of points
              REAL        :: Lx,LY      !Length of domain
          END TYPE TFreesurface

          TYPE TOptOutput
              INTEGER            :: Switch_POTENTIAL
              INTEGER            :: Switch_SourceDistr
              INTEGER            :: Switch_RAO
              INTEGER            :: FreqType
              ! Near-field (pressure integration) mean drift force.  Written on a
              ! single optional line right below the Kochin line:
              !   0 = do not compute, 1 = compute, 2 = compute AND write the
              !   combined file (Fx,Fy,Mz far field + Fz,Mx,My near field).
              ! Files without that line get 0 here, so all existing Nemoh.cal
              ! keep working unchanged.  2 additionally requires Kochin%Switch = 1
              ! and Switch_RAO = 1 (see CHECK_NEARFIELD_COMBINE).
              INTEGER            :: Switch_Nearfield
              ! Phase reference of the first-order complex results (RAO and the
              ! excitation / diffraction / Froude-Krylov forces).  Written on a
              ! single optional line right below the "output frequency type"
              ! line:  0 = origin (historical NEMOH behaviour, the default when
              ! the line is absent), 1 = COG of each body.  AQWA references the
              ! phase to the COG, so 1 is what makes the two directly comparable.
              INTEGER            :: PhaseRef = 0
              TYPE(TIRF)         :: IRF
              TYPE(TKochin)      :: Kochin
              TYPE(TFreesurface) :: Freesurface
          END TYPE TOptOutput

          TYPE TBCase
              INTEGER :: ICase
              REAL,DIMENSION(3) :: Direction,Axis
          END TYPE TBCase

          TYPE Tbodyinput
               CHARACTER(LEN=100)       :: meshfile
               ! Point/panel counts as DECLARED in Nemoh.cal.  They are advisory
               ! only: the mesh file is the single source of truth (see
               ! CountMeshFile below and MMesh::ReadTMesh).  0 means "not given".
               INTEGER                  :: Npoints,NPanels
               INTEGER                  :: NRadiation
               INTEGER                  :: NIntegration
               ! Reference point written on the "COG, X, Y, Z" line of the
               ! simplified body block.  Used as the rotation centre of the
               ! roll/pitch/yaw cases and as the centre of gravity of the
               ! hydrostatic mass matrix, so Mesh.cal is no longer needed.
               REAL,DIMENSION(3)        :: COG = 0.
               LOGICAL                  :: HAS_COG = .FALSE.
               ! 1 = COG + two 0/1 DOF masks (simplified format); 0 = one line
               ! per DOF (classic).  In the simplified layout the number of
               ! degrees of freedom is the length of the masks themselves, and
               ! the active ones are the entries equal to 1.
               INTEGER                  :: DOFFormat = 0
               TYPE(TBCase),ALLOCATABLE :: RadCase(:)
               TYPE(TBCase),ALLOCATABLE :: IntCase(:)
          END TYPE Tbodyinput

          TYPE Tqtfinput
              ! Every integer below is initialised: the whole QTF block is read
              ! only when the flag on its first line is 1, so on a first-order
              ! run these members are never assigned.  The console summary in
              ! preProc echoes them, and echoing an undefined integer is the
              ! same failure mode as the uninitialised ZIGS_Rad: a number that
              ! looks plausible and changes between runs.
              INTEGER  :: switch_qtfp = 0   !LQTFP
              REAL,DIMENSION(3) :: omega = 0.   !rad freq [Nw,wmin,wmax]
              ! Optional explicit QTF omega grid (rad/s).  When allocated it
              ! replaces the evenly spaced [wmin,wmax] range, so the QTF
              ! table can be made identical to an external one (e.g. AQWA's
              ! 73 non-uniform frequencies) and point-by-point comparison
              ! needs no interpolation.
              REAL,ALLOCATABLE :: QTFfreqList(:)
              ! TRUE when the QTF frequency line is "0" (or an empty
              ! "0 0 0"): the QTF omega table IS the load-case omega table.
              ! omega(1) is then NFreq and the actual rad/s values are taken
              ! from the first-order potential files by QTF_FREQUENCY_TABLE.
              LOGICAL  :: InheritLoadCase = .FALSE.
              REAL     :: body_forward_speed = 0.   !body forward-speed
              INTEGER  :: bidirection = 0   !bi-direction
              INTEGER  :: NContrib = 0      !Contrib
              ! ---- what Contrib actually asks for -------------------------
              !   1 = DUOK only
              !   2 = DUOK + Pinkster (AQWA manual 5.6 replacement term)
              !   3 = DUOK + HASBO (second-order potential on the body)
              !   4 = DUOK + HASBO + HASFS + ASYMP (Full QTF)
              ! Set by SET_QTF_CONTRIB right after the line is read, so that no
              ! downstream stage has to remember which integer means what.
              LOGICAL  :: LDUOK     = .TRUE.
              LOGICAL  :: LPinkster = .FALSE.
              LOGICAL  :: LHASBO    = .FALSE.
              LOGICAL  :: LHASFS    = .FALSE.
              CHARACTER(LEN=100) :: FSmeshfile = 'NA'  !Free surface meshfile
              REAL     :: FSRe = 0.         !Free surface exterior radius
              INTEGER  :: FSNRe = 0         !Number of points in Free surface exterior radius
              INTEGER  :: FSNBessel = 0     !Number of bessel function
              INTEGER  :: FreqTypeOutput = 0!Frq type output
              INTEGER  :: switch_quadHM = 0 !quadratic hydrostatic and moment terms
              INTEGER  :: switch_qtfduok = 0!Loutduok
              INTEGER  :: switch_qtfhasbo = 0!Louthasbo
              INTEGER  :: switch_qtfhasfs = 0!Louthasfs
          END TYPE Tqtfinput

          TYPE TNemCal
              TYPE(Tenvironment)           :: Env
              INTEGER                      :: Nbodies,Nradtot,Nintegtot
              ! Layout of the file that was read, kept only to report what was
              ! understood: the readers auto-detect it line by line, so nothing
              ! downstream branches on these numbers.
              !   CalFormat  : the BODY block    1 = classic (one line per DOF)
              !                                  2 = simplified (COG + masks)
              !                                  3 = both layouts, one per body
              !   PostFormat : the post-processing block
              !                                  1 = classic (IRF first, 3 values)
              !                                  2 = simplified (freq type first)
              ! The two blocks are independent in the file and must not share a
              ! flag: a simplified post-processing block used to overwrite the
              ! body flag, so a classic body block was reported as simplified.
              INTEGER                      :: CalFormat = 1
              INTEGER                      :: PostFormat = 1
              ! Optional "--- Hydrostatic ---" block between the bodies and the
              ! load cases: 1 = compute the hydrostatic restoring / inertia
              ! stage in preProc (default, and the behaviour of every file that
              ! does not carry the block), 0 = skip it, 2 = compute it and then
              ! stop, so that a run produces the hydrostatics only.  The "stop"
              ! half of 2 is not decided here: this reader only records the
              ! value and publishes it through STOP_AFTER_PRE.
              INTEGER                      :: Switch_Hydrostatic = 1
              TYPE(Tbodyinput),ALLOCATABLE :: bodyinput(:)
              TYPE(Twaveinput)             :: waveinput
              TYPE(TOptOutput)             :: OptOUTPUT
              TYPE(Tqtfinput)              :: qtfinput
          END TYPE TNemCal

        CONTAINS

         SUBROUTINE READ_TNEMOHCAL(wd,InpNEMOHCAL)

          CHARACTER(LEN=*),     INTENT(IN)      :: wd
          TYPE(TNemCal),        INTENT(OUT)     :: InpNEMOHCAL

          !Local var
          INTEGER ufile,I,J,K
          INTEGER :: ios, IDECL(2)
          INTEGER :: n_simple                       ! bodies using the DOF-mask layout
          CHARACTER(LEN=1024) :: line
          LOGICAL :: exist_dir
          LOGICAL :: QTF_LINE_READ                  ! READ_PHASE_REF consumed the "----- QTF" header

          OPEN(NEWUNIT=ufile ,FILE=TRIM(wd)//'/Nemoh.cal',ACTION='READ',IOSTAT=ios)
          IF (ios /= 0) THEN
            WRITE(*,'(A)') ' ERROR: cannot open '//TRIM(wd)//'/Nemoh.cal'
            CALL FLUSH(6)   ! stdout first: the message above must not be lost
            ERROR STOP 1
          END IF

!         ---------------------------------------------------------------
!         Environment block.  The wave measurement point (XEFF YEFF) is
!         OPTIONAL: when the line after the depth is not a pair of numbers it is
!         taken as the "Description of floating bodies" header and both values
!         default to 0, i.e. the incident wave is measured at the origin.
!         ---------------------------------------------------------------
           CALL READ_TEXT_LINE(ufile, line, 'the environment header')
           CALL READ_ENV_VALUE(ufile, InpNEMOHCAL%Env%RHO,   'fluid density (kg/m3)')
           CALL READ_ENV_VALUE(ufile, InpNEMOHCAL%Env%G,     'gravity (m/s2)')
           CALL READ_ENV_VALUE(ufile, InpNEMOHCAL%Env%Depth, 'water depth (m)')
           CALL CHECK_ENV_DOMAIN(InpNEMOHCAL%Env%RHO, InpNEMOHCAL%Env%G, &
                                 InpNEMOHCAL%Env%Depth)

           CALL READ_TEXT_LINE(ufile, line, 'a line after the water depth')
           InpNEMOHCAL%Env%Xeff = 0.
           InpNEMOHCAL%Env%Yeff = 0.
           IF (IS_NUMBER_PAIR(line, IDECL)) THEN
             READ(line,*) InpNEMOHCAL%Env%Xeff, InpNEMOHCAL%Env%Yeff
             CALL READ_TEXT_LINE(ufile, line, 'the "floating bodies" header')
           END IF

           CALL READ_TEXT_LINE(ufile, line, 'the number of bodies')
           READ(line,*,IOSTAT=ios) InpNEMOHCAL%Nbodies
           IF ((ios /= 0).OR.(InpNEMOHCAL%Nbodies < 1)) THEN
             CALL CAL_FORM_ERROR(line, 'number of bodies', 'a positive integer')
           END IF

           !! ALLOCATE body input variable
           ALLOCATE(InpNEMOHCAL%bodyinput(InpNEMOHCAL%Nbodies))
           !!
           InpNEMOHCAL%Nradtot=0
           InpNEMOHCAL%Nintegtot=0

!         ---------------------------------------------------------------
!         Body blocks.  Two layouts are recognised, and they may be mixed from one
!         body to the next:
!
!           classic                          simplified
!           -------                          ----------
!           <meshfile>                       <meshfile>
!           540 300      (declared counts)   [540 300]   (optional, ignored)
!           6            (number of DOF)     39.6 0. 2. (COG, X Y Z)
!           1 1. 0. 0. 0. 0. 0.  ! Surge     [6]         (legacy DOF count, optional)
!           ... one line per DOF ...         1 1 1 1 1 1 (Motion DOF mask)
!           6            (number of forces)  1 1 1 1 1 1 (Force DOF mask)
!           ... one line per force ...       0           (additional info)
!           0            (additional info)
!
!         The two are told apart by the line that follows the (optional) counts:
!         three values = COG of the simplified block, one value = the number of
!         radiation DOFs of the classic block.  A simplified block needs no DOF
!         count at all: the masks give it (their length) and the active DOFs
!         (their 1s).  A legacy count line in front of the masks is still
!         accepted and cross-checked, so older files keep working unchanged.
!         ---------------------------------------------------------------
           DO I=1,InpNEMOHCAL%Nbodies
             CALL READ_TEXT_LINE(ufile, line, 'a "--- Body n ---" header')

             ! --- mesh file name: everything after ! or # is a comment -------
             CALL READ_TEXT_LINE(ufile, line, 'the mesh file name of a body')
             CALL STRIP_COMMENT(line)
             READ(line,*,IOSTAT=ios) InpNEMOHCAL%bodyinput(I)%meshfile
             IF (ios /= 0) THEN
               CALL CAL_FORM_ERROR(line, 'mesh file name', 'a file name')
             END IF

             ! --- declared point/panel counts: optional and advisory only ----
             CALL READ_TEXT_LINE(ufile, line, 'the point/panel count line')
             IF (IS_INTEGER_PAIR(line, IDECL)) THEN
               InpNEMOHCAL%bodyinput(I)%Npoints = IDECL(1)
               InpNEMOHCAL%bodyinput(I)%Npanels = IDECL(2)
               CALL READ_TEXT_LINE(ufile, line, 'the DOF description of a body')
             ELSE
               InpNEMOHCAL%bodyinput(I)%Npoints = 0
               InpNEMOHCAL%bodyinput(I)%Npanels = 0
             END IF

             SELECT CASE (COUNT_VALUES(line))
             CASE (3)
               ! ---- simplified block: COG + two 0/1 masks -----------------
               CALL STRIP_COMMENT(line)
               READ(line,*,IOSTAT=ios) InpNEMOHCAL%bodyinput(I)%COG
               IF (ios /= 0) THEN
                 CALL CAL_FORM_ERROR(line, 'COG line', 'xG yG zG')
               END IF
               InpNEMOHCAL%bodyinput(I)%HAS_COG = .TRUE.
               InpNEMOHCAL%bodyinput(I)%DOFFormat = 1
               CALL READ_DOF_MASK_BLOCK(ufile, I, InpNEMOHCAL)
             CASE (1)
               ! ---- classic block: one line per DOF ----------------------
               READ(line,*,IOSTAT=ios) InpNEMOHCAL%bodyinput(I)%NRadiation
               IF ((ios /= 0).OR.(InpNEMOHCAL%bodyinput(I)%NRadiation < 1) .OR. &
                   (InpNEMOHCAL%bodyinput(I)%NRadiation > 6)) THEN
                 CALL CAL_FORM_ERROR(line, 'number of degrees of freedom', &
                      '1..6, or the COG line "xG yG zG" of the simplified format')
               END IF
               InpNEMOHCAL%Nradtot=InpNEMOHCAL%Nradtot+                  &
                                   InpNEMOHCAL%bodyinput(I)%NRadiation
               ALLOCATE(InpNEMOHCAL%bodyinput(I)%RadCase(                &
                                InpNEMOHCAL%bodyinput(I)%NRadiation))
               DO J=1,InpNEMOHCAL%bodyinput(I)%NRadiation
                CALL READ_DOF_LINE(ufile, I, J, 'degree of freedom',        &
                                   InpNEMOHCAL%bodyinput(I)%RadCase(J))
               END DO
               CALL READ_TEXT_LINE(ufile, line, 'the number of generalised forces')
               READ(line,*,IOSTAT=ios) InpNEMOHCAL%bodyinput(I)%NIntegration
               IF ((ios /= 0).OR.(InpNEMOHCAL%bodyinput(I)%NIntegration < 1) .OR. &
                   (InpNEMOHCAL%bodyinput(I)%NIntegration > 6)) THEN
                 CALL CAL_FORM_ERROR(line, 'number of resulting generalised forces', &
                      '1..6')
               END IF
               InpNEMOHCAL%Nintegtot=InpNEMOHCAL%Nintegtot+              &
                                   InpNEMOHCAL%bodyinput(I)%NIntegration
               ALLOCATE(InpNEMOHCAL%bodyinput(I)%IntCase(                &
                                InpNEMOHCAL%bodyinput(I)%NIntegration))
               DO J=1,InpNEMOHCAL%bodyinput(I)%NIntegration
                CALL READ_DOF_LINE(ufile, I, J, 'generalised force',        &
                                   InpNEMOHCAL%bodyinput(I)%IntCase(J))
               END DO
               CALL SKIP_ADDITIONAL_LINES(ufile, I)
             CASE DEFAULT
               CALL CAL_FORM_ERROR(line, 'DOF description of a body', &
                    'the COG line "xG yG zG", or the number of degrees of freedom')
             END SELECT
           END DO

             ! ---- what the body blocks looked like, once all of them are read
             !      (bodies may legally use different layouts) ------------------
             n_simple = COUNT(InpNEMOHCAL%bodyinput(:)%DOFFormat == 1)
             IF (n_simple == 0) THEN
               InpNEMOHCAL%CalFormat = 1
             ELSE IF (n_simple == InpNEMOHCAL%Nbodies) THEN
               InpNEMOHCAL%CalFormat = 2
             ELSE
               InpNEMOHCAL%CalFormat = 3
             END IF

             CALL READ_HEADER_LINE(ufile, line, 'the "Load cases" header')
!         ---------------------------------------------------------------
!         Optional hydrostatic block, placed between the bodies and the load
!         cases:
!
!           --- Hydrostatic ---
!           1               ! Hydrostatic, 0,1,2=[ skip, compute, compute only ]
!
!         1 computes the restoring / inertia stage of preProc (the default,
!         and what every file without the block gets); 0 skips it, which is
!         what you want when the hydrostatics come from somewhere else;
!         2 computes it and then stops the run after preProc, so the solver and
!         the post-processing never start (the .cal-file equivalent of
!         "--upto=pre", and the two agree: whichever is stricter wins).
!         ---------------------------------------------------------------
             IF (INDEX(TO_UPPER(line), 'HYDROSTATIC') > 0) THEN
               CALL READ_NEXT_INT(ufile, InpNEMOHCAL%Switch_Hydrostatic, &
                                  'hydrostatic (0, 1 or 2)')
               CALL CHECK_SWITCH(InpNEMOHCAL%Switch_Hydrostatic, 'hydrostatic', 2)
               CALL READ_HEADER_LINE(ufile, line, 'the "Load cases" header')
             END IF
             ! Always assigned, block present or not, so that the flag can never
             ! keep a stale value from an earlier parse in the same process.
             STOP_AFTER_PRE = (InpNEMOHCAL%Switch_Hydrostatic == 2)
             CALL READ_LOAD_CASES(ufile, InpNEMOHCAL%waveinput)

!         ---------------------------------------------------------------
!         Post-processing block.  Again two layouts:
!
!           classic (IRF first, 3 values)   simplified (output frequency type
!           -----------------------------   first, 1 value)
!           0 0.1 10.   ! IRF               0        ! output freq type
!           1           ! Show pressure     1        ! RAO
!           0 0. 180.   ! far field         1        ! far field   (0/1 only)
!           [1]         ! near field        1        ! near field  (0/1 only)
!           0 50 400 400! free surface      0 0 0 0  ! free surface
!           1           ! RAO               0 0.1 10.! IRF
!           1           ! output freq type  0        ! Show pressure
!
!         The number of values on the first line decides: 1 = simplified,
!         3 = classic.  Everything downstream sees the same TOptOutput.
!
!         Near-field switch: 0 = off, 1 = pressure integration only,
!         2 = pressure integration + COMBINE with the far field, i.e. write
!         results/Drift_Force_unified.tec with Fx, Fy, Mz from the far field and
!         Fz, Mx, My from the near field.  2 needs the far field and the RAO on;
!         that is checked once the whole block has been read (CHECK_NEARFIELD_COMBINE).
!         ---------------------------------------------------------------
             CALL READ_TEXT_LINE(ufile, line, 'the "Post processing" header')
             CALL READ_TEXT_LINE(ufile, line, 'the first post-processing line')

             IF (COUNT_VALUES(line) == 1) THEN
               CALL READ_POSTPROCESS_SIMPLE(ufile, line, InpNEMOHCAL)
               InpNEMOHCAL%PostFormat = 2
             ELSE
               CALL STRIP_COMMENT(line)
               READ(line,*,IOSTAT=ios) InpNEMOHCAL%OptOUTPUT%IRF%Switch,    &
                                       InpNEMOHCAL%OptOUTPUT%IRF%time_step, &
                                       InpNEMOHCAL%OptOUTPUT%IRF%duration
               IF (ios /= 0) THEN
                 CALL CAL_FORM_ERROR(line, 'IRF line',                       &
                      '0/1, time step and duration,  or the output frequency type')
               END IF
               CALL READ_NEXT_INT(ufile, InpNEMOHCAL%OptOUTPUT%Switch_POTENTIAL, &
                                  'Show pressure')

               ! ---- far-field (Kochin spectra) switch: 0 = no, 1 = yes ----------
               CALL READ_FARFIELD_SWITCH(ufile, InpNEMOHCAL%OptOUTPUT)

               ! ---- optional near-field switch, read together with the block that
               ! ---- follows the far-field line (see READ_NEARFIELD_SWITCH below)
               CALL READ_NEARFIELD_SWITCH(ufile, InpNEMOHCAL%OptOUTPUT)

               IF (InpNEMOHCAL%OptOUTPUT%Freesurface%Nx.GT.0 ) THEN
                             InpNEMOHCAL%OptOUTPUT%Freesurface%Switch=1
               ELSE
                             InpNEMOHCAL%OptOUTPUT%Freesurface%Switch=0
               ENDIF

               CALL READ_NEXT_INT(ufile, InpNEMOHCAL%OptOUTPUT%Switch_RAO, &
                                  'Response Amplitude Operator (RAO)')
               CALL READ_NEXT_INT(ufile, InpNEMOHCAL%OptOUTPUT%FreqType, &
                                  'output frequency type')
             END IF

             ! ---- optional phase-reference line -------------------------------
             ! Read here, right after the last mandatory line of the block, so
             ! that both layouts share one reader.  It leaves the "----- QTF"
             ! header in the stream when it was not a switch line (old files).
             CALL READ_PHASE_REF(ufile, InpNEMOHCAL%OptOUTPUT, QTF_LINE_READ)

             ! 0 = "same unit as the load cases" (see the simplified block comment)
             IF (InpNEMOHCAL%OptOUTPUT%FreqType == 0) THEN
               InpNEMOHCAL%OptOUTPUT%FreqType = InpNEMOHCAL%waveinput%FreqType
             END IF

             ! The phase-reference reader has already consumed this header when
             ! the optional line was not there (it tells the two apart by the
             ! value count), so the record is only skipped when it is still ahead.
             IF (.NOT. QTF_LINE_READ) READ(ufile,*)! ---QTF----
             READ(ufile,*)InpNEMOHCAL%OptOUTPUT%Switch_SourceDistr
             IF (InpNEMOHCAL%OptOUTPUT%Switch_SourceDistr==1) THEN
               ! Reads the OPTIONAL legacy QTF frequency line (if present)
               ! and the bidirection line.  QTF frequencies now come from the
               ! load-case block, so no QTF frequency input is required.
               CALL READ_QTF_FREQUENCIES(ufile, InpNEMOHCAL%qtfinput,        &
                                        InpNEMOHCAL%waveinput%NFreq)
               !READ(ufile,*)InpNEMOHCAL%qtfinput%body_forward_speed
               InpNEMOHCAL%qtfinput%body_forward_speed=0 ! for now 0
               InpNEMOHCAL%qtfinput%switch_QTFP=1 ! always compute QTFP
               READ(ufile,*)InpNEMOHCAL%qtfinput%Ncontrib
               CALL SET_QTF_CONTRIB(InpNEMOHCAL%qtfinput)
               READ(ufile,*)InpNEMOHCAL%qtfinput%FSmeshfile
               READ(ufile,*)InpNEMOHCAL%qtfinput%FSRe,          &
                            InpNEMOHCAL%qtfinput%FSNRe,         &
                            InpNEMOHCAL%qtfinput%FSNBessel
               READ(ufile,*)InpNEMOHCAL%qtfinput%switch_quadHM
               READ(ufile,*)InpNEMOHCAL%qtfinput%FreqTypeOutput
               READ(ufile,*)InpNEMOHCAL%qtfinput%switch_qtfduok
               READ(ufile,*)InpNEMOHCAL%qtfinput%switch_qtfhasbo
               READ(ufile,*)InpNEMOHCAL%qtfinput%switch_qtfhasfs
               ! ---- consistency of Contrib with the free-surface mesh line ----
               ! The free-surface mesh is used by the Full QTF only (Contrib 4).
               CALL CHECK_QTF_CONTRIB_MESH(InpNEMOHCAL%qtfinput)
             ENDIF
          CLOSE(ufile)

          IF(InpNEMOHCAL%OptOUTPUT%Switch_SourceDistr==1) THEN
            !INQUIRE (DIRECTORY=TRIM(wd)//'/results/sources',           &
            !           EXIST=exist_dir) !this is Intel-specific
            INQUIRE (FILE=TRIM(wd)//'/results/sources/.',           &
                       EXIST=exist_dir)
            CALL ENSURE_DIR(TRIM(wd)//'/results/sources')
          END IF

!         ---- IRF parameters: checked while Nemoh.cal is still being read ----
!         Both post-processing layouts converge here, and these two numbers used
!         to be looked at for the first time inside postProc -- that is, after
!         the whole BEM solve.  A swapped pair then cost a complete run before
!         anybody could see it: "1 100 1" is a 100 s step over a 1 s window,
!         which holds zero samples.  Checking here makes every stage reject it
!         in the first second instead of at the end of the chain.
           CALL CHECK_IRF_PARAMS(InpNEMOHCAL%OptOUTPUT%IRF%Switch,     &
                                InpNEMOHCAL%OptOUTPUT%IRF%time_step,  &
                                InpNEMOHCAL%OptOUTPUT%IRF%duration)
!         ---- near-field = 2 (combine) needs the far field and the RAO ----
!         Both switches are known only now (RAO comes after the near-field line
!         in the classic layout), and a 2 without them would run the whole chain
!         and then quietly write nothing combined.
           CALL CHECK_NEARFIELD_COMBINE(InpNEMOHCAL%OptOUTPUT)
         END SUBROUTINE

!==============================================================================
!  Low-level line readers used by READ_TNEMOHCAL.
!
!  Everything below works on a whole record so that a missing or extra value is
!  reported against the line it came from, instead of shifting the rest of the
!  file as list-directed input does.
!==============================================================================

         !----------------------------------------------------------------------
         ! One record, with an end-of-file check that names what was expected.
         !----------------------------------------------------------------------
         SUBROUTINE READ_TEXT_LINE(UFILE, LINE, WHAT)

           INTEGER,          INTENT(IN)  :: UFILE
           CHARACTER(LEN=*), INTENT(OUT) :: LINE
           CHARACTER(LEN=*), INTENT(IN)  :: WHAT

           INTEGER :: ios

           READ(UFILE,'(A)',IOSTAT=ios) LINE
           IF (ios /= 0) THEN
             WRITE(*,'(A)') ' ERROR: Nemoh.cal ends while '//TRIM(WHAT)//' was expected.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

         END SUBROUTINE READ_TEXT_LINE

         !----------------------------------------------------------------------
         ! Like READ_TEXT_LINE, but blank records are skipped first.  Section
         ! headers are the one place where an empty separator line is harmless
         ! and easy to introduce by hand, so tolerate it there.
         !----------------------------------------------------------------------
         SUBROUTINE READ_HEADER_LINE(UFILE, LINE, WHAT)

           INTEGER,          INTENT(IN)  :: UFILE
           CHARACTER(LEN=*), INTENT(OUT) :: LINE
           CHARACTER(LEN=*), INTENT(IN)  :: WHAT

           INTEGER :: n

           DO n=1,8
             CALL READ_TEXT_LINE(UFILE, LINE, WHAT)
             IF (LEN_TRIM(LINE) > 0) RETURN
           END DO
           CALL READ_TEXT_LINE(UFILE, LINE, WHAT)

         END SUBROUTINE READ_HEADER_LINE

         !----------------------------------------------------------------------
         ! Upper case copy of a record, used to recognise section headers
         ! regardless of how they were typed.
         !----------------------------------------------------------------------
         CHARACTER(LEN=1024) FUNCTION TO_UPPER(LINE)

           CHARACTER(LEN=*), INTENT(IN) :: LINE

           INTEGER :: k, ic

           TO_UPPER = LINE
           DO k=1,LEN_TRIM(LINE)
             ic = IACHAR(TO_UPPER(k:k))
             IF ((ic >= IACHAR('a')) .AND. (ic <= IACHAR('z'))) THEN
               TO_UPPER(k:k) = ACHAR(ic - 32)
             END IF
           END DO

         END FUNCTION TO_UPPER

         !----------------------------------------------------------------------
         ! One real value on its own record (environment block).
         !----------------------------------------------------------------------
         SUBROUTINE READ_ENV_VALUE(UFILE, VAL, WHAT)

           INTEGER,          INTENT(IN)  :: UFILE
           REAL,             INTENT(OUT) :: VAL
           CHARACTER(LEN=*), INTENT(IN)  :: WHAT

           CHARACTER(LEN=1024) :: line
           INTEGER             :: ios

           CALL READ_TEXT_LINE(UFILE, line, TRIM(WHAT))
           CALL STRIP_COMMENT(line)
           READ(line,*,IOSTAT=ios) VAL
           IF (ios /= 0) THEN
             CALL CAL_FORM_ERROR(line, WHAT, 'one number')
           END IF

         END SUBROUTINE READ_ENV_VALUE

         !----------------------------------------------------------------------
         ! Physical domain of the three environment values.
         !
         ! Nothing downstream re-checks them.  Measured consequences of leaving
         ! them unguarded (300-panel cylinder, only one value changed):
         !
         !   g = 0      -> the whole added-mass/damping database is NaN, the run
         !                 exits 0 and writes a CA.dat that no post-processor
         !                 can use; the result scan reported the NaN count as if
         !                 it were a cosmetic warning.
         !   rho < 0    -> CA.dat comes out with the wrong sign and magnitudes of
         !                 order 1e7, exit 0.
         !   depth < 0  -> the preprocessor's own test is "depth <= 0 => infinite"
         !                 while the solver tests "depth == 0", so the two stages
         !                 disagree about the physics; the negative depth reaches
         !                 X0() and the wavenumber becomes undefined.
         !
         ! The comparisons are written ".NOT.(x > 0.)" rather than "x <= 0." so
         ! that a NaN in the file fails them too.
         !----------------------------------------------------------------------
         SUBROUTINE CHECK_ENV_DOMAIN(RHO, GRAV, DEPTH)

           REAL, INTENT(IN) :: RHO, GRAV, DEPTH
           LOGICAL :: bad

           bad = .FALSE.

           IF (.NOT.(RHO > 0.)) THEN
             WRITE(*,'(A)')     ' ERROR: fluid density must be a positive number.'
             WRITE(*,'(A,ES12.4,A)') '        read ', RHO, ' kg/m3 (Nemoh.cal line 2).'
             bad = .TRUE.
           END IF

           IF (.NOT.(GRAV > 0.)) THEN
             WRITE(*,'(A)')     ' ERROR: gravity must be a positive number.'
             WRITE(*,'(A,ES12.4,A)') '        read ', GRAV, ' m/s2 (Nemoh.cal line 3).'
             WRITE(*,'(A)')     '        g = 0 makes every wavenumber infinite and the'
             WRITE(*,'(A)')     '        whole hydrodynamic database NaN.'
             bad = .TRUE.
           END IF

           IF (.NOT.(DEPTH >= 0.)) THEN
             WRITE(*,'(A)')     ' ERROR: water depth must be >= 0.  Use 0 for infinite depth.'
             WRITE(*,'(A,ES12.4,A)') '        read ', DEPTH, ' m (Nemoh.cal line 4).'
             WRITE(*,'(A)')     '        A negative depth has no physical meaning here and used to'
             WRITE(*,'(A)')     '        be treated as "infinite" by the preprocessor and as "finite"'
             WRITE(*,'(A)')     '        by the solver, i.e. the two stages disagreed.'
             bad = .TRUE.
           END IF

           IF (bad) THEN
             WRITE(*,'(A)')     '        The first three data lines of Nemoh.cal are, in order:'
             WRITE(*,'(A)')     '          rho [kg/m3]   g [m/s2]   depth [m]'
             WRITE(*,'(A)')     '        A wrong line order or a stray inline value shifts all three.'
             CALL FLUSH(OUTPUT_UNIT)
             ERROR STOP 1
           END IF

         END SUBROUTINE CHECK_ENV_DOMAIN

         !----------------------------------------------------------------------
         ! One integer on its own record.
         !----------------------------------------------------------------------
         SUBROUTINE READ_NEXT_INT(UFILE, IVAL, WHAT)

           INTEGER,          INTENT(IN)  :: UFILE
           INTEGER,          INTENT(OUT) :: IVAL
           CHARACTER(LEN=*), INTENT(IN)  :: WHAT

           CHARACTER(LEN=1024) :: line
           INTEGER             :: ios

           CALL READ_TEXT_LINE(UFILE, line, TRIM(WHAT))
           CALL STRIP_COMMENT(line)
           READ(line,*,IOSTAT=ios) IVAL
           IF (ios /= 0) THEN
             CALL CAL_FORM_ERROR(line, WHAT, 'one integer')
           END IF

         END SUBROUTINE READ_NEXT_INT

         !----------------------------------------------------------------------
         ! "Number of lines of additional information" followed by that many
         ! records ("0" in every current model).  The records used to be left in
         ! the file, which silently shifted the whole load-case block whenever the
         ! count was not 0.
         !----------------------------------------------------------------------
         SUBROUTINE SKIP_ADDITIONAL_LINES(UFILE, IBODY)

           INTEGER, INTENT(IN) :: UFILE, IBODY

           CHARACTER(LEN=1024) :: line
           INTEGER             :: nadd, k

           CALL READ_NEXT_INT(UFILE, nadd, 'number of lines of additional information')
           IF (nadd < 0) THEN
             WRITE(*,'(A,I0,A,I0)') ' ERROR: body ', IBODY, &
                  ' declares a negative number of additional lines: ', nadd
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF
           DO k=1,nadd
             CALL READ_TEXT_LINE(UFILE, line, 'an additional information line')
           END DO

         END SUBROUTINE SKIP_ADDITIONAL_LINES

         !----------------------------------------------------------------------
         ! Number of numeric tokens on a record, after dropping the comment.
         ! A leading word ("--- Body 1 ---") makes the count 0, which is what
         ! distinguishes a header from a data line.
         !----------------------------------------------------------------------
         INTEGER FUNCTION COUNT_VALUES(LINE)

           CHARACTER(LEN=*), INTENT(IN) :: LINE

           CHARACTER(LEN=1024) :: s
           REAL                :: v
           INTEGER             :: ipos
           LOGICAL             :: ok

           s = LINE
           CALL STRIP_COMMENT(s)

           COUNT_VALUES = 0
           ipos = 1
           DO
             CALL NEXT_NUMBER(s, ipos, v, ok)
             IF (.NOT. ok) EXIT
             COUNT_VALUES = COUNT_VALUES + 1
             IF (COUNT_VALUES > 64) EXIT
           END DO

         END FUNCTION COUNT_VALUES

         !----------------------------------------------------------------------
         ! True when the record holds exactly two numbers (the optional
         ! "XEFF YEFF" line of the environment block).
         !----------------------------------------------------------------------
         LOGICAL FUNCTION IS_NUMBER_PAIR(LINE, VALUES)

           CHARACTER(LEN=*), INTENT(IN)  :: LINE
           INTEGER,          INTENT(OUT) :: VALUES(2)

           REAL :: v1, v2
           INTEGER :: ios

           CHARACTER(LEN=1024) :: s

           IS_NUMBER_PAIR = .FALSE.
           VALUES = 0
           IF (COUNT_VALUES(LINE) /= 2) RETURN

           s = LINE
           CALL STRIP_COMMENT(s)
           READ(s,*,IOSTAT=ios) v1, v2
           IF (ios /= 0) RETURN
           VALUES = NINT((/ v1, v2 /))
           IS_NUMBER_PAIR = .TRUE.

         END FUNCTION IS_NUMBER_PAIR

         !----------------------------------------------------------------------
         ! True when the record holds exactly two INTEGER-valued numbers (the
         ! optional "<Npoints> <Npanels>" line of a body block).  A COG line
         ! "39.6 0. 2." is three values, so the two are never confused.
         !----------------------------------------------------------------------
         LOGICAL FUNCTION IS_INTEGER_PAIR(LINE, VALUES)

           CHARACTER(LEN=*), INTENT(IN)  :: LINE
           INTEGER,          INTENT(OUT) :: VALUES(2)

           REAL    :: v(2)
           INTEGER :: ios

           CHARACTER(LEN=1024) :: s

           IS_INTEGER_PAIR = .FALSE.
           VALUES = 0
           IF (COUNT_VALUES(LINE) /= 2) RETURN

           s = LINE
           CALL STRIP_COMMENT(s)
           READ(s,*,IOSTAT=ios) v
           IF (ios /= 0) RETURN
           IF ((ABS(v(1)-NINT(v(1))) > 1.0E-3) .OR.                       &
               (ABS(v(2)-NINT(v(2))) > 1.0E-3)) RETURN
           IF ((v(1) < 1.) .OR. (v(2) < 1.)) RETURN

           VALUES = NINT(v)
           IS_INTEGER_PAIR = .TRUE.

         END FUNCTION IS_INTEGER_PAIR

!==============================================================================
!  Simplified body block: a COG line (already consumed by the caller), then one
!  Motion DOF mask and one Force DOF mask.
!
!        1 1 1 1 1 1    ! Motion DOF, 0 no calculation
!        1 1 1 1 1 1    ! Force DOF, 0 no calculation
!
!  No "Number of degrees of freedom" line is needed.  The number of degrees of
!  freedom IS the number of entries on the mask, and position k of a mask is the
!  k-th standard DOF (surge, sway, heave, roll, pitch, yaw): a 0 switches that
!  DOF off, a 1 switches it on.  Both masks must have the same length (1..6) and
!  are expanded into the same RadCase/IntCase lists the classic seven-number
!  lines produce, so nothing downstream depends on which layout was read.
!  Rotations are taken about the COG of the body.
!
!  Earlier versions wrote a redundant count line in front of the masks:
!
!        6              ! Number of degrees of freedom
!
!  Such a line is still recognised, skipped and checked against the masks, so
!  every existing Nemoh.cal works unchanged.  It is a legacy line only: new
!  files should simply leave it out.
!==============================================================================
         SUBROUTINE READ_DOF_MASK_BLOCK(UFILE, IBODY, CAL)

           INTEGER,       INTENT(IN)    :: UFILE, IBODY
           TYPE(TNemCal), INTENT(INOUT) :: CAL

           CHARACTER(LEN=1024) :: line
           INTEGER             :: ndof_motion, ndof_force, ndof_declared
           INTEGER             :: ios

           ndof_declared = 0

           ! A legacy "6 ! Number of degrees of freedom" line is optional.
           CALL READ_TEXT_LINE(UFILE, line, 'the "Motion DOF" mask')
           IF (IS_LEGACY_NDOF_LINE(line)) THEN
             CALL STRIP_COMMENT(line)
             READ(line,*,IOSTAT=ios) ndof_declared
             IF ((ios /= 0) .OR. (ndof_declared < 1) .OR.                    &
                 (ndof_declared > 6)) THEN
               WRITE(*,'(A,I0,A)') ' ERROR: body ', IBODY,                    &
                    ' has an invalid legacy number of degrees of freedom.'
               CALL FLUSH(6)   ! stdout first: the message above must not be lost
               ERROR STOP 1
             END IF
             CALL READ_TEXT_LINE(UFILE, line, 'the "Motion DOF" mask')
           END IF

           CALL EXPAND_DOF_MASK(line, CAL%bodyinput(IBODY)%COG,               &
                                'Motion DOF', IBODY,                          &
                                CAL%bodyinput(IBODY)%RadCase,                 &
                                CAL%bodyinput(IBODY)%NRadiation, ndof_motion)
           CAL%Nradtot = CAL%Nradtot + CAL%bodyinput(IBODY)%NRadiation

           IF ((ndof_declared > 0) .AND. (ndof_declared /= ndof_motion)) THEN
             WRITE(*,'(A,I0,A,I0,A)') ' ERROR: body ', IBODY,                &
                  ' declares ', ndof_declared, ' degrees of freedom, but'
             WRITE(*,'(A,I0,A)') '        the Motion DOF mask has ',         &
                  ndof_motion, ' entries.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           CALL READ_TEXT_LINE(UFILE, line, 'the "Force DOF" mask')
           CALL EXPAND_DOF_MASK(line, CAL%bodyinput(IBODY)%COG,               &
                                'Force DOF', IBODY,                           &
                                CAL%bodyinput(IBODY)%IntCase,                 &
                                CAL%bodyinput(IBODY)%NIntegration, ndof_force)
           CAL%Nintegtot = CAL%Nintegtot + CAL%bodyinput(IBODY)%NIntegration

           IF (ndof_force /= ndof_motion) THEN
             WRITE(*,'(A,I0,A,I0,A,I0,A)') ' ERROR: body ', IBODY,           &
                  ': the Motion DOF mask has ', ndof_motion,                   &
                  ' entries but the Force DOF mask has ', ndof_force, '.'
             WRITE(*,'(A)') '        Both masks must list the same degrees of freedom.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           IF ((ndof_declared > 0) .AND. (ndof_declared /= ndof_force)) THEN
             WRITE(*,'(A,I0,A,I0,A)') ' ERROR: body ', IBODY,                &
                  ' declares ', ndof_declared, ' degrees of freedom, but'
             WRITE(*,'(A,I0,A)') '        the Force DOF mask has ',          &
                  ndof_force, ' entries.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           CALL SKIP_ADDITIONAL_LINES(UFILE, IBODY)

         END SUBROUTINE READ_DOF_MASK_BLOCK

         !----------------------------------------------------------------------
         ! Is this the legacy "Number of degrees of freedom" line rather than a
         ! one-entry mask?  A single numeric token is the only ambiguous case.
         ! The inline comment is decisive; without one, only 2..6 can be a
         ! count (a mask entry can only be 0 or 1), while a bare "1" is taken as
         ! a one-DOF mask, which is the new format.
         !----------------------------------------------------------------------
         LOGICAL FUNCTION IS_LEGACY_NDOF_LINE(LINE)

           CHARACTER(LEN=*), INTENT(IN) :: LINE

           CHARACTER(LEN=1024) :: cmt, s
           INTEGER             :: k, ios
           REAL                :: v

           IS_LEGACY_NDOF_LINE = .FALSE.
           IF (COUNT_VALUES(LINE) /= 1) RETURN

           cmt = ' '
           k = INDEX(LINE, '!')
           IF (k == 0) k = INDEX(LINE, '#')
           IF (k > 0) cmt = TO_UPPER(LINE(k+1:))

           IF ((INDEX(cmt,'DEGREE') > 0) .OR.                                &
               (INDEX(cmt,'NUMBER OF DOF') > 0) .OR.                           &
               (INDEX(cmt,'NDOF') > 0)) THEN
             IS_LEGACY_NDOF_LINE = .TRUE.
             RETURN
           END IF

           IF (LEN_TRIM(cmt) == 0) THEN
             s = LINE
             CALL STRIP_COMMENT(s)
             READ(s,*,IOSTAT=ios) v
             IF ((ios == 0) .AND. (v >= 2.) .AND. (v <= 6.) .AND.             &
                 (ABS(v-NINT(v)) < 1.0E-3)) IS_LEGACY_NDOF_LINE = .TRUE.
           END IF

         END FUNCTION IS_LEGACY_NDOF_LINE

         SUBROUTINE EXPAND_DOF_MASK(LINE, COG, WHAT, IBODY, CASES, NCASE, NDOF)

           CHARACTER(LEN=*),          INTENT(IN)  :: LINE, WHAT
           INTEGER,                   INTENT(IN)  :: IBODY
           REAL,                      INTENT(IN)  :: COG(3)
           TYPE(TBCase), ALLOCATABLE, INTENT(OUT) :: CASES(:)
           INTEGER,                   INTENT(OUT) :: NCASE, NDOF

           CHARACTER(LEN=1024) :: s
           INTEGER             :: mask(6), j, n, ios

           ! The mask itself is the declaration: one entry per degree of
           ! freedom, entry k = the k-th standard DOF.
           NDOF = COUNT_VALUES(LINE)
           IF ((NDOF < 1) .OR. (NDOF > 6)) THEN
             WRITE(*,'(A,I0,A,A,A,I0,A)') ' ERROR: body ', IBODY, ', ',       &
                  TRIM(WHAT), ' mask has ', NDOF, ' entries; expected 1..6.'
             WRITE(*,'(A,A,A)') '        line: [', TRIM(LINE), ']'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           s = LINE
           CALL STRIP_COMMENT(s)
           mask = 0
           NCASE = 0
           READ(s,*,IOSTAT=ios) mask(1:NDOF)
           IF (ios /= 0) THEN
             CALL CAL_FORM_ERROR(LINE, WHAT//' mask', '0/1 values')
           END IF

           ! ---- first pass: how many DOFs stay active ------------------------
           DO j=1,NDOF
             IF ((mask(j) /= 0) .AND. (mask(j) /= 1)) THEN
               WRITE(*,'(A,I0,A,A,A,I0,A)') ' ERROR: body ', IBODY, ', ', TRIM(WHAT), &
                    ' entry ', j, ' is neither 0 nor 1.'
               CALL FLUSH(6)   ! stdout first: the message above must not be lost
               ERROR STOP 1
             END IF
             IF (mask(j) == 1) NCASE = NCASE + 1
           END DO

           IF (NCASE == 0) THEN
             WRITE(*,'(A,I0,A,A,A)') ' ERROR: body ', IBODY, ' switches every ',      &
                  TRIM(WHAT), ' entry off.'
             WRITE(*,'(A)') '        With no degree of freedom there is no problem to solve.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           ALLOCATE(CASES(NCASE))

           ! ---- second pass: build the standard cases ------------------------
           n = 0
           DO j=1,NDOF
             IF (mask(j) == 0) CYCLE
             n = n + 1
             IF (j <= 3) THEN
               ! translation along the j-th axis, reference point unused
               CASES(n)%ICase     = 1
               CASES(n)%Direction = 0.
               CASES(n)%Direction(j) = 1.
               CASES(n)%Axis      = 0.
             ELSE
               ! rotation about the (j-3)-th axis through the COG
               CASES(n)%ICase     = 2
               CASES(n)%Direction = 0.
               CASES(n)%Direction(j-3) = 1.
               CASES(n)%Axis      = COG
             END IF
           END DO

         END SUBROUTINE EXPAND_DOF_MASK

!==============================================================================
!  Simplified post-processing block (see the table inside READ_TNEMOHCAL).
!  The first record was already consumed by the caller and is passed in itself
!  so that the decision "1 value = simplified" is made only once.
!==============================================================================
         SUBROUTINE READ_POSTPROCESS_SIMPLE(UFILE, FIRSTLINE, CAL)

           INTEGER,          INTENT(IN)    :: UFILE
           CHARACTER(LEN=*), INTENT(IN)    :: FIRSTLINE
           TYPE(TNemCal),    INTENT(INOUT) :: CAL

           CHARACTER(LEN=1024) :: line
           INTEGER             :: ios, iv, nv
           REAL                :: v(4)

           ! ---- output frequency type ---------------------------------------
           line = FIRSTLINE
           CALL STRIP_COMMENT(line)
           READ(line,*,IOSTAT=ios) CAL%OptOUTPUT%FreqType
           IF ((ios /= 0) .OR. (CAL%OptOUTPUT%FreqType < 0) .OR. &
               (CAL%OptOUTPUT%FreqType > 3)) THEN
             CALL CAL_FORM_ERROR(line, 'output frequency type', '0, 1, 2 or 3')
           END IF

           ! ---- RAO ----------------------------------------------------------
           CALL READ_NEXT_INT(UFILE, CAL%OptOUTPUT%Switch_RAO, 'RAO switch')
           CALL CHECK_SWITCH(CAL%OptOUTPUT%Switch_RAO, 'RAO switch')

           ! ---- far field: a plain 0/1 flag, default direction grid ----------
           CALL READ_NEXT_INT(UFILE, CAL%OptOUTPUT%Kochin%Switch, 'far-field switch')
           CALL CHECK_SWITCH(CAL%OptOUTPUT%Kochin%Switch, 'far-field switch')
           CAL%OptOUTPUT%Kochin%Ntheta    = 0
           CAL%OptOUTPUT%Kochin%min_theta = THETAMIN_DEFAULT
           CAL%OptOUTPUT%Kochin%max_theta = THETAMAX_DEFAULT
           IF (CAL%OptOUTPUT%Kochin%Switch == 1) THEN
             CAL%OptOUTPUT%Kochin%Ntheta = NTHETA_DEFAULT
           END IF

           ! ---- near field ---------------------------------------------------
           CALL READ_NEXT_INT(UFILE, CAL%OptOUTPUT%Switch_Nearfield, 'near-field switch')
           CALL CHECK_NEARFIELD_SWITCH(CAL%OptOUTPUT%Switch_Nearfield, 'near-field switch')

           ! ---- free surface elevation (Nx Ny Lx Ly) -------------------------
           CALL READ_FIXED_REALS(UFILE, 4, v, 'free surface elevation line')
           CAL%OptOUTPUT%Freesurface%Nx = NINT(v(1))
           CAL%OptOUTPUT%Freesurface%Ny = NINT(v(2))
           CAL%OptOUTPUT%Freesurface%Lx = v(3)
           CAL%OptOUTPUT%Freesurface%Ly = v(4)
           IF (CAL%OptOUTPUT%Freesurface%Nx.GT.0) THEN
             CAL%OptOUTPUT%Freesurface%Switch = 1
           ELSE
             CAL%OptOUTPUT%Freesurface%Switch = 0
           END IF

           ! ---- IRF ----------------------------------------------------------
           CALL READ_FIXED_REALS(UFILE, 3, v, 'IRF line')
           CAL%OptOUTPUT%IRF%Switch    = NINT(v(1))
           CAL%OptOUTPUT%IRF%time_step = v(2)
           CAL%OptOUTPUT%IRF%duration  = v(3)
           CALL CHECK_SWITCH(CAL%OptOUTPUT%IRF%Switch, 'IRF switch')

           ! ---- Show pressure ------------------------------------------------
           CALL READ_NEXT_INT(UFILE, CAL%OptOUTPUT%Switch_POTENTIAL, 'Show pressure')
           CALL CHECK_SWITCH(CAL%OptOUTPUT%Switch_POTENTIAL, 'Show pressure')

         END SUBROUTINE READ_POSTPROCESS_SIMPLE

         !----------------------------------------------------------------------
         !  Optional phase-reference line of the post-processing block, written
         !  on one line directly below the "output frequency type" line:
         !
         !       1        ! output freq type, 1,2,3=[rad/s,Hz,s]
         !       0        ! 0 phase refer origin; 1 phase refer COG   <- this line
         !       ----- QTF----
         !
         !  0 = origin (the historical NEMOH reference), 1 = COG of each body.
         !  AQWA references the phase to the COG, so 1 makes the two comparable.
         !
         !  The line is optional, so every Nemoh.cal written before it existed
         !  still loads: in that case the record after the frequency type is the
         !  "----- QTF" header, which carries no value.  The two cases are told
         !  apart by the value count, never by guessing.  When the header itself
         !  was the record read, QTF_LINE_READ says so and the caller must not
         !  skip it a second time.
         !----------------------------------------------------------------------
         SUBROUTINE READ_PHASE_REF(UFILE, OPTOUT, QTF_LINE_READ)

           INTEGER,          INTENT(IN)    :: UFILE
           TYPE(TOptOutput), INTENT(INOUT) :: OPTOUT
           LOGICAL,          INTENT(OUT)   :: QTF_LINE_READ

           CHARACTER(LEN=1024) :: line
           INTEGER             :: ios, iv, nv

           OPTOUT%PhaseRef = 0
           QTF_LINE_READ   = .FALSE.

           READ(UFILE,'(A)',IOSTAT=ios) line
           IF (ios /= 0) RETURN          ! file ends here: keep the origin

           CALL STRIP_COMMENT(line)
           nv = COUNT_VALUES(line)

           IF (nv /= 1) THEN
             ! Not a switch line.  A record holding no value at all is the
             ! "----- QTF" header and has been consumed; a blank record is not,
             ! it only means the line was not written.
             QTF_LINE_READ = (nv == 0 .AND. LEN_TRIM(line) > 0)
             RETURN
           END IF

           READ(line,*,IOSTAT=ios) iv
           IF (ios /= 0) THEN
             CALL CAL_FORM_ERROR(line, 'phase-reference switch', &
                  '0 (origin) or 1 (COG of each body)')
           END IF
           IF ((iv /= 0) .AND. (iv /= 1)) THEN
             WRITE(*,'(A,I0,A)') ' ERROR: phase-reference switch = ', iv, &
                  ' ; expected 0 (origin) or 1 (COG of each body).'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF
           OPTOUT%PhaseRef = iv

         END SUBROUTINE READ_PHASE_REF

         !----------------------------------------------------------------------
         ! Exactly NVAL numbers on one record.
         !----------------------------------------------------------------------
         SUBROUTINE READ_FIXED_REALS(UFILE, NVAL, VALS, WHAT)

           INTEGER,          INTENT(IN)  :: UFILE, NVAL
           REAL,             INTENT(OUT) :: VALS(NVAL)
           CHARACTER(LEN=*), INTENT(IN)  :: WHAT

           CHARACTER(LEN=1024) :: line
           CHARACTER(LEN=16)   :: expect
           INTEGER             :: ios

           VALS = 0.
           WRITE(expect,'(I0,A)') NVAL, ' numbers'
           CALL READ_TEXT_LINE(UFILE, line, TRIM(WHAT))
           IF (COUNT_VALUES(line) /= NVAL) THEN
             CALL CAL_FORM_ERROR(line, WHAT, TRIM(expect))
           END IF
           CALL STRIP_COMMENT(line)
           READ(line,*,IOSTAT=ios) VALS(1:NVAL)
           IF (ios /= 0) THEN
             CALL CAL_FORM_ERROR(line, WHAT, TRIM(expect))
           END IF

         END SUBROUTINE READ_FIXED_REALS

         SUBROUTINE CHECK_SWITCH(IVAL, WHAT, IMAX)

           INTEGER,          INTENT(IN)           :: IVAL
           CHARACTER(LEN=*), INTENT(IN)           :: WHAT
           ! Upper bound of the accepted range.  Omitted = 1, the 0/1 behaviour
           ! every other switch in this reader relies on, message included.
           INTEGER,          INTENT(IN), OPTIONAL :: IMAX
           INTEGER :: imax_

           imax_ = 1
           IF (PRESENT(IMAX)) imax_ = IMAX

           IF ((IVAL < 0) .OR. (IVAL > imax_)) THEN
             IF (imax_ == 2) THEN
               WRITE(*,'(A,A,A,I0,A)') ' ERROR: ', TRIM(WHAT), ' = ', IVAL, &
                    ' ; expected 0 (off), 1 (on) or 2 (on, then stop).'
             ELSE IF (imax_ == 1) THEN
               WRITE(*,'(A,A,A,I0,A)') ' ERROR: ', TRIM(WHAT), ' = ', IVAL, &
                    ' ; expected 0 (off) or 1 (on).'
             ELSE
               WRITE(*,'(A,A,A,I0,A,I0,A)') ' ERROR: ', TRIM(WHAT), ' = ', IVAL, &
                    ' ; expected 0 (off) .. ', imax_, '.'
             END IF
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

         END SUBROUTINE CHECK_SWITCH

         !----------------------------------------------------------------------
         ! Near-field switch: 0 off / 1 pressure integration / 2 + combine with
         ! the far field.  Its own message because CHECK_SWITCH's two-value
         ! wording ("on, then stop") belongs to the hydrostatic switch.
         !----------------------------------------------------------------------
         SUBROUTINE CHECK_NEARFIELD_SWITCH(IVAL, WHAT)

           INTEGER,          INTENT(IN) :: IVAL
           CHARACTER(LEN=*), INTENT(IN) :: WHAT

           IF ((IVAL < 0) .OR. (IVAL > 2)) THEN
             WRITE(*,'(A,A,A,I0,A)') ' ERROR: ', TRIM(WHAT), ' = ', IVAL, &
                  ' ; expected 0 (off), 1 (on) or 2 (on + combine with the far field).'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

         END SUBROUTINE CHECK_NEARFIELD_SWITCH

         !----------------------------------------------------------------------
         ! near-field = 2 asks for results/Drift_Force_unified.tec, which takes
         ! Fx, Fy, Mz from the far field.  Without the Kochin spectra there is no
         ! far field, and without the RAO there is no total Kochin function, so
         ! both are required.  Rejected here, while Nemoh.cal is being read, so
         ! that the run does not spend the whole BEM solve first.
         !----------------------------------------------------------------------
         SUBROUTINE CHECK_NEARFIELD_COMBINE(OPTOUT)

           TYPE(TOptOutput), INTENT(IN) :: OPTOUT

           IF (OPTOUT%Switch_Nearfield /= 2) RETURN

           IF (OPTOUT%Kochin%Switch /= 1) THEN
             WRITE(*,'(A)') ' ERROR: "Near-field" = 2 means "combine far and near result",'
             WRITE(*,'(A)') '        but the far-field switch is 0, so there is no far field'
             WRITE(*,'(A)') '        to combine with.  Set the far-field line (just above the'
             WRITE(*,'(A)') '        near-field one) to 1, or use 1 for near field only.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           IF (OPTOUT%Switch_RAO /= 1) THEN
             WRITE(*,'(A)') ' ERROR: "Near-field" = 2 needs the RAO: the total Kochin function'
             WRITE(*,'(A)') '        is H = i H_D + w sum_j X_j H_Rj, so the far-field part of'
             WRITE(*,'(A)') '        the combined result is undefined without it.'
             WRITE(*,'(A)') '        Set "Response Amplitude Operator (RAO)" to 1.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

         END SUBROUTINE CHECK_NEARFIELD_COMBINE

         !----------------------------------------------------------------------
         ! Domain check of the IRF line:  IRF  <switch>  <time step>  <duration>
         !
         ! The order has been "switch, dt, tf" since Nemoh 1.0 (IRF.f90: READ
         ! (10,*) IRF%Switch, dt, tf), but the two real numbers are very easy to
         ! write the other way round, and the failure mode is silent in a way
         ! that looks like a crash somewhere else: tf/dt < 1 gives Ntime = 0,
         ! i.e. a Tecplot zone with no samples, and a negative dt makes the
         ! duration negative.  Both are rejected here, before any computation.
         !----------------------------------------------------------------------
         SUBROUTINE CHECK_IRF_PARAMS(ISW, DT, TF)

           INTEGER, INTENT(IN) :: ISW
           REAL,    INTENT(IN) :: DT
           REAL,    INTENT(IN) :: TF

           IF (ISW /= 1) RETURN

           ! .NOT.(X > 0.) also catches NaN, which compares false against
           ! everything.  The ratio is kept in REAL and never converted to an
           ! integer: tf/dt overflows a default INTEGER for a tiny dt, and the
           ! message would then report a negative sample count.
           IF (.NOT.(DT > 0.) .OR. .NOT.(TF > 0.) .OR. (TF < 2.*DT)) THEN
             WRITE(*,'(A)') ' ERROR: the IRF parameters in Nemoh.cal cannot be used:'
             WRITE(*,'(A,ES12.4,A)') '          time step  dt = ', DT, ' s'
             WRITE(*,'(A,ES12.4,A)') '          duration   tf = ', TF, ' s'
             IF (DT > 0. .AND. TF > 0.) THEN
               WRITE(*,'(A,ES12.4,A)') '        tf/dt = ', TF/DT, &
                    ' time steps; at least two are needed for a response function.'
             END IF
             WRITE(*,'(A)') '        The line is   IRF  <switch>  <time step>  <duration>'
             WRITE(*,'(A)') '        e.g.          IRF  1  0.1  100'
             IF (DT > TF .AND. TF > 0.) THEN
               WRITE(*,'(A)') '        These two numbers look SWAPPED: the second is the time'
               WRITE(*,'(A)') '        step and the third is the window length.'
             END IF
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

         END SUBROUTINE CHECK_IRF_PARAMS

!==============================================================================
!  One "degree of freedom" / "generalised force" line of Nemoh.cal.
!
!      ICase   Dx Dy Dz   Ax Ay Az      ! comment
!        1     1  0  0    0  0  0       ! Surge   - translation along (Dx,Dy,Dz)
!        2     0  0  1    x  y  z       ! Yaw     - rotation about (Dx,Dy,Dz)
!                                              through the point (Ax,Ay,Az)
!
!  ALL SEVEN numbers are required, even the point of a translation where it is
!  never used.  The original code read them with list-directed input, which does
!  not stop at the end of the record: a line holding only four values silently
!  takes the missing three from the NEXT line and shifts the whole block by
!  three numbers.  That produces a plausible-looking but wrong model instead of
!  an error, so the line is now read as text first and validated.
!==============================================================================

         SUBROUTINE READ_DOF_LINE(UFILE, IBODY, IDOF, WHAT, DOFCASE)

           INTEGER,          INTENT(IN)  :: UFILE, IBODY, IDOF
           CHARACTER(LEN=*), INTENT(IN)  :: WHAT
           TYPE(TBCase),     INTENT(OUT) :: DOFCASE

           CHARACTER(LEN=512) :: line
           REAL               :: v(7)
           INTEGER            :: ios, k

           READ(UFILE,'(A)',IOSTAT=ios) line
           IF (ios /= 0) THEN
             WRITE(*,'(A)') ' Error: Nemoh.cal ends in the middle of a body description.'
             WRITE(*,'(A,I0,A,A,A,I0)') '        body ', IBODY, ', ', TRIM(WHAT), ' ', IDOF
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           ! Text after ! or # is a comment and must not be taken as data.
           k = INDEX(line, '!')
           IF (k >= 1) line = line(:k-1)
           k = INDEX(line, '#')
           IF (k >= 1) line = line(:k-1)

           READ(line, *, IOSTAT=ios) v
           IF (ios /= 0) THEN
             WRITE(*,'(A)') ' Error: a DOF line of Nemoh.cal does not hold 7 numbers.'
             WRITE(*,'(A,I0,A,A,A,I0,A,A)') '        body ', IBODY, ', ', TRIM(WHAT), &
                  ' ', IDOF, ', line: "', TRIM(ADJUSTL(line))//'"'
             WRITE(*,'(A)') '        expected:  ICase  Dx Dy Dz  Ax Ay Az'
             WRITE(*,'(A)') '          ICase = 1  translation along (Dx,Dy,Dz); (Ax,Ay,Az) unused'
             WRITE(*,'(A)') '          ICase = 2  rotation about (Dx,Dy,Dz) through (Ax,Ay,Az)'
             WRITE(*,'(A)') '        Write 0 0 0 for an unused point: the three numbers cannot be'
             WRITE(*,'(A)') '        omitted, so this is an error and not a warning.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           DOFCASE%ICase     = NINT(v(1))
           DOFCASE%Direction = v(2:4)
           DOFCASE%Axis      = v(5:7)

           IF ((DOFCASE%ICase /= 1) .AND. (DOFCASE%ICase /= 2)) THEN
             WRITE(*,'(A,I0,A)') ' Error: ICase = ', DOFCASE%ICase, &
                                 ' in a DOF line of Nemoh.cal.'
             WRITE(*,'(A,I0,A,A,A,I0)') '        body ', IBODY, ', ', TRIM(WHAT), ' ', IDOF
             WRITE(*,'(A)') '        Only 1 (translation) and 2 (rotation) are implemented.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           IF (SUM(ABS(DOFCASE%Direction)) <= 0.0) THEN
             WRITE(*,'(A,I0,A,A,A,I0)') ' Error: zero direction vector, body ', IBODY, &
                                        ', ', TRIM(WHAT), ' ', IDOF
             WRITE(*,'(A)') '        A zero direction gives an all-zero column of the influence'
             WRITE(*,'(A)') '        matrix (singular system) and a zero generalised force.'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

         END SUBROUTINE READ_DOF_LINE

!==============================================================================
!  Far-field switch (Kochin spectra), one line right after "Show pressure":
!
!         1              ! Far-field   (0 = do not compute, 1 = compute)
!
!  When it says 1 the direction grid is NTHETA_DEFAULT over 0..360 deg; when it
!  says 0 no Kochin spectrum is computed and no far-field drift force can be
!  post-processed.  Nemoh.cal written by older tools may still hold the original
!  three-value line
!
!         73  0.  360.   ! Kochin function (number of directions, min, max)
!
!  which is read as "compute with Ntheta directions from min to max" so that old
!  working directories keep behaving exactly as before.
!==============================================================================

         SUBROUTINE READ_FARFIELD_SWITCH(UFILE, OPTOUT)

           INTEGER,          INTENT(IN)    :: UFILE
           TYPE(TOptOutput), INTENT(INOUT) :: OPTOUT

           CHARACTER(LEN=1024) :: line
           INTEGER             :: ios
           REAL                :: r1, r2, r3, r4

           OPTOUT%Kochin%Switch    = 0
           OPTOUT%Kochin%Ntheta    = 0
           OPTOUT%Kochin%min_theta = THETAMIN_DEFAULT
           OPTOUT%Kochin%max_theta = THETAMAX_DEFAULT

           READ(UFILE,'(A)',IOSTAT=ios) line
           IF (ios /= 0) THEN
             CALL CAL_ERROR('Nemoh.cal ends before the far-field line.')
           END IF

           ! Legacy three-value form: Ntheta min max (a 4-value line is the free
           ! surface of a file that has no far-field line at all -> reject).
           READ(line,*,IOSTAT=ios) r1, r2, r3
           IF (ios == 0) THEN
             READ(line,*,IOSTAT=ios) r1, r2, r3, r4
             IF (ios == 0) THEN
               CALL CAL_FORM_ERROR(line, 'far-field line',                     &
                    '1 (or 0) for the switch, or the legacy "Ntheta min max"')
             END IF
             READ(line,*) r1, r2, r3
             IF (NINT(r1) < 0) THEN
               CALL CAL_FORM_ERROR(line, 'far-field line',                     &
                    'a non-negative number of directions')
             END IF
             OPTOUT%Kochin%Ntheta    = NINT(r1)
             OPTOUT%Kochin%min_theta = r2
             OPTOUT%Kochin%max_theta = r3
             OPTOUT%Kochin%Switch    = MERGE(1, 0, OPTOUT%Kochin%Ntheta > 0)
             RETURN
           END IF

           ! New form: a single 0/1 flag.
           READ(line,*,IOSTAT=ios) r1
           IF (ios /= 0) THEN
             CALL CAL_FORM_ERROR(line, 'far-field line',                       &
                  '1 (or 0) for the switch, or the legacy "Ntheta min max"')
           END IF
           IF (NINT(r1) /= 0 .AND. NINT(r1) /= 1) THEN
             WRITE(*,'(A,I0,A)') ' ERROR: far-field switch = ', NINT(r1),      &
                  ' ; expected 0 (off) or 1 (on).'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF
           OPTOUT%Kochin%Switch = NINT(r1)
           IF (OPTOUT%Kochin%Switch == 1) THEN
             OPTOUT%Kochin%Ntheta = NTHETA_DEFAULT
           END IF

         END SUBROUTINE READ_FARFIELD_SWITCH

!==============================================================================
!  Optional "near-field" switch, written on one line directly below the far-field
!  (former Kochin function) line:
!
!         1              ! Far-field
!         1              ! Near-field drift force (pressure integration): 0/1/2
!         0  50 400. 400.! Free surface elevation ...
!
!  0 = do not compute, 1 = pressure integration only, 2 = pressure integration
!  PLUS a combined output file in which Fx, Fy, Mz come from the far field and
!  Fz, Mx, My from the near field (results/Drift_Force_unified.tec).
!
!  The line is optional: old files go straight from the far-field line to the free
!  surface line.  The two cases are told apart by the number of values found on
!  the line -- a switch line holds exactly one value, a free-surface line holds
!  four (Nx Ny Lx Ly).  Nothing is guessed: a line with two or three values is
!  reported as an error.
!==============================================================================

         SUBROUTINE READ_NEARFIELD_SWITCH(UFILE, OPTOUT)

           INTEGER,          INTENT(IN)    :: UFILE
           TYPE(TOptOutput), INTENT(INOUT) :: OPTOUT

           CHARACTER(LEN=1024) :: line
           INTEGER             :: ios, ios2
           REAL                :: v1, v2

           OPTOUT%Switch_Nearfield = 0

           READ(UFILE,'(A)',IOSTAT=ios) line
           IF (ios /= 0) THEN
             CALL CAL_ERROR('Nemoh.cal ends before the free surface elevation line.')
           END IF

           ! Two values parse -> this is the free-surface line (no switch line).
           READ(line,*,IOSTAT=ios2) v1, v2

           IF (ios2 /= 0) THEN
             ! Exactly one value -> the optional near-field switch.
             READ(line,*,IOSTAT=ios2) v1
             IF (ios2 /= 0) THEN
               CALL CAL_FORM_ERROR(line, 'near-field switch / free surface line', &
                    '0, 1 or 2 for the switch, or Nx Ny Lx Ly for the free surface')
             END IF
             CALL CHECK_NEARFIELD_SWITCH(NINT(v1), 'near-field switch')
             OPTOUT%Switch_Nearfield = NINT(v1)

             READ(UFILE,*) OPTOUT%Freesurface%Nx, OPTOUT%Freesurface%Ny, &
                           OPTOUT%Freesurface%Lx, OPTOUT%Freesurface%Ly

           ELSE
             ! No switch line in this file: the line just read is the free surface.
             READ(line,*)   OPTOUT%Freesurface%Nx, OPTOUT%Freesurface%Ny, &
                            OPTOUT%Freesurface%Lx, OPTOUT%Freesurface%Ly
           END IF

         END SUBROUTINE READ_NEARFIELD_SWITCH

!==============================================================================
!  Load-case block of Nemoh.cal: frequencies/periods and wave directions.
!
!  Two spellings are accepted, and they may be mixed freely (one for the
!  frequencies, the other for the directions):
!
!   (a) range, the historical form - N values evenly spaced between min and max
!
!         1 50 0.125 2.0       ! type, N, min, max
!         5  0 180             ! N, min, max  (degrees)
!
!   (b) explicit list - N values written out one by one, on the line(s) that
!       follow the count.  Any spacing, any number of values per line, values
!       may be continued over as many lines as needed.
!
!         1 50                 ! type, N  : 1=rad/s, 2=Hz, 3=s (period)
!         0.125 0.150 0.175 0.200 0.250
!         ...
!         5                    ! N
!         0 22.5 45 90 180     ! directions in degrees
!
!  The two forms are told apart by the number of values on the count line: two
!  extra values mean the range form, none means the list form.  Anything else is
!  reported as an error instead of being guessed.
!
!  Ordering is checked on omega, not on the typed number: a rad/s or Hz list must
!  increase, a period list must DECREASE (omega = 2*pi/T), because the chain walks
!  the omega table upwards.
!==============================================================================

         SUBROUTINE READ_LOAD_CASES(UFILE, WAVE)

           INTEGER,          INTENT(IN)    :: UFILE
           TYPE(Twaveinput), INTENT(INOUT) :: WAVE

           CHARACTER(LEN=1024) :: line
           INTEGER             :: itype, nval, n_extra, ios, ipos
           REAL                :: v1, v2
           LOGICAL             :: ok

           ! ---------------- frequencies / periods --------------------------
           READ(UFILE,'(A)',IOSTAT=ios) line
           IF (ios /= 0) CALL CAL_ERROR('Nemoh.cal ends before the wave frequency line.')
           CALL STRIP_COMMENT(line)

           ipos = 1
           CALL NEXT_INT(line, ipos, itype, ok)
           IF (.NOT. ok) CALL CAL_FORM_ERROR(line, 'wave frequency line',           &
                'type N fmin fmax   or   type N  <values on the next line(s)>')
           CALL NEXT_INT(line, ipos, nval, ok)
           IF (.NOT. ok) CALL CAL_FORM_ERROR(line, 'wave frequency line',           &
                'the number of frequencies/periods is missing after the type')

           IF (itype < IdRadFreq .OR. itype > IdPeriod) THEN
             WRITE(*,'(A,I0,A)') ' ERROR: Nemoh.cal wave frequency type = ', itype,  &
                  ' ; expected 1 (rad/s), 2 (Hz) or 3 (s).'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF
           CALL CHECK_COUNT(nval, 'wave frequencies/periods')

           WAVE%FreqType = itype
           WAVE%NFreq    = nval

           n_extra = COLLECT_REST(line, ipos, v1, v2)
           IF (n_extra == 2) THEN
             WAVE%Freq1 = v1
             WAVE%Freq2 = v2
           ELSE IF (n_extra == 0) THEN
             ALLOCATE(WAVE%FreqList(nval))
             CALL READ_NUMBER_LIST(UFILE, nval, WAVE%FreqList, 'wave frequencies/periods')
           ELSE
             CALL CAL_FORM_ERROR(line, 'wave frequency line',                      &
                  'type N fmin fmax,  or  type N and then exactly N values')
           END IF

           ! ---------------- wave directions --------------------------------
           READ(UFILE,'(A)',IOSTAT=ios) line
           IF (ios /= 0) CALL CAL_ERROR('Nemoh.cal ends before the wave direction line.')
           CALL STRIP_COMMENT(line)

           ipos = 1
           CALL NEXT_INT(line, ipos, nval, ok)
           IF (.NOT. ok) CALL CAL_FORM_ERROR(line, 'wave direction line',           &
                'N bmin bmax   or   N  <values on the next line(s)>')
           CALL CHECK_COUNT(nval, 'wave directions',                              &
                'a value missing from the frequency list above is read from the next '// &
                'line, which shifts every line that follows')

           WAVE%NBeta = nval

           n_extra = COLLECT_REST(line, ipos, v1, v2)
           IF (n_extra == 2) THEN
             WAVE%Beta1 = v1
             WAVE%Beta2 = v2
           ELSE IF (n_extra == 0) THEN
             ALLOCATE(WAVE%BetaList(nval))
             CALL READ_NUMBER_LIST(UFILE, nval, WAVE%BetaList, 'wave directions')
           ELSE
             CALL CAL_FORM_ERROR(line, 'wave direction line',                     &
                  'N bmin bmax,  or  N and then exactly N values in degrees')
           END IF

         END SUBROUTINE READ_LOAD_CASES

         !----------------------------------------------------------------------
         ! Numeric tokens left on the line, starting at IPOS; the first two are
         ! copied to V1/V2.  Only 0 or 2 are meaningful for a count line, the
         ! caller rejects anything else.
         !----------------------------------------------------------------------
         INTEGER FUNCTION COLLECT_REST(LINE, IPOS, V1, V2)

           CHARACTER(LEN=*), INTENT(IN)    :: LINE
           INTEGER,          INTENT(INOUT) :: IPOS
           REAL,             INTENT(OUT)   :: V1, V2

           REAL    :: v
           INTEGER :: n
           LOGICAL :: ok

           V1 = 0.0
           V2 = 0.0
           n  = 0
           DO
             CALL NEXT_NUMBER(LINE, IPOS, v, ok)
             IF (.NOT. ok) EXIT
             n = n + 1
             IF (n == 1) V1 = v
             IF (n == 2) V2 = v
             IF (n > 2) EXIT
           END DO
           COLLECT_REST = n

         END FUNCTION COLLECT_REST

         SUBROUTINE CHECK_COUNT(NVAL, WHAT, HINT)

           INTEGER,          INTENT(IN)           :: NVAL
           CHARACTER(LEN=*), INTENT(IN)           :: WHAT
           CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: HINT

           IF (NVAL < 1 .OR. NVAL > 100000) THEN
             WRITE(*,'(A,A,A,I0,A)') ' ERROR: Nemoh.cal number of ', TRIM(WHAT),    &
                  ' = ', NVAL, ' ; expected 1..100000.'
             IF (PRESENT(HINT)) WRITE(*,'(A,A)') ' hint: ', TRIM(HINT)
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

         END SUBROUTINE CHECK_COUNT

         !----------------------------------------------------------------------
         ! Read N numbers, possibly spread over several lines.  Blank lines and
         ! comment-only lines are skipped; a comment after the values stops the
         ! line.
         !----------------------------------------------------------------------
         SUBROUTINE READ_NUMBER_LIST(UFILE, N, VALUES, WHAT)

           INTEGER,          INTENT(IN)  :: UFILE, N
           REAL,             INTENT(OUT) :: VALUES(N)
           CHARACTER(LEN=*), INTENT(IN)  :: WHAT

           CHARACTER(LEN=1024) :: line
           INTEGER :: got, ios, ipos
           REAL    :: v
           LOGICAL :: ok

           got = 0
           DO WHILE (got < N)
             READ(UFILE,'(A)',IOSTAT=ios) line
             IF (ios /= 0) THEN
               WRITE(*,'(A,A,A,I0,A,I0,A)') ' ERROR: Nemoh.cal ends while reading the ', &
                    TRIM(WHAT), ' list: ', N, ' values expected, ', got, ' found.'
               CALL FLUSH(6)   ! stdout first: the message above must not be lost
               ERROR STOP 1
             END IF
             CALL STRIP_COMMENT(line)
             ipos = 1
             DO
               CALL NEXT_NUMBER(line, ipos, v, ok)
               IF (.NOT. ok) EXIT
               got = got + 1
               IF (got > N) THEN
                 WRITE(*,'(A,I0,A,A,A)') ' ERROR: more than ', N, ' values given for the ', &
                      TRIM(WHAT), ' list - check the count on the line above.'
                 CALL FLUSH(6)   ! stdout first: the message above must not be lost
                 ERROR STOP 1
               END IF
               VALUES(got) = v
             END DO
           END DO

         END SUBROUTINE READ_NUMBER_LIST

!==============================================================================
!  --- QTF --- Contrib: which second-order terms are computed.
!
!  1  DUOK                        quadratic (first-order x first-order) only
!  2  DUOK + PINKSTER              + AQWA manual 5.6 analytic replacement of
!                                  the second-order potential (difference
!                                  frequency only)
!  3  DUOK + HASBO                 + second-order potential on the body
!  4  DUOK + HASBO + HASFS+ASYMP   Full QTF (needs the free-surface mesh)
!
!  The numbering was renumbered when the Pinkster term was added: the old
!  file layout was 1=DUOK, 2=DUOK+HASBO, 3=Full.  A file written for the old
!  numbering therefore has to be edited (2 -> 3, 3 -> 4); the solver warns
!  when Contrib=3 is accompanied by a free-surface mesh name, which is the
!  fingerprint of the old "Full" case.
!==============================================================================
         SUBROUTINE SET_QTF_CONTRIB(QTF)

           TYPE(Tqtfinput), INTENT(INOUT) :: QTF

           IF (QTF%Ncontrib < 1 .OR. QTF%Ncontrib > 4) THEN
             WRITE(*,'(A,I0)') ' ERROR: Contrib must be 1..4, got ',        &
                  QTF%Ncontrib
             WRITE(*,'(A)')    '        1 = DUOK, 2 = DUOK+Pinkster, '//     &
                  '3 = DUOK+HASBO, 4 = Full QTF (DUOK+HASBO+HASFS+ASYMP)'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           QTF%LDUOK     = .TRUE.                    ! always the base term
           QTF%LPinkster = (QTF%Ncontrib == 2)
           QTF%LHASBO    = (QTF%Ncontrib >= 3)
           QTF%LHASFS    = (QTF%Ncontrib == 4)

         END SUBROUTINE SET_QTF_CONTRIB

         CHARACTER(LEN=64) FUNCTION QTF_CONTRIB_LABEL(Ncontrib)

           INTEGER, INTENT(IN) :: Ncontrib

           SELECT CASE (Ncontrib)
           CASE (1)
             QTF_CONTRIB_LABEL = 'DUOK'
           CASE (2)
             QTF_CONTRIB_LABEL = 'DUOK + PINKSTER (AQWA 5.6 term)'
           CASE (3)
             QTF_CONTRIB_LABEL = 'DUOK + HASBO'
           CASE (4)
             QTF_CONTRIB_LABEL = 'FULL (DUOK + HASBO + HASFS + ASYMP)'
           CASE DEFAULT
             QTF_CONTRIB_LABEL = 'UNDEFINED'
           END SELECT

         END FUNCTION QTF_CONTRIB_LABEL

         SUBROUTINE CHECK_QTF_CONTRIB_MESH(QTF)
           ! The free-surface mesh is read for Contrib=4 only.  Two mistakes are
           ! easy to make after the renumbering, and both are worth a message
           ! rather than a crash 20 minutes into the run.
           TYPE(Tqtfinput), INTENT(IN) :: QTF
           CHARACTER(LEN=100)          :: FSname
           LOGICAL                     :: HasFSname

           FSname    = ADJUSTL(QTF%FSmeshfile)
           HasFSname = .NOT.(TRIM(FSname)=='NA' .OR. TRIM(FSname)=='na' .OR.  &
                             TRIM(FSname)=='N/A' .OR. LEN_TRIM(FSname)==0)

           IF (QTF%LHASFS .AND. .NOT.HasFSname) THEN
             WRITE(*,'(A)') ' ERROR: Contrib = 4 needs a free-surface mesh,'
             WRITE(*,'(A)') '        but the mesh line is "NA".'
             CALL FLUSH(6)   ! stdout first: the message above must not be lost
             ERROR STOP 1
           END IF

           IF (QTF%Ncontrib == 3 .AND. HasFSname) THEN
             WRITE(*,'(A)')       ' WARNING: Contrib = 3 (DUOK + HASBO) does '//&
                  'not use the free-surface terms,'
             WRITE(*,'(A)')       '          yet a free-surface mesh name is '//&
                  'given ("'//TRIM(FSname)//'").'
             WRITE(*,'(A)')       '          If this file was written for the '//&
                  'OLD numbering (3 = Full QTF),'
             WRITE(*,'(A)')       '          change Contrib to 4: 1 = DUOK, '// &
                  '2 = DUOK+Pinkster, 3 = DUOK+HASBO, 4 = Full.'
           END IF

         END SUBROUTINE CHECK_QTF_CONTRIB_MESH

!==============================================================================
!  --- QTF --- frequency line (OPTIONAL, and no longer an input).
!
!  QTF is computed on the load-case omega table itself: whatever frequencies
!  or periods are written in the load-case block (rad/s, Hz or s) IS the QTF
!  table, after the usual conversion to rad/s.  A separate QTF frequency
!  line is therefore NOT required any more.
!
!  For backwards compatibility a line may still be present.  It is consumed
!  but never used, except for an explicit value list which stays an
!  intentional override (e.g. matching an external QTF grid):
!
!    (absent)     0  ! 0 Unidirection ...   <- bidirection line, inherit
!    0 0 0            ! empty placeholder, inherit
!    50 0.125 2.0     ! legacy range, IGNORED, inherit
!    73               ! explicit list of 73 rad/s values, override
!    0.125664 0.139627 ...
!
!  Classification is by the first record after the QTF flag: a single 0/1 is
!  the bidirection line (no frequency line at all); anything else with a
!  positive count is a legacy frequency line.
!==============================================================================

         SUBROUTINE READ_QTF_FREQUENCIES(UFILE, QTF, NFREQ)

           INTEGER,          INTENT(IN)    :: UFILE, NFREQ
           TYPE(Tqtfinput),  INTENT(INOUT) :: QTF

           CHARACTER(LEN=1024) :: line
           INTEGER             :: nval, n_extra, ipos, ios, j
           REAL                :: v1, v2
           LOGICAL             :: ok

           READ(UFILE,'(A)',IOSTAT=ios) line
           IF (ios /= 0) CALL CAL_ERROR('Nemoh.cal ends right after the QTF flag.')
           CALL STRIP_COMMENT(line)

           ipos = 1
           CALL NEXT_INT(line, ipos, nval, ok)
           IF (.NOT. ok) CALL CAL_FORM_ERROR(line, 'QTF bidirection line',    &
                '0 or 1 (QTF frequencies now follow the load-case table)')
           n_extra = COLLECT_REST(line, ipos, v1, v2)

           QTF%InheritLoadCase = .TRUE.

           ! ---- no frequency line at all: this record IS bidirection -------
           IF ((nval == 0 .OR. nval == 1) .AND. n_extra == 0) THEN
             QTF%bidirection = nval
             IF (NFREQ < 2) CALL CAL_ERROR(                                   &
                  'QTF follows the load-case table, but it has < 2 frequencies.')
             QTF%omega(1) = REAL(NFREQ)
             QTF%omega(2) = 0.0
             QTF%omega(3) = 0.0
             RETURN
           END IF

           ! ---- a legacy frequency line is present: consume it -------------
           IF (nval == 0) THEN
             ! A GUI writes "0 0 0" when its QTF frequency fields are empty.
             IF (n_extra /= 2) THEN
               CALL CAL_FORM_ERROR(line, 'QTF frequency line',                 &
                    '0 0 0 (empty), or omit the line entirely')
             END IF
             IF (v1 /= 0.0 .OR. v2 /= 0.0) THEN
               CALL CAL_ERROR('QTF frequency line "0 min max" is invalid.')
             END IF
           ELSE IF (nval < 2) THEN
             CALL CAL_FORM_ERROR(line, 'QTF frequency line',                   &
                  'a positive NwQ, or omit the line entirely')
           ELSE IF (n_extra == 2) THEN
             ! Legacy "NwQ wmin wmax": ignored on purpose.  QTF always
             ! follows the load-case frequencies / periods.
             WRITE(*,'(A)') ' [grid] NOTE: the QTF frequency line is ignored; '// &
                  'QTF uses the load-case frequency/period table.'
           ELSE IF (n_extra == 0) THEN
             ! Explicit list: keep it as an intentional override.
             QTF%InheritLoadCase = .FALSE.
             ALLOCATE(QTF%QTFfreqList(nval))
             CALL READ_NUMBER_LIST(UFILE, nval, QTF%QTFfreqList,             &
                                   'QTF radial frequencies (rad/s)')
             DO j = 1, nval
               IF (QTF%QTFfreqList(j) <= 0.0) THEN
                 WRITE(*,'(A,I0,A)') ' ERROR: QTF frequency #', j, ' is not positive (rad/s).'
                 CALL FLUSH(6)   ! stdout first: the message above must not be lost
                 ERROR STOP 1
               END IF
               ! Fortran does not short-circuit .AND.: keep j-1 in a
               ! separate guard or -fcheck=all sees index 0 at j = 1.
               IF (j > 1) THEN
                 IF (QTF%QTFfreqList(j) <= QTF%QTFfreqList(j-1)) THEN
                   WRITE(*,'(A,I0,A,ES12.4,A,ES12.4,A)')                     &
                     ' ERROR: the QTF frequency list (rad/s) must be strictly '// &
                     'increasing - entry ', j, ' goes (',                      &
                     QTF%QTFfreqList(j-1), ' -> ', QTF%QTFfreqList(j), ' rad/s).'
                   CALL FLUSH(6)   ! stdout first: the message above must not be lost
                   ERROR STOP 1
                 END IF
               END IF
             END DO
             QTF%omega(1) = REAL(nval)
             QTF%omega(2) = QTF%QTFfreqList(1)
             QTF%omega(3) = QTF%QTFfreqList(nval)
           ELSE
             CALL CAL_FORM_ERROR(line, 'QTF frequency line',                   &
                  'omit it, write 0 0 0, NwQ wmin wmax, or NwQ + a value list')
           END IF

           IF (QTF%InheritLoadCase) THEN
             IF (NFREQ < 2) CALL CAL_ERROR(                                   &
                  'QTF follows the load-case table, but it has < 2 frequencies.')
             QTF%omega(1) = REAL(NFREQ)
             QTF%omega(2) = 0.0
             QTF%omega(3) = 0.0
           END IF

           ! ---- the bidirection line follows the (optional) frequency line -
           READ(UFILE,'(A)',IOSTAT=ios) line
           IF (ios /= 0) CALL CAL_ERROR('Nemoh.cal ends before the QTF bidirection line.')
           CALL STRIP_COMMENT(line)
           ipos = 1
           CALL NEXT_INT(line, ipos, QTF%bidirection, ok)
           IF (.NOT. ok) CALL CAL_FORM_ERROR(line, 'QTF bidirection line',    &
                '0 Unidirection / 1 Bidirection')
           IF (QTF%bidirection /= 0 .AND. QTF%bidirection /= 1) THEN
             CALL CAL_ERROR('QTF bidirection switch must be 0 or 1.')
           END IF

         END SUBROUTINE READ_QTF_FREQUENCIES

         !----------------------------------------------------------------------
         ! Expand any input style into the actual omega table used by the QTF
         ! chain.  WLOAD is the first-order omega table read from the potential
         ! files (rad/s): required in inherit mode, optional otherwise (then
         ! used only for a grid-correspondence diagnostic).
         !----------------------------------------------------------------------
         SUBROUTINE QTF_FREQUENCY_TABLE(QTF, NwQ, WQ, WLOAD)

           TYPE(Tqtfinput), INTENT(IN)           :: QTF
           INTEGER,         INTENT(IN)           :: NwQ
           REAL,            INTENT(OUT)          :: WQ(NwQ)
           REAL,            INTENT(IN), OPTIONAL :: WLOAD(:)

           INTEGER :: j
           REAL    :: dw, tol

           IF (QTF%InheritLoadCase) THEN
             IF (PRESENT(WLOAD)) THEN
               IF (SIZE(WLOAD) /= NwQ) THEN
                 WRITE(*,'(A,I0,A,I0,A)') ' ERROR: load-case table has ',      &
                      SIZE(WLOAD), ' frequencies but QTF NwQ = ', NwQ, '.'
                 CALL FLUSH(6)   ! stdout first: the message above must not be lost
                 ERROR STOP 1
               END IF
               WQ(:) = WLOAD(:)
             ELSE
               CALL CAL_ERROR('QTF follows the load-case table, '//            &
                    'but no first-order omega table was supplied.')
             END IF
             RETURN
           END IF

           IF (ALLOCATED(QTF%QTFfreqList)) THEN
             IF (SIZE(QTF%QTFfreqList) /= NwQ) THEN
               WRITE(*,'(A,I0,A,I0,A)') ' ERROR: ', SIZE(QTF%QTFfreqList),     &
                    ' QTF frequencies were listed but NwQ = ', NwQ, '.'
               CALL FLUSH(6)   ! stdout first: the message above must not be lost
               ERROR STOP 1
             END IF
             WQ(:) = QTF%QTFfreqList(:)
           ELSE
             dw = (QTF%omega(3)-QTF%omega(2))/(NwQ-1)
             DO j = 1, NwQ
               WQ(j) = QTF%omega(2)+dw*(j-1)
             END DO
           END IF

           ! ---- correspondence diagnostic ----------------------------------
           ! Report clearly when an explicit QTF line keeps the two grids
           ! apart, and point at the "0" form that makes them identical.
           IF (PRESENT(WLOAD)) THEN
             tol = 1.0E-5*MAX(1.0,ABS(WQ(NwQ)))
             IF (SIZE(WLOAD) /= NwQ) THEN
               WRITE(*,'(A,I0,A,I0,A)')                                       &
                    ' [grid] WARNING: QTF grid has ', NwQ,                     &
                    ' points, load-case grid has ', SIZE(WLOAD), '.'
               WRITE(*,'(A)') ' [grid]          Write "0" on the QTF '//        &
                    'frequency line to use the load-case frequencies.'
             ELSE IF (MAXVAL(ABS(WQ(:)-WLOAD(:))) > tol) THEN
               WRITE(*,'(A)') ' [grid] WARNING: QTF omega table differs '//     &
                    'from the load-case omega table.'
               WRITE(*,'(A)') ' [grid]          Write "0" on the QTF '//        &
                    'frequency line to make them identical.'
             END IF
           END IF

         END SUBROUTINE QTF_FREQUENCY_TABLE

         !----------------------------------------------------------------------
         ! Drop an inline comment ("!" or "#" and everything after it).
         !----------------------------------------------------------------------
         SUBROUTINE STRIP_COMMENT(LINE)

           CHARACTER(LEN=*), INTENT(INOUT) :: LINE
           INTEGER :: i, n

           n = LEN_TRIM(LINE)
           DO i = 1, n
             IF (LINE(i:i) == '!' .OR. LINE(i:i) == '#') THEN
               LINE(i:) = ' '
               EXIT
             END IF
           END DO

         END SUBROUTINE STRIP_COMMENT

         !----------------------------------------------------------------------
         ! Next integer token of LINE starting at IPOS; IPOS is advanced past it.
         ! OK is false when no numeric token is left.
         !----------------------------------------------------------------------
         SUBROUTINE NEXT_INT(LINE, IPOS, VAL, OK)

           CHARACTER(LEN=*), INTENT(IN)    :: LINE
           INTEGER,          INTENT(INOUT) :: IPOS
           INTEGER,          INTENT(OUT)   :: VAL
           LOGICAL,          INTENT(OUT)   :: OK

           REAL :: x

           CALL NEXT_NUMBER(LINE, IPOS, x, OK)
           IF (OK) THEN
             VAL = NINT(x)
           ELSE
             VAL = 0
           END IF

         END SUBROUTINE NEXT_INT

         !----------------------------------------------------------------------
         ! Next real token of LINE starting at IPOS; IPOS is advanced past the
         ! end of the token.  A token that is not a number (a stray word) is
         ! skipped and reported as "no more numbers", so a malformed tail can
         ! never make the caller loop forever.
         !----------------------------------------------------------------------
         SUBROUTINE NEXT_NUMBER(LINE, IPOS, VAL, OK)

           CHARACTER(LEN=*), INTENT(IN)    :: LINE
           INTEGER,          INTENT(INOUT) :: IPOS
           REAL,             INTENT(OUT)   :: VAL
           LOGICAL,          INTENT(OUT)   :: OK

           INTEGER :: n, p, ios
           LOGICAL :: is_sep

           n    = LEN_TRIM(LINE)
           VAL  = 0.0
           OK   = .FALSE.

           DO WHILE (IPOS <= n)
             is_sep = LINE(IPOS:IPOS)==' ' .OR. LINE(IPOS:IPOS)==',' .OR.          &
                      LINE(IPOS:IPOS)==ACHAR(9)
             IF (.NOT. is_sep) EXIT
             IPOS = IPOS + 1
           END DO
           IF (IPOS > n) RETURN

           p = IPOS
           DO WHILE (p <= n)
             is_sep = LINE(p:p)==' ' .OR. LINE(p:p)==',' .OR. LINE(p:p)==ACHAR(9)
             IF (is_sep) EXIT
             p = p + 1
           END DO

           READ(LINE(IPOS:p-1), *, IOSTAT=ios) VAL
           IPOS = p
           OK   = (ios == 0)

         END SUBROUTINE NEXT_NUMBER

         !----------------------------------------------------------------------
         ! Error reporters: always quote the offending line so it can be found
         ! in the editor.
         !----------------------------------------------------------------------
         SUBROUTINE CAL_ERROR(MSG)

           CHARACTER(LEN=*), INTENT(IN) :: MSG

           WRITE(*,'(A,A)') ' ERROR: ', TRIM(MSG)
           CALL FLUSH(6)   ! stdout first: the message above must not be lost
           ERROR STOP 1

         END SUBROUTINE CAL_ERROR

         SUBROUTINE CAL_FORM_ERROR(LINE, WHAT, EXPECTED)

           CHARACTER(LEN=*), INTENT(IN) :: LINE, WHAT, EXPECTED

           WRITE(*,'(A,A,A)') ' ERROR: cannot read the ', TRIM(WHAT), '.'
           WRITE(*,'(A,A)')   '        line: [', TRIM(LINE), ']'
           WRITE(*,'(A,A)')   '        expected: ', TRIM(EXPECTED)
           WRITE(*,'(A)')     '        (an inline "!" comment or a trailing word is not data)'
           CALL FLUSH(6)   ! stdout first: the message above must not be lost
           ERROR STOP 1

         END SUBROUTINE CAL_FORM_ERROR

         FUNCTION IntegrationAXIS_FROM_MNEMOHCAL(InpNEMOHCAL)          &
                                                       result(IntegAxis)
          TYPE(TNemCal),       INTENT(IN)     :: InpNEMOHCAL
          REAL,DIMENSION(3,InpNEMOHCAL%Nintegtot)::IntegAxis
          INTEGER       :: I,J,Iinteg
          Iinteg=1
          DO I=1,InpNEMOHCAL%Nbodies
              DO J=1,InpNEMOHCAL%bodyinput(I)%NIntegration
              IntegAxis(:,Iinteg)=      &
                InpNEMOHCAL%bodyinput(I)%IntCase(J)%Axis(1:3)
                Iinteg=Iinteg+1
             END DO
          END DO

         END FUNCTION

         SUBROUTINE Discretized_Omega_and_Beta(IDQTF,waveinp,Nw,Nbeta, &
                                                w,beta)
           ! Builds the frequency and direction tables used by every program of
           ! the chain.  Two input styles are supported (see READ_LOAD_CASES):
           ! an evenly spaced range, or an explicit list of values.
           !input/output
           TYPE(Twaveinput),         INTENT(IN) :: waveinp
           INTEGER,                  INTENT(IN) :: IDQTF,Nw,Nbeta
           REAl,DIMENSION(Nw),       INTENT(OUT):: w
           REAl,DIMENSION(Nbeta),    INTENT(OUT):: beta
           !local variables
           INTEGER                              ::j
           REAL                                 ::wmin,wmax,dw,dwtemp
           REAL                                 ::betamin,betamax

            IF (ALLOCATED(waveinp%FreqList)) THEN
                ! ---- explicit list -----------------------------------------
                IF (SIZE(waveinp%FreqList) /= Nw) THEN
                    WRITE(*,'(A,I0,A,I0,A)') ' ERROR: ', SIZE(waveinp%FreqList), &
                         ' wave frequencies were listed but NFreq = ', Nw, '.'
                    CALL FLUSH(6)   ! stdout first: the message above must not be lost
                    ERROR STOP 1
                END IF
                w(:) = waveinp%FreqList(:)
                IF (ANY(w <= 0.0)) THEN
                    WRITE(*,'(A)') ' ERROR: wave frequencies/periods must be positive.'
                    CALL FLUSH(6)   ! stdout first: the message above must not be lost
                    ERROR STOP 1
                END IF
            ELSE
                ! ---- evenly spaced range (historical form) ------------------
                wmin        =waveinp%Freq1
                wmax        =waveinp%Freq2

                IF (Nw.GT.1) THEN
                    dw=(wmax-wmin)/(Nw-1)
                    IF (IDQTF==1) THEN
                       dwtemp = wmax/Nw
                       IF (abs(dwtemp-dw).LT.0.001) THEN
                       dw =wmin
                       END IF
                    END IF

                    DO j=1,Nw
                        w(j)=wmin+dw*(j-1)
                    END DO
                ELSE
                    IF (IDQTF==1) THEN
                          WRITE(*,*) &
                 "ERROR: QTF can not be run with 1 frequency only!"
                          CALL FLUSH(6)   ! stdout first: the message above must not be lost
                          ERROR STOP 1
                    ENDIF
                    w(1)=wmin
                END IF
            END IF

            IF (waveinp%FreqType==IdFreqHz) w(:)=2*PI*w(:)
            IF (waveinp%FreqType==IdPeriod) w(:)=2*PI/w(:)

            ! ---- ordering of the omega table -------------------------------
            ! The rule is stated on omega, not on the number that was typed.
            ! The whole chain walks the table from the lowest omega upwards;
            ! postProc and the QTF interpolation use the omega column of
            ! index.dat by VALUE.  Hence a frequency list must increase,
            ! while a period list must DECREASE, because omega = 2*pi/T.
            ! Only strict monotonicity is required - the spacing is free.
            IF (Nw.GT.1) THEN
                IF (ALLOCATED(waveinp%FreqList)) THEN
                    DO j=2,Nw
                        IF (w(j) <= w(j-1)) THEN
                            IF (waveinp%FreqType==IdPeriod) THEN
                                WRITE(*,'(A,I0,A,ES12.4,A,ES12.4,A)') &
                                     ' ERROR: the period list must be strictly '// &
                                     'DECREASING - entry ', j, ' goes (', &
                                     2*PI/w(j-1), ' s -> ', 2*PI/w(j), ' s).'
                                WRITE(*,'(A)') '        omega = 2*pi/T must increase, so the shortest period'
                                WRITE(*,'(A)') '        comes first:  20 17.5 15 ... 5  (s), not 5 15 17.5 20.'
                                CALL FLUSH(6)   ! stdout first: the message above must not be lost
                                ERROR STOP 1
                            ELSE IF (waveinp%FreqType==IdFreqHz) THEN
                                WRITE(*,'(A,I0,A,ES12.4,A,ES12.4,A)') &
                                     ' ERROR: the frequency list (Hz) must be strictly '// &
                                     'increasing - entry ', j, ' goes (', &
                                     w(j-1)/2/PI, ' Hz -> ', w(j)/2/PI, ' Hz).'
                                CALL FLUSH(6)   ! stdout first: the message above must not be lost
                                ERROR STOP 1
                            ELSE
                                WRITE(*,'(A,I0,A,ES12.4,A,ES12.4,A)') &
                                     ' ERROR: the frequency list (rad/s) must be strictly '// &
                                     'increasing - entry ', j, ' goes (', &
                                     w(j-1), ' -> ', w(j), ' rad/s).'
                                CALL FLUSH(6)   ! stdout first: the message above must not be lost
                                ERROR STOP 1
                            END IF
                        END IF
                    END DO
                ELSE IF (w(1) > w(Nw)) THEN
                    ! Range form: "type N pmin pmax" is filled with the typed
                    ! values, so a period range (short period ... long period)
                    ! comes out as omega decreasing.  It is the same table in
                    ! the opposite order, so flip it instead of rejecting it -
                    ! a reversed omega axis is what breaks the QTF chain.
                    w(1:Nw) = w(Nw:1:-1)
                    WRITE(*,'(A,I0,A)') ' [note] this range gives a descending omega table; '// &
                         'reversed to ascending (', Nw, ' frequencies, same set).'
                END IF
            END IF

            ! ---- QTF chain with a non-uniform first-order grid -------------
            ! The QTF grid is built independently from "NwQ wmin wmax" and the
            ! first-order potentials are interpolated on the omega VALUES of
            ! the first-order table (see MQSolverPreparation).  An explicit
            ! frequency list therefore no longer has to be evenly spaced; only
            ! strict monotonicity in omega (checked above) is required.
            ! Note that an evenly spaced PERIOD list is NOT evenly spaced in
            ! omega, and vice versa.

            IF (ALLOCATED(waveinp%BetaList)) THEN
                IF (SIZE(waveinp%BetaList) /= Nbeta) THEN
                    WRITE(*,'(A,I0,A,I0,A)') ' ERROR: ', SIZE(waveinp%BetaList), &
                         ' wave directions were listed but NBeta = ', Nbeta, '.'
                    CALL FLUSH(6)   ! stdout first: the message above must not be lost
                    ERROR STOP 1
                END IF
                beta(:) = waveinp%BetaList(:)*PI/180.
            ELSE
                betamin        =waveinp%Beta1
                betamax        =waveinp%Beta2
                IF (Nbeta.GT.1) THEN
                    DO j=1,Nbeta
                        beta(j)=(betamin+(betamax-betamin)*(j-1)/(Nbeta-1))&
                                    *PI/180.
                    END DO
                ELSE
                    beta(1)=betamin*PI/180.
                END IF
            END IF

         END SUBROUTINE


        END MODULE
