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
!
!--------------------------------------------------------------------------------------
!
!   NEMOH V1.0 - postProcessor - January 2014
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH V1.0 (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.74, development of 1.75 (2026-11)
!
!   Changes in this file
!     - PROGRAM Main became SUBROUTINE RUN_POST for NemohAll.
!     - Outputs of a previous run are removed first, except the
!       near-field files when the panel-velocity dump is gone: those
!       results cannot be recomputed, deleting them loses them.
!     - The stage banner is printed before the first "->" line.
!--------------------------------------------------------------------------------------

    SUBROUTINE RUN_POST
!
    USE M_DIRECTORY
    USE M_CONFIG, ONLY: LOAD_CONFIG, PRINT_CONFIG
    USE M_LOG, ONLY: LOG_STAGE, LOG_NAME
    USE M_REPORT, ONLY: REPORT_SECTION, REPORT_KV, REPORT_ITEM, REPORT_TAG, &
                        REPORT_BLANK, REPORT_LINE
    USE MIdentification
    USE MEnvironment
    USE MResults
    USE MIRF
    USE MPP_ReadInputFiles,     ONLY:Read_Mechanical_Coefs,TMech
    USE MNemohCal,              ONLY:TNemCal,READ_TNEMOHCAL
    USE MPP_Compute_RAOs
    USE MPP_FarField,           ONLY:COMPUTE_AND_WRITE_FARFIELD
    USE MPP_NearField,          ONLY:COMPUTE_AND_WRITE_NEARFIELD
    USE MPP_DriftCombine,       ONLY:WRITE_COMBINED_DRIFT
#ifndef GNUFORT
    USE iflport
#endif
!
    IMPLICIT NONE
!   ID
    TYPE(TID)               :: ID
!   NEMOHCAL
    TYPE(TNemCal)      :: inpNEMOHCAL
!   Environment
    TYPE(TEnvironment) :: Environment
!   Hydrodynamic coefficients cases
    TYPE(TResults) :: Results
!   IRFs
    TYPE(TIRF) :: IRF
!   Mechanical Coef: Mass_Mat,Stiffness,...
    TYPE(TMech)   :: MechCoef
!   RAOs
    COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: RAOs
!   Plot Wave elevation
    REAL :: Switch_Plot_WaveElevation
!   Stale per-body split files (see the cleanup loop below)
    INTEGER :: kb
    CHARACTER(LEN=256) :: FNB
!   The near field can only be recomputed while the solver's panel-velocity
!   dump is still there (postProc deletes it once used).  When it is gone the
!   existing near-field files are KEPT: deleting them here would silently
!   throw away results that this run cannot reproduce.
    LOGICAL :: HASPV
!   Hand-over of the two solutions for the combined output (near-field = 2).
!   Both stay unallocated when the corresponding computation did not happen.
    REAL, ALLOCATABLE, DIMENSION(:,:,:) :: FARDRIFT, NEARDRIFT
    INTEGER :: ICOMB
!   Report lines
    CHARACTER(LEN=200) :: MSG

!   --- Initialisation -------------------------------------------------------------------------------------------------------------------------------------------------------------------
!
!   Read case ID
    CALL ReadTID(ID)
    CALL ENSURE_TREE_BEM(TRIM(ID%ID))
    CALL LOAD_CONFIG(TRIM(ID%ID))
!   The banner used to come AFTER "-> Initialisation" was started, which is why
!   the console showed a half-written line above the stage header.
    CALL LOG_STAGE(TRIM(ID%ID), 'postProc', 'hydrodynamic coefficients + RAO')
    CALL PRINT_CONFIG()
!   Remove the files this program writes from a previous run, so a crash in the
!   middle of the chain can never leave a mix of old and new outputs in results/.
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/CA.dat')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/CM.dat')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/Fe.dat')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/dof_map.dat')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/RadiationCoefficients.tec')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/DiffractionForce.tec')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/ExcitationForce.tec')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/IRF.tec')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/IRF_excForce.tec')
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/Farfield_Force.tec')
    INQUIRE(FILE=TRIM(ID%ID)//'/results/PanelVelocity.dat',EXIST=HASPV)
    IF (HASPV) THEN
        CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/Nearfield_Force.tec')
    END IF
    CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/RadiationMatrix.dat')
!   Per-body split files (multi-body readability, constant column width).
!   Loop over a fixed range: a previous run with MORE bodies must not leave
!   stale _b<k> files behind when the model is reduced.
    DO kb=1,64
      WRITE(FNB,'(A,I0,A)') TRIM(ID%ID)//'/results/Excitation_b',kb,'.tec'
      CALL DELETE_IF_EXISTS(TRIM(FNB))
      WRITE(FNB,'(A,I0,A)') TRIM(ID%ID)//'/results/RadiationDiag_b',kb,'.tec'
      CALL DELETE_IF_EXISTS(TRIM(FNB))
      WRITE(FNB,'(A,I0,A)') TRIM(ID%ID)//'/results/Radiation_b',kb,'.dat'
      CALL DELETE_IF_EXISTS(TRIM(FNB))
      IF (HASPV) THEN
        WRITE(FNB,'(A,I0,A)') TRIM(ID%ID)//'/results/Nearfield_b',kb,'.tec'
        CALL DELETE_IF_EXISTS(TRIM(FNB))
      END IF
      WRITE(FNB,'(A,I0,A)') TRIM(ID%ID)//'/Motion/RAO_b',kb,'.dat'
      CALL DELETE_IF_EXISTS(TRIM(FNB))
    END DO

!   Read Nemoh.call
    CALL READ_TNEMOHCAL(TRIM(ID%ID),InpNEMOHCAL)
!   Read environment
    Environment =InpNEMOHCAL%Env
!   Read results
    CALL ReadTResults(Results,TRIM(ID%ID)//'/results/Forces.dat',TRIM(ID%ID)//'/results/index.dat',TRIM(ID%ID)//'/results/FKForce.tec')
    CALL REPORT_BLANK()
    CALL REPORT_SECTION(1, 'Database')
    CALL REPORT_KV('model', TRIM(InpNEMOHCAL%bodyinput(1)%meshfile))
    WRITE(MSG,'(I0,A,I0,A,I0,A)') Results%Nw, ' frequencies, ', Results%Nbeta, &
         ' directions, ', Results%Nradiation, ' radiation DOF'
    CALL REPORT_KV('cases', TRIM(MSG))
    CALL REPORT_KV('source', 'results/Forces.dat  +  results/index.dat')
    CALL REPORT_BLANK()
    CALL SaveTResults(Results,TRIM(ID%ID)//'/results',InpNEMOHCAL)
!
!   --- Compute IRFs -------------------------------------------------------------------------------------------------------------------------------------------------------------------
!
    CALL Initialize_IRF(IRF,Results,InpNEMOHCAL%OptOUTPUT%IRF%Switch,         &
                        InpNEMOHCAL%OptOUTPUT%IRF%time_step,                  &
                        InpNEMOHCAL%OptOUTPUT%IRF%duration)
    IF (IRF%Switch.EQ.1) THEN
        CALL Compute_IRF(IRF,Results)
        CALL Save_IRF(IRF,TRIM(ID%ID)//'/results/IRF.tec')
        CALL Save_IRF_ExcForce(IRF,TRIM(ID%ID)//'/results/IRF_excForce.tec')
    END IF

    ! -----------------------------------------------------------------------------
    ! Section 2: what is computed, and what is skipped and why.  Stated up front so
    ! that a missing RAO.dat or Farfield_Force.tec is explained rather than hunted.
    ! -----------------------------------------------------------------------------
    CALL REPORT_BLANK()
    CALL REPORT_SECTION(2, 'Options')
    ! Which phase reference the complex results below are written with.  Said
    ! up front because it changes the phase columns of RAO.dat, Excitation/
    ! DiffractionForce.tec and Fe.dat, and nothing in those files records it.
    IF (InpNEMOHCAL%OptOUTPUT%PhaseRef.EQ.1) THEN
      CALL REPORT_KV('phase ref', 'COG of each body (Nemoh.cal "phase refer" = 1)')
    ELSE
      CALL REPORT_KV('phase ref', 'origin (Nemoh.cal "phase refer" = 0)')
    END IF
!
!   --- Compute RAOs -------------------------------------------------------------------------------------------------------------------------------------------------------------------
!

    ALLOCATE(RAOs(Results%Nradiation,Results%Nw,Results%Nbeta))
    IF (InpNEMOHCAL%OptOUTPUT%Switch_RAO==1 .OR. InpNEMOHCAL%OptOUTPUT%Switch_SourceDistr==1) THEN
      CALL Read_Mechanical_Coefs(TRIM(ID%ID),Results%Nradiation,MechCoef)
      CALL Compute_RAOs(RAOs,Results,MechCoef)
      CALL SAVE_RAO(RAOs,Results%w,Results%beta,Results%Nintegration,Results%Nw,Results%Nbeta,&
              Results%IndxForce,TRIM(ID%ID)//'/Motion/','RAO.dat',InpNEMOHCAL)
      CALL REPORT_KV('RAO', 'Motion/RAO.dat')
    ELSE
       RAOs(:,:,:)=CMPLX(0.,0.)
       CALL REPORT_TAG('skip', 'RAO not requested (Nemoh.cal: Response Amplitude Operator = 0)')
    ENDIF
    IF (IRF%Switch.EQ.1) THEN
      CALL REPORT_KV('IRF', 'results/IRF.tec, IRF_excForce.tec')
    ELSE
      CALL REPORT_TAG('skip', 'IRF not requested')
    END IF

!
!   --- Far-field mean drift force (Maruo / Delhommeau) ---------------------------------
!
!   The total Kochin function is H = i*H_D + sum_j omega*RAO_j*H_Rj, so the far field
!   is only defined once the RAOs are known: without them there is no far-field force.
!   The Kochin spectra come from the solver (results/Kochin.dat), the RAOs from above.
!
    IF (InpNEMOHCAL%OptOUTPUT%Kochin%Switch.EQ.1) THEN
      IF (InpNEMOHCAL%OptOUTPUT%Switch_RAO.EQ.1) THEN
        CALL COMPUTE_AND_WRITE_FARFIELD(TRIM(ID%ID)//'/results',                 &
                                        TRIM(ID%ID)//'/results/Kochin.dat',      &
                                        Results, RAOs, Environment, InpNEMOHCAL, &
                                        DRIFT_OUT=FARDRIFT)
      ELSE
        CALL REPORT_TAG('skip', 'far-field drift force needs the RAO')
        CALL REPORT_ITEM('set "Response Amplitude Operator" to 1 in Nemoh.cal and rerun')
      END IF
    END IF

!
!   --- Near-field mean drift force (Pinkster pressure integration) ----------------------
!
!   Same input as the far field (the RAOs), plus the first-order velocity on the
!   panels, which the solver dumped in results/PanelVelocity.dat.  Six components
!   are produced, so Fz / Mx / My become available as well.
!
    IF (InpNEMOHCAL%OptOUTPUT%Switch_Nearfield.NE.0) THEN
      ! Unlike the far field, the near field does not strictly need the RAOs: with
      ! Switch_RAO = 0 the RAO array is zero, the radiation contribution drops out
      ! and the result is the drift force on the FIXED structure -- a useful check
      ! and a legitimate output on its own.
      IF (.NOT. HASPV) THEN
        ! Stated here, next to the near-field block, instead of in the middle of the
        ! "delete stale files" list where it interrupted the configuration block.
        CALL REPORT_TAG('skip', 'near-field force not recomputed')
        CALL REPORT_ITEM('results/PanelVelocity.dat is absent: rerun the solver, then postProc')
      ELSE
        IF (InpNEMOHCAL%OptOUTPUT%Switch_RAO.EQ.0) THEN
          CALL REPORT_TAG('info', 'near-field: RAO not requested, fixed-structure drift only')
        END IF
        CALL COMPUTE_AND_WRITE_NEARFIELD(TRIM(ID%ID)//'/results',                    &
                                         TRIM(ID%ID)//'/results/PanelVelocity.dat',  &
                                         Results, RAOs, Environment, InpNEMOHCAL,    &
                                         DRIFT_OUT=NEARDRIFT)
      END IF
    END IF

!
!   --- Combined drift force (Nemoh.cal near-field = 2) ----------------------------------
!
!   Fx, Fy, Mz from the far field, Fz, Mx, My from the near field, written to
!   results/Drift_Force_unified.tec.  The two raw files are left exactly as they
!   are, so this is purely additional output.  It is only produced when BOTH
!   halves exist; otherwise the reason is reported and nothing is written.
!
    ICOMB = MERGE(1, 0, InpNEMOHCAL%OptOUTPUT%Switch_Nearfield.EQ.2)
    IF (ICOMB.EQ.1) THEN
      IF (ALLOCATED(FARDRIFT) .AND. ALLOCATED(NEARDRIFT)) THEN
        ! Removed only now, right before it is rewritten: a postProc run that
        ! cannot rebuild it (Kochin.dat or PanelVelocity.dat already consumed)
        ! must not throw away a file it cannot reproduce -- same rule as
        ! Nearfield_Force.tec above.
        CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/Drift_Force_unified.tec')
        CALL WRITE_COMBINED_DRIFT(TRIM(ID%ID)//'/results/Drift_Force_unified.tec', &
                                  NEARDRIFT, FARDRIFT, Results, InpNEMOHCAL)
        CALL REPORT_KV('drift', 'results/Drift_Force_unified.tec (Fx,Fy,Mz far + Fz,Mx,My near)')
      ELSE IF (.NOT. ALLOCATED(FARDRIFT)) THEN
        CALL REPORT_TAG('skip', 'combined drift force: no far-field result')
        CALL REPORT_ITEM('the far field needs results/Kochin.dat and the RAO')
        CALL REPORT_ITEM('an existing Drift_Force_unified.tec is kept unchanged')
      ELSE
        CALL REPORT_TAG('skip', 'combined drift force: no near-field result')
        CALL REPORT_ITEM('results/PanelVelocity.dat is absent: rerun the solver, then postProc')
        CALL REPORT_ITEM('an existing Drift_Force_unified.tec is kept unchanged')
      END IF
    ELSE
      ! The case no longer asks for it: a file left by a previous run (or by
      ! tools/nemoh_drift_unify.py) would no longer match the new outputs.
      CALL DELETE_IF_EXISTS(TRIM(ID%ID)//'/results/Drift_Force_unified.tec')
    END IF
    IF (ALLOCATED(FARDRIFT))  DEALLOCATE(FARDRIFT)
    IF (ALLOCATED(NEARDRIFT)) DEALLOCATE(NEARDRIFT)
    CALL REPORT_BLANK()

!    CALL Initialize_Plot_WaveElevation(Switch_Plot_WaveElevation,TRIM(ID%ID)//'/Nemoh.cal')
!    IF (Switch_Plot_WaveElevation.GT.1 ) THEN
!!       This function is not completely develop only produce incident wave elevation
!!       Kochin coefficients for diffraction and radiation is not yet post-processed
!        CALL Plot_WaveElevation(ID,Environment,1,1,RAOs,Results)
!    END IF

!
!   --- Finalize -------------------------------------------------------------------------------------------------------------------------------------------------------------------------
!
    CALL DeleteTResults(Results)

    IF (InpNEMOHCAL%OptOUTPUT%Switch_RAO==1 .OR. InpNEMOHCAL%OptOUTPUT%Switch_SourceDistr==1) THEN
      DEALLOCATE(RAOs)
    ENDIF
!
    END SUBROUTINE RUN_POST
!
