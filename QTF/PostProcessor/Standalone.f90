!--------------------------------------------------------------------------------------
! Nemoh 1.6 - QTF stage wrapper.
!
! The stage body used to be "PROGRAM Main".  It is now the callable subroutine
! RUN_QTF_POSTPROCESSOR in Main.f90 so that QTFall.exe can run the whole QTF
! chain in one process.  This wrapper keeps the legacy QTFpostProc.exe target
! (and therefore the old three-exe chain) available for regression checks.
!
! No numerical code lives here.  The first command-line argument, when present,
! is still the case directory, read by ReadTID inside the stage.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH V1.0 (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.74, development of 1.75 (2026-11)
!
!   Changes in this file
!     - New file: keeps the legacy QTFpostProc.exe entry point for the
!       old three-executable chain and for regression checks.
!--------------------------------------------------------------------------------------

PROGRAM Main
  IMPLICIT NONE
  INTEGER :: RC

  CALL RUN_QTF_POSTPROCESSOR(RC)
  IF (RC /= 0) THEN
    WRITE(*,'(A,I0)') ' [QTFpostProc] stage failed, rc = ', RC
    CALL EXIT(RC)
  END IF
END PROGRAM Main
