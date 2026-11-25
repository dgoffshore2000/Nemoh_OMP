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
!-------------------------------------------------------------------------------------
!   Contributors list:
!    - Ruddy Kurnia (ECN)
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - The imaginary part of the difference-frequency QTF is
!       conjugated so that the output follows the AQWA / WAMIT sign
!       convention (checked against AQWA ANALYSIS.QTF on the FPU
!       case); the sum-frequency column and the real parts untouched.
!     - Append mode added for the batched write.
!--------------------------------------------------------------------------------------

MODULE MQSolverOutputFiles

USE  MFileDirectoryList!, ONLY:OutQTFDir,OutFileDM,OutFileDP,OutFileHBM,&
                       !       OutFileHBP,make_directory
IMPLICIT NONE

!------------------------------------------------------------------------------
! QTF imaginary-part sign convention: make Nemoh output agree with AQWA/WAMIT.
!
! Verified on the FPU 73x73x9 grid against AQWA ANALYSIS.QTF (2026-11-08):
!   difference-frequency Im : raw correlation -0.50, conjugated +0.50
!   sum-frequency       Im : raw correlation +0.91, conjugated -0.91
! Therefore ONLY the "M" (difference / minus, icol=1) column is conjugated;
! the "P" (sum / plus, icol=2) column keeps its original sign.  Real parts and
! wave-heading mapping are untouched.
!
! The correction is applied here, at the single point where every QTF component
! file is written, so QTFM_* / QTFP_* and the OUT_QTFM_N.dat / OUT_QTFP_N.dat
! files built by QTFpostProc all follow the same convention.  Downstream GUIs mirror the
! difference-frequency upper triangle with -Im, so the Hermitian structure and
! the resulting real-valued slow-drift force are preserved.
!
! To restore the historical Nemoh convention, set DIFF_QTF_IM_SIGN to +1.0.
!------------------------------------------------------------------------------
REAL, PARAMETER :: DIFF_QTF_IM_SIGN = -1.0
REAL, PARAMETER :: SUM_QTF_IM_SIGN  = +1.0

CONTAINS

        SUBROUTINE INITIALIZE_OUTPUT_FILES(workdir,LPinkster,LHasBO,LHasFS,ID_DEBUG)
             CHARACTER(len=*)   :: workdir
             LOGICAL            :: LPinkster,LHasBO,LHasFS
             INTEGER            :: Iterm,ID_DEBUG
             CHARACTER(len=1)   :: strT

             WRITE(*,'(A)') ' [QTF] Im convention: AQWA/WAMIT '//                 &
                  '(difference-frequency Im conjugated, sum-frequency Im unchanged)'
             CALL make_directory(workdir//OutQTFDir)
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileDM)
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileDP)
             ! An empty header-only HASBO pair left behind by Contrib=1/2 is
             ! worse than no file: the post-processor decides by INQUIRE.
             IF (LHasBO) THEN
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHBM)
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHBP)
             ENDIF
             ! Contrib=2: difference-frequency analytic replacement term
             IF (LPinkster) THEN
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFilePKM)
             ENDIF
             IF (LHasFS) THEN
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHFSM)
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHFSP)
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileASYM)
             CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileASYP)
             ENDIF
             IF (ID_DEBUG==1) THEN
                DO Iterm=1,6
                   WRITE(strT,'(I0.1)') Iterm
                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileDM_term//strT//'.dat')
                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileDP_term//strT//'.dat')

                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHBM_term//strT//'.dat')
                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHBP_term//strT//'.dat')
                ENDDO

                IF (LHasFS) THEN
                DO Iterm=1,9
                   WRITE(strT,'(I0.1)') Iterm
                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHFSM_term//strT//'.dat')
                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHFSP_term//strT//'.dat')
                ENDDO
                DO Iterm=1,2
                   WRITE(strT,'(I0.1)') Iterm
                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileHFSM_term//strT//'.dat')
                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileASYM_term//strT//'.dat')
                   CALL WRITE_INIT_QTF_FILE(workdir//OutQTFDir//OutFileASYP_term//strT//'.dat')
                ENDDO
                ENDIF
             ENDIF
       END

       SUBROUTINE WRITE_INIT_QTF_FILE(FileName)
        CHARACTER(LEN=*) ::filename
        INTEGER ::u
        OPEN(NEWUNIT=u,FILE=filename, ACTION='WRITE')
        WRITE(u,'(7(A,X))') 'w1[rad/s]','w2[rad/s]','beta1 [rad]','beta2[rad]',&
                                  'DOF','Re(QTF)','Im(QTF)'
        CLOSE(u)
       END SUBROUTINE

       SUBROUTINE WRITE_QTF_DATA(wd,FileM,FileP,Ninteg,w1,w2,beta1,beta2,QTFdat)
          CHARACTER(LEN=*),    INTENT(IN)::wd,FileM,FileP
          INTEGER,             INTENT(IN)::Ninteg
          REAL,                INTENT(IN)::w1,w2,beta1,beta2
          COMPLEX,DIMENSION(Ninteg,2),INTENT(IN):: QTFdat
          Integer :: Iinteg,u1,u2

          OPEN(NEWUNIT=u1, FILE=wd//OutQTFDir//FileM, ACTION='WRITE',POSITION='APPEND')
          OPEN(NEWUNIT=u2, FILE=wd//OutQTFDir//FileP, ACTION='WRITE',POSITION='APPEND')

          DO Iinteg=1,Ninteg
             WRITE(u1,'(4(F12.3,X),I3,2(X,E14.7))')               &
                  w1,w2,beta1,beta2,Iinteg,                       &
                  REAL(QTFdat(Iinteg,1)),DIFF_QTF_IM_SIGN*AIMAG(QTFdat(Iinteg,1))
             WRITE(u2,'(4(F12.3,X),I3,2(X,E14.7))')               &
                  w1,w2,beta1,beta2,Iinteg,                       &
                  REAL(QTFdat(Iinteg,2)),SUM_QTF_IM_SIGN*AIMAG(QTFdat(Iinteg,2))
          ENDDO
          CLOSE(u1)
          CLOSE(u2)
       END SUBROUTINE

       SUBROUTINE OPEN_QTF_APPEND(FileName,u)
          ! Open an existing QTF output file for appending and KEEP IT OPEN.
          ! Avoids one open/close per frequency pair (dominant I/O cost on Windows).
          CHARACTER(LEN=*), INTENT(IN)  :: FileName
          INTEGER,          INTENT(OUT) :: u
          OPEN(NEWUNIT=u, FILE=FileName, ACTION='WRITE', POSITION='APPEND')
       END SUBROUTINE

       SUBROUTINE WRITE_QTF_ROWS(u,w1,w2,beta1,beta2,Ninteg,icol,QTFdat)
          INTEGER,             INTENT(IN)::u,Ninteg,icol
          REAL,                INTENT(IN)::w1,w2,beta1,beta2
          COMPLEX,DIMENSION(Ninteg,2),INTENT(IN):: QTFdat
          INTEGER :: Iinteg
          REAL    :: sgn
          ! icol=1 -> difference-frequency ("M") file; icol=2 -> sum ("P") file.
          IF (icol==1) THEN
             sgn=DIFF_QTF_IM_SIGN
          ELSE
             sgn=SUM_QTF_IM_SIGN
          END IF
          DO Iinteg=1,Ninteg
             WRITE(u,'(4(F12.3,X),I3,2(X,E14.7))')                       &
                  w1,w2,beta1,beta2,Iinteg,                               &
                  REAL(QTFdat(Iinteg,icol)),sgn*AIMAG(QTFdat(Iinteg,icol))
          ENDDO
       END SUBROUTINE

END MODULE
