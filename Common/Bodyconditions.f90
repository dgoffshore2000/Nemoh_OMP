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
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - Body conditions are read from the binary container (MBinary);
!       the ASCII layout of Nemoh <= 1.51 is still accepted, so a
!       working directory prepared by an older preProc keeps working.
!     - A file that is neither now stops with an explanation instead
!       of a bare ERROR STOP.
!--------------------------------------------------------------------------------------

    MODULE MBodyConditions

    PUBLIC
!
    TYPE TBodyConditions
        INTEGER :: Nproblems
        INTEGER :: Npanels
        REAL,DIMENSION(:),ALLOCATABLE :: Omega
        COMPLEX,DIMENSION(:,:),ALLOCATABLE :: NormalVelocity
        INTEGER,DIMENSION(:),ALLOCATABLE :: Switch_Potential
        INTEGER,DIMENSION(:),ALLOCATABLE :: Switch_FreeSurface
        INTEGER,DIMENSION(:),ALLOCATABLE :: Switch_Kochin
        INTEGER,DIMENSION(:),ALLOCATABLE :: Switch_SourceDistr
        INTEGER,DIMENSION(:),ALLOCATABLE :: Switch_Type
    END TYPE TBodyConditions
!
    CONTAINS
!
!       Operators for creation, copy, initialisation and destruction
!
        SUBROUTINE CreateTBodyConditions(BodyConditions,Nproblems,Npanels)
        IMPLICIT NONE
        TYPE(TBodyConditions) :: BodyConditions
        INTEGER :: Nproblems,Npanels
        BodyConditions%Nproblems=Nproblems
        BodyConditions%Npanels=Npanels
        ALLOCATE(BodyConditions%NormalVelocity(Npanels,Nproblems))
        ALLOCATE(BodyConditions%Omega(Nproblems),BodyConditions%Switch_Potential(Nproblems),&
        BodyConditions%Switch_FreeSurface(Nproblems),BodyConditions%Switch_Kochin(Nproblems),&
        BodyConditions%Switch_SourceDistr(Nproblems),BodyConditions%Switch_Type(Nproblems))
        END SUBROUTINE CreateTBodyConditions
!       ---
        SUBROUTINE CopyTBodyConditions(BodyConditionsTarget,BodyConditionsSource)
        IMPLICIT NONE
        INTEGER :: i,k
        TYPE(TBodyConditions) :: BodyConditionsTarget,BodyConditionsSource
        CALL CreateTBodyConditions(BodyConditionsTarget,BodyConditionsSource%Nproblems,BodyConditionsSource%Npanels)
        DO i=1,BodyConditionsTarget%Nproblems
            BodyConditionsTarget%Omega(i)=BodyConditionsSource%Omega(i)
            BodyConditionsTarget%Switch_Potential(i)=BodyConditionsSource%Switch_Potential(i)
            BodyConditionsTarget%Switch_FreeSurface(i)=BodyConditionsSource%Switch_FreeSurface(i)
            BodyConditionsTarget%Switch_Kochin(i)=BodyConditionsSource%Switch_Kochin(i)
            BodyConditionsTarget%Switch_SourceDistr(i)=BodyConditionsSource%Switch_SourceDistr(i)
            BodyConditionsTarget%Switch_Type(i)=BodyConditionsSource%Switch_Type(i)
            DO k=1,BodyConditionsTarget%Npanels
                BodyConditionsTarget%NormalVelocity(k,i)=BodyConditionsSource%NormalVelocity(k,i)
            END DO
        END DO
        END SUBROUTINE CopyTBodyConditions
!       ---
        SUBROUTINE ReadTBodyConditions(BodyConditions,Npanels,namefile)
        USE MBinary, ONLY: BIN_OPEN_READ, BIN_CHECK_END, BIN_OK, BIN_LEGACY
        IMPLICIT NONE
        TYPE(TBodyConditions) :: BodyConditions
        CHARACTER(LEN=*) :: namefile
        INTEGER :: Nproblems,Npanels
        INTEGER :: i,k
        INTEGER :: u,ios,istat,nrowf
        CHARACTER(LEN=8) :: tag
        REAL,DIMENSION(:),ALLOCATABLE :: RBC,IBC
        !  Current format: unformatted stream container (Common/MBinary.f90),
        !  written by preProc.  The ASCII layout of Nemoh <= 1.51 is still read
        !  so that a working directory prepared by an older preProc keeps working.
        CALL BIN_OPEN_READ(namefile,u,tag,istat)
        IF (istat == BIN_OK) THEN
            IF (TRIM(tag) /= 'NVEL') THEN
                WRITE(*,'(3A)') '  [err]  ',TRIM(namefile),': not a boundary-condition file'
                CALL FLUSH(6)   ! stdout first: the message above must not be lost
                ERROR STOP 1
            END IF
            READ(u,IOSTAT=ios) Nproblems,nrowf
            IF (ios /= 0 .OR. Nproblems < 1) THEN
                WRITE(*,'(3A)') '  [err]  ',TRIM(namefile),': unreadable header'
                CALL FLUSH(6)   ! stdout first: the message above must not be lost
                ERROR STOP 1
            END IF
            IF (nrowf /= Npanels) THEN
                WRITE(*,'(A,I0,A,I0,A)') '  [err]  ',TRIM(namefile),' holds ',nrowf, &
                     ' panel rows, the mesh has ',Npanels,' - rerun preProc'
                CALL FLUSH(6)   ! stdout first: the message above must not be lost
                ERROR STOP 1
            END IF
            CALL CreateTBodyConditions(BodyConditions,Nproblems,Npanels)
            READ(u,IOSTAT=ios) BodyConditions%Omega
            IF (ios == 0) READ(u,IOSTAT=ios) BodyConditions%Switch_Type
            IF (ios == 0) READ(u,IOSTAT=ios) BodyConditions%Switch_Potential
            IF (ios == 0) READ(u,IOSTAT=ios) BodyConditions%Switch_FreeSurface
            IF (ios == 0) READ(u,IOSTAT=ios) BodyConditions%Switch_Kochin
            IF (ios == 0) READ(u,IOSTAT=ios) BodyConditions%Switch_SourceDistr
            IF (ios == 0) READ(u,IOSTAT=ios) BodyConditions%NormalVelocity
            IF (ios /= 0) THEN
                WRITE(*,'(A,I0,A)') '  [err]  ',TRIM(namefile),': payload truncated'
                CALL FLUSH(6)   ! stdout first: the message above must not be lost
                ERROR STOP 1
            END IF
            CALL FLUSH(6)   ! stdout first: the message above must not be lost
            IF (.NOT. BIN_CHECK_END(u,namefile)) ERROR STOP 1
            CLOSE(u)
            RETURN
        ELSE IF (istat /= BIN_LEGACY) THEN
            ! Not the binary container and not the ASCII layout of Nemoh <= 1.51
            ! either: the file exists but cannot be classified.  This used to be
            ! a bare ERROR STOP 1 with no explanation at all.
            WRITE(*,'(3A)') '  [err]  ',TRIM(namefile), &
                 ': neither a NEMOHBIN container nor a Nemoh 1.51 ASCII file'
            WRITE(*,'(A)')  '         the file is probably truncated or from another program;'
            WRITE(*,'(A)')  '         rerun the preprocessor to regenerate it'
            CALL FLUSH(6)   ! stdout first: the message above must not be lost
            ERROR STOP 1
        END IF
        OPEN(10,FILE=namefile)
        READ(10,*) Nproblems
        CALL CreateTBodyConditions(BodyConditions,Nproblems,Npanels)
        ALLOCATE(RBC(Nproblems),IBC(Nproblems))
        READ(10,*) (BodyConditions%Omega(i),i=1,Nproblems)
        READ(10,*) (BodyConditions%Switch_Type(i),i=1,Nproblems)
        READ(10,*) (BodyConditions%Switch_Potential(i),i=1,Nproblems)
        READ(10,*) (BodyConditions%Switch_FreeSurface(i),i=1,Nproblems)
        READ(10,*) (BodyConditions%Switch_Kochin(i),i=1,Nproblems)
        READ(10,*) (BodyConditions%Switch_SourceDistr(i),i=1,Nproblems)
        DO k=1,Npanels
            READ(10,*) (RBC(i),IBC(i),i=1,Nproblems)
            DO i=1,Nproblems
                BodyConditions%NormalVelocity(k,i)=CMPLX(RBC(i),IBC(i))
            END DO
        END DO
        CLOSE(10)
        DEALLOCATE(RBC,IBC)
        END SUBROUTINE ReadTBodyConditions
!       ---
        SUBROUTINE DeleteTBodyConditions(BodyConditions)
        IMPLICIT NONE
        TYPE(TBodyConditions) :: BodyConditions
        DEALLOCATE(BodyConditions%Omega,BodyConditions%Switch_potential,BodyConditions%Switch_FreeSurface,&
                BodyConditions%Switch_Kochin,BodyConditions%Switch_SourceDistr,BodyConditions%Switch_Type)
        DEALLOCATE(BodyConditions%NormalVelocity)
        END SUBROUTINE DeleteTBodyConditions
!       ---
END MODULE
