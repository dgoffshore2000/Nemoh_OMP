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
!     - MODULE MMesh renamed to MMeshPre.
!     - Two-pass reader (COUNT_MESH_FILE): the point and panel counts
!       are taken from each .dat file, not from Nemoh.cal, so a stale
!       count can no longer shift the connectivity.
!     - CHECK_GEOMETRY added: coincident collocation points (open
!       addressing hash) and self-intersecting quadrilaterals.
!     - A panel line with more than 4 values is rejected (AQWA export
!       writes panel number + 4 nodes).
!--------------------------------------------------------------------------------------

MODULE MMeshPre

  USE M_DIRECTORY
  USE M_REPORT, ONLY: REPORT_TAG, REPORT_ITEM, REPORT_LINE
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT

  TYPE TMesh
    INTEGER :: Isym                             ! Symmetry about the xOz plane (1 for yes)
    INTEGER :: Npoints                          ! Total number of points in mesh
    INTEGER :: Npanels                          ! Total number of panels in mesh
    INTEGER :: Nbodies                          ! Total number of bodies in mesh
    REAL,ALLOCATABLE :: X(:,:)                  ! Nodes coordinates
    REAL,ALLOCATABLE :: N(:,:)                  ! Normal vectors
    REAL,ALLOCATABLE :: XM(:,:)                 ! Centre of panels
    INTEGER,ALLOCATABLE :: P(:,:)               ! Connectivities
    INTEGER,ALLOCATABLE :: cPanel(:)            ! To which body belongs the panel
    REAL,ALLOCATABLE :: A(:)                    ! Area of panel
    INTEGER,ALLOCATABLE :: LastPanel(:)         ! Last panel of each body
    REAL,ALLOCATABLE :: CG(:,:)                 ! Gravity centre of each body
  END TYPE TMesh

CONTAINS

  ! Operators for creation, copy, initialisation and destruction

  SUBROUTINE CreateTMesh(Mesh,Npoints,Npanels,Nbodies)
    IMPLICIT NONE
    TYPE(TMesh) :: Mesh
    INTEGER :: Npoints,Npanels,Nbodies
    Mesh%Npoints=Npoints
    Mesh%Npanels=Npanels
    Mesh%Nbodies=Nbodies
    ALLOCATE(Mesh%X(3,Mesh%Npoints),Mesh%N(3,Mesh%Npanels),Mesh%XM(3,Mesh%Npanels))
    ALLOCATE(Mesh%P(4,Mesh%Npanels),Mesh%cPanel(Mesh%Npanels),Mesh%A(Mesh%Npanels))
    ALLOCATE(Mesh%LastPanel(Mesh%Nbodies))
    ALLOCATE(Mesh%CG(3,Mesh%Nbodies))
    Mesh%X(:,:)=0.
    Mesh%N(:,:)=0.
    Mesh%XM(:,:)=0.
    Mesh%P(:,:)=0
    Mesh%cPanel(:)=0
    Mesh%A(:)=0.
    Mesh%LastPanel(:)=0
    Mesh%CG(:,:)=0.
  END SUBROUTINE CreateTMesh
  !       ---
  SUBROUTINE CopyTMesh(MeshTarget,MeshSource)
    IMPLICIT NONE
    INTEGER :: i,j
    TYPE(TMesh) :: MeshTarget,MeshSource
    CALL CreateTMesh(MeshTarget,MeshSource%Npoints,MeshSource%Npanels,MeshSource%Nbodies)
    MeshTarget%Isym=MeshSource%Isym
    DO j=1,MeshTarget%Npoints
      DO i=1,3
        MeshTarget%X(i,j)=MeshSource%X(i,j)
      END DO
    END DO
    DO j=1,MeshTarget%Npanels
      DO i=1,3
        MeshTarget%N(i,j)=MeshSource%N(i,j)
        MeshTarget%XM(i,j)=MeshSource%XM(i,j)
      END DO
      DO i=1,4
        MeshTarget%P(i,j)=MeshSource%P(i,j)
      END DO
      MeshTarget%cPanel(j)=MeshSource%cPanel(j)
      MeshTarget%A(j)=MeshSource%A(j)
    END DO
    DO j=1,MeshTarget%NBodies
      MeshTarget%LastPanel(j)=MeshSource%LastPanel(j)
      DO i=1,3
        MeshTarget%CG(i,j)=MeshSource%CG(i,j)
      END DO
    END DO
  END SUBROUTINE CopyTMesh
  !----------------------------------------------------------------------------
  ! Read every mesh file listed in Nemoh.cal and merge them into one TMesh.
  !
  ! The point/panel counts are NOT taken from Nemoh.cal any more: each .dat file
  ! is scanned for its own records (see COUNT_MESH_FILE), so a stale or missing
  ! count line can no longer shift the connectivity, and the counts may simply be
  ! omitted from the file.  A declared count that disagrees with the file is
  ! reported as a warning, not as an error.
  !----------------------------------------------------------------------------
  SUBROUTINE ReadTMesh(Mesh,Cal,WD)

#ifdef GNUFORT
#define DIRECTORY FILE
#endif

#ifndef GNUFORT
    USE iflport
#endif
    USE MIdentification
    USE MNemohCal,  ONLY: TNemCal

    IMPLICIT NONE
    TYPE(TMesh)         :: Mesh
    TYPE(TNemCal)       :: Cal
    CHARACTER(LEN=*)    :: WD
    REAL    :: Lad,Length
    INTEGER :: i,j,c,d
    INTEGER :: Npoints,Npanels,Nbodies
    CHARACTER(LEN=256)  :: meshfile
    INTEGER :: lfile
    INTEGER :: M,N, NPB, NFB, IVER, ISYMB
    INTEGER :: IOS
    INTEGER,ALLOCATABLE :: NPT(:), NFL(:)
    REAL,DIMENSION(3) :: U,V,W1,W2
    REAL :: A1,A2
    REAL :: calNorme
    REAL :: tX,tY
    LOGICAL :: ex
    CHARACTER(LEN=512) :: pline

    Nbodies = Cal%Nbodies

    ! ---- pass 1: counts, straight from the .dat files --------------------
    ALLOCATE(NPT(Nbodies), NFL(Nbodies))
    Npoints=0
    Npanels=0
    DO c=1,Nbodies
      meshfile = TRIM(ADJUSTL(Cal%bodyinput(c)%meshfile))
      CALL COUNT_MESH_FILE(TRIM(WD)//'/'//TRIM(meshfile), IVER, ISYMB, NPB, NFB, c)
      NPT(c) = NPB
      NFL(c) = NFB
      Npoints = Npoints + NPB
      Npanels = Npanels + NFB
      ! The counts in Nemoh.cal are advisory only; report a disagreement once
      ! instead of failing, because the mesh file is authoritative.
      IF (Cal%bodyinput(c)%Npoints > 0) THEN
        IF ((Cal%bodyinput(c)%Npoints /= NPB) .OR.                            &
            (Cal%bodyinput(c)%Npanels /= NFB)) THEN
          WRITE(*,'(A)') ' WARNING: '//TRIM(meshfile)//' does not hold the counts declared in Nemoh.cal:'
          WRITE(*,'(A,I0,A,I0,A)') '          declared ', Cal%bodyinput(c)%Npoints, &
               ' points / ', Cal%bodyinput(c)%Npanels, ' panels'
          WRITE(*,'(A,I0,A,I0,A)') '          the file holds ', NPB, ' points / ', NFB, &
               ' panels - the file is used.'
        END IF
      END IF
    END DO

    CALL CreateTMesh(Mesh,Npoints,Npanels,Nbodies)

    ! ---- pass 2: coordinates and connectivities --------------------------
    Npoints=0
    Npanels=0
    DO c=1,Nbodies
      tX=0.
      tY=0.
      meshfile = TRIM(ADJUSTL(Cal%bodyinput(c)%meshfile))
      OPEN(11,FILE=TRIM(WD)//'/'//TRIM(meshfile),IOSTAT=IOS)
      IF (IOS /= 0) THEN
        WRITE(*,'(A)') ' ERROR: cannot open mesh file "'//TRIM(meshfile)//'".'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      END IF
      READ(11,*,IOSTAT=IOS) M,N
      IF (IOS /= 0) THEN
        WRITE(*,'(A)') ' ERROR: mesh file "'//TRIM(meshfile)//'" is empty or its header is unreadable.'
        WRITE(*,'(A)') '        Expected first line: <format> <ISYM>  (e.g. "2 0" for a full mesh).'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      END IF
      IF ((c.GT.1).AND.(N.NE.Mesh%Isym)) THEN
        WRITE(*,*) ' Error: there is an inconsistency in the mesh files regarding the xOz symmetries'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      ELSE
        Mesh%Isym=N
      END IF
      M = NPT(c)
      N = NFL(c)
      DO i=1,M
        READ(11,*,IOSTAT=IOS) d,(Mesh%X(j,Npoints+i),j=1,3)
        IF (IOS /= 0) THEN
          CALL MESH_READ_ERROR(TRIM(meshfile),'point',i,M,N)
        END IF
        ! tX / tY are the in-plane translation of Mesh.cal line 3.  They are
        ! always zero on this path - the preProcessor reads Nemoh.cal and the
        ! .dat file only - and are kept for the mesh.exe geometry path.
        Mesh%X(1,Npoints+i)=Mesh%X(1,Npoints+i)+tX
        Mesh%X(2,Npoints+i)=Mesh%X(2,Npoints+i)+tY
      END DO
      READ(11,*)
      DO i=1,N
        ! A panel record is four node numbers.  Several converters (AQWA, and
        ! Nemoh's own five-column export) put the panel number in FRONT of the
        ! four nodes.  A list-directed read silently takes that number as the
        ! first node and shifts the whole quad, which still "reads": the run
        ! continues with a mesh nobody asked for, the divergence-test volume
        ! comes out NaN and every normal seems to point backwards.  The column
        ! count is the only place where this is still visible.
        READ(11,'(A)',IOSTAT=IOS) pline
        IF (IOS /= 0) THEN
          CALL MESH_READ_ERROR(TRIM(meshfile),'panel',i,M,N)
        END IF
        DO j=1,LEN_TRIM(pline)
          IF (pline(j:j)=='!') THEN
            pline(j:) = ' '
            EXIT
          END IF
        END DO
        IF (COUNT_TOKENS(pline) > 4) THEN
          WRITE(*,'(A,A,A,I0,A)') ' ERROR: mesh file "',TRIM(meshfile),'": panel line ',i, &
               ' carries more than four numbers.'
          WRITE(*,'(A)') '        line: ['//TRIM(ADJUSTL(pline))//']'
          WRITE(*,'(A)') '        A panel record is exactly four node numbers: n1 n2 n3 n4'
          WRITE(*,'(A)') '        Files exported with a panel number in the first column (AQWA'
          WRITE(*,'(A)') '        style, "12  n1 n2 n3 n4") are read with that number as the'
          WRITE(*,'(A)') '        first node, which shifts every quad: the mesh still loads, the'
          WRITE(*,'(A)') '        hydrostatics come out NaN and the result is silently wrong.'
          WRITE(*,'(A)') '        Remove the leading column and rerun.'
          CALL FLUSH(6)   ! stdout first: the message above must not be lost
          ERROR STOP 1
        END IF
        READ(pline,*,IOSTAT=IOS) (Mesh%P(j,Npanels+i),j=1,4)
        IF (IOS /= 0) THEN
          CALL MESH_READ_ERROR(TRIM(meshfile),'panel',i,M,N)
        END IF
        DO j=1,4
          Mesh%P(j,Npanels+i)=Mesh%P(j,Npanels+i)+Npoints
        END DO
        Mesh%cPanel(Npanels+i)=c
      END DO
      CLOSE(11)
      Npoints=Npoints+M
      Npanels=Npanels+N
      mesh%LastPanel(c)=Npanels
    END DO
    DEALLOCATE(NPT,NFL)
!       Perform additional calculations (normal vectors, areas, ...)
        DO i=1,Mesh%Npanels
!           Surface of panel, centre and normal vector
           ! DO j=1,3
           !     U(j)=Mesh%X(j,Mesh%P(2,i))-Mesh%X(j,Mesh%P(1,i))
           !     V(j)=Mesh%X(j,Mesh%P(4,i))-Mesh%X(j,Mesh%P(2,i))
           ! END DO
            ! Area of 1-2-4 triangle
            U(:) = Mesh%X(:,Mesh%P(2,i))-Mesh%X(:,Mesh%P(1,i))
            V(:) = Mesh%X(:,Mesh%P(4,i))-Mesh%X(:,Mesh%P(2,i))

            CALL CrossProduct(U,V,W1)
            A1=0.5*calNorme(W1)

           ! DO j=1,3
           !     U(j)=Mesh%X(j,Mesh%P(4,i))-Mesh%X(j,Mesh%P(3,i))
           !     V(j)=Mesh%X(j,Mesh%P(2,i))-Mesh%X(j,Mesh%P(3,i))
           ! END DO

            ! Area of 2-3-4 triangle
            U(:) = Mesh%X(:,Mesh%P(4,i))-Mesh%X(:,Mesh%P(3,i))
            V(:) = Mesh%X(:,Mesh%P(2,i))-Mesh%X(:,Mesh%P(3,i))

            CALL CrossProduct(U,V,W2)
            A2=0.5*calNorme(W2)

            ! Total area
            Mesh%A(i)=A1+A2
            IF (Mesh%A(i).LT.1.0E-07) THEN
                WRITE(*,'(A,I6,A,E14.7)') 'Error: surface of panel ',i,' is too small (',Mesh%A(i),')'
                CALL FLUSH(6)   ! stdout first: the message above must not be lost
                ERROR STOP 1
            END IF
           ! DO j=1,3
           !     Mesh%XM(j,i)=1./3*(Mesh%X(j,Mesh%P(1,i))+Mesh%X(j,Mesh%P(2,i))+Mesh%X(j,Mesh%P(4,i)))*A1/Mesh%A(i)+1./3*(Mesh%X(j,Mesh%P(2,i))+Mesh%X(j,Mesh%P(3,i))+Mesh%X(j,Mesh%P(4,i)))*A2/Mesh%A(i)
           ! END DO
           ! U=W1+W2
           ! DO j=1,3
           !     Mesh%N(j,i)=U(j)/calNorme(U)
           ! END DO
           ! Center of mass
           Mesh%XM(:,i) =  &
                (Mesh%X(:,Mesh%P(1,i))+Mesh%X(:,Mesh%P(2,i))+Mesh%X(:,Mesh%P(4,i)))/3*A1/Mesh%A(i) + &
                (Mesh%X(:,Mesh%P(2,i))+Mesh%X(:,Mesh%P(3,i))+Mesh%X(:,Mesh%P(4,i)))/3*A2/Mesh%A(i)

           ! Normal vector
           U = W1 + W2
           Mesh%N(:,i) = U(:)/calNorme(U)

        END DO

!       Export mesh
        CALL ENSURE_DIR(TRIM(WD)//'/mesh')
        OPEN(10,FILE=TRIM(WD)//'/mesh/L12.dat')
        WRITE(10,'(I3,X,I3)') 2,Mesh%Isym
        DO i=1,Mesh%Npoints
            WRITE(10,'(I6,3(X,E14.7))') i,(Mesh%X(j,i),j=1,3)
        END DO
        WRITE(10,'(I6,3(X,E14.7))') 0,0.,0.,0.
        DO i=1,Mesh%Npanels
            WRITE(10,'(4(X,I6))') (Mesh%P(j,i),j=1,4)
        END DO
        WRITE(10,'(4(X,I6))') 0,0,0,0
        CLOSE(10)
        OPEN(10,FILE=TRIM(WD)//'/mesh/L10.dat')
        WRITE(10,*)
        WRITE(10,'(4(X,I6))') Mesh%Isym,Mesh%Npoints,Mesh%Npanels,Mesh%Nbodies
        DO i=1,Mesh%Npanels
            WRITE(10,'(I5,7(X,E14.7))') Mesh%cPanel(i),(Mesh%XM(j,i),j=1,3),(Mesh%N(j,i),j=1,3),Mesh%A(i)
        END DO
        WRITE(10,*) 0
        CLOSE(10)

        OPEN(10,file=TRIM(WD)//'/mesh/Mesh.tec')
        WRITE(10,'(A)') 'VARIABLES="X" "Y" "Z" "NX" "NY" "NZ" "A"'
	    WRITE(10,*) 'ZONE N=',Mesh%Npoints,', E=',Mesh%Npanels,' , F=FEPOINT,ET=QUADRILATERAL'
	    DO i=1,Mesh%Npoints
		    WRITE(10,'(7(2X,E14.7))') (Mesh%X(j,i),j=1,3),0.0,0.0,0.0,0.
	    END DO
	    DO i=1,Mesh%Npanels
		    WRITE(10,'(I6,3(2X,I6))') (Mesh%P(j,i),j=1,4)
	    END DO
	    WRITE(10,*) 'ZONE t="normales", F=POINT, I=',Mesh%Npanels
	    DO i=1,Mesh%Npanels
		    WRITE(10,'(7(2X,E14.7))') (Mesh%XM(j,i),j=1,3),(Mesh%N(j,i),j=1,3),Mesh%A(i)
	    END DO
	    CLOSE(10)
            CALL ENSURE_DIR(TRIM(WD)//'/results')
        END SUBROUTINE ReadTMesh
!       ---
        SUBROUTINE DeleteTMesh(Mesh)
        IMPLICIT NONE
        TYPE(TMesh) :: Mesh
        DEALLOCATE(Mesh%X,Mesh%N,Mesh%P,Mesh%XM,Mesh%A,Mesh%cPanel,Mesh%LastPanel,Mesh%CG)
        END SUBROUTINE DeleteTMesh
!       ---
!   A mis-declared point/panel count in Nemoh.cal used to surface as a raw
!   libgfortran "Bad integer for item 2 in list input" plus a backtrace.  This
!   turns it into a message that names the actual cause.
        SUBROUTINE MESH_READ_ERROR(NAME,WHAT,I,M,N)
        CHARACTER(LEN=*), INTENT(IN) :: NAME,WHAT
        INTEGER, INTENT(IN) :: I,M,N
        WRITE(*,'(A)')          ' ERROR: mesh file "'//TRIM(NAME)//'" is truncated or misaligned.'
        WRITE(*,'(A,I0,A,I0,A)') '        The record scan found ',M,' points and ',N,' panels,'
        WRITE(*,'(A,A,A,I0,A)') '        but reading ',TRIM(WHAT),' #',I,' failed (data exhausted or misaligned).'
        WRITE(*,'(A)')          '        Check the ISYM value on the first line of the mesh file: a full'
        WRITE(*,'(A)')          '        (unhalved) mesh needs ISYM=0, a half mesh ISYM=1.'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
        END SUBROUTINE MESH_READ_ERROR
!       ---
!   Count the points and panels of a Nemoh mesh file without loading it.
!
!   A .dat mesh is
!
!         2  1                     <- format version, ISYM
!         <n> x y z                 <- one line per point, n = 1,2,3,...
!         0 0 0 0                   <- end of the point block
!         <a> <b> <c> <d>           <- one line per panel
!         0 0 0 0                   <- end of the panel block
!
!   so the number of records is obtained by reading until the line whose first
!   integer is 0.  This is what makes the counts in Nemoh.cal unnecessary: the
!   file describes itself and a wrong counts line can no longer shift the
!   connectivity.
        SUBROUTINE COUNT_MESH_FILE(FNAME, IVER, ISYM, NP, NF, IBODY)
        CHARACTER(LEN=*), INTENT(IN)  :: FNAME
        INTEGER,          INTENT(OUT) :: IVER, ISYM, NP, NF
        INTEGER,          INTENT(IN)  :: IBODY

        CHARACTER(LEN=1024) :: line
        INTEGER :: u, ios, idx, ios2, k

        IVER = 0
        ISYM = 0
        NP   = 0
        NF   = 0

        OPEN(NEWUNIT=u, FILE=TRIM(FNAME), ACTION='READ', IOSTAT=ios)
        IF (ios /= 0) THEN
          WRITE(*,'(A,I0,A)') ' ERROR: cannot open the mesh file of body ', IBODY, &
                              ': '//TRIM(FNAME)
          CALL FLUSH(6)   ! stdout first: the message above must not be lost
          ERROR STOP 1
        END IF

        READ(u,'(A)',IOSTAT=ios) line
        IF (ios /= 0) THEN
          WRITE(*,'(A)') ' ERROR: mesh file "'//TRIM(FNAME)//'" is empty.'
          CALL FLUSH(6)   ! stdout first: the message above must not be lost
          ERROR STOP 1
        END IF
        READ(line,*,IOSTAT=ios2) IVER, ISYM
        IF (ios2 /= 0) THEN
          WRITE(*,'(A)') ' ERROR: the first line of "'//TRIM(FNAME)//'" must be "<format> <ISYM>".'
          CALL FLUSH(6)   ! stdout first: the message above must not be lost
          ERROR STOP 1
        END IF
        IF ((ISYM /= 0) .AND. (ISYM /= 1)) THEN
          WRITE(*,'(A,I0)') ' ERROR: ISYM on the first line of "'//TRIM(FNAME)//'" is ', ISYM
          WRITE(*,'(A)')    '        expected 0 (full mesh) or 1 (halved about the xOz plane).'
          CALL FLUSH(6)   ! stdout first: the message above must not be lost
          ERROR STOP 1
        END IF

        ! ---- point block ---------------------------------------------------
        DO k=1,100000000
          READ(u,'(A)',IOSTAT=ios) line
          IF (ios /= 0) EXIT
          READ(line,*,IOSTAT=ios2) idx
          IF (ios2 /= 0) CYCLE
          IF (idx == 0) EXIT
          NP = NP + 1
        END DO

        ! ---- panel block (the record just read was the separator) -----------
        DO k=1,100000000
          READ(u,'(A)',IOSTAT=ios) line
          IF (ios /= 0) EXIT
          READ(line,*,IOSTAT=ios2) idx
          IF (ios2 /= 0) CYCLE
          IF (idx == 0) EXIT
          NF = NF + 1
        END DO
        CLOSE(u)

        IF ((NP < 1) .OR. (NF < 1)) THEN
          WRITE(*,'(A,I0,A,I0)') ' ERROR: "'//TRIM(FNAME)//'" holds ', NP, &
               ' points and ', NF, ' panels.'
          WRITE(*,'(A)') '        Expected "<format> <ISYM>", the point block, a "0 0 0 0"'
          WRITE(*,'(A)') '        separator, the panel block and a closing "0 0 0 0".'
          CALL FLUSH(6)   ! stdout first: the message above must not be lost
          ERROR STOP 1
        END IF

        ! No echo here: the point/panel counts are reported once, by the caller,
        ! in the "Case" section.  ReadTMesh is also called by the hydrostatic
        ! stage, so printing here showed the same line twice per run.

        END SUBROUTINE COUNT_MESH_FILE
!       ---
!   Nothing used to check the normal vectors.  A panel whose four nodes are
!   wound the other way gets n -> -n, so n.v flips sign and the contribution of
!   that patch to the radiation/diffraction force (and to the FK force, which
!   uses n through NDS) comes out with the wrong sign.  The failure is silent:
!   no crash, no message, just a plausible-looking force that is a few percent
!   off.  Two cheap checks are done here:
!
!     * closed-volume test:  (1/3) * sum( x_c . n * A ) equals the enclosed
!       volume when the mesh is closed and every normal points outwards.  A
!       z=0 lid panel contributes nothing (x_c . n = -z_c = 0), so the check
!       works for lid-extended meshes too.  A non-positive result means the
!       orientation is globally inverted, or the mesh is not closed.
!     * local test: share of panels whose normal points back towards the
!       centroid of their own body.
!
!   Both are warnings rather than errors: a legitimately concave hull (twin
!   pontoons, a notch, a moonpool) has panels that do point inwards relative to
!   the body centroid, and an open-bottom mesh is legal in some workflows.
        SUBROUTINE CHECK_NORMALS(Mesh)
        TYPE(TMesh), INTENT(IN) :: Mesh
        INTEGER :: b, i, nb, nbad, ntot, nbad_all
        REAL :: CEN(3), VOL
        REAL, ALLOCATABLE :: CSUM(:,:)
        INTEGER, ALLOCATABLE :: NPB(:)
        CHARACTER(LEN=160) :: msg

        nb = MAX(Mesh%Nbodies,1)
        ALLOCATE(CSUM(3,nb), NPB(nb))
        CSUM = 0.
        NPB  = 0
        DO i=1,Mesh%Npanels
            b = MIN(MAX(Mesh%cPanel(i),1),nb)
            CSUM(:,b) = CSUM(:,b) + Mesh%XM(:,i)
            NPB(b)    = NPB(b) + 1
        END DO

        nbad_all = 0
        DO b=1,nb
            IF (NPB(b) == 0) CYCLE
            CEN = CSUM(:,b)/NPB(b)
            nbad = 0
            VOL  = 0.
            DO i=1,Mesh%Npanels
                IF (MIN(MAX(Mesh%cPanel(i),1),nb) /= b) CYCLE
                IF (SUM(Mesh%N(:,i)*(Mesh%XM(:,i)-CEN)) < 0.) nbad = nbad + 1
                VOL = VOL + SUM(Mesh%XM(:,i)*Mesh%N(:,i))*Mesh%A(i)
            END DO
            VOL = VOL/3.
            nbad_all = nbad_all + nbad

            IF (VOL.LE.0.) THEN
                WRITE(msg,'(A,I0,A,ES11.4,A)') 'body ',b,                         &
                     ' closes a non-positive divergence-test volume (',VOL,' m^3)'
                CALL REPORT_TAG('warn', TRIM(msg))
                CALL REPORT_ITEM('normals globally reversed, or the mesh is not closed')
                CALL REPORT_ITEM('a closed outward mesh gives +V, or V/2 for a symmetry half')
            ELSE IF (nbad > 0) THEN
                ntot = NPB(b)
                ! Report the count as soon as any panel is suspicious, but keep the
                ! "this is probably fine" wording for the concave-hull cases: the
                ! threshold used to hide anything below 10 %, which silently
                ! dropped a few genuinely inverted panels.
                WRITE(msg,'(A,I0,A,I0,A,I0,A)') 'body ',b,': ',nbad,' of ',ntot, &
                     ' panel normals point back to the body centroid'
                CALL REPORT_TAG('warn', TRIM(msg))
                IF (REAL(nbad)/REAL(ntot) > 0.10) THEN
                    CALL REPORT_ITEM('expected on a concave hull; on a convex one those panels are')
                    CALL REPORT_ITEM('wound the wrong way (n -> -n), so their force has the wrong sign')
                ELSE
                    CALL REPORT_ITEM('few panels: usually a concave detail, check the winding if unexpected')
                END IF
                WRITE(msg,'(A,ES11.4,A)') 'divergence-test volume ',VOL,' m^3'
                CALL REPORT_ITEM(TRIM(msg))
            END IF
        END DO

        IF (nbad_all == 0) THEN
            WRITE(msg,'(A,I0,A)') 'all ',Mesh%Npanels,' panel normals point outward, volume closes positive'
            CALL REPORT_TAG('  ok', TRIM(msg))
        END IF

        DEALLOCATE(CSUM,NPB)
        END SUBROUTINE CHECK_NORMALS
!       ---
!   Three topology defects that CHECK_NORMALS cannot see, all of them measured
!   to finish with exit code 0 and a wrong answer (300-panel reference cylinder,
!   one defect at a time):
!
!     1. two panels with the same collocation point -> two nearly identical rows
!        in the influence matrix.  Displacement +6 %, diagonal heave added mass
!        +7 %, but the surge-heave coupling 1.8e-5 -> 0.91, i.e. x5000.  Both
!        tests in CHECK_NORMALS stay quiet: the volume grows and the normals do
!        point outwards.
!     2. a self-intersecting ("bowtie") quad: the area and the normal are still
!        plausible, every added mass comes out NaN.
!     3. a node above the free surface: legal for the hydrostatic stage (which
!        clips at z = 0), but the solver evaluates the Green function there and
!        every added mass comes out NaN.
!
!   1 and 2 abort - no legitimate mesh has either.  3 warns, because a mesh
!   that extends above the waterline is valid input for the hydrostatics and
!   only the BEM stage minds.
        SUBROUTINE CHECK_GEOMETRY(Mesh)
        TYPE(TMesh), INTENT(IN) :: Mesh
        INTEGER :: i, k, slot, ntab, mask, other
        INTEGER, ALLOCATABLE :: tab(:)
        INTEGER(8) :: key
        REAL :: tol, zmax, dmax, dmin, D(4)
        REAL, DIMENSION(3) :: V1, V2, W
        CHARACTER(LEN=200) :: msg

        ! --- 1. coincident collocation points ---------------------------------
        ! Open addressing on a table twice the panel count; the key is a hash of
        ! the coordinates rounded to 1 um, so exactly coincident points always
        ! land in the same bucket.  O(N) instead of the O(N^2) of a pair loop.
        ntab = 1
        DO WHILE (ntab < 2*Mesh%Npanels)
          ntab = 2*ntab
        END DO
        mask = ntab - 1
        ALLOCATE(tab(ntab))
        tab  = 0
        tol  = 1.0E-6*(1.0 + MAXVAL(ABS(Mesh%XM(1,:))))

        DO i=1,Mesh%Npanels
          key  = POINT_KEY(Mesh%XM(:,i))
          slot = INT(IAND(key, INT(mask,8))) + 1
          DO WHILE (tab(slot) /= 0)
            other = tab(slot)
            IF (SAME_POINT(Mesh%XM(:,other), Mesh%XM(:,i), tol)) THEN
              WRITE(msg,'(A,I0,A,I0,A)') 'panels ',other,' and ',i,     &
                   ' have the same collocation point'
              CALL REPORT_TAG(' err', TRIM(msg))
              WRITE(msg,'(A,3F10.4,A)') '     at (', Mesh%XM(:,i), ') m'
              CALL REPORT_LINE(TRIM(msg))
              CALL REPORT_LINE('     two coincident panels give two nearly identical rows in the')
              CALL REPORT_LINE('     influence matrix: the diagonal looks almost unchanged while the')
              CALL REPORT_LINE('     coupling terms are off by orders of magnitude, so no later check')
              CALL REPORT_LINE('     will catch it.  Remove the duplicate panel from the mesh file.')
              CALL FLUSH(OUTPUT_UNIT)
              ERROR STOP 1
            END IF
            slot = MOD(slot, ntab) + 1
          END DO
          tab(slot) = i
        END DO
        DEALLOCATE(tab)

        ! --- 2. self-intersecting quads ---------------------------------------
        ! Walking the four corners, the cross product of two consecutive edges
        ! must keep pointing along the panel normal.  A bowtie flips the sign at
        ! the crossing.  The tolerance is relative to the largest of the four
        ! values so that a thin (but valid) panel is not flagged.
        DO i=1,Mesh%Npanels
          DO k=1,4
            V1 = Mesh%X(:,Mesh%P(MOD(k,4)+1,i))   - Mesh%X(:,Mesh%P(k,i))
            V2 = Mesh%X(:,Mesh%P(MOD(k+1,4)+1,i)) - Mesh%X(:,Mesh%P(MOD(k,4)+1,i))
            CALL CrossProduct(V1, V2, W)
            D(k) = SUM(W*Mesh%N(:,i))
          END DO
          dmax = MAXVAL(ABS(D))
          IF (dmax <= 0.) CYCLE
          dmin = MINVAL(D)
          IF ((dmin < -1.0E-6*dmax) .AND. (MAXVAL(D) > 1.0E-6*dmax)) THEN
            WRITE(msg,'(A,I0,A)') 'panel ',i,' is self-intersecting (bowtie)'
            CALL REPORT_TAG(' err', TRIM(msg))
            WRITE(msg,'(A,4I8)') '     corner nodes: ', (Mesh%P(k,i),k=1,4)
            CALL REPORT_LINE(TRIM(msg))
            CALL REPORT_LINE('     the four nodes must be given in the order they are walked')
            CALL REPORT_LINE('     around the panel, e.g. 1 2 13 12 - not 1 13 2 12.')
            CALL REPORT_LINE('     A bowtie keeps a plausible area and normal and makes every')
            CALL REPORT_LINE('     added mass NaN, so nothing downstream catches it.')
            CALL FLUSH(OUTPUT_UNIT)
            ERROR STOP 1
          END IF
        END DO

        ! --- 3. nodes above the free surface ----------------------------------
        zmax = MAXVAL(Mesh%X(3,:))
        IF (zmax > 1.0E-6) THEN
          k = MAXLOC(Mesh%X(3,:), 1)
          WRITE(msg,'(A,I0,A,F9.4,A)') 'node ',k,' is ',zmax,' m above the free surface'
          CALL REPORT_TAG('warn', TRIM(msg))
          CALL REPORT_LINE('     hydrostatics clip panels at z = 0, but the BEM solver evaluates')
          CALL REPORT_LINE('     the Green function at every collocation point above it, which is')
          CALL REPORT_LINE('     invalid: expect NaN in the added mass/damping database.')
          CALL REPORT_LINE('     Meshes of the wetted surface only are expected.')
        END IF

        END SUBROUTINE CHECK_GEOMETRY
!       ---
!   Hash of a point rounded to 1 um.  Only used to find candidates: the actual
!   comparison is done by SAME_POINT with a tolerance, so a bucket collision
!   costs nothing and an exact duplicate always lands in the same bucket.
  INTEGER(8) FUNCTION POINT_KEY(X)
    REAL, INTENT(IN) :: X(3)
    INTEGER(8) :: a, b, c
    ! 8-byte NINT: a 32-bit one would overflow on a coordinate beyond 2147 m.
    a = NINT(REAL(X(1),8)*1.0E6_8, 8)
    b = NINT(REAL(X(2),8)*1.0E6_8, 8)
    c = NINT(REAL(X(3),8)*1.0E6_8, 8)
    POINT_KEY = IEOR(IEOR(a*73856093_8, b*19349663_8), c*83492791_8)
  END FUNCTION POINT_KEY
!       ---
  INTEGER FUNCTION COUNT_TOKENS(S)
    ! Number of blank/tab separated words in a record.  Used only to notice a
    ! panel line that carries more numbers than the four nodes it must have.
    CHARACTER(LEN=*), INTENT(IN) :: S
    INTEGER :: K, C
    LOGICAL :: IN_TOK
    COUNT_TOKENS = 0
    IN_TOK = .FALSE.
    DO K=1,LEN_TRIM(S)
      C = IACHAR(S(K:K))
      IF ((C == 32) .OR. (C == 9)) THEN
        IN_TOK = .FALSE.
      ELSE IF (.NOT. IN_TOK) THEN
        IN_TOK = .TRUE.
        COUNT_TOKENS = COUNT_TOKENS + 1
      END IF
    END DO
  END FUNCTION COUNT_TOKENS
!       ---
  LOGICAL FUNCTION SAME_POINT(A, B, TOL)
    REAL, INTENT(IN) :: A(3), B(3), TOL
    SAME_POINT = (ABS(A(1)-B(1)) <= TOL) .AND. (ABS(A(2)-B(2)) <= TOL)   &
           .AND. (ABS(A(3)-B(3)) <= TOL)
  END FUNCTION SAME_POINT
!       ---
    END MODULE MMeshPre
!   ---
SUBROUTINE CrossProduct(U,V,W)
  IMPLICIT NONE
  REAL,DIMENSION(3) :: U,V,W
  W(1)=U(2)*V(3)-U(3)*V(2)
  W(2)=U(3)*V(1)-U(1)*V(3)
  W(3)=U(1)*V(2)-U(2)*V(1)
END SUBROUTINE
!   ---
REAL FUNCTION calNorme(W)
  IMPLICIT NONE
  REAL,DIMENSION(3) :: W
  calNorme=SQRT(W(1)*W(1)+W(2)*W(2)+W(3)*W(3))
END FUNCTION
