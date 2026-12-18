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
!     - Waterline preprocessing (CLIP_WATERLINE): panels above z = 0 are
!       removed and panels crossing the waterline are cut at z = 0, so a
!       mesh that includes topsides or a deck can be used directly.  Only
!       the wetted surface is written to mesh/L10.dat and mesh/L12.dat and
!       every later stage works on that mesh.  A mesh already below z = 0
!       is left untouched (byte-identical output).  Planar panels sitting on
!       z = 0 (the waterplane lid used for irregular-frequency removal) are
!       kept untouched and pinned to exactly z = 0, so the downstream
!       XM(3) < 0 wet / lid split still recognises them as lid panels;
!       a clip point that lands on an existing z = 0 node (the lid
!       boundary) reuses that node instead of leaving a duplicate.
!       Nodes within 1e-6*scale of the plane are snapped to z = 0.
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

  ! Waterline preprocessing summary, filled by CLIP_WATERLINE and printed once
  ! by RUN_PRE in section 2 (model check).
  LOGICAL, SAVE :: WL_CLIPPED = .FALSE.
  INTEGER, SAVE :: WL_NPTS_OLD = 0, WL_NPTS_NEW = 0
  INTEGER, SAVE :: WL_NPAN_OLD = 0, WL_NPAN_NEW = 0
  INTEGER, SAVE :: WL_NPAN_REMOVED = 0, WL_NPAN_CLIPPED = 0, WL_NPAN_LID = 0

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
        CALL COMPUTE_MESH_GEOMETRY(Mesh)
!       Waterline preprocessing: everything above z = 0 is removed, panels
!       crossing the waterline are cut at z = 0.  No-op when the mesh is
!       already below the waterline.
        CALL CLIP_WATERLINE(Mesh)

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
!   Panel geometry: area (two triangle split), centre of mass and normal.
!   Kept in one place so the original read and the waterline clip produce
!   the same numbers for the same panel.
        SUBROUTINE COMPUTE_MESH_GEOMETRY(Mesh)
        TYPE(TMesh), INTENT(INOUT) :: Mesh
        INTEGER :: i
        REAL :: A1,A2
        REAL, DIMENSION(3) :: U,V,W1,W2
        DO i=1,Mesh%Npanels
            ! Area of 1-2-4 triangle
            U(:) = Mesh%X(:,Mesh%P(2,i))-Mesh%X(:,Mesh%P(1,i))
            V(:) = Mesh%X(:,Mesh%P(4,i))-Mesh%X(:,Mesh%P(2,i))
            CALL CrossProduct(U,V,W1)
            A1=0.5*calNorme(W1)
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
            ! Center of mass
            Mesh%XM(:,i) =  &
                 (Mesh%X(:,Mesh%P(1,i))+Mesh%X(:,Mesh%P(2,i))+Mesh%X(:,Mesh%P(4,i)))/3*A1/Mesh%A(i) + &
                 (Mesh%X(:,Mesh%P(2,i))+Mesh%X(:,Mesh%P(3,i))+Mesh%X(:,Mesh%P(4,i)))/3*A2/Mesh%A(i)
            ! Normal vector
            U = W1 + W2
            Mesh%N(:,i) = U(:)/calNorme(U)
        END DO
        END SUBROUTINE COMPUTE_MESH_GEOMETRY
!       ---
!   Waterline preprocessing (core1.01.2).
!
!   A hull mesh exported from a CAD system usually carries the topsides and
!   the deck as well.  The BEM solver needs the wetted surface only: a
!   collocation point above z = 0 makes the Green function invalid (NaN in
!   the added mass) and a dry panel adds a row that is not part of the
!   boundary-value problem.  Until now the user had to cut the mesh in
!   another tool before preProc would accept it.
!
!   This routine cuts the body mesh at the plane z = 0:
!     - panels completely below the waterline are kept unchanged;
!     - panels completely above the waterline are dropped;
!     - panels crossing the waterline are clipped (Sutherland-Hodgman) and
!       emitted as one or two panels below z = 0: a quad stays a quad, a
!       triangle is written with its first node repeated (the convention the
!       rest of the code already handles), a pentagon becomes quad+triangle.
!       Intersection points are shared between neighbouring panels by an
!       edge key, so the cut line is topologically closed.
!
!   A node in the numerical band |z| <= 1e-6*scale is snapped to z = 0
!   rather than counted as dry, which avoids zero-area slivers on meshes
!   whose waterline vertices are rounded by the exporter.
!
!   Planar panels lying on z = 0 are the waterplane lid of an
!   irregular-frequency-removal mesh.  They are kept untouched and their
!   nodes are pinned to exactly z = 0, so the rest of the chain still sees
!   them as lid panels: the wet / lid split everywhere is XM(3) < 0, and a
!   lid panel must stay at XM(3) = 0, not drift to a small negative value.
!   When the hull has a node ring on z = 0 the kept panels already share it
!   with the lid.  When it does not, an intersection point that coincides
!   with an existing z = 0 node (the lid boundary) reuses that node instead
!   of creating a coincident duplicate, so the clipped hull still meets the
!   lid on shared nodes.
!
!   The input file is not touched.  The clipped mesh replaces the arrays in
!   Mesh, so every consumer in this stage (hydrostatics, body conditions,
!   FK forces) and the mesh/L10.dat + mesh/L12.dat exported for solver,
!   QTF and post-processing all see the wetted surface only.
!
!   If the mesh has no node above z = 0 (the previous requirement) the
!   routine returns immediately and the output is byte-identical.
        SUBROUTINE CLIP_WATERLINE(Mesh)
        TYPE(TMesh), INTENT(INOUT) :: Mesh
        INTEGER :: i, k, m
        INTEGER :: nnew, nnewp, npan_removed, npan_clipped, npan_lid, ip0
        INTEGER :: maxnew, ncap, ntab, nz0, ztab, nold
        INTEGER :: pidx(4), npoly, n1
        INTEGER :: pold(8)
        INTEGER(8) :: pkey(8), key8
        REAL :: vc(3,4), zz(4), pt(3), pt2(3), pxyz(3,8)
        REAL :: zmax, scale, ztol, t, zcell
        INTEGER, ALLOCATABLE :: map_old(:), Pnew(:,:), Cnew(:), hval(:)
        INTEGER, ALLOCATABLE :: zval(:)
        INTEGER(8), ALLOCATABLE :: zkey(:), hkey(:)
        REAL, ALLOCATABLE :: Xnew(:,:)

        WL_CLIPPED = .FALSE.
        WL_NPTS_OLD = Mesh%Npoints
        WL_NPAN_OLD = Mesh%Npanels
        WL_NPTS_NEW = Mesh%Npoints
        WL_NPAN_NEW = Mesh%Npanels
        WL_NPAN_REMOVED = 0
        WL_NPAN_CLIPPED = 0
        WL_NPAN_LID = 0

        zmax = MAXVAL(Mesh%X(3,1:Mesh%Npoints))
        IF (zmax <= 0.0) RETURN

        scale = MAX(1.0, MAXVAL(ABS(Mesh%X(:,1:Mesh%Npoints))))
        ztol  = 1.0E-6*scale

        maxnew = 2*Mesh%Npanels + 4
        ncap   = Mesh%Npoints + maxnew + 4
        ntab   = 1
        DO WHILE (ntab < 2*maxnew)
          ntab = 2*ntab
        END DO

        ALLOCATE(map_old(Mesh%Npoints), Xnew(3,ncap), Pnew(4,maxnew), &
                 Cnew(maxnew), hkey(ntab), hval(ntab))
        map_old = 0
        hkey = 0
        hval = 0
        Xnew = 0.0
        Pnew = 0
        Cnew = 0
        nnew = 0
        nnewp = 0
        npan_removed = 0
        npan_clipped = 0
        npan_lid = 0

        ! Spatial hash of the original nodes lying on the plane z = 0.  A wash
        ! of the clip that lands on such a node -- typically the boundary of a
        ! planar z = 0 lid used for irregular-frequency removal, when the hull
        ! has no node ring there -- reuses that node instead of leaving two
        ! coincident nodes at the same geometric point.  The cut ring of the
        ! hull then shares its nodes with the lid, exactly like a conforming
        ! lid mesh does.
        zcell = 2.0*ztol
        nz0 = 0
        DO i=1,Mesh%Npoints
          IF (ABS(Mesh%X(3,i)) <= ztol) nz0 = nz0 + 1
        END DO
        ztab = 4
        DO WHILE (ztab < 2*(nz0 + 1))
          ztab = 2*ztab
        END DO
        ALLOCATE(zkey(ztab), zval(ztab))
        zkey = 0
        zval = 0
        DO i=1,Mesh%Npoints
          IF (ABS(Mesh%X(3,i)) <= ztol) CALL INSERT_PLANE_NODE(i)
        END DO

        DO i=1,Mesh%Npanels
          DO k=1,4
            pidx(k) = Mesh%P(k,i)
            vc(:,k) = Mesh%X(:,pidx(k))
            ! Anything within the tolerance band is on the plane: a planar
            ! waterplane lid is what an irregular-frequency mesh carries, and
            ! a node that rounding put at z = -1e-9 must not turn a lid panel
            ! into a wet panel (the downstream test is XM(3) < 0).
            IF (ABS(vc(3,k)) <= ztol) vc(3,k) = 0.0
            zz(k) = vc(3,k)
          END DO

          IF (MAXVAL(zz) <= 0.0) THEN
            ! entirely at or below the waterline: keep as it is
            nnewp = nnewp + 1
            IF (MAXVAL(ABS(zz)) == 0.0) npan_lid = npan_lid + 1
            DO k=1,4
              CALL GET_OLD(pidx(k), n1)
              Pnew(k,nnewp) = n1
            END DO
            Cnew(nnewp) = Mesh%cPanel(i)
            CYCLE
          END IF

          IF (MINVAL(zz) > 0.0) THEN
            ! entirely above the waterline: drop
            npan_removed = npan_removed + 1
            CYCLE
          END IF

          ! --- Sutherland-Hodgman clip against z <= 0 ----------------------
          ip0 = nnewp
          npoly = 0
          DO k=1,4
            m = MOD(k,4) + 1
            IF (zz(k) <= 0.0) CALL ADD_VERTEX(pidx(k), 0_8, vc(:,k))
            IF ((zz(k) <= 0.0) .NEQV. (zz(m) <= 0.0)) THEN
              t = zz(k)/(zz(k) - zz(m))
              IF ((t > 0.0) .AND. (t < 1.0)) THEN
                pt = vc(:,k) + t*(vc(:,m) - vc(:,k))
                pt(3) = 0.0
                key8 = EDGE_KEY(pidx(k), pidx(m), Mesh%Npoints)
                CALL FIND_PLANE_NODE(pt(1), pt(2), nold)
                IF (nold > 0) THEN
                  pt2 = Mesh%X(:,nold)
                  pt2(3) = 0.0
                  CALL ADD_VERTEX(nold, 0_8, pt2)
                ELSE
                  CALL ADD_VERTEX(0, key8, pt)
                END IF
              END IF
            END IF
          END DO
          ! the closing vertex may repeat the opening one on degenerate quads
          IF (npoly > 1) THEN
            IF ((pold(1) > 0) .AND. (pold(npoly) == pold(1))) npoly = npoly - 1
            IF ((pold(1) == 0) .AND. (pold(npoly) == 0) .AND. (pkey(npoly) == pkey(1))) &
                 npoly = npoly - 1
          END IF
          IF (npoly < 3) THEN
            npan_removed = npan_removed + 1
            CYCLE
          END IF

          IF (npoly == 3) THEN
            CALL EMIT_PANEL(1, 2, 3, 1)
          ELSE IF (npoly == 4) THEN
            CALL EMIT_PANEL(1, 2, 3, 4)
          ELSE
            CALL EMIT_PANEL(1, 2, 3, 4)
            DO m=4,npoly-1
              CALL EMIT_PANEL(1, m, m+1, 1)
            END DO
          END IF
          IF (nnewp > ip0) THEN
            npan_clipped = npan_clipped + 1
          ELSE
            npan_removed = npan_removed + 1
          END IF
        END DO

        IF (nnewp == 0) THEN
          WRITE(*,'(A)') ' ERROR: the mesh has no panel at or below the waterline z = 0.'
          WRITE(*,'(A)') '        Nothing would be left to solve after the waterline clip.'
          CALL FLUSH(6)
          ERROR STOP 1
        END IF

        DEALLOCATE(Mesh%X, Mesh%P, Mesh%cPanel, Mesh%N, Mesh%XM, Mesh%A)
        Mesh%Npoints = nnew
        Mesh%Npanels = nnewp
        ALLOCATE(Mesh%X(3,nnew), Mesh%P(4,nnewp), Mesh%cPanel(nnewp), &
                 Mesh%N(3,nnewp), Mesh%XM(3,nnewp), Mesh%A(nnewp))
        Mesh%X(:,1:nnew) = Xnew(:,1:nnew)
        Mesh%P(:,1:nnewp) = Pnew(:,1:nnewp)
        Mesh%cPanel(1:nnewp) = Cnew(1:nnewp)
        Mesh%N = 0.0
        Mesh%XM = 0.0
        Mesh%A = 0.0
        Mesh%LastPanel(:) = 0
        DO i=1,nnewp
          IF ((Mesh%cPanel(i) >= 1) .AND. (Mesh%cPanel(i) <= Mesh%Nbodies)) THEN
            Mesh%LastPanel(Mesh%cPanel(i)) = i
          END IF
        END DO
        CALL COMPUTE_MESH_GEOMETRY(Mesh)

        WL_CLIPPED = .TRUE.
        WL_NPTS_NEW = nnew
        WL_NPAN_NEW = nnewp
        WL_NPAN_REMOVED = npan_removed
        WL_NPAN_CLIPPED = npan_clipped
        WL_NPAN_LID = npan_lid
        DEALLOCATE(map_old, Xnew, Pnew, Cnew, hkey, hval, zkey, zval)

        CONTAINS

        INTEGER(8) FUNCTION XY_KEY(IX, IY)
          INTEGER(8), INTENT(IN) :: IX, IY
          XY_KEY = IEOR(IEOR(IX*73856093_8, IY*19349663_8), 1234567_8) + 1_8
        END FUNCTION XY_KEY

        SUBROUTINE INSERT_PLANE_NODE(old)
          INTEGER, INTENT(IN) :: old
          INTEGER(8) :: kx, ky, kk
          INTEGER :: s
          kx = INT(FLOOR(REAL(Mesh%X(1,old)/zcell, 8), 8), 8)
          ky = INT(FLOOR(REAL(Mesh%X(2,old)/zcell, 8), 8), 8)
          kk = XY_KEY(kx, ky)
          s = INT(IAND(kk, INT(ztab-1,8))) + 1
          DO
            IF (zval(s) == 0) THEN
              zkey(s) = kk
              zval(s) = old
              EXIT
            END IF
            s = MOD(s, ztab) + 1
          END DO
        END SUBROUTINE INSERT_PLANE_NODE

        SUBROUTINE FIND_PLANE_NODE(px, py, old)
          REAL, INTENT(IN) :: px, py
          INTEGER, INTENT(OUT) :: old
          INTEGER :: s, j, dx, dy
          INTEGER(8) :: kk, kx0, ky0
          old = 0
          kx0 = INT(FLOOR(REAL(px/zcell, 8), 8), 8)
          ky0 = INT(FLOOR(REAL(py/zcell, 8), 8), 8)
          DO dx=-1,1
            DO dy=-1,1
              kk = XY_KEY(kx0 + INT(dx,8), ky0 + INT(dy,8))
              s = INT(IAND(kk, INT(ztab-1,8))) + 1
              DO
                IF (zval(s) == 0) EXIT
                IF (zkey(s) == kk) THEN
                  j = zval(s)
                  IF ((ABS(Mesh%X(1,j)-px) <= ztol) .AND. &
                      (ABS(Mesh%X(2,j)-py) <= ztol)) THEN
                    old = j
                    RETURN
                  END IF
                END IF
                s = MOD(s, ztab) + 1
              END DO
            END DO
          END DO
        END SUBROUTINE FIND_PLANE_NODE

        SUBROUTINE ADD_VERTEX(oid, key, ptin)
          INTEGER, INTENT(IN) :: oid
          INTEGER(8), INTENT(IN) :: key
          REAL, INTENT(IN) :: ptin(3)
          IF (npoly >= 8) RETURN
          IF (npoly > 0) THEN
            IF ((oid > 0) .AND. (pold(npoly) == oid)) RETURN
            IF ((oid == 0) .AND. (pold(npoly) == 0) .AND. (pkey(npoly) == key)) RETURN
          END IF
          npoly = npoly + 1
          pold(npoly) = oid
          pkey(npoly) = key
          pxyz(:,npoly) = ptin
        END SUBROUTINE ADD_VERTEX

        SUBROUTINE GET_OLD(old, idx)
          INTEGER, INTENT(IN) :: old
          INTEGER, INTENT(OUT) :: idx
          IF (map_old(old) == 0) THEN
            nnew = nnew + 1
            Xnew(:,nnew) = Mesh%X(:,old)
            IF (ABS(Xnew(3,nnew)) <= ztol) Xnew(3,nnew) = 0.0
            map_old(old) = nnew
          END IF
          idx = map_old(old)
        END SUBROUTINE GET_OLD

        SUBROUTINE GET_NODE(q, idx)
          INTEGER, INTENT(IN) :: q
          INTEGER, INTENT(OUT) :: idx
          INTEGER :: s
          INTEGER(8) :: kk
          IF (pold(q) > 0) THEN
            CALL GET_OLD(pold(q), idx)
          ELSE
            kk = pkey(q)
            s = INT(IAND(kk, INT(ntab-1,8))) + 1
            DO
              IF (hkey(s) == 0_8) THEN
                nnew = nnew + 1
                Xnew(:,nnew) = pxyz(:,q)
                hkey(s) = kk
                hval(s) = nnew
                idx = nnew
                EXIT
              ELSE IF (hkey(s) == kk) THEN
                idx = hval(s)
                EXIT
              END IF
              s = MOD(s, ntab) + 1
            END DO
          END IF
        END SUBROUTINE GET_NODE

        SUBROUTINE EMIT_PANEL(q1, q2, q3, q4)
          INTEGER, INTENT(IN) :: q1, q2, q3, q4
          INTEGER :: nn(4), jj
          REAL :: eu(3), ev(3), ew1(3), ew2(3), ee1, ee2
          eu = pxyz(:,q2) - pxyz(:,q1)
          ev = pxyz(:,q4) - pxyz(:,q2)
          CALL CrossProduct(eu, ev, ew1)
          ee1 = 0.5*calNorme(ew1)
          eu = pxyz(:,q4) - pxyz(:,q3)
          ev = pxyz(:,q2) - pxyz(:,q3)
          CALL CrossProduct(eu, ev, ew2)
          ee2 = 0.5*calNorme(ew2)
          ! slivers produced by a cut through a corner are dropped
          IF (ee1 + ee2 < 1.0E-7) RETURN
          CALL GET_NODE(q1, nn(1))
          CALL GET_NODE(q2, nn(2))
          CALL GET_NODE(q3, nn(3))
          CALL GET_NODE(q4, nn(4))
          nnewp = nnewp + 1
          DO jj=1,4
            Pnew(jj,nnewp) = nn(jj)
          END DO
          Cnew(nnewp) = Mesh%cPanel(i)
        END SUBROUTINE EMIT_PANEL

        END SUBROUTINE CLIP_WATERLINE
!       ---
  INTEGER(8) FUNCTION EDGE_KEY(A, B, NP)
    INTEGER, INTENT(IN) :: A, B, NP
    INTEGER :: LO, HI
    LO = MIN(A,B)
    HI = MAX(A,B)
    EDGE_KEY = INT(LO,8)*INT(NP+1,8) + INT(HI,8)
  END FUNCTION EDGE_KEY
!       ---
  SUBROUTINE REPORT_WATERLINE_CLIP()
    CHARACTER(LEN=160) :: msg
    IF (.NOT. WL_CLIPPED) RETURN
    CALL REPORT_TAG('info', 'mesh extends above z = 0: clipped at the waterline')
    WRITE(msg,'(A,I0,A,I0)') 'nodes  ', WL_NPTS_OLD, ' -> ', WL_NPTS_NEW
    CALL REPORT_ITEM(TRIM(msg))
    WRITE(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'panels ', WL_NPAN_OLD, ' -> ', WL_NPAN_NEW, &
         '  (', WL_NPAN_REMOVED, ' above removed, ', WL_NPAN_CLIPPED, ' cut at z = 0)'
    CALL REPORT_ITEM(TRIM(msg))
    IF (WL_NPAN_LID > 0) THEN
      WRITE(msg,'(A,I0)') 'waterplane panels at z = 0 kept: ', WL_NPAN_LID
      CALL REPORT_ITEM(TRIM(msg))
      CALL REPORT_ITEM('(z = 0 lid, e.g. for irregular-frequency removal)')
    END IF
    CALL REPORT_ITEM('only the surface at or below z = 0 goes to mesh/L10.dat, L12.dat')
    CALL REPORT_ITEM('the input mesh file itself is not modified')
  END SUBROUTINE REPORT_WATERLINE_CLIP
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
