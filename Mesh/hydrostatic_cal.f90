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
!	  - A. Babarit
!   - R Kurnia
!
!--------------------------------------------------------------------------------------
!
!  NEMOH v1.0 - Hydrostatic Calculation - July 2021
!
!--------------------------------------------------------------------------------------
!
!   This stage is no longer a stand-alone executable: it is called by the
!   preProcessor (PROGRAM Main) right after the model check, so one run of
!   preProc.exe performs "model check + hydrostatics / inertia".
!
!   RUN_HYDROSTATIC still writes its own stage banner ("=== [hydrosCal] start"),
!   so logfile.txt keeps one section per stage even though the two stages now
!   live in the same process.
!
!--------------------------------------------------------------------------------------
!
!   MULTI-BODY (v3)
!
!   Up to v2 this stage collapsed the whole mesh into one volume: it produced a
!   single displacement, one buoyancy centre and one 6x6 restoring matrix, which
!   is only meaningful for one body.  It is now applied BODY BY BODY:
!
!     * every body b is extracted from the global mesh (Mesh%cPanel == b),
!       renumbered locally and handed to HYDRO / coque on its own;
!     * the restoring matrix of body b is built about ITS OWN reference point
!       (the point written on the rotational DOF lines of that body in
!       Nemoh.cal, normally its COG - see CG_BODY below);
!     * the per-body 6x6 blocks are assembled into a block-diagonal
!       Nradtot x Nradtot matrix: cross-body hydrostatic coupling is exactly
!       zero (a body only feels its own buoyancy), which is why the assembly is
!       a simple copy and not an interaction integral;
!     * the mass/inertia matrix is block diagonal in the same way, using each
!       body's own displacement and hull inertia.
!
!   The written matrices are indexed by RADIATION CASE, i.e. in exactly the
!   order in which the DOFs are declared body after body in Nemoh.cal, so that
!   postProc can read them without any further mapping.  For the usual
!   "6 standard DOFs per body" case this is the block-diagonal 6N x 6N matrix.
!   A body may declare fewer (or differently ordered) DOFs: each case is
!   matched to one of the six standard DOFs through its direction / axis.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - Now a callable stage (RUN_HYDROSTATIC) called by the
!       preProcessor instead of a separate executable; its banner is
!       kept, so logfile.txt still has one section per stage.
!     - Per-body volume, mass and inertia blocks (BODY_MASS_BLOCK)
!       instead of collapsing the whole mesh into one body.
!     - DOF map (BUILD_DOF_MAP), 6x6 matrix summary, READ_MAT_N /
!       WRITE_MAT_G / LOAD_BASE for the mass matrix files.
!     - Mass / added-damping / added-stiffness input is now PER BODY:
!       "<mesh file of the body>_inertia.dat" with three 6x6 blocks
!       (READ_USER_BLOCKS).  A whole-system file with Nradtot x Nradtot
!       blocks is still accepted for older inputs.
!--------------------------------------------------------------------------------------

MODULE M_HYDROSTATIC

    IMPLICIT NONE
    PRIVATE
    PUBLIC :: RUN_HYDROSTATIC

CONTAINS

    SUBROUTINE RUN_HYDROSTATIC(WD)

    USE MEnvironment
    USE MIdentification
    USE M_DIRECTORY
    USE M_LOG, ONLY: LOG_STAGE, LOG_NAME
    USE M_REPORT, ONLY: REPORT_SECTION, REPORT_KV, REPORT_ITEM, REPORT_TAG, &
                        REPORT_LINE, REPORT_BLANK
    USE MMeshPre
    USE MNemohCal, ONLY: TNemCal, READ_TNEMOHCAL

#ifndef GNUFORT
    USE iflport
#endif

    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: WD   ! model directory (same as ID%ID)
    TYPE(TID) :: ID,DSCRPT              ! Calculation identification data
    TYPE(TMesh) :: Mesh                 ! Mesh data (all bodies)
    TYPE(TEnvironment) :: Environment   ! Environment data
    TYPE(TNemCal) :: Cal                ! Nemoh.cal (body / DOF description)

!   Partie immergee du maillage (one body at a time)
        INTEGER :: NP, NF, NPM, NFM
        INTEGER, ALLOCATABLE :: FACETTE(:,:)
        INTEGER, ALLOCATABLE :: FACETTEM(:,:)
        REAL,    ALLOCATABLE :: X(:),Y(:),Z(:)
        REAL,    ALLOCATABLE :: XM(:),YM(:),ZM(:)
!   Mapping global mesh -> local (per body) numbering
        INTEGER, ALLOCATABLE :: LOC(:), LIST(:), PAN(:)
!   Calcul hydrostatique
	REAL DEPLACEMENT,XF,YF,ZF,SF
	REAL,DIMENSION(6,6) :: KH
	REAL :: RHO,G
!   Calcul coque
	REAL,DIMENSION(3,3) :: Icoque
	REAL,DIMENSION(3) :: Gcoque
!   Multibody assembly
        INTEGER :: Nb, Nradtot, b, j, jg, jg2, idof, idof2, nrb
        INTEGER, ALLOCATABLE :: KOF(:,:)       ! (1..6, body) -> local radiation case
        INTEGER, ALLOCATABLE :: JOFF(:)        ! global radiation offset of body b
        REAL,    ALLOCATABLE :: VOL(:), SFB(:), ZBB(:), XBB(:), YBB(:)
        REAL,    ALLOCATABLE :: CG(:,:)        ! (3, body) reference point
        REAL,    ALLOCATABLE :: KHG(:,:)       ! (6Nb x 6Nb) block diagonal
        REAL,    ALLOCATABLE :: MING(:,:)      ! (6Nb x 6Nb) block diagonal
        REAL,    ALLOCATABLE :: KHOUT(:,:)     ! (Nradtot x Nradtot)
        REAL,    ALLOCATABLE :: MOUT(:,:)
        REAL,    ALLOCATABLE :: BADD(:,:), KM(:,:)

        INTEGER         :: i,jj,Nsym
        LOGICAL :: ex, FOUNDROT
        INTEGER :: IOS
        INTEGER :: k, BADBLOCK
        INTEGER :: II,JJ2,IPC
        INTEGER :: USUM          ! unit of results/Summary.dat (see WRITE_SUMMARY)
        CHARACTER(LEN=2048) :: CLINE
        REAL, ALLOCATABLE      :: BASED(:,:), BASEM(:,:)
        REAL, ALLOCATABLE      :: USR(:,:,:)
        REAL, ALLOCATABLE      :: MASS(:,:)      ! effective mass/inertia (auto + user)
        REAL, ALLOCATABLE      :: BLK(:,:,:)     ! one user file, 6Nb x 6Nb x 3
        CHARACTER(LEN=256), ALLOCATABLE :: IFILE(:)   ! per-body "<mesh>_inertia.dat"
        LOGICAL, ALLOCATABLE   :: HASB(:)        ! that file exists for body b
        CHARACTER(LEN=1024)    :: USERFILE
        CHARACTER(LEN=1024)    :: FILELIST       ! the files actually read
        CHARACTER(LEN=1024)    :: MRG
        LOGICAL :: HASUSER, LEGACY
        INTEGER :: NDIM, NW, NFOUND, II0
!   Stability figures (GM, BM) and the 6x6 block printed for each body
        REAL :: GMT,GML,BMT,BML
        REAL :: MBLK(6,6)
        INTEGER :: IDS6
        CHARACTER(LEN=6), PARAMETER :: DOF6(6) = (/' Surge','  Sway',' Heave', &
                                                   '  Roll',' Pitch','   Yaw'/)
        CHARACTER(LEN=200) :: MSG, LIN
!
!   --- Initialize and read input datas ----------------------------------------------------------------------------------------
!
    ID%ID  = WD
    ID%lID = LEN_TRIM(WD)
!   Nemoh.cal first: both the hydrostatic switch below and ReadTMesh need it.
    CALL READ_TNEMOHCAL(TRIM(ID%ID),Cal)
!   -------------------------------------------------------------------------
!   "--- Hydrostatic ---" switch (0, 1 or 2; default 1 when the block is
!   absent).  The check lives HERE and not only at the call site, so that no
!   caller can start the computation by mistake.  With 0 nothing is read,
!   computed or written: the existing mesh/Kh.dat, mesh/Inertia*.dat and
!   mesh/Hydrostatics.dat stay exactly as they are, which is what a model whose
!   hydrostatics come from elsewhere needs.  With 2 the computation runs exactly
!   as it does with 1; "stop afterwards" is not a property of this stage but of
!   the run, and it is the driver (SolverAll/NemohMain.f90) that honours it
!   through STOP_AFTER_PRE, so calling the hydrostatic stage on its own behaves
!   identically for 1 and 2.
!   -------------------------------------------------------------------------
    IF (Cal%Switch_Hydrostatic == 0) THEN
      CALL LOG_STAGE(TRIM(ID%ID), 'hydrostatics', 'skipped (Hydrostatic = 0)')
      CALL REPORT_TAG('skip', 'Nemoh.cal asks for Hydrostatic = 0, so nothing is computed')
      CALL REPORT_ITEM('mesh/Kh.dat, mesh/Inertia_hull.dat, mesh/Inertia.dat and')
      CALL REPORT_ITEM('mesh/Hydrostatics.dat are left exactly as they are')
      IF (Cal%OptOUTPUT%Switch_RAO == 1) THEN
        CALL REPORT_TAG('warn', 'RAO = 1 needs mesh/Kh.dat to build the equation of motion')
        CALL REPORT_ITEM('either set Hydrostatic = 1, or provide Kh.dat yourself')
      END IF
      RETURN
    END IF
    CALL ENSURE_TREE_HYDRO(TRIM(ID%ID))
    CALL LOG_STAGE(TRIM(ID%ID), 'hydrostatics', 'rigid-body inertia + still-water stiffness')
    CALL ReadTEnvironment(Environment,TRIM(ID%ID)//'/Nemoh.cal')
    CALL ReadTMesh(Mesh,Cal,TRIM(ID%ID))
    RHO=Environment%RHO
    G=Environment%G
    Nb = Mesh%Nbodies
    IF (Nb < 1) Nb = 1
    IF (Nb > SIZE(Cal%bodyinput)) THEN
      WRITE(*,'(A,I0,A,I0,A)') ' ERROR: the mesh holds ', Nb, ' bodies but Nemoh.cal declares ', &
           SIZE(Cal%bodyinput), '.'
      CALL FLUSH(6)   ! stdout first: the message above must not be lost
      ERROR STOP 1
    END IF

!   The model name (Summary.dat, "Model name is") is the first mesh file
!   without its directory and extension.  Nothing else in this stage needs a
!   model description file: the reference point of each body comes from
!   Nemoh.cal.  The same rule names the per-body inertia files (see IFILE).
    DSCRPT%ID  = Cal%bodyinput(1)%meshfile
    II0 = 0
    DO j=1,LEN_TRIM(DSCRPT%ID)
      IF ((DSCRPT%ID(j:j)=='/').OR.(DSCRPT%ID(j:j)=='\')) II0 = j
    END DO
    IF (II0 > 0) DSCRPT%ID = DSCRPT%ID(II0+1:)
    IPC = INDEX(TRIM(DSCRPT%ID), '.', BACK=.TRUE.)
    IF (IPC > 1) DSCRPT%ID(IPC:) = ' '
    DSCRPT%lID = LEN_TRIM(DSCRPT%ID)

!   -------------------------------------------------------------------------
!   Reference point of every body:
!
!     1. the "COG, X, Y, Z" line of the body  (simplified Nemoh.cal layout),
!     2. else the point written on its rotational DOF lines  (classic layout,
!        case 2, last three numbers),
!     3. else the origin, with a warning.
!
!   It is the point the roll/pitch/yaw restoring and the inertia matrix are
!   taken about, i.e. the centre of gravity.  Mesh.cal used to supply a single
!   fallback value for the whole model; it is no longer read at all.
!   -------------------------------------------------------------------------
    ALLOCATE(CG(3,Nb))
    CG = 0.
    DO b=1,Nb
      IF (Cal%bodyinput(b)%HAS_COG) THEN
        CG(:,b) = Cal%bodyinput(b)%COG
        CYCLE
      END IF
      FOUNDROT = .FALSE.
      IF (ALLOCATED(Cal%bodyinput(b)%RadCase)) THEN
        DO j=1,Cal%bodyinput(b)%NRadiation
          IF (Cal%bodyinput(b)%RadCase(j)%ICase == 2) THEN
            CG(:,b) = Cal%bodyinput(b)%RadCase(j)%Axis(1:3)
            FOUNDROT = .TRUE.
            EXIT
          END IF
        END DO
      END IF
      IF (.NOT. FOUNDROT) THEN
        WRITE(*,'(A,I0,A)') ' WARNING: body ',b,' has neither a COG line nor a rotational DOF,'
        WRITE(*,'(A)')      '          so its reference point defaults to the origin (0,0,0).'
        WRITE(*,'(A)')      '          The m*g*(zB-zG) part of the roll/pitch restoring is then'
        WRITE(*,'(A)')      '          referred to z=0.  Add the "COG, X, Y, Z" line of the body.'
      END IF
    END DO

!   -------------------------------------------------------------------------
!   Radiation-case layout: which standard DOF of which body every column of the
!   written matrices corresponds to, so that they line up with Results%Nradiation.
!   -------------------------------------------------------------------------
    ALLOCATE(JOFF(Nb))
    ALLOCATE(KOF(6,Nb))
    KOF = 0
    Nradtot = 0
    jg = 0
    DO b=1,Nb
      JOFF(b) = jg
      nrb = 1
      IF (ALLOCATED(Cal%bodyinput(b)%RadCase)) nrb = Cal%bodyinput(b)%NRadiation
      CALL BUILD_DOF_MAP(Cal, b, nrb, KOF(:,b))
      jg = jg + nrb
    END DO
    Nradtot = jg

    ALLOCATE(KHG(6*Nb,6*Nb), MING(6*Nb,6*Nb))
    KHG  = 0.
    MING = 0.

    ALLOCATE(VOL(Nb), SFB(Nb), ZBB(Nb), XBB(Nb), YBB(Nb))

!   -------------------------------------------------------------------------
!   Body loop
!   -------------------------------------------------------------------------
    ALLOCATE(LOC(Mesh%Npoints))
    ALLOCATE(LIST(Mesh%Npoints))
    ALLOCATE(PAN(Mesh%Npanels))

    CALL REPORT_SECTION(4, 'Hydrostatics and rigid-body inertia')

    DO b=1,Nb

      ! --- panels of this body ------------------------------------------------
      NF = 0
      DO i=1,Mesh%Npanels
        IF (Mesh%cPanel(i) == b) THEN
          NF = NF + 1
          PAN(NF) = i
        END IF
      END DO
      IF (NF == 0) THEN
        WRITE(*,'(A,I0,A)') ' WARNING: body ',b,' has no panel in the mesh - skipped.'
        VOL(b)=0.; SFB(b)=0.; ZBB(b)=0.; XBB(b)=0.; YBB(b)=0.
        CYCLE
      END IF

      ! --- local node numbering (only nodes actually used by this body) -------
      LOC = 0
      NP  = 0
      DO i=1,NF
        DO k=1,4
          jj = Mesh%P(k,PAN(i))
          IF (LOC(jj) == 0) THEN
            NP = NP + 1
            LOC(jj) = NP
            LIST(NP) = jj
          END IF
        END DO
      END DO

      ALLOCATE(X(NP),Y(NP),Z(NP),FACETTE(4,NF))
      ! HYDRO returns the wetted surface with 4 nodes PER CLIPPED PANEL, and it
      ! can emit up to TWO sub-panels per original panel (the branch that clips
      ! a panel with a single dry corner writes its input quad and then the
      ! clipped result).  The arrays must therefore hold 8*NF nodes and 2*NF
      ! quads, not 4*NF+4: sizing them at 4*NF+4 wrote past the end whenever
      ! more than half of the panels straddled the waterline.
      ALLOCATE(XM(8*NF+8),YM(8*NF+8),ZM(8*NF+8),FACETTEM(4,2*NF))

      ! Coordinates are taken relative to the body's own reference point in
      ! x/y and absolute in z: this is the frame HYDRO expects (the restoring
      ! matrix is then about (x_ref, y_ref, z=0), exactly as for one body).
      DO i=1,NP
        X(i) = Mesh%X(1,LIST(i)) - CG(1,b)
        Y(i) = Mesh%X(2,LIST(i)) - CG(2,b)
        Z(i) = Mesh%X(3,LIST(i))
      END DO
      DO i=1,NF
        DO k=1,4
          FACETTE(k,i) = LOC(Mesh%P(k,PAN(i)))
        END DO
      END DO

      Nsym = Mesh%Isym
      NPM = 0
      NFM = 0
      CALL HYDRO(X,Y,Z,NP,FACETTE,NF,DEPLACEMENT,XF,YF,ZF,SF,KH,XM,YM,ZM,NPM, &
                 FACETTEM,NFM,RHO,G)

      IF (Nsym.EQ.1) THEN
        DEPLACEMENT=2.0*DEPLACEMENT
        YF=0.
        SF=2.0*SF
        KH(3,3)=2.*KH(3,3)
        KH(3,4)=0.
        KH(4,3)=0.
        KH(3,5)=2.*KH(3,5)
        KH(5,3)=KH(3,5)
        KH(4,4)=2.*KH(4,4)
        KH(4,5)=0.
        KH(5,4)=0.
        KH(5,5)=2.*KH(5,5)
      END IF

      ! m g (zB - zG) on the two rotational restoring terms, zG = reference
      ! point height of THIS body.
      KH(4,4)=KH(4,4)+DEPLACEMENT*RHO*G*(ZF-CG(3,b))
      KH(5,5)=KH(5,5)+DEPLACEMENT*RHO*G*(ZF-CG(3,b))

      ! --- collect ------------------------------------------------------------
      VOL(b) = DEPLACEMENT
      SFB(b) = SF
      ZBB(b) = ZF
      XBB(b) = XF
      YBB(b) = YF
      KHG(6*(b-1)+1:6*b, 6*(b-1)+1:6*b) = KH

      ! --- hull inertia about this body's reference point ---------------------
      CALL coque(X,Y,Z,NP,FACETTE,NF,DEPLACEMENT,Icoque,Gcoque,CG(:,b),Nsym,RHO)
      MING(6*(b-1)+1,6*(b-1)+1) = DEPLACEMENT*RHO
      MING(6*(b-1)+2,6*(b-1)+2) = DEPLACEMENT*RHO
      MING(6*(b-1)+3,6*(b-1)+3) = DEPLACEMENT*RHO
      DO i=1,3
        DO k=1,3
          MING(6*(b-1)+3+i,6*(b-1)+3+k) = Icoque(i,k)
        END DO
      END DO

      ! --- per-body report ----------------------------------------------------
      ! Compact block instead of five free-form lines: the same numbers appear
      ! again in results/Summary.dat (sections 2.1/2.2), which is where they are
      ! meant to be read, so the console only has to confirm they were computed.
      !
      ! One blank line opens every group (body / stability / stiffness / inertia
      ! / added terms / summary): with six groups in a row the key column alone
      ! is not enough of a separator, the eye needs the gap.
      CALL REPORT_BLANK()
      WRITE(MSG,'(A,I0)') 'body ',b
      WRITE(LIN,'(A,F7.3,A,F7.3,A,F8.3,A)') 'ref (',Z0(CG(1,b)),', ',Z0(CG(2,b)),', ', &
            Z0(CG(3,b)),') m'
      CALL REPORT_KV(TRIM(MSG), TRIM(LIN))
      WRITE(LIN,'(A,F11.1,A,F10.1,A)') 'disp        ',DEPLACEMENT,' m3   waterplane',SF,' m2'
      CALL REPORT_ITEM(TRIM(LIN))
      WRITE(LIN,'(A,F11.1,A)') 'mass        ',DEPLACEMENT*RHO/1000.,' t'
      CALL REPORT_ITEM(TRIM(LIN))
      WRITE(LIN,'(A,F7.3,A,F7.3,A,F8.3,A)') 'buoyancy (',Z0(XF+CG(1,b)),', ',       &
            Z0(YF+CG(2,b)),', ',Z0(ZF),') m'
      CALL REPORT_ITEM(TRIM(LIN))

      ! --- stability ----------------------------------------------------------
      ! GM = KH(4,4)/(rho*g*displacement) is BM + zB - zG by construction of KH:
      ! the roll and pitch entries already hold rho*g*[I_wp + disp*(zB-zG)] after
      ! the symmetry doubling and the m*g*(zB-zG) line above.  Reporting the
      ! matrix quotient rather than I_wp/disp guarantees the number matches the
      ! restoring the RAO solve actually uses, panel-quadrature error included.
      CALL REPORT_BLANK()
      IF (DEPLACEMENT > 0.) THEN
        GMT = KH(4,4)/(RHO*G*DEPLACEMENT)
        GML = KH(5,5)/(RHO*G*DEPLACEMENT)
      ELSE
        GMT = 0. ; GML = 0.
      END IF
      BMT = GMT + CG(3,b) - ZF
      BML = GML + CG(3,b) - ZF
      WRITE(LIN,'(A,F7.3,A,F7.3,A)') 'GM_T ',GMT,' m   GM_L ',GML,' m'
      CALL REPORT_KV('stability', TRIM(LIN))
      WRITE(LIN,'(A,F7.3,A,F7.3,A)') 'BM_T ',BMT,' m   BM_L ',BML,' m'
      CALL REPORT_ITEM(TRIM(LIN))
      IF ((DEPLACEMENT > 0.).AND.((GMT <= 0.).OR.(GML <= 0.))) THEN
        CALL REPORT_TAG('warn', 'GM <= 0: this body is not stable upright')
      END IF

      IF ((ABS(XF).GT.1E-02).OR.(ABS(YF).GT.1E-02)) THEN
          ! Same 8-column detail indent as the postProc warning block: a warning
          ! reads as a tag plus its own indented detail, not as a key/value table.
          CALL REPORT_TAG('warn', 'buoyancy centre and reference point are not vertically aligned')
          CALL REPORT_LINE('     this is not an equilibrium position')
          WRITE(LIN,'(A,F7.3,A,F7.3,A)') '     XF ',Z0(XF+CG(1,b)),'  XG ',Z0(CG(1,b)),' m'
          CALL REPORT_LINE(TRIM(LIN))
          WRITE(LIN,'(A,F7.3,A,F7.3,A)') '     YF ',Z0(YF+CG(2,b)),'  YG ',Z0(CG(2,b)),' m'
          CALL REPORT_LINE(TRIM(LIN))
      END IF

      DEALLOCATE(X,Y,Z,FACETTE,XM,YM,ZM,FACETTEM)

    END DO

    DEALLOCATE(LOC,LIST,PAN)

!   -------------------------------------------------------------------------
!   Compress the 6N x 6N block-diagonal matrices to the Nradtot x Nradtot
!   radiation-case ordering used everywhere downstream.
!   -------------------------------------------------------------------------
    ALLOCATE(KHOUT(Nradtot,Nradtot), MOUT(Nradtot,Nradtot))
    KHOUT = 0.
    MOUT  = 0.
    DO b=1,Nb
      DO idof=1,6
        jg = KOF(idof,b)
        IF (jg <= 0) CYCLE
        jg = JOFF(b) + jg
        DO idof2=1,6
          jg2 = KOF(idof2,b)
          IF (jg2 <= 0) CYCLE
          jg2 = JOFF(b) + jg2
          KHOUT(jg,jg2) = KHG(6*(b-1)+idof, 6*(b-1)+idof2)
          MOUT(jg,jg2)  = MING(6*(b-1)+idof, 6*(b-1)+idof2)
        END DO
      END DO
    END DO

!   --- still-water stiffness, in full -----------------------------------------
!   One 6x6 block per body in the standard DOF order; for a single body this IS
!   Mechanics/Kh.dat.  Only the section 2.3 rows of Summary.dat used to carry
!   the numbers, which left the off-diagonal terms (Z-Roll, Z-Pitch on a
!   non-symmetric waterplane) invisible during a run.
!   One blank line opens every group and PRINT_MAT6 emits none of its own, so
!   the gap between two groups is always exactly one line.
    CALL REPORT_BLANK()
    IF (Nb == 1) THEN
      CALL REPORT_KV('stiffness', 'still water, N/m and N.m/rad   (Mechanics/Kh.dat)')
    ELSE
      CALL REPORT_KV('stiffness', 'N/m and N.m/rad   (Mechanics/Kh.dat)')
    END IF
    DO b=1,Nb
      IDS6 = 6*(b-1)
      IF (Nb > 1) THEN
        IF (b > 1) CALL REPORT_BLANK()
        WRITE(MSG,'(A,I0)') 'body ',b
        CALL PRINT_MAT6(TRIM(MSG), KHG(IDS6+1:IDS6+6,IDS6+1:IDS6+6))
      ELSE
        CALL PRINT_MAT6('', KHG(IDS6+1:IDS6+6,IDS6+1:IDS6+6))
      END IF
    END DO

!   --- write the restoring matrix -----------------------------------------------
!   Two copies on purpose: mesh/KH.dat keeps the historical location, while
!   Mechanics/Kh.dat is the one postProc reads (together with Inertia.dat,
!   Badd.dat and Km.dat, all in the same radiation-case ordering).
    CALL WRITE_MAT_G(ID%ID(1:ID%lID)//'/mesh/KH.dat',KHOUT)
    CALL ENSURE_DIR(TRIM(ID%ID)//'/Mechanics')
    CALL WRITE_MAT_G(ID%ID(1:ID%lID)//'/Mechanics/Kh.dat',KHOUT)

!   --- hull centre / inertia per body -------------------------------------------
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/mesh/GC_hull.dat')
    DO b=1,Nb
      WRITE(10,'(A,I0)') '# body ',b
      WRITE(10,'(3(1X,E14.7))') CG(1,b),CG(2,b),CG(3,b)
    END DO
    CLOSE(10)
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/mesh/Inertia_hull.dat')
    DO b=1,Nb
      WRITE(10,'(A,I0)') '# body ',b
      DO i=1,3
        WRITE(10,'(3(1X,E14.7))') (MING(6*(b-1)+3+i,6*(b-1)+3+k),k=1,3)
      END DO
    END DO
    CLOSE(10)

    CALL ENSURE_DIR(TRIM(ID%ID)//'/Mechanics')

!   Auto-computed mass/inertia matrix (block diagonal, one block per body).
    CALL WRITE_MAT_G(ID%ID(1:ID%lID)//'/Mechanics/Inertia_auto.dat',MOUT)

!   The matrices actually used downstream (postProc, QTF) live in
!   Mechanics/: Inertia.dat (mass), Badd.dat (additional damping),
!   Km.dat (additional stiffness).  In a multi-body case they are all
!   Nradtot x Nradtot.
!
!   Optional user input, PER BODY, named after the mesh file of that body
!   (body1.dat -> body1_inertia.dat, MPV_test.dat -> MPV_test_inertia.dat):
!   three blocks separated by blank lines
!     block 1 : mass/inertia matrix        -> REPLACES the auto one of the body
!     block 2 : additional damping matrix  -> ADDED to the computed base
!     block 3 : additional stiffness matrix-> ADDED to the computed base
!   Every block is 6x6: one rigid body in its six standard DOFs.  The file
!   therefore never has to know how many bodies the model has - its blocks are
!   dropped into the global matrix at the body's own radiation-case offset.
!   Without the file the body keeps its auto-computed mass and zero added
!   damping/stiffness, so a model may mix bodies with and without the file.
!
!   A whole-system file (Nradtot x Nradtot blocks, in the body-1 file) is still
!   read for inputs written before this per-body layout existed.
    NDIM = Nradtot
    ALLOCATE(BASED(NDIM,NDIM), BASEM(NDIM,NDIM))
    BASED = 0.
    BASEM = 0.

!   --- name of the inertia file of every body ------------------------------
    ALLOCATE(IFILE(Nb), HASB(Nb))
    DO b=1,Nb
      MRG = Cal%bodyinput(b)%meshfile
      II0 = 0
      DO j=1,LEN_TRIM(MRG)
        IF ((MRG(j:j)=='/').OR.(MRG(j:j)=='\')) II0 = j
      END DO
      IF (II0 > 0) MRG = MRG(II0+1:)
      IPC = INDEX(TRIM(MRG), '.', BACK=.TRUE.)
      IF (IPC > 1) MRG(IPC:) = ' '
      IFILE(b) = TRIM(ADJUSTL(MRG))//'_inertia.dat'
    END DO

    ALLOCATE(USR(NDIM,NDIM,3), MASS(NDIM,NDIM))
    ALLOCATE(BLK(6*Nb,6*Nb,3))
    USR      = 0.
    BLK      = 0.
    MASS     = MOUT      ! auto mass everywhere; user blocks overwrite below
    HASUSER  = .FALSE.
    LEGACY   = .FALSE.
    NFOUND   = 0
    FILELIST = ' '

!   --- read the user file of every body -------------------------------------
    DO b=1,Nb
      USERFILE = TRIM(ID%ID(1:ID%lID))//'/'//TRIM(IFILE(b))
      INQUIRE (FILE=TRIM(USERFILE), EXIST=HASB(b))
      IF (.NOT. HASB(b)) CYCLE

!     A whole-system file already read for body 1 wins: the per-body files of
!     the remaining bodies would only duplicate (and contradict) it.
      IF (LEGACY) THEN
        WRITE(*,'(A)')    ' WARNING: "'//TRIM(IFILE(b))//'" ignored: "'// &
                          TRIM(FILELIST)//'"'
        WRITE(*,'(A)')    '          already holds the whole-system matrix.'
        HASB(b) = .FALSE.
        CYCLE
      END IF

      CALL READ_USER_BLOCKS(TRIM(USERFILE), 6*Nb, NDIM, BLK, NW, BADBLOCK)

      IF (BADBLOCK == -1) THEN
        WRITE(*,'(A)')      ' ERROR: cannot open user file "'//TRIM(IFILE(b))//'".'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      ELSE IF (BADBLOCK == -2) THEN
        WRITE(*,'(A)')      ' ERROR: user file "'//TRIM(IFILE(b))//'" is malformed.'
        WRITE(*,'(A,I0,A)') '        Found ',NW,' values in the first block row.'
        WRITE(*,'(A)')      '        Every block must be 6x6: one body, six standard DOFs.'
        IF (Nb > 1) THEN
          WRITE(*,'(A)')    '        In a multi-body model each body has its own file, named'
          WRITE(*,'(A)')    '        after its mesh file (body1.dat -> body1_inertia.dat),'
          WRITE(*,'(A)')    '        and holds only that body''s own 6x6 matrices.'
        END IF
        CALL FLUSH(6)
        ERROR STOP 1
      ELSE IF (BADBLOCK /= 0) THEN
        WRITE(*,'(A)')      ' ERROR: user file "'//TRIM(IFILE(b))//'" is malformed.'
        WRITE(*,'(A,I0,A)') '        Block ',BADBLOCK,' is incomplete or missing.'
        WRITE(*,'(A)')      '        Expected three 6x6 blocks (blank lines and ! comments ignored),'
        WRITE(*,'(A)')      '        in this order:'
        WRITE(*,'(A)')      '          1) mass/inertia  2) additional damping  3) additional stiffness'
        IF (Nb > 1) THEN
          WRITE(*,'(A)')    '        This file describes ONE body; in a multi-body model every body'
          WRITE(*,'(A)')    '        has its own "<meshfile>_inertia.dat" with 6x6 blocks.'
        END IF
        CALL FLUSH(6)
        ERROR STOP 1
      END IF

      NFOUND = NFOUND + 1
      HASUSER = .TRUE.
      IF (LEN_TRIM(FILELIST) == 0) THEN
        FILELIST = TRIM(IFILE(b))
      ELSE
        FILELIST = TRIM(FILELIST)//', '//TRIM(IFILE(b))
      END IF

      IF (NW == NDIM) THEN
!       Whole-system (legacy) layout: replaces every block at once.
        USR    = BLK
        LEGACY = .TRUE.
      ELSE
!       Per-body layout: the 6x6 blocks go in at this body's offset.
        DO idof=1,6
          jg = KOF(idof,b)
          IF (jg <= 0) CYCLE
          jg = JOFF(b)+jg
          DO idof2=1,6
            jg2 = KOF(idof2,b)
            IF (jg2 <= 0) CYCLE
            jg2 = JOFF(b)+jg2
            USR(jg,jg2,1) = BLK(idof,idof2,1)
            USR(jg,jg2,2) = BLK(idof,idof2,2)
            USR(jg,jg2,3) = BLK(idof,idof2,3)
          END DO
        END DO
      END IF
    END DO

!   --- effective mass/inertia: user blocks replace the auto ones -------------
    IF (LEGACY) THEN
      MASS = USR(:,:,1)
    ELSE
      DO b=1,Nb
        IF (.NOT. HASB(b)) CYCLE
        DO idof=1,6
          jg = KOF(idof,b)
          IF (jg <= 0) CYCLE
          jg = JOFF(b)+jg
          DO idof2=1,6
            jg2 = KOF(idof2,b)
            IF (jg2 <= 0) CYCLE
            jg2 = JOFF(b)+jg2
            MASS(jg,jg2) = USR(jg,jg2,1)
          END DO
        END DO
      END DO
    END IF

!       --- Mass matrix: user value replaces the computed one -----------------
    CALL REPORT_BLANK()
    CALL WRITE_MAT_G(ID%ID(1:ID%lID)//'/Mechanics/Inertia.dat',MASS)
    IF (HASUSER) THEN
      CALL REPORT_KV('inertia', 'from the user file(s) below, kg and kg.m2')
      CALL REPORT_ITEM(TRIM(FILELIST))
      IF ((NFOUND < Nb).AND.(.NOT.LEGACY)) &
        CALL REPORT_ITEM('other bodies: mass = displacement x rho')
      CALL REPORT_ITEM('auto matrix kept in Mechanics/Inertia_auto.dat')
    ELSE
      CALL REPORT_KV('inertia', 'mass = displacement x rho, no "<meshname>_inertia.dat"')
      CALL REPORT_ITEM('add a mass matrix in that file to override')
    END IF

!   The matrix that will actually be used, in full.  The provenance alone (which
!   file it came from) cannot show a unit slip (t vs kg, m vs mm) or a term
!   entered on the wrong row, and both are silent in every downstream result.
    DO b=1,Nb
      CALL BODY_MASS_BLOCK(b, MASS, MBLK)
      IF (Nb > 1) THEN
        IF (b > 1) CALL REPORT_BLANK()
        WRITE(MSG,'(A,I0,A)') 'body ',b,',  kg and kg.m2'
        CALL PRINT_MAT6(TRIM(MSG), MBLK)
      ELSE
        CALL PRINT_MAT6('', MBLK)
      END IF
    END DO

!       --- Additional damping / stiffness: pristine base + user increment -----
    CALL LOAD_BASE(ID%ID(1:ID%lID)//'/Mechanics/Badd.dat', &
                   ID%ID(1:ID%lID)//'/Mechanics/Badd_base.dat', NDIM, BASED)
    CALL LOAD_BASE(ID%ID(1:ID%lID)//'/Mechanics/Km.dat', &
                   ID%ID(1:ID%lID)//'/Mechanics/Km_base.dat', NDIM, BASEM)

    IF (HASUSER) THEN
      DO i=1,NDIM
        DO jj=1,NDIM
          BASED(i,jj)=BASED(i,jj)+USR(i,jj,2)
          BASEM(i,jj)=BASEM(i,jj)+USR(i,jj,3)
        END DO
      END DO
      CALL WRITE_MAT_G(ID%ID(1:ID%lID)//'/Mechanics/Badd.dat',BASED)
      CALL WRITE_MAT_G(ID%ID(1:ID%lID)//'/Mechanics/Km.dat',BASEM)
      WRITE(LIN,'(A,ES11.4,A,ES11.4)') 'max |Badd| ',MAXVAL(ABS(USR(:,:,2))),     &
           '   max |Km| ',MAXVAL(ABS(USR(:,:,3)))
      CALL REPORT_BLANK()
      CALL REPORT_KV('added terms', 'from the same user file(s)')
      CALL REPORT_ITEM(TRIM(LIN))
    ELSE
      ! A stale file from a single-body run has the wrong size for a multi-body
      ! case and would make postProc fail on an incomplete read: rewrite it.
      INQUIRE (FILE=TRIM(ID%ID)//'/Mechanics/Badd.dat', EXIST=ex)
      IF ((.NOT.ex).OR.(NDIM /= 6)) CALL WRITE_MAT_G(ID%ID(1:ID%lID)//'/Mechanics/Badd.dat',BASED)
      INQUIRE (FILE=TRIM(ID%ID)//'/Mechanics/Km.dat', EXIST=ex)
      IF ((.NOT.ex).OR.(NDIM /= 6)) CALL WRITE_MAT_G(ID%ID(1:ID%lID)//'/Mechanics/Km.dat',BASEM)
    END IF

!   --- hydrostatics summary -----------------------------------------------------
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/mesh/Hydrostatics.dat')
    DO b=1,Nb
      WRITE(10,'(A,I0)') ' Body ',b
      WRITE(10,'(A,F7.3,A,F7.3)') '  XF = ',XBB(b)+CG(1,b),' - XG = ',CG(1,b)
      WRITE(10,'(A,F7.3,A,F7.3)') '  YF = ',YBB(b)+CG(2,b),' - YG = ',CG(2,b)
      WRITE(10,'(A,F7.3,A,F7.3)') '  ZF = ',ZBB(b),' - ZG = ',CG(3,b)
      WRITE(10,'(A,E14.7)') '  Displacement = ',VOL(b)
      WRITE(10,'(A,E14.7)') '  Waterplane area = ',SFB(b)
      WRITE(10,'(A,E14.7)') '  Mass =',VOL(b)*RHO
    END DO
    WRITE(10,'(A)') ' Total'
    WRITE(10,'(A,E14.7)') '  Displacement = ',SUM(VOL)
    WRITE(10,'(A,E14.7)') '  Mass =',SUM(VOL)*RHO
    CLOSE(10)

    ! Only worth a row when there is more than one body: with a single body it
    ! repeats the "disp" and "mass" figures printed a few lines above.
    IF (Nb > 1) THEN
      CALL REPORT_BLANK()
      WRITE(LIN,'(A,ES12.5,A,ES12.5,A)') 'displacement ',SUM(VOL),' m3   mass ',    &
           SUM(VOL)*RHO/1000.,' t'
      CALL REPORT_KV('total', TRIM(LIN))
    END IF
    CALL REPORT_BLANK()

!   --- written summary: 1.Model / 2.Hydrostatic (+ 4.Inertia when RAOs) ----
!   Summary.dat keeps the machine-readable copy of everything printed above, plus
!   the matrices in radiation-case ordering whenever the equation of motion is
!   built.  The console carries the per-body 6x6 blocks; the file is what a
!   script reads and what a multi-body case needs.
    CALL WRITE_SUMMARY()
    CALL REPORT_KV('summary', 'results/Summary.dat  (model, hydrostatics, inertia)')
    CALL REPORT_BLANK()

    DEALLOCATE(CG,JOFF,KOF,KHG,MING,KHOUT,MOUT,VOL,SFB,ZBB,XBB,YBB,USR,BASED,BASEM)
    DEALLOCATE(MASS,BLK,IFILE,HASB)

CONTAINS

!   -------------------------------------------------------------------------
!   Print a coordinate without the "-0.000" that a tiny negative residue
!   produces: the buoyancy abscissa of a symmetric body is 0 + round-off, and
!   "-0.000 m" reads like an asymmetry that does not exist.
!   -------------------------------------------------------------------------
    FUNCTION Z0(X) RESULT(V)
      REAL, INTENT(IN) :: X
      REAL :: V

      V = X
      IF (ABS(V) < 5.E-4) V = 0.
    END FUNCTION Z0

!   -------------------------------------------------------------------------
!   One 6x6 block per body, laid out as a matrix: a header row naming the
!   columns, then a row per DOF.  Two things keep it readable - a zero is a
!   blank cell (a 36-cell grid of "0.0000E+00" hides the five numbers that
!   matter), and a DOF with no term at all is dropped from the block, so the
!   still-water stiffness of a four-column floater is a 3x3, not a 6x6 that is
!   half empty.  The header names exactly the DOF that are in the block.
!   Four significant digits are enough to spot a unit slip or a misplaced term;
!   Mechanics/Kh.dat and Inertia.dat keep all fifteen.
!   -------------------------------------------------------------------------
    SUBROUTINE PRINT_MAT6(CAPTION, M)
      CHARACTER(LEN=*), INTENT(IN) :: CAPTION
      REAL,    INTENT(IN) :: M(6,6)
      INTEGER :: II,JJ,IC,IR,IPOS,NR,NC
      REAL    :: VMAX,TOL
      INTEGER :: ROWS(6),COLS(6)
      CHARACTER(LEN=10)  :: CELL
      CHARACTER(LEN=200) :: BUF

      IF (LEN_TRIM(CAPTION) > 0) CALL REPORT_LINE(TRIM(CAPTION))

!     A term below 1E-9 of the largest entry is panel-quadrature residue, not
!     coupling: printing it would put 1.2E-03 next to 7.2E+09 and help nobody.
      VMAX = MAXVAL(ABS(M))
      TOL  = 1.E-9*VMAX
      IF (VMAX <= 0.) THEN
        CALL REPORT_ITEM('all entries zero')
        RETURN
      END IF

      NR = 0
      DO II=1,6
        IF (MAXVAL(ABS(M(II,:))) > TOL) THEN
          NR = NR+1
          ROWS(NR) = II
        END IF
      END DO
      NC = 0
      DO JJ=1,6
        IF (MAXVAL(ABS(M(:,JJ))) > TOL) THEN
          NC = NC+1
          COLS(NC) = JJ
        END IF
      END DO

      BUF  = ' '
      IPOS = 9                                     ! 7-char label + 1 space
      DO IC=1,NC
        WRITE(CELL,'(A10)') TRIM(ADJUSTL(DOF6(COLS(IC))))
        BUF  = BUF(1:IPOS-1)//CELL
        IPOS = IPOS+11
      END DO
      CALL REPORT_LINE(TRIM(BUF))

      DO IR=1,NR
        WRITE(BUF,'(A7,A1)') TRIM(ADJUSTL(DOF6(ROWS(IR)))), ' '
        IPOS = 9
        DO IC=1,NC
          IF (ABS(M(ROWS(IR),COLS(IC))) > TOL) THEN
            WRITE(CELL,'(ES10.3)') M(ROWS(IR),COLS(IC))
          ELSE
            CELL = ' '
          END IF
          BUF  = BUF(1:IPOS-1)//CELL//' '
          IPOS = IPOS+11
        END DO
        CALL REPORT_LINE(TRIM(BUF))
      END DO
    END SUBROUTINE PRINT_MAT6

!   -------------------------------------------------------------------------
!   The 6x6 mass block of body B, taken out of the full Nradtot matrix through
!   the same radiation-case map that assembled it (KOF/JOFF).  A DOF the body
!   does not declare keeps a zero row and column, exactly as in the global
!   matrix, so the block on screen is the block in Mechanics/Inertia.dat.
!   -------------------------------------------------------------------------
    SUBROUTINE BODY_MASS_BLOCK(B, MEFF, MB)
      INTEGER, INTENT(IN)  :: B
      REAL,    INTENT(IN)  :: MEFF(:,:)
      REAL,    INTENT(OUT) :: MB(6,6)
      INTEGER :: I1,K1,G1,G2

      MB = 0.
      DO I1=1,6
        G1 = KOF(I1,B)
        IF (G1 > 0) G1 = JOFF(B)+G1
        DO K1=1,6
          G2 = KOF(K1,B)
          IF (G2 > 0) G2 = JOFF(B)+G2
          IF ((G1 > 0).AND.(G2 > 0)) MB(I1,K1) = MEFF(G1,G2)
        END DO
      END DO
    END SUBROUTINE BODY_MASS_BLOCK

!   -------------------------------------------------------------------------
!   Which of the six standard DOFs is radiation case j of body b?
!   Resolved from the direction (case 1) or the rotation axis (case 2);
!   returns 0 when it cannot be resolved unambiguously.
!   -------------------------------------------------------------------------
    SUBROUTINE BUILD_DOF_MAP(CAL, B, NRB, KOFB)
      TYPE(TNemCal), INTENT(IN) :: CAL
      INTEGER,       INTENT(IN) :: B, NRB
      INTEGER,       INTENT(OUT):: KOFB(6)

      INTEGER :: JJ, KD
      LOGICAL :: OK

      KOFB = 0
      OK = .FALSE.
      IF (ALLOCATED(CAL%bodyinput(B)%RadCase)) THEN
        OK = (CAL%bodyinput(B)%NRadiation == NRB)
        IF (OK) THEN
          DO JJ=1,NRB
            KD = CASE_DOF_INDEX(CAL%bodyinput(B)%RadCase(JJ)%ICase, &
                                CAL%bodyinput(B)%RadCase(JJ)%Direction, &
                                CAL%bodyinput(B)%RadCase(JJ)%Axis)
!           KD = 0 means the DOF could not be matched to a global axis - which
!           happens for every rotational line whose axis is written as
!           (0,0,0), e.g. the "Roll about rotation point" lines of
!           TestCases/3_NonSymmetrical.  The range test and the KOFB(KD)
!           lookup MUST stay in separate IFs: Fortran does not guarantee
!           short-circuit evaluation of .OR., so the single combined condition
!           used to read KOFB(0) (an out-of-bounds access that -fcheck=all
!           turns into a hard abort, and that is undefined behaviour otherwise).
            IF (KD < 1 .OR. KD > 6) THEN
              OK = .FALSE.
              EXIT
            END IF
            IF (KOFB(KD) /= 0) THEN
              OK = .FALSE.
              EXIT
            END IF
            KOFB(KD) = JJ
          END DO
        END IF
      END IF

      IF (.NOT. OK) THEN
        ! Fall back to the declaration order: the k-th radiation case becomes
        ! the k-th standard DOF.
        KOFB = 0
        DO JJ=1,MIN(NRB,6)
          KOFB(JJ) = JJ
        END DO
        IF (NRB > 6) THEN
          WRITE(*,'(A,I0,A)') ' WARNING: body ',B,' declares more than 6 DOFs;'// &
                              ' only the first 6 enter the hydrostatic matrix.'
        END IF
      END IF

    END SUBROUTINE BUILD_DOF_MAP

!   -------------------------------------------------------------------------
    INTEGER FUNCTION CASE_DOF_INDEX(ICASE, DIR, AXIS)
      INTEGER, INTENT(IN) :: ICASE
      REAL,    INTENT(IN) :: DIR(3), AXIS(3)
      REAL :: V(3)
      INTEGER :: M

      CASE_DOF_INDEX = 0
      IF (ICASE /= 1 .AND. ICASE /= 2) RETURN
      V = AXIS
      IF (ICASE == 1) V = DIR
      M = 1
      IF (ABS(V(2)) > ABS(V(M))) M = 2
      IF (ABS(V(3)) > ABS(V(M))) M = 3
      IF (ABS(V(M)) < 0.5) RETURN          ! direction not aligned with a global axis
      CASE_DOF_INDEX = M + 3*(ICASE-1)
    END FUNCTION CASE_DOF_INDEX

!   Write a square matrix in the format every reader expects (list-directed
!   read in postProc, so any field width works).
    SUBROUTINE WRITE_MAT_G(PATH,A)
      CHARACTER(LEN=*), INTENT(IN) :: PATH
      REAL, DIMENSION(:,:), INTENT(IN) :: A
      INTEGER :: II, JJ, N
      N = SIZE(A,1)
      OPEN(10,FILE=TRIM(PATH),ACTION='WRITE')
      DO II=1,N
        WRITE(10,'(1000(1X,E14.7))') (A(II,JJ),JJ=1,SIZE(A,2))
      END DO
      CLOSE(10)
    END SUBROUTINE WRITE_MAT_G

!   -------------------------------------------------------------------------
!   Read one user inertia file: three square blocks, blank lines and '!'
!   comments ignored.  The width is taken from the file itself, because both
!   layouts are in use:
!
!     NW = 6     per-body file  (body1_inertia.dat): 6x6, standard DOF order
!     NW = NDIM  whole-system file (pre per-body layout): Nradtot x Nradtot
!
!   BADBLOCK  = 0 ok, -1 cannot open, -2 width is neither 6 nor NDIM,
!               1..3 the block of that number is incomplete or ragged.
!   A row must hold exactly NW values: list-directed input would otherwise
!   zero-pad a short row and turn a typo into a silent wrong matrix.
!   -------------------------------------------------------------------------
    SUBROUTINE READ_USER_BLOCKS(PATH, NG, NDIM, BLK, NW, BADBLOCK)
      CHARACTER(LEN=*), INTENT(IN)  :: PATH
      INTEGER,          INTENT(IN)  :: NG      ! 6*Nb, rows available in BLK
      INTEGER,          INTENT(IN)  :: NDIM    ! Nradtot, width of a whole-system file
      REAL,             INTENT(OUT) :: BLK(NG,NG,3)
      INTEGER,          INTENT(OUT) :: NW, BADBLOCK
      INTEGER :: IU, IOS, I1, J1, K1, NC
      CHARACTER(LEN=4096) :: CLINE
      REAL :: TMP(64)

      BLK = 0.
      NW  = 0
      BADBLOCK = 0
      TMP = 0.

      OPEN(NEWUNIT=IU, FILE=TRIM(PATH), STATUS='OLD', ACTION='READ', IOSTAT=IOS)
      IF (IOS /= 0) THEN
        BADBLOCK = -1
        RETURN
      END IF

      ! ---- pass 1: how many values does a data row hold? ------------------
      DO
        READ(IU,'(A)',IOSTAT=IOS) CLINE
        IF (IOS /= 0) EXIT
        NC = INDEX(CLINE,'!')
        IF (NC > 0) CLINE(NC:) = ' '
        IF (LEN_TRIM(CLINE) == 0) CYCLE
        NC = 0
        DO J1=1,SIZE(TMP)
          TMP = 0.
          READ(CLINE,*,IOSTAT=IOS) TMP(1:J1)
          IF (IOS /= 0) EXIT
          NC = J1
        END DO
        NW = NC
        EXIT
      END DO
      IF ((NW /= 6).AND.(NW /= NDIM)) BADBLOCK = -2
      IF (NW > NG) BADBLOCK = -2
      IF (BADBLOCK /= 0) THEN
        CLOSE(IU)
        RETURN
      END IF

      ! ---- pass 2: three blocks of NW rows ---------------------------------
      REWIND(IU)
      DO K1=1,3
        DO I1=1,NW
          READ(IU,'(A)',IOSTAT=IOS) CLINE
          DO WHILE (IOS == 0)
            NC = INDEX(CLINE,'!')
            IF (NC > 0) CLINE(NC:) = ' '
            IF (LEN_TRIM(CLINE) > 0) EXIT
            READ(IU,'(A)',IOSTAT=IOS) CLINE
          END DO
          IF (IOS /= 0) THEN
            BADBLOCK = K1
            EXIT
          END IF
          READ(CLINE,*,IOSTAT=IOS) (BLK(I1,J1,K1),J1=1,NW)
          IF (IOS /= 0) THEN
            BADBLOCK = K1
            EXIT
          END IF
        END DO
        IF (BADBLOCK /= 0) EXIT
      END DO
      CLOSE(IU)
      IF (BADBLOCK /= 0) BLK = 0.
    END SUBROUTINE READ_USER_BLOCKS

!   Read an N x N matrix; OK is false when the file is missing, malformed or
!   has a different size (a 6x6 file left by a single-body run is NOT used for
!   a multi-body case: silently zero-padding it would hide a real input error).
    SUBROUTINE READ_MAT_N(PATH,N,A,OK)
      CHARACTER(LEN=*),     INTENT(IN)  :: PATH
      INTEGER,              INTENT(IN)  :: N
      REAL, DIMENSION(N,N), INTENT(OUT) :: A
      LOGICAL,              INTENT(OUT) :: OK
      INTEGER :: II, JJ, IOSL
      CHARACTER(LEN=4096) :: LINE
      REAL, ALLOCATABLE :: ROW(:)
      INTEGER :: NREAD

      A  = 0.
      OK = .FALSE.
      ALLOCATE(ROW(4096))
      OPEN(10,FILE=TRIM(PATH),ACTION='READ',IOSTAT=IOSL)
      IF (IOSL /= 0) THEN
        DEALLOCATE(ROW); RETURN
      END IF
      OK = .TRUE.
      DO II=1,N
        ! Count the values on this line first: a row of the wrong length (e.g. a
        ! 6x6 file left over from a single-body run) must invalidate the file
        ! instead of being silently zero-padded by list-directed input.
        READ(10,'(A)',IOSTAT=IOSL) LINE
        IF (IOSL /= 0) THEN
          OK = .FALSE.; EXIT
        END IF
        ROW = 0.
        ! Largest number of values that can be read from the line, capped at
        ! N+1: NREAD == N means "exactly N values", anything else is a size
        ! mismatch (e.g. a 6x6 file left over from a single-body run).
        NREAD = 0
        DO JJ=1,N+1
          READ(LINE,*,IOSTAT=IOSL) ROW(1:JJ)
          IF (IOSL /= 0) EXIT
          NREAD = JJ
        END DO
        IF (NREAD /= N) THEN
          OK = .FALSE.; EXIT
        END IF
        A(II,1:N) = ROW(1:N)
      END DO
      CLOSE(10)
      DEALLOCATE(ROW)
      IF (.NOT. OK) A = 0.
    END SUBROUTINE READ_MAT_N

!   Load the pristine (hydrosCal-computed or hand-edited) additional
!   damping/stiffness.  On first run the legacy file is adopted as the base and
!   copied to BASEFILE, so that adding a user increment later never accumulates.
    SUBROUTINE LOAD_BASE(LEGACY,BASEFILE,N,A)
      CHARACTER(LEN=*),     INTENT(IN)  :: LEGACY, BASEFILE
      INTEGER,              INTENT(IN)  :: N
      REAL, DIMENSION(N,N), INTENT(OUT) :: A
      LOGICAL :: OKB, OKL
      INQUIRE (FILE=TRIM(BASEFILE), EXIST=OKB)
      IF (.NOT. OKB) THEN
        INQUIRE (FILE=TRIM(LEGACY), EXIST=OKL)
        IF (OKL) THEN
          CALL READ_MAT_N(TRIM(LEGACY),N,A,OKL)
          IF (.NOT. OKL) THEN
            WRITE(*,'(A)') ' WARNING: '//TRIM(LEGACY)//' is not a valid '// &
                           'matrix of the expected size, assuming zeros.'
            A = 0.
          END IF
        ELSE
          A = 0.
        END IF
        CALL WRITE_MAT_G(TRIM(BASEFILE),A)
      ELSE
        CALL READ_MAT_N(TRIM(BASEFILE),N,A,OKB)
        IF (.NOT. OKB) THEN
          WRITE(*,'(A)') ' WARNING: '//TRIM(BASEFILE)//' is unreadable or has the wrong size,'// &
                         ' assuming zeros (the file is rewritten).'
          A = 0.
          CALL WRITE_MAT_G(TRIM(BASEFILE),A)
        END IF
      END IF
    END SUBROUTINE LOAD_BASE

!   -------------------------------------------------------------------------
!   Results summary written to results/Summary.dat and echoed on screen:
!
!     1.Model Summary            model name, symmetry, node/panel counts
!     2.Hydrostatic Summary      2.1 floating position + GM
!                                2.2 displacement, waterplane area, hull inertia
!                                2.3 still-water stiffness (heave / roll / pitch)
!     4.Inertia data             only when the chain computes RAOs: the three
!                                matrices postProc puts in the equation of
!                                motion (mass, additional damping, added
!                                stiffness).  "If any": a block that is all
!                                zeros is not printed.
!
!   All quantities have the same origin as the matrices written next to them:
!   XB/YB/ZB are buoyancy centres in the model frame, XG/YG/ZG the reference
!   point (COG) of the body, and GM = KH(rr)/(rho*g*displacement), which is
!   BM + zB - zG by construction of KH.
!   -------------------------------------------------------------------------
    SUBROUTINE WRITE_SUMMARY()

      INTEGER :: IB, IP, IQ, JQ, IDS
      REAL    :: VSUM, GMX, GMY
      CHARACTER(LEN=260) :: FNAME
      CHARACTER(LEN=200) :: DBNAME, MDLNAME
      CHARACTER(LEN=2000) :: LN
      CHARACTER(LEN=13)  :: LABEL(3)
      LOGICAL :: DO_RAO

      ! ---- model / body names ---------------------------------------------
      DBNAME = TRIM(ID%ID)
      DO IP=LEN_TRIM(DBNAME),1,-1
        IF ((DBNAME(IP:IP)=='/') .OR. (DBNAME(IP:IP)=='\')) THEN
          DBNAME = DBNAME(IP+1:)
          EXIT
        END IF
      END DO
      MDLNAME = TRIM(DSCRPT%ID)
      !  "preProc.exe" is normally started inside the model directory, where the
      !  basename above is just "." - fall back to the model name, which is what
      !  the directory is usually called anyway.
      IF ((LEN_TRIM(DBNAME) == 0) .OR. (TRIM(DBNAME) == '.')) DBNAME = MDLNAME

      ! ---- does the chain build the equation of motion? --------------------
      DO_RAO = (Cal%OptOUTPUT%Switch_RAO == 1) .OR. &
               (Cal%OptOUTPUT%Switch_SourceDistr == 1)

      FNAME = TRIM(ID%ID(1:ID%lID))//'/results/Summary.dat'
      CALL ENSURE_DIR(TRIM(ID%ID)//'/results')
      OPEN(NEWUNIT=USUM,FILE=FNAME,ACTION='WRITE',STATUS='REPLACE')

      CALL OUT('1.Model Summary')
      CALL OUT('  DB name  is              : '//TRIM(DBNAME))
      CALL OUT('  Model name is            : '//TRIM(MDLNAME))
      WRITE(LN,'(A,I0,1X,I0)') '  Symm of model is         : ', Mesh%Isym, Nb
      CALL OUT(TRIM(LN))
      CALL OUT(' ')
      WRITE(LN,'(A,I0)') '  Total model node number is : ', Mesh%Npoints
      CALL OUT(TRIM(LN))
      WRITE(LN,'(A,I0)') '  Total model panel number is: ', Mesh%Npanels
      CALL OUT(TRIM(LN))
      CALL OUT(' ')

      CALL OUT('2.Hydrostatic Summary')
      DO IB=1,Nb
        IDS = 6*(IB-1)
        IF (Nb > 1) THEN
          WRITE(LN,'(A,I0,A)') ' -- Body ',IB,' --'
          CALL OUT(TRIM(LN))
        END IF

        CALL OUT(' 2.1 Basic Floating')
        WRITE(LN,'(A,F9.3,A,F9.3)') '  XB m = ', XBB(IB)+CG(1,IB), '; XG m = ', CG(1,IB)
        CALL OUT(TRIM(LN))
        WRITE(LN,'(A,F9.3,A,F9.3)') '  YB m = ', YBB(IB)+CG(2,IB), '; YG m = ', CG(2,IB)
        CALL OUT(TRIM(LN))
        WRITE(LN,'(A,F9.3,A,F9.3)') '  ZB m = ', ZBB(IB), '; ZG m = ', CG(3,IB)
        CALL OUT(TRIM(LN))
        IF (VOL(IB) > 0.) THEN
          GMX = KHG(IDS+4,IDS+4)/(RHO*G*VOL(IB))
          GMY = KHG(IDS+5,IDS+5)/(RHO*G*VOL(IB))
        ELSE
          GMX = 0.; GMY = 0.
        END IF
        WRITE(LN,'(A,F9.3)') '  GMX m : ', GMX
        CALL OUT(TRIM(LN))
        WRITE(LN,'(A,F9.3)') '  GMY m : ', GMY
        CALL OUT(TRIM(LN))

        CALL OUT(' 2.2 Hull inertia based on input model')
        WRITE(LN,'(A,E15.7)') '  Displacement m3: ', VOL(IB)
        CALL OUT(TRIM(LN))
        WRITE(LN,'(A,E15.7)') '  Water plane area m2: ', SFB(IB)
        CALL OUT(TRIM(LN))
        LABEL = (/'  IX kgm2:   ','  IY kgm2:   ','  IZ kgm2:   '/)
        DO IQ=1,3
          WRITE(LN,'(A,3E15.7)') LABEL(IQ), &
               (MING(IDS+3+IQ,IDS+3+JQ),JQ=1,3)
          CALL OUT(TRIM(LN))
        END DO

        CALL OUT(' 2.3 Still water stiffness')
        WRITE(LN,'(A,3E15.7)') '  Z  N:      ', (KHG(IDS+3,IDS+2+JQ),JQ=1,3)
        CALL OUT(TRIM(LN))
        WRITE(LN,'(A,3E15.7)') '  RX N/rad:  ', (KHG(IDS+4,IDS+2+JQ),JQ=1,3)
        CALL OUT(TRIM(LN))
        WRITE(LN,'(A,3E15.7)') '  RY N/rad:  ', (KHG(IDS+5,IDS+2+JQ),JQ=1,3)
        CALL OUT(TRIM(LN))
        CALL OUT(' ')
      END DO

      IF (DO_RAO) THEN
        CALL OUT('4.Inertia data')
        IF (HASUSER) THEN
          CALL OUT('  Mass/inertia matrix, kg and kg.m2   (Mechanics/Inertia.dat, from '// &
                   TRIM(FILELIST)//')')
        ELSE
          CALL OUT('  Mass/inertia matrix, kg and kg.m2   (Mechanics/Inertia.dat, '// &
                   'displacement x rho)')
        END IF
        DO IQ=1,NDIM
          WRITE(LN,'(100E15.7)') (MASS(IQ,JQ),JQ=1,NDIM)
          CALL OUT(TRIM(LN))
        END DO
        IF (MAXVAL(ABS(BASED)) > 0.) THEN
          CALL OUT('  Additional damping matrix, N.s/m and N.m.s/rad   (Mechanics/Badd.dat)')
          DO IQ=1,NDIM
            WRITE(LN,'(100E15.7)') (BASED(IQ,JQ),JQ=1,NDIM)
            CALL OUT(TRIM(LN))
          END DO
        END IF
        IF (MAXVAL(ABS(BASEM)) > 0.) THEN
          CALL OUT('  Added stiffness matrix, N/m and N.m/rad   (Mechanics/Km.dat)')
          DO IQ=1,NDIM
            WRITE(LN,'(100E15.7)') (BASEM(IQ,JQ),JQ=1,NDIM)
            CALL OUT(TRIM(LN))
          END DO
        END IF
        CALL OUT(' ')
      END IF

      CLOSE(USUM)

    END SUBROUTINE WRITE_SUMMARY

!   One line of the summary file.  Deliberately NOT echoed: the console report
!   above carries the same values in a compact form, and the matrices belong in
!   the file where a script can read them.
    SUBROUTINE OUT(TXT)
      CHARACTER(LEN=*), INTENT(IN) :: TXT
      WRITE(USUM,'(A)') TRIM(TXT)
    END SUBROUTINE OUT

    END SUBROUTINE RUN_HYDROSTATIC

END MODULE M_HYDROSTATIC
