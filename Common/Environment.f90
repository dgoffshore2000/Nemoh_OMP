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
!     - ReadTEnvironment rewritten with a tolerant tokeniser
!       (NEXT_ENV_TOKEN): trailing "! ..." comments are ignored and
!       the wave measurement point is optional (default: origin).
!     - A block header is told apart from data by its token count.
!     - Nite is no longer reset to 0 before it is checked.
!--------------------------------------------------------------------------------------

MODULE MEnvironment

  USE Elementary_functions, ONLY: CIH, SIH,X0,CIH_Vect,SIH_Vect

  IMPLICIT NONE

  ! Definition of TYPE Environment
  TYPE TEnvironment
    REAL :: RHO         ! Sea water density
    REAL :: G           ! Gravity constant
    REAL :: Depth       ! Water depth
    REAL :: Xeff, Yeff  ! Coordinates of point where the incident wave is measured
  END TYPE TEnvironment

CONTAINS

  SUBROUTINE ReadTEnvironment(Environment, file)
    ! Read Environment data from file
    !
    ! Layout:  <header> / RHO / G / DEPTH / [XEFF YEFF] / <bodies header>
    ! The wave measurement point is OPTIONAL: when the line after the depth does
    ! not hold a pair of numbers it belongs to the next block and both values
    ! default to 0 (incident wave measured at the origin).  Trailing "! ..."
    ! comments are ignored, so "1025.  ! density" is valid.

    CHARACTER(LEN=*),   INTENT(IN)  :: file
    TYPE(TEnvironment), INTENT(OUT) :: Environment

    INTEGER             :: u, ios
    CHARACTER(LEN=1024) :: line

    OPEN(NEWUNIT=u, FILE=file, FORM='FORMATTED', STATUS='OLD')

    Environment%Xeff = 0.
    Environment%Yeff = 0.

    READ(u,'(A)',IOSTAT=ios) line                 ! header
    CALL READ_ENV_NUMBER(u, Environment%RHO,   'density')
    CALL READ_ENV_NUMBER(u, Environment%G,     'gravity')
    CALL READ_ENV_NUMBER(u, Environment%Depth, 'depth')

    READ(u,'(A)',IOSTAT=ios) line
    IF (ios /= 0) THEN
      WRITE(*,'(A)') ' ERROR: Nemoh.cal ends after the water depth.'
      CALL FLUSH(6)   ! stdout first: the message above must not be lost
      ERROR STOP 1
    END IF
    CALL STRIP_COMMENT_ENV(line)
    IF (COUNT_ENV_VALUES(line) == 2) THEN
      READ(line,*) Environment%Xeff, Environment%Yeff
    END IF

    CLOSE(u)

  CONTAINS

    SUBROUTINE READ_ENV_NUMBER(U, VAL, WHAT)
      INTEGER,          INTENT(IN)  :: U
      REAL,             INTENT(OUT) :: VAL
      CHARACTER(LEN=*), INTENT(IN)  :: WHAT
      CHARACTER(LEN=1024) :: s
      INTEGER :: ios2
      READ(U,'(A)',IOSTAT=ios2) s
      IF (ios2 /= 0) THEN
        WRITE(*,'(A,A,A)') ' ERROR: Nemoh.cal ends before ', TRIM(WHAT), '.'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      END IF
      CALL STRIP_COMMENT_ENV(s)
      READ(s,*,IOSTAT=ios2) VAL
      IF (ios2 /= 0) THEN
        WRITE(*,'(A,A,A,A)') ' ERROR: cannot read ', TRIM(WHAT), ' from: ', TRIM(s)
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      END IF
    END SUBROUTINE READ_ENV_NUMBER

    SUBROUTINE STRIP_COMMENT_ENV(S)
      CHARACTER(LEN=*), INTENT(INOUT) :: S
      INTEGER :: i, n
      n = LEN_TRIM(S)
      DO i = 1, n
        IF (S(i:i) == '!' .OR. S(i:i) == '#') THEN
          S(i:) = ' '
          EXIT
        END IF
      END DO
    END SUBROUTINE STRIP_COMMENT_ENV

    INTEGER FUNCTION COUNT_ENV_VALUES(S)
      ! Number of numeric tokens on S; a leading non-numeric token ("--- ...")
      ! gives 0, which is how a block header is told apart from data.
      CHARACTER(LEN=*), INTENT(IN) :: S
      INTEGER :: p
      REAL    :: x
      LOGICAL :: ok
      COUNT_ENV_VALUES = 0
      p = 1
      DO
        CALL NEXT_ENV_TOKEN(S, p, x, ok)
        IF (.NOT. ok) EXIT
        COUNT_ENV_VALUES = COUNT_ENV_VALUES + 1
        IF (COUNT_ENV_VALUES > 64) EXIT
      END DO
    END FUNCTION COUNT_ENV_VALUES

    SUBROUTINE NEXT_ENV_TOKEN(S, P, X, OK)
      CHARACTER(LEN=*), INTENT(IN)    :: S
      INTEGER,          INTENT(INOUT) :: P
      REAL,             INTENT(OUT)   :: X
      LOGICAL,          INTENT(OUT)   :: OK
      INTEGER :: n, q, ios2
      X  = 0.
      OK = .FALSE.
      n  = LEN_TRIM(S)
      DO WHILE (P <= n)
        IF (S(P:P)/=' ' .AND. S(P:P)/=ACHAR(9) .AND. S(P:P)/=',') EXIT
        P = P + 1
      END DO
      IF (P > n) RETURN
      q = P
      DO WHILE (q <= n)
        IF (S(q:q)==' ' .OR. S(q:q)==ACHAR(9) .OR. S(q:q)==',') EXIT
        q = q + 1
      END DO
      READ(S(P:q-1),*,IOSTAT=ios2) X
      P  = q
      OK = (ios2 == 0)
    END SUBROUTINE NEXT_ENV_TOKEN

  END SUBROUTINE


  REAL FUNCTION Wavenumber(w, Environment)
    ! Calculate wave number for frequency w and given depth
    ! To be merge with X0 on Elementary_functions.

    REAL,               INTENT(IN) :: w
    TYPE(TEnvironment), INTENT(IN) :: Environment

    REAL :: k0,x0,xg,xd,xc
    INTEGER,PARAMETER :: Nitemx=10000
    INTEGER :: Nite

    Wavenumber=w*w/Environment%g
    x0=Wavenumber*Environment%Depth
    IF ((x0.LE.20.).AND.(x0.GT.0.)) THEN
      xg=0.
      xd=x0
      Nite=0
      DO WHILE ((Nite.LT.Nitemx).AND.((x0-xg*TANH(xg))*(x0-xd*TANH(xd)).GT.0.))
        xg=xd
        xd=2.*xd
        Nite=Nite+1
      END DO
      ! Nite used to be reset to 0 here, BEFORE the check below, which made that
      ! check dead code: a bracketing loop that ran out of iterations would then
      ! be followed by a bisection on a bracket that never changed sign.  Check
      ! first, then reset so the bisection gets its own budget.
      IF (Nite.GE.Nitemx) THEN
        WRITE(*,*) 'Error: unable to find the wavenumber'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      END IF
      Nite=0
      xc=0.5*(xd+xg)
      DO WHILE ((Nite.LT.Nitemx).AND.(ABS(xd-xg)/ABS(xc).GE.1.0E-06))
        xc=0.5*(xd+xg)
        IF ((x0-xg*TANH(xg))*(x0-xc*TANH(xc)).GT.0.) THEN
          xg=xc
        ELSE
          xd=xc
        END IF
        Nite=Nite+1
      END DO
      IF (Nite.GE.Nitemx) THEN
        WRITE(*,*) 'Error: unable to find the wavenumber'
        CALL FLUSH(6)   ! stdout first: the message above must not be lost
        ERROR STOP 1
      END IF
      Wavenumber=xc/Environment%Depth
    END IF
  END FUNCTION Wavenumber

  FUNCTION Fun_Dispersion(k,D,g)  result(ww)
        REAL, INTENT(IN) :: k,D,g
        REAL ww
        IF ((D == 0.) .OR. (k*D >= 20)) THEN
        ww=SQRT(g*k)
        ELSE
        ww=SQRT(g*k*tanh(k*D))
        ENDIF
  END FUNCTION

  FUNCTION Fun_inverseDispersion(w,D,g) result(wavenumber)
        !inverse of dispersion relation
        !should be same as the Wavenumber function above

        REAL, INTENT(IN) :: w,D,g
        REAL             :: wavenumber

        IF ((D == 0.) .OR. (w**2*D/g >= 20)) THEN
          wavenumber = w**2/g
        ELSE
          wavenumber = X0(w**2*D/g)/D
          ! X0(y) returns the solution of y = x * tanh(x)
        END IF
        RETURN
  END Function

  FUNCTION FunVect_inverseDispersion(Nw,w,D,g) result(wavenumber)
        !inverse of dispersion relation
        !should be same as the Wavenumber function above

        INTEGER,            INTENT(IN) :: Nw
        REAL,               INTENT(IN) :: D,g
        REAL,DIMENSION(Nw), INTENT(IN) :: w
        INTEGER                        :: Iw
        REAL,DIMENSION(Nw)             :: wavenumber
        DO Iw=1,Nw
             IF ((D == 0.) .OR. (w(Iw)**2*D/g >= 20)) THEN
               wavenumber(Iw) = w(Iw)**2/g
             ELSE
               wavenumber(Iw) = X0(w(Iw)**2*D/g)/D
               ! X0(y) returns the solution of y = x * tanh(x)
             END IF
        ENDDO
        RETURN
  END Function


  !-----------------------------------------------------------------------------
  !  Phase reference of the first-order complex results.
  !
  !  Every complex amplitude NEMOH stores is expressed per unit incident wave
  !  measured at (XEFF, YEFF), the "wave measurement point" of the environment
  !  block.  AQWA, on the other hand, references the phase to the centre of
  !  gravity of the body.  Moving the reference from one point to the other is a
  !  constant rotation of the complex amplitude, the same for every DOF of that
  !  body:
  !
  !      eta = sin(k*wbar - wt),  wbar = (x-Xeff)cos(beta) + (y-Yeff)sin(beta)
  !      =>   Z_origin = Z_cog * exp(-i*k*r_c)
  !      =>   phase_cog = phase_origin + k*[ (xg-Xeff)cos(beta) + (yg-Yeff)sin(beta) ]
  !
  !  Only the argument changes; the magnitude is untouched, which is why the
  !  writers shift the phase column instead of multiplying the complex value
  !  (a complex multiply would wobble the last bit of the magnitude).
  !-----------------------------------------------------------------------------

  FUNCTION Phase_Ref_Shift(Environment,w,beta,Xg,Yg) RESULT(dphi)

    TYPE(TEnvironment), INTENT(IN) :: Environment
    REAL,               INTENT(IN) :: w, beta, Xg, Yg
    REAL                           :: dphi, k

    k    = Fun_inverseDispersion(w, Environment%Depth, Environment%G)
    dphi = k*( (Xg-Environment%Xeff)*COS(beta) + (Yg-Environment%Yeff)*SIN(beta) )

  END FUNCTION Phase_Ref_Shift

  FUNCTION Shifted_Phase(Z, dphi) RESULT(ph)
    ! Argument of Z [rad] seen from the new phase reference, reduced to (-PI, PI].
    ! A zero shift returns ATAN2 unchanged, bit for bit: the default run has to
    ! reproduce the historical files exactly.

    COMPLEX, INTENT(IN) :: Z
    REAL,    INTENT(IN) :: dphi
    REAL                :: ph
    REAL, PARAMETER     :: PIE = 3.14159265358979323846, TWO_PIE = 2.*PIE

    ph = ATAN2(AIMAG(Z), REAL(Z))
    IF (dphi == 0.) RETURN
    ph = MODULO(ph + dphi + PIE, TWO_PIE) - PIE

  END FUNCTION Shifted_Phase

  SUBROUTINE Compute_Wave(k,w,beta,x,y,z,Phi,p,Vx,Vy,Vz,Environment)
    ! Calculate the complex potential, pressure and fluid velocities for a regular wave eta=sin(k*wbar-wt)

    REAL :: k,w,beta,x,y,z
    COMPLEX :: Phi,p,Vx,Vy,Vz
    TYPE(TEnvironment) :: Environment
    REAL :: wbar
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)

    wbar=(x-Environment%XEFF)*COS(Beta)+(y-Environment%YEFF)*SIN(Beta)
    Phi=-II*Environment%g/w*CIH(k,z,Environment%Depth)*CEXP(II*k*wbar)
    p=Environment%rho*Environment%g*CIH(k,z,Environment%Depth)*CEXP(II*k*wbar)
    Vx=Environment%g/w*k*COS(beta)*CIH(k,z,Environment%Depth)*CEXP(II*k*wbar)
    Vy=Environment%g/w*k*SIN(beta)*CIH(k,z,Environment%Depth)*CEXP(II*k*wbar)
    Vz=-II*Environment%g/w*k*SIH(k,z,Environment%Depth)*CEXP(II*k*wbar)
  END SUBROUTINE Compute_wave

  SUBROUTINE COMPUTE_INC_POTENTIAL_VELOCITY(k,w,beta,                         &
                                  XM,Npanels,XM_ADD,NP_Add,                   &
                                  Environment,Isym,Potential,Velocity)
    ! Calculate the complex potential, and fluid velocities for a regular wave eta=sin(k*wbar-wt)
    ! INPUT/OUTPUT
    REAL,                                INTENT(IN) :: k,w,beta
    TYPE(TEnvironment),                  INTENT(IN) :: Environment
    INTEGER,                             INTENT(IN) :: Npanels,NP_Add
    INTEGER,                             INTENT(IN) :: Isym             !1=symmetry
    REAL,DIMENSION(Npanels,3),           INTENT(IN) :: XM
    REAL,DIMENSION(NP_Add,3),            INTENT(IN) :: XM_Add
        COMPLEX,DIMENSION((Npanels+NP_Add)*2**Isym),   INTENT(OUT):: Potential
    COMPLEX,DIMENSION((Npanels+NP_Add)*2**Isym,3), INTENT(OUT):: Velocity
    !Local var
    INTEGER                             :: NPTOT
    REAL,DIMENSION(Npanels+NP_Add)      :: wbar,QZ,dzQZ
    REAL,DIMENSION(Npanels+NP_Add,3)    :: XM_ALL
    COMPLEX,PARAMETER                   :: II=CMPLX(0.,1.)
    NPTOT=Npanels+NP_Add
    XM_ALL(1:Npanels,:)=XM
    IF (NP_Add>0)  THEN
    XM_ALL(Npanels+1:NPanels+NP_Add,:)=XM_Add
    ENDIF
    QZ=CIH_Vect(k,XM_ALL(:,3),Environment%Depth,Npanels+NP_Add)
    dzQZ=k*SIH_Vect(k,XM_ALL(:,3),Environment%Depth,Npanels+NP_Add)

    wbar=(XM_ALL(:,1)-Environment%XEFF)*COS(beta)+(XM_ALL(:,2)-Environment%YEFF)*SIN(beta)
    Potential(1:NPTOT)=-II*Environment%g/w*QZ*CEXP(II*k*wbar)

    Velocity(1:NPTOT,1)=Environment%g/w*k*COS(beta)*QZ*CEXP(II*k*wbar)
    Velocity(1:NPTOT,2)=Environment%g/w*k*SIN(beta)*QZ*CEXP(II*k*wbar)
    Velocity(1:NPTOT,3)=-II*Environment%g/w*dzQZ*CEXP(II*k*wbar)
    IF (ISYM==1)THEN
    wbar=(XM_ALL(:,1)-Environment%XEFF)*COS(beta)+(-XM_ALL(:,2)-Environment%YEFF)*SIN(beta)
    Potential(NPTOT+1:2*NPTOT)=-II*Environment%g/w*QZ*CEXP(II*k*wbar)
    Velocity(NPTOT+1:2*NPTOT,1)=Environment%g/w*k*COS(beta)*QZ*CEXP(II*k*wbar)
    Velocity(NPTOT+1:2*NPTOT,2)=Environment%g/w*k*SIN(beta)*QZ*CEXP(II*k*wbar)
    Velocity(NPTOT+1:2*NPTOT,3)=-II*Environment%g/w*dzQZ*CEXP(II*k*wbar)
    ENDIF

  END SUBROUTINE COMPUTE_INC_POTENTIAL_VELOCITY

END MODULE
