!--------------------------------------------------------------------------------------
!
!    Copyright (C) 2026 - Gao Wei
!
!    Part of Nemoh_OMP, a fork of NEMOH.  This file does not exist upstream;
!    the routines it holds are either new or taken from NEMOH sources, and the
!    parts taken from NEMOH stay under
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
!--------------------------------------------------------------------------------------
!
!   Binary container for the two large program-to-program hand-over files:
!
!       Normalvelocities.dat          preProc  ->  solver
!       results/PanelVelocity.dat     solver   ->  postProc
!
!   Both are written once, read once, and carry 10^6-10^7 numbers.  List-directed
!   ASCII costs about 10 bytes per number and, much worse, a formatted conversion
!   per number: on the FPU case (4240 panel rows x 1095 problems) the 158 MB
!   Normalvelocities.dat needed 73.8 s to be read back, and the 577 MB
!   PanelVelocity.dat needed 22-29 s to be written plus 15 s to be read.
!   Unformatted stream transfer moves the same data as raw bytes: 37 MB and
!   148 MB, at disk speed.
!
!   Layout of every file built with this module (all values little/big-endian as
!   the writing machine, no record markers - ACCESS='STREAM'):
!
!       char(8)   BIN_SIG            signature, tells a binary file from the
!                                    historical ASCII one
!       char(8)   tag                'NVEL' / 'PVEL', tells the two apart
!       int32     BIN_CSIZE          bytes per COMPLEX in this build; a file
!                                    written in single precision is refused by a
!                                    double-precision build instead of being
!                                    silently misread
!       ...       payload            writer and reader define it, see the
!                                    comments next to each WRITE
!       char(8)   BIN_END            sentinel
!
!   The trailing sentinel is what makes the format self-checking: a truncated
!   write (killed process, full disk) or a payload whose length does not match
!   what the reader expects both leave the read position in the wrong place, so
!   the sentinel is not found.  That failure mode is precisely the one that
!   produced NaN in the first attempt at a binary PanelVelocity.dat, where a
!   silent misread left the velocity array partially filled.
!
!   All three programs of one run must share the same default REAL precision
!   (NEMOH_DOUBLE_PRECISION); the BIN_CSIZE field enforces it at run time.
!
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: compact binary container for the stage-to-stage
!       data files.
!     - BIN_WRITE_HEAD / BIN_WRITE_END / BIN_OPEN_READ are used by
!       preProc, the solver, postProc and the QTF stages.
!--------------------------------------------------------------------------------------

MODULE MBinary
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT32
  IMPLICIT NONE
  PRIVATE

  CHARACTER(LEN=8), PARAMETER :: BIN_SIG = 'NEMOHBIN'
  CHARACTER(LEN=8), PARAMETER :: BIN_END = 'NEMOHEND'

  ! Bytes per default COMPLEX / REAL.  Default REAL is 4 bytes unless the build
  ! asks for double precision, which only CMakeLists.txt can decide.
#ifdef NEMOH_DOUBLE_PRECISION
  INTEGER, PARAMETER :: BIN_CSIZE = 16
#else
  INTEGER, PARAMETER :: BIN_CSIZE = 8
#endif
  INTEGER, PARAMETER :: BIN_RSIZE = BIN_CSIZE/2
  INTEGER, PARAMETER :: BIN_ISIZE = 4

  ! BIN_OPEN_READ outcomes
  INTEGER, PARAMETER :: BIN_OK      = 0     ! ours, positioned after the header
  INTEGER, PARAMETER :: BIN_LEGACY  = 1     ! not ours (ASCII file, or no file)
  INTEGER, PARAMETER :: BIN_CORRUPT = 2     ! ours but unusable (precision mismatch)

  PUBLIC :: BIN_SIG, BIN_END, BIN_CSIZE, BIN_RSIZE, BIN_ISIZE
  PUBLIC :: BIN_OK, BIN_LEGACY, BIN_CORRUPT
  PUBLIC :: BIN_WRITE_HEAD, BIN_WRITE_END, BIN_CHECK_END, BIN_OPEN_READ

CONTAINS

  !----------------------------------------------------------------------------------
  !  Stamp the header.  The tag is blank padded to 8 characters, so a shorter
  !  literal ('NVEL') still occupies exactly 8 bytes.
  !----------------------------------------------------------------------------------
  SUBROUTINE BIN_WRITE_HEAD (u, tag)
    INTEGER,          INTENT(IN) :: u
    CHARACTER(LEN=*), INTENT(IN) :: tag
    CHARACTER(LEN=8) :: t8

    t8 = tag
    WRITE(u) BIN_SIG, t8, INT(BIN_CSIZE, INT32)

  END SUBROUTINE BIN_WRITE_HEAD

  !----------------------------------------------------------------------------------
  !  Trailing sentinel.
  !----------------------------------------------------------------------------------
  SUBROUTINE BIN_WRITE_END (u)
    INTEGER, INTENT(IN) :: u

    WRITE(u) BIN_END

  END SUBROUTINE BIN_WRITE_END

  !----------------------------------------------------------------------------------
  !  Verify the sentinel.  .FALSE. means the file was truncated or was read with
  !  the wrong layout; the message says which, the caller decides whether to stop.
  !----------------------------------------------------------------------------------
  LOGICAL FUNCTION BIN_CHECK_END (u, nam)
    INTEGER,          INTENT(IN) :: u
    CHARACTER(LEN=*), INTENT(IN) :: nam
    CHARACTER(LEN=8) :: e8
    INTEGER :: ios

    BIN_CHECK_END = .FALSE.
    READ(u, IOSTAT=ios) e8
    IF (ios /= 0) THEN
      WRITE(*,'(3A)') '  [err]   ', TRIM(nam), ': file ends before the sentinel (truncated write?)'
      RETURN
    END IF
    IF (e8 /= BIN_END) THEN
      WRITE(*,'(3A)') '  [err]   ', TRIM(nam), ': sentinel missing (payload layout mismatch)'
      RETURN
    END IF
    BIN_CHECK_END = .TRUE.

  END FUNCTION BIN_CHECK_END

  !----------------------------------------------------------------------------------
  !  Open a candidate binary file and read its header.
  !
  !    istat = BIN_OK       u is open and positioned on the payload
  !    istat = BIN_LEGACY   the file is not one of ours (or does not exist); u is
  !                         closed again, the caller falls back to the ASCII path
  !    istat = BIN_CORRUPT  signature recognised but the payload cannot be decoded
  !                         (precision mismatch).  A message has been printed.
  !----------------------------------------------------------------------------------
  SUBROUTINE BIN_OPEN_READ (nam, u, tag, istat)
    CHARACTER(LEN=*), INTENT(IN)  :: nam
    INTEGER,          INTENT(OUT) :: u
    CHARACTER(LEN=*), INTENT(OUT) :: tag
    INTEGER,          INTENT(OUT) :: istat
    CHARACTER(LEN=8) :: sig, t8
    INTEGER(INT32)   :: cs
    INTEGER          :: ios

    u     = -1
    tag   = ' '
    istat = BIN_LEGACY

    OPEN(NEWUNIT=u, FILE=nam, ACCESS='STREAM', FORM='UNFORMATTED', &
         ACTION='READ', IOSTAT=ios)
    IF (ios /= 0) THEN
      u = -1
      RETURN                       ! missing file: the ASCII path reports it
    END IF

    READ(u, IOSTAT=ios) sig
    IF (ios /= 0) THEN             ! shorter than 8 bytes: not a binary file
      CLOSE(u)
      u = -1
      RETURN
    END IF
    IF (sig /= BIN_SIG) THEN       ! historical ASCII file
      CLOSE(u)
      u = -1
      RETURN
    END IF

    READ(u, IOSTAT=ios) t8, cs
    IF (ios /= 0) THEN
      istat = BIN_CORRUPT
    ELSE IF (cs /= BIN_CSIZE) THEN
      istat = BIN_CORRUPT
      WRITE(*,'(A,I0,A,I0,A)') '  [err]   ', TRIM(nam), ': written with ', cs, &
           ' bytes per complex, this build uses ', BIN_CSIZE, &
           ' - rebuild preProc/solver/postProc with the same precision'
    ELSE
      tag   = t8
      istat = BIN_OK
      RETURN
    END IF

    CLOSE(u)
    u = -1

  END SUBROUTINE BIN_OPEN_READ

END MODULE MBinary
