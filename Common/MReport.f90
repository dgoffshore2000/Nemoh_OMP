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
!   Console layout shared by every executable of the chain.
!
!   Before this module each stage printed its own ad-hoc mixture of
!   "-> something", "[conf] ...", "  [warn] ..." and free-form paragraphs, so the
!   same fact (number of panels, thread count, wave frequencies) appeared two or
!   three times per run and the few lines that mattered were buried.
!
!   Layout rules enforced here:
!     - a banner names the stage and its role, once per process;
!     - numbered sections group the facts by purpose (case / check / solve / write);
!     - key/value rows share one column so the eye can scan the left edge;
!     - long lists (73 frequencies, 9 directions) are printed in full, in columns
!       narrow enough to stay inside the console width;
!     - warnings are counted and summarised, with the detail written to a file;
!     - progress is one pip-style line refreshed in place, never twenty lines.
!
!   Everything is plain ASCII: the Windows console runs in code page 936 by
!   default and UTF-8 box-drawing characters would be mojibake there.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: the reporting layer (banner, section, key = value,
!       item, rule, pip-style progress bar).
!     - The bar glyph is written as GBK bytes so the Chinese Windows
!       console keeps the line width; NEMOH_BAR=ascii falls back.
!     - Every line writer flushes, so an ERROR STOP cannot print above
!       the message it belongs to.
!
!     core1.01.1
!     - Startup block also states the licence the binary is conveyed under:
!       GPLv3, no warranty, Corresponding Source required with any binary,
!       plus the Apache-2.0 attribution of libDelhommeau.  GPLv3 asks a
!       terminal-interactive program to announce this, and a recipient of the
!       executable has the right to know where the source is.  Text only; no
!       numeric path is touched.
!
!     core1.01.2
!     - Version string follows the release that adds the waterline clip
!       (preProcessor/Mesh.f90); the banner names the feature.  Text only.
!--------------------------------------------------------------------------------------

MODULE M_REPORT
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: OUTPUT_UNIT
  USE M_CONFIG, ONLY: CFG_LOG, CFG_PROGRESS
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: REPORT_BANNER, REPORT_SECTION, REPORT_KV, REPORT_ITEM
  PUBLIC :: REPORT_TAG, REPORT_RULE, REPORT_BLANK, REPORT_TITLE, REPORT_LINE
  PUBLIC :: PROGRESS_RESET, PROGRESS_BAR, PROGRESS_FINISH
  PUBLIC :: FMT_HMS, FMT_COUNT, VERBOSE_REQUESTED
  PUBLIC :: REPORT_STARTUP

  ! Identity printed once per process.  Everything that names the software reads
  ! these two strings, so the merged executable and the three separate ones
  ! cannot drift apart.
  CHARACTER(LEN=*), PARAMETER :: SW_TITLE  = 'NEMOH / Nemoh_OMP_core1.01.2'
  CHARACTER(LEN=*), PARAMETER :: SW_ORIGIN = &
       'NEMOH V1.0, LHEEA Lab., Ecole Centrale de Nantes'

  ! Total console width.  78 fits every terminal that is not resized on purpose.
  INTEGER, PARAMETER :: LINE_W = 78
  ! Width of the progress bar in display columns (one glyph per column).  28
  ! leaves room for the count, the percent, the eta and an 8-character note.
  INTEGER, PARAMETER :: BAR_W = 28
  ! Column where the value of a key/value row starts.
  INTEGER, PARAMETER :: KVAL_COL = 20

  REAL(8), SAVE :: T_START    = 0.0_8
  REAL(8), SAVE :: T_BAR_LAST = 0.0_8
  INTEGER, SAVE :: LAST_DECILE = -1
  LOGICAL, SAVE :: BAR_OPEN   = .FALSE.
  ! Bytes of the filled cell, decided once per process (see INIT_BAR_GLYPH).
  CHARACTER(LEN=3), SAVE :: BG_FILL = ACHAR(168)//ACHAR(128)   ! GBK, U+2588
  LOGICAL, SAVE :: BG_READY = .FALSE.
  ! The identification block is printed by the first stage only: NemohAll runs
  ! three stages in one process and three copies of the same text is noise.
  LOGICAL, SAVE :: STARTUP_DONE = .FALSE.

CONTAINS

  !====================================================================================
  !  Stage banner
  !====================================================================================

  ! One banner per process: "  preProc  |  model check" plus the wall-clock time
  ! right-aligned.  It replaces the "=== [tag] start <date>" triple line that the
  ! stages used to print, which duplicated the date twice (banner + solver header).
  !
  ! TOP = .FALSE. opens the stage row inside the block that REPORT_STARTUP has
  ! just written, instead of drawing a second pair of "=" rules: the first stage
  ! of a run then reads as one frame (software / case / stage) rather than two
  ! boxes stacked on top of each other.
  SUBROUTINE REPORT_BANNER(TAG, TITLE, TOP)
    CHARACTER(LEN=*), INTENT(IN) :: TAG
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: TITLE
    LOGICAL, INTENT(IN), OPTIONAL :: TOP

    CHARACTER(LEN=LINE_W) :: head
    CHARACTER(LEN=8)      :: stamp
    INTEGER :: pad
    LOGICAL :: new_frame

    new_frame = .TRUE.
    IF (PRESENT(TOP)) new_frame = TOP

    CALL CLOCK_TEXT(stamp)
    IF (PRESENT(TITLE)) THEN
      head = '  '//TRIM(TAG)//'  |  '//TRIM(TITLE)
    ELSE
      head = '  '//TRIM(TAG)
    END IF
    pad = LINE_W - LEN_TRIM(head) - LEN_TRIM(stamp)
    IF (pad < 1) pad = 1

    IF (new_frame) THEN
      WRITE(OUTPUT_UNIT,'(A)') ''
      WRITE(OUTPUT_UNIT,'(A)') REPEAT('=',LINE_W)
    END IF
    WRITE(OUTPUT_UNIT,'(A)') TRIM(head)//REPEAT(' ',pad)//TRIM(stamp)
    WRITE(OUTPUT_UNIT,'(A)') REPEAT('=',LINE_W)
    CALL FLUSH(OUTPUT_UNIT)
  END SUBROUTINE REPORT_BANNER

  !====================================================================================
  !  Identification block: what this program is, what it computes, where it runs
  !
  !  Printed first, once per process, before the stage banner.  The working
  !  directory is repeated in full because a run started from a GUI, a batch file
  !  or a scheduler leaves no other trace of which folder was solved: Nemoh.cal
  !  only carries names relative to that folder, so "which case am I looking at"
  !  used to be answerable only by scrolling back to the shell prompt.
  !====================================================================================
  SUBROUTINE REPORT_STARTUP(CASEDIR, PRINTED)
    CHARACTER(LEN=*), INTENT(IN) :: CASEDIR
    LOGICAL, INTENT(OUT), OPTIONAL :: PRINTED

    CHARACTER(LEN=1024) :: cwd
    INTEGER :: st

    IF (PRESENT(PRINTED)) PRINTED = .FALSE.
    IF (STARTUP_DONE) RETURN
    STARTUP_DONE = .TRUE.
    IF (PRESENT(PRINTED)) PRINTED = .TRUE.

    CALL GETCWD(cwd, st)
    IF (st /= 0) cwd = '(unknown)'

    WRITE(OUTPUT_UNIT,'(A)') REPEAT('=',LINE_W)
    WRITE(OUTPUT_UNIT,'(A)') '  '//SW_TITLE//'   boundary-element hydrodynamics'
    CALL REPORT_RULE()
    CALL REPORT_KV('origin', SW_ORIGIN)
    CALL REPORT_ITEM('(2014-2022), released under the GNU GPL v3.')
    CALL REPORT_ITEM('Extended and maintained as Nemoh_OMP 1.0 ... 1.75.')
    CALL REPORT_ITEM('core1.01.2: waterline mesh clip, optional libDelhommeau Green kernels')
    !  Licence rows.  GPLv3 asks a program with terminal interaction to announce
    !  the licence, the absence of warranty and the freedom to redistribute; it
    !  also gives anyone who receives the executable the right to the
    !  Corresponding Source.  Saying so once, here, costs four lines and answers
    !  the question before it is asked.  libDelhommeau is Apache-2.0 and its
    !  notice has to travel with the binary as well.
    CALL REPORT_KV('license', 'GNU GPL v3 or later.  NO WARRANTY.')
    CALL REPORT_ITEM('Redistribution and modification are permitted;')
    CALL REPORT_ITEM('any binary must ship with its Corresponding Source.')
    CALL REPORT_KV('third party', 'libDelhommeau, Apache-2.0')
    CALL REPORT_ITEM('see THIRD_PARTY_NOTICES.txt for the full notice.')

    CALL REPORT_BLANK()
    CALL REPORT_LINE('what it computes')
    CALL REPORT_KV('1st order', 'added mass, damping, excitation force, RAO')
    CALL REPORT_ITEM('hydrostatics: displacement, waterplane, restoring matrix')
    CALL REPORT_KV('mean drift', 'near field (Pinkster) / far field (Kochin)')
    CALL REPORT_KV('2nd order', 'QTF: DUOK / +Pinkster / +HASBO / Full')
    CALL REPORT_ITEM('Full adds the free-surface integral and ASYMP')
    CALL REPORT_KV('multi body', '6N DOF, results split per body')

    CALL REPORT_BLANK()
    CALL REPORT_PATH('work dir', TRIM(cwd))
    IF (TRIM(ADJUSTL(CASEDIR)) == '.' .OR. LEN_TRIM(CASEDIR) == 0) THEN
      CALL REPORT_PATH('model dir', '.  (the working directory above)')
    ELSE
      CALL REPORT_PATH('model dir', TRIM(CASEDIR))
    END IF
    CALL REPORT_RULE()
    CALL FLUSH(OUTPUT_UNIT)
  END SUBROUTINE REPORT_STARTUP

  !====================================================================================
  !  Sections and rows
  !
  !  Every row emitter flushes.  stdout is block-buffered when it is redirected
  !  to a file or a pipe while stderr is not, so an ERROR STOP used to land in
  !  the log tens of lines ABOVE the message that explains it: measured on
  !  "gq_order = 0", the abort marker was at line 65 and the reason at line 110,
  !  which reads exactly like a crash in the hydrostatics stage.  One flush per
  !  printed row keeps the two streams in order; at 78 bytes a row it is
  !  irrelevant next to the BEM solve.
  !====================================================================================

  ! " -- 2. Case ------..." : one line, no vertical space wasted.
  SUBROUTINE REPORT_SECTION(NUM, TITLE)
    INTEGER, INTENT(IN)           :: NUM
    CHARACTER(LEN=*), INTENT(IN)  :: TITLE
    CHARACTER(LEN=64) :: head
    INTEGER :: n

    WRITE(head,'(A,I0,A,A,A)') ' -- ', NUM, '. ', TRIM(TITLE), ' '
    n = LINE_W - LEN_TRIM(head)
    WRITE(OUTPUT_UNIT,'(A,A)') TRIM(head)//' ', REPEAT('-',MAX(4,n-1))
  END SUBROUTINE REPORT_SECTION

  ! A section header for the stages that do not want to number their sections
  ! (postProc runs a variable number of optional blocks).
  SUBROUTINE REPORT_TITLE(TITLE)
    CHARACTER(LEN=*), INTENT(IN) :: TITLE
    CHARACTER(LEN=64) :: head
    INTEGER :: n

    head = ' -- '//TRIM(TITLE)//' '
    n = LINE_W - LEN_TRIM(head)
    WRITE(OUTPUT_UNIT,'(A,A)') TRIM(head)//' ', REPEAT('-',MAX(4,n-1))
  END SUBROUTINE REPORT_TITLE

  ! "   model          FPU" : values line up in one column, so a block of rows can
  ! be read as a table instead of a paragraph.
  SUBROUTINE REPORT_KV(KEY, VAL)
    CHARACTER(LEN=*), INTENT(IN) :: KEY, VAL
    CHARACTER(LEN=KVAL_COL) :: k

    k = KEY
    WRITE(OUTPUT_UNIT,'(A,A,A)') '   ', k, TRIM(VAL)
    CALL FLUSH(OUTPUT_UNIT)
  END SUBROUTINE REPORT_KV

  ! Same as REPORT_KV, but for values that are long enough to hit the right
  ! margin (absolute paths).  A wrapped path is unreadable and easy to mis-copy,
  ! so the value moves to its own row instead of being cut or folded by the
  ! terminal.
  SUBROUTINE REPORT_PATH(KEY, VAL)
    CHARACTER(LEN=*), INTENT(IN) :: KEY, VAL
    CHARACTER(LEN=KVAL_COL) :: k

    k = KEY
    IF (3 + KVAL_COL + LEN_TRIM(VAL) <= LINE_W) THEN
      WRITE(OUTPUT_UNIT,'(A,A,A)') '   ', k, TRIM(VAL)
    ELSE
      WRITE(OUTPUT_UNIT,'(A,A)') '   ', TRIM(k)
      WRITE(OUTPUT_UNIT,'(A,A)') REPEAT(' ',3+KVAL_COL), TRIM(VAL)
    END IF
    CALL FLUSH(OUTPUT_UNIT)
  END SUBROUTINE REPORT_PATH

  ! A plain row at the value column, for tables that have no key on the left.
  SUBROUTINE REPORT_LINE(TEXT)
    CHARACTER(LEN=*), INTENT(IN) :: TEXT
    WRITE(OUTPUT_UNIT,'(A,A)') '   ', TRIM(TEXT)
    CALL FLUSH(OUTPUT_UNIT)
  END SUBROUTINE REPORT_LINE

  ! A continuation row, aligned under the values of REPORT_KV.
  SUBROUTINE REPORT_ITEM(TEXT)
    CHARACTER(LEN=*), INTENT(IN) :: TEXT
    WRITE(OUTPUT_UNIT,'(A,A)') REPEAT(' ',3+KVAL_COL), TRIM(TEXT)
    CALL FLUSH(OUTPUT_UNIT)
  END SUBROUTINE REPORT_ITEM

  ! "   [ warn]  text" : the tag column is fixed so that warn/info/skip lines form
  ! a readable gutter instead of a ragged left edge.
  SUBROUTINE REPORT_TAG(KIND, TEXT)
    CHARACTER(LEN=*), INTENT(IN) :: KIND, TEXT
    CHARACTER(LEN=4) :: k

    k = REPEAT(' ', MAX(0,4-LEN_TRIM(KIND)))//TRIM(KIND)
    WRITE(OUTPUT_UNIT,'(A,A,A,A)') '   [', k, ']  ', TRIM(TEXT)
    CALL FLUSH(OUTPUT_UNIT)
  END SUBROUTINE REPORT_TAG

  ! "   key            value          value" : three-column header for the timing
  ! and warning tables.
  SUBROUTINE REPORT_TABLE_HEAD(C1, C2, C3)
    CHARACTER(LEN=*), INTENT(IN) :: C1, C2, C3
    CHARACTER(LEN=KVAL_COL) :: a
    CHARACTER(LEN=12)       :: b

    a = C1
    b = C2
    WRITE(OUTPUT_UNIT,'(A,A,A,A)') '   ', a, b, TRIM(C3)
  END SUBROUTINE REPORT_TABLE_HEAD

  SUBROUTINE REPORT_RULE()
    WRITE(OUTPUT_UNIT,'(A)') REPEAT('-',LINE_W)
  END SUBROUTINE REPORT_RULE

  SUBROUTINE REPORT_BLANK()
    WRITE(OUTPUT_UNIT,'(A)') ''
  END SUBROUTINE REPORT_BLANK

  !====================================================================================
  !  Progress: one line, refreshed in place, pip style
  !
  !     [block] x 17                        498/1095   45.5%   eta 00:02:38   w=0.1282
  !
  !  A solid band, no brackets and no ">" head: the filled part is the band, the
  !  rest of the track is blank, exactly like pip's download bar.  The line runs
  !  from column 4 to column 76, so the count, the percent and the eta keep the
  !  same columns for the whole run.
  !
  !  The cell is U+2588 FULL BLOCK, i.e. a double-byte CJK glyph.  It is written
  !  as the *GBK pair* A8 80, not as UTF-8, because that is what the Windows
  !  console in code page 936 and the launcher (which decodes the pipe with
  !  "gbk") both expect.  A UTF-8 console gets E2 96 88 instead, and NEMOH_BAR=
  !  ascii falls back to '#'.  See INIT_BAR_GLYPH.
  !
  !  In "log = file" mode a carriage return would concatenate every update into
  !  one unreadable line of the log, so there the bar degrades to one line per
  !  10 % - still far less noise than the old line every 5 %.
  !====================================================================================

  ! The glyph is only decided once, and only from facts the process can check:
  ! the code page of an attached console, and an explicit override.
  SUBROUTINE INIT_BAR_GLYPH()
    CHARACTER(LEN=16) :: v
    INTEGER :: n

    IF (BG_READY) RETURN
    BG_READY = .TRUE.

    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_BAR', v, n)
    IF (n > 0) THEN
      IF (TRIM(ADJUSTL(v)) == 'ascii') THEN
        BG_FILL = '#'                              ! 1 byte, plain ASCII
        RETURN
      END IF
    END IF

    ! Redirected output is read by a launcher, which decodes with "gbk": keep the GBK
    ! pair there even if the launching console happens to be UTF-8.
    IF (.NOT. BAR_LIVE_OK()) RETURN

#ifdef _WIN32
    ! A real console: follow its code page.  936 -> GBK pair (the default set
    ! above), 65001 -> UTF-8, anything else -> the pair is still the best bet.
    IF (CONSOLE_CP() == 65001) BG_FILL = ACHAR(226)//ACHAR(150)//ACHAR(136)
#endif
  END SUBROUTINE INIT_BAR_GLYPH

  ! Code page of the console this process is attached to, 0 when there is none.
  FUNCTION CONSOLE_CP() RESULT(CP)
    USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT
    INTEGER :: CP

    CP = 0
#ifdef _WIN32
    INTERFACE
      FUNCTION C_GET_CONSOLE_CP() BIND(C, NAME='GetConsoleOutputCP') RESULT(N)
        IMPORT :: C_INT
        INTEGER(C_INT) :: N
      END FUNCTION C_GET_CONSOLE_CP
    END INTERFACE
    CP = INT(C_GET_CONSOLE_CP())
#endif
  END FUNCTION CONSOLE_CP

  SUBROUTINE PROGRESS_RESET()
    CALL INIT_BAR_GLYPH()
    T_START     = WALL()
    T_BAR_LAST  = T_START
    LAST_DECILE = -1
    BAR_OPEN    = .FALSE.
  END SUBROUTINE PROGRESS_RESET

  SUBROUTINE PROGRESS_BAR(DONE, TOTAL, NOTE)
    INTEGER, INTENT(IN) :: DONE, TOTAL
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: NOTE

    ! Long enough for the band at three bytes per column (UTF-8 case); the line
    ! is written back to back to the byte count BUILD_BAR reports, never to the
    ! length of this buffer, which would pad it past the console width.
    CHARACTER(LEN=3*BAR_W+64) :: line
    REAL(8) :: frac
    INTEGER :: decile, nbytes

    IF (TOTAL <= 0) RETURN
    ! "progress = off" wins over everything: not one line, in either mode.
    IF (CFG_PROGRESS <= 0) RETURN
    frac = REAL(DONE,8)/REAL(TOTAL,8)
    frac = MIN(1.0_8, MAX(0.0_8, frac))

    IF (.NOT. BAR_LIVE_OK() .OR. CFG_LOG == 1) THEN
      ! No in-place refresh possible (output redirected to a file or a pipe, or
      ! "log = file"): a carriage return would concatenate every update into one
      ! unreadable line.  Emit at most ten lines instead.
      decile = INT(frac*10.0_8)
      IF (decile == LAST_DECILE) RETURN
      LAST_DECILE = decile
      CALL BUILD_BAR(DONE, TOTAL, frac, NOTE, line, nbytes)
      WRITE(OUTPUT_UNIT,'(A)') TRIM(line)
      RETURN
    END IF

    CALL BUILD_BAR(DONE, TOTAL, frac, NOTE, line, nbytes)
    ! Carriage return + no line feed: the line is rewritten where it stands.
    ! The line is padded to exactly LINE_W columns on purpose - a shorter
    ! replacement would leave the tail of the previous one on screen, a longer
    ! one would wrap.
    WRITE(OUTPUT_UNIT,'(A,A)',ADVANCE='NO') ACHAR(13), line(1:nbytes)
    CALL FLUSH(OUTPUT_UNIT)
    BAR_OPEN = .TRUE.
  END SUBROUTINE PROGRESS_BAR

  ! Close the bar so that whatever comes next does not overwrite it.
  SUBROUTINE PROGRESS_FINISH(DONE, TOTAL, NOTE)
    INTEGER, INTENT(IN) :: DONE, TOTAL
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: NOTE

    CHARACTER(LEN=LINE_W) :: line
    CHARACTER(LEN=24) :: nt

    ! "progress = off" would leave section 2 as an empty header.  One closing line
    ! keeps it meaningful without producing a single update during the loop.
    IF (CFG_PROGRESS <= 0) THEN
      nt = ''
      IF (PRESENT(NOTE)) nt = NOTE
      WRITE(line,'(A,I0,A,I0,A,A)') '   solved ', DONE, ' / ', TOTAL, ' problems ', TRIM(nt)
      WRITE(OUTPUT_UNIT,'(A)') TRIM(line)
      RETURN
    END IF

    IF (CFG_LOG /= 1 .AND. BAR_LIVE_OK()) THEN
      IF (BAR_OPEN) THEN
        WRITE(OUTPUT_UNIT,'(A)') ''
        BAR_OPEN = .FALSE.
      END IF
      RETURN
    END IF
    ! Redirected output: emit the closing line only if the last update was not
    ! already 100 %.  The final PROGRESS_TICK of the loop reaches 100 %, so clearing
    ! LAST_DECILE here would print the same line twice.
    CALL PROGRESS_BAR(DONE, TOTAL, NOTE)
  END SUBROUTINE PROGRESS_FINISH

  SUBROUTINE BUILD_BAR(DONE, TOTAL, FRAC, NOTE, LINE, NBYTES)
    INTEGER, INTENT(IN)  :: DONE, TOTAL
    REAL(8), INTENT(IN)  :: FRAC
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: NOTE
    CHARACTER(LEN=*), INTENT(OUT) :: LINE
    INTEGER, INTENT(OUT) :: NBYTES

    CHARACTER(LEN=3*BAR_W) :: band
    CHARACTER(LEN=5)       :: pct
    CHARACTER(LEN=8)       :: cnt, tot, etas
    CHARACTER(LEN=12)      :: cs
    REAL(8) :: el, eta
    INTEGER :: nfill, n, nn, ns, nb, ncol

    ! A solid band: "nfill" cells of the block glyph and nothing else.  The rest
    ! of the track stays blank, so the bar reads the way pip's download bar does.
    nfill = NINT(FRAC*REAL(BAR_W,8))
    nfill = MIN(BAR_W, MAX(0,nfill))
    nb    = LEN_TRIM(BG_FILL)
    band  = ''
    IF (nfill > 0) band = REPEAT(BG_FILL(1:nb), nfill)

    el  = WALL() - T_START
    IF (FRAC > 0.0_8) THEN
      eta  = el/FRAC*(1.0_8-FRAC)
      etas = FMT_HMS(eta)
    ELSE
      ! Nothing has been timed yet: an estimate of 00:00:00 would read as
      ! "finished in no time", a placeholder reads as "not known yet".
      eta  = 0.0_8
      etas = '--:--:--'
    END IF

    ! Fixed field widths: 00:02:38 keeps the same length forever, and the count
    ! is right-aligned in the width of TOTAL, so "  9/1095" -> "1095/1095" does
    ! not drag the eta and the note sideways as the run progresses.
    WRITE(pct,'(F5.1)') MIN(100.0_8, 100.0_8*FRAC)
    WRITE(tot,'(I0)') TOTAL
    ns = LEN_TRIM(ADJUSTL(tot))
    WRITE(cs,'(I0)') DONE
    cs  = ADJUSTL(cs)
    cnt = REPEAT(' ', MAX(0,ns-LEN_TRIM(cs)))//TRIM(cs)

    LINE = '   '//TRIM(band)//REPEAT(' ',BAR_W-nfill)//'  '// &
           TRIM(cnt)//'/'//TRIM(tot)//'  '//pct//'%   eta '//etas

    ! The note budget is counted in display columns, not in characters: the band
    ! is two or three bytes per column, so LEN_TRIM would overstate the width.
    ncol = 3 + BAR_W + 2 + ns + 1 + ns + 2 + 6 + 7 + 8
    IF (PRESENT(NOTE)) THEN
      IF (LEN_TRIM(NOTE) > 0) THEN
        n = LINE_W - ncol - 3
        IF (n > 4) THEN
          nn   = MIN(n, LEN_TRIM(NOTE))
          LINE = TRIM(LINE)//'   '//NOTE(1:nn)
          ncol = ncol + 3 + nn
        END IF
      END IF
    END IF

    ! Pad to a whole number of display columns - the carriage return needs a
    ! replacement that is at least as wide as the previous line, and the caller
    ! writes exactly NBYTES bytes so the padding never wraps the console.
    n = MAX(0, LINE_W-ncol)
    NBYTES = LEN_TRIM(LINE) + n
    LINE   = TRIM(LINE)//REPEAT(' ',n)
  END SUBROUTINE BUILD_BAR

  !====================================================================================
  !  Small formatters
  !====================================================================================

  ! 00:02:38 - pip prints remaining time the same way, which is easier to read
  ! than "eta 158.3 s" once a run last longer than a couple of minutes.
  FUNCTION FMT_HMS(SEC) RESULT(S)
    REAL(8), INTENT(IN) :: SEC
    CHARACTER(LEN=8)    :: S
    INTEGER :: t, h, m, sec_i

    t = NINT(MAX(SEC,0.0_8))
    IF (t >= 360000) THEN
      ! Beyond 100 h the HH:MM:SS layout no longer fits: give seconds instead.
      WRITE(S,'(I8)') t
      RETURN
    END IF
    h     = t/3600
    t     = t - 3600*h
    m     = t/60
    sec_i = t - 60*m
    WRITE(S,'(I2.2,":",I2.2,":",I2.2)') h, m, sec_i
  END FUNCTION FMT_HMS

  ! 1095 -> "1095", 1234567 -> "1.23E+06": keeps a column narrow for big meshes.
  FUNCTION FMT_COUNT(N) RESULT(S)
    INTEGER, INTENT(IN) :: N
    CHARACTER(LEN=16)   :: S

    IF (ABS(N) < 100000) THEN
      WRITE(S,'(I0)') N
    ELSE
      WRITE(S,'(ES9.2)') REAL(N)
    END IF
  END FUNCTION FMT_COUNT

  ! Verbose mode: the Green-function pre-computation prints the internal timing
  ! breakdown that a normal run keeps to one summary line.  The switch is read
  ! once and cached, so it costs nothing on the hot path.
  FUNCTION VERBOSE_REQUESTED() RESULT(ON)
    LOGICAL :: ON
    LOGICAL, SAVE :: CACHED = .FALSE.
    LOGICAL, SAVE :: VALUE  = .FALSE.
    CHARACTER(LEN=16) :: v
    INTEGER :: n

    IF (CACHED) THEN
      ON = VALUE
      RETURN
    END IF
    CALL GET_ENVIRONMENT_VARIABLE('NEMOH_VERBOSE', v, n)
    IF (n > 0) THEN
      VALUE = (TRIM(ADJUSTL(v)) == '1') .OR. (TRIM(ADJUSTL(v)) == 'on') &
         .OR. (TRIM(ADJUSTL(v)) == 'yes') .OR. (TRIM(ADJUSTL(v)) == 'true')
    END IF
    CACHED = .TRUE.
    ON     = VALUE
  END FUNCTION VERBOSE_REQUESTED

  !====================================================================================
  !  Internals
  !====================================================================================

  FUNCTION WALL() RESULT(T)
    REAL(8) :: T
    INTEGER :: c, r

    CALL SYSTEM_CLOCK(c, r)
    IF (r > 0) THEN
      T = REAL(c,8)/REAL(r,8)
    ELSE
      T = 0.0_8
    END IF
  END FUNCTION WALL

  ! Is the standard output a terminal?  A progress bar only makes sense there:
  ! when stdout is a file or a pipe (the usual case for any launcher
  ! that tees the run into logfile.txt) a carriage return has no effect and every
  ! update would be appended to the same line.
  !
  ! Checked once and cached.  Falls back to "assume a terminal" if the C library
  ! symbol is not available, which is the old behaviour.
  FUNCTION BAR_LIVE_OK() RESULT(OK)
    LOGICAL :: OK
    LOGICAL, SAVE :: CACHED = .FALSE.
    LOGICAL, SAVE :: VALUE  = .TRUE.

    IF (CACHED) THEN
      OK = VALUE
      RETURN
    END IF
    VALUE  = IS_A_TTY()
    CACHED = .TRUE.
    OK     = VALUE
  END FUNCTION BAR_LIVE_OK

  FUNCTION IS_A_TTY() RESULT(R)
    USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT
    LOGICAL :: R
#ifdef _WIN32
    INTERFACE
      FUNCTION C_ISATTY(FD) BIND(C, NAME='_isatty') RESULT(N)
        IMPORT :: C_INT
        INTEGER(C_INT), VALUE :: FD
        INTEGER(C_INT) :: N
      END FUNCTION C_ISATTY
    END INTERFACE
#else
    INTERFACE
      FUNCTION C_ISATTY(FD) BIND(C, NAME='isatty') RESULT(N)
        IMPORT :: C_INT
        INTEGER(C_INT), VALUE :: FD
        INTEGER(C_INT) :: N
      END FUNCTION C_ISATTY
    END INTERFACE
#endif
    R = (C_ISATTY(1_C_INT) /= 0)
  END FUNCTION IS_A_TTY

  SUBROUTINE CLOCK_TEXT(S)
    CHARACTER(LEN=8), INTENT(OUT) :: S
    INTEGER :: v(8)

    CALL DATE_AND_TIME(VALUES=v)
    WRITE(S,'(I2.2,":",I2.2,":",I2.2)') v(5), v(6), v(7)
  END SUBROUTINE CLOCK_TEXT

END MODULE M_REPORT
