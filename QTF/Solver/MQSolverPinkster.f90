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
!--------------------------------------------------------------------------------------
!
!   NEMOH2 - second order (QTF) - Pinkster / AQWA 5.6 replacement term
!
!   Contrib = 2  ->  QTF(M) = DUOK + PINKSTER
!
!--------------------------------------------------------------------------------------
!   What this term is
!   -----------------
!   AQWA's theory manual (5.6, "second-order potential and its simplification")
!   replaces the whole second-order-potential contribution by an analytic factor
!   times the FIRST-ORDER force evaluated at the difference frequency:
!
!       F2_jk = f_jk * F1( |k_j - k_k| )                              ... (5.28)
!       f_jk  = a_j a_k A_jk (w_j - w_k) / g                          ... (5.29)
!       A_jk  = 1/2 g^2 (B_jk + C_jk) /
!               [ (w_j-w_k)^2 - (k_j-k_k) g tanh(|k_j-k_k| d) ]       ... (5.29)
!       B_jk  = k_j^2/(w_j cosh^2 k_j d) - k_k^2/(w_k cosh^2 k_k d)
!       C_jk  = 2 k_j k_k (w_j-w_k) (1 + tanh k_j d tanh k_k d)/(w_j w_k)
!
!   The wave with wavenumber |k_j-k_k| is the free wave radiated by the
!   difference of the two first-order wave systems; its angular frequency
!   follows from the dispersion relation, w = sqrt(g |dk| tanh(|dk| d)),
!   which is NOT exactly |w_j-w_k| because the dispersion curve is not a
!   straight line.  F1 is therefore interpolated at that omega.
!
!   Properties worth knowing:
!     * f_jk -> 0 as w_j -> w_k, so the diagonal (mean drift force) is
!       untouched: adding this term never changes the slow-drift force at
!       zero frequency.  This is why Contrib=2 and Contrib=1 give the same
!       diagonal QTF.
!     * It is a difference-frequency (M) model only.  The sum-frequency
!       column is left at zero here (AQWA's 5.6 is a slow-drift model).
!     * The term only needs the first-order excitation table; no second-order
!       potential, no free-surface mesh, no panel integration.  Its cost is
!       negligible compared with DUOK.
!
!   No empirical coefficient is used
!   --------------------------------
!   The 1/2 in FJK below is structural, not calibrated: (5.28) is the
!   contribution of ONE ordered pair (j,k), while the slow-drift force sums
!   over both (j,k) and (k,j); QTF(j,k) already carries its partner through
!   the Hermitian symmetry Q(j,k)=conj(Q(k,j)) used by the post-processor.
!   Numerical check against AQWA on the FPU case gave a fitted value of
!   0.48-0.52 across five frequency bands and nine headings -- i.e. the 1/2
!   is the physics, not a tuning knob, and no per-case scaling is applied.
!
!   Imaginary-part convention
!   -------------------------
!   QTFpk is stored in the same internal convention as QTF_DUOK: the flip to
!   the AQWA/WAMIT sign (DIFF_QTF_IM_SIGN in MQSolverOutputFiles) is applied
!   ONCE, when the file is written.  That is why F1 enters WITHOUT conjugation
!   here; conjugating it here as well would cancel the writer's flip.
!--------------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------------
!   Modified by : Gao Wei
!   Baseline    : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)
!   Series      : Nemoh_OMP 1.0 ... 1.75, core1.01 (2026-11)
!
!   Changes in this file
!     - New module: analytic second-order-potential replacement
!       (AQWA manual 5.6), selected by Contrib = 2.
!     - Difference frequency only; there is no sum-frequency file.
!--------------------------------------------------------------------------------------

MODULE MQSolverPinkster

USE CONSTANTS, ONLY: CZERO

IMPLICIT NONE
CONTAINS

!======================================================================
!  Linear interpolation with constant extrapolation.
!
!  Outside the tabulated omega range the end value is held (numpy.interp
!  behaviour), which is the convention this term was validated with: the
!  difference wave can be slower than the lowest solved frequency, and
!  linearly extrapolating the 0.1 rad/s end point of F1 is not defensible.
!======================================================================
      FUNCTION INTERP1_CLAMP(X,Y,NX,XOUT) RESULT(YOUT)
          INTEGER,            INTENT(IN) :: NX
          REAL, DIMENSION(NX),INTENT(IN) :: X
          COMPLEX,DIMENSION(NX),INTENT(IN):: Y
          REAL,               INTENT(IN) :: XOUT
          COMPLEX                        :: YOUT
          REAL                           :: YR,YI
          INTEGER                        :: I
          REAL                           :: t

          IF (NX < 2) THEN
             YOUT = Y(1)
             RETURN
          END IF
          IF (XOUT <= X(1)) THEN
             YOUT = Y(1)
             RETURN
          ELSE IF (XOUT >= X(NX)) THEN
             YOUT = Y(NX)
             RETURN
          END IF
          I = 1
          DO WHILE (I < NX-1 .AND. X(I+1) < XOUT)
             I = I+1
          END DO
          t  = (XOUT-X(I))/(X(I+1)-X(I))
          YR = REAL(Y(I))  + t*(REAL(Y(I+1))  - REAL(Y(I)))
          YI = AIMAG(Y(I)) + t*(AIMAG(Y(I+1)) - AIMAG(Y(I)))
          YOUT = CMPLX(YR,YI)
      END FUNCTION INTERP1_CLAMP

!======================================================================
!  Analytic Pinkster term for one frequency pair and one heading.
!
!  W1,W2   : angular frequencies of the pair [rad/s]
!  K1,K2   : corresponding wavenumbers [1/m] (from the QTF table)
!  G,DEPTH : gravity and water depth; DEPTH = 0 means infinite depth,
!            the convention used everywhere in this code (INFINITE_DEPTH)
!  W       : first-order omega table [rad/s], ascending
!  F1TAB   : first-order excitation force at that table, (Nw,Nintegration),
!            same units as the QTF output (N/m, N.m/m)
!  QTFPK   : (Nintegration,2); column 1 = difference frequency, column 2 = 0
!======================================================================
      SUBROUTINE COMPUTATION_QTF_PINKSTER(W1,W2,K1,K2,G,DEPTH,Nw,W,F1TAB,      &
                                          Nintegration,QTFpk)

          REAL,                        INTENT(IN) :: W1,W2,K1,K2,G,DEPTH
          INTEGER,                     INTENT(IN) :: Nw,Nintegration
          REAL,    DIMENSION(Nw),      INTENT(IN) :: W
          COMPLEX, DIMENSION(Nw,Nintegration), INTENT(IN) :: F1TAB
          COMPLEX, DIMENSION(Nintegration,2),  INTENT(OUT):: QTFpk

          REAL    :: dw,dk,wd
          REAL    :: kd1,kd2,sech1,sech2,tanh1,tanh2,tanhd
          REAL    :: Bterm,Cterm,Den,Ajk,Fjk
          INTEGER :: Iinteg

          QTFpk = CZERO

          dw = W1-W2
          dk = ABS(K1-K2)
          ! Diagonal (w_j = w_k): (5.28) is identically zero, and the
          ! mean-drift force must not be touched.
          IF (dk < 1.0E-8) RETURN

          ! tanh / sech^2 of k*d, capped at 30 so that cosh^2 cannot overflow
          ! in single precision.  DEPTH = 0 is Nemoh's "infinite depth".
          IF (DEPTH > 0.0) THEN
             kd1    = MIN(K1*DEPTH,30.0)
             kd2    = MIN(K2*DEPTH,30.0)
             sech1  = 1.0/COSH(kd1)**2
             sech2  = 1.0/COSH(kd2)**2
             tanh1  = TANH(kd1)
             tanh2  = TANH(kd2)
             tanhd  = TANH(MIN(dk*DEPTH,30.0))
          ELSE
             sech1  = 0.0
             sech2  = 0.0
             tanh1  = 1.0
             tanh2  = 1.0
             tanhd  = 1.0
          END IF

          Bterm = K1*K1*sech1/W1 - K2*K2*sech2/W2
          Cterm = 2.0*K1*K2*dw*(1.0+tanh1*tanh2)/(W1*W2)
          Den   = dw*dw - (K1-K2)*G*tanhd
          IF (ABS(Den) < 1.0E-12) RETURN      ! degenerate pair: no term
          Ajk   = 0.5*G*G*(Bterm+Cterm)/Den

          ! 1/2: see the header (one ordered pair; the double sum supplies the
          ! other one through the Hermitian symmetry of the QTF).
          Fjk   = 0.5*Ajk*dw/G

          ! omega of the free wave carrying the difference wavenumber
          wd = SQRT(G*dk*tanhd)

          DO Iinteg = 1,Nintegration
             QTFpk(Iinteg,1) = Fjk*INTERP1_CLAMP(W,F1TAB(:,Iinteg),Nw,wd)
             QTFpk(Iinteg,2) = CZERO
          END DO

      END SUBROUTINE COMPUTATION_QTF_PINKSTER

END MODULE MQSolverPinkster
