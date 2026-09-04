! Copyright 2025 SPC-EPFL
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.
!----------------------------------------------------------------------

!   BLOCK PAMERA90
!      CONTAINS
C-----------------------------------------------------------------------
C /19.02.89/ UHS        LAST MODIFIED /05.04.24/ UHS:  PAMERA0 DATA D
C                       MASTER VERSION FOR IPP XMP AND EPFL CRAY2/SUN...
C-----------------------------------------------------------------------
C-----------------------------------------------------------------------
C  28.08.88   LAST MODIFICATION 05.04.24         UHS:  PAMERA$ DATA D
C-----------------------------------------------------------------------
CCOMDECK VARIABL
C
C   LIST OF VARIABLES IN COMBLA
C   ***************************
C
C   MD             DIMENSION OF X BLOCKS     = M     (UHS)
C   MDY            DIMENSION OF Y BLOCKS     = MY    (UHS)
C   ND             NUMBER OF BLOCKS          = N     (UHS)
C   ND1            =ND+1                     = N+1   (UHS)
C
C
C   VARIABLE LIST
C   *************
C
C   ARRAYS
C
C   A (MD,MD,ND)   MATRIX BLOCKS AI OF MATRIX A
C   B (MD,MD,ND1)  MATRIX BLOCKS BI OF MATRIX A
C   C (MD,MD,ND)   MATRIX BLOCKS CI OF MATRIX A
C   D (MDY,MDY,ND) MATRIX BLOCKS DI OF MATRIX A
C   E (MD,MDY,ND)  MATRIX BLOCKS EI OF MATRIX A
C   F (MDY,MD,ND)  MATRIX BLOCKS FI OF MATRIX A
C   G (MDY,MD,ND)  MATRIX BLOCKS GI OF MATRIX A
C   H (MD,MDY,ND)  MATRIX BLOCKS HI OF MATRIX A
C
C   AI(MD,MD,ND)   COPY OF A
C   BI(MD,MD,ND1)  COPY OF B
C   CI(MD,MD,ND)   COPY OF C
C   DI(MDY,MDY,ND) COPY OF D
C   EI(MD,MDY,ND)  COPY OF E
C   FI(MDY,MD,ND)  COPY OF F
C   GI(MDY,MD,ND)  COPY OF G
C   HI(MD,MDY,ND)  COPY OF H
C
C   BA(MD,MD,ND)   MATRIX BLOCKS AI OF MATRIX B
C   BB(MD,MD,ND1)  MATRIX BLOCKS BI OF MATRIX B
C   BC(MD,MD,ND)   MATRIX BLOCKS CI OF MATRIX B
C   BD(MDY,MDY,ND) MATRIX BLOCKS DI OF MATRIX B
C   BE(MD,MDY,ND)  MATRIX BLOCKS EI OF MATRIX B
C   BF(MDY,MD,ND)  MATRIX BLOCKS FI OF MATRIX B
C   BG(MDY,MD,ND)  MATRIX BLOCKS GI OF MATRIX B
C   BH(MD,MDY,ND)  MATRIX BLOCKS HI OF MATRIX B
C
C   X (MD,ND1)     VECTOR BLOCKS XI
C   Y (MDY,ND)     VECTOR BLOCKS YI
C   XOLD(MD,ND1)   VECTOR BLOCKS XI AT PREVIOUS ITERATION STEP
C   YOLD(MDY,ND)   VECTOR BLOCKS YI AT PREVIOUS ITERATION STEP
C   XPIVOT(MD)     PIVOTS FOR X ELIMINATION
C   YPIVOT(MDY)    PIVOTS FOR Y ELIMINATION
C
C   DX (MD,ND1)    RHS VECTOR BLOCKS DXI
C   DY (MDY,ND)    RHS VECTOR BLOCKS DYI
C   DXI(MD,ND1)    COPY OF DX
C   DYI(MDY,ND)    COPY OF DY
C
C   R (MD,ND1)     ERROR VECTOR BLOCKS DX - A * X
C   RY(MDY,ND)     ERROR VECTOR BLOCKS DY - A * Y
C
C   FIRST TASK
C
C   BT1  (MD,MD)   SCRATCH SPACE FOR X REDUCTION
C   BTY1 (MD,MD)   SCRATCH SPACE FOR Y REDUCTION
C   CTE1 (MD,MD)   SCRATCH SPACE FOR X REDUCTION
C   CTY1 (MD,MDY)  SCRATCH SPACE FOR Y REDUCTION
C   DT1  (MD)      SCRATCH SPACE FOR RHS X REDUCTION
C   DTT1 (MD)      SCRATCH SPACE FOR RHS X REDUCTION
C   DTY1 (MDY)     SCRATCH SPACE FOR RHS Y REDUCTION
C   DTTY1(MD)      SCRATCH SPACE FOR RHS Y REDUCTION
C   SC1  (2*MD)    SCRATCH SPACE FOR MINV(B)
C   SCY1 (2*MDY)   SCRATCH SPACE FOR MINV(D)
C
C   SECOND TASK
C
C   BT2  (MD,MD)   SCRATCH SPACE FOR X REDUCTION
C   BTY2 (MD,MD)   SCRATCH SPACE FOR Y REDUCTION
C   CTE2 (MD,MD)   SCRATCH SPACE FOR X REDUCTION
C   CTY2 (MD,MDY)  SCRATCH SPACE FOR Y REDUCTION
C   DT2  (MD)      SCRATCH SPACE FOR RHS X REDUCTION
C   DTT2 (MD)      SCRATCH SPACE FOR RHS X REDUCTION
C   DTY2 (MDY)     SCRATCH SPACE FOR RHS Y REDUCTION
C   DTTY2(MD)      SCRATCH SPACE FOR RHS Y REDUCTION
C   SC2  (2*MD)    SCRATCH SPACE FOR MINV(B)
C   SCY2 (2*MDY)   SCRATCH SPACE FOR MINV(D)
C
C   INTEGERS
C
C   M              BLOCK SIZE FOR X
C   MY             BLOCK SIZE FOR Y
C   N              NUMBER OF BLOCKS
C   NEG            NUMBER OF NEGATIVE EIGENVALUES
C   NEGEIG         NUMBER OF NEGATIVE EIGENVALUES
C   NIT            NUMBER OF ITERATIONS DONE
C   NITMAX         MAXIMUM NUMBER OF ITERATIONS
C   NS2            (N+1)/2
C   NXCOMP         NUMBER OF NON-CONVERGED X COMPONENTS
C   NXPNEG         NUMBER OF NEGATIVE X-PIVOTS
C   NYCOMP         NUMBER OF NON-CONVERGED Y COMPONENTS
C   NYPNEG         NUMBER OF NEGATIVE Y-PIVOTS
C
C   SCALARS
C
C   ALAM           RAYLEIGH QUOTIENT
C   ALNORM         EIGENVALUE FROM NORMALIZATION
C   AL0            EIGENVALUE SHIFT
C   EPSPAM            CONVERGENCE CRITIRIUM
C   RNORM          NORM OF ERROR A * X - B
C   XNORM          NORM OF EIGENVECTOR
C
CCOMDECK THEORY
C
C*********************************************************************C
C                                                                     C
C     SOLVES A SYSTEM  A * X = B  (NITMAX=1) AND AN EIGENVALUE        C
C                                                                     C
C     PROBLEM  A * X = ALAM * B * X (NITMAX .GT. 1) BY AN INVERSE     C
C                                                                     C
C     VECTOR ITERATION. THE MATRICES A AND B ARE BLOCK MATRICES       C
C                                                                     C
C     AND X AND B VECTORS OF THE FOLLOWING FORM :                     C
C                                                                     C
C                                                                     C
C     ------------------                     ------     -------       C
C     \ B1 \  E1  \ C1 \                     \ X1 \     \ DX1 \       C
C     ------------------                     ------     -------       C
C     \    \      \    \                     \    \     \     \       C
C     \ F1 \  D1  \ G1 \                     \ Y1 \     \ DY1 \       C
C     \    \      \    \                     \    \     \     \       C
C     ------------------------------         ------     -------       C
C     \ A1 \  H1  \ B2 \  E2  \ C2 \         \ X2 \     \ DX2 \       C
C     ------------------------------      *  ------  =  -------       C
C                 \    \      \    \         \    \     \     \       C
C                 \ F2 \  D2  \ G2 \         \ Y2 \     \ DY2 \       C
C                 \    \      \    \         \    \     \     \       C
C                 -----------------------    ------     -------       C
C                 \ A2 \  H2  \ B3 \  ...    \ X3 \     \ DX3 \       C
C                 -----------------------    ------     -------       C
C                              ..........    \ .. \     \     \       C
C                              ..........    \ .. \     \ ... \       C
C                                                                     C
C                                                                     C
C*********************************************************************C
C
C
C             **************************
C             *                        *
C             *  A * X = ALAM * B * X  *          NITMAX .GT. 1
C             *                        *
C             **************************
C
C                A SYMMETRIC
C                B POSITIVE DEFINITE
C
C
C    1. EIGENVALUE SHIFT
C    *******************
C
C    IN ORDER TO REACH ALL EIGENVALUES, AN EIGENVALUE SHIFT BY
C    AL0 IS PERFORMED:
C
C    (A - AL0 * B) * X = (ALAM - AL0) * B * X
C
C    2. INITIAL GUESS
C    ****************
C
C    AN INITIAL VECTOR X0 IS CHOSEN. THIS VECTOR CAN BE CHOSEN
C    ARBITRARILY OR CAN COME FROM A PREVIOUS COMPUTATION.
C
C    3. REDUCTION FOR Y
C    ******************
C
C    THE MATRIX TRANSFORMATIONS TO ELIMINATE YI ARE:
C
C    B(I)   = B(I)   - E(I) * D-1(I) * F(I)
C    C(I)   = C(I)   - E(I) * D-1(I) * G(I)
C    A(I)   = A(I)   - H(I) * D-1(I) * F(I)
C    B(I+1) = B(I+1) - H(I) * D-1(I) * G(I)
C
C    4. REDUCTION FOR X
C    ******************
C
C    THE MATRIX TRANSFORMATION TO ELIMINATE XI FROM TOP TO MIDDLE IS:
C
C    B(I+1) = B(I+1) - A(I) * B-1(I) * C(I)
C
C    THE MATRIX TRANSFORMATION TO ELIMINATE XJ FROM BOTTOM TO MIDDLE IS:
C
C    B(J) = B(J) - C(J) * B-1(J+1) * A(J)
C
C    5. NUMBER OF NEGATIVE EIGENVALUES
C    *********************************
C
C    SYLVESTER'S THEOREME:
C    NUMBER OF NEGATIVE EIGENVALUES = NUMBER OF NEGATIVE PIVOTS
C
C    6. INVERSE VECTOR ITERATION
C    ***************************
C
C    DO K = 1 UNTIL CONVERGENCE OR NITMAX:
C    POINTS NO. 7 TO 13
C
C    7. RHS VECTOR U = B * X
C    ***********************
C
C    FOR A GIVEN K, THE RHS OPERATION UK = B * XK IS PERFORMED.
C
C    8. Y-REDUCTION OF RHS
C    *********************
C
C    THE RHS VECTOR TRANSFORMATIONS TO ELIMINATE YI ARE:
C
C    DX(I)   = DX(I)   - E(I) * D-1(I) * DY(I)
C    DX(I+1) = DX(I+1) - H(I) * D-1(I) * DY(I)
C
C    9. X-REDUCTION OF RHS
C    *********************
C
C    THE RHS VECTOR TRANSFORMATION TO ELIMINATE XI FROM TOP TO MIDDLE IS
C
C    DX(I+1) = DX(I+1) - A(I) * B-1(I) * DX(I)
C
C    THE RHS VECTOR TRANSFORMATION TO ELIMINATE XJ FROM BOTTTOM TO MIDDL
C
C    DX(J) = DX(J) - C(J) * B-1(J) * DX(J+1)
C
C   10. BACKSOLVE FOR X
C   *******************
C
C    FIRST IS SOLVED FOR:
C
C    X(MIDDLE) = B-1(MIDDLE) * DX(MIDDLE)
C
C    FROM MIDDLE TO TOP DO:
C
C    X(I-1) = B-1(I-1) * (DX(I-1) - C(I-1) * X(I))
C
C    FROM MIDDLE TO BOTTOM DO:
C
C    X(J+1) = B-1(J+1) * (DX(J+1) - C(J+1) * X(J))
C
C   11. BACKSOLVE FOR Y
C   *******************
C
C    KNOWING X, THE Y VECTOR COMPUTES:
C
C    Y(I) = D-1(I) * (DY(I) - F(I) * X(I) - G(I) * X(I+1))
C
C   12. NORMALIZATION
C   *****************
C
C    THE NORMALIZATION OF THE RESULTING VECTOR IS A MEASURE OF THE EIGEN
C
C   13. CONVERGENCE CRITERION
C   *************************
C
C    STOP OF ITERATION IF ALL VECTOR COMPONENTS CONVERGED.  A SEPARATE
C    NORMALIZED GENERALIZED EIGEN-RESIDUAL IS REQUIRED BEFORE OUTPUT.
C
C   14. RAYLEIGH QUOTIENT
C   *********************
C
C    IF CONVERGED, THE SECOND MEASURE OF THE EIGENVALUE IS:
C
C    ALAM = (XT , A * X) / (XT , B * X)
C
C   16. PRINT RESULTS
C   *****************
C
C    CALL TO OUTPUT MODULES.
C
C
C
C
C                     ***************
C                     *             *
C                     *  A * X = B  *           NITMAX = 1
C                     *             *
C                     ***************
C
C
C    FIRST ARE ELIMINATED ALL YI , I=1,N, LEADING TO A BLOCK TRIDIAGONAL
C    SYSTEM. THIS IS REDUCED BY THE BABE (BURN AT BOTH ENDS) METHOD. IN
C    BOTH STEPS,    THE MATRIX REDUCTION AND THE REDUCTION OF THE RIGHT
C    SIDE (RHS) VECTOR ARE DONE SEPERATELY.
C
C
C    3. REDUCTION FOR Y
C    ******************
C
C    THE MATRIX TRANSFORMATIONS TO ELIMINATE YI ARE:
C
C    B(I)   = B(I)   - E(I) * D-1(I) * F(I)
C    C(I)   = C(I)   - E(I) * D-1(I) * G(I)
C    A(I)   = A(I)   - H(I) * D-1(I) * F(I)
C    B(I+1) = B(I+1) - H(I) * D-1(I) * G(I)
C
C    4. REDUCTION FOR X
C    ******************
C
C    THE MATRIX TRANSFORMATION TO ELIMINATE XI FROM TOP TO MIDDLE IS:
C
C    B(I+1) = B(I+1) - A(I) * B-1(I) * C(I)
C
C    THE MATRIX TRANSFORMATION TO ELIMINATE XJ FROM BOTTOM TO MIDDLE IS:
C
C    B(J) = B(J) - C(J) * B-1(J+1) * A(J)
C
C    5. NUMBER OF NEGATIVE EIGENVALUES
C    *********************************
C
C    SYLVESTER'S THEOREME:
C    NUMBER OF NEGATIVE EIGENVALUES = NUMBER OF NEGATIVE PIVOTS
C
C    8. Y-REDUCTION OF RHS
C    *********************
C
C    THE RHS VECTOR TRANSFORMATIONS TO ELIMINATE YI ARE:
C
C    DX(I)   = DX(I)   - E(I) * D-1(I) * DY(I)
C    DX(I+1) = DX(I+1) - H(I) * D-1(I) * DY(I)
C
C    9. X-REDUCTION OF RHS
C    *********************
C
C    THE RHS VECTOR TRANSFORMATION TO ELIMINATE XI FROM TOP TO MIDDLE IS
C
C    DX(I+1) = DX(I+1) - A(I) * B-1(I) * DX(I)
C
C    THE RHS VECTOR TRANSFORMATION TO ELIMINATE XJ FROM BOTTTOM TO MIDDL
C
C    DX(J) = DX(J) - C(J) * B-1(J) * DX(J+1)
C
C   10. BACKSOLVE FOR X
C   *******************
C
C    FIRST IS SOLVED FOR:
C
C    X(MIDDLE) = B-1(MIDDLE) * DX(MIDDLE)
C
C    FROM MIDDLE TO TOP DO:
C
C    X(I-1) = B-1(I-1) * (DX(I-1) - C(I-1) * X(I))
C
C    FROM MIDDLE TO BOTTOM DO:
C
C    X(J+1) = B-1(J+1) * (DX(J+1) - C(J+1) * X(J))
C
C   11. BACKSOLVE FOR Y
C   *******************
C
C    KNOWING X, THE Y VECTOR COMPUTES:
C
C    Y(I) = D-1(I) * (DY(I) - F(I) * X(I) - G(I) * X(I+1))
C
C   15. CONTROL RESULTS
C   *******************
C
C    COMPUTE RESIDUUM R = A * X - B
C
C   16. PRINT RESULTS
C   *****************
C
C    CALL TO OUTPUT MODULES.
C
CCOMDECK SUBS
C
C   LIST OF ALL SUBROUTINES
C   ***********************
C
C   EIGERA    MAIN PROGRAM. SETS TEST CASE
C   PAMERA    ORGANIZES A * X = ALAM * B * X AND A * X = B
C   SHIFT     EIGENVALUE SHIFT A - AL0 * B
C   INITX0    INITIAL GUESS WITH DETERMINISTIC RANDOM VECTOR
C   REDUCTY   BLOCK GAUSS ELIMINATION FOR Y
C   REDYTM    Y-REDUCTION TOP-MIDDLE OF MATRIX A
C   REDYBM    Y-REDUCTION BOTTOM-MIDDLE OF MATRIX A
C   REDUCTX   BLOCK GAUSS ELIMINATION FOR X
C   REDTM     X-REDUCTION TOP-MIDDLE OF MATRIX A
C   REDBM     X-REDUCTION BOTTOM-MIDDLE OF MATRIX A
C   UBXRHS    RHS VECTOR U = B * X
C   REDY      RHS ELIMINATION FOR Y
C   RHSYTM    Y-REDUCTION TOP-MIDDLE OF RHS
C   RHSYBM    Y-REDUCTION BOTTOM-MIDDLE OF RHS
C   REDX      RHS ELIMINATION FOR X
C   RHSXTM    X-REDUCTION TOP-MIDDLE OF RHS
C   RHSXBM    X-REDUCTION BOTTOM-MIDDLE OF RHS
C   COUNT     NUMBER OF NEGATIVE PIVOTS
C   SOLVEX    BACKSOLVE FOR X-VECTOR
C   RESMT     BACKSOLVE FOR X FROM MIDDLE TO TOP
C   RESMB     BACKSOLVE FOR X FROM MIDDLE TO BOTTOM
C   SOLVEY    BACKSOLVE FOR Y-VECTOR
C   RESYMT    BACKSOLVE FOR Y FROM MIDDLE TO TOP
C   RESYMB    BACKSOLVE FOR Y FROM MIDDLE TO BOTTOM
C   STPFWD    NORMALIZATION OF (X,Y). PREPARE NEW ITERATION STEP
C   EIGEN     COMPUTE RAYLEIGH QUOTIENT
C   CONTROL   COMPUTE RESDUUM R = A * X - B
C   EIGRESID  COMPUTE NORMALIZED GENERALIZED EIGEN-RESIDUAL
C   OUTPUT    PRINT RESULTS
C   OUTELS    PRINT RESULTS FOR A * X = B
C   OUTEIG    PRINT RESULTS FOR A * X = ALAM * B * X
C   FILL1     TEST CASE WITH RANDOM MATRICES, REMOVED BY UHS
C   FILL2     TEST CASE WITH ALAM=1 AND X=1 (M=2,MY=3,N=4)  "
C
C***************************************************************C
C                                                               C
C     AUTHOR  : R. GRUBER, GASOV                                C
C                                                               C
C     VERSION : 1                                               C
C                                                               C
C     DATE    : 4 MAY 1988                                      C
C                                                               C
C     IMPLEMENTED AT IPP'S XMP BY U. SCHWENN CRPP/IPP           C
C     MODIFIED FOR VARIABLE DIMENSIONS BY U. SCHWENN 12 DEC 88  C
C     IMPLEMENTED AT EPFL'S CRAY-S AT 12 DEC 888                C
C                                                               C
C***************************************************************C
C
CUHS DECK EIGERA3
CUHS DECK PAMERA
C
      subroutine PAMERA(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,MD,ND,ND1,MDY,NA,NCASE)
C
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
C--sh-000901     $            ,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2
C
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lrun_error
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY)
C
C.. Local Scalars ..
      integer IK
      logical ITER_CONVERGED,RESIDUAL_OK
!      real AMAT,SCR1,SCR2,TMP1 /0.0/,TMP2 /0.0/,TMPY1 /0.0/,TMPY2 /0.0/,
      real AMAT,SCR1,SCR2,
     &     W
C     RELRESID is EIGRESID's gating relative residual and RELGATE the
C     SQRT(EPSPAM) value it is gated against; RNORM keeps the Frobenius
C     backward error as a receipt.  All three are printed.
      real RELGATE,RELRESID
C
C.. Local Arrays ..
!      real TMP1_array(1),TMP2_array(1),TMPY1_array(1),TMPY2_array(1)
      real, allocatable :: TMP1_array(:),TMP2_array(:),TMPY1_array(:)
     &                    ,TMPY2_array(:), TMP1(:), TMP2(:), TMPY1(:)
     &                    ,TMPY2(:)
C.. External Calls ..
      external CONTROL, EIGEN, EIGRESID, INITX0, OUTPUT, REDUCTX,
     &         REDUCTY, REDX, REDY, SHIFT, SOLVEX, SOLVEY, STPFWD,
     &         UBXRHS
C
C.. Equivalences ..
      allocate (TMP1_array(MD),TMP2_array(MD),TMPY1_array(MDY)
     &         ,TMPY2_array(MDY), TMP1(MD), TMP2(MD), TMPY1(MDY)
     &         ,TMPY2(MDY))
C
!      equivalence (TMP1,TMP1_array(1))
!      equivalence (TMP2,TMP2_array(1))
!      equivalence (TMPY1,TMPY1_array(1))
!      equivalence (TMPY2,TMPY2_array(1))
       TMP1(1:MD)=0.
       TMP2(1:MD)=0.
       TMPY1(1:MDY)=0.
       TMPY2(1:MDY)=0.
       TMP1_array(1:MD)=0.
       TMP2_array(1:MD)=0.
       TMPY1_array(1:MDY)=0.
       TMPY2_array(1:MDY)=0.
C
C ... Executable Statements ...
C
C
C
C     SET DIMENSIONS OF MATRICES
C
      NCASE = 0
      M = MD
      N = ND
      MY = MDY
      NS2 = (N+1) / 2
      write (6,*) M, N, MY
C
      NXPNEG = 0
      NYPNEG = 0
C
C     1. EIGENVALUE SHIFT
C
      ITER_CONVERGED = .false.

      if (NITMAX .gt. 1) then
        call SHIFT(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &             CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &             CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &             DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &             X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &             AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
      end if
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     2. INITIAL GUESS
C
      if (NITMAX .gt. 1) then
        call INITX0(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &              CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &              CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,
     &              CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,
     &              XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,
     &              TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
      end if
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     3. REDUCTION FOR Y
C
      call REDUCTY(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &             CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &             CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &             DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &             X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &             AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     4. REDUCTION FOR X
C
      call REDUCTX(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &             CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &             CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &             DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &             X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &             AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     5. NUMBER OF NEGATIVE EIGENVALUES
C
      NEGEIG = NXPNEG + NYPNEG
C
C     6. INVERSE VECTOR ITERATION
C
      do IK = 1,NITMAX
        NIT = IK
C
C     7. RHS VECTOR U = B * X
C
        if (NITMAX .gt. 1) then
          call UBXRHS(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                TMP1_array,TMP2_array,TMPY1_array,TMPY2_array,
     &                AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
        end if
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     8. Y-REDUCTION OF RHS
C
        call REDY(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     9. X-REDUCTION OF RHS
C
        call REDX(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C    10. BACKSOLVE FOR X
C
        call SOLVEX(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &              CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &              CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,
     &              CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,
     &              XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,
     &              TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C    11. BACKSOLVE FOR Y
C
        call SOLVEY(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &              CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &              CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,
     &              CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,
     &              XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,
     &              TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
        if (NITMAX .le. 1) goto 1100
C
C    12. NORMALIZATION
C
        call STPFWD(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &              CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &              CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,
     &              CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,
     &              XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,
     &              TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C    13. CONVERGENCE CRITERION
C
        if (NXCOMP+NYCOMP .eq. 0) then
          ITER_CONVERGED = .true.
          goto 1000
        end if
C
      end do
C
C     Do not turn an iteration cap into an eigenpair.  PAMERA has no
C     status argument and its caller publishes artifacts immediately.
C
      if (NITMAX .gt. 1 .and. .not. ITER_CONVERGED) then
        write (6,*) ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
        write (6,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',NIT,
     &              NXCOMP+NYCOMP
        write (iunit_16,*) ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
        write (iunit_16,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',NIT,
     &                    NXCOMP+NYCOMP
        lrun_error = .true.
C       Return instead of terminating: the caller (MTASKS_AP) tests
C       lrun_error before ENERGY, so the result globals stay at the
C       sentinel and an embedding host reaches its own checkpoint.
C       The standalone driver terminates nonzero in MATERP.
        return
      end if

C    14. RAYLEIGH QUOTIENT
C
 1000 call EIGEN(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,CI,
     &           DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,CTY1,
     &           DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,DT2,
     &           DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,X,Y,
     &           XOLD,YOLD,XPIVOT,YPIVOT,TMP1_array,TMP2_array,
     &           TMPY1_array,TMPY2_array,AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,
     &           NA,NCASE)

C     EIGRESID uses FILTER's unshifted AI..HI copies and the untouched
C     generalized-B blocks BA..BH; reduced A/B work arrays are not used.
      call EIGRESID(AI,BI,CI,DI,EI,FI,GI,HI,BA,BB,BC,BD,BE,BF,BG,BH,
     &              ALAM,X,Y,R,RY,RNORM,RELRESID,RELGATE,RESIDUAL_OK,
     &              MD,ND,ND1,MDY)
      if (.not. RESIDUAL_OK) then
        write (6,*) ' PAMERA: RELATIVE EIGEN-RESIDUAL FAILED'
        write (6,*) ' RELATIVE RESIDUAL, GATE SQRT(EPSPAM) =',RELRESID,
     &              RELGATE
        write (6,*) ' EPSPAM, BACKWARD ERROR RECEIPT =',EPSPAM,RNORM
        write (iunit_16,*) ' PAMERA: RELATIVE EIGEN-RESIDUAL FAILED'
        write (iunit_16,*) ' RELATIVE RESIDUAL, GATE SQRT(EPSPAM) =',
     &                     RELRESID,RELGATE
        write (iunit_16,*) ' EPSPAM, BACKWARD ERROR RECEIPT =',EPSPAM,
     &                     RNORM
        lrun_error = .true.
C       Return instead of terminating, as above: an eigenpair that fails
C       its own residual gate must not be published, and the caller
C       stops the sequence on lrun_error.
        return
      end if
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C    15. CONTROL RESULT
C
 1100 if (NITMAX .eq. 1) then
        call CONTROL(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &               BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &               CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &               CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,
     &               RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1_array,
     &               TMP2_array,TMPY1_array,TMPY2_array,AMAT,W,SCR1,
     &               SCR2,MD,ND,ND1,MDY,NA,NCASE)
      end if
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C    16. PRINT RESULT
C
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
      call OUTPUT(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE,RELRESID,
     &            RELGATE)
      end subroutine pamera
CUHS DECK SHIFT
      subroutine SHIFT(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                 BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                 CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                 CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                 ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                 TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,
     &                 MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I,J,K
C ... Executable Statements ...
C
C
C
C     SHIFT WITH DIAGONAL MATRIX
C
C        DO  10   K=1,N+1
C        DO  10  J=1,M
C 10     B(J,J,K)=B(J,J,K)-AL0
C        DO  20  K=1,N
C        DO  20  J=1,MY
C 20     D(J,J,K)=D(J,J,K)-AL0
C        RETURN
C
C
C     DO 400 I = 1,N
C     WRITE (16,1000)
C 1000 FORMAT (/' SHIFT, RHS: BB ...'/)
C
C     WRITE (16,1001) BB(1,1,I),BB(1,2,I),BB(2,1,I),BB(2,2,I),I
C     WRITE (16,1001) BA(1,1,I),BA(1,2,I),BA(2,1,I),BA(2,2,I),I
C     WRITE (16,1001) BC(1,1,I),BC(1,2,I),BC(2,1,I),BC(2,2,I),I
C     WRITE (16,1001) BD(1,1,I),BD(1,2,I),BD(2,1,I),BD(2,2,I),I
C     WRITE (16,1001) BE(1,1,I),BE(1,2,I),BE(2,1,I),BE(2,2,I),I
C     WRITE (16,1001) BF(1,1,I),BF(1,2,I),BF(2,1,I),BF(2,2,I),I
C     WRITE (16,1001) BG(1,1,I),BG(1,2,I),BG(2,1,I),BG(2,2,I),I
C     WRITE (16,1001) BH(1,1,I),BH(1,2,I),BH(2,1,I),BH(2,2,I),I
C 400 WRITE (16,1002)
C 1001 FORMAT(1X,1P4E14.6,I4)
C 1002 FORMAT(/)
      do K = 1,N+1
        do J = 1,M
          do I = 1,M
            B(I,J,K) = B(I,J,K) - AL0*BB(I,J,K)
          end do
        end do
      end do
C
      do K = 1,N
        do J = 1,MY
          do I = 1,MY
            D(I,J,K) = D(I,J,K) - AL0*BD(I,J,K)
          end do
        end do
      end do
C
      do K = 1,N
        do J = 1,M
          do I = 1,M
            C(I,J,K) = C(I,J,K) - AL0*BC(I,J,K)
            A(I,J,K) = A(I,J,K) - AL0*BA(I,J,K)
          end do
        end do
      end do
C
      do K = 1,N
        do J = 1,M
          do I = 1,MY
            E(J,I,K) = E(J,I,K) - AL0*BE(J,I,K)
            F(I,J,K) = F(I,J,K) - AL0*BF(I,J,K)
            G(I,J,K) = G(I,J,K) - AL0*BG(I,J,K)
            H(J,I,K) = H(J,I,K) - AL0*BH(J,I,K)
          end do
        end do
      end do
      end subroutine shift
CUHS DECK INITX0
      subroutine INITX0(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
      use tpr_param, only: tpr_allocation_failure, iunit_16
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer J,K
      integer, parameter :: INIT_SEED = 104729
      integer SEED_SIZE
      integer SEED_STATUS
      integer, allocatable :: SEED(:)
C
C.. Intrinsic Functions ..
!      external RANDOM
!      real RANDOM
!      external random_number
!..ITANIUM_L-BOX      intrinsic RANDOM
C ... Executable Statements ...
C
C
C     Use documented fixed seed INIT_SEED=104729.  RANDOM_NUMBER is
C     implementation-defined, so replay is guaranteed for a fixed
C     compiler/runtime pair.  The seed and vector size are receipted.
C
      call random_seed(size=SEED_SIZE)
      allocate (SEED(SEED_SIZE),stat=SEED_STATUS)
      if (SEED_STATUS .ne. 0) call tpr_allocation_failure(
     &    'INITX0 PAMERA RANDOM SEED',SEED_STATUS)
      SEED(:) = INIT_SEED
      call random_seed(put=SEED)
      deallocate (SEED)

 1000 format (' PAMERA INITIAL RANDOM SEED =',i10,
     &        ' RANDOM_SEED VECTOR SIZE =',i5,' POLICY = FIXED')
      write (6,1000) INIT_SEED,SEED_SIZE
      write (iunit_16,1000) INIT_SEED,SEED_SIZE

      do K = 1,N+1
        do J = 1,M
!          X(J,K) = RANDOM(0)
          call random_number(X(J,K))
          XOLD(J,K) = X(J,K)
        end do
      end do
C
      do K = 1,N
        do J = 1,MY
!          Y(J,K) = RANDOM(0)
          call random_number(Y(J,K))
          YOLD(J,K) = Y(J,K)
        end do
      end do
      end subroutine initx0
CUHS DECK REDUCTY
      subroutine REDUCTY(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                   AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                   BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,
     &                   BT2,BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,
     &                   SCY2,ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,
     &                   XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,
     &                   SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer ND,MD,ND1,MDY,
!RG     &        NA,NCASE
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MD),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),CTY2(MD,MDY),DT2(MD),
     &     DTT2(MD),DTY2(MDY),DTTY2(MD),ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      real DETY1
C
C.. External Calls ..
      external COUNT, FMIND, REDYBM, REDYTM, SAXPY, XMXM
C ... Executable Statements ...
C
CUHS     EXTERNAL  REDYTM,REDYBM
C
C     PREPARE THE TASK ARRAYS
C
C--sh-000831         ITSKTM(1)=3
C--sh-000831         ITSKTM(3)='TASK 2'
C--sh-000831         ITSKBM(1)=3
C--sh-000831         ITSKBM(3)='TASK 1'
C
C     ELIMINATE Y
C     ***********
C
C     LOOP FORWARD (TOP->MIDDLE)
C
CUHS     CALL TSKSTART(ITSKBM,REDYBM)
      call REDYBM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
      call REDYTM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     WAIT FOR COMPLETION OF REDUCTION
C
CUHS     CALL TSKWAIT(ITSKBM)
C
C     ELIMINATE Y(N/2)
C
C     B = B - E * D-1 * F
C
      call FMIND(D(1,1,NS2),YPIVOT,MY,MDY,SCY1,DETY1,1.0e-30,0,1)
      call COUNT(NYPNEG,MY,MDY,NS2,YPIVOT)
      call XMXM(E(1,1,NS2),M,D(1,1,NS2),MY,CTY1,MY)
      call XMXM(CTY1,M,F(1,1,NS2),MY,BTY1,M)
      call SAXPY(MD*MD,-1.0,BTY1,1,B(1,1,NS2),1)
C
C     C = C - E * D-1 * G
C
      call XMXM(CTY1,M,G(1,1,NS2),MY,BTY1,M)
      call SAXPY(MD*MD,-1.0,BTY1,1,C(1,1,NS2),1)
C
C     B = B - H * D-1 * G
C
      call XMXM(H(1,1,NS2),M,D(1,1,NS2),MY,CTY1,MY)
      call XMXM(CTY1,M,G(1,1,NS2),MY,BTY1,M)
      call SAXPY(MD*MD,-1.0,BTY1,1,B(1,1,NS2+1),1)
C
C     A = A - H * D-1 * F
C
      call XMXM(CTY1,M,F(1,1,NS2),MY,BTY1,M)
C
      call SAXPY(MD*MD,-1.0,BTY1,1,A(1,1,NS2),1)
      end subroutine reducty
CUHS DECK REDYTM
      subroutine REDYTM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer ND,MD,ND1,MDY,SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY),
!RG     &        NA,NCASE
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MD),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),CTY2(MD,MDY),DT2(MD),
     &     DTT2(MD),DTY2(MDY),DTTY2(MD),ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
      real DETY1
C
C.. External Calls ..
      external COUNT, FMIND, SAXPY, XMXM
C ... Executable Statements ...
C
C
C
C     REDUCTION (TOP->MIDDLE)
C
C     B = B - E * D-1 * F
C
      do I = 1,NS2-1
        call FMIND(D(1,1,I),YPIVOT,MY,MDY,SCY1,DETY1,1.0e-12,0,1)
        call COUNT(NYPNEG,MY,MDY,I,YPIVOT)
        call XMXM(E(1,1,I),M,D(1,1,I),MY,CTY1,MY)
        call XMXM(CTY1,M,F(1,1,I),MY,BTY1,M)
        call SAXPY(MD*MD,-1.0,BTY1,1,B(1,1,I),1)
C
C     C = C - E * D-1 * G
C
        call XMXM(CTY1,M,G(1,1,I),MY,BTY1,M)
        call SAXPY(MD*MD,-1.0,BTY1,1,C(1,1,I),1)
C
C     B = B - H * D-1 * G
C
        call XMXM(H(1,1,I),M,D(1,1,I),MY,CTY1,MY)
        call XMXM(CTY1,M,G(1,1,I),MY,BTY1,M)
        call SAXPY(MD*MD,-1.0,BTY1,1,B(1,1,I+1),1)
C
C     A = A - H * D-1 * F
C
        call XMXM(CTY1,M,F(1,1,I),MY,BTY1,M)
        call SAXPY(MD*MD,-1.0,BTY1,1,A(1,1,I),1)
C
      end do
      end subroutine redytm
CUHS DECK REDYBM
      subroutine REDYBM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer ND,MD,ND1,MDY,SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY),
!RG     &        NA,NCASE
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MD),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),CTY2(MD,MDY),DT2(MD),
     &     DTT2(MD),DTY2(MDY),DTTY2(MD),ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
      real DETY2
C
C.. External Calls ..
      external COUNT, FMIND, SAXPY, XMXM
C ... Executable Statements ...
C
C
C
C     REDUCTION (BOTTOM-> MIDDLE)
C
C     B = B - E * D-1 * F
C
      do I = N,NS2+1,-1
        call FMIND(D(1,1,I),YPIVOT,MY,MDY,SCY2,DETY2,1.0e-12,0,1)
        call COUNT(NYPNEG,MY,MDY,I,YPIVOT)
        call XMXM(E(1,1,I),M,D(1,1,I),MY,CTY2,MY)
        call XMXM(CTY2,M,F(1,1,I),MY,BTY2,M)
        call SAXPY(MD*MD,-1.0,BTY2,1,B(1,1,I),1)
C
C     C = C - E * D-1 * G
C
        call XMXM(CTY2,M,G(1,1,I),MY,BTY2,M)
        call SAXPY(MD*MD,-1.0,BTY2,1,C(1,1,I),1)
C
C     B = B - H * D-1 * G
C
        call XMXM(H(1,1,I),M,D(1,1,I),MY,CTY2,MY)
        call XMXM(CTY2,M,G(1,1,I),MY,BTY2,M)
        call SAXPY(MD*MD,-1.0,BTY2,1,B(1,1,I+1),1)
C
C     A = A - H * D-1 * F
C
        call XMXM(CTY2,M,F(1,1,I),MY,BTY2,M)
        call SAXPY(MD*MD,-1.0,BTY2,1,A(1,1,I),1)
C
      end do
      end subroutine redybm
CUHS DECK REDUCTX
      subroutine REDUCTX(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                   AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                   BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,
     &                   BT2,BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,
     &                   SCY2,ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,
     &                   XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,
     &                   SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer ND,MD,ND1,MDY,SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY),
!RG     &        NA,NCASE
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MD),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),CTY2(MD,MDY),DT2(MD),
     &     DTT2(MD),DTY2(MDY),DTTY2(MD),ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      real DET1
C
C.. External Calls ..
      external COUNT, FMIND, REDBM, REDTM, SAXPY, XMXM
C ... Executable Statements ...
C
C
C     PREPARE THE TASK ARRAYS
C
C--sh-000831         ITSKTM(1)=3
C--sh-000831         ITSKTM(3)='TASK 2'
C--sh-000831         ITSKBM(1)=3
C--sh-000831         ITSKBM(3)='TASK 1'
C
C     REDUCTION FOR X
C     ***************
C
C     LOOP FORWARD (TOP->MIDDLE)
C
CUHS     CALL TSKSTART(ITSKBM,REDBM)
      call REDBM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,CI,
     &           DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,CTY1,
     &           DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,DT2,
     &           DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,X,Y,
     &           XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,
     &           SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
      call REDTM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,CI,
     &           DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,CTY1,
     &           DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,DT2,
     &           DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,X,Y,
     &           XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,
     &           SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     WAIT FOR COMPLETION OF REDUCTION
C
CUHS     CALL TSKWAIT(ITSKBM)
C
C     REDUCT 2*2 SYSTEM
C
      call FMIND(B(1,1,NS2),XPIVOT,M,MD,SC1,DET1,1.0e-12,0,1)
      call COUNT(NXPNEG,M,MD,NS2,XPIVOT)
      call XMXM(A(1,1,NS2),M,B(1,1,NS2),M,CTE1,M)
      call XMXM(CTE1,M,C(1,1,NS2),M,BT1,M)
      call SAXPY(MD*MD,-1.0,BT1,1,B(1,1,NS2+1),1)
C
      call FMIND(B(1,1,NS2+1),XPIVOT,M,MD,SC1,DET1,1.0e-12,0,1)
C
      call COUNT(NXPNEG,M,MD,NS2+1,XPIVOT)
      end subroutine reductx
CUHS DECK REDTM
      subroutine REDTM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                 BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                 CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                 CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                 ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                 TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,
     &                 MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer ND,MD,ND1,MDY,SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY),
!RG     &        NA,NCASE
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MD),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),CTY2(MD,MDY),DT2(MD),
     &     DTT2(MD),DTY2(MDY),DTTY2(MD),ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
      real DET1
C
C.. External Calls ..
      external COUNT, FMIND, SAXPY, XMXM
C
C ... Executable Statements ...
C
C
C
C     REDUCTION (TOP->MIDDLE)
C
      do I = 1,NS2-1
        call FMIND(B(1,1,I),XPIVOT,M,MD,SC1,DET1,1.0e-12,0,1)
        call COUNT(NXPNEG,M,MD,I,XPIVOT)
        call XMXM(A(1,1,I),M,B(1,1,I),M,CTE1,M)
        call XMXM(CTE1,M,C(1,1,I),M,BT1,M)
        call SAXPY(MD*MD,-1.0,BT1,1,B(1,1,I+1),1)
      end do
      end subroutine redtm
CUHS DECK REDBM
      subroutine REDBM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                 BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                 CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                 CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                 ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                 TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,
     &                 MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM

C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer ND,MD,ND1,MDY,SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY),
!RG     &        NA,NCASE
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MD),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),CTY2(MD,MDY),DT2(MD),
     &     DTT2(MD),DTY2(MDY),DTTY2(MD),ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
      real DET2
C
C.. External Calls ..
      external COUNT, FMIND, SAXPY, XMXM
C
C ... Executable Statements ...
C
C
C
C     REDUCTION (BOTTOM-> MIDDLE)
C
      do I = N,NS2+1,-1
        call FMIND(B(1,1,I+1),XPIVOT,M,MD,SC2,DET2,1.0e-12,0,1)
        call COUNT(NXPNEG,M,MD,I+1,XPIVOT)
        call XMXM(C(1,1,I),M,B(1,1,I+1),M,CTE2,M)
        call XMXM(CTE2,M,A(1,1,I),M,BT2,M)
        call SAXPY(MD*MD,-1.0,BT2,1,B(1,1,I),1)
      end do
      end subroutine redbm
CUHS DECK UBXRHSL
      subroutine UBXRHS(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),TMP1(MD),
     &     TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I,J
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C     MULTIPLY R=A*X
C
      do J = 1,N+1
        do I = 1,M
          R(I,J) = 0.0
        end do
      end do
C
      do J = 1,N
        do I = 1,MY
          RY(I,J) = 0.0
        end do
      end do
C
      call XMXV(BB(1,1,1),M,X(1,1),M,R(1,1))
C
      do I = 1,N
        call XMXV(BA(1,1,I),M,X(1,I),M,R(1,I+1))
        call XMXV(BB(1,1,I+1),M,X(1,I+1),M,TMP1)
        call SAXPY(M,1.0,TMP1,1,R(1,I+1),1)
        call XMXV(BC(1,1,I),M,X(1,I+1),M,TMP2)
        call SAXPY(M,1.0,TMP2,1,R(1,I),1)
C
        call XMXV(BE(1,1,I),M,Y(1,I),MY,TMP1)
        call SAXPY(M,1.0,TMP1,1,R(1,I),1)
        call XMXV(BH(1,1,I),M,Y(1,I),MY,TMP2)
        call SAXPY(M,1.0,TMP2,1,R(1,I+1),1)
C
        call XMXV(BF(1,1,I),MY,X(1,I),M,RY(1,I))
        call XMXV(BG(1,1,I),MY,X(1,I+1),M,TMPY1)
        call SAXPY(MY,1.0,TMPY1,1,RY(1,I),1)
        call XMXV(BD(1,1,I),MY,Y(1,I),MY,TMPY2)
        call SAXPY(MY,1.0,TMPY2,1,RY(1,I),1)
      end do
C
C      FILL IN RHS
C
      do J = 1,N+1
        do I = 1,M
          DX(I,J) = R(I,J)
        end do
      end do
C
      do J = 1,N
        do I = 1,MY
          DY(I,J) = RY(I,J)
        end do
      end do
      end subroutine ubxrhs
CUHS DECK REDY
      subroutine REDY(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,
     &                MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer ND,MD,ND1,MDY,SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY),
!RG     &        NA,NCASE
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MD),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),CTY2(MD,MDY),DT2(MD),
     &     DTT2(MD),DTY2(MDY),DTTY2(MD),ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. External Calls ..
      external RHSYBM, RHSYTM, SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C     PREPARE THE TASK ARRAYS
C
C--sh-000831         ITSKTM(1)=3
C--sh-000831         ITSKTM(3)='TASK 2'
C--sh-000831         ITSKBM(1)=3
C--sh-000831         ITSKBM(3)='TASK 1'
C
C     ELIMINATE Y
C     ***********
C
C     LOOP FORWARD (TOP->MIDDLE)
C
CUHS     CALL TSKSTART(ITSKBM,RHSYBM)
      call RHSYBM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
      call RHSYTM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     WAIT FOR COMPLETION OF REDUCTION
C
CUHS     CALL TSKWAIT(ITSKBM)
C
C     ELIMINATE Y(N/2)
C
C     DX = DX - E * D-1 * DY
C
      call XMXV(D(1,1,NS2),MY,DY(1,NS2),MY,DTY1)
      call XMXV(E(1,1,NS2),M,DTY1,MY,DTTY1)
      call SAXPY(M,-1.0,DTTY1,1,DX(1,NS2),1)
C
C     DX = DX - H * D-1 * DY
C
      call XMXV(H(1,1,NS2),M,DTY1,MY,DTTY1)
C
      call SAXPY(M,-1.0,DTTY1,1,DX(1,NS2+1),1)
      end subroutine redy
CUHS DECK RHSYTM
      subroutine RHSYTM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY)
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MD),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),
     &     ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C
C     ELIMINATE Y
C
C     DX = DX - E * D-1 * DY
C
      do I = 1,NS2-1
        call XMXV(D(1,1,I),MY,DY(1,I),MY,DTY1)
        call XMXV(E(1,1,I),M,DTY1,MY,DTTY1)
        call SAXPY(M,-1.0,DTTY1,1,DX(1,I),1)
C
C     DX = DX - H * D-1 * DY
C
        call XMXV(H(1,1,I),M,DTY1,MY,DTTY1)
        call SAXPY(M,-1.0,DTTY1,1,DX(1,I+1),1)
      end do
      end subroutine rhsytm
CUHS DECK RHSYBM
      subroutine RHSYBM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY)
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),
     &     ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C
C     ELIMINATE Y
C
C     DX = DX - E * D-1 * DY
C
      do I = N,NS2+1,-1
        call XMXV(D(1,1,I),MY,DY(1,I),MY,DTY2)
        call XMXV(E(1,1,I),M,DTY2,MY,DTTY2)
        call SAXPY(M,-1.0,DTTY2,1,DX(1,I),1)
C
C     DX = DX - H * D-1 * DY
C
        call XMXV(H(1,1,I),M,DTY2,MY,DTTY2)
        call SAXPY(M,-1.0,DTTY2,1,DX(1,I+1),1)
      end do
      end subroutine rhsybm
CUHS DECK REDX
      subroutine REDX(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,
     &                MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer ND,MD,ND1,MDY,SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY),
!RG     &        NA,NCASE
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),CTY2(MD,MDY),DT2(MD),
     &     DTT2(MD),DTY2(MDY),DTTY2(MD),ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C
C.. External Calls ..
      external RHSXBM, RHSXTM, SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C     PREPARE THE TASK ARRAYS
C
C--sh-000831         ITSKTM(1)=3
C--sh-000831         ITSKTM(3)='TASK 2'
C--sh-000831         ITSKBM(1)=3
C--sh-000831         ITSKBM(3)='TASK 1'
C
C     REDUCTION FOR X
C     ***************
C
C     LOOP FORWARD (TOP->MIDDLE)
C
CUHS     CALL TSKSTART(ITSKBM,RHSXBM)
      call RHSXBM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
      call RHSXTM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     WAIT FOR COMPLETION OF REDUCTION
C
CUHS     CALL TSKWAIT(ITSKBM)
C
C     REDUCT FOR LAST 2 RHS VECTORS
C
      call XMXV(B(1,1,NS2),M,DX(1,NS2),M,DT1)
      call XMXV(A(1,1,NS2),M,DT1,M,DTT1)
C
      call SAXPY(M,-1.0,DTT1,1,DX(1,NS2+1),1)
      end subroutine redx
CUHS DECK RHSXTM
      subroutine RHSXTM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY)
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),
     &     ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C
C     REDUCTION (TOP->MIDDLE)
C
      do I = 1,NS2-1
        call XMXV(B(1,1,I),M,DX(1,I),M,DT1)
        call XMXV(A(1,1,I),M,DT1,M,DTT1)
        call SAXPY(M,-1.0,DTT1,1,DX(1,I+1),1)
      end do
      end subroutine rhsxtm
CUHS DECK RHSXBM
      subroutine RHSXBM(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY)
      integer ND,MD,ND1,MDY,NA,NCASE
      real SC1(2*MD),SCY1(2*MDY),SC2(2*MD),SCY2(2*MDY)
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),
     &     ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C
C     REDUCTION (BOTTOM-> MIDDLE)
C
      do I = N,NS2+1,-1
        call XMXV(B(1,1,I+1),M,DX(1,I+1),M,DT2)
        call XMXV(C(1,1,I),M,DT2,M,DTT2)
        call SAXPY(M,-1.0,DTT2,1,DX(1,I),1)
      end do
      end subroutine rhsxbm
CUHS DECK COUNT
      subroutine COUNT(KPNEG,KP,KDP,KB,PIVOT)
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
C.. In/Out Status: Read, Not Written ..
      integer KDP
C.. In/Out Status: Maybe Read, Maybe Written ..
      integer KPNEG
C.. In/Out Status: Read, Not Written ..
      integer KP
C.. In/Out Status: Not Read, Not Written ..
      integer KB
C.. In/Out Status: Maybe Read, Not Written ..
      real PIVOT(KDP)
C
C.. Local Scalars ..
      integer I
C
C ... Executable Statements ...
C
C
      do I = 1,KP
        if (PIVOT(I) .lt. 0.) then
          KPNEG = KPNEG + 1
        end if
      end do
      end subroutine count
CUHS DECK SOLVEX
      subroutine SOLVEX(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. External Calls ..
      external RESMB, RESMT, SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C     PREPARE THE TASK ARRAYS
C
C--sh-000831         ITSKMT(1)=3
C--sh-000831         ITSKMT(3)='TASK4'
C--sh-000831         ITSKMB(1)=3
C--sh-000831         ITSKMB(3)='TASK3'
C
C        BACKSOLVE FOR X
C        ***************
C
C        BACKSOLVE THE 2*2 SYSTEM
C
      call XMXV(B(1,1,NS2+1),M,DX(1,NS2+1),M,X(1,NS2+1))
C
      call XMXV(C(1,1,NS2),M,X(1,NS2+1),M,DT1)
      call SAXPY(M,-1.0,DT1,1,DX(1,NS2),1)
      call XMXV(B(1,1,NS2),M,DX(1,NS2),M,X(1,NS2))
C
C        RESOLUTION
C
CUHS     CALL TSKSTART(ITSKMB,RESMB)
      call RESMB(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,CI,
     &           DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,CTY1,
     &           DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,DT2,
     &           DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,X,Y,
     &           XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,
     &           SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     WAIT FOR THE COMPLETION OF RESOLUTION
C
CUHS     CALL TSKWAIT(ITSKMB)
C
      call RESMT(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,CI,
     &           DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,CTY1,
     &           DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,DT2,
     &           DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,X,Y,
     &           XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,
     &           SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
      end subroutine solvex
CUHS DECK RESMT
      subroutine RESMT(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                 BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                 CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                 CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                 ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                 TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,
     &                 MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C
C     RESOLUTION (MIDDLE->TOP)
C
      do I = NS2-1,1,-1
        call XMXV(C(1,1,I),M,X(1,I+1),M,DT1)
        call SAXPY(M,-1.0,DT1,1,DX(1,I),1)
        call XMXV(B(1,1,I),M,DX(1,I),M,X(1,I))
      end do
      end subroutine resmt
CUHS DECK RESMB
      subroutine RESMB(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                 BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                 CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                 CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                 ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                 TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,
     &                 MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C
C     RESOLUTION (MIDDLE->BOTTOM)
C
      do I = NS2+1,N
        call XMXV(A(1,1,I),M,X(1,I),M,DT2)
        call SAXPY(M,-1.0,DT2,1,DX(1,I+1),1)
        call XMXV(B(1,1,I+1),M,DX(1,I+1),M,X(1,I+1))
      end do
      end subroutine resmb
CUHS DECK SOLVEY
      subroutine SOLVEY(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. External Calls ..
      external RESYMB, RESYMT, SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C     PREPARE THE TASK ARRAYS
C
C--sh-000831         ITSKMT(1)=3
C--sh-000831         ITSKMT(3)='TASK4'
C--sh-000831         ITSKMB(1)=3
C--sh-000831         ITSKMB(3)='TASK3'
C
C     BACKSOLVE FOR Y
C     ***************
C
C        SOLVE FOR Y(N/2)
C
      call XMXV(F(1,1,NS2),MY,X(1,NS2),M,DTY1)
      call SAXPY(MY,-1.0,DTY1,1,DY(1,NS2),1)
      call XMXV(G(1,1,NS2),MY,X(1,NS2+1),M,DTY1)
      call SAXPY(MY,-1.0,DTY1,1,DY(1,NS2),1)
      call XMXV(D(1,1,NS2),MY,DY(1,NS2),MY,Y(1,NS2))
C
C        SOLVE FOR Y
C
CUHS     CALL TSKSTART(ITSKMB,RESYMB)
      call RESYMB(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
C     WAIT FOR THE COMPLETION OF RESOLUTION
C
CUHS     CALL TSKWAIT(ITSKMB)
C
      call RESYMT(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &            CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &            CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,CTY2,
     &            DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,XNORM,
     &            X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,
     &            AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
      end subroutine solvey
CUHS DECK RESYMT
      subroutine RESYMT(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C
C     RESOLUTION (MIDDLE->TOP)
C
      do I = NS2-1,1,-1
        call XMXV(F(1,1,I),MY,X(1,I),M,DTY1)
        call SAXPY(MY,-1.0,DTY1,1,DY(1,I),1)
        call XMXV(G(1,1,I),MY,X(1,I+1),M,DTY1)
        call SAXPY(MY,-1.0,DTY1,1,DY(1,I),1)
        call XMXV(D(1,1,I),MY,DY(1,I),MY,Y(1,I))
      end do
      end subroutine resymt
CUHS DECK RESYMB
      subroutine RESYMB(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C
C     RESOLUTION (MIDDLE->BOTTOM)
C
      do I = NS2+1,N
        call XMXV(F(1,1,I),MY,X(1,I),M,DTY2)
        call SAXPY(MY,-1.0,DTY2,1,DY(1,I),1)
        call XMXV(G(1,1,I),MY,X(1,I+1),M,DTY2)
        call SAXPY(MY,-1.0,DTY2,1,DY(1,I),1)
        call XMXV(D(1,1,I),MY,DY(1,I),MY,Y(1,I))
      end do
      end subroutine resymb
CUHS DECK STPFWD
      subroutine STPFWD(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer J,K
C
C.. Intrinsic Functions ..
      intrinsic ABS, SQRT
C
C ... Executable Statements ...
C
C
C
C     NORMALIZE VECTOR
C
      XNORM = 0.0
      do K = 1,N+1
        do J = 1,M
          XNORM = XNORM + X(J,K)**2
        end do
      end do
      do K = 1,N
        do J = 1,MY
          XNORM = XNORM + Y(J,K)**2
        end do
      end do
      XNORM = SQRT(XNORM)
C
C     REDEFINE RHS
C
      NXCOMP = 0
      NYCOMP = 0
C
      do K = 1,N+1
        do J = 1,M
          X(J,K) = X(J,K) / XNORM
          if (ABS(ABS(XOLD(J,K))-ABS(X(J,K))) .gt. EPSPAM) then
            NXCOMP = NXCOMP + 1
          end if
          XOLD(J,K) = X(J,K)
        end do
      end do
C
      do K = 1,N
        do J = 1,MY
          Y(J,K) = Y(J,K) / XNORM
          if (ABS(ABS(YOLD(J,K))-ABS(Y(J,K))) .gt. EPSPAM) then
            NYCOMP = NYCOMP + 1
          end if
          YOLD(J,K) = Y(J,K)
        end do
      end do
      end subroutine stpfwd
CUHS DECK CONTROL
      subroutine CONTROL(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                   AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                   BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,
     &                   BT2,BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,
     &                   SCY2,ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,
     &                   XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,
     &                   SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),TMP1(MD),
     &     TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I,J
C
C.. External Calls ..
      external SAXPY, XMXV
C
C.. Intrinsic Functions ..
      intrinsic SQRT
C
C ... Executable Statements ...
C
C
C     MULTIPLY R=A*X
C
      do J = 1,N+1
        do I = 1,M
          R(I,J) = 0.0
        end do
      end do
C
      do J = 1,N
        do I = 1,MY
          RY(I,J) = 0.0
        end do
      end do
C
      call XMXV(BI(1,1,1),M,X(1,1),M,R(1,1))
C
      do I = 1,N
        call XMXV(AI(1,1,I),M,X(1,I),M,R(1,I+1))
        call XMXV(BI(1,1,I+1),M,X(1,I+1),M,TMP1)
        call SAXPY(M,1.0,TMP1,1,R(1,I+1),1)
        call XMXV(CI(1,1,I),M,X(1,I+1),M,TMP2)
        call SAXPY(M,1.0,TMP2,1,R(1,I),1)
C
        call XMXV(EI(1,1,I),M,Y(1,I),MY,TMP1)
        call SAXPY(M,1.0,TMP1,1,R(1,I),1)
        call XMXV(HI(1,1,I),M,Y(1,I),MY,TMP2)
        call SAXPY(M,1.0,TMP2,1,R(1,I+1),1)
C
        call XMXV(FI(1,1,I),MY,X(1,I),M,RY(1,I))
        call XMXV(GI(1,1,I),MY,X(1,I+1),M,TMPY1)
        call SAXPY(MY,1.0,TMPY1,1,RY(1,I),1)
        call XMXV(DI(1,1,I),MY,Y(1,I),MY,TMPY2)
        call SAXPY(MY,1.0,TMPY2,1,RY(1,I),1)
      end do
C
C      PERFORM D-AP*X
C
      do J = 1,N+1
        do I = 1,M
          R(I,J) = DIX(I,J) - R(I,J)
        end do
      end do
C
      do J = 1,N
        do I = 1,MY
          RY(I,J) = DIY(I,J) - RY(I,J)
        end do
      end do
C
C     NORMS
C
      XNORM = 0.0
      RNORM = 0.0
      do J = 1,N+1
        do I = 1,M
          XNORM = XNORM + X(I,J)**2
          RNORM = RNORM + R(I,J)**2
        end do
      end do
C
      do J = 1,N
        do I = 1,MY
          XNORM = XNORM + Y(I,J)**2
          RNORM = RNORM + RY(I,J)**2
        end do
      end do
C
      XNORM = SQRT(XNORM)
C
      RNORM = SQRT(RNORM)
      end subroutine control
CUHS DECK OUTPUT
      subroutine OUTPUT(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE,RELRESID,RELGATE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C     RELRESID is EIGRESID's gating relative residual and RELGATE the
C     SQRT(EPSPAM) value it was gated against, printed next to the
C     RNORM backward-error receipt.
      real RELGATE,RELRESID
C
C.. External Calls ..
      external OUTEIG, OUTELS
C
C ... Executable Statements ...
C
C
C
      if (NITMAX .eq. 1) then
        call OUTELS(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &              CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &              CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,
     &              CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,
     &              XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,
     &              TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE)
      end if
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /08/12/88/
C
C
      if (NITMAX .gt. 1) then
        call OUTEIG(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,BI,
     &              CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,CTE1,
     &              CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,CTE2,
     &              CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,ALNORM,RNORM,
     &              XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,TMP1,TMP2,TMPY1,
     &              TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,MDY,NA,NCASE,
     &              RELRESID,RELGATE)
      end if
      end subroutine output
CUHS DECK OUTELS
      subroutine OUTELS(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      use tpr_param, only: iunit_16
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),
     &     TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C ... Executable Statements ...
C
 100  format (1x,'XNORM =',1pe10.5,3x,'RNORM =',f10.5)
C
C
      write (6,FMT = 100) XNORM, RNORM
      write (iunit_16,100) XNORM, RNORM
 120  format (
     &//1x,'NUMBER OF NEGATIVE EIGENVALUES =',i5,//1x,
     &'NUMBER OF NEGATIVE X - PIVOTS  =',i5,//1x,
     &'NUMBER OF NEGATIVE Y - PIVOTS  =',i5)
C
      write (6,FMT = 120) NEGEIG, NXPNEG, NYPNEG
      write (iunit_16,120) NEGEIG, NXPNEG, NYPNEG
      end subroutine outels
CUHS DECK OUTEIG
      subroutine OUTEIG(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,
     &                  AI,BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,
     &                  BTY1,CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,
     &                  BTY2,CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,
     &                  ALAM,ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,
     &                  YPIVOT,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,
     &                  MD,ND,ND1,MDY,NA,NCASE,RELRESID,RELGATE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      use tpr_param, only: iunit_16
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),
     &     YPIVOT(MDY),TMP1(MD),TMP2(MD),TMPY1(MDY),TMPY2(MDY),
     &     AMAT,W,SCR1,SCR2
C     RELRESID is EIGRESID's gating relative residual and RELGATE the
C     SQRT(EPSPAM) value it was gated against.
      real RELGATE,RELRESID
C
C ... Executable Statements ...
C
 100  format (
     &'1',/1x,'EIGENVALUE SHIFT              =',1pe15.5,//1x,
     &'RAYLEIGH QUOTIENT             =',e15.5,//1x,
     &'EIGENVALUE FROM NORMALIZATION =',e15.5)
C
C
      write (6,FMT = 100) AL0, ALAM, ALNORM
      write (iunit_16,100) AL0, ALAM, ALNORM
 110  format (
     &//1x,'MAX. NUMBER OF ITERATIONS =',i5,//1x,
     &'ITERATIONS DONE           =',i5)
      write (6,FMT = 110) NITMAX, NIT
      write (iunit_16,110) NITMAX, NIT
 120  format (
     &//1x,'NUMBER OF NEGATIVE EIGENVALUES =',i20,//1x,
     &'NUMBER OF NEGATIVE X - PIVOTS  =',i20,//1x,
     &'NUMBER OF NEGATIVE Y - PIVOTS  =',i20)
      write (6,FMT = 120) NEGEIG, NXPNEG, NYPNEG
      write (iunit_16,120) NEGEIG, NXPNEG, NYPNEG
 130  format (
     &//1x,'NUMBER OF NON CONVERGED X COMPONENTS =',i5,//1x,
     &'NUMBER OF NON CONVERGED Y COMPONENTS =',i5)
      write (6,FMT = 130) NXCOMP, NYCOMP
      write (iunit_16,130) NXCOMP, NYCOMP
 140  format (
     &//1x,'CONVERGED IF ERROR SMALLER THEN ',1pe13.5,
     &' NORMALIZED GENERALIZED EIGEN-RESIDUAL = ',1pe13.5)
      write (6,FMT = 140) EPSPAM,RNORM
      write (iunit_16,140) EPSPAM,RNORM
 145  format (
     &/1x,'RELATIVE EIGEN-RESIDUAL |AX-LBX|/(|L||BX|) = ',1pe13.5,
     &' PUBLICATION GATE SQRT(EPSPAM) = ',1pe13.5)
      write (6,FMT = 145) RELRESID,RELGATE
      write (iunit_16,145) RELRESID,RELGATE
 150  format ('1')
      write (6,FMT = 150)
      write (iunit_16,150)
      end subroutine outeig
CUHS DECK EIGEN                            LAST MODIFIED /12.12.88/
      subroutine EIGEN(A,B,C,D,E,F,G,H,BA,BB,BC,BD,BE,BF,BG,BH,BL,BU,AI,
     &                 BI,CI,DI,EI,FI,GI,HI,DX,DY,DIX,DIY,R,RY,BT1,BTY1,
     &                 CTE1,CTY1,DT1,DTT1,DTY1,DTTY1,SC1,SCY1,BT2,BTY2,
     &                 CTE2,CTY2,DT2,DTT2,DTY2,DTTY2,SC2,SCY2,ALAM,
     &                 ALNORM,RNORM,XNORM,X,Y,XOLD,YOLD,XPIVOT,YPIVOT,
     &                 TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2,MD,ND,ND1,
     &                 MDY,NA,NCASE)
CCOMDECK COMBLAP  COMMON -> PARAMETERS                  /03/02/89/
C
      use AUXINT
      use COMPAM
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NA,NCASE
      real A(MD,MD,ND),B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),F(MDY,MD,ND),G(MDY,MD,ND),H(MD,MDY,ND),
     &     BA(MD,MD,ND),BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),BH(MD,MDY,ND),
     &     BL(MD,MD,ND),BU(MD,MD,ND),AI(MD,MD,ND),BI(MD,MD,ND1),
     &     CI(MD,MD,ND),DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),DX(MD,ND1),DY(MDY,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),BT1(MD,MD),
     &     BTY1(MD,MD),CTE1(MD,MD),CTY1(MD,MDY),DT1(MD),DTT1(MD),
     &     DTY1(MDY),DTTY1(MD)
      real SC1(2*MD),SCY1(2*MDY),BT2(MD,MD),BTY2(MD,MD),CTE2(MD,MD),
     &     CTY2(MD,MDY),DT2(MD),DTT2(MD),DTY2(MDY),DTTY2(MD),SC2(2*MD),
     &     SCY2(2*MDY),ALAM,ALNORM,RNORM,XNORM,X(MD,ND1),Y(MDY,ND),
     &     XOLD(MD,ND1),YOLD(MDY,ND),XPIVOT(MD),YPIVOT(MDY),TMP1(MD),
     &     TMP2(MD),TMPY1(MDY),TMPY2(MDY),AMAT,W,SCR1,SCR2
C
C.. Local Scalars ..
      integer I,J,K
      real ZA,ZAL
C
C.. External Calls ..
      external SAXPY, XMXV
C
C ... Executable Statements ...
C
C
C     COMPUTE RAYLEIGH QUOTIENT
C
C
C     MULTIPLY R=A*X
C
      do J = 1,N+1
        do I = 1,M
          R(I,J) = 0.0
        end do
      end do
C
C--sh-000831      IF (LEIGPR.EQ.1) THEN
C--sh-000831      WRITE(16,1000)
C--sh-000831 1000 FORMAT(/'  EIGEN:'/
C--sh-000831     $'   J'8X'X(1,J)'8X'X(2,J)'8X'Y(1,J)'8X'Y(2,J)'/)
C--sh-000831C
C--sh-000831      J=0
C--sh-000831      WRITE(16,1001) J, X(1,1),X(2,1)
C--sh-000831 1001 FORMAT(I4,104E14.6)
C--sh-000831      DO 101 J = 1,N
C--sh-000831  101 WRITE(16,1001) J, X(1,J+1),X(2,J+1), Y(1,J),Y(2,J)
C--sh-000831      END IF
C
      do J = 1,N
        do I = 1,MY
          RY(I,J) = 0.0
        end do
      end do
C
      call XMXV(BI(1,1,1),M,X(1,1),M,R(1,1))
C
      do I = 1,N
        call XMXV(AI(1,1,I),M,X(1,I),M,R(1,I+1))
        call XMXV(BI(1,1,I+1),M,X(1,I+1),M,TMP1)
        call SAXPY(M,1.0,TMP1,1,R(1,I+1),1)
        call XMXV(CI(1,1,I),M,X(1,I+1),M,TMP2)
        call SAXPY(M,1.0,TMP2,1,R(1,I),1)
C
        call XMXV(EI(1,1,I),M,Y(1,I),MY,TMP1)
        call SAXPY(M,1.0,TMP1,1,R(1,I),1)
        call XMXV(HI(1,1,I),M,Y(1,I),MY,TMP2)
        call SAXPY(M,1.0,TMP2,1,R(1,I+1),1)
C
        call XMXV(FI(1,1,I),MY,X(1,I),M,RY(1,I))
        call XMXV(GI(1,1,I),MY,X(1,I+1),M,TMPY1)
        call SAXPY(MY,1.0,TMPY1,1,RY(1,I),1)
        call XMXV(DI(1,1,I),MY,Y(1,I),MY,TMPY2)
        call SAXPY(MY,1.0,TMPY2,1,RY(1,I),1)
      end do
C
C     MULTIPLY ALAM = X(T) * R
C
      ALAM = 0.0
      do K = 1,N+1
        do J = 1,M
          ALAM = ALAM + X(J,K)*R(J,K)
        end do
      end do
      do K = 1,N
        do J = 1,MY
          ALAM = ALAM + Y(J,K)*RY(J,K)
        end do
      end do
C
C     MULTIPLY R = B * X
C
      do J = 1,N+1
        do I = 1,M
          R(I,J) = 0.0
        end do
      end do
C
      do J = 1,N
        do I = 1,MY
          RY(I,J) = 0.0
        end do
      end do
C
      call XMXV(BB(1,1,1),M,X(1,1),M,R(1,1))
C
      do I = 1,N
        call XMXV(BA(1,1,I),M,X(1,I),M,R(1,I+1))
        call XMXV(BB(1,1,I+1),M,X(1,I+1),M,TMP1)
        call SAXPY(M,1.0,TMP1,1,R(1,I+1),1)
        call XMXV(BC(1,1,I),M,X(1,I+1),M,TMP2)
        call SAXPY(M,1.0,TMP2,1,R(1,I),1)
C
        call XMXV(BE(1,1,I),M,Y(1,I),MY,TMP1)
        call SAXPY(M,1.0,TMP1,1,R(1,I),1)
        call XMXV(BH(1,1,I),M,Y(1,I),MY,TMP2)
        call SAXPY(M,1.0,TMP2,1,R(1,I+1),1)
C
        call XMXV(BF(1,1,I),MY,X(1,I),M,RY(1,I))
        call XMXV(BG(1,1,I),MY,X(1,I+1),M,TMPY1)
        call SAXPY(MY,1.0,TMPY1,1,RY(1,I),1)
        call XMXV(BD(1,1,I),MY,Y(1,I),MY,TMPY2)
        call SAXPY(MY,1.0,TMPY2,1,RY(1,I),1)
      end do
C
C     MULTIPLY ZA = X(T) * R
C
      ZA = 0.0
      do K = 1,N+1
        do J = 1,M
          ZA = ZA + X(J,K)*R(J,K)
        end do
      end do
      do K = 1,N
        do J = 1,MY
          ZA = ZA + Y(J,K)*RY(J,K)
        end do
      end do
      ALAM = ALAM / ZA
C
C     CALCULATE ALNORM
C
      ZAL = 1. / XNORM
      ALNORM = AL0 + ZAL
C
      if (ALAM .lt. AL0) then
        ALNORM = AL0 - ZAL
      end if
      end subroutine eigen
C     EIGRESID returns two receipts for the original generalized
C     pencil and reports whether the eigenpair may be published.
C     RESIDUAL is the Frobenius backward error
C     |A*V-ALAM*B*V|/((|A|_F+|ALAM|*|B|_F)*|V|).  It is insensitive to
C     the eigenvalue whenever |A|_F dominates, so it is a receipt only.
C     RELRESID is the eigenvalue-sensitive relative residual
C     |A*V-ALAM*B*V|/(|ALAM|*|B*V|); RESIDUAL_OK gates it against
C     RELGATE = SQRT(EPSPAM), the Rayleigh-quotient gate returned for
C     the receipt line.  A zero, NaN or infinite |ALAM|*|B*V| is
C     invalid and fails closed.
C     AI..HI are the FILTER copies saved before SHIFT; BA..BH are the
C     unshifted generalized-B blocks and are not reduced in PAMERA.
C
      subroutine EIGRESID(AI,BI,CI,DI,EI,FI,GI,HI,BA,BB,BC,BD,BE,
     &                    BF,BG,BH,ALAM,X,Y,R,RY,RESIDUAL,RELRESID,
     &                    RELGATE,RESIDUAL_OK,MD,ND,ND1,MDY)
      use COMPAM
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
      logical RESIDUAL_OK
      real AI(MD,MD,ND),BI(MD,MD,ND1),CI(MD,MD,ND),
     &     DI(MDY,MDY,ND),EI(MD,MDY,ND),FI(MDY,MD,ND),
     &     GI(MDY,MD,ND),HI(MD,MDY,ND),BA(MD,MD,ND),
     &     BB(MD,MD,ND1),BC(MD,MD,ND),BD(MDY,MDY,ND),
     &     BE(MD,MDY,ND),BF(MDY,MD,ND),BG(MDY,MD,ND),
     &     BH(MD,MDY,ND),ALAM,X(MD,ND1),Y(MDY,ND),R(MD,ND1),
     &     RY(MDY,ND),RESIDUAL,RELRESID,RELGATE
C
C.. Local Scalars ..
      logical PRODUCTLE,TERM_A,TERM_B,VALUES_FINITE
      real ABSALAM,ACOEF,ASCALE,ASSQ,BCOEF,BSCALE,BSSQ,BVSCALE,
     &     BVSSQ,DENOMS,LOGHUGE,LOGPSCALE,LOGREL,LOGRES,LOGTINY,
     &     PRODUCTQUOTIENT,QUOTIENTPRODUCT,RSCALE,RSSQ,XSCALE,XSSQ
C
C.. External Calls ..
      external PENCILMXV,PRODUCTLE,PRODUCTQUOTIENT,QUOTIENTPRODUCT,
     &         SCALEDSSQ,ZEROBLOCKS
C
C.. Intrinsic Functions ..
      intrinsic ABS,EXP,HUGE,LOG,SIGN,SQRT,TINY
C
C ... Executable Statements ...
C
      RESIDUAL = HUGE(1.0)
      RELRESID = HUGE(1.0)
      RELGATE = HUGE(1.0)
      RESIDUAL_OK = .false.
      if (.not. ieee_is_finite(EPSPAM) .or. EPSPAM .le. 0.0) return
      RELGATE = SQRT(EPSPAM)
      if (.not. ieee_is_finite(ALAM)) return

C     Pre-scan the vector and both pencils.  SCALEDSSQ represents each
C     norm as SCALE*SQRT(SSQ), avoiding premature squares.
      XSCALE = 0.0
      XSSQ = 1.0
      VALUES_FINITE = .true.
      call SCALEDSSQ(MD*ND1,X,XSCALE,XSSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*ND,Y,XSCALE,XSSQ,VALUES_FINITE)
      ASCALE = 0.0
      ASSQ = 1.0
      BSCALE = 0.0
      BSSQ = 1.0
      call SCALEDSSQ(MD*MD*ND,AI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MD*ND1,BI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MD*ND,CI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MDY*ND,DI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MDY*ND,EI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MD*ND,FI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MD*ND,GI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MDY*ND,HI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MD*ND,BA,BSCALE,BSSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MD*ND1,BB,BSCALE,BSSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MD*ND,BC,BSCALE,BSSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MDY*ND,BD,BSCALE,BSSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MDY*ND,BE,BSCALE,BSSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MD*ND,BF,BSCALE,BSSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MD*ND,BG,BSCALE,BSSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MDY*ND,BH,BSCALE,BSSQ,VALUES_FINITE)

      if (.not. VALUES_FINITE) return
      ABSALAM = ABS(ALAM)
      TERM_A = ASCALE .ne. 0.0
      TERM_B = BSCALE .ne. 0.0 .and. ABSALAM .ne. 0.0
      if (XSCALE .eq. 0.0 .or. .not. (TERM_A .or. TERM_B)) return

C     Normalize A, ALAM*B, and V before forming any product.  Compare
C     ASCALE with ABS(ALAM)*BSCALE by binary exponent and fraction, so
C     the product itself never overflows or underflows.  At least one
C     resulting pencil coefficient is exactly one; the other is a
C     bounded ratio evaluated without an out-of-range intermediate.
C     LOGPSCALE is LOG(PSCALE) for PSCALE = MAX(ASCALE,|ALAM|*BSCALE),
C     accumulated as a sum of logarithms for the same reason.
      ACOEF = 0.0
      BCOEF = 0.0
      if (TERM_A .and. TERM_B) then
        if (PRODUCTLE(ASCALE,ABSALAM,BSCALE)) then
          ACOEF = QUOTIENTPRODUCT(ASCALE,ABSALAM,BSCALE)
          BCOEF = -SIGN(1.0,ALAM)
          LOGPSCALE = LOG(ABSALAM) + LOG(BSCALE)
        else
          ACOEF = 1.0
          BCOEF = -SIGN(1.0,ALAM)*
     &            PRODUCTQUOTIENT(ABSALAM,BSCALE,ASCALE)
          LOGPSCALE = LOG(ASCALE)
        end if
      else if (TERM_A) then
        ACOEF = 1.0
        LOGPSCALE = LOG(ASCALE)
      else
        BCOEF = -SIGN(1.0,ALAM)
        LOGPSCALE = LOG(ABSALAM) + LOG(BSCALE)
      end if

C     Accumulate B*V on its own, in the shared B/vector scale, so the
C     relative residual has an independent eigenvector-aware
C     denominator |ALAM|*|B*V| instead of the pencil Frobenius norms.
      BVSCALE = 0.0
      BVSSQ = 1.0
      if (TERM_B) then
        call ZEROBLOCKS(R,RY,MD,ND,ND1,MDY)
        call PENCILMXV(BA,BB,BC,BD,BE,BF,BG,BH,X,Y,R,RY,BSCALE,
     &                 XSCALE,1.0,MD,ND,ND1,MDY)
        call SCALEDSSQ(MD*ND1,R,BVSCALE,BVSSQ,VALUES_FINITE)
        call SCALEDSSQ(MDY*ND,RY,BVSCALE,BVSSQ,VALUES_FINITE)
        if (.not. VALUES_FINITE) return
      end if

C     R and RY hold (A*V-ALAM*B*V)/(PSCALE*XSCALE), where PSCALE is
C     max(ASCALE,ABS(ALAM)*BSCALE).  Each matrix
C     and vector entry is divided by its own finite max magnitude
C     before multiplication, so finite extreme-scale factors are not
C     lost or overflowed in an unscaled intermediate product.
      call ZEROBLOCKS(R,RY,MD,ND,ND1,MDY)
      if (TERM_A) then
        call PENCILMXV(AI,BI,CI,DI,EI,FI,GI,HI,X,Y,R,RY,ASCALE,
     &                 XSCALE,ACOEF,MD,ND,ND1,MDY)
      end if
      if (TERM_B) then
        call PENCILMXV(BA,BB,BC,BD,BE,BF,BG,BH,X,Y,R,RY,BSCALE,
     &                 XSCALE,BCOEF,MD,ND,ND1,MDY)
      end if

      RSCALE = 0.0
      RSSQ = 1.0
      call SCALEDSSQ(MD*ND1,R,RSCALE,RSSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*ND,RY,RSCALE,RSSQ,VALUES_FINITE)
      if (.not. VALUES_FINITE) return

      LOGHUGE = LOG(HUGE(1.0))
      LOGTINY = LOG(TINY(1.0))

C     The common pencil/vector factors cancel from numerator and
C     denominator.  What remains is the Frobenius backward error.
      DENOMS = (ACOEF*SQRT(ASSQ)+ABS(BCOEF)*SQRT(BSSQ)) *
     &         SQRT(XSSQ)
      if (RSCALE .eq. 0.0) then
        RESIDUAL = 0.0
      else
        LOGRES = LOG(RSCALE) + 0.5*LOG(RSSQ) - LOG(DENOMS)
        if (LOGRES .ge. LOGHUGE) then
          RESIDUAL = HUGE(1.0)
        else if (LOGRES .le. LOGTINY) then
          RESIDUAL = 0.0
        else
          RESIDUAL = EXP(LOGRES)
        end if
      end if

C     Publication gate.  RELRESID restores the ALAM sensitivity the
C     backward error loses: |A*V-ALAM*B*V| is RSCALE*SQRT(RSSQ) times
C     PSCALE*XSCALE and |B*V| is BVSCALE*SQRT(BVSSQ) times
C     BSCALE*XSCALE, so XSCALE cancels and the rest is a log sum.
C     The gate is SQRT(EPSPAM), not EPSPAM.  For this symmetric
C     definite pencil ALAM is a Rayleigh quotient, whose error is
C     quadratic in the eigenvector error that RELRESID measures, so an
C     eigenvalue accurate to EPSPAM corresponds to RELRESID at or
C     below SQRT(EPSPAM).  Compared in logs, that is 0.5*LOG(EPSPAM).
      if (.not. TERM_B .or. BVSCALE .eq. 0.0) return
      if (RSCALE .eq. 0.0) then
        RELRESID = 0.0
        RESIDUAL_OK = .true.
        return
      end if
      LOGREL = LOG(RSCALE) + 0.5*LOG(RSSQ) + LOGPSCALE -
     &         LOG(ABSALAM) - LOG(BSCALE) - LOG(BVSCALE) -
     &         0.5*LOG(BVSSQ)
      RESIDUAL_OK = LOGREL .le. 0.5*LOG(EPSPAM)
      if (LOGREL .ge. LOGHUGE) then
        RELRESID = HUGE(1.0)
      else if (LOGREL .le. LOGTINY) then
        RELRESID = 0.0
      else
        RELRESID = EXP(LOGREL)
      end if
      end subroutine eigresid
C     ZEROBLOCKS clears the block residual accumulators R and RY.

      subroutine ZEROBLOCKS(R,RY,MD,ND,ND1,MDY)
      implicit none
      integer I,J,MD,ND,ND1,MDY
      real R(MD,ND1),RY(MDY,ND)

      do J = 1,ND1
        do I = 1,MD
          R(I,J) = 0.0
        end do
      end do
      do J = 1,ND
        do I = 1,MDY
          RY(I,J) = 0.0
        end do
      end do
      end subroutine zeroblocks
C     PENCILMXV adds FACTOR*(P/PSCALE)*(V/XSCALE) to the block vector
C     (R,RY) for the block pencil P = (PA,...,PH).  The filtered A
C     pencil (AI..HI) and the generalized B pencil (BA..BH) share this
C     block wiring, so EIGRESID drives both through this routine.

      subroutine PENCILMXV(PA,PB,PC,PD,PE,PF,PG,PH,X,Y,R,RY,PSCALE,
     &                     XSCALE,FACTOR,MD,ND,ND1,MDY)
      implicit none
      integer I,MD,ND,ND1,MDY
      real PA(MD,MD,ND),PB(MD,MD,ND1),PC(MD,MD,ND),PD(MDY,MDY,ND),
     &     PE(MD,MDY,ND),PF(MDY,MD,ND),PG(MDY,MD,ND),PH(MD,MDY,ND),
     &     X(MD,ND1),Y(MDY,ND),R(MD,ND1),RY(MDY,ND),PSCALE,XSCALE,
     &     FACTOR
      external NORMALIZEDMXV

      call NORMALIZEDMXV(PB(1,1,1),MD,X(1,1),MD,R(1,1),
     &                   PSCALE,XSCALE,FACTOR)
      do I = 1,ND
        call NORMALIZEDMXV(PA(1,1,I),MD,X(1,I),MD,R(1,I+1),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PB(1,1,I+1),MD,X(1,I+1),MD,R(1,I+1),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PC(1,1,I),MD,X(1,I+1),MD,R(1,I),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PE(1,1,I),MD,Y(1,I),MDY,R(1,I),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PH(1,1,I),MD,Y(1,I),MDY,R(1,I+1),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PF(1,1,I),MDY,X(1,I),MD,RY(1,I),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PG(1,1,I),MDY,X(1,I+1),MD,RY(1,I),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PD(1,1,I),MDY,Y(1,I),MDY,RY(1,I),
     &                     PSCALE,XSCALE,FACTOR)
      end do
      end subroutine pencilmxv
C     SCALEDSSQ updates SCALE and SSQ so SCALE*SQRT(SSQ) is the
C     Euclidean norm of VALUES without squaring them.  A NaN or
C     infinity leaves VALID false for EIGRESID's fail-closed result.

      subroutine SCALEDSSQ(N,VALUES,SCALE,SSQ,VALID)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      integer I,N
      logical VALID
      real SCALE,SSQ,VALUES(*),MAGNITUDE
      intrinsic ABS

      if (.not. VALID) return
      do I = 1,N
        if (.not. ieee_is_finite(VALUES(I))) then
          VALID = .false.
          return
        end if
        MAGNITUDE = ABS(VALUES(I))
        if (MAGNITUDE .ne. 0.0) then
          if (SCALE .lt. MAGNITUDE) then
            SSQ = 1.0 + SSQ*(SCALE/MAGNITUDE)**2
            SCALE = MAGNITUDE
          else
            SSQ = SSQ + (MAGNITUDE/SCALE)**2
          end if
        end if
      end do
      if (.not. ieee_is_finite(SCALE) .or.
     &    .not. ieee_is_finite(SSQ)) VALID = .false.
      end subroutine scaledssq
C     NORMALIZEDMXV adds FACTOR*(A/ASCALE)*(X/XSCALE) to Y.
C     Its caller guarantees nonzero scales and factors of magnitude at
C     most one, so every multiplication is in the shared residual scale.
C     The column factor FACTOR*(X(J)/XSCALE) is hoisted out of the row
C     loop, which leaves one division per element instead of two and
C     makes the row index the contiguous one.  The reciprocals
C     1/XSCALE and FACTOR/ASCALE are deliberately NOT precomputed: a
C     subnormal scale makes them overflow, while every quotient formed
C     here is bounded by one, which is the no-overflow contract
C     EIGRESID relies on.  Per-element accumulation order into Y is
C     unchanged.

      subroutine NORMALIZEDMXV(A,LDA,X,LDB,Y,ASCALE,XSCALE,FACTOR)
      implicit none
      integer I,J,LDA,LDB
      real A(LDA,LDB),X(LDB),Y(LDA),ASCALE,XSCALE,FACTOR,XJ

      do J = 1,LDB
        XJ = FACTOR*(X(J)/XSCALE)
        do I = 1,LDA
          Y(I) = Y(I) + (A(I,J)/ASCALE)*XJ
        end do
      end do
      end subroutine normalizedmxv
C     PRODUCTLE compares A with B*C without forming B*C.  All inputs
C     are positive and finite on its EIGRESID call path.

      logical function PRODUCTLE(A,B,C)
      implicit none
      integer EA,EP
      real A,B,C,FA,FP
      intrinsic EXPONENT,FRACTION

      EA = EXPONENT(A)
      EP = EXPONENT(B) + EXPONENT(C)
      FA = FRACTION(A)
      FP = FRACTION(B)*FRACTION(C)
      if (FP .lt. 0.5) then
        FP = 2.0*FP
        EP = EP - 1
      end if
      PRODUCTLE = EA .lt. EP .or. (EA .eq. EP .and. FA .le. FP)
      end function productle
C     PRODUCTQUOTIENT evaluates A*B/C when that ratio is at most one.

      real function PRODUCTQUOTIENT(A,B,C)
      implicit none
      integer E
      real A,B,C,F
      intrinsic EXPONENT,FRACTION,SCALE

      E = EXPONENT(A) + EXPONENT(B) - EXPONENT(C)
      F = FRACTION(A)*FRACTION(B)/FRACTION(C)
      PRODUCTQUOTIENT = SCALE(F,E)
      end function productquotient
C     QUOTIENTPRODUCT evaluates A/(B*C) when that ratio is at most one.

      real function QUOTIENTPRODUCT(A,B,C)
      implicit none
      integer E
      real A,B,C,F
      intrinsic EXPONENT,FRACTION,SCALE

      E = EXPONENT(A) - EXPONENT(B) - EXPONENT(C)
      F = FRACTION(A)/(FRACTION(B)*FRACTION(C))
      QUOTIENTPRODUCT = SCALE(F,E)
      end function quotientproduct
      subroutine FMIND(A,D,N,LDA,SCR,DET,EPS,M,MODE)
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C                                                                C
C INPUT:                                                         C
C    A    : A GIVEN REAL MATRIX A(LDA,N+M).                      C
C    N    : # OF EQUATIONS.(IE. # OF ROWS OF A*X = B)            C
C           A EQ. A(1:N,1:N). B EQ. A(1:N,N+1:N+M)               C
C    LDA  : LEADING DIMENSION OF MATRIX A.                       C
C    SCR  : A GIVEN WORKING SPACE,SCR(N).                        C
C    EPS  : A GIVEN LOWER LIMIT FOR DETERMINANT PARTIAL PRODUCT. C
C           INVERSION IS DECLARED SINGULAR IF AT ANY PRODUCTION  C
C           STEP THE PARTIAL PRODUCT OF PIVOT ELEMENTS IS LESS   C
C           THAN OR EQUAL TO EPS IN MAGNITUDE.                   C
C    M    : # OF SOURCE COLUMNS OF B, AND # OF SOLUTIONS OF X.   C
C    MODE : IF MODE = 1, BOTH THE INVERSE(A) AND SOLUTIONS ARE   C
C                        RETURNED.                               C
C           IF MODE = 0, ONLY THE SOLUTIONS ARE RETURNED.        C
C OUTPUT:                                                        C
C    DET  : THE DETERMINANT OF A(1:N,1:N).                       C
C          D(1:N) CONTAINS THE PIVOTS OF A
C    MODE = 1                                                    C
C           (A) A(1:N,1:N) = INVERSE(ORIGINAL(A(1:N,1:N)))       C
C           (B) A(1:N,N+1,N+M) CONTAINS THE SOLUTIONS OF AX=B.   C
C    MODE = 0                                                    C
C           (A) A(1:N,N+1,N+M) CONTAINS THE SOLUTIONS OF AX=B.   C
C           (B) A(1:N,1:N) IS DESTROIED.                         C
C exit :                                                        C
C           IF THE DET OF PARTIAL PRODUCT OF PIVOTS IS LESS      C
C           THAN OR EQUAL TO EPS, THEN exit.                    C
C                                                                C
C    WRITTEN BY CHAO WU YANG, CRI            OCT., 1986          C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C--sh-000829      INTEGER N,LDA,M,MODE,SCR(1)
C--sh-000829      REAL A(LDA,1),D(1),DET,EPS
C--sh+000829>>>>>>>>>>
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer LDA,N,SCR(*),M,MODE
      integer LDA,N,M,MODE
      real SCR(*)
      real A(LDA,*),D(*),DET,EPS
C
C.. External Calls ..
      external FMNIND, FMNSOL
C
C ... Executable Statements ...
C
C--sh+000829<<<<<<<<<<
      if (MODE .eq. 0) then
        call FMNSOL(A,D,N,LDA,SCR,DET,EPS,M)
      else
        call FMNIND(A,D,N,LDA,SCR,DET,EPS,M)
      end if
      end subroutine fmind
      subroutine FMNSOL(A,D,N,NDM,SRC,DET,EPS,M)
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C  THIS SUBROUTINE SOLVES THE EQUATIONS ONLY.       C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C--sh-000829      INTEGER NDM,SRC(1),M
C--sh-000829      REAL A(NDM,1),D(1),DET,EPS,T1,TEMP,TEMP1
C--sh+000829>>>>>>>>>>
C
C.. Implicits ..
      use tpr_param, only: iunit_16
      implicit none
C
C.. Formal Arguments ..
!RG      integer NDM,N,SRC(*),M
      integer NDM,N,M
      real SRC(*)
      real A(NDM,*),D(*),DET,EPS
C
C.. Local Scalars ..
      integer I,IPVT1,IPVT2,IPVT3,IPVT4,ITEMP,K,KA,KB,LAST,MTEMP,NEXT
      real T1,TEMP,TEMP1
C
C.. External Functions ..
      integer ISAMAX
      external ISAMAX
C
C.. Intrinsic Functions ..
      intrinsic ABS
C
C ... Executable Statements ...
C
      DET = 1.0
      K = 1
      LAST = N - 5
      do while (K .le. LAST)
C  FIND FIRST PIVOTING IPVT1
        IPVT1 = ISAMAX(N-K+1,A(K,K),1) + K - 1
        SRC(K) = IPVT1
        DET = DET * A(IPVT1,K)
        D(K) = A(IPVT1,K)
        if (ABS(DET) .le. EPS) goto 2000
        if (IPVT1 .ne. K) then
          DET = -DET
*VDIR NODEP                                                             <OK
          do I = K,N+M
            TEMP = A(IPVT1,I)
            A(IPVT1,I) = A(K,I)
            A(K,I) = TEMP
          end do
        end if
C  COMPUTE MULTIPLIERS
        A(K,K) = 1.0e0 / A(K,K)
        T1 = -A(K,K)
        NEXT = K + 1
*VDIR NODEP                                                             <OK
        do ITEMP = K+1,N
          TEMP = T1 * A(ITEMP,K)
          A(ITEMP,NEXT) = A(ITEMP,NEXT) + A(K,NEXT)*TEMP
          A(ITEMP,K) = TEMP
        end do
C  FIND THE NEXT PIVOTING
        IPVT2 = ISAMAX(N-NEXT+1,A(NEXT,NEXT),1) + NEXT - 1
        SRC(K+1) = IPVT2
        DET = DET * A(IPVT2,K+1)
        D(K+1) = A(IPVT2,K+1)
        if (ABS(DET) .le. EPS) goto 2000
        if (IPVT2 .ne. K+1) then
          DET = -DET
*VDIR NODEP                                                             <OK
          do ITEMP = K,N+M
            TEMP = A(IPVT2,ITEMP)
            A(IPVT2,ITEMP) = A(K+1,ITEMP)
            A(K+1,ITEMP) = TEMP
          end do
        end if
        A(K+1,K+1) = 1.0e0 / A(K+1,K+1)
        T1 = -A(K+1,K+1)
*VDIR NODEP                                                             <OK
        do ITEMP = K+2,N
          A(ITEMP,K+1) = A(ITEMP,K+1) * T1
        end do
*VDIR NODEP                                                             <OK
        do ITEMP = K+2,N+M
          A(K+1,ITEMP) = A(K+1,ITEMP) + A(K+1,K)*A(K,ITEMP)
        end do
        NEXT = K + 2
*VDIR NODEP                                                             <OK
        do ITEMP = K+2,N
          A(ITEMP,K+2) =
     &      A(ITEMP,K+2) + A(K,K+2)*A(ITEMP,K) + A(K+1,K+2)*A(ITEMP,K+1)
        end do
        IPVT3 = ISAMAX(N-NEXT+1,A(NEXT,NEXT),1) + NEXT - 1
        SRC(K+2) = IPVT3
        DET = DET * A(IPVT3,K+2)
        D(K+2) = A(IPVT3,K+2)
        if (ABS(DET) .le. EPS) goto 2000
        if (IPVT3 .ne. K+2) then
          DET = -DET
*VDIR NODEP                                                             <OK
          do ITEMP = K,N+M
            TEMP = A(IPVT3,ITEMP)
            A(IPVT3,ITEMP) = A(NEXT,ITEMP)
            A(NEXT,ITEMP) = TEMP
          end do
        end if
        A(NEXT,NEXT) = 1.0e0 / A(NEXT,NEXT)
        T1 = -A(NEXT,NEXT)
*VDIR NODEP                                                             <OK
        do ITEMP = K+3,N
          A(ITEMP,K+2) = T1 * A(ITEMP,K+2)
        end do
*VDIR NODEP                                                             <OK
        do ITEMP = K+3,N+M
          A(K+2,ITEMP) =
     &      A(K+2,ITEMP) + A(K+2,K)*A(K,ITEMP) + A(K+2,K+1)*A(K+1,ITEMP)
        end do
        NEXT = K + 3
*VDIR NODEP                                                             <OK
        do ITEMP = NEXT,N
          A(ITEMP,NEXT) =
     &      A(ITEMP,NEXT) + A(K,NEXT)*A(ITEMP,K) +
     &      A(K+1,NEXT)*A(ITEMP,K+1) + A(K+2,NEXT)*A(ITEMP,K+2)
        end do
        IPVT4 = ISAMAX(N-NEXT+1,A(NEXT,NEXT),1) + NEXT - 1
        SRC(K+3) = IPVT4
        DET = DET * A(IPVT4,K+3)
        D(K+3) = A(IPVT4,K+3)
        if (ABS(DET) .le. EPS) goto 2000
        if (IPVT4 .ne. K+3) then
          DET = -DET
*VDIR NODEP                                                             <OK
          do ITEMP = K,N+M
            TEMP = A(K+3,ITEMP)
            A(K+3,ITEMP) = A(IPVT4,ITEMP)
            A(IPVT4,ITEMP) = TEMP
          end do
        end if
        A(NEXT,NEXT) = 1.0e0 / A(NEXT,NEXT)
        T1 = -A(NEXT,NEXT)
*VDIR NODEP                                                             <OK
        do ITEMP = K+4,N
          A(ITEMP,K+3) = T1 * A(ITEMP,K+3)
        end do
*VDIR NODEP                                                             <OK
        do ITEMP = K+4,N+M
          A(K+3,ITEMP) =
     &      A(K+3,ITEMP) + A(K+3,K)*A(K,ITEMP) + A(K+3,K+1)*A(K+1,ITEMP)
     &      + A(K+3,K+2)*A(K+2,ITEMP)
        end do
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
        do ITEMP = K+4,N+M
*VDIR NODEP                                                             <OK
          do MTEMP = K+4,N
            A(MTEMP,ITEMP) =
     &        A(MTEMP,ITEMP) + A(K,ITEMP)*A(MTEMP,K) +
     &        A(K+1,ITEMP)*A(MTEMP,K+1) + A(K+2,ITEMP)*A(MTEMP,K+2) +
     &        A(K+3,ITEMP)*A(MTEMP,K+3)
          end do
*VDIR NODEP                                                             <OK
        end do
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
CC        CALL SGER4(A(K+4,K),A(K+4,K+4),A(K,K+4),NDM,N-K-3,N-K+M-3)
        TEMP = A(K+3,K+2)
        A(K+3,K+2) = A(IPVT4,K+2)
        A(IPVT4,K+2) = TEMP
        TEMP1 = A(K+3,K+1)
        A(K+3,K+1) = A(IPVT4,K+1)
        A(IPVT4,K+1) = TEMP1
        TEMP = A(K+3,K)
        A(K+3,K) = A(IPVT4,K)
        A(IPVT4,K) = TEMP
        TEMP1 = A(K+2,K+1)
        A(K+2,K+1) = A(IPVT3,K+1)
        A(IPVT3,K+1) = TEMP1
        TEMP = A(K+2,K)
        A(K+2,K) = A(IPVT3,K)
        A(IPVT3,K) = TEMP
        TEMP1 = A(K+1,K)
        A(K+1,K) = A(IPVT2,K)
        A(IPVT2,K) = TEMP1
        K = K + 4
      end do
CCCCC SOME REMAINDER NEEDS TO BE DONE CCCCCCCCCCC
CCCCC SOME REMAINDER NEEDS TO BE DONE CCCCCCCCCCC
      goto (1500,1400,1200,1100,1000) (N-K+1)
      goto 1500
 1000 IPVT1 = ISAMAX(N-K+1,A(K,K),1) + K - 1
      SRC(K) = IPVT1
      DET = DET * A(IPVT1,K)
      D(K) = A(IPVT1,K)
      if (ABS(DET) .le. EPS) goto 2000
      if (IPVT1 .ne. K) then
        DET = -DET
*VDIR NODEP                                                             <OK
        do ITEMP = K,N+M
          TEMP = A(K,ITEMP)
          A(K,ITEMP) = A(IPVT1,ITEMP)
          A(IPVT1,ITEMP) = TEMP
        end do
      end if
      A(K,K) = 1.0e0 / A(K,K)
      T1 = -A(K,K)
*VDIR NODEP                                                             <OK
      do ITEMP = K+1,N
        A(ITEMP,K) = T1 * A(ITEMP,K)
      end do
*VDIR NODEP                                                             <OK
      do MTEMP = N-3,N+M
        A(N-3,MTEMP) = A(N-3,MTEMP) + A(N-4,MTEMP)*A(N-3,N-4)
        A(N-2,MTEMP) = A(N-2,MTEMP) + A(N-4,MTEMP)*A(N-2,N-4)
        A(N-1,MTEMP) = A(N-1,MTEMP) + A(N-4,MTEMP)*A(N-1,N-4)
        A(N,MTEMP) = A(N,MTEMP) + A(N-4,MTEMP)*A(N,N-4)
      end do
      K = K + 1
      goto 1100
 1100 IPVT1 = ISAMAX(N-K+1,A(K,K),1) + K - 1
      SRC(K) = IPVT1
C  FIND DET
      DET = DET * A(IPVT1,K)
      D(K) = A(IPVT1,K)
      if (ABS(DET) .le. EPS) goto 2000
      if (IPVT1 .ne. K) then
        DET = -DET
*VDIR NODEP                                                             <OK
        do ITEMP = K,N+M
          TEMP = A(K,ITEMP)
          A(K,ITEMP) = A(IPVT1,ITEMP)
          A(IPVT1,ITEMP) = TEMP
        end do
      end if
      A(K,K) = 1.0e0 / A(K,K)
      T1 = -A(K,K)
*VDIR NODEP                                                             <OK
      do ITEMP = K+1,N
        A(ITEMP,K) = A(ITEMP,K) * T1
      end do
*VDIR NODEP                                                             <OK
      do MTEMP = N-2,N+M
        A(N-2,MTEMP) = A(N-2,MTEMP) + A(N-3,MTEMP)*A(N-2,N-3)
        A(N-1,MTEMP) = A(N-1,MTEMP) + A(N-3,MTEMP)*A(N-1,N-3)
        A(N,MTEMP) = A(N,MTEMP) + A(N-3,MTEMP)*A(N,N-3)
      end do
      K = K + 1
C--sh-000831      ITEMP = K
C  FOR REMAINDER 3
 1200 SRC(K) = K
      TEMP = ABS(A(K,K))
      TEMP1 = ABS(A(K+1,K))
      if (TEMP .ge. TEMP1) then
        if (TEMP .ge. ABS(A(N,K))) then
          DET = DET * A(K,K)
          D(K) = A(K,K)
          goto 1300
        else
          ITEMP = N
        end if
      else
        ITEMP = K + 1
        if (TEMP1 .lt. ABS(A(N,K))) then
          ITEMP = N
        end if
      end if
      SRC(K) = ITEMP
      DET = -DET*A(ITEMP,K)
*VDIR NODEP                                                             <OK
      do MTEMP = K,N+M
        TEMP = A(K,MTEMP)
        A(K,MTEMP) = A(ITEMP,MTEMP)
        A(ITEMP,MTEMP) = TEMP
      end do
 1300 if (ABS(DET) .le. EPS) goto 2000
      A(N-2,N-2) = 1.0e0 / A(N-2,N-2)
      A(N-1,N-2) = -A(N-1,N-2)*A(N-2,N-2)
      A(N,N-2) = -A(N,N-2)*A(N-2,N-2)
*VDIR NODEP                                                             <OK
      do MTEMP = N-1,N+M
        A(N-1,MTEMP) = A(N-1,MTEMP) + A(N-2,MTEMP)*A(N-1,N-2)
        A(N,MTEMP) = A(N,MTEMP) + A(N-2,MTEMP)*A(N,N-2)
      end do
C  FOR REMAINDER 2
 1400 K = N - 1
      SRC(K) = K
      if (ABS(A(K,K)) .ge. ABS(A(N,K))) then
        DET = DET * A(N-1,N-1)
        D(N-1) = A(N-1,N-1)
      else
        SRC(K) = N
        DET = -DET*A(N,N-1)
*VDIR NODEP                                                             <OK
        do ITEMP = N-1,N+M
          TEMP = A(N-1,ITEMP)
          A(N-1,ITEMP) = A(N,ITEMP)
          A(N,ITEMP) = TEMP
        end do
      end if
      if (ABS(DET) .le. EPS) goto 2000
      A(N-1,N-1) = 1.0e0 / A(N-1,N-1)
      A(N,N-1) = -A(N,N-1)*A(N-1,N-1)
*VDIR NODEP                                                             <OK
      do ITEMP = N,N+M
        A(N,ITEMP) = A(N,ITEMP) + A(N-1,ITEMP)*A(N,N-1)
      end do
 1500 DET = DET * A(N,N)
      D(N) = A(N,N)
      if (ABS(DET) .gt. EPS) then
        A(N,N) = 1.0e0 / A(N,N)
        SRC(N) = N
C  SOLVE B
        if (M .eq. 0) return
        do K = N,5,-4
*VDIR NODEP                                                             <OK
          do KA = N+1,N+M
            TEMP = A(K,KA) * A(K,K)
            A(K-1,KA) = (A(K-1,KA)-TEMP*A(K-1,K)) * A(K-1,K-1)
            A(K,KA) = TEMP
          end do
*VDIR NODEP                                                             <OK
          do KA = N+1,N+M
            TEMP = (A(K-2,KA)-A(K-2,K-1)*A(K-1,KA)-A(K-2,K)*A(K,KA)) *
     &             A(K-2,K-2)
            A(K-3,KA) =
     &        (A(K-3,KA)-A(K-3,K-2)*TEMP-A(K-3,K-1)*A(K-1,KA)-
     &         A(K-3,K)*A(K,KA)) * A(K-3,K-3)
            A(K-2,KA) = TEMP
          end do
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
          do KA = N+1,N+M
*VDIR NODEP                                                             <OK
            do KB = 1,K-4
              A(KB,KA) =
     &          A(KB,KA) - A(KB,K-3)*A(K-3,KA) - A(KB,K-2)*A(K-2,KA) -
     &          A(KB,K-1)*A(K-1,KA) - A(KB,K)*A(K,KA)
            end do
*VDIR NODEP                                                             <OK
          end do
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C        CALL SGER4M(A(1,K-3),A(1,N+1),A(K-3,N+1),NDM,K-4,M)
        end do
        goto (1600,1700,1800,1900) (K)
        return
*VDIR NODEP                                                             <OK
 1600   do KA = N+1,N+M
          A(1,KA) = A(1,KA) * A(1,1)
        end do
        return
*VDIR NODEP                                                             <OK
 1700   do KA = N+1,N+M
          TEMP = A(2,KA) * A(2,2)
          A(1,KA) = (A(1,KA)-A(1,2)*TEMP) * A(1,1)
          A(2,KA) = TEMP
        end do
        return
*VDIR NODEP                                                             <OK
 1800   do KA = N+1,N+M
          TEMP = A(3,KA) * A(3,3)
          A(2,KA) = (A(2,KA)-A(2,3)*TEMP) * A(2,2)
          A(3,KA) = TEMP
        end do
*VDIR NODEP                                                             <OK
        do KA = N+1,N+M
          A(1,KA) = (A(1,KA)-A(1,2)*A(2,KA)-A(1,3)*A(3,KA)) * A(1,1)
        end do
        return
*VDIR NODEP                                                             <OK
 1900   do KA = N+1,N+M
          TEMP = A(4,KA) * A(4,4)
          A(3,KA) = (A(3,KA)-A(3,4)*TEMP) * A(3,3)
          A(4,KA) = TEMP
        end do
*VDIR NODEP                                                             <OK
        do KA = N+1,N+M
          TEMP = (A(2,KA)-A(2,3)*A(3,KA)-A(2,4)*A(4,KA)) * A(2,2)
          A(1,KA) =
     &      (A(1,KA)-A(1,2)*TEMP-A(1,3)*A(3,KA)-A(1,4)*A(4,KA)) * A(1,1)
          A(2,KA) = TEMP
        end do
        return
      end if
 2000 write (iunit_16,*)
     &      'SCILIB 010: MIND CALLED WITH PARTIAL DET <= EPS.'
      end subroutine fmnsol
C--sh-000831      SUBROUTINE FMNIND(A,D,NAR,LDA,SCRATCH,DET,EPS,M,MODE)
C--sh+000831>>>>>>>>>>
      subroutine FMNIND(A,D,NAR,LDA,SCRATCH,DET,EPS,M)
C--sh+000831<<<<<<<<<<
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C  THIS ROUTINE FIND INVERSE AND SOLVE THE EQUATIONS TOGETHER
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C--sh-000829      INTEGER NAR,LDA,M,MODE,SCRATCH(1)
C--sh-000829      REAL A(LDA,1),D(1),DET,EPS,SWAP,TEMP,TEMP1,TEMP2
C--sh+000829>>>>>>>>>>
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
!RG      integer LDA,NAR,SCRATCH(*),M
      integer LDA,NAR,M
      real SCRATCH(*)
      real A(LDA,*),D(*),DET,EPS
C
C.. Local Scalars ..
      integer I,INDEX,J,L,NAC
      real SWAP,TEMP,TEMP1,TEMP2,TMP12
C
C.. Local Arrays ..
      real TMP(4,4)
C
C ... Executable Statements ...
C
      do j=1,4
         do i=1,4
            TMP(i,j) = 0.0
	 end do
      end do

      NAC = NAR + M
C--sh-000824      DET = 1.0E0
C--sh+000824>>>>>>>>>>
C--shc test if DET ist used at all...
      DET = 0.0e0
C--sh+000824<<<<<<<<<<
      do L = 1,NAR-3,4
C--sh-000718         INDEX = ISAMAX(NAR-L+1,A(L,L),1)+L-1
C***********************************************************************
        INDEX = L
C***********************************************************************
        SCRATCH(L) = INDEX
C--sh-000824         DET = DET*A(INDEX,L)
C--sh+000714>>>>>>>>>>
C--shc    check    * 250 Floating-point data overflow PROG=fmnind ELN=3491(860a6d04)
C--      write(*,*) '#3491',
C--     +           ' L=', L,
C--     +           ' INDEX=',INDEX,
C--     +           ' DET=', DET ,
C--     +           ' A(INDEX,L)=',A(INDEX,L)
C--sh+000714<<<<<<<<<<
        D(L) = A(INDEX,L)
CEPS         IF (ABS(DET) .LE. EPS) GOTO 4000
        TMP(1,1) = 1.0e0 / A(INDEX,L)
        A(INDEX,L) = 0.0
        if (INDEX .eq. L) then
*VDIR NODEP                                                             <OK
          do I = 1,NAC
            A(L,I) = A(L,I) * TMP(1,1)
          end do
        else
C--sh-000824         DET = -DET
          D(L) = -D(L)
*VDIR NODEP                                                             <OK
          do I = 1,NAC
            SWAP = A(L,I)
            A(L,I) = A(INDEX,I) * TMP(1,1)
            A(INDEX,I) = SWAP
          end do
        end if
        TEMP = A(L,L+1)
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C  UPDATE SECOND COLUMN
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
*VDIR NODEP                                                             <OK
        do I = 1,NAR
          A(I,L+1) = A(I,L+1) - A(L,L+1)*A(I,L)
        end do
C--sh-000718         INDEX = ISAMAX(NAR-L,A(L+1,L+1),1)+L
C********************************************************************
        INDEX = L + 1
C********************************************************************
        SCRATCH(L+1) = INDEX
C--sh-000824         DET = DET*A(INDEX,L+1)
        D(L+1) = A(INDEX,L+1)
CEPS         IF (ABS(DET) .LE. EPS) GOTO 4000
        TMP(2,2) = 1.0e0 / A(INDEX,L+1)
        TMP(2,1) = A(INDEX,L)
        TMP(1,2) = A(L,L+1)
        A(INDEX,L+1) = 0.0
        if (INDEX .eq. L+1) then
*VDIR NODEP                                                             <OK
          do I = 1,NAC
            A(L+1,I) = (A(L+1,I)-A(L,I)*TMP(2,1)) * TMP(2,2)
          end do
        else
C--sh-000824         DET = -DET
          D(L+1) = -D(L+1)
*VDIR NODEP                                                             <OK
          do I = 1,NAC
            SWAP = A(L+1,I)
            A(L+1,I) = (A(INDEX,I)-A(L,I)*TMP(2,1)) * TMP(2,2)
            A(INDEX,I) = SWAP
          end do
        end if
        A(L+1,L) = 0.0
        A(L,L+1) = 0.0
        A(L+1,L+1) = 0.0
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C  UPDATE THIRD COLUMN
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
*VDIR NODEP                                                             <OK
        do I = 1,NAR
          A(I,L+2) = A(I,L+2) - A(I,L)*A(L,L+2) - A(I,L+1)*A(L+1,L+2)
        end do
C--sh-000718         INDEX = ISAMAX(NAR-L-1,A(L+2,L+2),1)+L+1
C*****************************************************************
        INDEX = L + 2
C*****************************************************************
        SCRATCH(L+2) = INDEX
C--sh-000824         DET = DET*A(INDEX,L+2)
        D(L+2) = A(INDEX,L+2)
CEPS         IF (ABS(DET) .LE. EPS) GOTO 4000
        TMP(3,3) = 1.0e0 / A(INDEX,L+2)
        TMP(3,1) = A(INDEX,L)
        TMP(3,2) = A(INDEX,L+1)
        A(INDEX,L+2) = 0.0
        if (INDEX .eq. L+2) then
*VDIR NODEP                                                             <OK
          do I = 1,NAC
            A(L+2,I) =
     &        (A(L+2,I)-A(L,I)*TMP(3,1)-A(L+1,I)*TMP(3,2)) * TMP(3,3)
          end do
        else
C--sh-000824           DET = -DET
          D(L+2) = -D(L+2)
*VDIR NODEP                                                             <OK
          do I = 1,NAC
            SWAP = A(L+2,I)
            A(L+2,I) =
     &        (A(INDEX,I)-A(L,I)*TMP(3,1)-A(L+1,I)*TMP(3,2)) * TMP(3,3)
            A(INDEX,I) = SWAP
          end do
        end if
        TMP(1,3) = A(L,L+2)
        TMP(2,3) = A(L+1,L+2)
        A(L,L+2) = 0.0
        A(L+1,L+2) = 0.0
        A(L+2,L+2) = 0.0
        A(L+2,L) = 0.0
        A(L+2,L+1) = 0.0
C UPDATE THE 4TH COLUMN
*VDIR NODEP                                                             <OK
        do I = 1,NAR
          A(I,L+3) =
     &      A(I,L+3) - A(I,L)*A(L,L+3) - A(I,L+1)*A(L+1,L+3) -
     &      A(I,L+2)*A(L+2,L+3)
        end do
C--sh-000718         INDEX=ISAMAX(NAR-L-2,A(L+3,L+3),1)+L+2
C****************************************************************
        INDEX = L + 3
C****************************************************************
        SCRATCH(L+3) = INDEX
C--sh-000824         DET = DET*A(INDEX,L+3)
        D(L+3) = A(INDEX,L+3)
CEPS         IF (ABS(DET) .LE. EPS) GOTO 4000
        TMP(4,4) = 1.0e0 / A(INDEX,L+3)
        TMP(4,1) = A(INDEX,L)
        TMP(4,2) = A(INDEX,L+1)
        TMP(4,3) = A(INDEX,L+2)
        A(INDEX,L+3) = 0.0
        if (INDEX .eq. L+3) then
*VDIR NODEP                                                             <OK
          do I = 1,NAC
            A(L+3,I) =
     &        (A(L+3,I)-A(L,I)*TMP(4,1)-A(L+1,I)*TMP(4,2)-
     &         A(L+2,I)*TMP(4,3)) * TMP(4,4)
          end do
        else
C--sh-000824           DET = -DET
          D(L+3) = -D(L+3)
*VDIR NODEP                                                             <OK
          do I = 1,NAC
            SWAP = A(L+3,I)
            A(L+3,I) =
     &        (A(INDEX,I)-A(L,I)*TMP(4,1)-A(L+1,I)*TMP(4,2)-
     &         A(L+2,I)*TMP(4,3)) * TMP(4,4)
            A(INDEX,I) = SWAP
          end do
        end if
        TMP(1,4) = A(L,L+3)
        TMP(2,4) = A(L+1,L+3)
        TMP(3,4) = A(L+2,L+3)
        A(L,L+3) = 0.0
        A(L+1,L+3) = 0.0
        A(L+2,L+3) = 0.0
        A(L+3,L+3) = 0.0
        A(L+3,L) = 0.0
        A(L+3,L+1) = 0.0
        A(L+3,L+2) = 0.0
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C  UPDATE ALL OTHER ELEMENTS
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
*VDIR NODEP                                                             <OK
        do I = 1,NAC
*VDIR NODEP                                                             <OK
          do J = 1,NAR
            A(J,I) =
     &        A(J,I) - A(L,I)*A(J,L) - A(L+1,I)*A(J,L+1) -
     &        A(L+2,I)*A(J,L+2) - A(L+3,I)*A(J,L+3)
          end do
*VDIR NODEP                                                             <OK
        end do
CCCCCCCCCCQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQ
C        CALL SGER4M(A(1,L),A,A(L,1),LDA,NAR,NAC)
C  FIX 1ST COLUMN
        TMP(1,3) = TMP(1,3) - TMP(2,3)*TMP(1,2)
        TMP(1,4) = TMP(1,4) - TMP(1,2)*TMP(2,4) - TMP(1,3)*TMP(3,4)
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          A(L,I) =
     &      A(L,I) - TEMP*A(L+1,I) - TMP(1,3)*A(L+2,I) -
     &      TMP(1,4)*A(L+3,I)
        end do
        TEMP2 = -TMP(1,1)
        TMP(2,1) = TMP(2,1) * TEMP2 * TMP(2,2)
        TMP(3,1) = (TMP(3,1)*TEMP2-TMP(2,1)*TMP(3,2)) * TMP(3,3)
        TMP(4,1) =
     &    (TMP(4,1)*TEMP2-TMP(2,1)*TMP(4,2)-TMP(3,1)*TMP(4,3)) *
     &    TMP(4,4)
*VDIR NODEP                                                             <OK
        do I = 1,NAR
          A(I,L) =
     &      A(I,L)*TEMP2 - TMP(2,1)*A(I,L+1) - TMP(3,1)*A(I,L+2) -
     &      TMP(4,1)*A(I,L+3)
        end do
        A(L,L) =
     &    TMP(1,1) - TMP(2,1)*TMP(1,2) - TMP(3,1)*TMP(1,3) -
     &    TMP(4,1)*TMP(1,4)
        TMP(2,4) = TMP(2,4) - TMP(3,4)*TMP(2,3)
C  FIX 2ND COLUMN
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          A(L+1,I) = A(L+1,I) - TMP(2,3)*A(L+2,I) - TMP(2,4)*A(L+3,I)
        end do
        TEMP2 = -TMP(2,2)
        TMP12 = TMP(1,2) * TEMP2
        TMP(3,2) = TMP(3,2) * TEMP2 * TMP(3,3)
        TMP(4,2) = (TMP(4,2)*TEMP2-TMP(3,2)*TMP(4,3)) * TMP(4,4)
*VDIR NODEP                                                             <OK
        do I = 1,NAR
          A(I,L+1) =
     &      A(I,L+1)*TEMP2 - TMP(3,2)*A(I,L+2) - TMP(4,2)*A(I,L+3)
        end do
        A(L+1,L+1) = TMP(2,2) - TMP(3,2)*TMP(2,3) - TMP(4,2)*TMP(2,4)
C  FIX 3RD COLUMN
        TEMP = -TMP(3,3)
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          A(L+2,I) = A(L+2,I) - TMP(3,4)*A(L+3,I)
        end do
        TEMP1 = -TMP(4,3)*TMP(3,3)*TMP(4,4)
        A(L+1,L) = TMP(2,1) - TMP(3,1)*TMP(2,3) - TMP(4,1)*TMP(2,4)
*VDIR NODEP                                                             <OK
        do I = 1,NAR
          A(I,L+2) = A(I,L+2)*TEMP - TEMP1*A(I,L+3)
        end do
        A(L+1,L+2) = TMP(2,3)*TEMP - TMP(2,4)*TEMP1
        A(L+1,L+3) = TMP(2,4)
        A(L+3,L+2) = TEMP1
        A(L,L+1) = TMP12 - TMP(3,2)*TMP(1,3) - TMP(4,2)*TMP(1,4)
        A(L,L+2) = TMP(1,3)*TEMP - TEMP1*TMP(1,4)
        A(L+2,L+1) = TMP(3,2) - TMP(4,2)*TMP(3,4)
        A(L+2,L+2) = TMP(3,3) - TMP(3,4)*TEMP1
        A(L,L+3) = TMP(1,4)
        A(L+2,L) = TMP(3,1) - TMP(3,4)*TMP(4,1)
C  FIX 4TH COLUMN
        A(L+2,L+3) = TMP(3,4)
        TEMP = -TMP(4,4)
        do I = 1,NAR
          A(I,L+3) = A(I,L+3) * TEMP
        end do
        A(L+3,L) = TMP(4,1)
        A(L+3,L+1) = TMP(4,2)
        A(L+3,L+3) = TMP(4,4)
      end do
CCCCCCCCCCCCC REMAINDER 3
CCCCCCCCCCCCC REMAINDER 3
      goto (1200,1000,1100) (NAR-L+1)
      do I = NAR,1,-1
        L = SCRATCH(I)
        if (L .ne. I) then
*VDIR NODEP                                                             <OK
          do J = 1,NAR
            SWAP = A(J,I)
            A(J,I) = A(J,L)
            A(J,L) = SWAP
          end do
        end if
      end do
      return
C--sh-000831       INDEX = NAR-1
C--sh-000831       IF (ABS(A(NAR-1,NAR-1)) .LT. ABS(A(NAR,NAR-1))) INDEX=NAR
C******************************************************************
C  FOR REMAINDER 2
 1000 INDEX = NAR - 1
C******************************************************************
      SCRATCH(NAR-1) = INDEX
C--sh-000824       DET = DET*A(INDEX,NAR-1)
      D(NAR-1) = A(INDEX,NAR-1)
CEPS       IF (ABS(DET) .LE. EPS) GOTO 4000
      TMP(1,1) = 1.0e0 / A(INDEX,NAR-1)
      A(INDEX,NAR-1) = 0.0
      if (INDEX .eq. NAR-1) then
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          A(NAR-1,I) = A(NAR-1,I) * TMP(1,1)
        end do
      else
C--sh-000824       DET = -DET
        D(NAR-1) = -D(NAR-1)
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          SWAP = A(NAR-1,I)
          A(NAR-1,I) = A(INDEX,I) * TMP(1,1)
          A(INDEX,I) = SWAP
        end do
      end if
C  UPDATE NEXT COLUMN
*VDIR NODEP                                                             <OK
      do I = 1,NAR
        A(I,NAR) = A(I,NAR) - A(NAR-1,NAR)*A(I,NAR-1)
      end do
      SCRATCH(NAR) = NAR
C--sh-000824       DET = DET*A(NAR,NAR)
      D(NAR) = A(NAR,NAR)
CEPS       IF (ABS(DET) .LE. EPS) GOTO 4000
      TMP(2,2) = 1.0e0 / A(NAR,NAR)
      TMP(2,1) = A(NAR,NAR-1)
      TMP(1,2) = A(NAR-1,NAR)
      A(NAR,NAR) = 0.0
*VDIR NODEP                                                             <OK
      do I = 1,NAC
        A(NAR,I) = (A(NAR,I)-A(NAR-1,I)*TMP(2,1)) * TMP(2,2)
      end do
      A(NAR-1,NAR-1) = 0.0
      A(NAR,NAR-1) = 0.0
      A(NAR-1,NAR) = 0.0
      A(NAR,NAR) = 0.0
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      do J = 1,NAC
        do I = 1,NAR
          A(I,J) = A(I,J) - A(NAR-1,J)*A(I,NAR-1) - A(NAR,J)*A(I,NAR)
        end do
      end do
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C       CALL SG2M(A(1,NAR-1),LDA,A(NAR-1,1),A,NAR,NAC)
C      CALL SGER1M(A(1,NAR-1),A,A(NAR-1,1),LDA,NAR,NAC)
C      CALL SGER1M(A(1,NAR  ),A,A(NAR  ,1),LDA,NAR,NAC)
      TEMP = -TMP(1,1)
      SWAP = TMP(2,1) * TEMP * TMP(2,2)
      TEMP1 = -TMP(2,2)
*VDIR NODEP                                                             <OK
      do I = 1,NAC
        A(NAR-1,I) = A(NAR-1,I) - TMP(1,2)*A(NAR,I)
      end do
      A(NAR-1,NAR-1) = -1.0e0
      A(NAR-1,NAR) = TMP(1,2)
      TMP(1,2) = TMP(1,2) * TEMP1
*VDIR NODEP                                                             <OK
      do I = 1,NAR
        A(I,NAR-1) = TEMP*A(I,NAR-1) - SWAP*A(I,NAR)
      end do
      A(NAR-1,NAR) = TMP(1,2)
*VDIR NODEP                                                             <OK
      do I = 1,NAR
        A(I,NAR) = TEMP1 * A(I,NAR)
      end do
      A(NAR,NAR) = TMP(2,2)
      A(NAR,NAR-1) = SWAP
      A(NAR-1,NAR) = TMP(1,2)
      do I = NAR,1,-1
        L = SCRATCH(I)
        if (L .ne. I) then
*VDIR NODEP                                                             <OK
          do J = 1,NAR
            SWAP = A(J,I)
            A(J,I) = A(J,L)
            A(J,L) = SWAP
          end do
        end if
      end do
      return
C--sh-000831       INDEX = NAR-2
C--sh-000831       TEMP  = ABS(A(NAR-2,NAR-2))
C--sh-000831       TEMP1 = ABS(A(NAR-1,NAR-2))
C--sh-000831       TEMP2 = ABS(A(NAR  ,NAR-2))
C--sh-000831       IF (TEMP .GE. TEMP1) THEN
C--sh-000831         IF (TEMP .GE. TEMP2) GOTO 3335
C--sh-000831         INDEX = NAR
C--sh-000831         GOTO 3335
C--sh-000831       ENDIF
C--sh-000831       IF (TEMP1 .GE. TEMP2) THEN
C--sh-000831         INDEX = NAR-1
C--sh-000831         GOTO 3335
C--sh-000831       ENDIF
C--sh-000831       INDEX = NAR
C--sh-000831 3335  CONTINUE
C**********************************************************
C  FOR REMAINDER 3
 1100 INDEX = NAR - 2
C**********************************************************
      SCRATCH(NAR-2) = INDEX
C--sh-000824       DET = DET*A(INDEX,NAR-2)
      D(NAR-2) = A(INDEX,NAR-2)
CEPS       IF (ABS(DET) .LE. EPS) GOTO 4000
      TMP(1,1) = 1.0e0 / A(INDEX,NAR-2)
      A(INDEX,NAR-2) = 0.0
      if (INDEX .eq. NAR-2) then
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          A(NAR-2,I) = A(NAR-2,I) * TMP(1,1)
        end do
      else
C--sh-000824       DET = -DET
        D(NAR-2) = -D(NAR-2)
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          SWAP = A(NAR-2,I)
          A(NAR-2,I) = A(INDEX,I) * TMP(1,1)
          A(INDEX,I) = SWAP
        end do
      end if
C  UPDATE NEXT COLUMN
*VDIR NODEP                                                             <OK
      do I = 1,NAR
        A(I,NAR-1) = A(I,NAR-1) - A(NAR-2,NAR-1)*A(I,NAR-2)
      end do
C--sh-000831       INDEX = NAR-1
C--sh-000831       IF (ABS(A(NAR-1,NAR-1)) .LT. ABS(A(NAR,NAR-1))) INDEX = NAR
C****************************************************************
      INDEX = NAR - 1
C****************************************************************
      SCRATCH(NAR-1) = INDEX
C--sh-000824       DET = DET*A(INDEX,NAR-1)
      D(NAR-1) = A(INDEX,NAR-1)
CEPS       IF (ABS(DET) .LE. EPS) GOTO 4000
      TMP(2,2) = 1.0e0 / A(INDEX,NAR-1)
      TMP(2,1) = A(INDEX,NAR-2)
      TMP(1,2) = A(NAR-2,NAR-1)
      A(INDEX,NAR-1) = 0.0
      if (INDEX .eq. NAR-1) then
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          A(NAR-1,I) = (A(NAR-1,I)-A(NAR-2,I)*TMP(2,1)) * TMP(2,2)
        end do
      else
C--sh-000824         DET = -DET
        D(NAR-1) = -D(NAR-1)
*VDIR NODEP                                                             <OK
        do I = 1,NAC
          SWAP = A(NAR-1,I)
          A(NAR-1,I) = (A(NAR,I)-A(NAR-2,I)*TMP(2,1)) * TMP(2,2)
          A(NAR,I) = SWAP
        end do
      end if
      A(NAR-1,NAR-1) = 0.0
      A(NAR-2,NAR-1) = 0.0
      A(NAR-1,NAR-2) = 0.0
      A(NAR-2,NAR-2) = 0.0
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      do J = 1,NAC
        do I = 1,NAR
          A(I,J) =
     &      A(I,J) - A(NAR-2,J)*A(I,NAR-2) - A(NAR-1,J)*A(I,NAR-1)
        end do
      end do
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C       CALL SG2M(A(1,NAR-2),LDA,A(NAR-2,1),A,NAR,NAC)
C     CALL SGER1M(A(1,NAR-2),A,A(NAR-2,1),LDA,NAR,NAC)
C     CALL SGER1M(A(1,NAR-1),A,A(NAR-1,1),LDA,NAR,NAC)
      TEMP = -TMP(1,1)
      SWAP = TMP(2,1) * TEMP * TMP(2,2)
      TEMP1 = -TMP(2,2)
*VDIR NODEP                                                             <OK
      do I = 1,NAC
        A(NAR-2,I) = A(NAR-2,I) - TMP(1,2)*A(NAR-1,I)
      end do
      A(NAR-2,NAR-2) = -1.0e0
      A(NAR-2,NAR-1) = TMP(1,2)
      TMP(1,2) = TMP(1,2) * TEMP1
*VDIR NODEP                                                             <OK
      do I = 1,NAR
        A(I,NAR-2) = TEMP*A(I,NAR-2) - SWAP*A(I,NAR-1)
      end do
      A(NAR-2,NAR-1) = TMP(1,2)
*VDIR NODEP                                                             <OK
      do I = 1,NAR
        A(I,NAR-1) = TEMP1 * A(I,NAR-1)
      end do
      A(NAR-1,NAR-1) = TMP(2,2)
      A(NAR-1,NAR-2) = SWAP
C  DO THE REMAINDER 1 OF 3
      A(NAR-2,NAR-1) = TMP(1,2)
      goto 1200
C  REMAINDER 1
 1200 SCRATCH(NAR) = NAR
C--sh-000824       DET = DET*A(NAR,NAR)
      D(NAR) = A(NAR,NAR)
CEPS       IF (ABS(DET) .LE. EPS) GOTO 4000
      TMP(1,1) = 1.0e0 / A(NAR,NAR)
      A(NAR,NAR) = 0.0
*VDIR NODEP                                                             <OK
      do I = 1,NAC
        A(NAR,I) = A(NAR,I) * TMP(1,1)
      end do
      do I = 1,NAC
        do J = 1,NAR
          A(J,I) = A(J,I) - A(J,NAC)*A(NAR,I)
        end do
      end do
C       CALL SG1M(A(1,NAR),LDA,A(NAR,1),A,NAR,NAC)
C      CALL SGER1M(A(1,NAR),A,A(NAR,1),LDA,NAR,NAC)
      TEMP = -TMP(1,1)
      do I = 1,NAR
        A(I,NAR) = A(I,NAR) * TEMP
      end do
      A(NAR,NAR) = TMP(1,1)
C  DO COLUMN EXCHANGE TO GET INVERSE
      do I = NAR,1,-1
        L = SCRATCH(I)
        if (L .ne. I) then
*VDIR NODEP                                                             <OK
          do J = 1,NAR
            SWAP = A(J,L)
            A(J,L) = A(J,I)
            A(J,I) = SWAP
          end do
        end if
      end do
C--sh-000831 4000 CONTINUE
C--sh-000831      WRITE(16,*)'SCILIB 010: MIND CALLED WITH PARTIAL DET <= EPS.'
C--sh-000831      CALL exit
C--sh-000831      RETURN
      end subroutine fmnind
C-----------------------------------------------------------------------
C  29.12.88        LAST MODIFICATION 29.12.88     UHS: MATPRI DATA   D
C-----------------------------------------------------------------------
C
C     PRINT PARTS OF MATRICES FOR CHECK OF CORRECT PASS
C
      subroutine MATPRI(SRNAMEMA,A,M,N)
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
C.. In/Out Status: Read, Not Written ..
      integer N
C.. In/Out Status: Read, Not Written ..
      integer M
C.. In/Out Status: Read, Not Written ..
      character*8 SRNAMEMA
C.. In/Out Status: Maybe Read, Not Written ..
      real A(M,M,N)
C
C.. Local Scalars ..
      integer I,M1,M2
C
C ... Executable Statements ...
C
 1000 format (/1x,a8,2x,'M =',i4,'N =',i4,/)
C
      write (6,1000) SRNAMEMA, M, N
      do I = 1,N
 1001   format (1x,1p4e16.6)
        write (6,1001) ((A(M1,M2,N), M1 = 1,M), M2 = 1,M)
      end do
      end subroutine matpri
!
!      END BLOCK PAMERA90
