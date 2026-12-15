! Copyright 2025 SPC-EPFL
! Modified 2026 in terpsichore-patch; changes listed in README_tags.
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
      subroutine PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI,
     &                  IPIV_D,IPIV_B,DX,DY,DIX,DIY,R,RY,ALAM,ALNORM,
     &                  RNORM,XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY,NI_RHS,
     &                  NCASE)
C
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lrun_error, lscreen_trp
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY,NI_RHS,NCASE
      integer IPIV_D(MDY,ND),IPIV_B(MD,ND1)
      real B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),G(MDY,MD,ND),
     &     BB(MD,MD,NI_RHS+1),BC(MD,MD,NI_RHS),BD(MDY,MDY,NI_RHS),
     &     BE(MD,MDY,NI_RHS),BG(MDY,MD,NI_RHS),
     &     BI(MD,MD,ND1),CI(MD,MD,ND),DI(MDY,MDY,ND),
     &     EI(MD,MDY,ND),GI(MDY,MD,ND),
     &     DX(MD,ND1),DY(MDY,ND),DIX(MD,ND1),DIY(MDY,ND),
     &     R(MD,ND1),RY(MDY,ND),
     &     ALAM,ALNORM,RNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND)
C
C.. Local Scalars ..
      integer IK,SOLVER_MODE,ENUM_MAX_ROOTS
      logical ITER_CONVERGED,RESIDUAL_OK
      real RELGATE,RELRESID,SIGMA_CEIL,CEIL_GROWTH
      character(len=2048) ENUM_JSON_PATH
C
C.. External Calls ..
      external CONTROL, EIGEN, EIGRESID_SYM, INITX0, OUTINERTIA,
     &         OUTPUT, OUTRESIDUAL, PAMERA_CERTIFIED,
     &         PAMERA_PARSE_ENV, REDUCTX,
     &         REDUCTY, REDX, REDY, SHIFT, SOLVEX, SOLVEY, STPFWD,
     &         UBXRHS
C
C ... Executable Statements ...
C
C     SET DIMENSIONS OF MATRICES
C
      NCASE = 0
      M = MD
      N = ND
      MY = MDY
      NS2 = (N+1) / 2
C
      NXPNEG = 0
      NYPNEG = 0
      NEGEIG = 0
      RELRESID = 0.0
      RELGATE = 0.0
C
      call PAMERA_PARSE_ENV(SOLVER_MODE,SIGMA_CEIL,CEIL_GROWTH,
     &                      ENUM_MAX_ROOTS,ENUM_JSON_PATH)
      if (lrun_error) return
C
      if (lscreen_trp) write (6,*) M, N, MY
C
      if (SOLVER_MODE .gt. 0) then
        call PAMERA_CERTIFIED(SOLVER_MODE,SIGMA_CEIL,CEIL_GROWTH,
     &                        ENUM_MAX_ROOTS,ENUM_JSON_PATH,
     &                        B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI,
     &                        IPIV_D,IPIV_B,DX,DY,R,RY,ALAM,ALNORM,
     &                        RNORM,XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY,
     &                        NI_RHS)
        return
      end if
C
C     1. EIGENVALUE SHIFT
C
      ITER_CONVERGED = .false.
C
      if (NITMAX .gt. 1) then
        call SHIFT(B,C,D,E,G,BB,BC,BD,BE,BG,MD,ND,ND1,MDY,NI_RHS)
      end if
C
C     2. INITIAL GUESS
C
      if (NITMAX .gt. 1) then
        call INITX0(X,Y,XOLD,YOLD,MD,ND,ND1,MDY)
      end if
C
C     3. REDUCTION FOR Y
C
      call REDUCTY(B,C,D,E,G,IPIV_D,MD,ND,ND1,MDY)
      if (lrun_error) return
C
C     4. REDUCTION FOR X
C
      call REDUCTX(B,C,IPIV_B,MD,ND,ND1)
      if (lrun_error) return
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
          call UBXRHS(BB,BC,BD,BE,BG,DX,DY,X,Y,MD,ND,ND1,MDY,NI_RHS)
        end if
C
C     8. Y-REDUCTION OF RHS
C
        call REDY(D,E,G,IPIV_D,DX,DY,MD,ND,ND1,MDY)
C
C     9. X-REDUCTION OF RHS
C
        call REDX(B,C,IPIV_B,DX,MD,ND,ND1)
C
C    10. BACKSOLVE FOR X
C
        call SOLVEX(B,C,IPIV_B,DX,X,MD,ND,ND1)
C
C    11. BACKSOLVE FOR Y
C
        call SOLVEY(D,E,G,IPIV_D,DY,X,Y,MD,ND,ND1,MDY)
C
        if (NITMAX .le. 1) goto 1100
C
C    12. NORMALIZATION
C
        call STPFWD(XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY)
        if (lrun_error) return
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
        call OUTINERTIA
        if (lscreen_trp) then
          write (6,*) ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
          write (6,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',NIT,
     &                NXCOMP+NYCOMP
        end if
        write (iunit_16,*) ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
        write (iunit_16,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',NIT,
     &                    NXCOMP+NYCOMP
        lrun_error = .true.
        return
      end if
C
C    14. RAYLEIGH QUOTIENT
C
 1000 call EIGEN(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,R,RY,ALAM,ALNORM,XNORM,
     &           X,Y,MD,ND,ND1,MDY,NI_RHS)
C
C     EIGRESID_SYM uses FILTER's unshifted BI..GI copies and compressed
C     generalized-B blocks BB..BG; reduced A/B work arrays are not used.
      call EIGRESID_SYM(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,ALAM,X,Y,R,RY,
     &                  RNORM,RELRESID,RELGATE,RESIDUAL_OK,MD,ND,ND1,
     &                  MDY,NI_RHS)
      if (.not. RESIDUAL_OK) then
        call OUTINERTIA
        call OUTRESIDUAL(RNORM,RELRESID,RELGATE,.false.)
        lrun_error = .true.
        return
      end if
C
C    15. CONTROL RESULT
C
 1100 if (NITMAX .eq. 1) then
        call CONTROL(BI,CI,DI,EI,GI,DIX,DIY,R,RY,RNORM,XNORM,X,Y,
     &               MD,ND,ND1,MDY)
      end if
C
C    16. PRINT RESULT
C
      call OUTPUT(ALAM,ALNORM,RNORM,XNORM,RELRESID,RELGATE)
      end subroutine pamera
CUHS DECK SHIFT
      subroutine SHIFT(B,C,D,E,G,BB,BC,BD,BE,BG,MD,ND,ND1,MDY,NI_RHS)
      use COMPAM
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY,NI_RHS
      real B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),G(MDY,MD,ND),
     &     BB(MD,MD,NI_RHS+1),BC(MD,MD,NI_RHS),BD(MDY,MDY,NI_RHS),
     &     BE(MD,MDY,NI_RHS),BG(MDY,MD,NI_RHS)
C
C.. Local Scalars ..
      integer I,J,K,NB_RHS
      intrinsic MIN, ABS, HUGE, TINY
C
C ... Executable Statements ...
C     RHS blocks are identically zero in vacuum (I > NI_RHS).
      NB_RHS = min(NI_RHS, N)
C
!$omp parallel do default(none) shared(NB_RHS,M,AL0,B,BB)
!$omp& private(I,J,K) schedule(static)
      do K = 1,NB_RHS+1
        do J = 1,M
          do I = 1,M
            B(I,J,K) = B(I,J,K) - AL0*BB(I,J,K)
          end do
        end do
      end do
!$omp end parallel do
C
!$omp parallel do default(none)
!$omp& shared(NB_RHS,M,MY,AL0,C,D,E,G,BC,BD,BE,BG)
!$omp& private(I,J,K) schedule(static)
      do K = 1,NB_RHS
        do J = 1,MY
          do I = 1,MY
            D(I,J,K) = D(I,J,K) - AL0*BD(I,J,K)
          end do
        end do
        do J = 1,M
          do I = 1,M
            C(I,J,K) = C(I,J,K) - AL0*BC(I,J,K)
          end do
        end do
        do J = 1,MY
          do I = 1,M
            E(I,J,K) = E(I,J,K) - AL0*BE(I,J,K)
          end do
        end do
        do J = 1,M
          do I = 1,MY
            G(I,J,K) = G(I,J,K) - AL0*BG(I,J,K)
          end do
        end do
      end do
!$omp end parallel do
      end subroutine shift
CUHS DECK INITX0
      subroutine INITX0(X,Y,XOLD,YOLD,MD,ND,ND1,MDY)
      implicit none
      integer MD,ND,ND1,MDY
      real X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND)
      external INITX0_CORE
      call INITX0_CORE(X,Y,XOLD,YOLD,MD,ND,ND1,MDY,.true.)
      end subroutine initx0
C
      subroutine INITX0_CORE(X,Y,XOLD,YOLD,MD,ND,ND1,MDY,EMIT_RECEIPT)
      use COMPAM
      use tpr_param, only: tpr_allocation_failure, iunit_16, lscreen_trp
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
      logical EMIT_RECEIPT
      real X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND)
C
C.. Local Scalars ..
      integer J,K
      integer, parameter :: INIT_SEED = 104729
      integer SEED_SIZE
      integer SEED_STATUS
      integer, allocatable :: SEED(:)
C
C ... Executable Statements ...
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
C
 1000 format (' PAMERA INITIAL RANDOM SEED =',i10,
     &        ' RANDOM_SEED VECTOR SIZE =',i5,' POLICY = FIXED')
      if (EMIT_RECEIPT) then
        if (lscreen_trp) write (6,1000) INIT_SEED,SEED_SIZE
        write (iunit_16,1000) INIT_SEED,SEED_SIZE
      end if
C
      do K = 1,N+1
        do J = 1,M
          call random_number(X(J,K))
          XOLD(J,K) = X(J,K)
        end do
      end do
C
      do K = 1,N
        do J = 1,MY
          call random_number(Y(J,K))
          YOLD(J,K) = Y(J,K)
        end do
      end do
      end subroutine initx0_core
CUHS DECK REDUCTY
      subroutine REDUCTY(B,C,D,E,G,IPIV_D,MD,ND,ND1,MDY)
      implicit none
      integer MD,ND,ND1,MDY
      integer IPIV_D(MDY,ND)
      real B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),G(MDY,MD,ND)
      external REDUCTY_CORE
      call REDUCTY_CORE(B,C,D,E,G,IPIV_D,MD,ND,ND1,MDY,.false.)
      end subroutine reducty
C
      subroutine REDUCTY_CORE(B,C,D,E,G,IPIV_D,MD,ND,ND1,MDY,
     &                        QUIET_SINGULAR)
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lrun_error, lscreen_trp,
     &                     tpr_allocation_failure
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
      logical QUIET_SINGULAR
      integer IPIV_D(MDY,ND)
      real B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),G(MDY,MD,ND)
C
C.. Local Scalars ..
      integer I,J,K,LWORK,NNEG_I,NZERO_I,INFO_I,INFO_S,ISTAT,
     &        NNEG_Q,NZERO_Q,INFO_Q
      real WQUERY(1)
C
C.. Local Arrays ..
      integer, allocatable :: NNEG_ARR(:),NZERO_ARR(:),INFO_ARR(:)
      real, allocatable :: WORK(:),W_EG(:,:)
C
C.. External Calls ..
      external tpr_dgemm, tpr_dsytrf_inertia, tpr_dsytrs
      intrinsic int, max
C
C ... Executable Statements ...
C     Two-phase red-black OpenMP symmetric Y-elimination:
C       Phase 1 (odd I):  updates disjoint (B(:,:,I), B(:,:,I+1), C(:,:,I))
C       Phase 2 (even I): updates disjoint (B(:,:,I), B(:,:,I+1), C(:,:,I))
C     Deterministic across all thread counts.
C
      WQUERY(1) = 0.0
      call tpr_dsytrf_inertia('U',MY,D(1,1,1),MDY,IPIV_D(1,1),
     &                        WQUERY,-1,NNEG_Q,NZERO_Q,INFO_Q)
      LWORK = max(1, MY*64)
      if (INFO_Q .eq. 0 .and. WQUERY(1) .gt. 0.0 .and.
     &    WQUERY(1) .lt. 1.0e8) then
        LWORK = max(LWORK, int(WQUERY(1)))
      end if
C
      allocate (NNEG_ARR(N),NZERO_ARR(N),INFO_ARR(N),stat=ISTAT)
      if (ISTAT .ne. 0) call tpr_allocation_failure(
     &     'REDUCTY STATUS ARRAYS',ISTAT)
      NNEG_ARR = 0
      NZERO_ARR = 0
      INFO_ARR = 0
C
!$omp parallel default(none)
!$omp& shared(N,M,MY,MD,MDY,LWORK,B,C,D,E,G,IPIV_D,
!$omp&        NNEG_ARR,NZERO_ARR,INFO_ARR)
!$omp& private(I,J,K,NNEG_I,NZERO_I,INFO_I,INFO_S,ISTAT,WORK,W_EG)
      allocate (WORK(LWORK),W_EG(MY,2*M),stat=ISTAT)
      if (ISTAT .ne. 0) call tpr_allocation_failure(
     &     'REDUCTY THREAD WORK',ISTAT)
C
!$omp do schedule(static)
      do I = 1,N,2
        call tpr_dsytrf_inertia('U',MY,D(1,1,I),MDY,IPIV_D(1,I),
     &                          WORK,LWORK,NNEG_I,NZERO_I,INFO_I)
        NNEG_ARR(I) = NNEG_I
        NZERO_ARR(I) = NZERO_I
        INFO_ARR(I) = INFO_I
        if (INFO_I .eq. 0 .and. NZERO_I .eq. 0) then
          do K = 1,M
            do J = 1,MY
              W_EG(J,K) = E(K,J,I)
              W_EG(J,M+K) = G(J,K,I)
            end do
          end do
          call tpr_dsytrs('U',MY,2*M,D(1,1,I),MDY,IPIV_D(1,I),
     &                    W_EG,MY,INFO_S)
          if (INFO_S .ne. 0) then
            INFO_ARR(I) = INFO_S
          else
            call tpr_dgemm('N','N',M,M,MY,-1.0,E(1,1,I),MD,
     &                     W_EG(1,1),MY,1.0,B(1,1,I),MD)
            call tpr_dgemm('N','N',M,M,MY,-1.0,E(1,1,I),MD,
     &                     W_EG(1,M+1),MY,1.0,C(1,1,I),MD)
            call tpr_dgemm('T','N',M,M,MY,-1.0,G(1,1,I),MDY,
     &                     W_EG(1,M+1),MY,1.0,B(1,1,I+1),MD)
          end if
        end if
      end do
!$omp end do
C
!$omp do schedule(static)
      do I = 2,N,2
        call tpr_dsytrf_inertia('U',MY,D(1,1,I),MDY,IPIV_D(1,I),
     &                          WORK,LWORK,NNEG_I,NZERO_I,INFO_I)
        NNEG_ARR(I) = NNEG_I
        NZERO_ARR(I) = NZERO_I
        INFO_ARR(I) = INFO_I
        if (INFO_I .eq. 0 .and. NZERO_I .eq. 0) then
          do K = 1,M
            do J = 1,MY
              W_EG(J,K) = E(K,J,I)
              W_EG(J,M+K) = G(J,K,I)
            end do
          end do
          call tpr_dsytrs('U',MY,2*M,D(1,1,I),MDY,IPIV_D(1,I),
     &                    W_EG,MY,INFO_S)
          if (INFO_S .ne. 0) then
            INFO_ARR(I) = INFO_S
          else
            call tpr_dgemm('N','N',M,M,MY,-1.0,E(1,1,I),MD,
     &                     W_EG(1,1),MY,1.0,B(1,1,I),MD)
            call tpr_dgemm('N','N',M,M,MY,-1.0,E(1,1,I),MD,
     &                     W_EG(1,M+1),MY,1.0,C(1,1,I),MD)
            call tpr_dgemm('T','N',M,M,MY,-1.0,G(1,1,I),MDY,
     &                     W_EG(1,M+1),MY,1.0,B(1,1,I+1),MD)
          end if
        end if
      end do
!$omp end do
C
      deallocate (WORK,W_EG)
!$omp end parallel
C
      do I = 1,N
        if (INFO_ARR(I) .ne. 0 .or. NZERO_ARR(I) .gt. 0) then
          if (.not. QUIET_SINGULAR) then
            if (lscreen_trp) then
              write (6,*) ' PAMERA REDUCTY: SINGULAR D BLOCK AT',
     &                    ' SURFACE',I,' INFO,NZERO =',INFO_ARR(I),
     &                    NZERO_ARR(I)
            end if
            write (iunit_16,*) ' PAMERA REDUCTY: SINGULAR D BLOCK AT',
     &                         ' SURFACE',I,' INFO,NZERO =',INFO_ARR(I),
     &                         NZERO_ARR(I)
          end if
          lrun_error = .true.
          deallocate (NNEG_ARR,NZERO_ARR,INFO_ARR)
          return
        end if
        NYPNEG = NYPNEG + NNEG_ARR(I)
      end do
      deallocate (NNEG_ARR,NZERO_ARR,INFO_ARR)
      end subroutine reducty_core
CUHS DECK REDUCTX
      subroutine REDUCTX(B,C,IPIV_B,MD,ND,ND1)
      implicit none
      integer MD,ND,ND1
      integer IPIV_B(MD,ND1)
      real B(MD,MD,ND1),C(MD,MD,ND)
      external REDUCTX_CORE
      call REDUCTX_CORE(B,C,IPIV_B,MD,ND,ND1,.false.)
      end subroutine reductx
C
      subroutine REDUCTX_CORE(B,C,IPIV_B,MD,ND,ND1,QUIET_SINGULAR)
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lrun_error, lscreen_trp,
     &                     tpr_allocation_failure
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1
      logical QUIET_SINGULAR
      integer IPIV_B(MD,ND1)
      real B(MD,MD,ND1),C(MD,MD,ND)
C
C.. Local Scalars ..
      integer I,J,K,LWORK,NNEG_I,NZERO_I,INFO_I,INFO_S,ISTAT,
     &        NNEG_Q,NZERO_Q,INFO_Q,NXP_TOP,NXP_BOT,ERR_TOP,ERR_BOT,
     &        ERR_BLK_TOP,ERR_BLK_BOT
      real WQUERY(1)
C
C.. Local Arrays ..
      real, allocatable :: WORK1(:),WORK2(:),W1(:,:),W2(:,:)
C
C.. External Calls ..
      external tpr_dgemm, tpr_dsytrf_inertia, tpr_dsytrs
      intrinsic int, max
C
C ... Executable Statements ...
C     Concurrent BABE (Burn-At-Both-Ends) symmetric block-tridiagonal
C     elimination:
C       Section 1 (REDTM): I = 1..NS2-1 touches B(:,:,1..NS2)
C       Section 2 (REDBM): I = N..NS2+1 touches B(:,:,NS2+1..N+1)
C     Disjoint for all N >= 1, followed by meeting 2x2 (NS2, NS2+1).
C
      WQUERY(1) = 0.0
      call tpr_dsytrf_inertia('U',M,B(1,1,1),MD,IPIV_B(1,1),
     &                        WQUERY,-1,NNEG_Q,NZERO_Q,INFO_Q)
      LWORK = max(1, M*64)
      if (INFO_Q .eq. 0 .and. WQUERY(1) .gt. 0.0 .and.
     &    WQUERY(1) .lt. 1.0e8) then
        LWORK = max(LWORK, int(WQUERY(1)))
      end if
C
      allocate (WORK1(LWORK),WORK2(LWORK),W1(M,M),W2(M,M),stat=ISTAT)
      if (ISTAT .ne. 0) call tpr_allocation_failure(
     &     'REDUCTX WORK',ISTAT)
C
      NXP_TOP = 0
      NXP_BOT = 0
      ERR_TOP = 0
      ERR_BOT = 0
      ERR_BLK_TOP = 0
      ERR_BLK_BOT = 0
C
!$omp parallel sections default(none)
!$omp& shared(N,M,MD,NS2,LWORK,B,C,IPIV_B,WORK1,WORK2,W1,W2,
!$omp&        NXP_TOP,NXP_BOT,ERR_TOP,ERR_BOT,ERR_BLK_TOP,ERR_BLK_BOT)
!$omp& private(I,J,K,NNEG_I,NZERO_I,INFO_I,INFO_S)
!$omp section
      do I = 1,NS2-1
        call tpr_dsytrf_inertia('U',M,B(1,1,I),MD,IPIV_B(1,I),
     &                          WORK1,LWORK,NNEG_I,NZERO_I,INFO_I)
        if (INFO_I .ne. 0 .or. NZERO_I .gt. 0) then
          ERR_TOP = 1
          ERR_BLK_TOP = I
          exit
        end if
        NXP_TOP = NXP_TOP + NNEG_I
        do K = 1,M
          do J = 1,M
            W1(J,K) = C(J,K,I)
          end do
        end do
        call tpr_dsytrs('U',M,M,B(1,1,I),MD,IPIV_B(1,I),W1,M,INFO_S)
        if (INFO_S .ne. 0) then
          ERR_TOP = 1
          ERR_BLK_TOP = I
          exit
        end if
        call tpr_dgemm('T','N',M,M,M,-1.0,C(1,1,I),MD,W1,M,
     &                 1.0,B(1,1,I+1),MD)
      end do
!$omp section
      do I = N,NS2+1,-1
        call tpr_dsytrf_inertia('U',M,B(1,1,I+1),MD,IPIV_B(1,I+1),
     &                          WORK2,LWORK,NNEG_I,NZERO_I,INFO_I)
        if (INFO_I .ne. 0 .or. NZERO_I .gt. 0) then
          ERR_BOT = 1
          ERR_BLK_BOT = I+1
          exit
        end if
        NXP_BOT = NXP_BOT + NNEG_I
        do K = 1,M
          do J = 1,M
            W2(J,K) = C(K,J,I)
          end do
        end do
        call tpr_dsytrs('U',M,M,B(1,1,I+1),MD,IPIV_B(1,I+1),
     &                  W2,M,INFO_S)
        if (INFO_S .ne. 0) then
          ERR_BOT = 1
          ERR_BLK_BOT = I+1
          exit
        end if
        call tpr_dgemm('N','N',M,M,M,-1.0,C(1,1,I),MD,W2,M,
     &                 1.0,B(1,1,I),MD)
      end do
!$omp end parallel sections
C
      if (ERR_TOP .ne. 0 .or. ERR_BOT .ne. 0) then
        if (.not. QUIET_SINGULAR) then
          if (lscreen_trp) then
            write (6,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',
     &                  ERR_BLK_TOP,ERR_BLK_BOT
          end if
          write (iunit_16,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',
     &                       ERR_BLK_TOP,ERR_BLK_BOT
        end if
        lrun_error = .true.
        deallocate (WORK1,WORK2,W1,W2)
        return
      end if
C
      NXPNEG = NXPNEG + NXP_TOP + NXP_BOT
C
C     REDUCT MEETING 2x2 SYSTEM (NS2, NS2+1)
C
      call tpr_dsytrf_inertia('U',M,B(1,1,NS2),MD,IPIV_B(1,NS2),
     &                        WORK1,LWORK,NNEG_I,NZERO_I,INFO_I)
      if (INFO_I .ne. 0 .or. NZERO_I .gt. 0) then
        if (.not. QUIET_SINGULAR) then
          if (lscreen_trp) then
            write (6,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',NS2,
     &                  ' INFO,NZERO =',INFO_I,NZERO_I
          end if
          write (iunit_16,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',NS2,
     &                       ' INFO,NZERO =',INFO_I,NZERO_I
        end if
        lrun_error = .true.
        deallocate (WORK1,WORK2,W1,W2)
        return
      end if
      NXPNEG = NXPNEG + NNEG_I
      do K = 1,M
        do J = 1,M
          W1(J,K) = C(J,K,NS2)
        end do
      end do
      call tpr_dsytrs('U',M,M,B(1,1,NS2),MD,IPIV_B(1,NS2),W1,M,INFO_S)
      if (INFO_S .ne. 0) then
        if (.not. QUIET_SINGULAR) then
          if (lscreen_trp) then
            write (6,*) ' PAMERA REDUCTX: SOLVE FAILED AT',NS2,INFO_S
          end if
          write (iunit_16,*) ' PAMERA REDUCTX: SOLVE FAILED AT',NS2,
     &                       INFO_S
        end if
        lrun_error = .true.
        deallocate (WORK1,WORK2,W1,W2)
        return
      end if
      call tpr_dgemm('T','N',M,M,M,-1.0,C(1,1,NS2),MD,W1,M,
     &               1.0,B(1,1,NS2+1),MD)
C
      call tpr_dsytrf_inertia('U',M,B(1,1,NS2+1),MD,IPIV_B(1,NS2+1),
     &                        WORK1,LWORK,NNEG_I,NZERO_I,INFO_I)
      if (INFO_I .ne. 0 .or. NZERO_I .gt. 0) then
        if (.not. QUIET_SINGULAR) then
          if (lscreen_trp) then
            write (6,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',NS2+1,
     &                  ' INFO,NZERO =',INFO_I,NZERO_I
          end if
          write (iunit_16,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',
     &                       NS2+1,' INFO,NZERO =',INFO_I,NZERO_I
        end if
        lrun_error = .true.
        deallocate (WORK1,WORK2,W1,W2)
        return
      end if
      NXPNEG = NXPNEG + NNEG_I
      deallocate (WORK1,WORK2,W1,W2)
      end subroutine reductx_core
CUHS DECK UBXRHSL
      subroutine UBXRHS(BB,BC,BD,BE,BG,DX,DY,X,Y,MD,ND,ND1,MDY,NI_RHS)
      use COMPAM
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY,NI_RHS
      real BB(MD,MD,NI_RHS+1),BC(MD,MD,NI_RHS),BD(MDY,MDY,NI_RHS),
     &     BE(MD,MDY,NI_RHS),BG(MDY,MD,NI_RHS),
     &     DX(MD,ND1),DY(MDY,ND),X(MD,ND1),Y(MDY,ND)
C
C.. Local Scalars ..
      integer I,K,KM,NB_RHS
C
C.. External Calls ..
      external tpr_dgemv
      intrinsic MIN, ABS, HUGE, TINY
C
C ... Executable Statements ...
C     Compute (DX, DY) = B_rhs * (X, Y) on compressed plasma RHS blocks.
      NB_RHS = min(NI_RHS, N)
C
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,NB_RHS,BB,BC,BE,BG,X,Y,DX)
!$omp& private(I,K,KM) schedule(static)
      do K = 1,N+1
        if (K .le. NB_RHS+1) then
          call tpr_dgemv('N',M,M,1.0,BB(1,1,K),MD,X(1,K),1,
     &                   0.0,DX(1,K),1)
          if (K .ge. 2) then
            KM = K - 1
            call tpr_dgemv('T',M,M,1.0,BC(1,1,KM),MD,X(1,KM),1,
     &                     1.0,DX(1,K),1)
            call tpr_dgemv('T',MY,M,1.0,BG(1,1,KM),MDY,Y(1,KM),1,
     &                     1.0,DX(1,K),1)
          end if
          if (K .le. NB_RHS) then
            call tpr_dgemv('N',M,M,1.0,BC(1,1,K),MD,X(1,K+1),1,
     &                     1.0,DX(1,K),1)
            call tpr_dgemv('N',M,MY,1.0,BE(1,1,K),MD,Y(1,K),1,
     &                     1.0,DX(1,K),1)
          end if
        else
          do I = 1,M
            DX(I,K) = 0.0
          end do
        end if
      end do
!$omp end parallel do
C
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,NB_RHS,BD,BE,BG,X,Y,DY)
!$omp& private(I,K) schedule(static)
      do K = 1,N
        if (K .le. NB_RHS) then
          call tpr_dgemv('T',M,MY,1.0,BE(1,1,K),MD,X(1,K),1,
     &                   0.0,DY(1,K),1)
          call tpr_dgemv('N',MY,M,1.0,BG(1,1,K),MDY,X(1,K+1),1,
     &                   1.0,DY(1,K),1)
          call tpr_dgemv('N',MY,MY,1.0,BD(1,1,K),MDY,Y(1,K),1,
     &                   1.0,DY(1,K),1)
        else
          do I = 1,MY
            DY(I,K) = 0.0
          end do
        end if
      end do
!$omp end parallel do
      end subroutine ubxrhs
CUHS DECK REDY
      subroutine REDY(D,E,G,IPIV_D,DX,DY,MD,ND,ND1,MDY)
      use COMPAM
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
      integer IPIV_D(MDY,ND)
      real D(MDY,MDY,ND),E(MD,MDY,ND),G(MDY,MD,ND),
     &     DX(MD,ND1),DY(MDY,ND)
C
C.. Local Scalars ..
      integer I,J,INFO_S
C
C.. Local Arrays ..
      real TMP_Y(MDY)
C
C.. External Calls ..
      external tpr_dgemv, tpr_dsytrs
C
C ... Executable Statements ...
C     Two-phase red-black Y-reduction of RHS (race-free, deterministic).
!$omp parallel default(none)
!$omp& shared(N,M,MY,MD,MDY,D,E,G,IPIV_D,DX,DY)
!$omp& private(I,J,INFO_S,TMP_Y)
C
!$omp do schedule(static)
      do I = 1,N,2
        do J = 1,MY
          TMP_Y(J) = DY(J,I)
        end do
        call tpr_dsytrs('U',MY,1,D(1,1,I),MDY,IPIV_D(1,I),
     &                  TMP_Y,MDY,INFO_S)
        call tpr_dgemv('N',M,MY,-1.0,E(1,1,I),MD,TMP_Y,1,1.0,DX(1,I),1)
        call tpr_dgemv('T',MY,M,-1.0,G(1,1,I),MDY,TMP_Y,1,
     &                 1.0,DX(1,I+1),1)
      end do
!$omp end do
C
!$omp do schedule(static)
      do I = 2,N,2
        do J = 1,MY
          TMP_Y(J) = DY(J,I)
        end do
        call tpr_dsytrs('U',MY,1,D(1,1,I),MDY,IPIV_D(1,I),
     &                  TMP_Y,MDY,INFO_S)
        call tpr_dgemv('N',M,MY,-1.0,E(1,1,I),MD,TMP_Y,1,1.0,DX(1,I),1)
        call tpr_dgemv('T',MY,M,-1.0,G(1,1,I),MDY,TMP_Y,1,
     &                 1.0,DX(1,I+1),1)
      end do
!$omp end do
C
!$omp end parallel
      end subroutine redy
CUHS DECK REDX
      subroutine REDX(B,C,IPIV_B,DX,MD,ND,ND1)
      use COMPAM
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1
      integer IPIV_B(MD,ND1)
      real B(MD,MD,ND1),C(MD,MD,ND),DX(MD,ND1)
C
C.. Local Scalars ..
      integer I,J,INFO_S
C
C.. Local Arrays ..
      real TMP1(MD),TMP2(MD)
C
C.. External Calls ..
      external tpr_dgemv, tpr_dsytrs
C
C ... Executable Statements ...
!$omp parallel sections default(none)
!$omp& shared(N,M,MD,NS2,B,C,IPIV_B,DX,TMP1,TMP2)
!$omp& private(I,J,INFO_S)
!$omp section
      do I = 1,NS2-1
        do J = 1,M
          TMP1(J) = DX(J,I)
        end do
        call tpr_dsytrs('U',M,1,B(1,1,I),MD,IPIV_B(1,I),TMP1,MD,INFO_S)
        call tpr_dgemv('T',M,M,-1.0,C(1,1,I),MD,TMP1,1,1.0,DX(1,I+1),1)
      end do
!$omp section
      do I = N,NS2+1,-1
        do J = 1,M
          TMP2(J) = DX(J,I+1)
        end do
        call tpr_dsytrs('U',M,1,B(1,1,I+1),MD,IPIV_B(1,I+1),
     &                  TMP2,MD,INFO_S)
        call tpr_dgemv('N',M,M,-1.0,C(1,1,I),MD,TMP2,1,1.0,DX(1,I),1)
      end do
!$omp end parallel sections
C
      do J = 1,M
        TMP1(J) = DX(J,NS2)
      end do
      call tpr_dsytrs('U',M,1,B(1,1,NS2),MD,IPIV_B(1,NS2),
     &                TMP1,MD,INFO_S)
      call tpr_dgemv('T',M,M,-1.0,C(1,1,NS2),MD,TMP1,1,
     &               1.0,DX(1,NS2+1),1)
      end subroutine redx
CUHS DECK COUNT
      subroutine COUNT(KPNEG,KP,KDP,KB,PIVOT)
      implicit none
      integer KDP,KPNEG,KP,KB,I
      real PIVOT(KDP)
      do I = 1,KP
        if (PIVOT(I) .lt. 0.) then
          KPNEG = KPNEG + 1
        end if
      end do
      end subroutine count
CUHS DECK SOLVEX
      subroutine SOLVEX(B,C,IPIV_B,DX,X,MD,ND,ND1)
      use COMPAM
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1
      integer IPIV_B(MD,ND1)
      real B(MD,MD,ND1),C(MD,MD,ND),DX(MD,ND1),X(MD,ND1)
C
C.. Local Scalars ..
      integer I,J,INFO_S
C
C.. External Calls ..
      external tpr_dgemv, tpr_dsytrs
C
C ... Executable Statements ...
C     Backsolve meeting 2x2 system (NS2, NS2+1).
      do J = 1,M
        X(J,NS2+1) = DX(J,NS2+1)
      end do
      call tpr_dsytrs('U',M,1,B(1,1,NS2+1),MD,IPIV_B(1,NS2+1),
     &                X(1,NS2+1),MD,INFO_S)
C
      call tpr_dgemv('N',M,M,-1.0,C(1,1,NS2),MD,X(1,NS2+1),1,
     &               1.0,DX(1,NS2),1)
      do J = 1,M
        X(J,NS2) = DX(J,NS2)
      end do
      call tpr_dsytrs('U',M,1,B(1,1,NS2),MD,IPIV_B(1,NS2),
     &                X(1,NS2),MD,INFO_S)
C
!$omp parallel sections default(none)
!$omp& shared(N,M,MD,NS2,B,C,IPIV_B,DX,X)
!$omp& private(I,J,INFO_S)
!$omp section
      do I = NS2-1,1,-1
        call tpr_dgemv('N',M,M,-1.0,C(1,1,I),MD,X(1,I+1),1,
     &                 1.0,DX(1,I),1)
        do J = 1,M
          X(J,I) = DX(J,I)
        end do
        call tpr_dsytrs('U',M,1,B(1,1,I),MD,IPIV_B(1,I),
     &                  X(1,I),MD,INFO_S)
      end do
!$omp section
      do I = NS2+1,N
        call tpr_dgemv('T',M,M,-1.0,C(1,1,I),MD,X(1,I),1,
     &                 1.0,DX(1,I+1),1)
        do J = 1,M
          X(J,I+1) = DX(J,I+1)
        end do
        call tpr_dsytrs('U',M,1,B(1,1,I+1),MD,IPIV_B(1,I+1),
     &                  X(1,I+1),MD,INFO_S)
      end do
!$omp end parallel sections
      end subroutine solvex
CUHS DECK SOLVEY
      subroutine SOLVEY(D,E,G,IPIV_D,DY,X,Y,MD,ND,ND1,MDY)
      use COMPAM
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
      integer IPIV_D(MDY,ND)
      real D(MDY,MDY,ND),E(MD,MDY,ND),G(MDY,MD,ND),
     &     DY(MDY,ND),X(MD,ND1),Y(MDY,ND)
C
C.. Local Scalars ..
      integer I,J,INFO_S
C
C.. External Calls ..
      external tpr_dgemv, tpr_dsytrs
C
C ... Executable Statements ...
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,D,E,G,IPIV_D,DY,X,Y)
!$omp& private(I,J,INFO_S) schedule(static)
      do I = 1,N
        do J = 1,MY
          Y(J,I) = DY(J,I)
        end do
        call tpr_dgemv('T',M,MY,-1.0,E(1,1,I),MD,X(1,I),1,1.0,Y(1,I),1)
        call tpr_dgemv('N',MY,M,-1.0,G(1,1,I),MDY,X(1,I+1),1,
     &                 1.0,Y(1,I),1)
        call tpr_dsytrs('U',MY,1,D(1,1,I),MDY,IPIV_D(1,I),
     &                  Y(1,I),MDY,INFO_S)
      end do
!$omp end parallel do
      end subroutine solvey
CUHS DECK STPFWD
      subroutine STPFWD(XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY)
      use tpr_param, only: iunit_16, lrun_error, lscreen_trp
      implicit none
      integer MD,ND,ND1,MDY
      logical NORM_OK
      real XNORM,X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND)
      external OUTINERTIA, STPFWD_CORE
      call STPFWD_CORE(XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY,NORM_OK)
      if (.not. NORM_OK) then
        call OUTINERTIA
        if (lscreen_trp) then
          write (6,*) ' PAMERA STPFWD: INVALID EIGENVECTOR NORM =',XNORM
        end if
        write (iunit_16,*) ' PAMERA STPFWD: INVALID NORM =',XNORM
        lrun_error = .true.
        return
      end if
      end subroutine stpfwd
C
      subroutine STPFWD_CORE(XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY,NORM_OK)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use AUXINT
      use COMPAM
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
      logical NORM_OK
      real XNORM,X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND)
C
C.. Local Scalars ..
      integer J,K
      real MAX_ABS,VAL_ABS,SSQ,SQRT_SSQ
C
C.. Intrinsic Functions ..
      intrinsic ABS, HUGE, SQRT
C
C ... Executable Statements ...
C     Scan max magnitude first: preserve bit-identical sum(X**2) on
C     normal scales [1e-140, 1e140], and scale outside to prevent
C     overflow/underflow when shifts sit very near poles or extreme AL0.
      NORM_OK = .false.
      XNORM = 0.0
      MAX_ABS = 0.0
      do K = 1,N+1
        do J = 1,M
          if (.not. ieee_is_finite(X(J,K))) then
            XNORM = X(J,K)
            return
          end if
          VAL_ABS = ABS(X(J,K))
          if (VAL_ABS .gt. MAX_ABS) MAX_ABS = VAL_ABS
        end do
      end do
      do K = 1,N
        do J = 1,MY
          if (.not. ieee_is_finite(Y(J,K))) then
            XNORM = Y(J,K)
            return
          end if
          VAL_ABS = ABS(Y(J,K))
          if (VAL_ABS .gt. MAX_ABS) MAX_ABS = VAL_ABS
        end do
      end do
      if (MAX_ABS .le. 0.0) return
C
      if (MAX_ABS .ge. 1.0e-140 .and. MAX_ABS .le. 1.0e140) then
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
        if (.not. ieee_is_finite(XNORM)) return
        if (XNORM .le. 0.0) return
        XNORM = SQRT(XNORM)
        if (.not. ieee_is_finite(XNORM)) return
        if (XNORM .le. 0.0) return
        NORM_OK = .true.
C
        NXCOMP = 0
        NYCOMP = 0
        do K = 1,N+1
          do J = 1,M
            X(J,K) = X(J,K) / XNORM
            if (ABS(ABS(XOLD(J,K))-ABS(X(J,K))) .gt. EPSPAM) then
              NXCOMP = NXCOMP + 1
            end if
            XOLD(J,K) = X(J,K)
          end do
        end do
        do K = 1,N
          do J = 1,MY
            Y(J,K) = Y(J,K) / XNORM
            if (ABS(ABS(YOLD(J,K))-ABS(Y(J,K))) .gt. EPSPAM) then
              NYCOMP = NYCOMP + 1
            end if
            YOLD(J,K) = Y(J,K)
          end do
        end do
      else
        SSQ = 0.0
        do K = 1,N+1
          do J = 1,M
            SSQ = SSQ + (X(J,K) / MAX_ABS)**2
          end do
        end do
        do K = 1,N
          do J = 1,MY
            SSQ = SSQ + (Y(J,K) / MAX_ABS)**2
          end do
        end do
        if (.not. ieee_is_finite(SSQ)) return
        if (SSQ .le. 0.0) return
        SQRT_SSQ = SQRT(SSQ)
        if (MAX_ABS .le. HUGE(1.0) / SQRT_SSQ) then
          XNORM = MAX_ABS * SQRT_SSQ
        else
          XNORM = HUGE(1.0)
        end if
        NORM_OK = .true.
C
        NXCOMP = 0
        NYCOMP = 0
        do K = 1,N+1
          do J = 1,M
            X(J,K) = (X(J,K) / MAX_ABS) / SQRT_SSQ
            if (ABS(ABS(XOLD(J,K))-ABS(X(J,K))) .gt. EPSPAM) then
              NXCOMP = NXCOMP + 1
            end if
            XOLD(J,K) = X(J,K)
          end do
        end do
        do K = 1,N
          do J = 1,MY
            Y(J,K) = (Y(J,K) / MAX_ABS) / SQRT_SSQ
            if (ABS(ABS(YOLD(J,K))-ABS(Y(J,K))) .gt. EPSPAM) then
              NYCOMP = NYCOMP + 1
            end if
            YOLD(J,K) = Y(J,K)
          end do
        end do
      end if
      end subroutine stpfwd_core
CUHS DECK CONTROL
      subroutine CONTROL(BI,CI,DI,EI,GI,DIX,DIY,R,RY,RNORM,XNORM,X,Y,
     &                   MD,ND,ND1,MDY)
      use COMPAM
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
      real BI(MD,MD,ND1),CI(MD,MD,ND),DI(MDY,MDY,ND),
     &     EI(MD,MDY,ND),GI(MDY,MD,ND),
     &     DIX(MD,ND1),DIY(MDY,ND),R(MD,ND1),RY(MDY,ND),
     &     RNORM,XNORM,X(MD,ND1),Y(MDY,ND)
C
C.. Local Scalars ..
      integer I,K,KM
C
C.. External Calls ..
      external tpr_dgemv
C
C.. Intrinsic Functions ..
      intrinsic SQRT
C
C ... Executable Statements ...
C     MULTIPLY R = A * X ON COMPRESSED SYMMETRIC BLOCKS
C
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,BI,CI,EI,GI,X,Y,R)
!$omp& private(K,KM) schedule(static)
      do K = 1,N+1
        call tpr_dgemv('N',M,M,1.0,BI(1,1,K),MD,X(1,K),1,0.0,R(1,K),1)
        if (K .ge. 2) then
          KM = K - 1
          call tpr_dgemv('T',M,M,1.0,CI(1,1,KM),MD,X(1,KM),1,
     &                   1.0,R(1,K),1)
          call tpr_dgemv('T',MY,M,1.0,GI(1,1,KM),MDY,Y(1,KM),1,
     &                   1.0,R(1,K),1)
        end if
        if (K .le. N) then
          call tpr_dgemv('N',M,M,1.0,CI(1,1,K),MD,X(1,K+1),1,
     &                   1.0,R(1,K),1)
          call tpr_dgemv('N',M,MY,1.0,EI(1,1,K),MD,Y(1,K),1,
     &                   1.0,R(1,K),1)
        end if
      end do
!$omp end parallel do
C
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,DI,EI,GI,X,Y,RY)
!$omp& private(K) schedule(static)
      do K = 1,N
        call tpr_dgemv('T',M,MY,1.0,EI(1,1,K),MD,X(1,K),1,
     &                 0.0,RY(1,K),1)
        call tpr_dgemv('N',MY,M,1.0,GI(1,1,K),MDY,X(1,K+1),1,
     &                 1.0,RY(1,K),1)
        call tpr_dgemv('N',MY,MY,1.0,DI(1,1,K),MDY,Y(1,K),1,
     &                 1.0,RY(1,K),1)
      end do
!$omp end parallel do
C
      do K = 1,N+1
        do I = 1,M
          R(I,K) = DIX(I,K) - R(I,K)
        end do
      end do
      do K = 1,N
        do I = 1,MY
          RY(I,K) = DIY(I,K) - RY(I,K)
        end do
      end do
C
      XNORM = 0.0
      RNORM = 0.0
      do K = 1,N+1
        do I = 1,M
          XNORM = XNORM + X(I,K)**2
          RNORM = RNORM + R(I,K)**2
        end do
      end do
      do K = 1,N
        do I = 1,MY
          XNORM = XNORM + Y(I,K)**2
          RNORM = RNORM + RY(I,K)**2
        end do
      end do
      XNORM = SQRT(XNORM)
      RNORM = SQRT(RNORM)
      end subroutine control
CUHS DECK OUTPUT
      subroutine OUTPUT(ALAM,ALNORM,RNORM,XNORM,RELRESID,RELGATE)
      use COMPAM
      implicit none
      real ALAM,ALNORM,RNORM,XNORM,RELRESID,RELGATE
      external OUTEIG, OUTELS
      if (NITMAX .eq. 1) then
        call OUTELS(RNORM,XNORM)
      end if
      if (NITMAX .gt. 1) then
        call OUTEIG(ALAM,ALNORM,RNORM,RELRESID,RELGATE)
      end if
      end subroutine output
CUHS DECK OUTELS
      subroutine OUTELS(RNORM,XNORM)
      use AUXINT
      use tpr_param, only: iunit_16, lscreen_trp
      implicit none
      real RNORM,XNORM
 100  format (1x,'XNORM =',1pe10.5,3x,'RNORM =',f10.5)
      if (lscreen_trp) write (6,FMT = 100) XNORM, RNORM
      write (iunit_16,100) XNORM, RNORM
 120  format (
     &//1x,'NUMBER OF NEGATIVE EIGENVALUES =',i5,//1x,
     &'NUMBER OF NEGATIVE X - PIVOTS  =',i5,//1x,
     &'NUMBER OF NEGATIVE Y - PIVOTS  =',i5)
      if (lscreen_trp) write (6,FMT = 120) NEGEIG, NXPNEG, NYPNEG
      write (iunit_16,120) NEGEIG, NXPNEG, NYPNEG
      end subroutine outels
C     OUTINERTIA emits EIGENVALUE SHIFT and Sylvester pivot counts once
C     on post-factorization failure returns (before the failure string).
      subroutine OUTINERTIA
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lscreen_trp
      implicit none
 100  format (
     &/1x,'EIGENVALUE SHIFT              =',1pe15.5)
 120  format (
     &//1x,'NUMBER OF NEGATIVE EIGENVALUES =',i20,//1x,
     &'NUMBER OF NEGATIVE X - PIVOTS  =',i20,//1x,
     &'NUMBER OF NEGATIVE Y - PIVOTS  =',i20)
      if (lscreen_trp) then
        write (6,FMT = 100) AL0
        write (6,FMT = 120) NEGEIG, NXPNEG, NYPNEG
      end if
      write (iunit_16,100) AL0
      write (iunit_16,120) NEGEIG, NXPNEG, NYPNEG
      end subroutine outinertia
C     Emit the same residual decision on both streams.  Keep the stock
C     receipts intact.  With an override, distinguish the effective
C     publication gate from the nominal gate set by the input deck.
      subroutine OUTRESIDUAL(RNORM,RELRESID,RELGATE,PUBLISHED)
      use COMPAM, only: EPSPAM
      use tpr_param, only: iunit_16, lscreen_trp, relgate_override
      implicit none
      real, intent(in) :: RNORM,RELRESID,RELGATE
      logical, intent(in) :: PUBLISHED
      character(len=128) :: GATE_INFO
C
      if (relgate_override .gt. 0.0) then
        write (GATE_INFO,100) RELGATE,SQRT(EPSPAM)
      end if
 100  format (' PUBLICATION GATE TERPS_RELGATE = ',1pe25.16e3,
     &        ' NOMINAL SQRT(EPSPAM) = ',1pe25.16e3)
      if (lscreen_trp) call WRITE_RECEIPT(6)
      call WRITE_RECEIPT(iunit_16)
      contains
      subroutine WRITE_RECEIPT(LUN)
      integer, intent(in) :: LUN
      if (PUBLISHED) then
        write (LUN,140) EPSPAM,RNORM
        if (relgate_override .gt. 0.0) then
          write (LUN,146) RELRESID,trim(GATE_INFO)
        else
          write (LUN,145) RELRESID,
     &                     ' PUBLICATION GATE SQRT(EPSPAM) = ',RELGATE
        end if
      else
        write (LUN,*) ' PAMERA: RELATIVE EIGEN-RESIDUAL FAILED'
        if (relgate_override .gt. 0.0) then
          write (LUN,150) RELRESID,trim(GATE_INFO)
        else
          write (LUN,*) ' RELATIVE RESIDUAL, GATE SQRT(EPSPAM) =',
     &                  RELRESID,RELGATE
        end if
        write (LUN,*) ' EPSPAM, BACKWARD ERROR RECEIPT =',EPSPAM,RNORM
      end if
 140  format (
     &//1x,'CONVERGED IF ERROR SMALLER THEN ',1pe13.5,
     &' NORMALIZED GENERALIZED EIGEN-RESIDUAL = ',1pe13.5)
 145  format (
     &/1x,'RELATIVE EIGEN-RESIDUAL |AX-LBX|/(|L||BX|) = ',1pe13.5,
     &a,1pe13.5)
 146  format (
     &/1x,'RELATIVE EIGEN-RESIDUAL |AX-LBX|/(|L||BX|) = ',1pe25.16e3,
     &a)
 150  format (1x,'RELATIVE RESIDUAL = ',1pe25.16e3,a)
      end subroutine write_receipt
      end subroutine outresidual
CUHS DECK OUTEIG
      subroutine OUTEIG(ALAM,ALNORM,RNORM,RELRESID,RELGATE)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lscreen_trp
      implicit none
      real ALAM,ALNORM,RNORM,RELGATE,RELRESID
      real CERT_TOL
      logical UNIQUE_BELOW
      character(len=32) INERTIA_STATUS,S_ALAM,S_AL0,S_NEGEIG
      external OUTRESIDUAL, PAMERA_FMT_SCI
      intrinsic ABS, ADJUSTL, HUGE, SIGN, TRIM
 100  format (
     &'1',/1x,'EIGENVALUE SHIFT              =',1pe15.5,//1x,
     &'RAYLEIGH QUOTIENT             =',e15.5,//1x,
     &'EIGENVALUE FROM NORMALIZATION =',e15.5)
      if (lscreen_trp) write (6,FMT = 100) AL0, ALAM, ALNORM
      write (iunit_16,100) AL0, ALAM, ALNORM
 110  format (
     &//1x,'MAX. NUMBER OF ITERATIONS =',i5,//1x,
     &'ITERATIONS DONE           =',i5)
      if (lscreen_trp) write (6,FMT = 110) NITMAX, NIT
      write (iunit_16,110) NITMAX, NIT
 120  format (
     &//1x,'NUMBER OF NEGATIVE EIGENVALUES =',i20,//1x,
     &'NUMBER OF NEGATIVE X - PIVOTS  =',i20,//1x,
     &'NUMBER OF NEGATIVE Y - PIVOTS  =',i20)
      if (lscreen_trp) write (6,FMT = 120) NEGEIG, NXPNEG, NYPNEG
      write (iunit_16,120) NEGEIG, NXPNEG, NYPNEG
 130  format (
     &//1x,'NUMBER OF NON CONVERGED X COMPONENTS =',i5,//1x,
     &'NUMBER OF NON CONVERGED Y COMPONENTS =',i5)
      if (lscreen_trp) write (6,FMT = 130) NXCOMP, NYCOMP
      write (iunit_16,130) NXCOMP, NYCOMP
      call OUTRESIDUAL(RNORM,RELRESID,RELGATE,.true.)
C
      CERT_TOL = 0.0
      if (ieee_is_finite(ALAM) .and. ieee_is_finite(RELRESID)) then
        if (RELRESID .ge. 0.0) then
          if (RELRESID .le. 1.0 .or. ABS(ALAM) .le. 1.0) then
            CERT_TOL = ABS(ALAM) * RELRESID
          else
            CERT_TOL = HUGE(1.0)
          end if
        end if
      end if
      UNIQUE_BELOW = .false.
      if (NEGEIG .eq. 1 .and. ALAM .lt. AL0) then
        if (SIGN(1.0,AL0) .eq. SIGN(1.0,ALAM)) then
          UNIQUE_BELOW = (AL0 - ALAM) .gt. CERT_TOL
        else
          UNIQUE_BELOW = ALAM .lt. (AL0 - CERT_TOL)
        end if
      end if
      if (NYPNEG .gt. 0 .and. AL0 .le. 0.0) then
        INERTIA_STATUS = 'WARNING_INDEFINITE_MASS'
      else if ((NEGEIG .ge. 1 .and. ALAM .ge. AL0) .or.
     &         (NEGEIG .ge. 2 .and. ALAM .lt. AL0)) then
        INERTIA_STATUS = 'WARNING_MISSED_LOWER_MODES'
      else if (UNIQUE_BELOW) then
        INERTIA_STATUS = 'CERTIFIED_UNIQUE_BELOW_SHIFT'
      else
        INERTIA_STATUS = 'LOWER_BOUND_CONSISTENT'
      end if
      call PAMERA_FMT_SCI(ALAM,8,S_ALAM)
      call PAMERA_FMT_SCI(AL0,8,S_AL0)
      write (S_NEGEIG,'(i0)') NEGEIG
 148  format (1x,'PAMERA INERTIA CHECK: STATUS=',a,' ALAM=',a,
     &        ' AL0=',a,' NEGEIG=',a)
      if (lscreen_trp) write (6,FMT = 148) TRIM(INERTIA_STATUS),
     &  TRIM(ADJUSTL(S_ALAM)),TRIM(ADJUSTL(S_AL0)),
     &  TRIM(ADJUSTL(S_NEGEIG))
      write (iunit_16,148) TRIM(INERTIA_STATUS),
     &  TRIM(ADJUSTL(S_ALAM)),TRIM(ADJUSTL(S_AL0)),
     &  TRIM(ADJUSTL(S_NEGEIG))
 150  format ('1')
      if (lscreen_trp) write (6,FMT = 150)
      write (iunit_16,150)
      end subroutine outeig
CUHS DECK EIGEN                            LAST MODIFIED /12.12.88/
      subroutine EIGEN(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,R,RY,ALAM,ALNORM,
     &                 XNORM,X,Y,MD,ND,ND1,MDY,NI_RHS)
      use COMPAM
      use tpr_param, only: tpr_allocation_failure
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY,NI_RHS
      real BI(MD,MD,ND1),CI(MD,MD,ND),DI(MDY,MDY,ND),
     &     EI(MD,MDY,ND),GI(MDY,MD,ND),
     &     BB(MD,MD,NI_RHS+1),BC(MD,MD,NI_RHS),BD(MDY,MDY,NI_RHS),
     &     BE(MD,MDY,NI_RHS),BG(MDY,MD,NI_RHS),
     &     R(MD,ND1),RY(MDY,ND),ALAM,ALNORM,XNORM,
     &     X(MD,ND1),Y(MDY,ND)
C
C.. Local Scalars ..
      integer J,K,KM,NB_RHS,ISTAT
      real ZA,ZAL,S_LOC
C
C.. Local Arrays ..
      real, allocatable :: DOTX(:),DOTY(:)
C
C.. External Calls ..
      external tpr_dgemv
      intrinsic MIN, ABS, HUGE, TINY
C
C ... Executable Statements ...
C     COMPUTE RAYLEIGH QUOTIENT ALAM = (X^T A X) / (X^T B X)
      NB_RHS = min(NI_RHS, N)
      allocate (DOTX(N+1),DOTY(N),stat=ISTAT)
      if (ISTAT .ne. 0) call tpr_allocation_failure('EIGEN WORK',ISTAT)
C
C     1. R = A * X (compressed symmetric blocks BI, CI, DI, EI, GI)
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,BI,CI,EI,GI,X,Y,R,DOTX)
!$omp& private(J,K,KM,S_LOC) schedule(static)
      do K = 1,N+1
        call tpr_dgemv('N',M,M,1.0,BI(1,1,K),MD,X(1,K),1,0.0,R(1,K),1)
        if (K .ge. 2) then
          KM = K - 1
          call tpr_dgemv('T',M,M,1.0,CI(1,1,KM),MD,X(1,KM),1,
     &                   1.0,R(1,K),1)
          call tpr_dgemv('T',MY,M,1.0,GI(1,1,KM),MDY,Y(1,KM),1,
     &                   1.0,R(1,K),1)
        end if
        if (K .le. N) then
          call tpr_dgemv('N',M,M,1.0,CI(1,1,K),MD,X(1,K+1),1,
     &                   1.0,R(1,K),1)
          call tpr_dgemv('N',M,MY,1.0,EI(1,1,K),MD,Y(1,K),1,
     &                   1.0,R(1,K),1)
        end if
        S_LOC = 0.0
        do J = 1,M
          S_LOC = S_LOC + X(J,K)*R(J,K)
        end do
        DOTX(K) = S_LOC
      end do
!$omp end parallel do
C
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,DI,EI,GI,X,Y,RY,DOTY)
!$omp& private(J,K,S_LOC) schedule(static)
      do K = 1,N
        call tpr_dgemv('T',M,MY,1.0,EI(1,1,K),MD,X(1,K),1,
     &                 0.0,RY(1,K),1)
        call tpr_dgemv('N',MY,M,1.0,GI(1,1,K),MDY,X(1,K+1),1,
     &                 1.0,RY(1,K),1)
        call tpr_dgemv('N',MY,MY,1.0,DI(1,1,K),MDY,Y(1,K),1,
     &                 1.0,RY(1,K),1)
        S_LOC = 0.0
        do J = 1,MY
          S_LOC = S_LOC + Y(J,K)*RY(J,K)
        end do
        DOTY(K) = S_LOC
      end do
!$omp end parallel do
C
C     Deterministic sequential reduction for numerator.
      ALAM = 0.0
      do K = 1,N+1
        ALAM = ALAM + DOTX(K)
      end do
      do K = 1,N
        ALAM = ALAM + DOTY(K)
      end do
C
C     2. R = B * X (active plasma blocks 1..NB_RHS only)
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,NB_RHS,BB,BC,BE,BG,X,Y,R,DOTX)
!$omp& private(J,K,KM,S_LOC) schedule(static)
      do K = 1,N+1
        if (K .le. NB_RHS+1) then
          call tpr_dgemv('N',M,M,1.0,BB(1,1,K),MD,X(1,K),1,
     &                   0.0,R(1,K),1)
          if (K .ge. 2) then
            KM = K - 1
            call tpr_dgemv('T',M,M,1.0,BC(1,1,KM),MD,X(1,KM),1,
     &                     1.0,R(1,K),1)
            call tpr_dgemv('T',MY,M,1.0,BG(1,1,KM),MDY,Y(1,KM),1,
     &                     1.0,R(1,K),1)
          end if
          if (K .le. NB_RHS) then
            call tpr_dgemv('N',M,M,1.0,BC(1,1,K),MD,X(1,K+1),1,
     &                     1.0,R(1,K),1)
            call tpr_dgemv('N',M,MY,1.0,BE(1,1,K),MD,Y(1,K),1,
     &                     1.0,R(1,K),1)
          end if
          S_LOC = 0.0
          do J = 1,M
            S_LOC = S_LOC + X(J,K)*R(J,K)
          end do
          DOTX(K) = S_LOC
        else
          do J = 1,M
            R(J,K) = 0.0
          end do
          DOTX(K) = 0.0
        end if
      end do
!$omp end parallel do
C
!$omp parallel do default(none)
!$omp& shared(N,M,MY,MD,MDY,NB_RHS,BD,BE,BG,X,Y,RY,DOTY)
!$omp& private(J,K,S_LOC) schedule(static)
      do K = 1,N
        if (K .le. NB_RHS) then
          call tpr_dgemv('T',M,MY,1.0,BE(1,1,K),MD,X(1,K),1,
     &                   0.0,RY(1,K),1)
          call tpr_dgemv('N',MY,M,1.0,BG(1,1,K),MDY,X(1,K+1),1,
     &                   1.0,RY(1,K),1)
          call tpr_dgemv('N',MY,MY,1.0,BD(1,1,K),MDY,Y(1,K),1,
     &                   1.0,RY(1,K),1)
          S_LOC = 0.0
          do J = 1,MY
            S_LOC = S_LOC + Y(J,K)*RY(J,K)
          end do
          DOTY(K) = S_LOC
        else
          do J = 1,MY
            RY(J,K) = 0.0
          end do
          DOTY(K) = 0.0
        end if
      end do
!$omp end parallel do
C
C     Deterministic sequential reduction for denominator.
      ZA = 0.0
      do K = 1,NB_RHS+1
        ZA = ZA + DOTX(K)
      end do
      do K = 1,NB_RHS
        ZA = ZA + DOTY(K)
      end do
      deallocate (DOTX,DOTY)
C
      if (ZA .ne. 0.0) then
        ALAM = ALAM / ZA
      else
        ALAM = 0.0
      end if
C
C     CALCULATE ALNORM (overflow-safe on subnormal XNORM or huge AL0)
C
      if (XNORM .gt. 2.0 * TINY(1.0) .and.
     &    ABS(AL0) .lt. 0.25 * HUGE(1.0)) then
        ZAL = 1.0 / XNORM
        if (ZAL .lt. 0.25 * HUGE(1.0)) then
          ALNORM = AL0 + ZAL
          if (ALAM .lt. AL0) then
            ALNORM = AL0 - ZAL
          end if
        else
          ALNORM = ALAM
        end if
      else
        ALNORM = ALAM
      end if
      end subroutine eigen
C     EIGRESID returns two receipts for the original generalized
C     pencil and reports whether the eigenpair may be published.
C     RESIDUAL is the Frobenius backward error
C     |A*V-ALAM*B*V|/((|A|_F+|ALAM|*|B|_F)*|V|).  It is insensitive to
C     the eigenvalue whenever |A|_F dominates, so it is a receipt only.
C     RELRESID is the eigenvalue-sensitive relative residual
C     |A*V-ALAM*B*V|/(|ALAM|*|B*V|); RESIDUAL_OK gates it against
C     RELGATE, normally SQRT(EPSPAM) unless TERPS_RELGATE overrides
C     it.  A zero, NaN or infinite |ALAM|*|B*V| is
C     invalid and fails closed.
C     AI..HI are the FILTER copies saved before SHIFT; BA..BH are the
C     unshifted generalized-B blocks and are not reduced in PAMERA.
C
      subroutine EIGRESID(AI,BI,CI,DI,EI,FI,GI,HI,BA,BB,BC,BD,BE,
     &                    BF,BG,BH,ALAM,X,Y,R,RY,RESIDUAL,RELRESID,
     &                    RELGATE,RESIDUAL_OK,MD,ND,ND1,MDY)
      use COMPAM
      use tpr_param, only: relgate_override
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
      if (relgate_override .gt. 0.0) then
        if (.not. ieee_is_finite(relgate_override)) return
        RELGATE = relgate_override
      else
        RELGATE = SQRT(EPSPAM)
      end if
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
C     The default gate is SQRT(EPSPAM).  For this symmetric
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
      if (relgate_override .gt. 0.0) then
        RESIDUAL_OK = LOGREL .le. LOG(RELGATE)
      else
        RESIDUAL_OK = LOGREL .le. 0.5*LOG(EPSPAM)
      end if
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
C     EIGRESID_SYM computes the exact same Frobenius backward error
C     (RESIDUAL) and Rayleigh-quotient publication gate (RELRESID,
C     RELGATE, RESIDUAL_OK) as EIGRESID on compressed symmetric blocks:
C       AI=CI^T, FI=EI^T, HI=GI^T; BA=BC^T, BF=BE^T, BH=BG^T;
C       RHS blocks are identically zero for surfaces I > NI_RHS.
C     EIGRESID above is left untouched for standalone ABI/test parity.

      subroutine EIGRESID_SYM(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,ALAM,X,Y,
     &                        R,RY,RESIDUAL,RELRESID,RELGATE,
     &                        RESIDUAL_OK,MD,ND,ND1,MDY,NI_RHS)
      use COMPAM
      use tpr_param, only: relgate_override
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY,NI_RHS
      logical RESIDUAL_OK
      real BI(MD,MD,ND1),CI(MD,MD,ND),DI(MDY,MDY,ND),
     &     EI(MD,MDY,ND),GI(MDY,MD,ND),
     &     BB(MD,MD,NI_RHS+1),BC(MD,MD,NI_RHS),BD(MDY,MDY,NI_RHS),
     &     BE(MD,MDY,NI_RHS),BG(MDY,MD,NI_RHS),
     &     ALAM,X(MD,ND1),Y(MDY,ND),R(MD,ND1),RY(MDY,ND),
     &     RESIDUAL,RELRESID,RELGATE
C
C.. Local Scalars ..
      integer NB_RHS
      logical PRODUCTLE,TERM_A,TERM_B,VALUES_FINITE
      real ABSALAM,ACOEF,ASCALE,ASSQ,BCOEF,BSCALE,BSSQ,BVSCALE,
     &     BVSSQ,DENOMS,LOGHUGE,LOGPSCALE,LOGREL,LOGRES,LOGTINY,
     &     PRODUCTQUOTIENT,QUOTIENTPRODUCT,RSCALE,RSSQ,XSCALE,XSSQ
C
C.. External Calls ..
      external PENCILMXV_SYM,PRODUCTLE,PRODUCTQUOTIENT,QUOTIENTPRODUCT,
     &         SCALEDSSQ,ZEROBLOCKS
C
C.. Intrinsic Functions ..
      intrinsic ABS,EXP,HUGE,LOG,MIN,SIGN,SQRT,TINY
C
C ... Executable Statements ...
C
      RESIDUAL = HUGE(1.0)
      RELRESID = HUGE(1.0)
      RELGATE = HUGE(1.0)
      RESIDUAL_OK = .false.
      if (.not. ieee_is_finite(EPSPAM) .or. EPSPAM .le. 0.0) return
      if (relgate_override .gt. 0.0) then
        if (.not. ieee_is_finite(relgate_override)) return
        RELGATE = relgate_override
      else
        RELGATE = SQRT(EPSPAM)
      end if
      if (.not. ieee_is_finite(ALAM)) return

      NB_RHS = MIN(NI_RHS, ND)

      XSCALE = 0.0
      XSSQ = 1.0
      VALUES_FINITE = .true.
      call SCALEDSSQ(MD*ND1,X,XSCALE,XSSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*ND,Y,XSCALE,XSSQ,VALUES_FINITE)
      ASCALE = 0.0
      ASSQ = 1.0
      BSCALE = 0.0
      BSSQ = 1.0
C     AI=CI^T, FI=EI^T, HI=GI^T have identical element norms.
      call SCALEDSSQ(MD*MD*ND,CI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MD*ND1,BI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MD*ND,CI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MDY*ND,DI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MDY*ND,EI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MD*MDY*ND,EI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MD*ND,GI,ASCALE,ASSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*MD*ND,GI,ASCALE,ASSQ,VALUES_FINITE)
C     BA=BC^T, BF=BE^T, BH=BG^T; vacuum RHS slices I > NB_RHS are zero.
      if (NB_RHS .gt. 0) then
        call SCALEDSSQ(MD*MD*NB_RHS,BC,BSCALE,BSSQ,VALUES_FINITE)
        call SCALEDSSQ(MD*MD*(NB_RHS+1),BB,BSCALE,BSSQ,VALUES_FINITE)
        call SCALEDSSQ(MD*MD*NB_RHS,BC,BSCALE,BSSQ,VALUES_FINITE)
        call SCALEDSSQ(MDY*MDY*NB_RHS,BD,BSCALE,BSSQ,VALUES_FINITE)
        call SCALEDSSQ(MD*MDY*NB_RHS,BE,BSCALE,BSSQ,VALUES_FINITE)
        call SCALEDSSQ(MD*MDY*NB_RHS,BE,BSCALE,BSSQ,VALUES_FINITE)
        call SCALEDSSQ(MDY*MD*NB_RHS,BG,BSCALE,BSSQ,VALUES_FINITE)
        call SCALEDSSQ(MDY*MD*NB_RHS,BG,BSCALE,BSSQ,VALUES_FINITE)
      else
        call SCALEDSSQ(MD*MD,BB,BSCALE,BSSQ,VALUES_FINITE)
      end if

      if (.not. VALUES_FINITE) return
      ABSALAM = ABS(ALAM)
      TERM_A = ASCALE .ne. 0.0
      TERM_B = BSCALE .ne. 0.0 .and. ABSALAM .ne. 0.0
      if (XSCALE .eq. 0.0 .or. .not. (TERM_A .or. TERM_B)) return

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

      BVSCALE = 0.0
      BVSSQ = 1.0
      if (TERM_B) then
        call ZEROBLOCKS(R,RY,MD,ND,ND1,MDY)
        call PENCILMXV_SYM(BB,BC,BD,BE,BG,X,Y,R,RY,BSCALE,XSCALE,1.0,
     &                     MD,NB_RHS,ND,ND1,MDY)
        call SCALEDSSQ(MD*ND1,R,BVSCALE,BVSSQ,VALUES_FINITE)
        call SCALEDSSQ(MDY*ND,RY,BVSCALE,BVSSQ,VALUES_FINITE)
        if (.not. VALUES_FINITE) return
      end if

      call ZEROBLOCKS(R,RY,MD,ND,ND1,MDY)
      if (TERM_A) then
        call PENCILMXV_SYM(BI,CI,DI,EI,GI,X,Y,R,RY,ASCALE,XSCALE,ACOEF,
     &                     MD,ND,ND,ND1,MDY)
      end if
      if (TERM_B) then
        call PENCILMXV_SYM(BB,BC,BD,BE,BG,X,Y,R,RY,BSCALE,XSCALE,BCOEF,
     &                     MD,NB_RHS,ND,ND1,MDY)
      end if

      RSCALE = 0.0
      RSSQ = 1.0
      call SCALEDSSQ(MD*ND1,R,RSCALE,RSSQ,VALUES_FINITE)
      call SCALEDSSQ(MDY*ND,RY,RSCALE,RSSQ,VALUES_FINITE)
      if (.not. VALUES_FINITE) return

      LOGHUGE = LOG(HUGE(1.0))
      LOGTINY = LOG(TINY(1.0))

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

      if (.not. TERM_B .or. BVSCALE .eq. 0.0) return
      if (RSCALE .eq. 0.0) then
        RELRESID = 0.0
        RESIDUAL_OK = .true.
        return
      end if
      LOGREL = LOG(RSCALE) + 0.5*LOG(RSSQ) + LOGPSCALE -
     &         LOG(ABSALAM) - LOG(BSCALE) - LOG(BVSCALE) -
     &         0.5*LOG(BVSSQ)
      if (relgate_override .gt. 0.0) then
        RESIDUAL_OK = LOGREL .le. LOG(RELGATE)
      else
        RESIDUAL_OK = LOGREL .le. 0.5*LOG(EPSPAM)
      end if
      if (LOGREL .ge. LOGHUGE) then
        RELRESID = HUGE(1.0)
      else if (LOGREL .le. LOGTINY) then
        RELRESID = 0.0
      else
        RELRESID = EXP(LOGREL)
      end if
      end subroutine eigresid_sym
C     PENCILMXV_SYM applies a compressed symmetric block pencil
C     (PB,PC,PD,PE,PG) with PA=PC^T, PF=PE^T, PH=PG^T over 1..NB_BLK.

      subroutine PENCILMXV_SYM(PB,PC,PD,PE,PG,X,Y,R,RY,PSCALE,XSCALE,
     &                         FACTOR,MD,NB_BLK,ND,ND1,MDY)
      implicit none
      integer I,MD,NB_BLK,ND,ND1,MDY
      real PB(MD,MD,NB_BLK+1),PC(MD,MD,NB_BLK),PD(MDY,MDY,NB_BLK),
     &     PE(MD,MDY,NB_BLK),PG(MDY,MD,NB_BLK),
     &     X(MD,ND1),Y(MDY,ND),R(MD,ND1),RY(MDY,ND),
     &     PSCALE,XSCALE,FACTOR
      external NORMALIZEDMXV, NORMALIZEDMXV_T

      call NORMALIZEDMXV(PB(1,1,1),MD,X(1,1),MD,R(1,1),
     &                   PSCALE,XSCALE,FACTOR)
      do I = 1,NB_BLK
        call NORMALIZEDMXV_T(PC(1,1,I),MD,MD,X(1,I),R(1,I+1),
     &                       PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PB(1,1,I+1),MD,X(1,I+1),MD,R(1,I+1),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PC(1,1,I),MD,X(1,I+1),MD,R(1,I),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PE(1,1,I),MD,Y(1,I),MDY,R(1,I),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV_T(PG(1,1,I),MDY,MD,Y(1,I),R(1,I+1),
     &                       PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV_T(PE(1,1,I),MD,MDY,X(1,I),RY(1,I),
     &                       PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PG(1,1,I),MDY,X(1,I+1),MD,RY(1,I),
     &                     PSCALE,XSCALE,FACTOR)
        call NORMALIZEDMXV(PD(1,1,I),MDY,Y(1,I),MDY,RY(1,I),
     &                     PSCALE,XSCALE,FACTOR)
      end do
      end subroutine pencilmxv_sym
C     NORMALIZEDMXV_T adds FACTOR*(A^T/ASCALE)*(X/XSCALE) to Y without
C     forming reciprocals 1/ASCALE or 1/XSCALE (no-overflow contract).

      subroutine NORMALIZEDMXV_T(A,LDA,LDB,X,Y,ASCALE,XSCALE,FACTOR)
      implicit none
      integer I,J,LDA,LDB
      real A(LDA,LDB),X(LDA),Y(LDB),ASCALE,XSCALE,FACTOR,ACC

      do J = 1,LDB
        ACC = 0.0
        do I = 1,LDA
          ACC = ACC + (A(I,J)/ASCALE)*(X(I)/XSCALE)
        end do
        Y(J) = Y(J) + FACTOR*ACC
      end do
      end subroutine normalizedmxv_t
C
C     PAMERA_PARSE_STRICT_REAL validates a single finite floating-point
C     token without whitespace, slashes, commas, or exponent overflow
C     before invoking list-directed read (safe under -ffpe-trap=all).
C
      subroutine PAMERA_PARSE_STRICT_REAL(RAW_STR,VAL_OUT,OK_OUT)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      character(len=*), intent(in) :: RAW_STR
      real, intent(out) :: VAL_OUT
      logical, intent(out) :: OK_OUT
      character(len=128) :: S
      character(len=1) :: CH
      integer :: L,POS,NDIG_INT,NDIG_FRAC,NDOT,FIRST_NZ,DIG_IDX
      integer :: EXP_SGN,EXP_VAL,NEXP_DIG,EFF_EXP,IOS,DCODE
      intrinsic ADJUSTL, IACHAR, LEN_TRIM
C
      VAL_OUT = 0.0
      OK_OUT = .false.
      S = ADJUSTL(RAW_STR)
      L = LEN_TRIM(S)
      if (L .le. 0 .or. L .gt. 64) return
C
      POS = 1
      if (S(POS:POS) .eq. '+' .or. S(POS:POS) .eq. '-') POS = POS + 1
      if (POS .gt. L) return
C
      NDIG_INT = 0
      NDIG_FRAC = 0
      NDOT = 0
      FIRST_NZ = 0
      DIG_IDX = 0
      do while (POS .le. L)
        CH = S(POS:POS)
        if (CH .eq. 'E' .or. CH .eq. 'e' .or.
     &      CH .eq. 'D' .or. CH .eq. 'd') exit
        if (CH .eq. '.') then
          NDOT = NDOT + 1
          if (NDOT .gt. 1) return
        else if (CH .ge. '0' .and. CH .le. '9') then
          DIG_IDX = DIG_IDX + 1
          if (NDOT .eq. 0) then
            NDIG_INT = NDIG_INT + 1
          else
            NDIG_FRAC = NDIG_FRAC + 1
          end if
          if (FIRST_NZ .eq. 0 .and. CH .ne. '0') FIRST_NZ = DIG_IDX
        else
          return
        end if
        POS = POS + 1
      end do
      if (NDIG_INT + NDIG_FRAC .le. 0) return
C
      EXP_VAL = 0
      if (POS .le. L) then
        POS = POS + 1
        if (POS .gt. L) return
        EXP_SGN = 1
        if (S(POS:POS) .eq. '+') then
          POS = POS + 1
        else if (S(POS:POS) .eq. '-') then
          EXP_SGN = -1
          POS = POS + 1
        end if
        if (POS .gt. L) return
        NEXP_DIG = 0
        do while (POS .le. L)
          CH = S(POS:POS)
          if (CH .lt. '0' .or. CH .gt. '9') return
          NEXP_DIG = NEXP_DIG + 1
          if (NEXP_DIG .gt. 4) return
          DCODE = IACHAR(CH) - IACHAR('0')
          EXP_VAL = EXP_VAL * 10 + DCODE
          POS = POS + 1
        end do
        EXP_VAL = EXP_SGN * EXP_VAL
      end if
C
      if (FIRST_NZ .eq. 0) then
        if (S(1:1) .eq. '-') then
          VAL_OUT = -0.0
        else
          VAL_OUT = 0.0
        end if
        OK_OUT = .true.
        return
      end if
C
      EFF_EXP = EXP_VAL + NDIG_INT - FIRST_NZ
      if (EFF_EXP .lt. -305 .or. EFF_EXP .gt. 305) return
C
      read (S(1:L),*,iostat=IOS) VAL_OUT
      if (IOS .ne. 0) return
      if (.not. ieee_is_finite(VAL_OUT)) return
      OK_OUT = .true.
      end subroutine pamera_parse_strict_real
C
C     PAMERA_PARSE_STRICT_INT parses a bounded signed decimal integer
C     without overflow or trailing tokens.
C
      subroutine PAMERA_PARSE_STRICT_INT(RAW_STR,IVAL_OUT,OK_OUT)
      implicit none
      character(len=*), intent(in) :: RAW_STR
      integer, intent(out) :: IVAL_OUT
      logical, intent(out) :: OK_OUT
      character(len=64) :: S
      character(len=1) :: CH
      integer :: L,POS,NDIG,IOS
      intrinsic ADJUSTL, LEN_TRIM
C
      IVAL_OUT = 0
      OK_OUT = .false.
      S = ADJUSTL(RAW_STR)
      L = LEN_TRIM(S)
      if (L .le. 0 .or. L .gt. 9) return
      POS = 1
      if (S(POS:POS) .eq. '+' .or. S(POS:POS) .eq. '-') POS = POS + 1
      if (POS .gt. L) return
      NDIG = 0
      do while (POS .le. L)
        CH = S(POS:POS)
        if (CH .lt. '0' .or. CH .gt. '9') return
        NDIG = NDIG + 1
        POS = POS + 1
      end do
      if (NDIG .le. 0 .or. NDIG .gt. 8) return
      read (S(1:L),*,iostat=IOS) IVAL_OUT
      if (IOS .ne. 0) return
      OK_OUT = .true.
      end subroutine pamera_parse_strict_int
C
C     PAMERA_PARSE_ENV parses TERPS_SOLVER_MODE, TERPS_SIGMA_CEIL,
C     TERPS_SIGMA_CEIL_GROWTH, and TERPS_ENUM_MAX_ROOTS fresh at each
C     PAMERA entry into local variables (zero global module state leak),
C     failing closed via tpr_input_error on any invalid input.
C
      subroutine PAMERA_PARSE_ENV(SOLVER_MODE,SIGMA_CEIL,CEIL_GROWTH,
     &                            ENUM_MAX_ROOTS,ENUM_JSON_PATH)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use COMPAM, only: NITMAX
      use PHYSEQ, only: WALF
      use tpr_param, only: iunit_16, lscreen_trp, tpr_input_error
      implicit none
      integer, intent(out) :: SOLVER_MODE,ENUM_MAX_ROOTS
      real, intent(out) :: SIGMA_CEIL,CEIL_GROWTH
      character(len=*), intent(out) :: ENUM_JSON_PATH
      character(len=256) :: MODE_RAW,CEIL_RAW,GRW_RAW,MAXK_RAW
      character(len=2048) :: PATH_RAW
      character(len=32) :: MODE_STR,S_SIG,S_GRW
      integer :: MSTAT,MLEN,CSTAT,CLEN,GSTAT,GLEN,KSTAT,KLEN,PSTAT,PLEN
      logical :: HAS_CEIL,HAS_GROWTH,PARSE_OK
      real :: LOG_SIG,LOG_HUGE,LOG_TINY
      external PAMERA_FMT_SCI, PAMERA_PARSE_STRICT_INT,
     &         PAMERA_PARSE_STRICT_REAL
      intrinsic ABS, ADJUSTL, HUGE, LEN_TRIM, LOG, SQRT, TINY, TRIM
C
      SOLVER_MODE = 0
      SIGMA_CEIL = 0.0
      CEIL_GROWTH = 0.0
      ENUM_MAX_ROOTS = 20
      ENUM_JSON_PATH = 'certified_enum_roots.json'
C
      MODE_RAW = ' '
      MLEN = 0
      MSTAT = 0
      call get_environment_variable('TERPS_SOLVER_MODE',MODE_RAW,
     &                              length=MLEN,status=MSTAT)
      if (MSTAT .eq. -1 .or. MSTAT .gt. 1) then
        call tpr_input_error('invalid TERPS_SOLVER_MODE value')
        return
      end if
      if (MSTAT .eq. 0 .and. MLEN .gt. 0) then
        MODE_RAW = ADJUSTL(MODE_RAW)
        if (LEN_TRIM(MODE_RAW) .eq. 0 .or.
     &      TRIM(MODE_RAW) .eq. 'default' .or.
     &      TRIM(MODE_RAW) .eq. 'fixed_shift') then
          SOLVER_MODE = 0
        else if (TRIM(MODE_RAW) .eq. 'certified_min') then
          SOLVER_MODE = 1
          MODE_STR = 'certified_min'
        else if (TRIM(MODE_RAW) .eq. 'certified_enum') then
          SOLVER_MODE = 2
          MODE_STR = 'certified_enum'
        else
          call tpr_input_error('invalid TERPS_SOLVER_MODE value')
          return
        end if
      end if
C
      if (SOLVER_MODE .eq. 0) return
C
      if (NITMAX .le. 1) then
        call tpr_input_error('certified solver requires NITMAX > 1')
        return
      end if
C
      CEIL_RAW = ' '
      CLEN = 0
      CSTAT = 0
      call get_environment_variable('TERPS_SIGMA_CEIL',CEIL_RAW,
     &                              length=CLEN,status=CSTAT)
      if (CSTAT .eq. -1 .or. CSTAT .gt. 1) then
        call tpr_input_error('invalid TERPS_SIGMA_CEIL value')
        return
      end if
      HAS_CEIL = (CSTAT .eq. 0 .and. LEN_TRIM(CEIL_RAW) .gt. 0)
C
      GRW_RAW = ' '
      GLEN = 0
      GSTAT = 0
      call get_environment_variable('TERPS_SIGMA_CEIL_GROWTH',GRW_RAW,
     &                              length=GLEN,status=GSTAT)
      if (GSTAT .eq. -1 .or. GSTAT .gt. 1) then
        call tpr_input_error('invalid TERPS_SIGMA_CEIL_GROWTH value')
        return
      end if
      HAS_GROWTH = (GSTAT .eq. 0 .and. LEN_TRIM(GRW_RAW) .gt. 0)
C
      if (.not. HAS_CEIL .and. .not. HAS_GROWTH) then
        call tpr_input_error(
     &    'certified solver requires explicit TERPS_SIGMA_CEIL or '//
     &    'TERPS_SIGMA_CEIL_GROWTH')
        return
      end if
      if (HAS_CEIL .and. HAS_GROWTH) then
        call tpr_input_error(
     &    'cannot set both TERPS_SIGMA_CEIL and '//
     &    'TERPS_SIGMA_CEIL_GROWTH')
        return
      end if
C
      LOG_HUGE = LOG(HUGE(1.0))
      LOG_TINY = LOG(TINY(1.0))
      if (HAS_CEIL) then
        call PAMERA_PARSE_STRICT_REAL(CEIL_RAW,SIGMA_CEIL,PARSE_OK)
        if (.not. PARSE_OK) then
          call tpr_input_error('invalid TERPS_SIGMA_CEIL value')
          return
        end if
        if (SIGMA_CEIL .ge. 0.0) then
          call tpr_input_error(
     &      'TERPS_SIGMA_CEIL must be strictly negative')
          return
        end if
        if (SIGMA_CEIL .gt. -100.0 * TINY(1.0) .or.
     &      ABS(SIGMA_CEIL) .gt. 0.05 * HUGE(1.0)) then
          call tpr_input_error(
     &      'TERPS_SIGMA_CEIL out of representable solver range')
          return
        end if
        if (.not. ieee_is_finite(WALF)) then
          call tpr_input_error('WALF normalization is not finite')
          return
        end if
        if (WALF .lt. 0.0) then
          call tpr_input_error('WALF normalization must be positive')
          return
        else if (WALF .ge. TINY(1.0)) then
          LOG_SIG = LOG(ABS(SIGMA_CEIL)) - LOG(WALF)
          if (LOG_SIG .ge. LOG_HUGE - 2.0) then
            CEIL_GROWTH = SQRT(ABS(SIGMA_CEIL)) / SQRT(WALF)
          else if (LOG_SIG .le. LOG_TINY + 2.0) then
            CEIL_GROWTH = 0.0
          else
            CEIL_GROWTH = SQRT(ABS(SIGMA_CEIL) / WALF)
          end if
        else if (WALF .gt. 0.0) then
          call tpr_input_error('WALF normalization is subnormal')
          return
        else
          CEIL_GROWTH = 0.0
        end if
      else
        call PAMERA_PARSE_STRICT_REAL(GRW_RAW,CEIL_GROWTH,PARSE_OK)
        if (.not. PARSE_OK) then
          call tpr_input_error('invalid TERPS_SIGMA_CEIL_GROWTH value')
          return
        end if
        if (CEIL_GROWTH .le. 0.0) then
          call tpr_input_error(
     &      'TERPS_SIGMA_CEIL_GROWTH must be strictly positive')
          return
        end if
        if (CEIL_GROWTH .lt. TINY(1.0)) then
          call tpr_input_error(
     &      'TERPS_SIGMA_CEIL_GROWTH out of representable range')
          return
        end if
        if (.not. ieee_is_finite(WALF)) then
          call tpr_input_error(
     &      'WALF must be finite and positive for '//
     &      'TERPS_SIGMA_CEIL_GROWTH')
          return
        end if
        if (WALF .lt. TINY(1.0)) then
          call tpr_input_error(
     &      'WALF must be finite and positive for '//
     &      'TERPS_SIGMA_CEIL_GROWTH')
          return
        end if
        LOG_SIG = 2.0 * LOG(CEIL_GROWTH) + LOG(WALF)
        if (LOG_SIG .ge. LOG(0.05 * HUGE(1.0)) .or.
     &      LOG_SIG .le. LOG_TINY + 6.0) then
          call tpr_input_error(
     &      'TERPS_SIGMA_CEIL_GROWTH out of representable range')
          return
        end if
C       Associate as -g*(g*WALF): since log(g)+log(WALF) =
C       0.5*(LOG_SIG + log(WALF)), intermediate g*WALF is strictly
C       inside (TINY, HUGE) even when g^2 alone overflows/underflows!
        SIGMA_CEIL = -CEIL_GROWTH * (CEIL_GROWTH * WALF)
      end if
C
      if (SOLVER_MODE .eq. 2) then
        MAXK_RAW = ' '
        KLEN = 0
        KSTAT = 0
        call get_environment_variable('TERPS_ENUM_MAX_ROOTS',MAXK_RAW,
     &                                length=KLEN,status=KSTAT)
        if (KSTAT .eq. -1 .or. KSTAT .gt. 1) then
          call tpr_input_error('invalid TERPS_ENUM_MAX_ROOTS value')
          return
        end if
        if (KSTAT .eq. 0 .and. LEN_TRIM(MAXK_RAW) .gt. 0) then
          call PAMERA_PARSE_STRICT_INT(MAXK_RAW,ENUM_MAX_ROOTS,PARSE_OK)
          if (.not. PARSE_OK) then
            call tpr_input_error('invalid TERPS_ENUM_MAX_ROOTS value')
            return
          end if
          if (ENUM_MAX_ROOTS .lt. 1 .or. ENUM_MAX_ROOTS .gt. 200) then
            call tpr_input_error(
     &        'TERPS_ENUM_MAX_ROOTS must be in 1..200')
            return
          end if
        end if
        PATH_RAW = ' '
        PLEN = 0
        PSTAT = 0
        call get_environment_variable('TERPS_ENUM_SUMMARY_PATH',
     &                                PATH_RAW,length=PLEN,status=PSTAT)
        if (PSTAT .eq. -1 .or. PSTAT .gt. 1) then
          call tpr_input_error('invalid TERPS_ENUM_SUMMARY_PATH value')
          return
        end if
        if (PSTAT .eq. 0) then
          if (PLEN .le. 0 .or. LEN_TRIM(PATH_RAW) .le. 0) then
            call tpr_input_error(
     &        'TERPS_ENUM_SUMMARY_PATH must not be empty')
            return
          end if
          ENUM_JSON_PATH = ADJUSTL(PATH_RAW)
        end if
      end if
C
      call PAMERA_FMT_SCI(SIGMA_CEIL,8,S_SIG)
      call PAMERA_FMT_SCI(CEIL_GROWTH,8,S_GRW)
 1000 format (' TERPSICHORE COMPAT: TERPS_SOLVER_MODE=',a,
     &        ' active SIGMA_CEIL=',a,' (growth ',a,')')
      write (iunit_16,1000) TRIM(MODE_STR),TRIM(ADJUSTL(S_SIG)),
     &                      TRIM(ADJUSTL(S_GRW))
      if (lscreen_trp) then
        write (6,1000) TRIM(MODE_STR),TRIM(ADJUSTL(S_SIG)),
     &                 TRIM(ADJUSTL(S_GRW))
      end if
      end subroutine pamera_parse_env
C
C     SHIFT_FROM_UNSHIFTED forms (B..G) = (BI..GI) - AL0*(BB..BG) in a
C     single OpenMP-parallel pass over plasma and vacuum blocks.
C
      subroutine SHIFT_FROM_UNSHIFTED(B,C,D,E,G,BI,CI,DI,EI,GI,
     &                                BB,BC,BD,BE,BG,MD,ND,ND1,MDY,
     &                                NI_RHS)
      use COMPAM
      implicit none
      integer MD,ND,ND1,MDY,NI_RHS
      real B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &     E(MD,MDY,ND),G(MDY,MD,ND),
     &     BI(MD,MD,ND1),CI(MD,MD,ND),DI(MDY,MDY,ND),
     &     EI(MD,MDY,ND),GI(MDY,MD,ND),
     &     BB(MD,MD,NI_RHS+1),BC(MD,MD,NI_RHS),BD(MDY,MDY,NI_RHS),
     &     BE(MD,MDY,NI_RHS),BG(MDY,MD,NI_RHS)
      integer I,J,K,NB_RHS
      intrinsic MIN
C
      NB_RHS = MIN(NI_RHS, N)
C
!$omp parallel do default(none) shared(N,NB_RHS,M,AL0,B,BI,BB)
!$omp& private(I,J,K) schedule(static)
      do K = 1,N+1
        if (K .le. NB_RHS+1) then
          do J = 1,M
            do I = 1,M
              B(I,J,K) = BI(I,J,K) - AL0*BB(I,J,K)
            end do
          end do
        else
          do J = 1,M
            do I = 1,M
              B(I,J,K) = BI(I,J,K)
            end do
          end do
        end if
      end do
!$omp end parallel do
C
!$omp parallel do default(none)
!$omp& shared(N,NB_RHS,M,MY,AL0,C,D,E,G,CI,DI,EI,GI,BC,BD,BE,BG)
!$omp& private(I,J,K) schedule(static)
      do K = 1,N
        if (K .le. NB_RHS) then
          do J = 1,MY
            do I = 1,MY
              D(I,J,K) = DI(I,J,K) - AL0*BD(I,J,K)
            end do
          end do
          do J = 1,M
            do I = 1,M
              C(I,J,K) = CI(I,J,K) - AL0*BC(I,J,K)
            end do
          end do
          do J = 1,MY
            do I = 1,M
              E(I,J,K) = EI(I,J,K) - AL0*BE(I,J,K)
            end do
          end do
          do J = 1,M
            do I = 1,MY
              G(I,J,K) = GI(I,J,K) - AL0*BG(I,J,K)
            end do
          end do
        else
          do J = 1,MY
            do I = 1,MY
              D(I,J,K) = DI(I,J,K)
            end do
          end do
          do J = 1,M
            do I = 1,M
              C(I,J,K) = CI(I,J,K)
            end do
          end do
          do J = 1,MY
            do I = 1,M
              E(I,J,K) = EI(I,J,K)
            end do
          end do
          do J = 1,M
            do I = 1,MY
              G(I,J,K) = GI(I,J,K)
            end do
          end do
        end if
      end do
!$omp end parallel do
      end subroutine shift_from_unshifted
C
C     EVAL_INERTIA_SAFE factors A - SIGMA*B via Bunch-Kaufman congruence
C     and returns the exact Sylvester negative-eigenvalue count NNEG_OUT
C     at SIGMA_USED.  If SIGMA_REQ hits an exact singular pole, it
C     perturbs deterministically before failing closed on the last try.
C
      subroutine EVAL_INERTIA_SAFE(SIGMA_REQ,SIGMA_USED,NNEG_OUT,
     &                             NXP_OUT,NYP_OUT,TOTAL_FACTS,OK_OUT,
     &                             B,C,D,E,G,BI,CI,DI,EI,GI,
     &                             BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                             MD,ND,ND1,MDY,NI_RHS)
      use AUXINT
      use COMPAM
      use tpr_param, only: lrun_error
      implicit none
      real, intent(in) :: SIGMA_REQ
      real, intent(out) :: SIGMA_USED
      integer, intent(out) :: NNEG_OUT,NXP_OUT,NYP_OUT
      integer, intent(inout) :: TOTAL_FACTS
      logical, intent(out) :: OK_OUT
      integer :: MD,ND,ND1,MDY,NI_RHS
      integer :: IPIV_D(MDY,ND),IPIV_B(MD,ND1)
      real :: B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &        E(MD,MDY,ND),G(MDY,MD,ND),
     &        BI(MD,MD,ND1),CI(MD,MD,ND),DI(MDY,MDY,ND),
     &        EI(MD,MDY,ND),GI(MDY,MD,ND),
     &        BB(MD,MD,NI_RHS+1),BC(MD,MD,NI_RHS),BD(MDY,MDY,NI_RHS),
     &        BE(MD,MDY,NI_RHS),BG(MDY,MD,NI_RHS)
      integer, parameter :: MAX_RETRY = 6
      integer :: RETRY
      logical :: QUIET_TRY
      real :: BASE_STEP,SCALE_MULT
      external REDUCTX_CORE, REDUCTY_CORE, SHIFT_FROM_UNSHIFTED
      intrinsic ABS, HUGE, MAX, MOD, TINY
C
      SIGMA_USED = SIGMA_REQ
      NNEG_OUT = -1
      NXP_OUT = 0
      NYP_OUT = 0
      OK_OUT = .false.
      if (SIGMA_REQ .eq. 0.0) then
        BASE_STEP = 1.0e-15
      else if (ABS(SIGMA_REQ) .gt. 0.01 * HUGE(1.0)) then
        BASE_STEP = 1.0e-12 * ABS(SIGMA_REQ)
      else
        BASE_STEP = MAX(1.0e-11 * ABS(SIGMA_REQ), 100.0 * TINY(1.0))
      end if
C
      do RETRY = 1,MAX_RETRY
        QUIET_TRY = (RETRY .lt. MAX_RETRY)
        AL0 = SIGMA_USED
        NXPNEG = 0
        NYPNEG = 0
        lrun_error = .false.
        call SHIFT_FROM_UNSHIFTED(B,C,D,E,G,BI,CI,DI,EI,GI,
     &                            BB,BC,BD,BE,BG,MD,ND,ND1,MDY,NI_RHS)
        call REDUCTY_CORE(B,C,D,E,G,IPIV_D,MD,ND,ND1,MDY,QUIET_TRY)
        if (.not. lrun_error) then
          call REDUCTX_CORE(B,C,IPIV_B,MD,ND,ND1,QUIET_TRY)
        end if
        TOTAL_FACTS = TOTAL_FACTS + 1
        if (.not. lrun_error) then
          NEGEIG = NXPNEG + NYPNEG
          NNEG_OUT = NEGEIG
          NXP_OUT = NXPNEG
          NYP_OUT = NYPNEG
          OK_OUT = .true.
          return
        end if
        if (RETRY .lt. MAX_RETRY) then
          lrun_error = .false.
          if (RETRY .le. 2) then
            SCALE_MULT = 1.0
          else if (RETRY .le. 4) then
            SCALE_MULT = 100.0
          else
            SCALE_MULT = 10000.0
          end if
          if (MOD(RETRY,2) .eq. 1) then
            SIGMA_USED = SIGMA_REQ - SCALE_MULT * BASE_STEP
          else
            SIGMA_USED = SIGMA_REQ + SCALE_MULT * BASE_STEP
          end if
          if (SIGMA_REQ .lt. 0.0 .and. SIGMA_USED .ge. 0.0) then
            SIGMA_USED = 0.5 * SIGMA_REQ
          end if
        end if
      end do
      lrun_error = .true.
      end subroutine eval_inertia_safe
C
C     PAMERA_FMT_SCI formats scientific floats preserving exact 2-digit
C     exponents in [1e-98, 1e99) while using explicit 3-digit E±ddd
C     outside that band so extreme IEEE-754 exponents never drop 'E'.
C
      subroutine PAMERA_FMT_SCI(VAL,NDEC,S_OUT)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      real, intent(in) :: VAL
      integer, intent(in) :: NDEC
      character(len=*), intent(out) :: S_OUT
      real :: VUSE,AVAL
      logical :: TWO_DIG
      intrinsic ABS
C
      VUSE = 0.0
      if (ieee_is_finite(VAL)) then
        if (VAL .ne. 0.0) VUSE = VAL
      end if
      AVAL = ABS(VUSE)
      TWO_DIG = (VUSE .eq. 0.0 .or.
     &           (AVAL .ge. 1.0e-98 .and. AVAL .lt. 1.0e99))
      if (NDEC .eq. 14) then
        if (TWO_DIG) then
          write (S_OUT,'(1pe22.14)') VUSE
        else
          write (S_OUT,'(1pe23.14e3)') VUSE
        end if
      else if (NDEC .eq. 10) then
        if (TWO_DIG) then
          write (S_OUT,'(1pe18.10)') VUSE
        else
          write (S_OUT,'(1pe19.10e3)') VUSE
        end if
      else if (NDEC .eq. 8) then
        if (TWO_DIG) then
          write (S_OUT,'(1pe16.8)') VUSE
        else
          write (S_OUT,'(1pe17.8e3)') VUSE
        end if
      else if (NDEC .eq. 6) then
        if (TWO_DIG) then
          write (S_OUT,'(1pe14.6)') VUSE
        else
          write (S_OUT,'(1pe15.6e3)') VUSE
        end if
      else
        if (TWO_DIG) then
          write (S_OUT,'(1pe12.4)') VUSE
        else
          write (S_OUT,'(1pe13.4e3)') VUSE
        end if
      end if
      end subroutine pamera_fmt_sci
C
C     PAMERA_SAFE_GROWTH computes -sign(lambda)*sqrt(|lambda|/WALF)
C     across extreme IEEE-754 scales without overflow or underflow.
C
      real function PAMERA_SAFE_GROWTH(LAM_V,WALF_V)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      real, intent(in) :: LAM_V,WALF_V
      real :: SGN_L,LOG_R
      intrinsic ABS, HUGE, LOG, SIGN, SQRT, TINY
      PAMERA_SAFE_GROWTH = 0.0
      if (.not. ieee_is_finite(WALF_V) .or.
     &    .not. ieee_is_finite(LAM_V)) return
      if (WALF_V .ge. TINY(1.0) .and. ABS(LAM_V) .ge. TINY(1.0)) then
        SGN_L = SIGN(1.0,LAM_V)
        LOG_R = LOG(ABS(LAM_V)) - LOG(WALF_V)
        if (LOG_R .le. LOG(TINY(1.0)) + 2.0) then
          PAMERA_SAFE_GROWTH = 0.0
        else if (LOG_R .ge. LOG(HUGE(1.0)) - 2.0) then
          PAMERA_SAFE_GROWTH = -SGN_L * (SQRT(ABS(LAM_V)) /
     &                                   SQRT(WALF_V))
        else
          PAMERA_SAFE_GROWTH = -SGN_L * SQRT(ABS(LAM_V) / WALF_V)
        end if
      end if
      end function pamera_safe_growth
C
C     PAMERA_EMIT_CERT prints the single-line Sylvester certificate
C     (disjoint from the downstream parser regexes).
C
      subroutine PAMERA_EMIT_CERT(CERT_STATUS,LAM_VAL,DELTA_VAL,
     &                            NU_LO,NU_HI,NU_CEIL,NFACTS,WALL_S)
      use tpr_param, only: iunit_16, lscreen_trp
      implicit none
      character(len=*), intent(in) :: CERT_STATUS
      real, intent(in) :: LAM_VAL,DELTA_VAL,WALL_S
      integer, intent(in) :: NU_LO,NU_HI,NU_CEIL,NFACTS
      character(len=32) :: S_LAM,S_DEL,S_NULO,S_NUHI,S_NUCL,S_NF,S_WS
      external PAMERA_FMT_SCI
      intrinsic ADJUSTL, TRIM
C
      call PAMERA_FMT_SCI(LAM_VAL,10,S_LAM)
      call PAMERA_FMT_SCI(DELTA_VAL,6,S_DEL)
      write (S_NULO,'(i0)') NU_LO
      write (S_NUHI,'(i0)') NU_HI
      write (S_NUCL,'(i0)') NU_CEIL
      write (S_NF,'(i0)') NFACTS
      write (S_WS,'(f0.3)') WALL_S
      if (S_WS(1:1) .eq. '.') S_WS = '0' // TRIM(S_WS)
 1000 format (' PAMERA CERTIFICATE: STATUS=',a,' LAMBDA=',a,
     &        ' DELTA=',a,' NU(LAMBDA-DELTA)=',a,
     &        ' NU(LAMBDA+DELTA)=',a,' NU(SIGMA_CEIL)=',a,
     &        ' FACTORIZATIONS=',a,' WALL_S=',a)
      write (iunit_16,1000) TRIM(CERT_STATUS),TRIM(ADJUSTL(S_LAM)),
     &  TRIM(ADJUSTL(S_DEL)),TRIM(ADJUSTL(S_NULO)),
     &  TRIM(ADJUSTL(S_NUHI)),TRIM(ADJUSTL(S_NUCL)),
     &  TRIM(ADJUSTL(S_NF)),TRIM(ADJUSTL(S_WS))
      if (lscreen_trp) then
        write (6,1000) TRIM(CERT_STATUS),TRIM(ADJUSTL(S_LAM)),
     &    TRIM(ADJUSTL(S_DEL)),TRIM(ADJUSTL(S_NULO)),
     &    TRIM(ADJUSTL(S_NUHI)),TRIM(ADJUSTL(S_NUCL)),
     &    TRIM(ADJUSTL(S_NF)),TRIM(ADJUSTL(S_WS))
      end if
      end subroutine pamera_emit_cert
C
C     PAMERA_EMIT_SPECTRUM prints the certified spectrum-slicing table
C     for TERPS_SOLVER_MODE=certified_enum without matching §1 regexes.
C
      subroutine PAMERA_EMIT_SPECTRUM(N_ROOTS,MAX_K,NU_CEIL,ROOT_LAM,
     &                                ROOT_GRW,ROOT_MULT,ROOT_RELRES,
     &                                ROOT_LO,ROOT_HI,ROOT_TOPM,
     &                                ROOT_TOPN,ROOT_TOPSH,ROOT_PEAKS,
     &                                ROOT_FWHMC,ROOT_FWHMS)
      use tpr_param, only: iunit_16, lscreen_trp
      implicit none
      integer, intent(in) :: N_ROOTS,MAX_K,NU_CEIL
      integer, intent(in) :: ROOT_MULT(*),ROOT_TOPM(5,*),ROOT_TOPN(5,*)
      real, intent(in) :: ROOT_LAM(*),ROOT_GRW(*),ROOT_RELRES(*)
      real, intent(in) :: ROOT_LO(*),ROOT_HI(*),ROOT_TOPSH(5,*)
      real, intent(in) :: ROOT_PEAKS(*),ROOT_FWHMC(*),ROOT_FWHMS(*)
      integer :: IR
      character(len=32) :: S_NR,S_MK,S_NC,S_IDX,S_LAM,S_GRW,S_MUL
      character(len=32) :: S_REL,S_LO,S_HI,S_TM,S_TN,S_SH,S_PS
      character(len=32) :: S_FC,S_FS
      external PAMERA_FMT_SCI
      intrinsic ADJUSTL, TRIM
C
      write (S_NR,'(i0)') N_ROOTS
      write (S_MK,'(i0)') MAX_K
      write (S_NC,'(i0)') NU_CEIL
 1000 format (' PAMERA SPECTRUM TABLE: ROOTS_REPORTED=',a,
     &        ' MAX_ROOTS=',a,' NU(SIGMA_CEIL)=',a)
      write (iunit_16,1000) TRIM(ADJUSTL(S_NR)),TRIM(ADJUSTL(S_MK)),
     &                      TRIM(ADJUSTL(S_NC))
      if (lscreen_trp) then
        write (6,1000) TRIM(ADJUSTL(S_NR)),TRIM(ADJUSTL(S_MK)),
     &                 TRIM(ADJUSTL(S_NC))
      end if
C
 1010 format (' PAMERA_ROOT idx=',a,' lambda=',a,' growth=',a,
     &        ' mult=',a,' relresid=',a,' bracket_lo=',a,
     &        ' bracket_hi=',a,' top=(',a,',',a,') share=',a,
     &        ' peak_s=',a,' fwhm_c=',a,' fwhm_s=',a)
      do IR = 1,N_ROOTS
        write (S_IDX,'(i0)') IR
        call PAMERA_FMT_SCI(ROOT_LAM(IR),10,S_LAM)
        call PAMERA_FMT_SCI(ROOT_GRW(IR),8,S_GRW)
        write (S_MUL,'(i0)') ROOT_MULT(IR)
        call PAMERA_FMT_SCI(ROOT_RELRES(IR),4,S_REL)
        call PAMERA_FMT_SCI(ROOT_LO(IR),8,S_LO)
        call PAMERA_FMT_SCI(ROOT_HI(IR),8,S_HI)
        write (S_TM,'(i0)') ROOT_TOPM(1,IR)
        write (S_TN,'(i0)') ROOT_TOPN(1,IR)
        call PAMERA_FMT_SCI(ROOT_TOPSH(1,IR),6,S_SH)
        call PAMERA_FMT_SCI(ROOT_PEAKS(IR),6,S_PS)
        call PAMERA_FMT_SCI(ROOT_FWHMC(IR),6,S_FC)
        call PAMERA_FMT_SCI(ROOT_FWHMS(IR),6,S_FS)
        write (iunit_16,1010) TRIM(ADJUSTL(S_IDX)),
     &    TRIM(ADJUSTL(S_LAM)),TRIM(ADJUSTL(S_GRW)),
     &    TRIM(ADJUSTL(S_MUL)),TRIM(ADJUSTL(S_REL)),
     &    TRIM(ADJUSTL(S_LO)),TRIM(ADJUSTL(S_HI)),
     &    TRIM(ADJUSTL(S_TM)),TRIM(ADJUSTL(S_TN)),
     &    TRIM(ADJUSTL(S_SH)),TRIM(ADJUSTL(S_PS)),
     &    TRIM(ADJUSTL(S_FC)),TRIM(ADJUSTL(S_FS))
        if (lscreen_trp) then
          write (6,1010) TRIM(ADJUSTL(S_IDX)),
     &      TRIM(ADJUSTL(S_LAM)),TRIM(ADJUSTL(S_GRW)),
     &      TRIM(ADJUSTL(S_MUL)),TRIM(ADJUSTL(S_REL)),
     &      TRIM(ADJUSTL(S_LO)),TRIM(ADJUSTL(S_HI)),
     &      TRIM(ADJUSTL(S_TM)),TRIM(ADJUSTL(S_TN)),
     &      TRIM(ADJUSTL(S_SH)),TRIM(ADJUSTL(S_PS)),
     &      TRIM(ADJUSTL(S_FC)),TRIM(ADJUSTL(S_FS))
        end if
      end do
      end subroutine pamera_emit_spectrum
C
C     PAMERA_INTERP_WIDTH computes linear-interpolated radial width at
C     level FRAC * Y_PK around PEAK_I in both grid cells and s(0:NI).
C
      subroutine PAMERA_INTERP_WIDTH(Y_ABS,S_LOC,NI_EFF,PEAK_I,Y_PK,
     &                               FRAC,W_CELLS,W_S)
      implicit none
      integer, intent(in) :: NI_EFF,PEAK_I
      real, intent(in) :: Y_ABS(0:NI_EFF),S_LOC(0:NI_EFF),Y_PK,FRAC
      real, intent(out) :: W_CELLS,W_S
      integer :: I_L,I_R
      real :: THR,DEN,T_F,C_L,C_R,S_L,S_R
      intrinsic MAX, MIN, REAL
C
      W_CELLS = 0.0
      W_S = 0.0
      if (NI_EFF .le. 0 .or. Y_PK .le. 0.0) return
      THR = FRAC * Y_PK
C
      I_L = PEAK_I
      do while (I_L .gt. 0)
        if (Y_ABS(I_L) .lt. THR) exit
        I_L = I_L - 1
      end do
      if (Y_ABS(I_L) .ge. THR) then
        C_L = REAL(I_L)
        S_L = S_LOC(I_L)
      else
        DEN = Y_ABS(I_L + 1) - Y_ABS(I_L)
        if (DEN .gt. 0.0) then
          T_F = (THR - Y_ABS(I_L)) / DEN
        else
          T_F = 0.0
        end if
        T_F = MIN(MAX(T_F, 0.0), 1.0)
        C_L = REAL(I_L) + T_F
        S_L = S_LOC(I_L) + T_F * (S_LOC(I_L + 1) - S_LOC(I_L))
      end if
C
      I_R = PEAK_I
      do while (I_R .lt. NI_EFF)
        if (Y_ABS(I_R) .lt. THR) exit
        I_R = I_R + 1
      end do
      if (Y_ABS(I_R) .ge. THR) then
        C_R = REAL(I_R)
        S_R = S_LOC(I_R)
      else
        DEN = Y_ABS(I_R - 1) - Y_ABS(I_R)
        if (DEN .gt. 0.0) then
          T_F = (Y_ABS(I_R - 1) - THR) / DEN
        else
          T_F = 0.0
        end if
        T_F = MIN(MAX(T_F, 0.0), 1.0)
        C_R = REAL(I_R - 1) + T_F
        S_R = S_LOC(I_R - 1) + T_F * (S_LOC(I_R) - S_LOC(I_R - 1))
      end if
      W_CELLS = MAX(C_R - C_L, 0.0)
      W_S = MAX(S_R - S_L, 0.0)
      end subroutine pamera_interp_width
C
C     PAMERA_ANALYZE_MODE computes compact per-root mode diagnostics
C     from polished plasma displacement X(1:MD, 1:NI_EFF+1) with zero
C     extra matrix factorizations and full IEEE FPE safety.
C
      subroutine PAMERA_ANALYZE_MODE(X,MD,ND1,NI_EFF,S_LOC,M_LOC,N_LOC,
     &                               N_TOP,TOP_M,TOP_N,TOP_SH,PEAK_I,
     &                               PEAK_S,FWHM_C,FWHM_S,NODES_50,
     &                               W10_C,W10_S,I12_DOM,I12_ALL,
     &                               XI_DOM)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use tpr_param, only: tpr_allocation_failure
      implicit none
      integer, intent(in) :: MD,ND1,NI_EFF
      real, intent(in) :: X(MD,ND1),S_LOC(0:NI_EFF)
      integer, intent(in) :: M_LOC(MD),N_LOC(MD)
      integer, intent(out) :: N_TOP,TOP_M(5),TOP_N(5),PEAK_I,NODES_50
      real, intent(out) :: TOP_SH(5),PEAK_S,FWHM_C,FWHM_S,W10_C,W10_S
      real, intent(out) :: I12_DOM,I12_ALL,XI_DOM(0:NI_EFF)
      integer :: LC,K,I,IT,BEST_LC,DOM_LC,K_HI12,ISTAT
      logical :: USE_SCALE
      real :: MAX_X,AVAL,TOT_W,BEST_SH,Y_PK,E12_D,E12_A,V_SC
      logical, allocatable :: USED_LC(:)
      real, allocatable :: W_MODE(:),SH_MODE(:),Y_ABS(:)
      external PAMERA_INTERP_WIDTH
      intrinsic ABS, MAX, MIN, SIGN
C
      N_TOP = MIN(5, MAX(MD, 0))
      TOP_M = 0
      TOP_N = 0
      TOP_SH = 0.0
      PEAK_I = 0
      PEAK_S = S_LOC(0)
      FWHM_C = 0.0
      FWHM_S = 0.0
      NODES_50 = 0
      W10_C = 0.0
      W10_S = 0.0
      I12_DOM = 0.0
      I12_ALL = 0.0
      XI_DOM = 0.0
      if (MD .le. 0) return
      do IT = 1,N_TOP
        TOP_M(IT) = M_LOC(IT)
        TOP_N(IT) = N_LOC(IT)
      end do
C
      MAX_X = 0.0
      do K = 1,NI_EFF + 1
        do LC = 1,MD
          if (.not. ieee_is_finite(X(LC,K))) return
          AVAL = ABS(X(LC,K))
          if (AVAL .gt. MAX_X) MAX_X = AVAL
        end do
      end do
      if (MAX_X .le. 0.0) return
C
      allocate (W_MODE(MD),SH_MODE(MD),USED_LC(MD),
     &          Y_ABS(0:NI_EFF),stat=ISTAT)
      if (ISTAT .ne. 0) then
        call tpr_allocation_failure('PAMERA_ANALYZE_MODE',ISTAT)
        return
      end if
      W_MODE = 0.0
      SH_MODE = 0.0
      USED_LC = .false.
      USE_SCALE = (MAX_X .lt. 1.0e-140 .or. MAX_X .gt. 1.0e140)
C
      if (.not. USE_SCALE) then
        do K = 1,NI_EFF + 1
          do LC = 1,MD
            W_MODE(LC) = W_MODE(LC) + X(LC,K)**2
          end do
        end do
      else
        do K = 1,NI_EFF + 1
          do LC = 1,MD
            V_SC = X(LC,K) / MAX_X
            W_MODE(LC) = W_MODE(LC) + V_SC * V_SC
          end do
        end do
      end if
C
      TOT_W = 0.0
      do LC = 1,MD
        TOT_W = TOT_W + W_MODE(LC)
      end do
      if (TOT_W .le. 0.0) then
        deallocate (W_MODE,SH_MODE,USED_LC,Y_ABS)
        return
      end if
      do LC = 1,MD
        SH_MODE(LC) = W_MODE(LC) / TOT_W
      end do
C
      do IT = 1,N_TOP
        BEST_LC = 0
        BEST_SH = -1.0
        do LC = 1,MD
          if (.not. USED_LC(LC) .and. SH_MODE(LC) .gt. BEST_SH) then
            BEST_SH = SH_MODE(LC)
            BEST_LC = LC
          end if
        end do
        if (BEST_LC .le. 0) BEST_LC = IT
        USED_LC(BEST_LC) = .true.
        TOP_M(IT) = M_LOC(BEST_LC)
        TOP_N(IT) = N_LOC(BEST_LC)
        TOP_SH(IT) = SH_MODE(BEST_LC)
        if (IT .eq. 1) DOM_LC = BEST_LC
      end do
C
      Y_PK = -1.0
      PEAK_I = 0
      do I = 0,NI_EFF
        Y_ABS(I) = ABS(X(DOM_LC,I+1))
        if (Y_ABS(I) .gt. Y_PK) then
          Y_PK = Y_ABS(I)
          PEAK_I = I
        end if
      end do
      PEAK_S = S_LOC(PEAK_I)
C
      if (Y_PK .gt. 0.0) then
        do I = 0,NI_EFF
          XI_DOM(I) = X(DOM_LC,I+1) / Y_PK
          if (Y_ABS(I) .ge. 0.5 * Y_PK) NODES_50 = NODES_50 + 1
        end do
        XI_DOM(PEAK_I) = SIGN(1.0, X(DOM_LC,PEAK_I+1))
        call PAMERA_INTERP_WIDTH(Y_ABS,S_LOC,NI_EFF,PEAK_I,Y_PK,0.5,
     &                           FWHM_C,FWHM_S)
        call PAMERA_INTERP_WIDTH(Y_ABS,S_LOC,NI_EFF,PEAK_I,Y_PK,0.1,
     &                           W10_C,W10_S)
      end if
C
      if (NI_EFF .ge. 1) then
        K_HI12 = MIN(3, NI_EFF + 1)
        E12_D = 0.0
        E12_A = 0.0
        if (.not. USE_SCALE) then
          do K = 2,K_HI12
            E12_D = E12_D + X(DOM_LC,K)**2
            do LC = 1,MD
              E12_A = E12_A + X(LC,K)**2
            end do
          end do
        else
          do K = 2,K_HI12
            V_SC = X(DOM_LC,K) / MAX_X
            E12_D = E12_D + V_SC * V_SC
            do LC = 1,MD
              V_SC = X(LC,K) / MAX_X
              E12_A = E12_A + V_SC * V_SC
            end do
          end do
        end if
        if (W_MODE(DOM_LC) .gt. 0.0) then
          I12_DOM = 100.0 * (E12_D / W_MODE(DOM_LC))
        end if
        I12_ALL = 100.0 * (E12_A / TOT_W)
      end if
C
      deallocate (W_MODE,SH_MODE,USED_LC,Y_ABS)
      end subroutine pamera_analyze_mode
C
C     PAMERA_WRITE_JSON_ARRAY writes a 1D real array ARR(0:NI_EFF) as
C     indented RFC-8259 JSON elements (6 per line, no trailing comma).
C
      subroutine PAMERA_WRITE_JSON_ARRAY(U_JSON,ARR,NI_EFF,INDENT_STR,
     &                                   IO_OK)
      implicit none
      integer, intent(in) :: U_JSON,NI_EFF
      real, intent(in) :: ARR(0:NI_EFF)
      character(len=*), intent(in) :: INDENT_STR
      logical, intent(inout) :: IO_OK
      integer :: I0,I1,I,POS_B,LN_S,LN_IND,IOS
      character(len=32) :: S_NUM
      character(len=256) :: LBUF
      external PAMERA_FMT_SCI
      intrinsic ADJUSTL, LEN, LEN_TRIM, MIN
C
      if (.not. IO_OK) return
      LN_IND = LEN(INDENT_STR)
      do I0 = 0,NI_EFF,6
        I1 = MIN(I0 + 5, NI_EFF)
        LBUF = ' '
        if (LN_IND .gt. 0) LBUF(1:LN_IND) = INDENT_STR
        POS_B = LN_IND + 1
        do I = I0,I1
          call PAMERA_FMT_SCI(ARR(I),14,S_NUM)
          S_NUM = ADJUSTL(S_NUM)
          LN_S = LEN_TRIM(S_NUM)
          LBUF(POS_B:POS_B+LN_S-1) = S_NUM(1:LN_S)
          POS_B = POS_B + LN_S
          if (I .lt. NI_EFF) then
            if (I .lt. I1) then
              LBUF(POS_B:POS_B+1) = ', '
              POS_B = POS_B + 2
            else
              LBUF(POS_B:POS_B) = ','
              POS_B = POS_B + 1
            end if
          end if
        end do
        write (U_JSON,'(a)',iostat=IOS) LBUF(1:POS_B-1)
        if (IOS .ne. 0) then
          IO_OK = .false.
          return
        end if
      end do
      end subroutine pamera_write_json_array
C
C     PAMERA_WRITE_ENUM_JSON writes the RFC-8259 certified_enum summary
C     JSON to U_JSON, flushes, and closes the unit cleanly.
C
      subroutine PAMERA_WRITE_ENUM_JSON(U_JSON,SIG_CEIL_V,CEIL_GRW_V,
     &                                  WALF_V,NU_CEIL,MAX_K,N_ROOTS,
     &                                  NI_EFF,MD_V,NFACTS,WALL_S,
     &                                  S_LOC,ROOT_LAM,ROOT_GRW,
     &                                  ROOT_MULT,ROOT_NEGPOL,
     &                                  ROOT_PSHIFT,ROOT_RELRES,
     &                                  ROOT_LO,ROOT_HI,ROOT_CSTAT,
     &                                  ROOT_CDELTA,ROOT_NUMIN,
     &                                  ROOT_NUPLUS,ROOT_NTOP,
     &                                  ROOT_TOPM,ROOT_TOPN,ROOT_TOPSH,
     &                                  ROOT_PEAKI,ROOT_PEAKS,
     &                                  ROOT_FWHMC,ROOT_FWHMS,ROOT_N50,
     &                                  ROOT_W10C,ROOT_W10S,ROOT_I12D,
     &                                  ROOT_I12A,ROOT_XIDOM,IO_OK)
      implicit none
      integer, intent(in) :: U_JSON,NU_CEIL,MAX_K,N_ROOTS,NI_EFF,MD_V
      integer, intent(in) :: NFACTS
      real, intent(in) :: SIG_CEIL_V,CEIL_GRW_V,WALF_V,WALL_S
      real, intent(in) :: S_LOC(0:NI_EFF)
      integer, intent(in) :: ROOT_MULT(*),ROOT_NEGPOL(*)
      integer, intent(in) :: ROOT_NUMIN(*),ROOT_NUPLUS(*),ROOT_NTOP(*)
      integer, intent(in) :: ROOT_TOPM(5,*),ROOT_TOPN(5,*)
      integer, intent(in) :: ROOT_PEAKI(*),ROOT_N50(*)
      character(len=*), intent(in) :: ROOT_CSTAT(*)
      real, intent(in) :: ROOT_LAM(*),ROOT_GRW(*),ROOT_PSHIFT(*)
      real, intent(in) :: ROOT_RELRES(*),ROOT_LO(*),ROOT_HI(*)
      real, intent(in) :: ROOT_CDELTA(*),ROOT_TOPSH(5,*)
      real, intent(in) :: ROOT_PEAKS(*),ROOT_FWHMC(*),ROOT_FWHMS(*)
      real, intent(in) :: ROOT_W10C(*),ROOT_W10S(*)
      real, intent(in) :: ROOT_I12D(*),ROOT_I12A(*)
      real, intent(in) :: ROOT_XIDOM(0:NI_EFF,*)
      logical, intent(out) :: IO_OK
      integer :: IR,IT,NT,IOS,IOS_F,IOS_C
      character(len=32) :: S_V,S_I1,S_I2,S_WS
      character(len=2) :: C_SEP
      external PAMERA_FMT_SCI, PAMERA_WRITE_JSON_ARRAY
      intrinsic ADJUSTL, MAX, MIN, TRIM
C
      IO_OK = .true.
      write (U_JSON,'(a)',iostat=IOS) '{'
      if (IOS .ne. 0) goto 900
      write (U_JSON,'(a)',iostat=IOS) '  "schema_version": 1,'
      if (IOS .ne. 0) goto 900
      write (U_JSON,'(a)',iostat=IOS)
     &  '  "solver_mode": "certified_enum",'
      if (IOS .ne. 0) goto 900
      call PAMERA_FMT_SCI(SIG_CEIL_V,14,S_V)
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "sigma_ceil": ',
     &  TRIM(ADJUSTL(S_V)),','
      if (IOS .ne. 0) goto 900
      call PAMERA_FMT_SCI(CEIL_GRW_V,14,S_V)
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "sigma_ceil_growth": ',
     &  TRIM(ADJUSTL(S_V)),','
      if (IOS .ne. 0) goto 900
      call PAMERA_FMT_SCI(WALF_V,14,S_V)
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "walf": ',
     &  TRIM(ADJUSTL(S_V)),','
      if (IOS .ne. 0) goto 900
      write (S_I1,'(i0)') NU_CEIL
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "nu_sigma_ceil": ',
     &  TRIM(ADJUSTL(S_I1)),','
      if (IOS .ne. 0) goto 900
      write (S_I1,'(i0)') MAX_K
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "max_roots": ',
     &  TRIM(ADJUSTL(S_I1)),','
      if (IOS .ne. 0) goto 900
      write (S_I1,'(i0)') N_ROOTS
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "roots_reported": ',
     &  TRIM(ADJUSTL(S_I1)),','
      if (IOS .ne. 0) goto 900
      write (S_I1,'(i0)') NI_EFF
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "ni": ',
     &  TRIM(ADJUSTL(S_I1)),','
      if (IOS .ne. 0) goto 900
      write (S_I1,'(i0)') MD_V
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "lmns": ',
     &  TRIM(ADJUSTL(S_I1)),','
      if (IOS .ne. 0) goto 900
      write (S_I1,'(i0)') NFACTS
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "factorizations": ',
     &  TRIM(ADJUSTL(S_I1)),','
      if (IOS .ne. 0) goto 900
      write (S_WS,'(f0.3)') MAX(WALL_S, 0.0)
      if (S_WS(1:1) .eq. '.') S_WS = '0' // TRIM(S_WS)
      write (U_JSON,'(a,a,a)',iostat=IOS) '  "wall_s": ',
     &  TRIM(ADJUSTL(S_WS)),','
      if (IOS .ne. 0) goto 900
      write (U_JSON,'(a)',iostat=IOS) '  "s": ['
      if (IOS .ne. 0) goto 900
      call PAMERA_WRITE_JSON_ARRAY(U_JSON,S_LOC,NI_EFF,'    ',IO_OK)
      if (.not. IO_OK) goto 900
      write (U_JSON,'(a)',iostat=IOS) '  ],'
      if (IOS .ne. 0) goto 900
C
      if (N_ROOTS .le. 0) then
        write (U_JSON,'(a)',iostat=IOS) '  "roots": []'
        if (IOS .ne. 0) goto 900
      else
        write (U_JSON,'(a)',iostat=IOS) '  "roots": ['
        if (IOS .ne. 0) goto 900
        do IR = 1,N_ROOTS
          write (U_JSON,'(a)',iostat=IOS) '    {'
          if (IOS .ne. 0) goto 900
          write (S_I1,'(i0)') IR
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "idx": ',
     &      TRIM(ADJUSTL(S_I1)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_LAM(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "lambda": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_GRW(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "growth": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          write (S_I1,'(i0)') ROOT_MULT(IR)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "mult": ',
     &      TRIM(ADJUSTL(S_I1)),','
          if (IOS .ne. 0) goto 900
          write (S_I1,'(i0)') ROOT_NEGPOL(IR)
          write (U_JSON,'(a,a,a)',iostat=IOS)
     &      '      "negeig_polish": ',TRIM(ADJUSTL(S_I1)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_PSHIFT(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS)
     &      '      "polish_shift": ',TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_RELRES(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "relresid": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_LO(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "bracket_lo": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_HI(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "bracket_hi": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          write (U_JSON,'(a,a,a)',iostat=IOS)
     &      '      "cert_status": "',TRIM(ROOT_CSTAT(IR)),'",'
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_CDELTA(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "cert_delta": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          write (S_I1,'(i0)') ROOT_NUMIN(IR)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "nu_minus": ',
     &      TRIM(ADJUSTL(S_I1)),','
          if (IOS .ne. 0) goto 900
          write (S_I1,'(i0)') ROOT_NUPLUS(IR)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "nu_plus": ',
     &      TRIM(ADJUSTL(S_I1)),','
          if (IOS .ne. 0) goto 900
          write (S_I1,'(i0)') ROOT_PEAKI(IR)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "peak_i": ',
     &      TRIM(ADJUSTL(S_I1)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_PEAKS(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "peak_s": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_FWHMC(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "fwhm_cells": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_FWHMS(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "fwhm_s": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          write (S_I1,'(i0)') ROOT_N50(IR)
          write (U_JSON,'(a,a,a)',iostat=IOS)
     &      '      "nodes_ge_50pct": ',TRIM(ADJUSTL(S_I1)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_W10C(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "w10_cells": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_W10S(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "w10_s": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_I12D(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "i12_dom_pct": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          call PAMERA_FMT_SCI(ROOT_I12A(IR),14,S_V)
          write (U_JSON,'(a,a,a)',iostat=IOS) '      "i12_all_pct": ',
     &      TRIM(ADJUSTL(S_V)),','
          if (IOS .ne. 0) goto 900
          NT = MIN(MAX(ROOT_NTOP(IR), 0), 5)
          if (NT .le. 0) then
            write (U_JSON,'(a)',iostat=IOS) '      "top5": [],'
            if (IOS .ne. 0) goto 900
          else
            write (U_JSON,'(a)',iostat=IOS) '      "top5": ['
            if (IOS .ne. 0) goto 900
            do IT = 1,NT
              write (S_I1,'(i0)') ROOT_TOPM(IT,IR)
              write (S_I2,'(i0)') ROOT_TOPN(IT,IR)
              call PAMERA_FMT_SCI(ROOT_TOPSH(IT,IR),14,S_V)
              C_SEP = ','
              if (IT .eq. NT) C_SEP = ' '
              write (U_JSON,'(a,a,a,a,a,a,a)',iostat=IOS)
     &          '        {"m": ',TRIM(ADJUSTL(S_I1)),', "n": ',
     &          TRIM(ADJUSTL(S_I2)),', "share": ',
     &          TRIM(ADJUSTL(S_V)),'}' // TRIM(C_SEP)
              if (IOS .ne. 0) goto 900
            end do
            write (U_JSON,'(a)',iostat=IOS) '      ],'
            if (IOS .ne. 0) goto 900
          end if
          write (U_JSON,'(a)',iostat=IOS) '      "xi_dom": ['
          if (IOS .ne. 0) goto 900
          call PAMERA_WRITE_JSON_ARRAY(U_JSON,ROOT_XIDOM(0,IR),NI_EFF,
     &                                 '        ',IO_OK)
          if (.not. IO_OK) goto 900
          write (U_JSON,'(a)',iostat=IOS) '      ]'
          if (IOS .ne. 0) goto 900
          if (IR .lt. N_ROOTS) then
            write (U_JSON,'(a)',iostat=IOS) '    },'
          else
            write (U_JSON,'(a)',iostat=IOS) '    }'
          end if
          if (IOS .ne. 0) goto 900
        end do
        write (U_JSON,'(a)',iostat=IOS) '  ]'
        if (IOS .ne. 0) goto 900
      end if
      write (U_JSON,'(a)',iostat=IOS) '}'
      if (IOS .ne. 0) goto 900
      flush (U_JSON,iostat=IOS_F)
      close (U_JSON,status='keep',iostat=IOS_C)
      if (IOS_F .ne. 0 .or. IOS_C .ne. 0) IO_OK = .false.
      return
  900 continue
      IO_OK = .false.
      close (U_JSON,status='delete',iostat=IOS_C)
      end subroutine pamera_write_enum_json
C
C     PAMERA_SAFE_MID computes geometric/arithmetic bracket midpoints
C     without overflow or underflow across all normal IEEE-754 scales.
C
      real function PAMERA_SAFE_MID(A_LO,B_HI)
      implicit none
      real, intent(in) :: A_LO,B_HI
      real :: ABS_A,ABS_B
      intrinsic ABS, HUGE, SQRT
      if (A_LO .lt. 0.0 .and. B_HI .lt. 0.0) then
        ABS_A = ABS(A_LO)
        ABS_B = ABS(B_HI)
        if (ABS_B .le. 0.25 * HUGE(1.0)) then
          if (ABS_A .gt. 4.0 * ABS_B) then
            PAMERA_SAFE_MID = -SQRT(ABS_A) * SQRT(ABS_B)
            return
          end if
        else if (0.25 * ABS_A .gt. ABS_B) then
          PAMERA_SAFE_MID = -SQRT(ABS_A) * SQRT(ABS_B)
          return
        end if
      end if
      PAMERA_SAFE_MID = 0.5 * A_LO + 0.5 * B_HI
      end function pamera_safe_mid
C
C     PAMERA_SAFE_ALNORM computes AL0 +/- 1/XNORM without overflow when
C     XNORM is subnormal or |AL0| is near HUGE.
C
      real function PAMERA_SAFE_ALNORM(AL0_V,ALAM_V,XNORM_V)
      implicit none
      real, intent(in) :: AL0_V,ALAM_V,XNORM_V
      real :: ZAL
      intrinsic ABS, HUGE, TINY
      if (XNORM_V .gt. 2.0 * TINY(1.0) .and.
     &    ABS(AL0_V) .lt. 0.25 * HUGE(1.0)) then
        ZAL = 1.0 / XNORM_V
        if (ZAL .lt. 0.25 * HUGE(1.0)) then
          PAMERA_SAFE_ALNORM = AL0_V + ZAL
          if (ALAM_V .lt. AL0_V) PAMERA_SAFE_ALNORM = AL0_V - ZAL
          return
        end if
      end if
      PAMERA_SAFE_ALNORM = ALAM_V
      end function pamera_safe_alnorm
C
C     PAMERA_SAFE_DELTA computes the additive two-sided certificate
C     half-width max(1e-4*|ALAM|, 10*|ALAM|*RELRESID, floor) safely
C     across extreme scales (preserving exact 1e-12 floor for normal
C     ceilings |SIG_CEIL| >= 1e-11, scaling below, capping near HUGE).
C
      real function PAMERA_SAFE_DELTA(ALAM_V,RELRES_V,SIG_CEIL_V)
      implicit none
      real, intent(in) :: ALAM_V,RELRES_V,SIG_CEIL_V
      real :: ABS_L,REL_CLAMP,TERM_R,FLOOR_D
      intrinsic ABS, HUGE, MAX, MIN, TINY
      ABS_L = ABS(ALAM_V)
      if (ABS_L .gt. 0.05 * HUGE(1.0)) then
        PAMERA_SAFE_DELTA = MIN(0.01 * ABS_L,
     &                          MAX(0.0, 0.98 * HUGE(1.0) - ABS_L))
        return
      end if
      REL_CLAMP = MIN(MAX(RELRES_V, 0.0), 1.0)
      TERM_R = 10.0 * (REL_CLAMP * ABS_L)
      if (ABS(SIG_CEIL_V) .ge. 1.0e-11) then
        FLOOR_D = 1.0e-12
      else
        FLOOR_D = MAX(0.01 * ABS(SIG_CEIL_V), 100.0 * TINY(1.0))
      end if
      PAMERA_SAFE_DELTA = MAX(1.0e-4 * ABS_L, TERM_R, FLOOR_D)
      end function pamera_safe_delta
C
C     PAMERA_CERTIFIED implements TERPS_SOLVER_MODE=certified_min (1)
C     and certified_enum (2):
C       1. Ceiling check at SIGMA_CEIL (< 0): if NU(SIGMA_CEIL) == 0,
C          polishes from SIGMA_CEIL and emits CERTIFIED_STABLE_ABOVE_
C          CEILING (even before OUTINERTIA + failure text on stall).
C       2. Downward quadrupling + Sylvester inertia bisection + lower
C          bound polish (restoring sig_lo NEGEIG==0 factor) + additive
C          two-sided certificate NU(ALAM-delta)==0 & NU(ALAM+delta)>=1.
C       3. In certified_enum, slices [sig_lo_global, SIGMA_CEIL] in
C          ascending order up to ENUM_MAX_ROOTS roots/clusters, emits
C          PAMERA SPECTRUM TABLE:, and publishes root #1 via OUTPUT.
C
      subroutine PAMERA_CERTIFIED(SOLVER_MODE,SIGMA_CEIL,CEIL_GROWTH,
     &                            ENUM_MAX_ROOTS,ENUM_JSON_PATH,
     &                            B,C,D,E,G,BB,BC,BD,BE,BG,
     &                            BI,CI,DI,EI,GI,IPIV_D,IPIV_B,
     &                            DX,DY,R,RY,ALAM,ALNORM,RNORM,XNORM,
     &                            X,Y,XOLD,YOLD,MD,ND,ND1,MDY,NI_RHS)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use iso_fortran_env, only: int64
      use AUXINT
      use COMPAM
      use PHYSEQ, only: WALF
      use RADFCT, only: S_RADFCT => s
      use TRIGGS, only: MS_TRIG => MS, NS_TRIG => NS
      use tpr_param, only: iunit_16, lrun_error, lscreen_trp,
     &                     tpr_allocation_failure, tpr_input_error
      implicit none
      integer, intent(in) :: SOLVER_MODE,ENUM_MAX_ROOTS
      real, intent(in) :: SIGMA_CEIL,CEIL_GROWTH
      character(len=*), intent(in) :: ENUM_JSON_PATH
      integer :: MD,ND,ND1,MDY,NI_RHS
      integer :: IPIV_D(MDY,ND),IPIV_B(MD,ND1)
      real :: B(MD,MD,ND1),C(MD,MD,ND),D(MDY,MDY,ND),
     &        E(MD,MDY,ND),G(MDY,MD,ND),
     &        BB(MD,MD,NI_RHS+1),BC(MD,MD,NI_RHS),BD(MDY,MDY,NI_RHS),
     &        BE(MD,MDY,NI_RHS),BG(MDY,MD,NI_RHS),
     &        BI(MD,MD,ND1),CI(MD,MD,ND),DI(MDY,MDY,ND),
     &        EI(MD,MDY,ND),GI(MDY,MD,ND),
     &        DX(MD,ND1),DY(MDY,ND),R(MD,ND1),RY(MDY,ND),
     &        ALAM,ALNORM,RNORM,XNORM,
     &        X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND)
C
      integer, parameter :: STACK_CAP = 1024
      integer, parameter :: MAX_EXPAND = 25
      integer, parameter :: MAX_BISECT = 40
      integer(int64) :: CLK_START,CLK_END,CLK_RATE
      integer :: TOTAL_FACTS,IK,ITER_B,N_EXPAND,ATTEMPT,N_REFINE
      integer :: NNEG_CEIL,NXP_CEIL,NYP_CEIL
      integer :: NNEG_LO,NXP_LO,NYP_LO,NNEG_HI_1
      integer :: NXP_LO_1,NYP_LO_1,NNEG_MID,NXP_MID,NYP_MID
      integer :: NNEG_TRIAL,NXP_TRIAL,NYP_TRIAL,NNEG_TMP
      integer :: NNEG_CERT_LO,NNEG_CERT_HI,NXP_TMP,NYP_TMP
      integer :: STACK_TOP,N_ROOTS,NU_A,NU_B,MULT_CUR,NU_MID,NU_CLAMP
      integer :: MAX_POLISH_IT,NIT_1,ISTAT,NI_EFF,U_JSON,IOS_JSON,IG,LC
      logical :: FACT_OK,NORM_OK,ITER_CONVERGED,RESIDUAL_OK
      logical :: SEED_PRINTED,IS_TIGHT,IS_ISO,GOT_CLEAN
      logical :: JSON_OPEN,JSON_SAVED,JSON_OK,S_OK
      real :: AL0_ORIG,SIG_CEIL_USED,SIG_LO_GLOB,SIG_LO_USED
      real :: SIG_LO_1,SIG_HI_1,SIG_MID,SIG_MID_USED
      real :: SIG_TRIAL,SIG_TRIAL_USED,DELTA_CERT
      real :: SIG_CERT_LO,SIG_CERT_HI,SIG_CERT_LO_U,SIG_CERT_HI_U
      real :: TOL_TIGHT,TOL_ISO,GAP_PREV,PREV_HI,A_CUR,B_CUR
      real :: MID_CUR,MID_USED,A_USED,BRK_PAD,WALL_S,WALF_SAFE
      real :: ALAM_1,XNORM_1,RNORM_1,RELRESID_1,RELGATE_1
      real :: RELRESID,RELGATE,CEIL_STEP10
      real :: PAMERA_SAFE_ALNORM,PAMERA_SAFE_DELTA,PAMERA_SAFE_GROWTH
      real :: PAMERA_SAFE_MID
      integer :: DUM_TM(5,1),DUM_TN(5,1)
      real :: DUM_SH(5,1)
      integer, allocatable :: STK_NUA(:),STK_NUB(:),ROOT_MULT(:)
      integer, allocatable :: ROOT_NEGPOL(:),ROOT_NUMIN(:)
      integer, allocatable :: ROOT_NUPLUS(:)
      integer, allocatable :: ROOT_NTOP(:),ROOT_PEAKI(:),ROOT_N50(:)
      integer, allocatable :: ROOT_TOPM(:,:),ROOT_TOPN(:,:)
      integer, allocatable :: M_MODE_LOC(:),N_MODE_LOC(:)
      character(len=32), allocatable :: ROOT_CSTAT(:)
      real, allocatable :: STK_A(:),STK_B(:)
      real, allocatable :: ROOT_LAM(:),ROOT_GRW(:),ROOT_PSHIFT(:)
      real, allocatable :: ROOT_RELRES(:),ROOT_LO(:),ROOT_HI(:)
      real, allocatable :: ROOT_CDELTA(:),ROOT_PEAKS(:)
      real, allocatable :: ROOT_FWHMC(:),ROOT_FWHMS(:)
      real, allocatable :: ROOT_W10C(:),ROOT_W10S(:)
      real, allocatable :: ROOT_I12D(:),ROOT_I12A(:)
      real, allocatable :: ROOT_TOPSH(:,:),ROOT_XIDOM(:,:)
      real, allocatable :: S_GRID_LOC(:)
      real, allocatable :: X_ROOT1(:,:),Y_ROOT1(:,:)
      external EIGEN, EIGRESID_SYM, EVAL_INERTIA_SAFE, INITX0_CORE,
     &         OUTINERTIA, OUTPUT, OUTRESIDUAL, PAMERA_ANALYZE_MODE,
     &         PAMERA_EMIT_CERT, PAMERA_EMIT_SPECTRUM,
     &         PAMERA_SAFE_ALNORM, PAMERA_SAFE_DELTA,
     &         PAMERA_SAFE_GROWTH, PAMERA_SAFE_MID,
     &         PAMERA_WRITE_ENUM_JSON, REDX, REDY, SOLVEX, SOLVEY,
     &         STPFWD_CORE, UBXRHS
      intrinsic ABS, ALLOCATED, HUGE, LBOUND, MAX, MIN, MOD, REAL, SQRT,
     &          TINY, TRIM, UBOUND
C
      call system_clock(count=CLK_START,count_rate=CLK_RATE)
      TOTAL_FACTS = 0
      SEED_PRINTED = .false.
      AL0_ORIG = AL0
      RELRESID = 0.0
      RELGATE = 0.0
      STACK_TOP = 0
      N_ROOTS = 0
      NI_EFF = MIN(MAX(NI_RHS, 0), MAX(ND, 0))
      U_JSON = -1
      JSON_OPEN = .false.
      JSON_SAVED = .false.
      WALF_SAFE = 0.0
      if (ieee_is_finite(WALF)) WALF_SAFE = WALF
      DUM_TM = 0
      DUM_TN = 0
      DUM_SH = 0.0
C
      if (SOLVER_MODE .eq. 2) then
        open (newunit=U_JSON,file=TRIM(ENUM_JSON_PATH),
     &        status='replace',action='write',form='formatted',
     &        iostat=IOS_JSON)
        if (IOS_JSON .ne. 0) then
          call tpr_input_error(
     &      'cannot open certified_enum JSON summary path')
          return
        end if
        JSON_OPEN = .true.
C
        allocate (STK_A(STACK_CAP),STK_B(STACK_CAP),
     &            STK_NUA(STACK_CAP),STK_NUB(STACK_CAP),
     &            ROOT_LAM(ENUM_MAX_ROOTS),ROOT_GRW(ENUM_MAX_ROOTS),
     &            ROOT_MULT(ENUM_MAX_ROOTS),ROOT_NEGPOL(ENUM_MAX_ROOTS),
     &            ROOT_PSHIFT(ENUM_MAX_ROOTS),
     &            ROOT_RELRES(ENUM_MAX_ROOTS),ROOT_LO(ENUM_MAX_ROOTS),
     &            ROOT_HI(ENUM_MAX_ROOTS),ROOT_CSTAT(ENUM_MAX_ROOTS),
     &            ROOT_CDELTA(ENUM_MAX_ROOTS),
     &            ROOT_NUMIN(ENUM_MAX_ROOTS),
     &            ROOT_NUPLUS(ENUM_MAX_ROOTS),
     &            ROOT_NTOP(ENUM_MAX_ROOTS),
     &            ROOT_TOPM(5,ENUM_MAX_ROOTS),
     &            ROOT_TOPN(5,ENUM_MAX_ROOTS),
     &            ROOT_TOPSH(5,ENUM_MAX_ROOTS),
     &            ROOT_PEAKI(ENUM_MAX_ROOTS),
     &            ROOT_PEAKS(ENUM_MAX_ROOTS),
     &            ROOT_FWHMC(ENUM_MAX_ROOTS),
     &            ROOT_FWHMS(ENUM_MAX_ROOTS),
     &            ROOT_N50(ENUM_MAX_ROOTS),ROOT_W10C(ENUM_MAX_ROOTS),
     &            ROOT_W10S(ENUM_MAX_ROOTS),ROOT_I12D(ENUM_MAX_ROOTS),
     &            ROOT_I12A(ENUM_MAX_ROOTS),
     &            ROOT_XIDOM(0:NI_EFF,ENUM_MAX_ROOTS),
     &            S_GRID_LOC(0:NI_EFF),
     &            M_MODE_LOC(MAX(MD,1)),N_MODE_LOC(MAX(MD,1)),
     &            X_ROOT1(MD,ND1),Y_ROOT1(MDY,ND),stat=ISTAT)
        if (ISTAT .ne. 0) then
          close (U_JSON,status='delete',iostat=IOS_JSON)
          JSON_OPEN = .false.
          call tpr_allocation_failure('PAMERA_CERTIFIED ENUM WORK',
     &                                ISTAT)
          return
        end if
        STK_A = 0.0
        STK_B = 0.0
        STK_NUA = 0
        STK_NUB = 0
        ROOT_LAM = 0.0
        ROOT_GRW = 0.0
        ROOT_MULT = 0
        ROOT_NEGPOL = 0
        ROOT_PSHIFT = 0.0
        ROOT_RELRES = 0.0
        ROOT_LO = 0.0
        ROOT_HI = 0.0
        ROOT_CSTAT = 'CERTIFIED_BRACKET'
        ROOT_CDELTA = 0.0
        ROOT_NUMIN = 0
        ROOT_NUPLUS = 0
        ROOT_NTOP = 0
        ROOT_TOPM = 0
        ROOT_TOPN = 0
        ROOT_TOPSH = 0.0
        ROOT_PEAKI = 0
        ROOT_PEAKS = 0.0
        ROOT_FWHMC = 0.0
        ROOT_FWHMS = 0.0
        ROOT_N50 = 0
        ROOT_W10C = 0.0
        ROOT_W10S = 0.0
        ROOT_I12D = 0.0
        ROOT_I12A = 0.0
        ROOT_XIDOM = 0.0
        X_ROOT1 = 0.0
        Y_ROOT1 = 0.0
C
        S_OK = .false.
        if (ALLOCATED(S_RADFCT)) then
          if (LBOUND(S_RADFCT,1) .eq. 0 .and.
     &        UBOUND(S_RADFCT,1) .eq. ND) then
            S_OK = .true.
            do IG = 0,NI_EFF
              if (.not. ieee_is_finite(S_RADFCT(IG))) S_OK = .false.
            end do
          end if
        end if
        if (S_OK) then
          do IG = 0,NI_EFF
            S_GRID_LOC(IG) = S_RADFCT(IG)
          end do
        else
          do IG = 0,NI_EFF
            S_GRID_LOC(IG) = REAL(IG) / REAL(MAX(NI_EFF, 1))
          end do
        end if
C
        if (ALLOCATED(MS_TRIG) .and. ALLOCATED(NS_TRIG) .and.
     &      MD .ge. 1) then
          if (LBOUND(MS_TRIG,1) .eq. 1 .and.
     &        UBOUND(MS_TRIG,1) .eq. MD .and.
     &        LBOUND(NS_TRIG,1) .eq. 1 .and.
     &        UBOUND(NS_TRIG,1) .eq. MD) then
            do LC = 1,MD
              M_MODE_LOC(LC) = MS_TRIG(LC)
              N_MODE_LOC(LC) = NS_TRIG(LC)
            end do
          else
            do LC = 1,MD
              M_MODE_LOC(LC) = LC
              N_MODE_LOC(LC) = 0
            end do
          end if
        else
          do LC = 1,MAX(MD,1)
            M_MODE_LOC(LC) = LC
            N_MODE_LOC(LC) = 0
          end do
        end if
      end if
C
C     Stage 1: Check Sylvester inertia at SIGMA_CEIL (< 0) first.
C
      call EVAL_INERTIA_SAFE(SIGMA_CEIL,SIG_CEIL_USED,NNEG_CEIL,
     &                       NXP_CEIL,NYP_CEIL,TOTAL_FACTS,FACT_OK,
     &                       B,C,D,E,G,BI,CI,DI,EI,GI,
     &                       BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                       MD,ND,ND1,MDY,NI_RHS)
      if (.not. FACT_OK) goto 999
C
      if (NNEG_CEIL .eq. 0) then
        if (SOLVER_MODE .eq. 2) then
          call PAMERA_EMIT_SPECTRUM(0,ENUM_MAX_ROOTS,0,
     &                               (/0.0/),(/0.0/),(/0/),(/0.0/),
     &                               (/0.0/),(/0.0/),DUM_TM,DUM_TN,
     &                               DUM_SH,(/0.0/),(/0.0/),(/0.0/))
        end if
        call INITX0_CORE(X,Y,XOLD,YOLD,MD,ND,ND1,MDY,.true.)
        SEED_PRINTED = .true.
        ITER_CONVERGED = .false.
        do IK = 1,NITMAX
          NIT = IK
          call UBXRHS(BB,BC,BD,BE,BG,DX,DY,X,Y,MD,ND,ND1,MDY,NI_RHS)
          call REDY(D,E,G,IPIV_D,DX,DY,MD,ND,ND1,MDY)
          call REDX(B,C,IPIV_B,DX,MD,ND,ND1)
          call SOLVEX(B,C,IPIV_B,DX,X,MD,ND,ND1)
          call SOLVEY(D,E,G,IPIV_D,DY,X,Y,MD,ND,ND1,MDY)
          call STPFWD_CORE(XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY,NORM_OK)
          if (.not. NORM_OK) then
            call system_clock(count=CLK_END)
            WALL_S = 0.0
            if (CLK_RATE .gt. 0_int64 .and. CLK_END .ge. CLK_START)
     &        WALL_S = REAL(CLK_END - CLK_START) / REAL(CLK_RATE)
            if (SOLVER_MODE .eq. 2 .and. JSON_OPEN) then
              call PAMERA_WRITE_ENUM_JSON(U_JSON,SIG_CEIL_USED,
     &          CEIL_GROWTH,WALF_SAFE,0,ENUM_MAX_ROOTS,0,NI_EFF,MD,
     &          TOTAL_FACTS,WALL_S,S_GRID_LOC,ROOT_LAM,ROOT_GRW,
     &          ROOT_MULT,ROOT_NEGPOL,ROOT_PSHIFT,ROOT_RELRES,ROOT_LO,
     &          ROOT_HI,ROOT_CSTAT,ROOT_CDELTA,ROOT_NUMIN,ROOT_NUPLUS,
     &          ROOT_NTOP,ROOT_TOPM,ROOT_TOPN,ROOT_TOPSH,ROOT_PEAKI,
     &          ROOT_PEAKS,ROOT_FWHMC,ROOT_FWHMS,ROOT_N50,ROOT_W10C,
     &          ROOT_W10S,ROOT_I12D,ROOT_I12A,ROOT_XIDOM,JSON_OK)
              JSON_SAVED = .true.
              JSON_OPEN = .false.
              if (.not. JSON_OK) then
                call tpr_input_error(
     &            'failed writing certified_enum JSON summary')
              end if
            end if
            call PAMERA_EMIT_CERT('CERTIFIED_STABLE_ABOVE_CEILING',
     &                            SIG_CEIL_USED,0.0,0,0,0,TOTAL_FACTS,
     &                            WALL_S)
            AL0 = SIG_CEIL_USED
            NEGEIG = 0
            NXPNEG = NXP_CEIL
            NYPNEG = NYP_CEIL
            call OUTINERTIA
            if (lscreen_trp) then
              write (6,*) ' PAMERA STPFWD: INVALID EIGENVECTOR NORM =',
     &                    XNORM
            end if
            write (iunit_16,*) ' PAMERA STPFWD: INVALID NORM =',XNORM
            lrun_error = .true.
            goto 999
          end if
          if (NXCOMP + NYCOMP .eq. 0) then
            ITER_CONVERGED = .true.
            exit
          end if
        end do
C
        if (.not. ITER_CONVERGED) then
          call system_clock(count=CLK_END)
          WALL_S = 0.0
          if (CLK_RATE .gt. 0_int64 .and. CLK_END .ge. CLK_START)
     &      WALL_S = REAL(CLK_END - CLK_START) / REAL(CLK_RATE)
          if (SOLVER_MODE .eq. 2 .and. JSON_OPEN) then
            call PAMERA_WRITE_ENUM_JSON(U_JSON,SIG_CEIL_USED,
     &        CEIL_GROWTH,WALF_SAFE,0,ENUM_MAX_ROOTS,0,NI_EFF,MD,
     &        TOTAL_FACTS,WALL_S,S_GRID_LOC,ROOT_LAM,ROOT_GRW,
     &        ROOT_MULT,ROOT_NEGPOL,ROOT_PSHIFT,ROOT_RELRES,ROOT_LO,
     &        ROOT_HI,ROOT_CSTAT,ROOT_CDELTA,ROOT_NUMIN,ROOT_NUPLUS,
     &        ROOT_NTOP,ROOT_TOPM,ROOT_TOPN,ROOT_TOPSH,ROOT_PEAKI,
     &        ROOT_PEAKS,ROOT_FWHMC,ROOT_FWHMS,ROOT_N50,ROOT_W10C,
     &        ROOT_W10S,ROOT_I12D,ROOT_I12A,ROOT_XIDOM,JSON_OK)
            JSON_SAVED = .true.
            JSON_OPEN = .false.
            if (.not. JSON_OK) then
              call tpr_input_error(
     &          'failed writing certified_enum JSON summary')
            end if
          end if
          call PAMERA_EMIT_CERT('CERTIFIED_STABLE_ABOVE_CEILING',
     &                          SIG_CEIL_USED,0.0,0,0,0,TOTAL_FACTS,
     &                          WALL_S)
          AL0 = SIG_CEIL_USED
          NEGEIG = 0
          NXPNEG = NXP_CEIL
          NYPNEG = NYP_CEIL
          call OUTINERTIA
          if (lscreen_trp) then
            write (6,*) ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
            write (6,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',NIT,
     &                  NXCOMP+NYCOMP
          end if
          write (iunit_16,*)
     &      ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
          write (iunit_16,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',
     &                       NIT,NXCOMP+NYCOMP
          lrun_error = .true.
          goto 999
        end if
C
        call EIGEN(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,R,RY,ALAM,ALNORM,XNORM,
     &             X,Y,MD,ND,ND1,MDY,NI_RHS)
        call EIGRESID_SYM(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,ALAM,X,Y,R,RY,
     &                    RNORM,RELRESID,RELGATE,RESIDUAL_OK,MD,ND,ND1,
     &                    MDY,NI_RHS)
        if (.not. RESIDUAL_OK) then
          call system_clock(count=CLK_END)
          WALL_S = 0.0
          if (CLK_RATE .gt. 0_int64 .and. CLK_END .ge. CLK_START)
     &      WALL_S = REAL(CLK_END - CLK_START) / REAL(CLK_RATE)
          if (SOLVER_MODE .eq. 2 .and. JSON_OPEN) then
            call PAMERA_WRITE_ENUM_JSON(U_JSON,SIG_CEIL_USED,
     &        CEIL_GROWTH,WALF_SAFE,0,ENUM_MAX_ROOTS,0,NI_EFF,MD,
     &        TOTAL_FACTS,WALL_S,S_GRID_LOC,ROOT_LAM,ROOT_GRW,
     &        ROOT_MULT,ROOT_NEGPOL,ROOT_PSHIFT,ROOT_RELRES,ROOT_LO,
     &        ROOT_HI,ROOT_CSTAT,ROOT_CDELTA,ROOT_NUMIN,ROOT_NUPLUS,
     &        ROOT_NTOP,ROOT_TOPM,ROOT_TOPN,ROOT_TOPSH,ROOT_PEAKI,
     &        ROOT_PEAKS,ROOT_FWHMC,ROOT_FWHMS,ROOT_N50,ROOT_W10C,
     &        ROOT_W10S,ROOT_I12D,ROOT_I12A,ROOT_XIDOM,JSON_OK)
            JSON_SAVED = .true.
            JSON_OPEN = .false.
            if (.not. JSON_OK) then
              call tpr_input_error(
     &          'failed writing certified_enum JSON summary')
            end if
          end if
          call PAMERA_EMIT_CERT('CERTIFIED_STABLE_ABOVE_CEILING',
     &                          SIG_CEIL_USED,0.0,0,0,0,TOTAL_FACTS,
     &                          WALL_S)
          AL0 = SIG_CEIL_USED
          NEGEIG = 0
          NXPNEG = NXP_CEIL
          NYPNEG = NYP_CEIL
          call OUTINERTIA
          call OUTRESIDUAL(RNORM,RELRESID,RELGATE,.false.)
          lrun_error = .true.
          goto 999
        end if
C
        DELTA_CERT = PAMERA_SAFE_DELTA(ALAM,RELRESID,SIG_CEIL_USED)
        SIG_CERT_LO = ALAM - DELTA_CERT
        SIG_CERT_HI = ALAM + DELTA_CERT
        if (SIG_CERT_LO .le. SIG_CEIL_USED) then
          NNEG_CERT_LO = 0
        else
          call EVAL_INERTIA_SAFE(SIG_CERT_LO,SIG_CERT_LO_U,NNEG_CERT_LO,
     &                           NXP_TMP,NYP_TMP,TOTAL_FACTS,FACT_OK,
     &                           B,C,D,E,G,BI,CI,DI,EI,GI,
     &                           BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                           MD,ND,ND1,MDY,NI_RHS)
          if (.not. FACT_OK) goto 999
        end if
        call EVAL_INERTIA_SAFE(SIG_CERT_HI,SIG_CERT_HI_U,NNEG_CERT_HI,
     &                         NXP_TMP,NYP_TMP,TOTAL_FACTS,FACT_OK,
     &                         B,C,D,E,G,BI,CI,DI,EI,GI,
     &                         BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                         MD,ND,ND1,MDY,NI_RHS)
        if (.not. FACT_OK) goto 999
C
        AL0 = SIG_CEIL_USED
        NEGEIG = 0
        NXPNEG = NXP_CEIL
        NYPNEG = NYP_CEIL
        ALNORM = PAMERA_SAFE_ALNORM(AL0,ALAM,XNORM)
        call system_clock(count=CLK_END)
        WALL_S = 0.0
        if (CLK_RATE .gt. 0_int64 .and. CLK_END .ge. CLK_START)
     &    WALL_S = REAL(CLK_END - CLK_START) / REAL(CLK_RATE)
        if (SOLVER_MODE .eq. 2 .and. JSON_OPEN) then
          call PAMERA_WRITE_ENUM_JSON(U_JSON,SIG_CEIL_USED,CEIL_GROWTH,
     &      WALF_SAFE,0,ENUM_MAX_ROOTS,0,NI_EFF,MD,TOTAL_FACTS,WALL_S,
     &      S_GRID_LOC,ROOT_LAM,ROOT_GRW,ROOT_MULT,ROOT_NEGPOL,
     &      ROOT_PSHIFT,ROOT_RELRES,ROOT_LO,ROOT_HI,ROOT_CSTAT,
     &      ROOT_CDELTA,ROOT_NUMIN,ROOT_NUPLUS,ROOT_NTOP,ROOT_TOPM,
     &      ROOT_TOPN,ROOT_TOPSH,ROOT_PEAKI,ROOT_PEAKS,ROOT_FWHMC,
     &      ROOT_FWHMS,ROOT_N50,ROOT_W10C,ROOT_W10S,ROOT_I12D,
     &      ROOT_I12A,ROOT_XIDOM,JSON_OK)
          JSON_SAVED = .true.
          JSON_OPEN = .false.
          if (.not. JSON_OK) then
            call tpr_input_error(
     &        'failed writing certified_enum JSON summary')
            goto 999
          end if
        end if
        call PAMERA_EMIT_CERT('CERTIFIED_STABLE_ABOVE_CEILING',ALAM,
     &                        DELTA_CERT,NNEG_CERT_LO,NNEG_CERT_HI,0,
     &                        TOTAL_FACTS,WALL_S)
        call OUTPUT(ALAM,ALNORM,RNORM,XNORM,RELRESID,RELGATE)
        goto 999
      end if
C
C     Stage 2: NNEG_CEIL >= 1 unstable eigenvalues exist below ceiling.
C     Bracket lambda_min in [SIG_LO_1, SIG_HI_1) via downward
C     quadrupling while preserving tightened SIG_HI_1.
C
      SIG_HI_1 = SIG_CEIL_USED
      NNEG_HI_1 = NNEG_CEIL
      if (AL0_ORIG .lt. SIG_CEIL_USED) then
        SIG_LO_GLOB = AL0_ORIG
      else
        if (ABS(SIG_CEIL_USED) .le. 0.05 * HUGE(1.0)) then
          CEIL_STEP10 = 10.0 * SIG_CEIL_USED
        else
          CEIL_STEP10 = -0.5 * HUGE(1.0)
        end if
        SIG_LO_GLOB = MIN(AL0_ORIG, -1.0e-2, CEIL_STEP10)
      end if
      call EVAL_INERTIA_SAFE(SIG_LO_GLOB,SIG_LO_USED,NNEG_LO,
     &                       NXP_LO,NYP_LO,TOTAL_FACTS,FACT_OK,
     &                       B,C,D,E,G,BI,CI,DI,EI,GI,
     &                       BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                       MD,ND,ND1,MDY,NI_RHS)
      if (.not. FACT_OK) goto 999
      SIG_LO_GLOB = SIG_LO_USED
C
      N_EXPAND = 0
      do while (NNEG_LO .gt. 0 .and. N_EXPAND .lt. MAX_EXPAND)
        if (SOLVER_MODE .eq. 2 .and. NNEG_HI_1 .gt. NNEG_LO .and.
     &      STACK_TOP .lt. STACK_CAP) then
          STACK_TOP = STACK_TOP + 1
          STK_A(STACK_TOP) = SIG_LO_GLOB
          STK_B(STACK_TOP) = SIG_HI_1
          STK_NUA(STACK_TOP) = NNEG_LO
          STK_NUB(STACK_TOP) = NNEG_HI_1
        end if
        SIG_HI_1 = SIG_LO_GLOB
        NNEG_HI_1 = NNEG_LO
        if (ABS(SIG_LO_GLOB) .gt. 0.05 * HUGE(1.0)) exit
        SIG_LO_GLOB = 4.0 * SIG_LO_GLOB
        N_EXPAND = N_EXPAND + 1
        call EVAL_INERTIA_SAFE(SIG_LO_GLOB,SIG_LO_USED,NNEG_LO,
     &                         NXP_LO,NYP_LO,TOTAL_FACTS,FACT_OK,
     &                         B,C,D,E,G,BI,CI,DI,EI,GI,
     &                         BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                         MD,ND,ND1,MDY,NI_RHS)
        if (.not. FACT_OK) goto 999
        SIG_LO_GLOB = SIG_LO_USED
      end do
C
      if (NNEG_LO .gt. 0) then
        AL0 = SIG_LO_GLOB
        NEGEIG = NNEG_LO
        NXPNEG = NXP_LO
        NYPNEG = NYP_LO
        call OUTINERTIA
        if (lscreen_trp) then
          write (6,*)
     &      ' PAMERA CERTIFIED: FAILED TO BOUND SPECTRUM BELOW'
        end if
        write (iunit_16,*)
     &    ' PAMERA CERTIFIED: FAILED TO BOUND SPECTRUM BELOW'
        lrun_error = .true.
        goto 999
      end if
C
      SIG_LO_1 = SIG_LO_GLOB
      NXP_LO_1 = NXP_LO
      NYP_LO_1 = NYP_LO
C
C     Stage 3 & 4: Isolate, polish from NEGEIG==0 lower bound, and
C     certify root #1 (lambda_min).
C
      do ATTEMPT = 1,3
        do ITER_B = 1,MAX_BISECT
          if (ATTEMPT .eq. 1) then
            TOL_TIGHT = MAX(1.0e-6 * MAX(ABS(SIG_LO_1),ABS(SIG_HI_1)),
     &                      100.0 * TINY(1.0))
            if (NNEG_HI_1 .eq. 1 .and.
     &          ABS(SIG_HI_1 - SIG_LO_1) .le. 0.10 * ABS(SIG_HI_1)) exit
          else
            TOL_TIGHT = MAX(1.0e-9 * MAX(ABS(SIG_LO_1),ABS(SIG_HI_1)),
     &                      100.0 * TINY(1.0))
          end if
          if (ABS(SIG_HI_1 - SIG_LO_1) .le. TOL_TIGHT) exit
          SIG_MID = PAMERA_SAFE_MID(SIG_LO_1,SIG_HI_1)
          if (SIG_MID .le. SIG_LO_1 .or. SIG_MID .ge. SIG_HI_1) exit
          call EVAL_INERTIA_SAFE(SIG_MID,SIG_MID_USED,NNEG_MID,
     &                           NXP_MID,NYP_MID,TOTAL_FACTS,FACT_OK,
     &                           B,C,D,E,G,BI,CI,DI,EI,GI,
     &                           BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                           MD,ND,ND1,MDY,NI_RHS)
          if (.not. FACT_OK) goto 999
          if (SIG_MID_USED .le. SIG_LO_1 .or.
     &        SIG_MID_USED .ge. SIG_HI_1) exit
          if (NNEG_MID .eq. 0) then
            SIG_LO_1 = SIG_MID_USED
            NXP_LO_1 = NXP_MID
            NYP_LO_1 = NYP_MID
          else
            if (SOLVER_MODE .eq. 2 .and. NNEG_HI_1 .gt. NNEG_MID .and.
     &          STACK_TOP .lt. STACK_CAP) then
              STACK_TOP = STACK_TOP + 1
              STK_A(STACK_TOP) = SIG_MID_USED
              STK_B(STACK_TOP) = SIG_HI_1
              STK_NUA(STACK_TOP) = NNEG_MID
              STK_NUB(STACK_TOP) = NNEG_HI_1
            end if
            SIG_HI_1 = SIG_MID_USED
            NNEG_HI_1 = NNEG_MID
          end if
        end do
C
        if (AL0 .ne. SIG_LO_1) then
          call EVAL_INERTIA_SAFE(SIG_LO_1,SIG_LO_USED,NNEG_TMP,
     &                           NXP_LO_1,NYP_LO_1,TOTAL_FACTS,FACT_OK,
     &                           B,C,D,E,G,BI,CI,DI,EI,GI,
     &                           BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                           MD,ND,ND1,MDY,NI_RHS)
          if (.not. FACT_OK) goto 999
          SIG_LO_1 = SIG_LO_USED
        end if
C
        call INITX0_CORE(X,Y,XOLD,YOLD,MD,ND,ND1,MDY,.not. SEED_PRINTED)
        SEED_PRINTED = .true.
        ITER_CONVERGED = .false.
        N_REFINE = 0
        do IK = 1,NITMAX
          NIT = IK
          call UBXRHS(BB,BC,BD,BE,BG,DX,DY,X,Y,MD,ND,ND1,MDY,NI_RHS)
          call REDY(D,E,G,IPIV_D,DX,DY,MD,ND,ND1,MDY)
          call REDX(B,C,IPIV_B,DX,MD,ND,ND1)
          call SOLVEX(B,C,IPIV_B,DX,X,MD,ND,ND1)
          call SOLVEY(D,E,G,IPIV_D,DY,X,Y,MD,ND,ND1,MDY)
          call STPFWD_CORE(XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY,NORM_OK)
          if (.not. NORM_OK) then
            AL0 = SIG_LO_1
            NEGEIG = 0
            NXPNEG = NXP_LO_1
            NYPNEG = NYP_LO_1
            call OUTINERTIA
            if (lscreen_trp) then
              write (6,*) ' PAMERA STPFWD: INVALID EIGENVECTOR NORM =',
     &                    XNORM
            end if
            write (iunit_16,*) ' PAMERA STPFWD: INVALID NORM =',XNORM
            lrun_error = .true.
            goto 999
          end if
          if ((IK .eq. 8 .or. (IK .gt. 8 .and. MOD(IK,25) .eq. 0))
     &        .and. NXCOMP + NYCOMP .gt. 0 .and. N_REFINE .lt. 8) then
            call EIGEN(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,R,RY,ALAM,ALNORM,
     &                 XNORM,X,Y,MD,ND,ND1,MDY,NI_RHS)
            SIG_TRIAL = SIG_LO_1
            if (ieee_is_finite(ALAM)) then
              if (ALAM .gt. SIG_LO_1 .and. ALAM .lt. SIG_HI_1) then
                SIG_TRIAL = 0.5 * SIG_LO_1 + 0.5 * ALAM
              else if (IK .gt. 8 .and. ABS(SIG_HI_1 - SIG_LO_1) .gt.
     &                 MAX(1.0e-11 * ABS(SIG_HI_1),
     &                     100.0 * TINY(1.0))) then
                SIG_TRIAL = 0.5 * SIG_LO_1 + 0.5 * SIG_HI_1
              end if
            end if
            if (SIG_TRIAL .gt. SIG_LO_1 .and.
     &          SIG_TRIAL .lt. SIG_HI_1) then
              N_REFINE = N_REFINE + 1
              call EVAL_INERTIA_SAFE(SIG_TRIAL,SIG_TRIAL_USED,
     &                               NNEG_TRIAL,NXP_TRIAL,NYP_TRIAL,
     &                               TOTAL_FACTS,FACT_OK,
     &                               B,C,D,E,G,BI,CI,DI,EI,GI,
     &                               BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                               MD,ND,ND1,MDY,NI_RHS)
              if (.not. FACT_OK) goto 999
              if (NNEG_TRIAL .eq. 0 .and.
     &            SIG_TRIAL_USED .gt. SIG_LO_1 .and.
     &            SIG_TRIAL_USED .lt. SIG_HI_1) then
                SIG_LO_1 = SIG_TRIAL_USED
                NXP_LO_1 = NXP_TRIAL
                NYP_LO_1 = NYP_TRIAL
              else
                if (NNEG_TRIAL .ge. 1 .and.
     &              SIG_TRIAL_USED .gt. SIG_LO_1 .and.
     &              SIG_TRIAL_USED .lt. SIG_HI_1) then
                  if (SOLVER_MODE .eq. 2 .and.
     &                NNEG_HI_1 .gt. NNEG_TRIAL .and.
     &                STACK_TOP .lt. STACK_CAP) then
                    STACK_TOP = STACK_TOP + 1
                    STK_A(STACK_TOP) = SIG_TRIAL_USED
                    STK_B(STACK_TOP) = SIG_HI_1
                    STK_NUA(STACK_TOP) = NNEG_TRIAL
                    STK_NUB(STACK_TOP) = NNEG_HI_1
                  end if
                  SIG_HI_1 = SIG_TRIAL_USED
                  NNEG_HI_1 = NNEG_TRIAL
                end if
C               Restore NEGEIG == 0 lower-bound factorization!
                call EVAL_INERTIA_SAFE(SIG_LO_1,SIG_LO_USED,NNEG_TMP,
     &                                 NXP_LO_1,NYP_LO_1,TOTAL_FACTS,
     &                                 FACT_OK,
     &                                 B,C,D,E,G,BI,CI,DI,EI,GI,
     &                                 BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                                 MD,ND,ND1,MDY,NI_RHS)
                if (.not. FACT_OK) goto 999
                SIG_LO_1 = SIG_LO_USED
              end if
            end if
          end if
          if (NXCOMP + NYCOMP .eq. 0) then
            ITER_CONVERGED = .true.
            exit
          end if
          if (NNEG_HI_1 .ge. 2 .and. MOD(IK,16) .eq. 0) then
            call EIGEN(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,R,RY,ALAM,ALNORM,
     &                 XNORM,X,Y,MD,ND,ND1,MDY,NI_RHS)
            call EIGRESID_SYM(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,ALAM,X,Y,
     &                        R,RY,RNORM,RELRESID,RELGATE,RESIDUAL_OK,
     &                        MD,ND,ND1,MDY,NI_RHS)
            if (RESIDUAL_OK .and. RELRESID .le.
     &          MIN(RELGATE, MAX(100.0 * EPSPAM, 1.0e-9)) .and.
     &          ALAM .ge. SIG_LO_1 .and. ALAM .le. SIG_HI_1) then
              NXCOMP = 0
              NYCOMP = 0
              ITER_CONVERGED = .true.
              exit
            end if
          end if
        end do
C
        if (.not. ITER_CONVERGED) then
          AL0 = SIG_LO_1
          NEGEIG = 0
          NXPNEG = NXP_LO_1
          NYPNEG = NYP_LO_1
          call OUTINERTIA
          if (lscreen_trp) then
            write (6,*) ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
            write (6,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',NIT,
     &                  NXCOMP+NYCOMP
          end if
          write (iunit_16,*)
     &      ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
          write (iunit_16,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',
     &                       NIT,NXCOMP+NYCOMP
          lrun_error = .true.
          goto 999
        end if
C
        call EIGEN(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,R,RY,ALAM,ALNORM,XNORM,
     &             X,Y,MD,ND,ND1,MDY,NI_RHS)
        call EIGRESID_SYM(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,ALAM,X,Y,R,RY,
     &                    RNORM,RELRESID,RELGATE,RESIDUAL_OK,MD,ND,ND1,
     &                    MDY,NI_RHS)
        if (.not. RESIDUAL_OK) then
          AL0 = SIG_LO_1
          NEGEIG = 0
          NXPNEG = NXP_LO_1
          NYPNEG = NYP_LO_1
          call OUTINERTIA
          call OUTRESIDUAL(RNORM,RELRESID,RELGATE,.false.)
          lrun_error = .true.
          goto 999
        end if
C
        DELTA_CERT = PAMERA_SAFE_DELTA(ALAM,RELRESID,SIG_CEIL_USED)
        SIG_CERT_LO = ALAM - DELTA_CERT
        SIG_CERT_HI = ALAM + DELTA_CERT
        call EVAL_INERTIA_SAFE(SIG_CERT_LO,SIG_CERT_LO_U,NNEG_CERT_LO,
     &                         NXP_TMP,NYP_TMP,TOTAL_FACTS,FACT_OK,
     &                         B,C,D,E,G,BI,CI,DI,EI,GI,
     &                         BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                         MD,ND,ND1,MDY,NI_RHS)
        if (.not. FACT_OK) goto 999
        call EVAL_INERTIA_SAFE(SIG_CERT_HI,SIG_CERT_HI_U,NNEG_CERT_HI,
     &                         NXP_TMP,NYP_TMP,TOTAL_FACTS,FACT_OK,
     &                         B,C,D,E,G,BI,CI,DI,EI,GI,
     &                         BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                         MD,ND,ND1,MDY,NI_RHS)
        if (.not. FACT_OK) goto 999
C
        if (NNEG_CERT_LO .eq. 0 .and. NNEG_CERT_HI .ge. 1) exit
        if (ATTEMPT .lt. 3 .and. NNEG_CERT_LO .gt. 0 .and.
     &      SIG_CERT_LO_U .gt. SIG_LO_1) then
          if (SOLVER_MODE .eq. 2 .and. NNEG_HI_1 .gt. NNEG_CERT_LO
     &        .and. SIG_CERT_LO_U .lt. SIG_HI_1 .and.
     &        STACK_TOP .lt. STACK_CAP) then
            STACK_TOP = STACK_TOP + 1
            STK_A(STACK_TOP) = SIG_CERT_LO_U
            STK_B(STACK_TOP) = SIG_HI_1
            STK_NUA(STACK_TOP) = NNEG_CERT_LO
            STK_NUB(STACK_TOP) = NNEG_HI_1
          end if
          SIG_HI_1 = MIN(SIG_HI_1, SIG_CERT_LO_U)
          NNEG_HI_1 = NNEG_CERT_LO
        else
          AL0 = SIG_LO_1
          NEGEIG = 0
          NXPNEG = NXP_LO_1
          NYPNEG = NYP_LO_1
          call OUTINERTIA
          if (lscreen_trp) then
            write (6,*) ' PAMERA CERTIFIED: CERTIFICATE CHECK FAILED',
     &                  NNEG_CERT_LO,NNEG_CERT_HI
          end if
          write (iunit_16,*)
     &      ' PAMERA CERTIFIED: CERTIFICATE CHECK FAILED',
     &      NNEG_CERT_LO,NNEG_CERT_HI
          lrun_error = .true.
          goto 999
        end if
      end do
C
C     Stage 5 (certified_enum only): Slice remaining spectrum in
C     [SIG_HI_1, SIG_CEIL_USED] in ascending order up to ENUM_MAX_ROOTS.
C
      if (SOLVER_MODE .eq. 2) then
        N_ROOTS = 1
        ROOT_LAM(1) = ALAM
        ROOT_GRW(1) = PAMERA_SAFE_GROWTH(ALAM,WALF_SAFE)
        ROOT_MULT(1) = NNEG_HI_1
        ROOT_NEGPOL(1) = 0
        ROOT_PSHIFT(1) = SIG_LO_1
        ROOT_RELRES(1) = RELRESID
        ROOT_LO(1) = SIG_LO_1
        ROOT_HI(1) = SIG_HI_1
        ROOT_CSTAT(1) = 'CERTIFIED_GLOBAL_MIN'
        ROOT_CDELTA(1) = DELTA_CERT
        ROOT_NUMIN(1) = NNEG_CERT_LO
        ROOT_NUPLUS(1) = NNEG_CERT_HI
        X_ROOT1 = X
        Y_ROOT1 = Y
        call PAMERA_ANALYZE_MODE(X_ROOT1,MD,ND1,NI_EFF,S_GRID_LOC,
     &                           M_MODE_LOC,N_MODE_LOC,ROOT_NTOP(1),
     &                           ROOT_TOPM(1,1),ROOT_TOPN(1,1),
     &                           ROOT_TOPSH(1,1),ROOT_PEAKI(1),
     &                           ROOT_PEAKS(1),ROOT_FWHMC(1),
     &                           ROOT_FWHMS(1),ROOT_N50(1),
     &                           ROOT_W10C(1),ROOT_W10S(1),
     &                           ROOT_I12D(1),ROOT_I12A(1),
     &                           ROOT_XIDOM(0,1))
        ALAM_1 = ALAM
        XNORM_1 = XNORM
        RNORM_1 = RNORM
        RELRESID_1 = RELRESID
        RELGATE_1 = RELGATE
        NIT_1 = NIT
        PREV_HI = SIG_HI_1
C
        do while (STACK_TOP .gt. 0 .and. N_ROOTS .lt. ENUM_MAX_ROOTS)
          A_CUR = STK_A(STACK_TOP)
          B_CUR = STK_B(STACK_TOP)
          NU_A = STK_NUA(STACK_TOP)
          NU_B = STK_NUB(STACK_TOP)
          STACK_TOP = STACK_TOP - 1
          MULT_CUR = NU_B - NU_A
          if (MULT_CUR .le. 0) cycle
C
          TOL_TIGHT = MAX(1.0e-6 * MAX(ABS(A_CUR),ABS(B_CUR)),
     &                    100.0 * TINY(1.0))
          GAP_PREV = MAX(A_CUR - PREV_HI, 0.0)
          TOL_ISO = MIN(MAX(0.05 * MAX(ABS(A_CUR),ABS(B_CUR)),
     &                      100.0 * TINY(1.0)),
     &                  MAX(0.25 * GAP_PREV, TOL_TIGHT))
          IS_TIGHT = (ABS(B_CUR - A_CUR) .le. TOL_TIGHT)
          IS_ISO = (MULT_CUR .eq. 1 .and.
     &              ABS(B_CUR - A_CUR) .le. TOL_ISO)
C
          if (.not. (IS_TIGHT .or. IS_ISO)) then
            MID_CUR = PAMERA_SAFE_MID(A_CUR,B_CUR)
            if (MID_CUR .le. A_CUR .or. MID_CUR .ge. B_CUR) then
              IS_TIGHT = .true.
            else
              call EVAL_INERTIA_SAFE(MID_CUR,MID_USED,NU_MID,
     &                               NXP_TMP,NYP_TMP,TOTAL_FACTS,
     &                               FACT_OK,
     &                               B,C,D,E,G,BI,CI,DI,EI,GI,
     &                               BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                               MD,ND,ND1,MDY,NI_RHS)
              if (.not. FACT_OK) goto 999
              if (MID_USED .le. A_CUR .or. MID_USED .ge. B_CUR) then
                IS_TIGHT = .true.
              else
                NU_CLAMP = MIN(MAX(NU_MID, NU_A), NU_B)
                if (NU_B .gt. NU_CLAMP .and.
     &              STACK_TOP .lt. STACK_CAP) then
                  STACK_TOP = STACK_TOP + 1
                  STK_A(STACK_TOP) = MID_USED
                  STK_B(STACK_TOP) = B_CUR
                  STK_NUA(STACK_TOP) = NU_CLAMP
                  STK_NUB(STACK_TOP) = NU_B
                end if
                if (NU_CLAMP .gt. NU_A .and.
     &              STACK_TOP .lt. STACK_CAP) then
                  STACK_TOP = STACK_TOP + 1
                  STK_A(STACK_TOP) = A_CUR
                  STK_B(STACK_TOP) = MID_USED
                  STK_NUA(STACK_TOP) = NU_A
                  STK_NUB(STACK_TOP) = NU_CLAMP
                end if
                cycle
              end if
            end if
          end if
C
          if (IS_TIGHT) then
            MAX_POLISH_IT = MIN(NITMAX, 400)
          else
            MAX_POLISH_IT = MIN(NITMAX, 80)
          end if
          call EVAL_INERTIA_SAFE(A_CUR,A_USED,NNEG_TMP,NXP_TMP,NYP_TMP,
     &                           TOTAL_FACTS,FACT_OK,
     &                           B,C,D,E,G,BI,CI,DI,EI,GI,
     &                           BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                           MD,ND,ND1,MDY,NI_RHS)
          if (.not. FACT_OK) goto 999
          call INITX0_CORE(X,Y,XOLD,YOLD,MD,ND,ND1,MDY,.false.)
          NORM_OK = .false.
          do IK = 1,MAX_POLISH_IT
            NIT = IK
            call UBXRHS(BB,BC,BD,BE,BG,DX,DY,X,Y,MD,ND,ND1,MDY,NI_RHS)
            call REDY(D,E,G,IPIV_D,DX,DY,MD,ND,ND1,MDY)
            call REDX(B,C,IPIV_B,DX,MD,ND,ND1)
            call SOLVEX(B,C,IPIV_B,DX,X,MD,ND,ND1)
            call SOLVEY(D,E,G,IPIV_D,DY,X,Y,MD,ND,ND1,MDY)
            call STPFWD_CORE(XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY,NORM_OK)
            if (.not. NORM_OK) exit
            if (NXCOMP + NYCOMP .eq. 0) exit
            if (MULT_CUR .ge. 2 .and. MOD(IK,16) .eq. 0) then
              call EIGEN(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,R,RY,ALAM,
     &                   ALNORM,XNORM,X,Y,MD,ND,ND1,MDY,NI_RHS)
              call EIGRESID_SYM(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,ALAM,X,Y,
     &                          R,RY,RNORM,RELRESID,RELGATE,
     &                          RESIDUAL_OK,MD,ND,ND1,MDY,NI_RHS)
              if (RESIDUAL_OK .and. RELRESID .le.
     &            MIN(RELGATE, MAX(100.0 * EPSPAM, 1.0e-9))) exit
            end if
          end do
          GOT_CLEAN = .false.
          if (NORM_OK) then
            call EIGEN(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,R,RY,ALAM,ALNORM,
     &                 XNORM,X,Y,MD,ND,ND1,MDY,NI_RHS)
            call EIGRESID_SYM(BI,CI,DI,EI,GI,BB,BC,BD,BE,BG,ALAM,X,Y,
     &                        R,RY,RNORM,RELRESID,RELGATE,RESIDUAL_OK,
     &                        MD,ND,ND1,MDY,NI_RHS)
            if (ABS(ALAM) .le. 0.05 * HUGE(1.0)) then
              BRK_PAD = MAX(10.0 * (MIN(RELRESID,1.0) * ABS(ALAM)),
     &                      TOL_TIGHT)
            else
              BRK_PAD = TOL_TIGHT
            end if
            if (RESIDUAL_OK .and. ALAM .ge. A_CUR - BRK_PAD .and.
     &          ALAM .le. B_CUR + BRK_PAD) then
              GOT_CLEAN = .true.
            end if
          end if
          if (.not. GOT_CLEAN .and. .not. IS_TIGHT) then
            MID_CUR = 0.5 * A_CUR + 0.5 * B_CUR
            if (MID_CUR .gt. A_CUR .and. MID_CUR .lt. B_CUR) then
              call EVAL_INERTIA_SAFE(MID_CUR,MID_USED,NU_MID,
     &                               NXP_TMP,NYP_TMP,TOTAL_FACTS,
     &                               FACT_OK,
     &                               B,C,D,E,G,BI,CI,DI,EI,GI,
     &                               BB,BC,BD,BE,BG,IPIV_D,IPIV_B,
     &                               MD,ND,ND1,MDY,NI_RHS)
              if (.not. FACT_OK) goto 999
              if (MID_USED .gt. A_CUR .and. MID_USED .lt. B_CUR) then
                NU_CLAMP = MIN(MAX(NU_MID, NU_A), NU_B)
                if (NU_B .gt. NU_CLAMP .and.
     &              STACK_TOP .lt. STACK_CAP) then
                  STACK_TOP = STACK_TOP + 1
                  STK_A(STACK_TOP) = MID_USED
                  STK_B(STACK_TOP) = B_CUR
                  STK_NUA(STACK_TOP) = NU_CLAMP
                  STK_NUB(STACK_TOP) = NU_B
                end if
                if (NU_CLAMP .gt. NU_A .and.
     &              STACK_TOP .lt. STACK_CAP) then
                  STACK_TOP = STACK_TOP + 1
                  STK_A(STACK_TOP) = A_CUR
                  STK_B(STACK_TOP) = MID_USED
                  STK_NUA(STACK_TOP) = NU_A
                  STK_NUB(STACK_TOP) = NU_CLAMP
                end if
                cycle
              end if
            end if
          end if
C
          N_ROOTS = N_ROOTS + 1
          if (GOT_CLEAN) then
            ROOT_LAM(N_ROOTS) = ALAM
            ROOT_RELRES(N_ROOTS) = RELRESID
          else
            ROOT_LAM(N_ROOTS) = 0.5 * A_CUR + 0.5 * B_CUR
            ROOT_RELRES(N_ROOTS) = 0.5 * ABS(B_CUR - A_CUR) /
     &        MAX(ABS(ROOT_LAM(N_ROOTS)), TINY(1.0))
          end if
          ROOT_GRW(N_ROOTS) = PAMERA_SAFE_GROWTH(ROOT_LAM(N_ROOTS),
     &                                           WALF_SAFE)
          ROOT_MULT(N_ROOTS) = MULT_CUR
          ROOT_NEGPOL(N_ROOTS) = NNEG_TMP
          ROOT_PSHIFT(N_ROOTS) = A_USED
          ROOT_LO(N_ROOTS) = A_CUR
          ROOT_HI(N_ROOTS) = B_CUR
          if (GOT_CLEAN .and. MULT_CUR .eq. 1) then
            ROOT_CSTAT(N_ROOTS) = 'CERTIFIED_ISOLATED_BRACKET'
          else
            ROOT_CSTAT(N_ROOTS) = 'CERTIFIED_CLUSTER_BRACKET'
          end if
          ROOT_CDELTA(N_ROOTS) = MAX(ABS(ROOT_LAM(N_ROOTS) - A_CUR),
     &                               ABS(B_CUR - ROOT_LAM(N_ROOTS)))
          ROOT_NUMIN(N_ROOTS) = NU_A
          ROOT_NUPLUS(N_ROOTS) = NU_B
          if (.not. NORM_OK) X = 0.0
          call PAMERA_ANALYZE_MODE(X,MD,ND1,NI_EFF,S_GRID_LOC,
     &                             M_MODE_LOC,N_MODE_LOC,
     &                             ROOT_NTOP(N_ROOTS),
     &                             ROOT_TOPM(1,N_ROOTS),
     &                             ROOT_TOPN(1,N_ROOTS),
     &                             ROOT_TOPSH(1,N_ROOTS),
     &                             ROOT_PEAKI(N_ROOTS),
     &                             ROOT_PEAKS(N_ROOTS),
     &                             ROOT_FWHMC(N_ROOTS),
     &                             ROOT_FWHMS(N_ROOTS),
     &                             ROOT_N50(N_ROOTS),
     &                             ROOT_W10C(N_ROOTS),
     &                             ROOT_W10S(N_ROOTS),
     &                             ROOT_I12D(N_ROOTS),
     &                             ROOT_I12A(N_ROOTS),
     &                             ROOT_XIDOM(0,N_ROOTS))
          PREV_HI = B_CUR
        end do
C
        call PAMERA_EMIT_SPECTRUM(N_ROOTS,ENUM_MAX_ROOTS,NNEG_CEIL,
     &                            ROOT_LAM,ROOT_GRW,ROOT_MULT,
     &                            ROOT_RELRES,ROOT_LO,ROOT_HI,
     &                            ROOT_TOPM,ROOT_TOPN,ROOT_TOPSH,
     &                            ROOT_PEAKS,ROOT_FWHMC,ROOT_FWHMS)
        X = X_ROOT1
        Y = Y_ROOT1
        ALAM = ALAM_1
        XNORM = XNORM_1
        RNORM = RNORM_1
        RELRESID = RELRESID_1
        RELGATE = RELGATE_1
        NIT = NIT_1
      end if
C
      AL0 = SIG_LO_1
      NEGEIG = 0
      NXPNEG = NXP_LO_1
      NYPNEG = NYP_LO_1
      NXCOMP = 0
      NYCOMP = 0
      ALNORM = PAMERA_SAFE_ALNORM(AL0,ALAM,XNORM)
      call system_clock(count=CLK_END)
      WALL_S = 0.0
      if (CLK_RATE .gt. 0_int64 .and. CLK_END .ge. CLK_START)
     &  WALL_S = REAL(CLK_END - CLK_START) / REAL(CLK_RATE)
      if (SOLVER_MODE .eq. 2 .and. JSON_OPEN) then
        call PAMERA_WRITE_ENUM_JSON(U_JSON,SIG_CEIL_USED,CEIL_GROWTH,
     &    WALF_SAFE,NNEG_CEIL,ENUM_MAX_ROOTS,N_ROOTS,NI_EFF,MD,
     &    TOTAL_FACTS,WALL_S,S_GRID_LOC,ROOT_LAM,ROOT_GRW,ROOT_MULT,
     &    ROOT_NEGPOL,ROOT_PSHIFT,ROOT_RELRES,ROOT_LO,ROOT_HI,
     &    ROOT_CSTAT,ROOT_CDELTA,ROOT_NUMIN,ROOT_NUPLUS,ROOT_NTOP,
     &    ROOT_TOPM,ROOT_TOPN,ROOT_TOPSH,ROOT_PEAKI,ROOT_PEAKS,
     &    ROOT_FWHMC,ROOT_FWHMS,ROOT_N50,ROOT_W10C,ROOT_W10S,
     &    ROOT_I12D,ROOT_I12A,ROOT_XIDOM,JSON_OK)
        JSON_SAVED = .true.
        JSON_OPEN = .false.
        if (.not. JSON_OK) then
          call tpr_input_error(
     &      'failed writing certified_enum JSON summary')
          goto 999
        end if
      end if
      call PAMERA_EMIT_CERT('CERTIFIED_GLOBAL_MIN',ALAM,DELTA_CERT,
     &                      NNEG_CERT_LO,NNEG_CERT_HI,NNEG_CEIL,
     &                      TOTAL_FACTS,WALL_S)
      call OUTPUT(ALAM,ALNORM,RNORM,XNORM,RELRESID,RELGATE)
C
  999 continue
      if (JSON_OPEN .and. .not. JSON_SAVED) then
        close (U_JSON,status='delete',iostat=IOS_JSON)
      end if
      if (allocated(STK_A)) deallocate (STK_A)
      if (allocated(STK_B)) deallocate (STK_B)
      if (allocated(STK_NUA)) deallocate (STK_NUA)
      if (allocated(STK_NUB)) deallocate (STK_NUB)
      if (allocated(ROOT_LAM)) deallocate (ROOT_LAM)
      if (allocated(ROOT_GRW)) deallocate (ROOT_GRW)
      if (allocated(ROOT_MULT)) deallocate (ROOT_MULT)
      if (allocated(ROOT_NEGPOL)) deallocate (ROOT_NEGPOL)
      if (allocated(ROOT_PSHIFT)) deallocate (ROOT_PSHIFT)
      if (allocated(ROOT_RELRES)) deallocate (ROOT_RELRES)
      if (allocated(ROOT_LO)) deallocate (ROOT_LO)
      if (allocated(ROOT_HI)) deallocate (ROOT_HI)
      if (allocated(ROOT_CSTAT)) deallocate (ROOT_CSTAT)
      if (allocated(ROOT_CDELTA)) deallocate (ROOT_CDELTA)
      if (allocated(ROOT_NUMIN)) deallocate (ROOT_NUMIN)
      if (allocated(ROOT_NUPLUS)) deallocate (ROOT_NUPLUS)
      if (allocated(ROOT_NTOP)) deallocate (ROOT_NTOP)
      if (allocated(ROOT_TOPM)) deallocate (ROOT_TOPM)
      if (allocated(ROOT_TOPN)) deallocate (ROOT_TOPN)
      if (allocated(ROOT_TOPSH)) deallocate (ROOT_TOPSH)
      if (allocated(ROOT_PEAKI)) deallocate (ROOT_PEAKI)
      if (allocated(ROOT_PEAKS)) deallocate (ROOT_PEAKS)
      if (allocated(ROOT_FWHMC)) deallocate (ROOT_FWHMC)
      if (allocated(ROOT_FWHMS)) deallocate (ROOT_FWHMS)
      if (allocated(ROOT_N50)) deallocate (ROOT_N50)
      if (allocated(ROOT_W10C)) deallocate (ROOT_W10C)
      if (allocated(ROOT_W10S)) deallocate (ROOT_W10S)
      if (allocated(ROOT_I12D)) deallocate (ROOT_I12D)
      if (allocated(ROOT_I12A)) deallocate (ROOT_I12A)
      if (allocated(ROOT_XIDOM)) deallocate (ROOT_XIDOM)
      if (allocated(S_GRID_LOC)) deallocate (S_GRID_LOC)
      if (allocated(M_MODE_LOC)) deallocate (M_MODE_LOC)
      if (allocated(N_MODE_LOC)) deallocate (N_MODE_LOC)
      if (allocated(X_ROOT1)) deallocate (X_ROOT1)
      if (allocated(Y_ROOT1)) deallocate (Y_ROOT1)
      end subroutine pamera_certified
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
