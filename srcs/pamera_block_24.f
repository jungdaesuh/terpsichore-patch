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
      subroutine PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI,
     &                  IPIV_D,IPIV_B,DX,DY,DIX,DIY,R,RY,ALAM,ALNORM,
     &                  RNORM,XNORM,X,Y,XOLD,YOLD,MD,ND,ND1,MDY,NI_RHS,
     &                  NCASE)
C
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lrun_error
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
      integer IK
      logical ITER_CONVERGED,RESIDUAL_OK
      real RELGATE,RELRESID
C
C.. External Calls ..
      external CONTROL, EIGEN, EIGRESID_SYM, INITX0, OUTPUT, REDUCTX,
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
      write (6,*) M, N, MY
C
      NXPNEG = 0
      NYPNEG = 0
      RELRESID = 0.0
      RELGATE = 0.0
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
        write (6,*) ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
        write (6,*) ' ITERATIONS, NONCONVERGED COMPONENTS =',NIT,
     &              NXCOMP+NYCOMP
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
      intrinsic min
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
      use COMPAM
      use tpr_param, only: tpr_allocation_failure, iunit_16
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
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
      write (6,1000) INIT_SEED,SEED_SIZE
      write (iunit_16,1000) INIT_SEED,SEED_SIZE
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
      end subroutine initx0
CUHS DECK REDUCTY
      subroutine REDUCTY(B,C,D,E,G,IPIV_D,MD,ND,ND1,MDY)
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lrun_error, tpr_allocation_failure
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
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
          write (6,*) ' PAMERA REDUCTY: SINGULAR D BLOCK AT SURFACE',I,
     &                ' INFO,NZERO =',INFO_ARR(I),NZERO_ARR(I)
          write (iunit_16,*) ' PAMERA REDUCTY: SINGULAR D BLOCK AT',
     &                       ' SURFACE',I,' INFO,NZERO =',INFO_ARR(I),
     &                       NZERO_ARR(I)
          lrun_error = .true.
          deallocate (NNEG_ARR,NZERO_ARR,INFO_ARR)
          return
        end if
        NYPNEG = NYPNEG + NNEG_ARR(I)
      end do
      deallocate (NNEG_ARR,NZERO_ARR,INFO_ARR)
      end subroutine reducty
CUHS DECK REDUCTX
      subroutine REDUCTX(B,C,IPIV_B,MD,ND,ND1)
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lrun_error, tpr_allocation_failure
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1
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
        write (6,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',
     &              ERR_BLK_TOP,ERR_BLK_BOT
        write (iunit_16,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',
     &                     ERR_BLK_TOP,ERR_BLK_BOT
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
        write (6,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',NS2,
     &              ' INFO,NZERO =',INFO_I,NZERO_I
        write (iunit_16,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',NS2,
     &                     ' INFO,NZERO =',INFO_I,NZERO_I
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
        write (6,*) ' PAMERA REDUCTX: SOLVE FAILED AT',NS2,INFO_S
        write (iunit_16,*) ' PAMERA REDUCTX: SOLVE FAILED AT',NS2,INFO_S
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
        write (6,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',NS2+1,
     &              ' INFO,NZERO =',INFO_I,NZERO_I
        write (iunit_16,*) ' PAMERA REDUCTX: SINGULAR B BLOCK AT',NS2+1,
     &                     ' INFO,NZERO =',INFO_I,NZERO_I
        lrun_error = .true.
        deallocate (WORK1,WORK2,W1,W2)
        return
      end if
      NXPNEG = NXPNEG + NNEG_I
      deallocate (WORK1,WORK2,W1,W2)
      end subroutine reductx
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
      intrinsic min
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
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16, lrun_error
      implicit none
C
C.. Formal Arguments ..
      integer MD,ND,ND1,MDY
      real XNORM,X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND)
C
C.. Local Scalars ..
      integer J,K
C
C.. Intrinsic Functions ..
      intrinsic ABS, SQRT
C
C ... Executable Statements ...
C     Deterministic sequential norm accumulation.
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
      if (.not. ieee_is_finite(XNORM) .or. XNORM .le. 0.0) then
        write (6,*) ' PAMERA STPFWD: INVALID EIGENVECTOR NORM =',XNORM
        write (iunit_16,*) ' PAMERA STPFWD: INVALID NORM =',XNORM
        lrun_error = .true.
        return
      end if
      XNORM = SQRT(XNORM)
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
      use tpr_param, only: iunit_16
      implicit none
      real RNORM,XNORM
 100  format (1x,'XNORM =',1pe10.5,3x,'RNORM =',f10.5)
      write (6,FMT = 100) XNORM, RNORM
      write (iunit_16,100) XNORM, RNORM
 120  format (
     &//1x,'NUMBER OF NEGATIVE EIGENVALUES =',i5,//1x,
     &'NUMBER OF NEGATIVE X - PIVOTS  =',i5,//1x,
     &'NUMBER OF NEGATIVE Y - PIVOTS  =',i5)
      write (6,FMT = 120) NEGEIG, NXPNEG, NYPNEG
      write (iunit_16,120) NEGEIG, NXPNEG, NYPNEG
      end subroutine outels
CUHS DECK OUTEIG
      subroutine OUTEIG(ALAM,ALNORM,RNORM,RELRESID,RELGATE)
      use AUXINT
      use COMPAM
      use tpr_param, only: iunit_16
      implicit none
      real ALAM,ALNORM,RNORM,RELGATE,RELRESID
 100  format (
     &'1',/1x,'EIGENVALUE SHIFT              =',1pe15.5,//1x,
     &'RAYLEIGH QUOTIENT             =',e15.5,//1x,
     &'EIGENVALUE FROM NORMALIZATION =',e15.5)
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
      intrinsic min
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
C     CALCULATE ALNORM
C
      ZAL = 1.0 / XNORM
      ALNORM = AL0 + ZAL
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
