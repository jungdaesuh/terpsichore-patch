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

!   MODULE BLAS3R
!      CONTAINS
      subroutine xmxm(a,lda,b,ldb,c,ldc)
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
C.. In/Out Status: Read, Not Written ..
      integer ldb
C.. In/Out Status: Read, Not Written ..
      integer lda
C.. In/Out Status: Read, Not Written ..
      integer ldc
C.. In/Out Status: Maybe Read, Not Written ..
      real a(lda,ldb)
C.. In/Out Status: Maybe Read, Not Written ..
      real b(ldb,ldc)
C.. In/Out Status: Maybe Read, Maybe Written ..
      real c(lda,ldc)
C
C.. Local Parameters ..
      integer nb
      parameter (nb = 64)
C
C.. Local Scalars ..
      integer i,j,p,i0,j0,k0,im,jn,kl,im4,jn4
      real b0,b1,b2,b3,a0,a1,a2,a3
      real t00,t10,t20,t30,t01,t11,t21,t31
      real t02,t12,t22,t32,t03,t13,t23,t33
C
C ... Executable Statements ...
C
      if (lda .le. 0 .or. ldc .le. 0) return
      do j = 1,ldc
        do i = 1,lda
          c(i,j) = 0.0
        end do
      end do
      if (ldb .le. 0) return

      do j0 = 1,ldc,nb
        jn = min(nb,ldc - j0 + 1)
        jn4 = j0 + jn - mod(jn,4) - 1
        do k0 = 1,ldb,nb
          kl = min(nb,ldb - k0 + 1)
          do i0 = 1,lda,nb
            im = min(nb,lda - i0 + 1)
            im4 = i0 + im - mod(im,4) - 1
            do j = j0,jn4,4
              do i = i0,im4,4
                t00 = 0.0
                t10 = 0.0
                t20 = 0.0
                t30 = 0.0
                t01 = 0.0
                t11 = 0.0
                t21 = 0.0
                t31 = 0.0
                t02 = 0.0
                t12 = 0.0
                t22 = 0.0
                t32 = 0.0
                t03 = 0.0
                t13 = 0.0
                t23 = 0.0
                t33 = 0.0
                do p = k0,k0 + kl - 1
                  a0 = a(i,p)
                  a1 = a(i + 1,p)
                  a2 = a(i + 2,p)
                  a3 = a(i + 3,p)
                  b0 = b(p,j)
                  b1 = b(p,j + 1)
                  b2 = b(p,j + 2)
                  b3 = b(p,j + 3)
                  t00 = t00 + a0 * b0
                  t10 = t10 + a1 * b0
                  t20 = t20 + a2 * b0
                  t30 = t30 + a3 * b0
                  t01 = t01 + a0 * b1
                  t11 = t11 + a1 * b1
                  t21 = t21 + a2 * b1
                  t31 = t31 + a3 * b1
                  t02 = t02 + a0 * b2
                  t12 = t12 + a1 * b2
                  t22 = t22 + a2 * b2
                  t32 = t32 + a3 * b2
                  t03 = t03 + a0 * b3
                  t13 = t13 + a1 * b3
                  t23 = t23 + a2 * b3
                  t33 = t33 + a3 * b3
                end do
                c(i,j)         = c(i,j)         + t00
                c(i + 1,j)     = c(i + 1,j)     + t10
                c(i + 2,j)     = c(i + 2,j)     + t20
                c(i + 3,j)     = c(i + 3,j)     + t30
                c(i,j + 1)     = c(i,j + 1)     + t01
                c(i + 1,j + 1) = c(i + 1,j + 1) + t11
                c(i + 2,j + 1) = c(i + 2,j + 1) + t21
                c(i + 3,j + 1) = c(i + 3,j + 1) + t31
                c(i,j + 2)     = c(i,j + 2)     + t02
                c(i + 1,j + 2) = c(i + 1,j + 2) + t12
                c(i + 2,j + 2) = c(i + 2,j + 2) + t22
                c(i + 3,j + 2) = c(i + 3,j + 2) + t32
                c(i,j + 3)     = c(i,j + 3)     + t03
                c(i + 1,j + 3) = c(i + 1,j + 3) + t13
                c(i + 2,j + 3) = c(i + 2,j + 3) + t23
                c(i + 3,j + 3) = c(i + 3,j + 3) + t33
              end do
              do i = im4 + 1,i0 + im - 1
                t00 = 0.0
                t01 = 0.0
                t02 = 0.0
                t03 = 0.0
                do p = k0,k0 + kl - 1
                  a0 = a(i,p)
                  t00 = t00 + a0 * b(p,j)
                  t01 = t01 + a0 * b(p,j + 1)
                  t02 = t02 + a0 * b(p,j + 2)
                  t03 = t03 + a0 * b(p,j + 3)
                end do
                c(i,j)     = c(i,j)     + t00
                c(i,j + 1) = c(i,j + 1) + t01
                c(i,j + 2) = c(i,j + 2) + t02
                c(i,j + 3) = c(i,j + 3) + t03
              end do
            end do
            do j = jn4 + 1,j0 + jn - 1
              do p = k0,k0 + kl - 1
                b0 = b(p,j)
                if (b0 .ne. 0.0) then
                  do i = i0,i0 + im - 1
                    c(i,j) = c(i,j) + a(i,p) * b0
                  end do
                end if
              end do
            end do
          end do
        end do
      end do
      end subroutine xmxm
C****************************************************************************A
      subroutine xmxv(a,lda,x,ldb,y)
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
C.. In/Out Status: Read, Not Written ..
      integer ldb
C.. In/Out Status: Read, Not Written ..
      integer lda
C.. In/Out Status: Maybe Read, Not Written ..
      real a(lda,ldb)
C.. In/Out Status: Maybe Read, Not Written ..
      real x(ldb)
C.. In/Out Status: Maybe Read, Maybe Written ..
      real y(lda)
C
C.. Local Scalars ..
      integer i,j
      real xj
C
C ... Executable Statements ...
C
      if (lda .le. 0) return
      do i = 1,lda
        y(i) = 0.0
      end do
      if (ldb .le. 0) return
      do j = 1,ldb
        xj = x(j)
        if (xj .ne. 0.0) then
          do i = 1,lda
            y(i) = y(i) + a(i,j)*xj
          end do
        end if
      end do
      end subroutine xmxv
C****************************************************************************A
      subroutine XMINV(AB,N,ND,IPVT,DET,M,MODE)
C
C     LINPACK SIMULATION OF CRAY-MINV
C
C     AB      AUGMENTED MATRIX  FIRST DIMENSION IS ND
C     N       ORDER OF MATRIX
C     ND      FIRST DIMENSION OF MATRIX AB
C     IPVT    INTEGER PIVOT VECTOR OF DIMENSION AT LEAST N
C     DET     DETERMINANT
C     M       > 0 NUMBER OF SYSTEMS OF LINEAR EQUATIONS TO SOLVE
C             = 0 DETERMINANT IS COMPUTED
C     MODE    = 1 AB IS OVERWRITTEN WITH INV (AB)
C             = 0 DETERMINANT AS WELL AS INVERSE ARE NOT COMPUTED
C                 ONLY EQUATIONS ARE SOLVED  (IF ANY)
C                 MATRIX IS NOT SAVED IN THIS CASE
C     A ZERO PIVOT TERMINATES WITH STATUS 1 BEFORE ANY SOLVE OR INVERSION
C
C--sh-000829      REAL AB(ND,1), DT(2)
C--sh+000829>>>>>>>>>>
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer ND,N,IPVT(*),M,MODE
      real AB(ND,*),DET
C
C.. Local Scalars ..
      integer I,INFO
C
C.. Local Arrays ..
      real DT(2),WORK(ND)
C
C.. External Calls ..
      external SGEDI, SGEFA, SGESL
C
C ... Executable Statements ...
C
      do i=1,2
         DT(i) = 0.0
      end do
C--sh+000829<<<<<<<<<<
C
C     PERFORM L-U DECOMPOSITION
C
C     CALL SGECO (AB(1,1), ND, N, IPVT, RCOND, WORK)
      call SGEFA(AB(1,1),ND,N,IPVT,INFO)
      if (INFO .ne. 0) error stop
     &   'XMINV: SGEFA reports a singular matrix (zero pivot)'
C
C     SOLVE LINEAR EQUATIONS IF ANY
C
      if (M .ne. 0) then
        do I = 1,M
          call SGESL(AB(1,1),ND,N,IPVT,AB(1,N+I),0)
        end do
      end if
      if (MODE .ne. 0) then
C
C     COMPUTE DETERMINANT AND INVERSE
C
C--sh-000831      CALL SGEDI(AB, ND, N, IPVT(1), DT, WORK(1), 11)
C--sh+000831>>>>>>>>>>
        call SGEDI(AB,ND,N,IPVT,DT,WORK(1),11)
C--sh+000831<<<<<<<<<<
        DET = DT(1) * (10.0**DT(2))
      end if
      end subroutine xminv
C****************************************************************************A
      subroutine SGEDI(A,LDA,N,IPVT,DET,WORK,JOB)
C--sh-000829      INTEGER LDA,N,IPVT(1),JOB
C--sh-000829      REAL A(LDA,1),DET(2),WORK(1)
C--sh+000829>>>>>>>>>>
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer LDA,N,IPVT(*),JOB
      real A(LDA,*),DET(2),WORK(*)
C
C.. Local Scalars ..
      integer I,J,K,KB,KP1,L,NM1
      real T,TEN
C
C.. External Calls ..
      external SAXPY, SSCAL, SSWAP
C
C.. Intrinsic Functions ..
      intrinsic ABS, MOD
C
C ... Executable Statements ...
C
C
C
C     COMPUTE DETERMINANT
C
      if (JOB/10 .ne. 0) then
        DET(1) = 1.0e0
        DET(2) = 0.0e0
        TEN = 10.0e0
        do I = 1,N
          if (IPVT(I) .ne. I) then
            DET(1) = -DET(1)
          end if
          DET(1) = A(I,I) * DET(1)
C        ...EXIT
          if (DET(1) .eq. 0.0e0) goto 1000
          do while (ABS(DET(1)) .lt. 1.0e0)
            DET(1) = TEN * DET(1)
            DET(2) = DET(2) - 1.0e0
          end do
          do while (ABS(DET(1)) .ge. TEN)
            DET(1) = DET(1) / TEN
            DET(2) = DET(2) + 1.0e0
          end do
        end do
      end if
C
C     COMPUTE INVERSE(U)
C
 1000 if (MOD(JOB,10) .eq. 0) return
      do K = 1,N
        A(K,K) = 1.0e0 / A(K,K)
        T = -A(K,K)
        call SSCAL(K-1,T,A(1,K),1)
        KP1 = K + 1
        if (N .ge. KP1) then
          do J = KP1,N
            T = A(K,J)
            A(K,J) = 0.0e0
            call SAXPY(K,T,A(1,K),1,A(1,J),1)
          end do
        end if
      end do
C
C        FORM INVERSE(U)*INVERSE(L)
C
      NM1 = N - 1
      if (NM1 .lt. 1) return
      do KB = 1,NM1
        K = N - KB
        KP1 = K + 1
        do I = KP1,N
          WORK(I) = A(I,K)
          A(I,K) = 0.0e0
        end do
        do J = KP1,N
          T = WORK(J)
          call SAXPY(N,T,A(1,J),1,A(1,K),1)
        end do
        L = IPVT(K)
        if (L .ne. K) then
          call SSWAP(N,A(1,K),1,A(1,L),1)
        end if
      end do
      end subroutine sgedi
C****************************************************************************A
      subroutine SGEFA(A,LDA,N,IPVT,INFO)
C--sh-000829      INTEGER LDA,N,IPVT(1),INFO
C--sh-000829      REAL A(LDA,1)
C--sh+000829>>>>>>>>>>
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
C.. In/Out Status: Read, Not Written ..
      integer LDA
C.. In/Out Status: Maybe Read, Maybe Written ..
      real A(LDA,*)
C.. In/Out Status: Read, Not Written ..
      integer N
C.. In/Out Status: Not Read, Maybe Written ..
      integer IPVT(*)
C.. In/Out Status: Not Read, Overwritten ..
      integer INFO
C
C.. Local Scalars ..
      integer i,J,K,KP1,L,NM1
      real T
C
C.. External Functions ..
      integer ISAMAX
      external ISAMAX
C
C.. External Calls ..
      external SSCAL
C
C ... Executable Statements ...
C
C
C
C     GAUSSIAN ELIMINATION WITH PARTIAL PIVOTING
C
      INFO = 0
      NM1 = N - 1
      if (NM1 .ge. 1) then
        do K = 1,NM1
          KP1 = K + 1
C
C        FIND L = PIVOT INDEX
C
          L = ISAMAX(N-K+1,A(K,K),1) + K - 1
          IPVT(K) = L
C
C        ZERO PIVOT IMPLIES THIS COLUMN ALREADY TRIANGULARIZED
C
          if (A(L,K) .eq. 0.0e0) then
            INFO = K
          else
C
C           INTERCHANGE IF NECESSARY
C
            if (L .ne. K) then
              T = A(L,K)
              A(L,K) = A(K,K)
              A(K,K) = T
            end if
C
C           COMPUTE MULTIPLIERS
C
            T = -1.0e0/A(K,K)
            call SSCAL(N-K,T,A(K+1,K),1)
C
C           ROW ELIMINATION WITH COLUMN INDEXING
C
            do J = KP1,N
              T = A(L,J)
              if (L .ne. K) then
                A(L,J) = A(K,J)
                A(K,J) = T
              end if
C--sh-000725               CALL SAXPY(N-K,T,A(K+1,K),1,A(K+1,J),1)
C--sh+000725>>>>>>>>>>
              if (t .ne. 0.0) then
                do i = k+1,n
                  a(i,j) = a(i,j) + t*a(i,k)
                end do
              end if
C--sh+000725<<<<<<<<<<
C
            end do
          end if
        end do
      end if
      IPVT(N) = N
      if (A(N,N) .eq. 0.0e0) then
        INFO = N
      end if
      end subroutine sgefa
C****************************************************************************A
      subroutine SGESL(A,LDA,N,IPVT,B,JOB)
C--sh-000829      INTEGER LDA,N,IPVT(1),JOB
C--sh-000829      REAL A(LDA,1),B(1)
C--sh+000829>>>>>>>>>>
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
C.. In/Out Status: Read, Not Written ..
      integer LDA
C.. In/Out Status: Maybe Read, Maybe Written ..
      real A(LDA,*)
C.. In/Out Status: Read, Not Written ..
      integer N
C.. In/Out Status: Maybe Read, Not Written ..
      integer IPVT(*)
C.. In/Out Status: Maybe Read, Maybe Written ..
      real B(*)
C.. In/Out Status: Read, Not Written ..
      integer JOB
C
C.. Local Scalars ..
      integer K,KB,L,NM1
      real T
C
C.. External Functions ..
      real SDOT
      external SDOT
C
C.. External Calls ..
      external SAXPY
C
C ... Executable Statements ...
C
C
      NM1 = N - 1
      if (JOB .ne. 0) then
C
C        JOB = NONZERO, SOLVE  TRANS(A) * X = B
C        FIRST SOLVE  TRANS(U)*Y = B
C
        do K = 1,N
          T = SDOT(K-1,A(1,K),1,B(1),1)
          B(K) = (B(K)-T) / A(K,K)
        end do
C
C        NOW SOLVE TRANS(L)*X = Y
C
        if (NM1 .lt. 1) return
        do KB = 1,NM1
          K = N - KB
          B(K) = B(K) + SDOT(N-K,A(K+1,K),1,B(K+1),1)
          L = IPVT(K)
          if (L .ne. K) then
            T = B(L)
            B(L) = B(K)
            B(K) = T
          end if
        end do
      else
C
C        JOB = 0 , SOLVE  A * X = B
C        FIRST SOLVE  L*Y = B
C
        if (NM1 .ge. 1) then
          do K = 1,NM1
            L = IPVT(K)
            T = B(L)
            if (L .ne. K) then
              B(L) = B(K)
              B(K) = T
            end if
            call SAXPY(N-K,T,A(K+1,K),1,B(K+1),1)
          end do
        end if
C
C        NOW SOLVE  U*X = Y
C
        do KB = 1,N
          K = N + 1 - KB
          B(K) = B(K) / A(K,K)
          T = -B(K)
          call SAXPY(K-1,T,A(1,K),1,B(1),1)
        end do
      end if
      end subroutine sgesl
!
!      end module blas3rf90
