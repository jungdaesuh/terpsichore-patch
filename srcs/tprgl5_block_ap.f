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

!   BLOCK TPRGL5
!      CONTAINS
CDIRD LIST
C----------------------------------------------------------------------C
C  20.07.88          LAST MODIFICATION 25.05.05   UHS: LHSMATM DATA D
C----------------------------------------------------------------------C
C
      subroutine LHSMAT(ni,ivac,lmns,llhspr,s,ftp,fpp,ftpp,fppp,ci,cj,
     &                  ql,ms,ns,c0,c1,c2,c3,c4,c5,c6,c9,a,b,c,d,e,f,
     &                  g,h,bl,bu,igreen)
C
C----------------------------------------------------------------------C
C     CALCULATE THE LHS MATRIX ELEMENTS
C----------------------------------------------------------------------C
C
C     THE BLOCK STRUCTURE OF THE LHS MATRIX
C
C    ___________________________________________________________
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |   B(LC,LR,I-1)    |    E(LC,LR,I)     |     C(LC,LR,I)    |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C    ___________________________________________________________
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |    F(LC,LR,I)     |    D(LC,LR,I)     |     G(LC,LR,I)    |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C    ___________________________________________________________
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |    A(LC,LR,I)     |    H(LC,LR,I)     |     B(LC,LR,I)    |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C    ___________________________________________________________
C
C----------------------------------------------------------------------C
C
C
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16,tpr_mode_product
      implicit none
C
C.. Formal Arguments ..
      integer lmns,ni,ivac,llhspr,ms(*),ns(*),igreen
      real s(0:*),ftp(*),fpp(*),ftpp(*),fppp(*),ci(*),cj(*),ql(*),
     &     c0(lmns,lmns,*),c1(lmns,lmns,*),c2(lmns,lmns,*),
     &     c3(lmns,lmns,*),c4(lmns,lmns,*),c5(lmns,lmns,*),
     &     c6(lmns,lmns,*),c9(lmns,lmns,*),a(lmns,lmns,*),
     &     b(lmns,lmns,0:*),c(lmns,lmns,*),d(lmns,lmns,*),
     &     e(lmns,lmns,*),f(lmns,lmns,*),g(lmns,lmns,*),h(lmns,lmns,*),
     &     bl(lmns,lmns,*),bu(lmns,lmns,*)
C
C.. Local Scalars ..
      integer i,LC,LR,niv,npr,nprocs
      real CMN,DMN,dsvar,fppfpp,ftpfpp,ftpftp,GBTS,PMN,RMN,SI,SIIC,SIIR,
     &     SIIS,sim,sip,T1,T2,T2DS,T4,T5,TDSS,tdsvac,tdsvsq
C
C ... Executable Statements ...
C
C
C      DIMENSION SG(192), SB(192)
C      DIMENSION CT1(192),CT2(192),CT3(192),CT4(192),CT5(192)
C      DIMENSION CT6(192),CT7(192),CT8(192),CT9(192),CT0(192)
C
      npr = 1
      nprocs = 1
      niv = ni + ivac
      do i = npr,niv,nprocs
        T2DS = 2.0 / (s(i)-s(i-1))
        TDSS = T2DS * T2DS
        SI = 0.5 * (s(i)+s(i-1))
        dsvar = ni * (s(i)-s(i-1))
C
CPERF SCALE C0...C9 WITH DSTAN= 1./ (NPER/NSTA) * DS
C
CPERF DSTAN = 1. / (NPER/NSTA) * DS
C
        if (i .gt. ni) then
C
C     MATRIX ELEMENTS IN THE VACUUM REGION TREATED AS PSEUDOPLASMA.
C
C      sip = 1. + dsvac * (i - ni) / max0(ivac,1)
C      sim = 1. + dsvac * (i - ni - 1.)/max0(ivac,1)
C
          sip = s(i)
          sim = s(i-1)
          dsvar = ni * (sip-sim)
          tdsvac = 2. / (sip-sim)
          tdsvsq = tdsvac * tdsvac
          fppfpp = fpp(ni+1) * fpp(ni+1)
          ftpfpp = 2. * ftp(ni+1) * fpp(ni+1)
          ftpftp = ftp(ni+1) * ftp(ni+1)
          do lc = 1,lmns
            pmn = ms(lc)*fpp(ni+1) - ns(lc)*ftp(ni+1)
            do lr = lc,lmns
              rmn = ms(lr)*fpp(ni+1) - ns(lr)*ftp(ni+1)
              a(lc,lr,i) =
     &          tdsvsq *
     &          (fppfpp*c6(lc,lr,i)+ftpfpp*c2(lc,lr,i)+
     &           ftpftp*c1(lc,lr,i))
              f(lc,lr,i) =
     &          tdsvac * rmn *
     &          (fpp(ni+1)*c4(lc,lr,i)+ftp(ni+1)*c5(lc,lr,i))
              f(lr,lc,i) =
     &          tdsvac * pmn *
     &          (fpp(ni+1)*c4(lr,lc,i)+ftp(ni+1)*c5(lr,lc,i))
              h(lc,lr,i) = pmn * rmn * c3(lc,lr,i)
              bu(lc,lr,i) =
     &          0.25 * (a(lc,lr,i)+f(lc,lr,i)+f(lr,lc,i)+h(lc,lr,i)) *
     &          dsvar
              bl(lc,lr,i) =
     &          0.25 * (a(lc,lr,i)-f(lc,lr,i)-f(lr,lc,i)+h(lc,lr,i)) *
     &          dsvar
              c(lc,lr,i) =
     &          0.25 * (-a(lc,lr,i)+f(lc,lr,i)-f(lr,lc,i)+h(lc,lr,i)) *
     &          dsvar
              c(lr,lc,i) =
     &          0.25 * (-a(lc,lr,i)-f(lc,lr,i)+f(lr,lc,i)+h(lc,lr,i)) *
     &          dsvar
              f(lc,lr,i) =
     &          tdsvac *
     &          (ms(lr)*(fpp(ni+1)*c2(lc,lr,i)+ftp(ni+1)*c1(lc,lr,i))+
     &           ns(lr)*(fpp(ni+1)*c6(lc,lr,i)+ftp(ni+1)*c2(lc,lr,i)))
              f(lr,lc,i) =
     &          tdsvac *
     &          (ms(lc)*(fpp(ni+1)*c2(lc,lr,i)+ftp(ni+1)*c1(lc,lr,i))+
     &           ns(lc)*(fpp(ni+1)*c6(lc,lr,i)+ftp(ni+1)*c2(lc,lr,i)))
              h(lc,lr,i) = pmn * (ms(lr)*c5(lr,lc,i)+ns(lr)*c4(lr,lc,i))
              h(lr,lc,i) = rmn * (ms(lc)*c5(lc,lr,i)+ns(lc)*c4(lc,lr,i))
              e(lc,lr,i) = 0.5 * (f(lc,lr,i)+h(lc,lr,i)) * dsvar
              e(lr,lc,i) = 0.5 * (f(lr,lc,i)+h(lr,lc,i)) * dsvar
              g(lc,lr,i) = 0.5 * (-f(lr,lc,i)+h(lr,lc,i)) * dsvar
              g(lr,lc,i) = 0.5 * (-f(lc,lr,i)+h(lc,lr,i)) * dsvar
              d(lc,lr,i) =
     &          (tpr_mode_product(ms(lc),ms(lr))*c1(lc,lr,i)+
     &           tpr_mode_product(ns(lc),ns(lr))*c6(lc,lr,i)+
     &          (tpr_mode_product(ms(lc),ns(lr))+
     &           tpr_mode_product(ms(lr),ns(lc)))*c2(lc,lr,i)) * dsvar
              d(lr,lc,i) = d(lc,lr,i)
              f(lc,lr,i) = e(lr,lc,i)
              f(lr,lc,i) = e(lc,lr,i)
              h(lc,lr,i) = g(lr,lc,i)
              h(lr,lc,i) = g(lc,lr,i)
              a(lc,lr,i) = c(lr,lc,i)
              a(lr,lc,i) = c(lc,lr,i)
            end do
          end do
C
C     MATRIX ELEMENTS AT CONDUCTING WALL BOUNDARY IN THE VACUUM.
C
          if (i .eq. niv) then
            do lc = 1,lmns
              do lr = 1,lmns
                c(lc,lr,niv) = 0.
                g(lc,lr,niv) = 0.
                bl(lc,lr,niv) = 0.
                b(lc,lr,niv) = 0.
                h(lc,lr,niv) = 0.
                a(lc,lr,niv) = 0.
              end do
            end do
            do lc = 1,lmns
              bl(lc,lc,niv) = -3.0
              b(lc,lc,niv) = -4.0
            end do
          end if
C
          if (LLHSPR .eq. 9) then
 1000       format (/'   LHSMAT:       A,C,D,E,F,G,H,BL,BU',/)
C
            write (iunit_16,1000)
Cpara 1000 FORMAT(/'   LHSMAT:       B,A,C,D,E,F,G,H,BL,BU',/)
Cpara      I = 0
Cpara      WRITE (16,1001)   B(1,1,0),B(1,2,0),B(2,1,0),B(2,2,0),I
Cpara      WRITE (16,1002)
 1001       format (1x,1p4e14.6,i6)
C
            write (iunit_16,1001) A(1,1,I), A(1,2,I), A(2,1,I), A(2,2,I), I
            write (iunit_16,1001) C(1,1,I), C(1,2,I), C(2,1,I), C(2,2,I), I
            write (iunit_16,1001) D(1,1,I), D(1,2,I), D(2,1,I), D(2,2,I), I
            write (iunit_16,1001) E(1,1,I), E(1,2,I), E(2,1,I), E(2,2,I), I
            write (iunit_16,1001) F(1,1,I), F(1,2,I), F(2,1,I), F(2,2,I), I
            write (iunit_16,1001) G(1,1,I), G(1,2,I), G(2,1,I), G(2,2,I), I
            write (iunit_16,1001) H(1,1,I), H(1,2,I), H(2,1,I), H(2,2,I), I
            write (iunit_16,1001)
     &            BL(1,1,I), BL(1,2,I), BL(2,1,I), BL(2,2,I), I
            write (iunit_16,1001)
     &            BU(1,1,I), BU(1,2,I), BU(2,1,I), BU(2,2,I), I
C
C--sh-000831 400  continue
 1002       format (/)
            write (iunit_16,1002)
          end if
        else
C
C     MATRIX ELEMENTS AT THE INNERMOST FLUX SURFACE
          if (i .eq. 1) then
C      SI = (I-.5) * DS
C
            T1 = FPP(I)*CJ(I) - FTP(I)*CI(I)
            T2 = FPP(I)*FTPP(I) - FTP(I)*FPPP(I)
            T4 = CJ(I)*FPPP(I) - CI(I)*FTPP(I)
            T5 = T1 / SI
            GBTS = TDSS * T1
C
            do LC = 1,LMNS
C
              SIIC = 0.5 * dsvar / SI**QL(LC)
              PMN = MS(LC)*FPP(I) - NS(LC)*FTP(I)
              CMN = MS(LC)*CI(I) - NS(LC)*CJ(I)
C      WRITE (16,*) LC,PMN,CMN
CPERF PMN = TPI * PMN
CPERF CMN = TPI * CMN
CPERF TPMC= TPI * MS(LC)
C      WRITE (16,*) LC,PMN,CMN
C
              do LR = LC,LMNS
C
                SIIR = 0.5 * dsvar / SI**QL(LR)
                SIIS = SIIC * SIIR / dsvar
                RMN = MS(LR)*FPP(I) - NS(LR)*FTP(I)
                DMN = MS(LR)*CI(I) - NS(LR)*CJ(I)
C
                A(LC,LR,I) =
     &            T2DS *
     &            (RMN*C1(LC,LR,I)+PMN*C1(LR,LC,I)-2.*C2(LC,LR,I)-
     &             (2.*T4-(QL(LC)+QL(LR))*T5)*C0(LC,LR,I))
                F(LC,LR,I) = GBTS * C0(LC,LR,I)
C
                B(LC,LR,I-1) = 0.
                Bl(LC,LR,I) = (F(LC,LR,I)-A(LC,LR,I)+C9(LC,LR,I)) * SIIS
Cpara      BL(LC,LR,I)  = B(LC,LR,I)
Cpara      BL(LR,LC,I)  = B(LC,LR,I)
                C(LC,LR,I) = 0.
                C(LR,LC,I) = 0.
C
                G(LC,LR,I) =
     &            SIIR *
     &            (+T2DS*CMN*C0(LC,LR,I) + (PMN *
     &             (RMN*C4(LC,LR,I) - T1*C5(LC,LR,I) - T2*C6(LC,LR,I))
     &           + CMN * (C2(LC,LR,I) - RMN * C1(LC,LR,I)
     &                      + (T4-QL(LR)*T5) * C0(LC,LR,I))) / T1)
!
                G(LR,LC,I) =
     &            SIIC *
     &            (+T2DS*DMN*C0(LC,LR,I) + (RMN *
     &             (PMN*C4(LR,LC,I) - T1*C5(LC,LR,I) - T2*C6(LC,LR,I))
     &           + DMN * (C2(LC,LR,I) - PMN * C1(LR,LC,I)
     &                      + (T4-QL(LC)*T5) * C0(LC,LR,I))) / T1)
!
C     WRITE (16,1003)SIIR * ( +T2DS * CMN * C0(LC,LR,I)),
C    >             SIIR*  CMN * (PP(I)*C2(LC,LR,I))/T1,
C    >           - SIIR*  CMN * (T4+QL(LR)*T5) * C0(LC,LR,I)/T1,
C    >           - SIIR * PMN * (C5(LC,LR,I)) /T1,
C    >           - SIIR * PMN * (C6(LC,LR,I)*T2)/T1,I
C      CT1(I) =       SIIR * ( +T2DS * CMN * C0(LC,LR,I))
C      CT2(I) =     SIIR*  CMN * (PP(I)*C2(LC,LR,I))/T1
C      CT3(I) =   - SIIR*  CMN * (T4+QL(LR)*T5) * C0(LC,LR,I)/T1
C      CT4(I) =   - SIIR * PMN * (C5(LC,LR,I)) /T1
C      CT5(I) =   - SIIR * PMN * (C6(LC,LR,I)*T2)/T1
C 1003 FORMAT(1X,1P5E15.6,I3)
C
                E(LR,LC,I) = 0.
                E(LC,LR,I) = 0.
                BU(LC,LR,I) = 0.
Cpara      BU(LR,LC,I)  = 0.
C
                D(LC,LR,I) =
     &            (PMN*RMN*C6(LC,LR,I)+CMN*DMN*C0(LC,LR,I)) / T1 * dsvar
C
C     FILL IN THE ELEMENTS BELOW THE DIAGONAL
C
                BU(LC,LC,I) = -1.0
                B(LR,LC,I-1) = 0.
                B(LC,LC,I-1) = -2.0
                D(LR,LC,I) = D(LC,LR,I)
C     WRITE (16,1009)LC,LR,D(LC,LR,I),PMN*RMN*C6(LC,LR,I)/T1,
C    $ CMN*DMN*C0(LC,LR,I)/T1,I
C 1009 FORMAT (2I2,1P3E15.6,I4)
                F(LC,LR,I) = 0.
                F(LR,LC,I) = 0.
                A(LC,LR,I) = 0.
                A(LR,LC,I) = 0.
                H(LC,LR,I) = G(LR,LC,I)
                H(LR,LC,I) = G(LC,LR,I)
              end do
C      WRITE (16,*) LC,PMN,CMN
CPERF PMN = TPI * PMN
CPERF CMN = TPI * CMN
CPERF TPMC= TPI * MS(LC)
C      WRITE (16,*) LC,PMN,CMN
C
            end do
          else
C     MATRIX ELEMENTS IN THE BULK PLASMA REGION
C
Cpara      DO 200 I = 2,NI-1
C
C      SI = (I-.5) * DS
            T1 = FPP(I)*CJ(I) - FTP(I)*CI(I)
            T2 = FPP(I)*FTPP(I) - FTP(I)*FPPP(I)
            T4 = CJ(I)*FPPP(I) - CI(I)*FTPP(I)
            T5 = T1 / SI
            GBTS = TDSS * T1
C
            do LC = 1,LMNS
C
              SIIC = 0.5 * dsvar / SI**QL(LC)
              PMN = MS(LC)*FPP(I) - NS(LC)*FTP(I)
              CMN = MS(LC)*CI(I) - NS(LC)*CJ(I)
C
              do LR = LC,LMNS
C
                SIIR = 0.5 * dsvar / SI**QL(LR)
                SIIS = SIIC * SIIR / dsvar
                RMN = MS(LR)*FPP(I) - NS(LR)*FTP(I)
                DMN = MS(LR)*CI(I) - NS(LR)*CJ(I)
C
                A(LC,LR,I) =
     &            T2DS *
     &            (RMN*C1(LC,LR,I)+PMN*C1(LR,LC,I)-2.*C2(LC,LR,I)-
     &             (2.*T4-(QL(LC)+QL(LR))*T5)*C0(LC,LR,I))
                F(LC,LR,I) = GBTS * C0(LC,LR,I)
C
                BU(LC,LR,I) = (F(LC,LR,I)+A(LC,LR,I)+C9(LC,LR,I)) * SIIS
Cpara      BU(LR,LC,I)  = BU(LC,LR,I)
Cpara      B(LC,LR,I-1) = B(LC,LR,I-1) + BU(LC,LR,I)
                Bl(LC,LR,I) = (F(LC,LR,I)-A(LC,LR,I)+C9(LC,LR,I)) * SIIS
Cpara      BL(LC,LR,I)  = B(LC,LR,I)
Cpara      BL(LR,LC,I)  = B(LC,LR,I)
                C(LC,LR,I) =
     &            SIIS *
     &            (-F(LC,LR,I)+C9(LC,LR,I)+
     &             T2DS*
     &             (RMN*C1(LC,LR,I)-PMN*C1(LR,LC,I)+
     &              (QL(LR)-QL(LC))*T5*C0(LC,LR,I)))
                C(LR,LC,I) =
     &            C(LC,LR,I) -
     &            2.*T2DS*SIIS*
     &            (RMN*C1(LC,LR,I)-PMN*C1(LR,LC,I)+
     &             (QL(LR)-QL(LC))*T5*C0(LC,LR,I))
C
                E(LC,LR,I) =
     &            SIIC *
     &            (-T2DS*DMN*C0(LC,LR,I) + (RMN *
     &             (PMN*C4(LR,LC,I) - T1*C5(LC,LR,I) - T2*C6(LC,LR,I))
     &           + DMN * (C2(LC,LR,I) - PMN * C1(LR,LC,I)
     &                      + (T4-QL(LC)*T5) * C0(LC,LR,I))) / T1)
C
                G(LC,LR,I) =
     &            SIIR *
     &            (+T2DS*CMN*C0(LC,LR,I) + (PMN *
     &             (RMN*C4(LC,LR,I) - T1*C5(LC,LR,I) - T2*C6(LC,LR,I))
     &           + CMN * (C2(LC,LR,I) - RMN * C1(LC,LR,I)
     &                      + (T4-QL(LR)*T5) * C0(LC,LR,I))) / T1)
C
                G(LR,LC,I) = E(LC,LR,I) + 2.*T2DS*SIIC*DMN*C0(LC,LR,I)
C     WRITE (16,1003)SIIR * ( +T2DS * CMN * C0(LC,LR,I)),
C    >             SIIR*  CMN * (PP(I)*C2(LC,LR,I))/T1,
C    >           - SIIR*  CMN * (T4+QL(LR)*T5) * C0(LC,LR,I)/T1,
C    >           - SIIR * PMN * (C5(LC,LR,I)) /T1,
C    >           - SIIR * PMN * (C6(LC,LR,I)*T2)/T1,I
C      CT1(I) =       SIIR * ( +T2DS * CMN * C0(LC,LR,I))
C      CT2(I) =     SIIR*  CMN * (PP(I)*C2(LC,LR,I))/T1
C      CT3(I) =   - SIIR*  CMN * (T4+QL(LR)*T5) * C0(LC,LR,I)/T1
C      CT4(I) =   - SIIR * PMN * (C5(LC,LR,I)) /T1
C      CT5(I) =   - SIIR * PMN * (C6(LC,LR,I)*T2)/T1
                E(LR,LC,I) = G(LC,LR,I) - 2.*T2DS*SIIR*CMN*C0(LC,LR,I)
C
                D(LC,LR,I) =
     &            (PMN*RMN*C6(LC,LR,I)+CMN*DMN*C0(LC,LR,I)) / T1 * dsvar
C
C     FILL IN THE ELEMENTS BELOW THE DIAGONAL
C
Cpara      B(LR,LC,I-1) = B(LC,LR,I-1)
                D(LR,LC,I) = D(LC,LR,I)
                F(LC,LR,I) = E(LR,LC,I)
                F(LR,LC,I) = E(LC,LR,I)
                A(LC,LR,I) = C(LR,LC,I)
                A(LR,LC,I) = C(LC,LR,I)
                H(LC,LR,I) = G(LR,LC,I)
                H(LR,LC,I) = G(LC,LR,I)
              end do
C
            end do
          end if
C
          if (ivac.eq.0 .and. i.eq.ni .and. igreen.eq.0) then
C     MATRIX ELEMENTS ON OUTERMOST FLUX SURFACE(fixed boundary case)
            do lc = 1,lmns
              do lr = 1,lmns
                c(lc,lr,ni) = 0.
                g(lc,lr,ni) = 0.
                bl(lc,lr,ni) = 0.
                b(lc,lr,ni) = 0.
                h(lc,lr,ni) = 0.
                a(lc,lr,ni) = 0.
              end do
            end do
            do lc = 1,lmns
              bl(lc,lc,ni) = -3.0
              b(lc,lc,ni) = -4.0
            end do
          end if
C
          if (LLHSPR .eq. 9) then
C
            write (iunit_16,1000)
C
Cpara      DO 400 I = 1,NI
C
Cpara      WRITE (16,1001)  B(1,1,I), B(1,2,I), B(2,1,I), B(2,2,I),I
            write(iunit_16,1001)A(1,1,I), A(1,2,I), A(2,1,I), A(2,2,I),I
            write(iunit_16,1001)C(1,1,I), C(1,2,I), C(2,1,I), C(2,2,I),I
            write(iunit_16,1001)D(1,1,I), D(1,2,I), D(2,1,I), D(2,2,I),I
            write(iunit_16,1001)E(1,1,I), E(1,2,I), E(2,1,I), E(2,2,I),I
            write(iunit_16,1001)F(1,1,I), F(1,2,I), F(2,1,I), F(2,2,I),I
            write(iunit_16,1001)G(1,1,I), G(1,2,I), G(2,1,I), G(2,2,I),I
            write(iunit_16,1001)H(1,1,I), H(1,2,I), H(2,1,I), H(2,2,I),I
            write(iunit_16,1001)
     &            BL(1,1,I), BL(1,2,I), BL(2,1,I), BL(2,2,I), I
            write (iunit_16,1001)
     &            BU(1,1,I), BU(1,2,I), BU(2,1,I), BU(2,2,I), I
C      SG(I) = (I-0.5)*DS      * G(1,1,I)
C      SB(I) =((I-0.5)*DS)**2 * BL(1,1,I)
C
            write (iunit_16,1002)
          end if
        end if
      end do
      end subroutine lhsmat
C----------------------------------------------------------------------C
C  21.07.88          LAST MODIFICATION 14.07.16   UHS:  FOURIN  DATA D
C----------------------------------------------------------------------C
C
      subroutine FOURIN(ni,ivac,njk,lmns,lss,nper,mmaxdf,nmaxdf,llhspr,
     &                  lssd,lssl,dtdp,cospar,cospr2,s,ftp,fpp,ftpp,fppp
     &                 ,ci,cj,cip,cjp,pp,ql,ms,ns,lsx,bjac,bjacs,gssu,
     &                  sigbs,gparp,gperp,sigmab,taub,pphotj,parjp,
     &                parkur,gssl,gstl,gspl,gttl,gtpl,gppl,tss,tsc,C0,C1
     &                 ,C2,C3,C4,C5,C6,C7,c8,c9,c10,c11,cna,cnb,modelk)
C
C----------------------------------------------------------------------C
C     COMPUTE FOURIER INTEGRALS FOR LHS MATRIX ELEMENTS
C     AND RHS MATRIX ELEMENTS WITH FULL KINETIC ENERGY
C----------------------------------------------------------------------C
C
C
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16
      implicit none
C
C.. Formal Arguments ..
      integer njk,lssd,lssl,lmns,ni,ivac,lss,nper,llhspr,ms(*),ns(*),
     &       mmaxdf,nmaxdf,lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1),modelk
!     &        lsx(-55:263,-42:42,0:1),modelk
!     &        lsx(-36:72,-42:42,0:1),modelk
      real dtdp,cospar,cospr2,s(0:*),ftp(*),fpp(*),ftpp(*),fppp(*),
     &     ci(*),cj(*),cip(*),cjp(*),pp(*),ql(*),bjac(njk,0:*),
     &     bjacs(njk,0:*),gssu(njk,0:*),sigbs(njk,0:*),gssl(njk,0:*),
     &     gstl(njk,0:*),gspl(njk,0:*),gttl(njk,0:*),gtpl(njk,0:*),
     &     gppl(njk,0:*),tss(lssd,*),tsc(max(lssl,lssd),*),
     &     c0(lmns,lmns,*),c1(lmns,lmns,*),c2(lmns,lmns,*),
     &     c3(lmns,lmns,*),c4(lmns,lmns,*),c5(lmns,lmns,*),
     &     c6(lmns,lmns,*),c7(lmns,lmns,*),c8(lmns,lmns,*),
     &     c9(lmns,lmns,*),cna(6,0:*),cnb(6,0:*)
!      real, dimension(NJK) :: A0  ,A1  ,A2  ,A3  ,A4  ,A5  ,A6  ,A7
      real, dimension(NJK,NI) :: GPARP ,GPERP ,SIGMAB ,TAUB ,PPHOTJ ,
     &                           PARJP ,PARKUR
      real, dimension(lmns,lmns,ni) :: C10, C11
      real, dimension(:), allocatable :: A0, A1 , A2 , A3 , A4 , A5, A6,
     &                                   A7, A8 , A10, A11

C
C.. Local Scalars ..
      integer I,jk,lc,ld,lmd,lmp,lp,lr,ndd,ndp,niv,npr,nprocs
      real PMN,RMN,SI,T0,T2,T3,T4,T8
      REAL :: SIGTAU ,PGRADT  ,GSPLM  ,SQGBSQ
C
C.. Intrinsic Functions ..
      intrinsic ABS, MIN, mod
C
C ... Executable Statements ...
C
 1000 format (/,'   FOURIN',i5,/)
C
      allocate( A0(NJK), A1(NJK), A2(NJK), A3(NJK) , A4(NJK) ,A5(NJK) ,
     &          A6(NJK), A7(NJK), A8(NJK), A10(NJK), A11(NJK))
!      allocate( C11(LMNS,LMNS,NI))
      write (iunit_16,1000) LMNS
C
      npr = 1
      nprocs = 1
      niv = ni + ivac
      do I = NPR,NIV,NPROCS
C
C--sh-000831      lmns4 = 4*lmns
        if (i .gt. ni) then
!
!...IN PSEUDOPLASMA VACUUM DOMAIN
C
C     THE COEFFICIENTS IN THE PSEUDO-VACUUM
C
C     COMPUTE FOURIER INTEGRALS OVER NSTA EQUILIBRIUM PERIODS
C
          do lr = 0,lss
            cna(1,lr) = 0.
            cna(2,lr) = 0.
            cna(3,lr) = 0.
            cnb(1,lr) = 0.
            cnb(2,lr) = 0.
            cnb(3,lr) = 0.
          end do
C
C--sh-000831      lmns3 = 3*lmns
C      do 540 lc  = 1,lss
C      do 540 nst = 1,nsta
C      do 540 jk  = 1,njk
C      jks = (nst-1)*njk + jk
C      flga(lc,1,jks) = gppl(jk,i) * tss(jks,lc)
C      flga(lc,2,jks) = gtpl(jk,i) * tss(jks,lc)
C      flga(lc,3,jks) = gttl(jk,i) * tss(jks,lc)
C      flga(lc,4,jks) = 0.
C 540  continue
C
C      call mxm(flga,lmns4,tss,njks,cna,lmns)
C
C
          do jk = 1,njk
            do lr = 1,lss
              cna(1,lr) = cna(1,lr) + gppl(jk,i)*tsc(lr,jk)
              cna(2,lr) = cna(2,lr) + gtpl(jk,i)*tsc(lr,jk)
              cna(3,lr) = cna(3,lr) + gttl(jk,i)*tsc(lr,jk)
            end do
          end do
C
C      do 545 lc  = 1,lmns
C      do 545 nst = 1,nsta
C      do 545 jk  = 1,njk
C      jks = (nst-1)*njk + jk
C      flga(lc,1,jks) = gstl(jk,i) * tss(jks,lc)
C      flga(lc,2,jks) = gssl(jk,i) * tsc(jks,lc)
C      flga(lc,3,jks) = gssu(jk,i) * tss(jks,lc)
C      flga(lc,4,jks) = 0.
C 545  continue
C
C      call mxm(flga,lmns4,tsc,njks,cnb,lmns)
C
          do jk = 1,njk
            do lr = 1,lss
              cnb(1,lr) = cnb(1,lr) + gstl(jk,i)*tss(lr,jk)
              cnb(2,lr) = cnb(2,lr) + gssl(jk,i)*tsc(lr,jk)
              cnb(3,lr) = cnb(3,lr) + gssu(jk,i)*tss(lr,jk)
            end do
          end do
C
C..MAP CNA AND CNB INTO THE C0, C1, C2, etc.
C
          do lc = 1,lmns
            do lr = 1,lmns
              lmd = MIN(1,ABS(mod(ns(lc)-ns(lr),nper)))
              lmp = MIN(1,ABS(mod(ns(lc)+ns(lr),nper)))
              ndd = (ns(lc)-ns(lr)) / nper
              ndp = (ns(lc)+ns(lr)) / nper
              ld = lsx(ms(lc)-ms(lr),ndd,lmd)
              lp = lsx(ms(lc)+ms(lr),ndp,lmp)
              c1(lc,lr,i) = dtdp * (cna(1,ld)-cospar*cna(1,lp))
              c2(lc,lr,i) = dtdp * (cna(2,ld)-cospar*cna(2,lp))
              c6(lc,lr,i) = dtdp * (cna(3,ld)-cospar*cna(3,lp))
C
              c4(lc,lr,i) = dtdp * (cnb(1,ld)+cospar*cnb(1,lp))
              c3(lc,lr,i) = dtdp * (cnb(2,ld)+cospar*cnb(2,lp))
              c5(lc,lr,i) = dtdp * (cnb(3,ld)+cospar*cnb(3,lp))
            end do
          end do
C
          if (LLHSPR .eq. 9) then
C--sh-000831  300 CONTINUE
 1001       format (1x,1p4e14.6,i6)
            write (iunit_16,1001)
     &            C1(1,1,I), C1(1,2,I), C1(2,1,I), C1(2,2,I), I
            write (iunit_16,1001)
     &            C2(1,1,I), C2(1,2,I), C2(2,1,I), C2(2,2,I), I
            write (iunit_16,1001)
     &            C3(1,1,I), C3(1,2,I), C3(2,1,I), C3(2,2,I), I
            write (iunit_16,1001)
     &            C4(1,1,I), C4(1,2,I), C4(2,1,I), C4(2,2,I), I
            write (iunit_16,1001)
     &            C5(1,1,I), C5(1,2,I), C5(2,1,I), C5(2,2,I), I
            write (iunit_16,1001)
     &            C6(1,1,I), C6(1,2,I), C6(2,1,I), C6(2,2,I), I
 1002       format (//)
            write (iunit_16,1002)
          end if
        else
!
!...IN PLASMA DOMAIN
!
C      SI = (I-.5) * DS
          SI = 0.5 * (s(i)+s(i-1))
          T0 = FPP(I) * FTPP(I) - FTP(I) * FPPP(I)
          SQGBSQ = CJ(I)*FPP(I) - CI(I)*FTP(I)
          T2 = T0 / SQGBSQ
          T3 = T0 * T0 / SQGBSQ
          T4 = (CJ(I) * FPPP(I) - CI(I) * FTPP(I)) / SQGBSQ
          T8 = CJ(I)*FPPP(I)-CI(I)*FTPP(I)+CJP(I)*FPP(I)-CIP(I)*FTP(I)
!...   INITIALISE
      DO JK=1,NJK
         A0 (JK) = 0.
         A1 (JK) = 0.
         A2 (JK) = 0.
         A3 (JK) = 0.
         A4 (JK) = 0.
         A5 (JK) = 0.
         A6 (JK) = 0.
         A7 (JK) = 0.
         A8 (JK) = 0.
         A10(JK) = 0.
         A11(JK) = 0.
      END DO
!
!...  FUNCTIONS REQUIRED TO BE EVALUATED FOR FULLY INTERACTING KO MODEL
!...  NOTE THAT GSPLM CAN BE FROM EITHER MAGNETIC OR GEOMETRIC CONSTRUCTION OF B_s
!
      IF (MODELK == 1) THEN      ! KO MODEL WITH REDUCED KINETIC ENERGY
       DO JK=1,NJK
         SIGTAU = SIGMAB(JK,I) / TAUB(JK,I)
         GSPLM = (SIGBS(JK,I) / SIGMAB(JK,I) -FPP(I)*GSTL(JK,I)) /FTP(I)
         PGRADT = BJAC(JK,I) * PP(I) * (1. + SIGTAU) + GPARP(JK,I)
     &           + SIGTAU * GPERP(JK,I)
         A0(JK) = 1.0 / SIGTAU
         A1(JK) = SIGBS(JK,I) / SIGTAU
         A2(JK) = PP(I) * BJAC(JK,I) + GPERP(JK,I)
         A3(JK) = SIGMAB(JK,I) * GSSL(JK,I)
     &           - (1.-1./SIGTAU) * SIGBS(JK,I) * SIGBS(JK,I) / SQGBSQ
         A4(JK) = SIGMAB(JK,I) * (CI(I) * GSTL(JK,I) + CJ(I) * GSPLM)
         A5(JK) = PARKUR(JK,I)
         A6(JK) = GSSU(JK,I)
         A7(JK) = 1./(1.+SIGTAU) * PGRADT * BJACS(JK,I)
     &          - (1./(1.+SIGTAU) * (GPARP(JK,I) - GPERP(JK,I)) *
     &            (PGRADT + T8)  + SIGBS(JK,I) * PPHOTJ(JK,I)) / SQGBSQ
       END DO
      ELSE IF (MODELK == 0) THEN   ! NI MODEL WITH REDUCED KINETIC ENERGY
       DO JK=1,NJK
         GSPLM = (SIGBS(JK,I) / SIGMAB(JK,I) -FPP(I)*GSTL(JK,I)) /FTP(I)
         A0(JK) = 1.0 / SIGMAB(JK,I)
         A1(JK) = SIGBS(JK,I) / SIGMAB(JK,I)
         A2(JK) = PP(I) * BJAC(JK,I)
         A3(JK) = GSSL(JK,I)
         A4(JK) = CI(I) * GSTL(JK,I) + CJ(I) * GSPLM
         A5(JK) = PARJP(JK,I)
         A6(JK) = GSSU(JK,I) / SIGMAB(JK,I)
         A7(JK) = PP(I) * BJAC(JK,I) * BJACS(JK,I)
       END DO
      ELSE IF (MODELK == 3) THEN    ! KO MODEL WITH PHYSICAL KINETIC ENERGY
       DO JK=1,NJK
         SIGTAU = SIGMAB(JK,I) / TAUB(JK,I)
         GSPLM = (SIGBS(JK,I) / SIGMAB(JK,I) -FPP(I)*GSTL(JK,I)) /FTP(I)
         PGRADT = BJAC(JK,I) * PP(I) * (1. + SIGTAU) + GPARP(JK,I)
     &           + SIGTAU * GPERP(JK,I)
         A0(JK) = 1.0 / SIGTAU
         A1(JK) = SIGBS(JK,I) / SIGTAU
         A2(JK) = PP(I) * BJAC(JK,I) + GPERP(JK,I)
         A3(JK) = SIGMAB(JK,I) * GSSL(JK,I)
     &           - (1.-1./SIGTAU) * SIGBS(JK,I) * SIGBS(JK,I) / SQGBSQ
         A4(JK) = SIGMAB(JK,I) * (CI(I) * GSTL(JK,I) + CJ(I) * GSPLM)
         A5(JK) = PARKUR(JK,I)
         A6(JK) = GSSU(JK,I)
         A7(JK) = 1./(1.+SIGTAU) * PGRADT * BJACS(JK,I)
     &          - (1./(1.+SIGTAU) * (GPARP(JK,I) - GPERP(JK,I)) *
     &            (PGRADT + T8)  + SIGBS(JK,I) * PPHOTJ(JK,I)) / SQGBSQ
         A8(JK) = BJAC(JK,I) * BJAC(JK,I) * GSSL(JK,I)
         A10(JK) = BJAC(JK,I) * BJAC(JK,I) * A6(JK) / SQGBSQ
         A11(JK)= - BJAC(JK,I) * BJAC(JK,I) *
     &            (CI(I) * GSTL(JK,I) + CJ(I) * GSPL(JK,I)) / SQGBSQ
!     &            (CI(I) * GSTL(JK,I) + CJ(I) * GSPLM) / SQGBSQ
       END DO
      ELSE IF (MODELK == 2) THEN    ! NI MODEL WITH PHYSICAL KINETIC ENERGY
       DO JK=1,NJK
         GSPLM = (SIGBS(JK,I) / SIGMAB(JK,I) -FPP(I)*GSTL(JK,I)) /FTP(I)
         A0(JK) = 1.0 / SIGMAB(JK,I)
         A1(JK) = SIGBS(JK,I) / SIGMAB(JK,I)
         A2(JK) = PP(I) * BJAC(JK,I)
         A3(JK) = GSSL(JK,I)
         A4(JK) = CI(I) * GSTL(JK,I) + CJ(I) * GSPLM
         A5(JK) = PARJP(JK,I)
         A6(JK) = GSSU(JK,I) / SIGMAB(JK,I)
         A7(JK) = PP(I) * BJAC(JK,I) * BJACS(JK,I)
         A8(JK) = BJAC(JK,I) * BJAC(JK,I) * GSSL(JK,I)
         A10(JK) = BJAC(JK,I) * BJAC(JK,I) * A6(JK) / SQGBSQ
         A11(JK)= - BJAC(JK,I) * BJAC(JK,I) *
     &            (CI(I) * GSTL(JK,I) + CJ(I) * GSPL(JK,I)) / SQGBSQ
!     &            (CI(I) * GSTL(JK,I) + CJ(I) * GSPLM) / SQGBSQ
       END DO
      END IF
C
C     COMPUTE FOURIER INTEGRALS OVER NSTA EQUILIBRIUM PERIODS
C
          do lr = 0,lss
            cna(1,lr) = 0.
            cna(2,lr) = 0.
            cna(3,lr) = 0.
            cna(4,lr) = 0
            cna(5,lr) = 0.
            cna(6,lr) = 0.
            cnb(1,lr) = 0.
            cnb(2,lr) = 0.
            cnb(3,lr) = 0.
            cnb(4,lr) = 0.
            cnb(5,lr) = 0.
            cnb(6,lr) = 0.
          end do
C
C      do 240 lc  = 1,lmns
C      do 240 nst = 1,nsta
C      do 240 jk  = 1,njk
C      jks = (nst-1)*njk + jk
C      flga(lc,1,jks) = bjac (jk,i) * tss(jks,lc)
C      flga(lc,2,jks) = gssu (jk,i) * tss(jks,lc)
C      flga(lc,3,jks) = bjacs(jk,i) * tss(jks,lc)
C      flga(lc,4,jks) = 0.
C 240  continue
C
C      call mxm(flga,lmns4,tss,njks,cna,lmns)
C
Cmxm      do 242 lc=1,lmns
          do jk = 1,njk
            do lr = 1,lss
              cna(1,lr) = cna(1,lr) + a2(jk)*tsc(lr,jk)
              cna(2,lr) = cna(2,lr) + a6(jk)*tsc(lr,jk)
              cna(3,lr) = cna(3,lr) + a7(jk)*tsc(lr,jk)
              cna(4,lr) = cna(4,lr) + a5(jk)*tsc(lr,jk)
              cna(5,lr) = cna(5,lr) + bjac(jk,i)*tsc(lr,jk)
              cna(6,lr) = cna(6,lr) + a0(jk)*tsc(lr,jk)
            end do
          end do
C
C      do 245 lc  = 1,lmns
C      do 245 nst = 1,nsta
C      do 245 jk  = 1,njk
C      jks = (nst-1)*njk + jk
C      flga(lc,1,jks) = sigbs(jk,i) * tss(jks,lc)
C      flga(lc,2,jks) = gssl (jk,i) * tsc(jks,lc)
C      flga(lc,3,jks) = gstl (jk,i) * tss(jks,lc)
C      flga(lc,4,jks) = bjac (jk,i) * tsc(jks,lc)
C 245  continue
C
C      call mxm(flga,lmns4,tsc,njks,cnb,lmns)
C
Cmxm      do 246 lc=1,lmns
          do jk = 1,njk
            do lr = 1,lss
              cnb(1,lr) = cnb(1,lr) + a1(jk)*tss(lr,jk)
              cnb(3,lr) = cnb(3,lr) + a4(jk)*tss(lr,jk)
              cnb(4,lr) = cnb(4,lr) + a10(jk)*tss(lr,jk)
              cnb(2,lr) = cnb(2,lr) + a3(jk)*tsc(lr,jk)
              cnb(5,lr) = cnb(5,lr) + a8(jk)*tsc(lr,jk)
              cnb(6,lr) = cnb(6,lr) + a11(jk)*tsc(lr,jk)
            end do
          end do
C
C..MAP CNA AND CNB INTO THE C0, C1, C2, etc.
C..   C8,  C10 AND C11 ARE THE COEFFICIENTS FIR THE NEAR PHYSICAL KINETIC ENERGY
C
          IF (MODELK > 1) THEN           !  PHYSICAL KINETIC ENERGY LOOPS
          do lc = 1,lmns
            do lr = 1,lmns
              lmd = MIN(1,ABS(mod(ns(lc)-ns(lr),nper)))
              lmp = MIN(1,ABS(mod(ns(lc)+ns(lr),nper)))
              ndd = (ns(lc)-ns(lr)) / nper
              ndp = (ns(lc)+ns(lr)) / nper
              ld = lsx(ms(lc)-ms(lr),ndd,lmd)
              lp = lsx(ms(lc)+ms(lr),ndp,lmp)
!              c0(lc,lr,i) = 0.
              c2(lc,lr,i) = dtdp * (cna(1,ld)-cospar*cna(1,lp))
              c6(lc,lr,i) = dtdp * (cna(2,ld)-cospar*cna(2,lp))
              c7(lc,lr,i) = dtdp * (cna(3,ld)-cospar*cna(3,lp))
              c5(lc,lr,i) = dtdp * (cna(4,ld)-cospar*cna(4,lp))
              c0(lc,lr,i) = dtdp * (cna(6,ld)-cospar*cna(6,lp))
C
              c1(lc,lr,i) = dtdp * (cnb(1,ld)+cospar*cnb(1,lp))
              c3(lc,lr,i) = dtdp * (cnb(2,ld)+cospar*cnb(2,lp))
              c4(lc,lr,i) = dtdp * (cnb(3,ld)+cospar*cnb(3,lp))
!              c8(lc,lr,i) = dtdp * (cna(5,ld)-cospar*cna(5,lp))
              c8(lc,lr,i) = dtdp * (cnb(5,ld)-cospar*cnb(5,lp))
              c10(lc,lr,i) = dtdp * (cnb(4,ld)+cospar*cnb(4,lp))
              c11(lc,lr,i) = dtdp * (cnb(6,ld)+cospar*cnb(6,lp))

!              c10(lc,lr,i) =
!     &         (c8(lc,lr,i)+dtdp*cospr2*cna(5,lp)) / (4.*ftp(i)*ftp(i))
            end do
          end do
         ELSE                      !REDUCED MODEL KINETIC ENERGY LOOPS
          do lc = 1,lmns
            do lr = 1,lmns
              lmd = MIN(1,ABS(mod(ns(lc)-ns(lr),nper)))
              lmp = MIN(1,ABS(mod(ns(lc)+ns(lr),nper)))
              ndd = (ns(lc)-ns(lr)) / nper
              ndp = (ns(lc)+ns(lr)) / nper
              ld = lsx(ms(lc)-ms(lr),ndd,lmd)
              lp = lsx(ms(lc)+ms(lr),ndp,lmp)
!              c0(lc,lr,i) = 0.
              c2(lc,lr,i) = dtdp * (cna(1,ld)-cospar*cna(1,lp))
              c6(lc,lr,i) = dtdp * (cna(2,ld)-cospar*cna(2,lp))
              c7(lc,lr,i) = dtdp * (cna(3,ld)-cospar*cna(3,lp))
              c5(lc,lr,i) = dtdp * (cna(4,ld)-cospar*cna(4,lp))
              c0(lc,lr,i) = dtdp * (cna(6,ld)-cospar*cna(6,lp))
C
              c1(lc,lr,i) = dtdp * (cnb(1,ld)+cospar*cnb(1,lp))
              c3(lc,lr,i) = dtdp * (cnb(2,ld)+cospar*cnb(2,lp))
              c4(lc,lr,i) = dtdp * (cnb(3,ld)+cospar*cnb(3,lp))
              c8(lc,lr,i) = dtdp * (cna(5,ld)-cospar*cna(5,lp))
              c11(lc,lr,i) = 0.

              c10(lc,lr,i) =
     &         (c8(lc,lr,i)+dtdp*cospr2*cna(5,lp)) / (4.*ftp(i)*ftp(i))
            end do
          end do
         ENDIF
C
C
!          do LC = 1,LMNS
!            C0(LC,LC,I) = 1.
!          end do
C
          do Lr = 1,LMNS
            RMN = MS(LR)*FPP(I) - NS(LR)*FTP(I)
C
            do LC = 1,LMNS
              PMN = MS(LC)*FPP(I) - NS(LC)*FTP(I)
C
              C9(LC,LR,I) = C7(LC,LR,I) + T0 * C5(LC,LR,I)
     &                     + T3 * C6(LC,LR,I)
     &        + (T4-QL(LC)/SI)*(T4-QL(LR)/SI)*SQGBSQ * C0(LC,LR,I)
     &                     + (T4 - (QL(LC)+QL(LR))/SI) * C2(LC,LR,I)
     &                     + PMN * RMN * C3(LC,LR,I)
     &        - RMN * (T2 * C4(LC,LR,I) + (T4 - QL(LC)/SI) *C1(LC,LR,I))
     &        - PMN * (T2 * C4(LR,LC,I) + (T4 - QL(LR)/SI) *C1(LR,LC,I))
            end do
C
          end do
C
          if (LLHSPR .eq. 9) then
            write (iunit_16,1001)
     &            C0(1,1,I), C0(1,2,I), C0(2,1,I), C0(2,2,I), I
            write (iunit_16,1001)
     &            C1(1,1,I), C1(1,2,I), C1(2,1,I), C1(2,2,I), I
            write (iunit_16,1001)
     &            C2(1,1,I), C2(1,2,I), C2(2,1,I), C2(2,2,I), I
            write (iunit_16,1001)
     &            C3(1,1,I), C3(1,2,I), C3(2,1,I), C3(2,2,I), I
            write (iunit_16,1001)
     &            C4(1,1,I), C4(1,2,I), C4(2,1,I), C4(2,2,I), I
            write (iunit_16,1001)
     &            C5(1,1,I), C5(1,2,I), C5(2,1,I), C5(2,2,I), I
            write (iunit_16,1001)
     &            C6(1,1,I), C6(1,2,I), C6(2,1,I), C6(2,2,I), I
            write (iunit_16,1001)
     &            C7(1,1,I), C7(1,2,I), C7(2,1,I), C7(2,2,I), I
            write (iunit_16,1001)
     &            C8(1,1,I), C8(1,2,I), C8(2,1,I), C8(2,2,I), I
            write (iunit_16,1001)
     &            C9(1,1,I), C9(1,2,I), C9(2,1,I), C9(2,2,I), I
            write (iunit_16,1002)
          end if
        end if
      end do
      deallocate (A0, A1, A2, A3, A4, A5, A6, A7, A8,  A10,  A11)
      end subroutine fourin
C----------------------------------------------------------------------C
C  08.09.88          LAST MODIFICATION 03.02.21   UHS: RHSMAT1 DATA D
C----------------------------------------------------------------------C
C
      subroutine RHSMAT(ni,ivac,lmns,lrhspr,s,ql,c8,c10,c11,ba,bb,bc,bd,
     &                  be,bf,bg,bh,bbl,bbu,igreen)
C
C----------------------------------------------------------------------C
C     MODEL PHYSICAL KINETIC ENERGY ---  ONLY PARALLEL COMPONENT IGNORED
C
C----------------------------------------------------------------------C
C
C     THE BLOCK STRUCTURE OF THE RHS MATRIX
C
C    ___________________________________________________________
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |   BB(LC,LR,I-1)   |    BE(LC,LR,I)    |    BC(LC,LR,I)    |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C    ___________________________________________________________
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |    BF(LC,LR,I)    |    BD(LC,LR,I)    |    BG(LC,LR,I)    |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C    ___________________________________________________________
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |    BA(LC,LR,I)    |    BH(LC,LR,I)    |    BB(LC,LR,I)    |
C   |                   |                   |                   |
C   |                   |                   |                   |
C   |                   |                   |                   |
C    ___________________________________________________________
C
C----------------------------------------------------------------------C
C
C
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16
      implicit none
C
C.. Formal Arguments ..
      integer lmns,ni,ivac,lrhspr,igreen
      real, dimension(lmns,lmns,ni+ivac)   :: ba ,bc ,bd ,be ,bf ,bg ,bh
     &                                       ,bbl,bbu,c8 ,c10,c11
      real, dimension(lmns,lmns,0:ni+ivac) :: bb
      real, dimension(0:ni+ivac)           :: s
      real, dimension(lmns)           :: ql
C
C.. Local Scalars ..
      integer i,LC,LR,niv,npr,nprocs
      real dsvar,SI,siic,siis,siir
C
C ... Executable Statements ...
C
C
C--sh-000831      EPS1 = 1.   E-06
C      UNITY = 1.
      npr = 1
      nprocs = 1
      niv = ni + ivac
      do i = npr,niv,nprocs
        dsvar = -ni*(s(i)-s(i-1))
C     SIGN OF dsvar IS NEGATIVE BECAUSE JACOBIAN IS NEGATIVE.
C      EPS2 = unity
C     UNITY = 1.    * (2.*NPER/NSTA)
C
C     MATRIX ELEMENTS AT THE INNERMOST FLUX SURFACE
C
        if (i .gt. ni) then
C
          do LC = 1,LMNS
C
            do LR = LC,LMNS
C
              BBu(LC,LR,I) = 0.
              BBl(LC,LR,I) = 0.
              BC(LC,LR,I) = 0.
              BC(LR,LC,I) = 0.
C
              BE(LR,LC,I) = 0.
              BE(LC,LR,I) = 0.
              BG(LR,LC,I) = 0.
              BG(LC,LR,I) = 0.
              BD(LC,LR,I) = 0.
C
C     FILL IN THE ELEMENTS BELOW THE DIAGONAL
C
              BD(LR,LC,I) = 0.
              BF(LC,LR,I) = 0.
              BF(LR,LC,I) = 0.
              BA(LC,LR,I) = 0.
              BA(LR,LC,I) = 0.
              BH(LC,LR,I) = 0.
              BH(LR,LC,I) = 0.
            end do
C
          end do !
        else
C     MATRIX ELEMENTS IN THE BULK PLASMA REGION
C
Cpara      DO 200 I = 2,NI-1
C
C      SI = (I-.5) * DS
          SI = 0.5 * (s(i)+s(i-1))
C
          do LC = 1,LMNS
C
            siic = 0.5 / si**ql(lc)
            do LR = LC,LMNS
C
              siir = 0.5 / si**ql(lr)
              siis = siic * siir
              BC(LC,LR,I) = dsvar * siis * c8(lc,lr,i)
Cpara      BB(LC,LR,I-1) = 0.
              BBl(LC,LR,I) = bc(lc,lr,i)
              BE(LC,LR,I) = dsvar * siic * c11(lc,lr,i)
              BE(LR,LC,I) = dsvar * siir * c11(lr,lc,i)
              BG(LR,LC,I) = BE(LC,LR,I)
              BG(LC,LR,I) = BE(LR,LC,I)
              if (i .eq. 1) then
                bc(lc,lr,i) = 0.
                be(lc,lr,i) = 0.
                be(lr,lc,i) = 0.
                bb(lc,lr,i-1) = 0.
                bb(lr,lc,i-1) = 0.
              end if
              BBu(LC,LR,I) = bc(lc,lr,i)
              if (ivac.eq.0 .and. i.eq.ni .and. igreen.eq.0) then
                bbl(lc,lr,i) = 0.
                bc(lc,lr,i) = 0.
                bg(lc,lr,i) = 0.
                bg(lr,lc,i) = 0.
                bb(lc,lr,i) = 0.
                bb(lr,lc,i) = 0.
              end if
C
              BD(LC,LR,I) = dsvar * c10(lc,lr,i)
              BC(LR,LC,I) = bc(lc,lr,i)
C
C     FILL IN THE ELEMENTS BELOW THE DIAGONAL
C
Cpara      BB(LC,LC,I-1) = UNITY
Cpara      BB(LR,LC,I-1) = BB(LC,LR,I-1)
              BD(LR,LC,I) = BD(LC,LR,I)
              BF(LC,LR,I) = BE(LR,LC,I)
              BF(LR,LC,I) = BE(LC,LR,I)
              BA(LC,LR,I) = BC(LR,LC,I)
              BA(LR,LC,I) = BC(LC,LR,I)
              BH(LC,LR,I) = BG(LR,LC,I)
              BH(LR,LC,I) = BG(LC,LR,I)
            end do
          end do
        end if
C     MATRIX ELEMENTS ON OUTERMOST FLUX SURFACE(for fixed boundary case)
        if (i .eq. niv) then
          do lc = 1,lmns
           do lr = 1,lmns
            bb(lc,lr,niv) = 0.
           end do
          end do
        end if
C
      end do
C
C
C
      if (LRHSPR .eq. 9) then
 1000   format (/'  RHSMAT1: BB,BA,BC,BD,BE,BF,BG,BH'/)
        write (iunit_16,1000)
C--sh+000831<<<<<<<<<<
 1002   format (/)
C      I = 0
C      WRITE(16,1001)   BB(1,1,0),BB(1,2,0),BB(2,1,0),BB(2,2,0),I
        write (iunit_16,1002)
 1001   format (1x,1p4e14.6,i6)
C
        DO  I = 1,NI
C      WRITE (16,1000)
C
        write (iunit_16,1001)BB(1,1,I),BB(1,2,I),BB(2,1,I), BB(2,2,I), I
        write (iunit_16,1001)BA(1,1,I),BA(1,2,I),BA(2,1,I), BA(2,2,I), I
        write (iunit_16,1001)BC(1,1,I),BC(1,2,I),BC(2,1,I), BC(2,2,I), I
        write (iunit_16,1001)BD(1,1,I),BD(1,2,I),BD(2,1,I), BD(2,2,I), I
        write (iunit_16,1001)BE(1,1,I),BE(1,2,I),BE(2,1,I), BE(2,2,I), I
        write (iunit_16,1001)BF(1,1,I),BF(1,2,I),BF(2,1,I), BF(2,2,I), I
        write (iunit_16,1001)BG(1,1,I),BG(1,2,I),BG(2,1,I), BG(2,2,I), I
        write (iunit_16,1001)BH(1,1,I),BH(1,2,I),BH(2,1,I), BH(2,2,I), I
C--sh-000831  400 WRITE (16,1002)
C--sh+000831>>>>>>>>>>
        write (iunit_16,1002)
        END DO
      end if
      end subroutine rhsmat
!
!      END BLOCK TPRGL5
