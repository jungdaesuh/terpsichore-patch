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

!   BLOCK TPRGL1
!      CONTAINS
C-----------------------------------------------------------------------
C  15.12.89        LAST MODIFICATION 01.02.94     UHS: cospol DATA D
C-----------------------------------------------------------------------
C
      subroutine cospol(nper,nj,njk,lmnv,lss,lmap,tpi,dth,dph,mx,nx,msx,
     &                  nsx,tor,pol,tsin,tcos,tsc)
C
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer njk,lss,nper,nj,lmnv,lmap,mx(*),nx(*),msx(*),nsx(*)
      real tpi,dth,dph,tor(*),pol(*),tsin(njk,*),tcos(njk,*),tsc(lss,*)
C
C.. Local Scalars ..
      integer JK,L,LS
C
C.. External Calls ..
      external ploteq
C
C.. Intrinsic Functions ..
      intrinsic COS, MOD, SIN
C
C ... Executable Statements ...
C
C     COMPUTES POLOIDAL AND TOROIDAL ANGLES AND TRIGONOMETRIC FUNCTIONS.
C
C     WRITE(6,1005) NI,DS,TSI,TDS,TPONP
C1005 FORMAT(/1X'LGIKVM: NI, DS, TSI, TDS, TPONP =',I3,1P4E12.4,/)
C
C
C     PRECOMPUTE COS/SIN FOR EQUILIBRIUM M/N'S
C
      do JK = 1,NJK
C
C        POL(JK) = TPI * DTH * (MOD((JK+NJ),NJ)-1)
        POL(JK) = TPI * DTH * MOD((JK-1),NJ)
        TOR(JK) = TPI * DPH * ((JK-1)/NJ) / NPER
        do L = 1,LMNV
          TCOS(JK,L) = COS(MX(L)*POL(JK)-NX(L)*TOR(JK))
          TSIN(JK,L) = SIN(MX(L)*POL(JK)-NX(L)*TOR(JK))
        end do
      end do
C
C
C     WRITE EQUILIBRIUM COEFFICIENTS TO UNIT 17 FOR PLOTTING
C
      lmap = 1
      call ploteq(lmap)
C
      do LS = 1,LsS
C
        do JK = 1,NJK
          TSC(ls,jk) = COS(MSx(LS)*POL(jk)-NSx(LS)*TOR(jk))
        end do
C
      end do
      end subroutine cospol
C-----------------------------------------------------------------------
C  27.03.88        LAST MODIFICATION 09.05.05     UHS: LGIKVM DATA D
C-----------------------------------------------------------------------
C
      subroutine LGIKVM(ni,nj,njk,lmnv,nper,tpi,dph,mx,nx,tcos,tsin,frv,
     &                  fzv,fvjac,fsigmv,ftauv,fparpv,fperpv,r,z,ri,zi,
     &                  phvi,vjac,rv,zv,rvt,zvt,rvp,zvp,rvq,rvqt,sigmav,
     &                  tauv,parpv,perpv,gttv,gtpv,gppv,lmnb)
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer njk,lmnv,lmnb,ni,nj,nper
      integer, dimension(lmnv)   :: mx, nx
      real, dimension(lmnb,0:ni) :: fvjac
      real, dimension(lmnv,0:ni) :: frv ,fzv  ,fsigmv     ,ftauv,fparpv,
     &                              fperpv
      real, dimension(njk,0:ni)  :: r   ,z    ,ri    ,zi   ,phvi ,vjac ,
     &                              rv  ,zv   ,rvt   ,rvp  ,zvt  ,zvp  ,
     &                              rvq ,rvqt ,sigmav,tauv ,parpv,perpv,
     &                              gttv,gtpv ,gppv
!     real, dimension(njk,ni)    :: tcos,tsin
      real, dimension(njk,lmnb)  :: tcos,tsin
      real                       :: tpi ,dph
C
C.. Local Scalars ..
      integer I,JK,L
C
C ... Executable Statements ...
C
C
C     COMPUTES R,Z,     LOWER METRIC ELEMENTS AND EQUILIBRIUM
C                         FUNCTIONS IN VMEC/FIT COORDINATES
C     COMPUTE RV,ZV, ... ON INTEGER GRID
C
      do I = 0,NI
C
        do JK = 1,NJK
C
          RI(JK,I) = 0.
          ZI(JK,I) = 0.
          PHVI(JK,I) = DPH * ((JK-1)/NJ) * TPI / NPER
          VJAC(JK,I)   = 0.
          SIGMAV(JK,I) = 0.
          TAUV(JK,I)   = 0.
          PARPV(JK,I)  = 0.
          PERPV(JK,I)  = 0.
          RV(JK,I)  = 0.
          ZV(JK,I)  = 0.
          RVT(JK,I) = 0.
          ZVT(JK,I) = 0.
          RVP(JK,I) = 0.
          ZVP(JK,I) = 0.
        end do
C
        do L = 1,LMNV
C
          do JK = 1,NJK
C
            VJAC(JK,I)   = VJAC(JK,I)   + FVJAC(L,I)*TCOS(JK,L)
            SIGMAV(JK,I) = SIGMAV(JK,I) + FSIGMV(L,I)*TCOS(JK,L)
            TAUV(JK,I)   = TAUV(JK,I)   + FTAUV(L,I)*TCOS(JK,L)
            PARPV(JK,I)  = PARPV(JK,I)  + FPARPV(L,I)*TCOS(JK,L)
            PERPV(JK,I)  = PERPV(JK,I)  + FPERPV(L,I)*TCOS(JK,L)
            RV(JK,I)     = RV(JK,I)     + FRV(L,I)*TCOS(JK,L)
            ZV(JK,I)     = ZV(JK,I)     + FZV(L,I)*TSIN(JK,L)
CPERF          RVT(JK,I) = RVT(JK,I) - FRV (L,I) * TPI*MX(L)*TSIN(JK,L)
CPERF          ZVT(JK,I) = ZVT(JK,I) + FZV (L,I) * TPI*MX(L)*TCOS(JK,L)
CPERF          RVP(JK,I) = RVP(JK,I) + FRV (L,I) * TPI*NX(L)*TSIN(JK,L)
CPERF          ZVP(JK,I) = ZVP(JK,I) - FZV (L,I) * TPI*NX(L)*TCOS(JK,L)
            RVT(JK,I)    = RVT(JK,I)    - FRV(L,I)*MX(L)*TSIN(JK,L)
            ZVT(JK,I)    = ZVT(JK,I)    + FZV(L,I)*MX(L)*TCOS(JK,L)
            RVP(JK,I)    = RVP(JK,I)    + FRV(L,I)*NX(L)*TSIN(JK,L)
            ZVP(JK,I)    = ZVP(JK,I)    - FZV(L,I)*NX(L)*TCOS(JK,L)
          end do
C
        end do
C     IF (I.EQ.0) WRITE(16,*)((JK,RV(JK,I),ZV(JK,I)),JK=1,NJK)
C
C
Cpara      DO 140 I = 0,NI
        do JK = 1,NJK
C
          RVQ(JK,I) = RV(JK,I)**2
          RVQT(JK,I) = 2. * RV(JK,I) * RVT(JK,I)
          GTTV(JK,I) = (RVT(JK,I)**2+ZVT(JK,I)**2)
          GPPV(JK,I) = (RVP(JK,I)**2+ZVP(JK,I)**2+RVQ(JK,I))
CPERF$                  + TPONPQ *    RVQ(JK,I)          )
          GTPV(JK,I) = (RVT(JK,I)*RVP(JK,I)+ZVT(JK,I)*ZVP(JK,I))
CPERF$                  + TPONPQ *    RVQ(JK,I)          )
        end do
C
C     INITIALIZE R/Z ON HALF-INTEGER GRID
        if (i .gt. 0) then
          do jk = 1,njk
            r(jk,i) = 0.
            z(jk,i) = 0.
          end do
        end if
C
      end do
      end subroutine lgikvm
C-----------------------------------------------------------------------
C  17.11.89        LAST MODIFICATION 15.06.16     UHS: mtaskl DATA   D
C-----------------------------------------------------------------------
C
      subroutine mtaskl(ni,njk,lmnv,lmnl,lss,nper,nprocs,mmaxdf,nmaxdf,
     &                  llampr,dtdp,s,ftp,fpp,civ,cjv,vvp,wmagv,mx,ml,nl
     &                 ,pol,tor,fr,fz,frv,fzv,fvl,fvli,tcos,tsin,tsss,r,
     &                  z,zv,zvt,rvq,rvqt,vjac,vl,gttv,gtpv,gppv,vbp,vbt
     &                 ,vbsq,tsc,lsx,lmnb,vlt,vlp,psivt,psivp,sigmav,
     &                  parpv,parpav,pgppv,pgttv,pgtpv,al,gla,dna,dnb)
C
C
C --- DIMENSIONING FOR INTEXT
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer lmnv,lmnb,njk,lss,lmnl,ni,nper,nprocs,llampr,mx(*),ml(*),
     &     nl(*),mmaxdf,nmaxdf,lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
!     &        nl(*),lsx(-55:263,-42:42,0:1)
!     &        nl(*),lsx(-36:72,-42:42,0:1)
      real dtdp,s(0:*),ftp(*),fpp(*),civ(*),cjv(*),vvp(*),wmagv(*),
     &     pol(*),tor(*),fr(lmnb,*),fz(lmnb,*),frv(lmnv,0:*),
     &     fzv(lmnv,0:*),fvl(lmnb,*),fvli(lmnb,0:*),tcos(njk,*),
     &     tsin(njk,*),tsss(njk,*),r(njk,0:*),z(njk,0:*),zv(njk,0:*),
     &     zvt(njk,0:*),rvq(njk,0:*),rvqt(njk,0:*),vjac(njk,0:*),
     &     vl(njk,*),gttv(njk,0:*),gtpv(njk,0:*),gppv(njk,0:*),
     &     vbp(njk,0:*),vbt(njk,0:*),vbsq(njk,0:*),tsc(lss,*),vlt(*),
     &     vlp(*),psivt(*),psivp(*),pgppv(*),pgttv(*)
      real, dimension(njk,0:ni) :: sigmav ,parpv
      real, dimension(ni)       :: parpav
      real pgtpv(*),al(lmnl,*),gla(3,*),dna(lmnl,2,*),dnb(lmnl,2,*)
C
C.. External Calls ..
      external intext, lamcal_trp, trgfun
C
C ... Executable Statements ...
C
C
C     COMPUTE R/Z ON THE HALF INTEGER GRID.
C
C      do 10 l = 1,lmnv
      call intext(ni,njk,lmnv,lmnb,mx,fr,fz,frv,fzv,tcos,tsin,r,z)
C 10   continue
C
C     PREPARE COEFFICIENTS FOR LAMBDA CALCULATION.
C     CALL LAMNEW TO DETERMINE FOURIER AMPLITUDES OF LAMBDA.
C     CALCULATE LAMBDA, COVARIANT B-FIELDS, B SQUARED AND
C     CURRENT FLUXES.
C      do 20 l = 1,lmnl
      call trgfun(njk,lmnl,ml,nl,pol,tor,tcos,tsin,tsss)
C 20   continue
C
C      do 30 i = 1,ni
C 30   continue
C
      call lamcal_trp(ni,njk,lmnl,lss,nper,nprocs,mmaxdf,nmaxdf,llampr,
     &            dtdp,s,ftp,fpp,civ,cjv,vvp,wmagv,ml,nl,fvl,fvli,tcos,
     &            tsin,tsss,zv,zvt,rvq,rvqt,vjac,vl,gttv,gtpv,gppv,vbp,
     &            vbt,vbsq,tsc,lsx,lmnb,vlt,vlp,psivt,psivp,sigmav,
     &            parpv,parpav,pgppv,pgttv,pgtpv,al,gla,dna,dnb)
      end subroutine mtaskl
C-----------------------------------------------------------------------
C  31.05.88        LAST MODIFICATION 01.02.94     UHS: INTEXT DATA   D
C-----------------------------------------------------------------------
C
      subroutine INTEXT(ni,njk,lmnv,lmnb,mx,fr,fz,frv,fzv,tcos,tsin,r,
     &                  z)
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer lmnv,lmnb,njk,ni,mx(*)
      real fr(lmnb,*),fz(lmnb,*),frv(lmnv,0:*),fzv(lmnv,0:*),
     &     tcos(njk,*),tsin(njk,*),r(njk,0:*),z(njk,0:*)
C
C.. Local Scalars ..
      integer I,JK,l
      real fim,fip
C
C ... Executable Statements ...
C
C
C     COMPUTE R/Z ON HALFGRID USING INTER/EXTRAPOLATED VALUES OF FR/Z
C
C     INTERPOLATE FOURIER AMPL.
C
      do l = 1,lmnv
        if (MX(L) .eq. 0) then
          FR(L,1) = 0.5 * (FRV(L,1)+FRV(L,0))
          FZ(L,1) = 0.5 * (FZV(L,1)+FZV(L,0))
        else
          fim = 0.5**(mx(l)/2.)
          FR(L,1) = fim * FRV(L,1)
          FZ(L,1) = fim * FZV(L,1)
        end if
C
        do I = 2,NI
C
          fip = 0.5 * ((I-.5)/(I))**(MX(L)/2.)
          fim = 0.5 * ((I-.5)/(I-1))**(MX(L)/2.)
          FR(L,I) = fip*FRV(L,I) + fim*FRV(L,I-1)
          FZ(L,I) = fip*FZV(L,I) + fim*FZV(L,I-1)
        end do
C
C     REAL SPACE
C
        do I = 1,NI
          do JK = 1,NJK
            R(JK,I) = R(JK,I) + TCOS(JK,L)*FR(L,I)
            Z(JK,I) = Z(JK,I) + TSIN(JK,L)*FZ(L,I)
          end do
        end do
C
      end do
      end subroutine intext
C-----------------------------------------------------------------------
C  18.12.89        LAST MODIFICATION 01.02.94     UHS: trgfun DATA   D
C-----------------------------------------------------------------------
C
      subroutine trgfun(njk,lmnl,ml,nl,pol,tor,tcos,tsin,tsss)
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer njk,lmnl,ml(*),nl(*)
      real pol(*),tor(*),tcos(njk,*),tsin(njk,*),tsss(njk,*)
C
C.. Local Scalars ..
      integer JK,l
      real Tc
C
C.. Intrinsic Functions ..
      intrinsic COS, sin
C
C ... Executable Statements ...
C
C
C     COMPUTE TRIGFCT FOR LAMBDA
C
      do l = 1,lmnl
        do JK = 1,NJK
          Tc = COS(ML(L)*POL(JK)-NL(L)*TOR(JK))
          TCOS(JK,L) = +ML(L)*TC
          TSIN(JK,L) = -NL(L)*Tc
          TSss(JK,L) = sin(ml(l)*pol(jk)-NL(L)*Tor(jk))
        end do
      end do
      end subroutine trgfun
C-----------------------------------------------------------------------
C  17.11.89        LAST MODIFICATION 11.04.24     UHS: lamcal DATA   D
C-----------------------------------------------------------------------
C
      subroutine lamcal_trp(ni,njk,lmnl,lss,nper,nprocs,mmaxdf,nmaxdf,
     &                  llampr,dtdp,s,ftp,fpp,civ,cjv,vvp,wmagv,ml,nl,
     &                  fvl,fvli,tcos,tsin,tsss,zv,zvt,rvq,rvqt,vjac,vl,
     &                  gttv,gtpv,gppv,vbp,vbt,vbsq,tsc,lsx,lmnb,vlt,
     &                  vlp,psivt,psivp,sigmav,parpv,parpav,pgppv,pgttv,
     &                  pgtpv,al,gla,dna,dnb)
C
C      common /lamcom/    PGPPV(njk ),PGTTV(njk ),PGTPV(njk )
Cl1t      parameter (njkloc=4320)
C      parameter (njkloc=2880)
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer lmnb,njk,lss,lmnl,ni,nper,nprocs,llampr,ml(*),nl(*),
     &     mmaxdf,nmaxdf,lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
!     &        lsx(-55:263,-42:42,0:1)
!     &        lsx(-36:72,-42:42,0:1)

      real, dimension(njk,0:ni) :: sigmav  ,parpv
      real, dimension(ni)       :: parpav
      real dtdp,s(0:*),ftp(*),fpp(*),civ(*),cjv(*),vvp(*),wmagv(*),
     &     fvl(lmnb,*),fvli(lmnb,0:*),tcos(njk,*),tsin(njk,*),
     &     tsss(njk,*),zv(njk,0:*),zvt(njk,0:*),rvq(njk,0:*),
     &     rvqt(njk,0:*),vjac(njk,0:*),vl(njk,*),gttv(njk,0:*),
     &     gtpv(njk,0:*),gppv(njk,0:*),vbp(njk,0:*),vbt(njk,0:*),
     &     vbsq(njk,0:*),tsc(lss,*),vlt(*),vlp(*),psivt(*),psivp(*),
     &     pgppv(*),pgttv(*),pgtpv(*),al(lmnl,*),gla(3,*),dna(lmnl,2,*),
     &     dnb(lmnl,2,*)
C
C.. Local Scalars ..
      integer i,JK,L
      real :: dvol,FPPI,FTPI,RVQS,tsi,ZVS, sigovjac
C
C.. External Calls ..
      external LAMNEW
C
C ... Executable Statements ...
C
C
C     COMPUTE VJAC ETC and geometrical factors ON HALFGRID
C
Cpara      DO 200 I = NI,1,-1
Cpara      DO 300 I = npr,NI,nprocs
      do i = 1,ni
C
        tsi = 1. / (s(i)-s(i-1))
        do JK = 1,NJK
C
          sigovjac = sigmav(jk,i) / vjac(jk,i)
          ZVS = TSI * (ZV(JK,I)-ZV(JK,I-1))
          RVQS = TSI * (RVQ(JK,I)-RVQ(JK,I-1))
C           VJAC(JK,I) = 0.25* ( (RVQT(JK,I)+RVQT(JK,I-1))*ZVS
C    $                           -RVQS      *(ZVT(JK,I)+ZVT(JK,I-1)))
C    $                       * TPONP
          pGTTV(JK) = 0.5 * (GTTV(JK,I)+GTTV(JK,I-1)) * sigovjac
          pGTPV(JK) =-0.5 * (GTPV(JK,I)+GTPV(JK,I-1)) * sigovjac
          pGPPV(JK) = 0.5 * (GPPV(JK,I)+GPPV(JK,I-1)) * sigovjac
C
        end do
C--sh-000831  200    CONTINUE
C
C     COMPUTE NEW COEFFICIENTS FOR LAMBDA, EXTRAPOLATE FOR I=1,2
C
        call LAMNEW(I,ni,njk,lmnl,lss,nper,mmaxdf,nmaxdf,llampr,ftp,fpp,
     &              ml,nl,fvl,fvli,tcos,tsin,tsc,lsx,pgttv,pgtpv,pgppv,
     &              lmnb,al,gla,dna,dnb)
C
C     COMPUTE DERIVATIVES AND COMBIN. WITH LAMBDA
C     INITIALIZE R AND Z ON HALF INTEGER GRID.
C
        do JK = 1,NJK
C
          VL(JK,I) = 0.
          VLT(JK) = 0.
          VLP(JK) = 0.
        end do
C
        do L = 1,LMNL
          do JK = 1,NJK
            VL(JK,I) = VL(JK,I) + FVL(L,I)*tsss(jk,l)
            VLT(JK) = VLT(JK) + FVL(L,I)*TCOS(JK,L)
            VLP(JK) = VLP(JK) + FVL(L,I)*TSIN(JK,L)
          end do
        end do
C
        FTPI = FTP(I)
        FPPI = FPP(I)
C
        do JK = 1,NJK
C
          PSIVT(JK) = FTPI + VLT(JK)
          PSIVP(JK) = -FPPI + VLP(JK)
        end do
C
C     COMPUTE sigma*B(SUB)T=VBT, sigma*B(SUB)P=VBP, J, I, ETC.
C
        CIV(I) = 0.
        CJV(I) = 0.
        VVP(I) = 0.
        WMAGV(I) = 0.
        dvol = (s(i)-s(i-1)) * dtdp
        parpav(i) = 0.
C
        do JK = 1,NJK
C
          VBP(JK,I) = (pGPPV(JK)*PSIVT(JK)+pgtpv(jk)*psivp(jk))
C
          VBT(JK,I) = -(pGTPV(JK)*PSIVT(JK)+pgttv(jk)*psivp(jk))
C
          VBSQ(JK,I) =
     &      (vbp(jk,i)*psivt(jk)-vbt(jk,i)*psivp(jk)) / vjac(jk,i)
     &      / sigmav(jk,i)
C
          CIV(I) = CIV(I) - DTDP*VBP(JK,I)
          CJV(I) = CJV(I) + DTDP*VBT(JK,I)
C
          VVP(I) = VVP(I) - DTDP*VJAC(JK,I)
          WMAGV(I) = WMAGV(I) + 0.5*VBSQ(JK,I)*VJAC(JK,I)*DVOL
!
          PARPAV(I) = PARPAV(I) + DTDP * VJAC(JK,I) * PARPV(JK,I)
C
        end do
C
      end do
      end subroutine lamcal_trp
C-----------------------------------------------------------------------
C  15.02.88          LAST MODIFICATION 15.06.16  UHS:  LAMNEW DATA D
C-----------------------------------------------------------------------
C
      subroutine LAMNEW(I,ni,njk,lmnl,lss,nper,mmaxdf,nmaxdf,llampr,ftp,
     &                  fpp,ml,nl,fvl,fvli,tcos,tsin,tsc,lsx,pgttv,
     &                  pgtpv,pgppv,lmnb,al,gla,dna,dnb)
Cpara      SUBROUTINE LAMNEW ( AL, I )
C
C-----------------------------------------------------------------------
C
C     SOLVES LINEAR 2D-PDE FOR COEFFICIENTS OF LAMBDA(FL)
C
C     VARIABLES: =THETA*FTP(S) -PHI* FPP(S) + LAM(U,V,S)
C
C-----------------------------------------------------------------------
C
C
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16,tpr_mode_product
      implicit none
C
C.. Formal Arguments ..
      integer lmnb,njk,lss,lmnl,I,ni,nper,llampr,ml(*),nl(*),
     &        mmaxdf,nmaxdf,lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
!     &        lsx(-55:263,-42:42,0:1)
!     &        lsx(-36:72,-42:42,0:1)
      real ftp(*),fpp(*),fvl(lmnb,*),fvli(lmnb,0:*),tcos(njk,*),
     &     tsin(njk,*),tsc(lss,*),pgttv(*),pgtpv(*),pgppv(*),al(lmnl,*),
     &     gla(3,*),dna(lmnl,2,*),dnb(lmnl,2,*)
C
C.. Local Scalars ..
      integer jk,L,lc,ld,lp,lr,ls,MODE
      integer, dimension(lmnl) :: IPVT
      real DET,FPP2,FTP2
C
C.. External Interfaces ..
      interface
        subroutine XMINV(AB,N,ND,IPVT,DET,M,MODE)
          integer N,ND,IPVT(*),M,MODE
          real AB(ND,*),DET
        end subroutine XMINV
      end interface
C
C ... Executable Statements ...
C
C
C     COMPUTE GEOMETRICAL FACTORS
C
      FTP2 = 2. * FTP(I)
      FPP2 = 2. * FPP(I)
C
C
C     COMPUTE MATRIX ELEMENTS AND RHS
C
      do lr = 1,lss
        do lc = 1,3
          gla(lc,lr) = 0.0
        end do
      end do
C--sh-000831      lmnl2 = 2*lmnl
      do lc = 1,lmnl
        do lr = 1,lmnl
          dna(lc,1,lr) = 0.
          dna(lc,2,lr) = 0.
          dnb(lc,1,lr) = 0.
          dnb(lc,2,lr) = 0.
        end do
      end do
C
C      do 190 lc = 1,lmnl
C      do 190 jk = 1,njk
C      gla(lc,1,jk) = pgppv(jk) * tcos(jk,lc)
C      gla(lc,2,jk) = pgtpv(jk) * tsin(jk,lc)
C 190  continue
C
C      call mxm(gla,lmnl2,tcos,njk,dna,lmnl)
C
C      do 191 lc = 1,lmnl
C      do 191 jk = 1,njk
C      gla(lc,1,jk) = pgtpv(jk) * tcos(jk,lc)
C      gla(lc,2,jk) = pgttv(jk) * tsin(jk,lc)
C 191  continue
C
C      call mxm(gla,lmnl2,tsin,njk,dnb,lmnl)
C
      do jk = 1,njk
        do ls = 1,lss
          gla(1,ls) = gla(1,ls) + pgppv(jk)*tsc(ls,jk)
          gla(2,ls) = gla(2,ls) + pgtpv(jk)*tsc(ls,jk)
          gla(3,ls) = gla(3,ls) + pgttv(jk)*tsc(ls,jk)
        end do
      end do
C
      do lc = 1,lmnl
        do lr = 1,lmnl
          ld = lsx(ml(lc)-ml(lr),(nl(lc)-nl(lr))/nper,0)
          lp = lsx(ml(lc)+ml(lr),(nl(lc)+nl(lr))/nper,0)
          dna(lc,1,lr) = tpr_mode_product(ml(lc),ml(lr)) *
     &                   (gla(1,ld)+gla(1,lp))
          dna(lc,2,lr) = -tpr_mode_product(ml(lc),nl(lr)) *
     &                   (gla(2,ld)+gla(2,lp))
          dnb(lr,1,lc) = dna(lc,2,lr)
          dnb(lc,2,lr) = tpr_mode_product(nl(lc),nl(lr)) *
     &                   (gla(3,ld)+gla(3,lp))
        end do
      end do
C
      do lc = 1,lmnl
        do Lr = 1,LMNL+3
C
          AL(LC,LR) = 0.0
C
        end do
      end do
C
      do lc = 1,lmnl
        do lr = 1,lmnl
          al(lc,lr) =
     &      al(lc,lr) + dna(lc,1,lr) + dna(lc,2,lr) + dnb(lc,1,lr) +
     &      dnb(lc,2,lr)
        end do
      end do
C
      do JK = 1,NJK
        do lr = 1,lmnl
C
          AL(LR,LMNL+1) =
     &      AL(LR,LMNL+1) - TCOS(JK,LR)*(+FTP2*PGPPV(JK)-FPP2*PGTPV(JK))
     &      - TSIN(JK,LR)*(-FPP2*PGTTV(JK)+FTP2*PGTPV(JK))
C
        end do
      end do
C
C--sh-000831c           WRITE( 6,1002) I,LR,ML(LR),NL(LR)
C--sh-000831c           WRITE( 6,1003)(AL(LR,LW),LW=1,LMNL)
C--sh-000831C           WRITE(16,1002) I,LR,ML(LR),NL(LR)
C--sh-000831C           WRITE(16,1003)(AL(LR,LW),LW=1,LMNL)
C--sh-000831C
C--sh-000831  300       CONTINUE
C--sh-000831 1002 FORMAT (1X,'AL(LR,LW):',4I3)
C--sh-000831 1003 FORMAT (1X,1P7E10.3)
C
C     SOLVE SYSTEM
C
      MODE = 0
C-CRAY/YMP      CALL MINV ( AL(1,1), LMNL, LMNL, AL(1,LMNL+2)
      call XMINV(AL(1,1),LMNL,LMNL,IPVT,DET,1,MODE)
C
C     STORE NEW LAMBDA
C
      do L = 1,LMNL
C
        FVL(L,I) = AL(L,LMNL+1)
        if (I.le.NI .and. LLAMPR.eq.1) then
C
 1000     format (1x,'FVL',4i3,1p2e12.4)
          write (iunit_16,1000) I, L, ML(L), NL(L), FVL(L,I), FVLI(L,I)
        end if
      end do
      end subroutine lamnew
C-----------------------------------------------------------------------
C  15.12.89        LAST MODIFICATION 29.04.24     UHS: vforce DATA D
C-----------------------------------------------------------------------
C
      subroutine vforce(ni,njk,lmnb,nmin,nmax,ivac,mmaxdf,nmaxdf,lmeshv,
     &                  dsvac,s,vvp,ftp,fpp,civ,cjv,civp,cjvp,pth,pvpi,
     &                  equiv,pvp,mb,nb,pol,tor,tcos,tsin,lfrz,rpvi,vpvi
     &                 ,zpvi,rtpvi,vtpvi,ztpvi,rppvi,vppvi,zppvi,rspvi,
     &                  vspvi,zspvi,rstpvi,vstpvi,zstpvi,rsppvi,vsppvi,
     &                  zsppvi,parpvi,parpav)
C
C     CALCULATE THE EQUILIBRIUM FORCE BALANCE IN VMEC COORDINATES.
C     PRINT THESE AND OTHER FLUX SURFACE QUANTITIES.
C
C
C.. Implicits ..
      USE tpr_param, ONLY: LFRZ_STAB_MMAX, iunit_16, lscreen_trp
      implicit none
C
C.. Formal Arguments ..
      integer njk,nmin,nmax,ni,lmnb,ivac,mmaxdf,nmaxdf,mb(*),nb(*)
     &       ,lfrz(0:LFRZ_STAB_MMAX,-nmaxdf:nmaxdf),lmeshv
     &
!     &        lfrz(0:36,nmin:nmax)
      real dsvac,s(0:*),vvp(*),ftp(*),fpp(*),civ(*),cjv(*),civp(*),
     &     cjvp(*),pth(*),pvpi(*),equiv(*),pvp(*),pol(*),tor(*),
     &     tcos(njk,*),tsin(njk,*),rpvi(*),vpvi(*),zpvi(*),rtpvi(*),
     &     vtpvi(*),ztpvi(*),rppvi(*),vppvi(*),zppvi(*),rspvi(*),
     &     vspvi(*),zspvi(*),rstpvi(*),vstpvi(*),zstpvi(*),rsppvi(*),
     &     vsppvi(*),zsppvi(*)
      real, dimension(ni) :: parpav ,parpvi
C
C.. Local Scalars ..
      integer I,jk,l,m,n
      real EQUIN,FPPI,FTPI,tsi
C
C.. Local Arrays ..
C     VVPH(I) IS THE HALF MESH VVP ON THE CELL [S(I),S(I+1)].  IT IS
C     KEPT PER ROW BECAUSE THE LISTING BELOW DIVIDES PARPVI(I) BY IT
C     AFTER THE FILL LOOP HAS ENDED; A SCALAR WOULD HOLD ONLY THE LAST
C     CELL'S VALUE FOR EVERY PRINTED ROW.
      real, dimension(ni) :: VVPH
C
C.. Intrinsic Functions ..
      intrinsic ABS, COS, MAX, REAL, SIN, exp
C
C ... Executable Statements ...
C
C
C
      do I = 1,NI-1
C
        tsi = 2. / (s(i+1)-s(i-1))
        VVPH(I) = 0.5 * (VVP(I+1)+VVP(I))
        FTPI = 0.5 * (FTP(I+1)+FTP(I))
        FPPI = 0.5 * (FPP(I+1)+FPP(I))
        CIVP(I)  = TSI * (CIV(I+1)-CIV(I))
        CJVP(I)  = TSI * (CJV(I+1)-CJV(I))
        PVPI(I)  = TSI * (PTH(I+1)-PTH(I))
        PARPVI(I)= 0.5 * (PARPAV(I+1)+PARPAV(I))
        EQUIN    = ABS(CJVP(I)*FPPI) + ABS(CIVP(I)*FTPI) +
     &             ABS(VVPH(I)*PVPI(I)) + ABS(PARPVI(I))
        EQUIV(I) = ((CJVP(I)*FPPI-CIVP(I)*FTPI)+PARPVI(I)
     &           - VVPH(I)*PVPI(I)) / EQUIN
        PVP(I) = (CJVP(I)*FPPI-CIVP(I)*FTPI+PARPVI(I)) / VVPH(I)
      end do
 1002 format (
     &//1x,'***** LGIKVM, RECONSTRUCTED EQUILIBRIUM *****',
     &/1x,'HALF MESH QUANTITIES, DEFINED ON I = 1 ... NI-1',
     &//3x,'I',10x,
     &'VVP(I)',9x,'PVP(I)',7x,'PVPI(I)',6x,'PARPVI(I)',7x,'CJVP(I)',7x,
     &'CIVP(I)',8x,'EQUI',/)
C
C     EVERY COLUMN BUT VVP IS A HALF MESH DIFFERENCE ACROSS
C     [S(I),S(I+1)], SO THE LOOP ABOVE DEFINES I = 1 ... NI-1 ONLY.
C     THERE IS NO CELL ABOVE S(NI): PRINTING I = NI HERE SERIALISED
C     WHATEVER THE ALLOCATOR LEFT IN PVP/PVPI/PARPVI/CJVP/CIVP/EQUIV.
      IF (lscreen_trp) write (6,1002)
      write (iunit_16,1002)
      do I = 1,NI-1
 1003   format (1x,i3,1pe19.7,1p6e14.4)
       IF (lscreen_trp) write (6,1003)
     & I, VVP(I),PVP(I),PVPI(I),-PARPVI(I)/VVPH(I),CJVP(I),CIVP(I),
     & EQUIV(I)
        write (iunit_16,1003)
     & I, VVP(I),PVP(I),PVPI(I),-PARPVI(I)/VVPH(I),CJVP(I),CIVP(I),
     & EQUIV(I)
      end do
C
C     COMPUTE COS/SIN FOR BC SET
C
C     EXTRA MODES FOR BALLOONING
C      nminb = lnbaln
C      nmaxb = lnbalx
C      do 112 m=mm+1,lmxbal
C      if (lskewn .gt. 0) then
C      lskewn = min0(lskewn,ni)
C      rmcent = m * fpp(lskewn) / (ftp(lskewn)*nper)
C      mcent  = nint(rmcent)
C      nminb = mcent + lnbaln
C      nmaxb = mcent + lnbalx
C      endif
C      do 112 n=nminb,nmaxb
C         lmnb = lmnb + 1
C         mb(lmnb) = m
C  112    nb(lmnb) = n * nper
C
      do l = 1,lmnb
        do jk = 1,njk
          TCOS(JK,L) = COS(MB(L)*POL(JK)-NB(L)*TOR(JK))
          TSIN(JK,L) = SIN(MB(L)*POL(JK)-NB(L)*TOR(JK))
        end do
      end do
C
C     reinitialise lfrz array
C
!      do m = 0,36
      do m = 0,LFRZ_STAB_MMAX
        do n = nmin,nmax
          lfrz(m,n) = 0
        end do
      end do
C
C     INITIALISE R/Z/PHI EXPRESSIONS ON THE PLASMA-VACUUM INTERFACE.
      if (ivac .eq. 0) return
      do jk = 1,njk
        rpvi(jk) = 0.
        vpvi(jk) = tor(jk)
        zpvi(jk) = 0.
        rtpvi(jk) = 0.
        vtpvi(jk) = 0.
        ztpvi(jk) = 0.
        rppvi(jk) = 0.
        vppvi(jk) = 1.
        zppvi(jk) = 0.
        rspvi(jk) = 0.
        vspvi(jk) = 0.
        zspvi(jk) = 0.
        rstpvi(jk) = 0.
        vstpvi(jk) = 0.
        zstpvi(jk) = 0.
        rsppvi(jk) = 0.
        vsppvi(jk) = 0.
        zsppvi(jk) = 0.
      end do
C
C--EQUIDISTANT, QUADRATIC, CUBIC, ETC RADIAL MESH IN PSEUDO-VACUUM
C--ACCUMULATED TOWARDS THE PVI ACCORDING TO THE VALUE OF lmeshv.
      do i = 1,ivac
        s(i+ni) = 1. + dsvac*(REAL(i)/MAX(ivac,1))**lmeshv
      end do
      if (lmeshv .eq. 0) then
C--EXPONENTIAL MESH ACCUMULATION TOWARDS PVI IN THE PSEUDO-VACUUM.
C      if (i.ge.1)svach = 1. + dsvac *exp(1. - ivac / (i - 0.5))
        do i = 1,ivac
          s(i+ni) = 1. + dsvac*exp(1.-ivac/REAL(i))
        end do
      end if
      end subroutine vforce
!
!      END BLOCK TPRGL1
