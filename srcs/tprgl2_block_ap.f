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

!   BLOCK TPRGL2
!      CONTAINS
C-----------------------------------------------------------------------
C  29.03.88        LAST MODIFICATION 21.02.06     UHS: VMTOBO DATA D
C-----------------------------------------------------------------------
C
      subroutine VMTOBO(ni,njk,nj,lmnb,lmnl,nper,lmnb0,lvmtpr,tpi,dtdp,
     &                  dph,dth,fpp,ftp,cjv,civ,mb,nb,ml,nl,tsin,tcos,
     &                  vbp,vbt,vbsq,vjac,r,z,vl,phv,fvl,fr,fz,fphv,
     &                  fphvt,fphvp,fbsq,fbjac,fvalf,fvgam,fvb,fvq,
     &                  valft,vgamt,valf,vgam,vjtobj,thv,vq,sqgbsq,
     &                  sigmav,parpv,perpv,tauv,fsigmb,ftaub,fgparp,
     &                  fgperp)
C
C     COMPUTES VALF, FVALF, VGAM, FVGAM, VQ, FVQ AND VJTOBJ FOR MAPPING
C        GIVES FR, FZ, FPHV, R, Z, PHV IN BC
C              BY DIRECT INTEGRATION
!     FGPARP, FGPERP ARE FOURIER AMPLITUDES OF JACOBIAN TIMES HOT PRESSURE
!     RADIAL GRADIENTS.
C
C
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16, lscreen_trp
      implicit none
C
C.. Formal Arguments ..
      integer njk,lmnb,lmnb0,ni,nj,lmnl,nper,lvmtpr,mb(*),nb(*),ml(*),
     &        nl(*)
      real tpi,dtdp,dph,dth,fpp(*),ftp(*),cjv(*),civ(*),tsin(njk,*),
     &     tcos(njk,*),vbp(njk,0:*),vbt(njk,0:*),vbsq(njk,0:*),
     &     vjac(njk,0:*),r(njk,0:*),z(njk,0:*),vl(njk,*),phv(njk,*),
     &     fvl(lmnb,*),fr(lmnb,*),fz(lmnb,*),fphv(lmnb,*),fphvt(lmnb,*),
     &     fphvp(lmnb,*),fbsq(lmnb,*),fbjac(lmnb,0:*),fvalf(*),fvgam(*),
     &     fvb(*),fvq(*),valft(*),vgamt(*),valf(*),vgam(*),vjtobj(*),
     &     thv(*),vq(*),sqgbsq(*)
      real, dimension(njk,0:ni) :: sigmav ,parpv  ,perpv  ,tauv
      real, dimension(lmnb,ni)  :: fsigmb ,fgparp ,fgperp ,ftaub
C
C.. Local Scalars ..
      integer I,J,JK,K,L,LB,LL,NBPFP
      real AT,cosat,FPPI,FTPI,TBZT,TWO
C
C.. Intrinsic Functions ..
      intrinsic MOD, SIN, cos, MERGE
C
C ... Executable Statements ...
C
C
C     if (i.eq.0) go to 300
C     if (i.eq.1)WRITE( 6,1001)
C     if (i.eq.1)WRITE(16,1001)
C 1001 FORMAT(/1X,'VMTOBO: I,J,VL,VQ,VALF,VGAM'/)
C
c..DETERMINE THE INDEX FOR WHICH mb=0 AND nb=0
      do l=1,lmnb
        if (mb(l).eq.0 .and. nb(l).eq.0) then
        lmnb0 = l
        endif
      end do
C
C     FBJAC IS A HALF MESH FOURIER AMPLITUDE: THE LOOP BELOW DEFINES
C     I = 1 ... NI AND THE I = 0 SLOT OF ITS 0:NI EXTENT IS PADDING.
C     PARVEC SERIALISES THE WHOLE EXTENT TO UNIT 23, SO THE PAD IS
C     ZEROED RATHER THAN WRITTEN OUT AS ALLOCATOR RESIDUE.
      do L = 1,LMNB
        FBJAC(L,0) = 0.
      end do
C
C     COMPUTE FVQ AND VQ FROM VBT AND VBP
C
      do I = 1,NI
C
        do L = 1,LMNB
          FVB(L) = 0.
          FVQ(L) = 0.
C
          if (NB(L) .ne. 0) then
            do JK = 1,NJK
              FVB(L) = FVB(L) + 2.*VBP(JK,I)*TCOS(JK,L)
            end do
CPERF   FVQ(L) = - DTDP / NB(L) * FVB(L) / TPI
            FVQ(L) = -DTDP/NB(L)*FVB(L)
C
          elseif (NB(L).eq.0 .and. MB(L).ne.0) then
            do JK = 1,NJK
              FVB(L) = FVB(L) + 2.*VBT(JK,I)*TCOS(JK,L)
            end do
CPERF   FVQ(L) =   DTDP / MB(L) * FVB(L) / TPI
            FVQ(L) = DTDP / MB(L) * FVB(L)
          end if
C
        end do
C--sh-000831  140   CONTINUE
C
Cpara      DO 150 I=1,NI
        do JK = 1,NJK
C
          VQ(JK) = 0.
C
          do L = 1,LMNB
C
            VQ(JK) = VQ(JK) + FVQ(L)*TSIN(JK,L)
          end do
C
        end do
C
C     ALL MAPPING FUNCTIONS COMPUTED ON HALF GRID
C
Cpara      DO 200 I=1,NI
C
        FPPI = FPP(I)
        FTPI = FTP(I)
        SQGBSQ(I) = FPPI*CJV(I) - FTPI*CIV(I)
C
        do LL = 1,LMNL
!          do LB = 1,LMNB
!            if (ML(LL).eq.MB(LB) .and. NL(LL).eq.NB(LB)) then
              LB = MERGE(LL,LL+1,LL<lmnb0)
              FVALF(LB) = (FPPI*FVQ(LB)-CIV(I)*FVL(LL,I)) / sqgbsq(i)
              FVGAM(LB) = (FTPI*FVQ(LB)-CJV(I)*FVL(LL,I)) / sqgbsq(i)
!            end if
!          end do
        end do
C
        do JK = 1,NJK
C
          VALF(JK) = (FPPI*VQ(JK)-CIV(I)*VL(JK,I)) / SQGBSQ(I)
          VGAM(JK) = (FTPI*VQ(JK)-CJV(I)*VL(JK,I)) / SQGBSQ(I)
          VJTOBJ(JK) = SIGMAV(JK,I) * VJAC(JK,I) * VBSQ(JK,I)/SQGBSQ(I)
C        WRITE (16,1002)I,JK,VL(JK,I),VQ(JK),VALF(JK),VGAM(JK)
        end do
C 1002 FORMAT (1X,2I3,1P4E15.6)
C
C        IF (I.LE.8) THEN
C        DO 208 L = 1,LMNB
C 208    WRITE (16, *  ) I,ML(L),MB(L),FVL(L),FVQ(L)
C
C
C        END IF
        do JK = 1,NJK
C
C     PRESET PHV ETC
C
          K = ((JK-1)/NJ)
          J = MOD((JK-1),NJ)
CPERF  PHV(JK,I) = DPH * K
CPERF  THV(JK  ) = DTH * J
          PHV(JK,I) = DPH * K * TPI / NPER
          THV(JK) = DTH * J * TPI
          VGAMT(JK) = 0.
          VALFT(JK) = 0.
C
        end do
C
C     COMPUTE VALFT, VGAMT
C
        do L = 1,LMNB
          do JK = 1,NJK
CPERF    TBZT = TPI * MB(L) * TCOS(JK,L)
            TBZT = MB(L) * TCOS(JK,L)
            VGAMT(JK) = VGAMT(JK) + FVGAM(L)*TBZT
            VALFT(JK) = VALFT(JK) + FVALF(L)*TBZT
          end do
        end do
C
C
C     DIRECT FOURIER INTEGRALS FOR BC COEFFICIENTS
C
        do L = 1,LMNB
C
          FR(L,I) = 0.
          FZ(L,I) = 0.
          FBSQ(L,I) = 0.
          fbjac(l,i) = 0.
          FPHV(L,I) = 0.
          FPHVT(L,I) = 0.
          FPHVP(L,I) = 0.
          FTAUB(L,I) = 0.
          FSIGMB(L,I)= 0.
          FGPARP(L,I)= 0.
          FGPERP(L,I)= 0.
C
          TWO = 2.
          if (MB(L).eq.0 .and. NB(L).eq.0) then
            TWO = 1.
          end if
          do JK = 1,NJK
C
CPERF       AT = TPI * (MB(L)*( THV(JK  ) + VALF(JK  ) )
            AT = (MB(L)*(THV(JK)+VALF(JK))-NB(L)*(PHV(JK,I)+VGAM(JK)))
            cosat = cos(at)
            FR(L,I)     = FR    (L,I) + R(JK,I)*VJTOBJ(JK)*COSat
            FZ(L,I)     = FZ    (L,I) + Z(JK,I)*VJTOBJ(JK)*SIN(AT)
            FBSQ(L,I)   = FBSQ  (L,I) + VBSQ(JK,I)*VJTOBJ(JK)*COSat
            fbjac(l,i)  = fbjac (l,i) + vjac(jk,i)*cosat
            FPHVT(L,I)  = FPHVT (L,I) - VGAMT(JK)*COSat
            FPHVP(L,I)  = FPHVP (L,I) + (1.+VALFT(JK))*COSat
            FSIGMB(L,I) = FSIGMB(L,I) + SIGMAV(JK,I)*VJTOBJ(JK)*COSat
            FTAUB(L,I)  = FTAUB (L,I) + TAUV  (JK,I)*VJTOBJ(JK)*COSat
            FGPARP(L,I) = FGPARP(L,I) + vjac(jk,i)*PARPV (JK,I)*COSat
            FGPERP(L,I) = FGPERP(L,I) + vjac(jk,i)*PERPV (JK,I)*COSat
C
          end do
C
          FR(L,I) = DTDP * FR(L,I) * TWO
          FZ(L,I) = DTDP * FZ(L,I) * TWO
          FBSQ(L,I)   = DTDP * FBSQ(L,I)   * TWO
          Fbjac(l,i)  = dtdp * fbjac(l,i)  * two
          FPHVT(L,I)  = DTDP * FPHVT(L,I)  * TWO
          FPHVP(L,I)  = DTDP * FPHVP(L,I)  * TWO
          FSIGMB(L,I) = DTDP * FSIGMB(L,I) * TWO
          FTAUB(L,I)  = DTDP * FTAUB(L,I)  * TWO
          FGPARP(L,I) = DTDP * FGPARP(L,I) * TWO
          FGPERP(L,I) = DTDP * FGPERP(L,I) * TWO
C
        end do
C
        do L = 1,LMNB
C
          if (MB(L).ne.0 .or. NB(L).ne.0) then
            if (MB(L) .ne. 0) then
CPERF       FPHV(L,I) = + 1./(TPI*MB(L)) * FPHVT(L,I)
              FPHV(L,I) = +1./(MB(L))*FPHVT(L,I)
            else
CPERF       FPHV(L,I) = - 1./(TPI*NB(L)) * FPHVP(L,I)
              FPHV(L,I) = -1./(NB(L))*FPHVP(L,I)
            end if
          end if
C
        end do
C
        if ((I.le.4.or.I.gt.NI-5) .and. LVMTPR.eq.1) then
C         IF(I.GT.NI-5          ) THEN
          do L = 1,LMNB
            NBPFP = NB(L) / NPER
 1000       format (1x,'BOFOU',4i3,1p4e15.6)
CPERF     WRITE (16,1000) I,L,MB(L),NB(L),FR(L,I),FZ(L,I),FPHV(L,I)
            write (iunit_16,1000)
     &            I, L, MB(L), NBPFP, FR(L,I), FZ(L,I), FPHV(L,I),
     &            FBSQ(L,I)
CPERF     WRITE ( 6,1000) I,L,MB(L),NB(L),FR(L,I),FZ(L,I),FPHV(L,I)
            if (lscreen_trp) write (6,1000)
     &            I, L, MB(L), NBPFP, FR(L,I), FZ(L,I), FPHV(L,I),
     &            FBSQ(L,I)
CPERF     WRITE ( 6,1000) I,L,MB(L),NB(L),FR(L,I),FZ(L,I),FPHV(L,I)
          end do
        end if
      end do
      end subroutine vmtobo
C-----------------------------------------------------------------------
C  15.12.89        LAST MODIFICATION 16.02.94     UHS: extint DATA D
C-----------------------------------------------------------------------
C
      subroutine extint(ni,njk,lmnb,mm,nmin,nmax,nper,lmetpr,rplmin,mb,
     &                  nb,lfrz,tsin,tcos,ri,zi,phvi,fr,fz,fphv,fri,fzi,
     &                  fphvi)
C
C      INTERPOLATION TO INTEGER GRID FOR FRI, FZI AND FPHVI
C
C
C.. Implicits ..
      USE tpr_param, ONLY: LFRZ_EQ_MMAX, iunit_16, lscreen_trp
      implicit none
C
C.. Formal Arguments ..
      integer nmin,nmax,njk,lmnb,ni,mm,nper,lmetpr,mb(*),nb(*),
     &        lfrz(0:LFRZ_EQ_MMAX,nmin:nmax)
      real rplmin,tsin(njk,*),tcos(njk,*),ri(njk,0:*),zi(njk,0:*),
     &     phvi(njk,0:*),fr(lmnb,*),fz(lmnb,*),fphv(lmnb,*),
     &     fri(lmnb,0:*),fzi(lmnb,0:*),fphvi(lmnb,0:*)
C
C.. Local Scalars ..
      integer i,JK,l,m,n
      real FIM,FIP,frzpmx
C
C.. Intrinsic Functions ..
      intrinsic MAX, abs
C
C ... Executable Statements ...
C
C
      do l = 1,lmnb
        do m = 0,mm
          do n = nmin,nmax
            if (mb(l).eq.m .and. nb(l).eq.n*nper) then
              frzpmx = 1.e-99
              do i = 1,ni
                frzpmx = MAX(frzpmx,abs(fr(l,i)),abs(fz(l,i)),
     &                       abs(fphv(l,i)))
              end do
              if (frzpmx .gt. rplmin) then
                lfrz(m,n) = 1
              end if
            end if
          end do
        end do
C
        if (MB(L) .eq. 0) then
          do i = 1,ni-1
            FRI(L,I) = 0.5 * (FR(L,I)+FR(L,I+1))
            FZI(L,I) = 0.5 * (FZ(L,I)+FZ(L,I+1))
          end do
        else
          do i = 1,ni-1
C
            FIM = 0.5 * ((I)/(I-0.5))**(mb(l)/2.)
            FIP = 0.5 * ((I)/(I+0.5))**(mb(l)/2.)
            FRI(L,I) = FIM*FR(L,I) + FIP*FR(L,I+1)
            FZI(L,I) = FIM*FZ(L,I) + FIP*FZ(L,I+1)
          end do
        end if
        do i = 1,ni-1
          FPHVI(L,I) = 0.5 * (FPHV(L,I)+FPHV(L,I+1))
        end do
        if (MB(L).eq.0 .and. NB(L).eq.0) then
          do i = 1,ni-1
            FPHVI(L,I) = 0.
          end do
        end if
C--sh-000831   30 CONTINUE
C
        if (MB(L) .eq. 0) then
          FRI(L,0) = 1.5*FR(L,1) - 0.5*FR(L,2)
          FZI(L,0) = 1.5*FZ(L,1) - 0.5*FZ(L,2)
          FPHVI(L,0) = 0.
        else
          FRI(L,0) = 0.
          FZI(L,0) = 0.
          FPHVI(L,0) = 0.
        end if
C--sh-000831   40  CONTINUE
C
C       FIM = ( NI/(NI-0.5))**(mb(l)/2.)
C       FIM = 1.5 * ( NI/(NI-0.5))**(mb(l)/2.)
C       FIp = 0.5 * ( NI/(NI-1.5))**(mb(l)/2.)
        fim = 1.5
        fip = 0.5
C
        if (MB(L) .eq. 0) then
          FRI(L,NI) = 1.5*FR(L,NI) - 0.5*FR(L,NI-1)
          FZI(L,NI) = 1.5*FZ(L,NI) - 0.5*FZ(L,NI-1)
        else
C           FRI(L,NI) =       FIM * FR(L,NI )
C           FZI(L,NI) =       FIM * FZ(L,NI )
          FRI(L,NI) = FIM*FR(L,NI) - fip*fr(l,ni-1)
          FZI(L,NI) = FIM*FZ(L,NI) - fip*fz(l,ni-1)
        end if
        FPHVI(L,NI) = 1.5*FPHV(L,NI) - 0.5*FPHV(L,NI-1)
        if (MB(L).eq.0 .and. NB(L).eq.0) then
          FPHVI(L,NI) = 0.
        end if
C--sh-000831   50 CONTINUE
C
        if (LMETPR .eq. 1) then
          do I = 0,4
C--sh-000831   51    CONTINUE
 1001       format ('FR/ZI:',1p3e15.6,4i4)
            write (iunit_16,1001)
     &            FRI(L,I), FZI(L,I), FPHVI(L,I), L, MB(L), NB(L), I
          end do
          do I = NI-4,NI
            write (iunit_16,1001)
     &            FRI(L,I), FZI(L,I), FPHVI(L,I), L, MB(L), NB(L), I
          end do
        end if
C
C     RI, ZI, RSQI AND PHVI ON INTEGER GRID
C
        do I = 0,NI
C
          do JK = 1,NJK
            RI(JK,I) = RI(JK,I) + FRI(L,I)*TCOS(JK,L)
            ZI(JK,I) = ZI(JK,I) + FZI(L,I)*TSIN(JK,L)
            PHVI(JK,I) = PHVI(JK,I) + FPHVI(L,I)*TSIN(JK,L)
          end do
C
        end do
C
C     RI, ZI, RSQI AND PHVI ON INTEGER GRID
C
      end do
      end subroutine extint
C-----------------------------------------------------------------------
C  23.09.88        LAST MODIFICATION 15.02.12     UHS: METRICT DATA D
C-----------------------------------------------------------------------
C
      subroutine METRIC(ni,njk,lmnb,s,fpp,ftp,cjv,civ,mb,nb,tsin,tcos,r,
     &                  z,phv,rt,zt,rp,zp,rs,zs,rsq,ri,zi,phvi,bsq,bjac,
     &                  vjac,gttl,gtpl,gppl,gssl,gstl,gspl,fr,fz,fbsq,
     &                  fphv,phvp,phvt,fgparp,gparp,fgperp,gperp,
     &                  fsigmb,sigmab)
C
C     COMPUTES METRIC ELEMENTS IN BOOZERS COORDINATES, TOGETHER
C              WITH BJAC, ETC. (PRELIMINARY VERSION)
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer njk,lmnb,ni,mb(*),nb(*)
      real s(0:*),fpp(*),ftp(*),cjv(*),civ(*),tsin(njk,*),tcos(njk,*),
     &     r(njk,0:*),z(njk,0:*),phv(njk,*),rt(njk,*),zt(njk,*),
     &     rp(njk,*),zp(njk,*),rs(njk,*),zs(njk,*),rsq(njk,*),
     &     ri(njk,0:*),zi(njk,0:*),phvi(njk,0:*),bsq(njk,0:*),
     &     bjac(njk,0:*),vjac(njk,0:*),gttl(njk,0:*),gtpl(njk,0:*),
     &     gppl(njk,0:*),gssl(njk,0:*),gstl(njk,0:*),gspl(njk,0:*),
     &     fr(lmnb,*),fz(lmnb,*),fbsq(lmnb,*),fphv(lmnb,*),phvp(*),
     &     phvt(*)
      real, dimension(lmnb,ni)  :: fgparp ,fgperp ,fsigmb
      real, dimension(njk,ni)   ::  gparp , gperp ,sigmab
C
C.. Local Scalars ..
      integer i,JK,L
      real PHVSJK,RSJK,TBRP,TBRT,TBZP,TBZT,tsi,ZSJK
C
C ... Executable Statements ...
C
C
C     JACOBIAN AND METRIC ELEMENTS ON HALF GRID
C
C     EQUILIBRIUM QUANTITIES ON HALF INTEGER BOOZER COORDINATE GRID.
C     THETA/PHI - DERIVATIVES
C     INITIALIZE QUANTITIES. NOTE PHV INITIALIZED IN VMTOBO.
C
C     THE HALF MESH CARRIES CELLS I = 1 ... NI ONLY: THERE IS NO CELL
C     BELOW S(0), SO THE I = 0 SLOT OF THESE 0:NI ARRAYS IS PADDING
C     THAT THE LOOP BELOW NEVER ASSIGNS.  PARVEC STILL SERIALISES THE
C     WHOLE EXTENT OF R, Z, BJAC, GSSL, GSTL AND GTTL TO UNIT 23, SO
C     THE PAD IS ZEROED HERE INSTEAD OF BEING WRITTEN OUT AS WHATEVER
C     THE ALLOCATOR HANDED BACK.
      do JK = 1,NJK
        R(JK,0)    = 0.
        Z(JK,0)    = 0.
        BSQ(JK,0)  = 0.
        BJAC(JK,0) = 0.
        GTTL(JK,0) = 0.
        GTPL(JK,0) = 0.
        GPPL(JK,0) = 0.
        GSSL(JK,0) = 0.
        GSTL(JK,0) = 0.
        GSPL(JK,0) = 0.
      end do
C
      do i = 1,ni
        tsi = 1. / (s(i)-s(i-1))
C
        do JK = 1,NJK
          R(JK,I) = 0.
          Z(JK,I) = 0.
          bsq(JK,I) = 0.
          RT(JK,I) = 0.
          ZT(JK,I) = 0.
          RP(JK,I) = 0.
          ZP(JK,I) = 0.
          phvp(jk) = 1.
          PHVt(JK) = 0.
          GPARP(JK,I)  = 0.
          GPERP(JK,I)  = 0.
          SIGMAB(JK,I) = 0.
        end do
C
        do L = 1,LMNB
C
          do JK = 1,NJK
C
            TBRT = -MB(L)*TSIN(JK,L)
            TBZT = MB(L) * TCOS(JK,L)
            TBRP = NB(L) * TSIN(JK,L)
            TBZP = -NB(L)*TCOS(JK,L)
            R(JK,I) = R(JK,I) + FR(L,I)*TCOS(JK,L)
            Z(JK,I) = Z(JK,I) + FZ(L,I)*TSIN(JK,L)
            BSQ(JK,I)    = BSQ(JK,I)    + FBSQ  (L,I)*TCOS(JK,L)
            GPARP(JK,I)  = GPARP(JK,I)  + FGPARP(L,I)*TCOS(JK,L)
            GPERP(JK,I)  = GPERP(JK,I)  + FGPERP(L,I)*TCOS(JK,L)
            SIGMAB(JK,I) = SIGMAB(JK,I) + FSIGMB(L,I)*TCOS(JK,L)
            PHV(JK,I) = PHV(JK,I) + FPHV(L,I)*TSIN(JK,L)
            RT(JK,I) = RT(JK,I) + FR(L,I)*TBRT
            ZT(JK,I) = ZT(JK,I) + FZ(L,I)*TBZT
            RP(JK,I) = RP(JK,I) + FR(L,I)*TBRP
            ZP(JK,I) = ZP(JK,I) + FZ(L,I)*TBZP
            PHVT(JK) = PHVT(JK) + FPHV(L,I)*TBZT
            PHVP(JK) = PHVP(JK) + FPHV(L,I)*TBZP
          end do
C
        end do
C
        do JK = 1,NJK
C
C     S - DIFFERENCING
C
          RSJK = (RI(JK,I)-RI(JK,I-1)) * TSI
          ZSJK = (ZI(JK,I)-ZI(JK,I-1)) * TSI
          PHVSJK = (PHVI(JK,I)-PHVI(JK,I-1)) * TSI
          RS(JK,I) = RSJK
          ZS(JK,I) = ZSJK
          RSQ(JK,I) = R(JK,I)**2
C--sh-000831         rsqsjk     = ( rsq(jk,i) - rsq(jk,i-1)) * tsi
C--sh-000831         rsqth      = r(jk,i) * rt(jk,i)
C--sh-000831         rsqph      = r(jk,i) * rp(jk,i)
C
C     BJAC COMPUTED FROM BSQ GOT FROM DIRECT INTEGRATION:
C
          BJAC(JK,I) = (FPP(I)*CJV(I)-FTP(I)*CIV(I)) / BSQ(JK,I)
     &                 / SIGMAB(JK,I)
C
C     L(OWER) M.E.
C
          GTTL(JK,I) =
     &      (rt(jk,i)*rt(jk,i)+rsq(jk,i)*phvt(jk)*phvt(jk)+
     &       zt(jk,i)*zt(jk,i)) / bjac(jk,i)
C
C     GPPL AND GTPL COMPUTED USING EQUILIBRIUM STUFF AND GTTL
C
          GTPL(JK,I) = CJV(I)/(FTP(I) * SIGMAB(JK,I))
     &               - FPP(I)/FTP(I)*GTTL(JK,I)
C
          GPPL(JK,I) =
     &      -(FPP(I)*CJV(I)+FTP(I)*CIV(I))/(SIGMAB(JK,I) * FTP(I)**2)
     &       +     (FPP(I)/FTP(I))**2*GTTL(JK,I)
C
C     FROM HERE NO STRICT SQUARE BEFORE AVERAGING!
          GSTL(JK,I) =
     &      (rsjk*rt(jk,i)+rsq(jk,i)*phvsjk*phvt(jk)+zsjk*zt(jk,i)) /
     &      bjac(jk,i)
          GSPL(JK,I) =
     &      (rsjk*rp(jk,i)+rsq(jk,i)*phvsjk*phvp(jk)+zsjk*zp(jk,i)) /
     &      bjac(jk,i)
          GSSL(JK,I) =
     &      (rsjk*rsjk+rsq(jk,i)*phvsjk*phvsjk+zsjk*zsjk) / bjac(jk,i)
C
C--THE BOOZER JACOBIAN COMPUTED FROM THE GEOMETRY STORED IN vjac.
          vjac(jk,i) =
     &      r(jk,i) *
     &      (rsjk*(phvt(jk)*zp(jk,i)-phvp(jk)*zt(jk,i))+
     &       phvsjk*(zt(jk,i)*rp(jk,i)-zp(jk,i)*rt(jk,i))+
     &       zsjk*(rt(jk,i)*phvp(jk)-rp(jk,i)*phvt(jk)))
C          vjac(jk,i) = 0.5 *
C     $ (rsqsjk * (phvt(jk) * zp(jk,i) - phvp(jk) * zt(jk,i))
C     $ +phvsjk * (  zt(jk,i) * rsqph   - zp(jk,i) * rsqth)
C     $ +zsjk * (   rsqth * phvp(jk) - rsqph * phvt(jk)))
Cbound      if (i.ge.ni-2 .and. jk.le.nj)
Cbound     $ write (16,1009)i,vjac(jk,i),r(jk,i),rsjk,zsjk,phvsjk,rt(jk,i)
Cbound     $,zt(jk,i)
C
C     IF(I.LE.6.AND.JK.LE.13)WRITE(16,1002)
C    $   I,JK,RSJK**2, RSQ(JK,I)*PHVSJK**2, ZSJK**2
C1002 FORMAT(1X,'GSSL',2I3,1P3E15.6)
C
        end do
C
      end do
      end subroutine metric
C--------0---------0---------0---------0---------0---------0---------0-c
C  23.09.88          LAST MODIFICATION 29.04.24  UHS: BOPHYST DATA D
C-----------------------------------------------------------------------
C
      subroutine BOPHYS(ni,njk,lmnb,lmnb0,mm,nmin,nmax,lcurrf,lvmtpr,
     &                  lpress,rplmin,djp,dtdp,s,ftp,fpp,ftpp,fppp,ci,
     &                  cj,cip,cjp,pp,wmag,vp,cipi,cjpi,pvpi,pth,ppi,
     &                  equi,civ,cjv,vvp,mb,nb,tsin,tcos,lfrz,gttl,gtpl,
     &                  gppl,gssu,gstl,gspl,bjac,bjacs,vjac,sigbs,bp,bt,
     &                  bsq,fri,fbjac,fgparp,fsigbs,fphv,fbsq,glm,
     &                  bgradg,gparp,parpav,parpvi,sigmab,taub,gperp,
     &                  ftaub,fgperp,pphotj,fparjp,fpark,parjp,parkur,
     &                  curfac)
C
C-----------------------------------------------------------------------
C     RECONSTRUCTION OF EQUILIBRIUM IN BC
C-----------------------------------------------------------------------
C
C
C.. Implicits ..
      USE tpr_param, ONLY: LFRZ_EQ_MMAX, iunit_16, lscreen_trp
      implicit none
C
C.. Formal Arguments ..
      integer :: njk,nmin,nmax,lmnb,lmnb0,ni,mm,lcurrf,lvmtpr,lpress
      integer, dimension(0:LFRZ_EQ_MMAX,nmin:nmax) :: lfrz
      real, dimension(ni)  :: ci   ,cj    ,cip    ,cjp    ,pp    ,wmag
     &                       ,vp   ,cipi  ,cjpi   ,pvpi   ,pth   ,ppi
     &                       ,equi ,civ   ,cjv    ,vvp
      real, dimension(njk,lmnb)  :: tsin  ,tcos
      real, dimension(lmnb,ni)   :: ftaub ,fpark  ,fparjp ,fgparp,fgperp
     &                             ,fphv  ,fbsq
      real, dimension(lmnb,0:ni) :: fsigbs,fbjac  ,fri
      real, dimension(njk,ni)    :: gparp ,sigmab ,taub   ,gperp ,pphotj
     &                             ,parjp ,parkur
      real, dimension(njk,0:ni)  :: sigbs ,bsq    ,gttl   ,gtpl  ,gppl
     &                             ,gssu  ,gstl   ,gspl   ,bjac  ,bjacs
     &                             ,vjac  ,bp     ,bt
      real, dimension(njk)       :: bgradg
      real, dimension(ni)        :: parpav,parpvi
      real, dimension(0:ni)      :: s
      real, dimension(ni+1)      :: ftp   ,fpp    ,fppp   ,ftpp
      real, dimension(ni,4)      :: glm
      real                       :: curfac,b0r0   ,rplmin ,djp   ,dtdp
      integer, dimension(lmnb)   :: mb    ,nb
C
C.. Local Scalars ..
      integer I,JK,L,m,mboo,n
      real DIFJAC,dvol,EQUIN,FPPI,FTPI,PMN,T7,T8,tds,tsi,djpboo
C
C.. Local Arrays ..
C     VPH(I) IS THE HALF MESH VP ON THE CELL [S(I),S(I+1)].  IT IS KEPT
C     PER ROW BECAUSE THE LISTING BELOW DIVIDES PARPVI(I) BY IT AFTER
C     THE FILL LOOP HAS ENDED; A SCALAR WOULD HOLD ONLY THE LAST CELL'S
C     VALUE FOR EVERY PRINTED ROW.
      real, dimension(ni)        :: VPH
C
C.. External Calls ..
      external mercie
C
C.. Intrinsic Functions ..
      intrinsic ABS, MAX
C
!
C ... Executable Statements ...
C
C     Regularization belongs to this case, not an earlier host call.
      djpboo = max(djp,1.0e-16)
C
C     THE HALF MESH RUNS OVER I = 1 ... NI, SO THE I = 0 SLOT OF BJACS
C     AND SIGBS AND THE I = NI+1 SLOT OF FTPP AND FPPP ARE PADDING THAT
C     THIS ROUTINE NEVER ASSIGNS.  FTPP/FPPP CARRY THE EXTRA SLOT ONLY
C     TO MATCH FTP/FPP, WHICH DO USE IT.  PARVEC SERIALISES ALL FOUR
C     EXTENTS IN FULL TO UNIT 23, SO THE PADS ARE ZEROED HERE INSTEAD
C     OF BEING WRITTEN OUT AS WHATEVER THE ALLOCATOR HANDED BACK.
      do JK = 1,NJK
        BJACS(JK,0) = 0.
        SIGBS(JK,0) = 0.
      end do
      FTPP(NI+1) = 0.
      FPPP(NI+1) = 0.
C
C
      if (LCURRf .ne. 2) then
 2000   format (/'************** CI/J FROM BP/T *******************')
        write (iunit_16,2000)
      end if
      if (LCURRf .eq. 2) then
 2001   format (/'************** CI/J FROM VMEC *******************')
        write (iunit_16,2001)
      end if
      do I = 1,NI
C
        CI(I) = 0.
        CJ(I) = 0.
        VP(I) = 0.
        pvpi(i) = 0.
        WMAG(I) = 0.
        PARPAV(i) = 0.
        dvol = (s(i)-s(i-1)) * dtdp
C
!..BP AND BT CORRESPOND TO THE ACTUAL MAGNETIC FIELDS IN THE COVARIANT
!..REPRESENTATION. THE CURRENT FLUX FUNCTIONS CI AND CJ CORRESPOND TO SIGMA
!..TIMES THE MAGNETIC FIELD COMPONENTS.
        do JK = 1,NJK
C
          BP(JK,I) = (GPPL(JK,I)*FTP(I)+GTPL(JK,I)*FPP(I))
C
          BT(JK,I) = (GTPL(JK,I)*FTP(I)+GTTL(JK,I)*FPP(I))
C
C     FBSQ(L,I) AND BSQ(JK,I) IS COMPUTED DIRECTLY IN VMTOBO (LIKE R/Z)
C
C          BSQ(JK,I) = (  GPPL(JK,I) * FTP(I)**2
C    $                +2.*GTPL(JK,I) * FPP(I) * FTP(I)
C    $                  + GTTL(JK,I) * FPP(I)**2  ) / BJAC(JK,I)
C
          if (LCURRf .ne. 2) then
            CI(I) = CI(I) - DTDP*BP(JK,I) * SIGMAB(JK,I)
            CJ(I) = CJ(I) + DTDP*BT(JK,I) * SIGMAB(JK,I)
          end if
          if (LCURRf .eq. 2) then
            CI(I) = CIV(I)
            CJ(I) = CJV(I)
          end if
          VP(I) = VP(I) - DTDP*BJAC(JK,I)
          pvpi(i) = pvpi(i) - dtdp*vjac(jk,i)
C
        end do
C
!...MAGNETIC FIELD ENERGY AND FLUX SURFACE AVERAGE OF PARALLEL
!...ENERGETIC SPECIES PRESSURE
        do JK = 1,NJK
          WMAG(I) = WMAG(I) + 0.5*BSQ(JK,I)*BJAC(JK,I)*DVOL
          PARPAV(I) = PARPAV(I) + DTDP  * GPARP(JK,I)
C
        end do
C
      end do
 1033 format (
     &'DIFFERENTIAL VOLUMES FROM GEOMETRIC AND MAGNETIC BOOZER J',
     &'ACOBIANS'
     &)
C
C      write (6,1033)
      write (iunit_16,1033)
      do i = 1,ni
 1034   format (23x,1p1e13.6,5x,1p1e13.6)
C      write (6,1034) pvpi(i),vp(i)
        write (iunit_16,1034) pvpi(i), vp(i)
      end do
C
      mboo = 0
      do m = 0,mm
        do n = nmin,nmax
          mboo = mboo + lfrz(m,n)
        end do
      end do
 1036 format (
     &/
     &'Modes in the Boozer Table in which R,Z,Phi Fourier Amplit',
     &'ude exceeds:'
     &,/25x,1p1e13.5,3x,i4,/)
      write (iunit_16,1036) rplmin, mboo
      do n = nmin,nmax
 1037   format (5x,37i2,i6)
        write (iunit_16,1037) (lfrz(m,n), m = 0,LFRZ_EQ_MMAX), n
      end do
C
      do I = 1,NI-1
C
        tsi = 2.0 / (s(i+1)-s(i-1))
        VPH(I) = 0.5 * (VP(I+1)+VP(I))
        FTPI = 0.5 * (FTP(I+1)+FTP(I))
        FPPI = 0.5 * (FPP(I+1)+FPP(I))
        CIPI(I) = TSI * (CI(I+1)-CI(I))
        CJPI(I) = TSI * (CJ(I+1)-CJ(I))
        PVPI(I) = TSI * (PTH(I+1)-PTH(I))
        PARPVI(I) = 0.5 * (PARPAV(I+1) + PARPAV(I))
        EQUIN = ABS(CJPI(I)*FPPI) + ABS(CIPI(I)*FTPI)
     &        + ABS(VPH(I)*PVPI(I)) + ABS(PARPVI(I))
        EQUI(I) = ((CJPI(I)*FPPI-CIPI(I)*FTPI)+PARPVI(I)
     &          - VPH(I)*PVPI(I)) / EQUIN
        PPI(I) = (CJPI(I)*FPPI-CIPI(I)*FTPI+PARPVI(I)) / VPH(I)
      end do
      pvpi(ni) = 0.
 1002 format (
     &//1x,'***** BOPHYS, RECONSTRUCTED EQUILIBRIUM *****',
     &/1x,'HALF MESH QUANTITIES, DEFINED ON I = 1 ... NI-1',
     &//3x,
     &'I',5x,'VP(I)',8x,'PPI(I)',6x,'PVPI(I)',5x,'PARPVI(I)',6x,
     &'CJPI(I)',6x,'CIPI(I)',5x,' EQUI',/)
C
C     EVERY COLUMN BUT VP IS A HALF MESH DIFFERENCE ACROSS
C     [S(I),S(I+1)], SO THE LOOP ABOVE DEFINES I = 1 ... NI-1 ONLY.
C     THERE IS NO CELL ABOVE S(NI): PRINTING I = NI HERE SERIALISED
C     WHATEVER THE ALLOCATOR LEFT IN PPI/PARPVI/CJPI/CIPI/EQUI.
            if (lscreen_trp) write (6,1002)
C     WRITE(16,1002)
      do I = 1,NI-1
C-----------------------------------------------------------------------
 1003   format (1x,i3,1p7e13.4)
            if (lscreen_trp) write (6,1003)
     &        I, VP(I), PPI(I), PVPI(I),-PARPVI(I)/VPH(I),
     &        CJPI(I),CIPI(I), EQUI(I)
C        WRITE(16,1003)I,VP(I),PPI(I),PVPI(I),CJPI(I),CIPI(I),EQUI(I)
      end do
C
C     INTER/EXTRAPOLATION TO HALF GRID
C
      if (lpress .eq. 2) then
        do i = 1,ni-1
          ppi(i) = pvpi(i)
        end do
      end if
C
      do I = 2,NI-1
C
        tds = 2.0 / (s(i+1)+s(i)-s(i-1)-s(i-2))
        FPPP(I) = TDS * (FPP(I+1)-FPP(I-1))
        FTPP(I) = TDS * (FTP(I+1)-FTP(I-1))
        PP(I) = 0.5 * (PPI(I)+PPI(I-1))
        CIP(I) = 0.5 * (CIPI(I)+CIPI(I-1))
        CJP(I) = 0.5 * (CJPI(I)+CJPI(I-1))
C
!...NOTE ARRAY BJACS CONTAINS delta(ln(JACOBIAN))/delta(s)
        do JK = 1,NJK
          BJACS(JK,I) = TDS * (BJAC(JK,I+1)-BJAC(JK,I-1)) / BJAC(JK,I)
        end do
C
      end do
C
      FTPP(NI) = 2.0*FTPP(NI-1) - FTPP(NI-2)
      FPPP(NI) = 2.0*FPPP(NI-1) - FPPP(NI-2)
      PP(NI) = 1.5*PPI(NI-1) - PPI(NI-2)*0.5
      CIP(NI) = 1.5*CIPI(NI-1) - CIPI(NI-2)*0.5
      CJP(NI) = 1.5*CJPI(NI-1) - CJPI(NI-2)*0.5
      FTPP(1) = 2.0*FTPP(2) - FTPP(3)
      FPPP(1) = 2.0*FPPP(2) - FPPP(3)
      PP(1) = 1.5*PPI(1) - PPI(2)*0.5
      CIP(1) = 1.5*CIPI(1) - CIPI(2)*0.5
      CJP(1) = 1.5*CJPI(1) - CJPI(2)*0.5
C
      do JK = 1,NJK
C        GSSL (JK,1) = 3.0 * GSSL (JK,2)
C        GSTL (JK,1) = 2.0 * GSTL (JK,2)    -    GSTL (JK,3)
        BJACS(JK,1) = 2.0*BJACS(JK,2) - BJACS(JK,3)
        BJACS(JK,NI) = 2.0*BJACS(JK,NI-1) - BJACS(JK,NI-2)
      end do
C
C     CALL RADPLO(NI,PP,'PP$',1,0)
C     COMPUTE SIGBS (=BETA TILDE), BJAC(IN VJAC) FROM BJAC*BSQ=...
C        "    FOURIERCOEFFICIENTS OF BJAC IN BOTH WAYS
C                      "          STORED IN FBJAC AND FPHV (PREL.)
C
!      do l=1,lmnb
!       if (mb(l).eq.0 .and. nb(l).eq.0) then
!        lmnb0 = l
!       end if
!      end do
!      b0r0 = (1.5*fbsq(lmnb0,1) - 0.5*fbsq(lmnb0,2)) /
!     &                                     (fri(lmnb0,0) * fri(lmnb0,0))
Cball      vp0 = 1.5*vp(1) - 0.5*vp(2)
C
C --- OUTPUT FOR BALLOONING CALCULATION
Cball      write (25,1655) ni, lmnb, b0r0, vp0
Cball      write (25,1656) (mb(l),l=1,lmnb), (nb(l),l=1,lmnb)
C--sh-000831 1655 format (2i5,1p2e15.6)
C--sh-000831 1656 format (12i6)
C
      do I = 1,NI
C
       IF (lcurrf == 9) THEN
C--  COMPUTE sigma B_s GEOMETRICALLY WHEN LCURRF=9
        do JK = 1,NJK
        SIGBS(JK,I) = SIGMAB(jk,i)*(FPP(I)*GSTL(JK,I)+FTP(I)*GSPL(JK,I))
        VJAC(JK,I) = (FPP(I)*CJ(I)-FTP(I)*CI(I)) / BSQ(JK,I)
        end do
       ELSE
        do JK = 1,NJK
          VJAC(JK,I) = (FPP(I)*CJ(I)-FTP(I)*CI(I)) / BSQ(JK,I)
        end do
       ENDIF
C
!...COMPUTE FOURIER AMPLITUDES OF JACOBIAN (for comparison purposes),
!...sigma B_s AND PART OF THE A7 COEFFICIENT.
        do L = 1,LMNB
C
Cbjac         FBJAC(L,I) = 0.
          FPHV(L,I)   = 0.
          FSIGBS(L,I)   = 0.
C
C
        IF (LCURRF == 9) THEN
C...COMPUTE FOURIER AMPLITUDES OF GEOMETRIC sigma B_s
          do JK = 1,NJK
            FSIGBS(L,I) = FSIGBS(L,I) + SIGBS(JK,I)*TSIN(JK,L)
            FPHV(L,I)   = FPHV(L,I)   + VJAC(JK,I) *TCOS(JK,L)
          end do
        ELSE
          do JK = 1,NJK
Cbjac         FBJAC(L,I) = FBJAC(L,I)
Cbjac     $              + BJAC(JK,I) *TCOS(JK,L)
            FPHV(L,I) = FPHV(L,I) + VJAC(JK,I)*TCOS(JK,L)
          end do
        ENDIF
C
Cbjac      FBJAC(L,I) = 2. * DTDP * FBJAC(L,I)
          FPHV(L,I) = 2. * DTDP * FPHV(L,I)
            FPHV(lmnb0,i) = 0.5 * FPHV(lmnb0,i)
         IF (LCURRF == 9)  FSIGBS(L,I) = 2. * DTDP * FSIGBS(L,I)
            FSIGBS(lmnb0,i) = 0.
!          if (mb(l).eq.0 .and. nb(l).eq.0) then
!            fphv(l,i) = 0.5 * fphv(l,i)
!          end if
C-----------------------------------------------------------------------
C
C     COMPARE (DISCRETIZED) BJAC COEFFICIENTS WITH PHV(=BJAC) COMPUTED
C     BY DIRECT INTEGRATION OVER BSQ
C
          DIFJAC = 2. * (FBJAC(L,I)-FPHV(L,I)) / (VP(I)+VVP(I))
C
          if (ABS(DIFJAC).ge.1.e-06 .and. LVMTPR.eq.1) then
 1006       format (1x,3i4,1p2e20.8,1p3e10.2)
            write (iunit_16,1006)
     &            I, MB(L), NB(L), VP(I), VVP(I), FBJAC(L,I), FPHV(L,I),
     &            DIFJAC
          end if
C
C..DETERMINATION OF THE FOURIER AMPLITUDES OF (sigma B_s) STORED IN
C..fsigbs USING THE RADIAL FORCE BALANCE RELATION MAGNETIC DIFFERENTIAL EQN.
         IF (LCURRF.NE.9) THEN
          if (MB(L).ne.0 .or. NB(L).ne.0) then
            PMN         = MB(L) * FPP(I) - NB(L) * FTP(I)
            PMN = PMN / (PMN*PMN + DJPBOO * (PMN+FPP(I)) * (PMN+FPP(I)))
*******
            FSIGBS(L,I) = (PP(I) * FBJAC(L,I) + FGPARP(L,I) ) * PMN
!     &                   * PMN / (PMN*PMN+DJP)
*******
            FPARJP(L,I) = (MB(L)*CI(I)-NB(L)*CJ(I))* PP(I) *FBJAC(L,I) /
     &                   (CJ(I)*FPP(I)-CI(I)*FTP(I)) * PMN
!    &                   /(PMN*PMN+DJP)
          end if
         END IF
            FPARK(L,I)  = (MB(L)*CI(I)-NB(L)*CJ(I))*FSIGBS(L,I) /
     &                     (CJ(I) * FPP(I) - CI(I) * FTP(I))
        end do
           FPARK(LMNB0,I) = (CJ(I) * CIP(I) - CI(I) * CJP(I)) /
     &                    (CJ(I) * FPP(I) - CI(I) * FTP(I))
           FPARJP(LMNB0,I) = curfac * FPARK(LMNB0,I)       !NOT QUITE RIGHT FOR GEOMETRIC CONSTRUCTION
C
C
!..GSSU CORRESPONDS TO (sigma)^2 TIMES GRAD(s).GRAD(s)
        T7 = (CJ(I)*FPP(I)-CI(I)*FTP(I)) / (FTP(I)*FTP(I))
        T8 = CJ(I) * CJ(I) / (FTP(I)*FTP(I))
        IF (LCURRF == 9) THEN      !INITIALISATION FOR GEOMETRIC CONSTRUCTION OF CURRENTS
        do JK = 1,NJK
          GSSU(JK,I) = T7*SIGMAB(JK,I)*GTTL(JK,I) - T8
          TAUB(JK,I) = 0.
          PPHOTJ(JK,I) = 0.
          PARKUR(JK,I) = 0.
        end do
        ELSE      !INITIALISATION FOR MAGNETIC CONSTRUCTION OF CURRENTS
        do JK = 1,NJK
          GSSU(JK,I) = T7*SIGMAB(JK,I)*GTTL(JK,I) - T8
          SIGBS(JK,I) = 0.
          TAUB(JK,I) = 0.
          PPHOTJ(JK,I) = 0.
          PARKUR(JK,I) = 0.
          PARJP (JK,I) = 0.
        end do
        ENDIF
C
!..sigbs CALCULATED HERE CORRESPONDS TO (sigma B_s).
!..CALCULATE PART OF A7 COEFFICIENT (PPHOTJ) IN REAL SPACE
        do L = 1,LMNB
            PMN         = MB(L) * FPP(I) - NB(L) * FTP(I)
        IF (LCURRF == 9) THEN      !GEOMETRIC CONSTRUCTION OF CURRENTS
          do JK = 1,NJK
            PPHOTJ(JK,I)= PPHOTJ(JK,I)- PMN * (FGPARP(L,I)-FGPERP(L,I))
     &                                                  * TSIN(JK,L)
            TAUB(JK,I)  = TAUB(JK,I)  + FTAUB(L,I)      * TCOS(JK,L)
            PARKUR(JK,I)= PARKUR(JK,I)+ FPARK(L,I)      * TCOS(JK,L)
          end do
        ELSE      !MAGNETIC CONSTRUCTION OF CURRENTS
          do JK = 1,NJK
            SIGBS(JK,I) = SIGBS(JK,I) + FSIGBS(L,I)     * TSIN(JK,L)
            PPHOTJ(JK,I)= PPHOTJ(JK,I)- PMN * (FGPARP(L,I)-FGPERP(L,I))
     &                                                  * TSIN(JK,L)
            TAUB(JK,I)  = TAUB(JK,I)  + FTAUB(L,I)      * TCOS(JK,L)
            PARKUR(JK,I)= PARKUR(JK,I)+ FPARK(L,I)      * TCOS(JK,L)
            PARJP(JK,I) = PARJP(JK,I) + FPARJP(L,I)     * TCOS(JK,L)
          end do
        ENDIF
        end do
        IF (LCURRF == 9) THEN
          do JK = 1,NJK
              PARJP(JK,I)=PARKUR(JK,I) / SIGMAB(JK,I)
          end do
        END IF
!
C      WRITE (16,1004)
C1004 FORMAT(/1X,'FBS(1...4),CJP,CIP'/)
C      WRITE (16,1005) I,(FBS(L,I),L=1,4),CJP(I),CIP(I)
C1005 FORMAT(I4,1P4E11.4,1X,1P2E11.4)
C
C     CI,FPP AND VP MULTIPLIED BY NSTA:
C
CPERF      CI(I) = CI(I) * NSTA
CPERF     CIP(I) =CIP(I) * NSTA
CPERF      VP(I) = VP(I) * NSTA
CPERF     FPP(I) = FPP(I) * NSTA
CPERF    FPPP(I) =FPPP(I) * NSTA
C
      end do
      do JK = 1,NJK
        SIGBS(JK,1) = 2.*SIGBS(JK,2) - SIGBS(JK,3)
      end do
C
      if (lpress .ne. -9) then
        call mercie(ni,njk,lmnb,dtdp,ftp,fpp,ftpp,fppp,ci,cj,pp,
     &              cjp,cip,mb,nb,tsin,gssu,fbjac,bjac,bjacs,parkur,
     &              parjp,sigmab,taub,sigbs,gparp,gperp,glm,bgradg)
      end if
C
C     CALL RADPLO(NI,   CI,'   CI$',1,0)
C     CALL RADPLO(NI,  CIP,'  CIP$',1,0)
C     CALL RADPLO(NI,   CJ,'   CJ$',1,0)
C     CALL RADPLO(NI,  CJP,'  CJP$',1,0)
C     CALL RADPLO(NI,  FPP,'  FPP$',1,0)
C     CALL RADPLO(NI, FPPP,' FPPP$',1,0)
C     CALL RADPLO(NI,  FBS,'   VP$',1,0)
      end subroutine bophys
C--------0---------0---------0---------0---------0---------0---------0-c
C  03.09.90          LAST MODIFICATION 30.05.05       UHS: MERCIE DATA D
C--------0---------0---------0---------0---------0---------0---------0-c
      subroutine mercie(ni,njk,lmnb,dtdp,ftp,fpp,ftpp,fppp,ci,cj,
     &                  pp,cjp,cip,mb,nb,tsin,gssu,fbjac,bjac,bjacs,
     &                  parkur,parjp,sigmab,taub,sigbs,gparp,gperp,glm,
     &                  bgradg)
C
C
C.. Implicits ..
      implicit none
C
C.. Parameters ..
      real tiny
      parameter (tiny = 1e-300)
C
C.. Formal Arguments ..
      integer                   :: njk,ni,lmnb
      integer, dimension(lmnb)  :: mb    ,nb
      real                      :: dtdp
!
      real, dimension(lmnb,0:ni):: fbjac
      real, dimension(njk,lmnb) :: tsin
      real, dimension(njk,0:ni) :: sigbs ,bjacs ,bjac  ,gssu
      real, dimension(njk,ni)   :: parkur,parjp ,sigmab,taub ,gparp
     &                            ,gperp
      real, dimension(njk)      :: bgradg
      real, dimension(ni+1)     :: ftp   ,fpp   ,fppp  ,ftpp
      real, dimension(ni)       :: ci    ,cj    ,cjp   ,cip  ,pp
      real, dimension(ni,4)     :: glm
C
C.. Local Scalars ..
      integer i,jk,l
      real :: dper  ,dsca  ,dsec  ,hdsc,  hdsq  ,hq  ,
     &        dperni,dscani,dsecni,hdscni,hdsqni,hqni,
     &        t0    ,t1    ,t2    ,t3    ,
     &        sigtau   ,pgradt   ,sqgbsq ,pmn
C
C.. Intrinsic Functions ..
      intrinsic abs, sqrt, merge
C
C ... Executable Statements ...
C
C
      do i = 1,ni
C
C..SURFACE QUANTITIES
        sqgbsq = fpp(i) * cj(i) - ftp(i) * ci(i)
        t0 = ftpp(i) - ftp(i)*fppp(i)/fpp(i)    ! q-prime x psi-prime
        t1 = sqgbsq / (t0*t0)
        t2 = cj(i) * fppp(i) - ci(i) * ftpp(i)
        t3 = t2 + cjp(i) * fpp(i) - cip(i) * ftp(i)
C
C..INITIALISATION
        hq = 0.
        hqni = 0.
        dper = 0.
        dsec = 0.
        hdsc = 0.
        hdsq = 0.
        dperni = 0.
        dsecni = 0.
        hdscni = 0.
        hdsqni = 0.
        do jk = 1,njk
          bgradg(jk) = 0.
        end do
C
C..THE DERIVATIVE OF B-sub-s WITH RESPECT TO THETA.
        do l = 1,lmnb
          pmn = mb(l) * fpp(i) - nb(l) * ftp(i)
          do jk = 1,njk
            bgradg(jk) = bgradg(jk) - pmn * fbjac(l,i) * tsin(jk,l)
!            bst(jk) = bst(jk) + mb(l)*fbs(l,i)*tcos(jk,l)
          end do
        end do
C
C..THE MERCIER COEFFICIENTS FOR FULL KO AND NONINTERACTING HOT PARTICLE MODEL
        do jk = 1,njk
          hq = hq + 1./gssu(jk,i)
          hqni = hqni + sigmab(jk,i)/gssu(jk,i)
          sigtau = sigmab(jk,i) / taub(jk,i)
          pgradt = bjac(jk,i) * pp(i)* (1. + sigtau) + gparp(jk,i)
     &             + sigtau * gperp(jk,i)
          dper   = dper + 1./(1.+sigtau) * pgradt * (pgradt
     &            - sqgbsq * bjacs(jk,i)
     &            + sigbs(jk,i) * bgradg(jk) / bjac(jk,i) + t3)
          dperni = dperni + bjac(jk,i) * (sigmab(jk,i)*bjac(jk,i) *pp(i)
     &            - sqgbsq * bjacs(jk,i) + t2)
!          dper = dper - bjacs(jk,i) + (pp(i)*bjac(jk,i)+t3)/bsq(jk,i)
!          dsca = cjp(i) - bst(jk) + t5/bsq(jk,i)
          dsec   = dsec   - parkur(jk,i)
          dsecni = dsecni - parjp(jk,i)
          hdsc = hdsc - parkur(jk,i) / gssu(jk,i)
          hdsq = hdsq + parkur(jk,i) * parkur(jk,i) / gssu(jk,i)
          hdscni = hdscni - parjp(jk,i) * sigmab(jk,i) / gssu(jk,i)
          hdsqni = hdsqni + parjp(jk,i) * sigmab(jk,i) / gssu(jk,i) *
     &                      parjp(jk,i)
        end do
        hq     = dtdp * t1 * hq
        hqni   = dtdp * t1 * hqni
        dper   = dtdp * dper           / (fpp(i) * fpp(i) * sqgbsq)
        dperni = dtdp * dperni * pp(i) / (fpp(i) * fpp(i) * sqgbsq)
        dsec   = dtdp * t0 * dsec   / fpp(i)
        dsecni = dtdp * t0 * dsecni / fpp(i)
!        write(25,2111) hq, hqni, dper, dperni, dsec, dsecni
        hdsc   = dtdp * t1 * t0 / fpp(i) * hdsc
        hdscni = dtdp * t1 * t0 / fpp(i) * hdscni
        hdsq   = dtdp * sqgbsq / (fpp(i)*fpp(i)) * hdsq
        hdsqni = dtdp * sqgbsq / (fpp(i)*fpp(i)) * hdsqni
        dsca   = hq   * (dper  -dsec  +hdsq)
        dscani = hqni * (dperni-dsecni+hdsqni)
        dper   = hq   * (dper  -dsec)   + hdsc
        dperni = hqni * (dperni-dsecni) + hdscni
        hdsq   = (hq  *hdsq  -hdsc  *hdsc)
        hdsqni = (hqni*hdsqni-hdscni*hdscni)
C--sh-000719      if (abs(hdsq).lt.1.e-800)hdsq=1.e-800
C--sh+000719>>>>>>>>>>
!        if (abs(hdsq) .lt. tiny) then
!          hdsq = tiny
!        end if
         hdsq  =merge(hdsq  ,tiny,abs(hdsq)>=tiny)
         hdsqni=merge(hdsqni,tiny,abs(hdsqni)>=tiny)
C--sh+000719<<<<<<<<<<
        hdsq   = 1. / hdsq
        hdsqni = 1. / hdsqni
        glm(i,2) = sqrt((dper*dper*hdsq+1.)*hdsq)
        glm(i,2) = 1. + 0.5*(dper*hdsq-glm(i,2))
        glm(i,1) = (0.5-hdsc)  *(0.5-hdsc)   - dsca
        glm(i,4) = sqrt((dperni*dperni*hdsqni+1.)*hdsqni)
        glm(i,4) = 1. + 0.5*(dperni*hdsqni-glm(i,4))
        glm(i,3) = (0.5-hdscni)*(0.5-hdscni) - dscani
C
      end do
 2111   format(1p6e14.6)
      end subroutine mercie
!
!      END BLOCK TPRGL2
