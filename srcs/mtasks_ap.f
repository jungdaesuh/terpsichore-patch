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

C-----------------------------------------------------------------------
C /13.07.04/ UHS        LAST MODIFIED 13.05.24/ UHS:  MTASKS_AP  DATA D
C-----------------------------------------------------------------------
C
      subroutine MTASKS_AP
C
      use tpr_param
      use physeq
      use radfct
      use triggs
      use paprpl
      use boofou
      use boorsp
      use boomet
      use bderiv
      use auxsta
      use stamat
      use copmat
      use recd2w
      use eigvec
      use auxint
      use compam
      use vgreen
      use pammat
C
C.. Implicits ..
      implicit none
C
C-----------------------------------------------------------------------
C.. Local Scalars ..
      integer i,j
      integer IEF,NCASE
      real ALAM,ALNORM,RNORM,XNORM,WP,WK,growth
!
C.. External Calls ..
      external FILTER, PAMERA, ENERGY, PARVEC
     &        , TPRALLOC_S
C
C     A REJECTED DECK MUST NOT REACH THE SOLVER: STABIN AND MTASKA now
C     RETURN INSTEAD OF TERMINATING, SO THE HOST'S SEQUENCE RUNS THROUGH
C     TO ITS CHECKPOINT WITH THE RESULT GLOBALS LEFT AT THE SENTINEL.
      if (lrun_error) return
C
C..   SET DIMENSIONS FOR PAMERA
      MD  = LMNS
      MDY = LMNS
      ND  = NI + IVAC
      ND1 = ND + 1
      NA  = (MD+MDY)*ND+MD
!
      call TPRALLOC_S
!
!      include 'common_auxint.inc'
!      include 'common_compam.inc'
!      include 'common_copmat.inc'
!      include 'common_paprpl.inc'
C
C.. Common Blocks ..
C... In/Out Status of Common:
C     For X to RMU: Maybe Read, Maybe Written
C     For RMUO: Not Read, Not Written
C
C... Variables in Common Block /EIGVEC/ ... THIS IS IN TPR_MODULE
!      real X(MD,ND1),Y(MDY,ND),XOLD(MD,ND1),YOLD(MDY,ND),RMU(MD,ND),
!     &     RMUO(MD,ND)
!      common /EIGVEC/ X,Y,XOLD,YOLD,RMU,RMUO
C... In/Out Status of Common:
C     For A to BU: Maybe Read, Maybe Written
C
C ... Executable Statements ...
      ALAM = 0.0
      ALNORM = 0.0
      RNORM = 0.0
      XNORM = 0.0
      do i=1,NA
         W(i) = 0.0
      end do
      do i=1,MD
         DT1(i) = 0.0
         DT2(i) = 0.0
         DTT1(i) = 0.0
         DTT2(i) = 0.0
         DTTY1(i) = 0.0
         DTTY2(i) = 0.0
         XPIVOT(i) = 0.0
      end do
      do i=1,2*MD
         SC1(i) = 0.0
         SC2(i) = 0.0
      end do
      do i=1,MDY
         DTY1(i) = 0.0
         DTY2(i) = 0.0
         YPIVOT(i) = 0.0
      end do
      do i=1,2*MDY
         SCY1(i) = 0.0
         SCY2(i) = 0.0
      end do
      do j=1,MD
         do i=1,MD
            BT1(i,j) = 0.0
            BT2(i,j) = 0.0
            BTY1(i,j) = 0.0
            BTY2(i,j) = 0.0
            CTE1(i,j) = 0.0
            CTE2(i,j) = 0.0
         end do
      end do
      do j=1,MDY
         do i=1,MD
            CTY1(i,j) = 0.0
            CTY2(i,j) = 0.0
        end do
      end do
      do j=1,ND1
         do i=1,MD
            DIX(i,j) = 0.0
            DX(i,j) = 0.0
            RPM(i,j) = 0.0
            IPIV_B(i,j) = 0
        end do
      end do
      do j=1,ND
         do i=1,MDY
            DIY(i,j) = 0.0
            DY(i,j) = 0.0
            RY(i,j) = 0.0
            IPIV_D(i,j) = 0
        end do
      end do
C
C-----------------------------------------------------------------------
C
C
C     FILL IN A AND B
C
      call FILTER(B,C,D,E,G,BL,BU,BI,Cc,DI,EI,GI,MD,ND,ND1,MDY)
C--sh-000901     $            ,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2
C
C     SAVE ALL MATRICES -> UNIT 27, TO BE READ BY ENERGY
C
Cpara         CALL SAVMAT
      M = MD
      N = ND
      MY = MDY
      NS2 = (N+1) / 2
C
C--sh-000901     $            ,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2
C
C     COMPUTE NEV SMALLEST EIGENVALUES, USE SHIFT FROM 1.001*W(IEF)
C     IF NEV = 1 THE INPUT VALUE FOR AL0 IS USED
C                (SEE COMMENTS ABOUT THE USE OF CHECK)
C
      do IEF = 1,NEV
C
!        if (NEV .gt. 1) then
!          AL0 = 1.0001 * W(IEF)
!        end if
C
        call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,Cc,DI,EI,GI,
     &              IPIV_D,IPIV_B,DX,DY,DIX,DIY,RPM,RY,ALAM,ALNORM,
     &              RNORM,XNORM,XI,ETA,XIO,ETAO,MD,ND,ND1,MDY,NI,
     &              NCASE)
C--sh-000901     $            ,TMP1,TMP2,TMPY1,TMPY2,AMAT,W,SCR1,SCR2
C
C     PAMERA REPORTS NONCONVERGENCE AND A FAILED RESIDUAL GATE THROUGH
C     lrun_error AND RETURNS.  STOPPING HERE IS WHAT KEEPS THE RESULT
C     GLOBALS AT THE SENTINEL: ENERGY AND PARVEC BELOW WOULD OTHERWISE
C     PUBLISH AN EIGENPAIR THAT DID NOT PASS ITS OWN GATE.
        if (lrun_error) return
C
C-----------------------------------------------------------------------
C
C     ENERGY: RECONSTRUCTS POTENTIAL AND KINETIC ENERGY CONTRIBUTIONS
C             AND THE RAYLEIGH QOUTIENT WK/WP
C             RESTORES ALL MATRICES
C
C-----------------------------------------------------------------------
        call ENERGY(NI,IVAC,LMNS,S,XI,ETA,BU,BL,Cc,DI,EI,GI,
     &              BB,BC,BD,BE,BG,WPSI,OMEGA2,WP,WK,
     &              WALF,LRHSPR,FTP,FPP,GLM,MD,ND,ND1,MDY,growth)
        if (lrun_error) return
C-----------------------------------------------------------------------
C
C     PARVEC: COMPUTES FOURIER AMPLITUDES OF THE COMPONENT OF THE
C             DISPLACEMENT VECTOR PARALLEL TO B
C
C-----------------------------------------------------------------------
       call PARVEC(ni,nvi,lmns,nsta,mms,nsmin,nsmax,mmaxdf,nmaxdf,mpinit
     &       ,lfrz,ms,ns,lefcpl,nper,nj,nk,njk,lmnb,mb,nb,omega2,xplo,
     &        pth,aiota,wpsi,am,pvp,pvpi,ftp,ql,xi,eta,rmu,c7,c8,c10,
     &        parity,s,fpp,cj,ci,pp,r,z,phv,rs,zs,rt,zt,rp,zp,bjac,
     &        sigbs,bjacs,gparp,gperp,sigmab,taub,parkur,parjp,curfac,
     &        gssl,gstl,gttl,fbjac,ftpp,fppp,cip,cjp,WP,WK,modelk)
        if (lrun_error) return
C
C     Publish the completed eigenpair after reconstructing its output.
        wp_global    = WP
        wk_global    = WK
        omega_global = OMEGA2
        growth_global = growth
 879    format (//1x,' WP = ',1p1e12.5,2x,' WK = ',1p1e12.5,2x,
     &    'EIGENVALUE FROM WP / WK = ',1p1e16.8,/
     &    10x,/' GROWTH RATE =',1p1e16.8,//)
        if (lscreen_trp) write (6,879) WP,WK,OMEGA2,growth
        write (iunit_16,879) WP,WK,OMEGA2,growth
C
C-----------------------------------------------------------------------
C
C     RECPER: RECONSTRUCTS COMPONENTS OF DISPLACEMENTS IN R, Z AND
C             TOROIDAL DIRECTIONS ---> POST-PROCESS NOW
C
C-----------------------------------------------------------------------
C      CALL RECPER  =======> TPR3WCD90.f  or TPR3DM90.f
C-----------------------------------------------------------------------
C
C     DISPLO: PLOT OF REAL SPACE DISPLACEMENTS IF IEF .GE. LEFPLS
C
C-----------------------------------------------------------------------
Cplot      IF (IEF.GE.LEFPLS)
Cplot     $CALL DISPLO
C
C-----------------------------------------------------------------------
C
      end do
      if (allocated(r)) deallocate (r)
      if (allocated(z)) deallocate (z)
      if (allocated(phv)) deallocate (phv)
      if (allocated(rs)) deallocate (rs)
      if (allocated(zs)) deallocate (zs)
      if (allocated(rt)) deallocate (rt)
      if (allocated(zt)) deallocate (zt)
      if (allocated(rp)) deallocate (rp)
      if (allocated(zp)) deallocate (zp)
      if (allocated(gssl)) deallocate (gssl)
      if (allocated(gstl)) deallocate (gstl)
      if (allocated(gttl)) deallocate (gttl)
      if (allocated(sigbs)) deallocate (sigbs)
      if (allocated(bjac)) deallocate (bjac)
      if (allocated(bjacs)) deallocate (bjacs)
      if (allocated(s)) deallocate (s)
      if (allocated(pth)) deallocate (pth)
      if (allocated(fpp)) deallocate (fpp)
      if (allocated(ftp)) deallocate (ftp)
      if (allocated(fppp)) deallocate (fppp)
      if (allocated(ftpp)) deallocate (ftpp)
      if (allocated(pp)) deallocate (pp)
      if (allocated(cj)) deallocate (cj)
      if (allocated(ci)) deallocate (ci)
      if (allocated(cip)) deallocate (cip)
      if (allocated(cjp)) deallocate (cjp)
      if (allocated(lfrz)) deallocate (lfrz)
      if (allocated(aiota)) deallocate (aiota)
      if (allocated(pvp)) deallocate (pvp)
      if (allocated(pvpi)) deallocate (pvpi)
      if (allocated(am)) deallocate (am)
      if (allocated(ql)) deallocate (ql)
      if (allocated(parkur)) deallocate (parkur)
      if (allocated(gparp)) deallocate (gparp)
      if (allocated(gperp)) deallocate (gperp)
      if (allocated(sigmab)) deallocate (sigmab)
      if (allocated(taub)) deallocate (taub)
      if (allocated(fbjac)) deallocate (fbjac)
      if (allocated(parjp)) deallocate (parjp)
      if (allocated(ms)) deallocate (ms)
      if (allocated(ns)) deallocate (ns)
      if (allocated(mb)) deallocate (mb)
      if (allocated(nb)) deallocate (nb)
      if (allocated(glm)) deallocate (glm)
      if (allocated(vp)) deallocate (vp)
      if (allocated(IPIV_D)) deallocate (IPIV_D)
      if (allocated(IPIV_B)) deallocate (IPIV_B)
      if (allocated(BT1)) deallocate (BT1)
      if (allocated(BT2)) deallocate (BT2)
      if (allocated(BTY1)) deallocate (BTY1)
      if (allocated(BTY2)) deallocate (BTY2)
      if (allocated(CTE1)) deallocate (CTE1)
      if (allocated(CTE2)) deallocate (CTE2)
      if (allocated(CTY1)) deallocate (CTY1)
      if (allocated(CTY2)) deallocate (CTY2)
      if (allocated(DIX)) deallocate (DIX)
      if (allocated(DIY)) deallocate (DIY)
      if (allocated(DT1)) deallocate (DT1)
      if (allocated(DT2)) deallocate (DT2)
      if (allocated(DTT1)) deallocate (DTT1)
      if (allocated(DTT2)) deallocate (DTT2)
      if (allocated(DTTY1)) deallocate (DTTY1)
      if (allocated(DTTY2)) deallocate (DTTY2)
      if (allocated(DTY1)) deallocate (DTY1)
      if (allocated(DTY2)) deallocate (DTY2)
      if (allocated(DX)) deallocate (DX)
      if (allocated(DY)) deallocate (DY)
      if (allocated(RPM)) deallocate (RPM)
      if (allocated(RY)) deallocate (RY)
      if (allocated(SC1)) deallocate (SC1)
      if (allocated(SC2)) deallocate (SC2)
      if (allocated(SCY1)) deallocate (SCY1)
      if (allocated(SCY2)) deallocate (SCY2)
      if (allocated(W)) deallocate (W)
      if (allocated(XPIVOT)) deallocate (XPIVOT)
      if (allocated(YPIVOT)) deallocate (YPIVOT)
      if (allocated(AI)) deallocate (AI)
      if (allocated(BI)) deallocate (BI)
      if (allocated(CC)) deallocate (CC)
      if (allocated(DI)) deallocate (DI)
      if (allocated(EI)) deallocate (EI)
      if (allocated(FI)) deallocate (FI)
      if (allocated(GI)) deallocate (GI)
      if (allocated(HI)) deallocate (HI)
      if (allocated(A)) deallocate (A)
      if (allocated(B)) deallocate (B)
      if (allocated(C)) deallocate (C)
      if (allocated(D)) deallocate (D)
      if (allocated(E)) deallocate (E)
      if (allocated(F)) deallocate (F)
      if (allocated(G)) deallocate (G)
      if (allocated(H)) deallocate (H)
      if (allocated(BA)) deallocate (BA)
      if (allocated(BB)) deallocate (BB)
      if (allocated(BC)) deallocate (BC)
      if (allocated(BD)) deallocate (BD)
      if (allocated(BE)) deallocate (BE)
      if (allocated(BF)) deallocate (BF)
      if (allocated(BG)) deallocate (BG)
      if (allocated(BH)) deallocate (BH)
      if (allocated(BU)) deallocate (BU)
      if (allocated(BL)) deallocate (BL)
      if (allocated(C7)) deallocate (C7)
      if (allocated(C8)) deallocate (C8)
      if (allocated(C10)) deallocate (C10)
      if (allocated(nsw)) deallocate (nsw)
      if (allocated(nbw)) deallocate (nbw)
      if (allocated(wvac)) deallocate (wvac)
      if (allocated(frg)) deallocate (frg)
      if (allocated(fzg)) deallocate (fzg)
      if (allocated(fvg)) deallocate (fvg)
      if (allocated(WLK)) deallocate (WLK)
      if (allocated(WPSI)) deallocate (WPSI)
      if (allocated(XI)) deallocate (XI)
      if (allocated(XIO)) deallocate (XIO)
      if (allocated(ETA)) deallocate (ETA)
      if (allocated(ETAO)) deallocate (ETAO)
      if (allocated(RMU)) deallocate (RMU)
      if (allocated(RMUO)) deallocate (RMUO)

      end subroutine mtasks_ap
