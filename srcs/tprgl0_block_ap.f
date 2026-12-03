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

!   BLOCK TPRGL0
!      CONTAINS
CDIRD NOLIST
!
C-----------------------------------------------------------------------
C  07.05.24        LAST MODIFICATION 07.05.24     UHS: tpralloc DATA_b D
C-----------------------------------------------------------------------
C
      subroutine TPRALLOC_B
C
      use tpr_param
C
      use triggs
      use vmcrsp
      use lambda
      use boofou
      use boorsp
      use colamn
      use vacfun
C
      implicit none
C.. Local Scalars ..
      integer ierr3,ierr5,ierr6,ierr10,ierr21,ierr24,ierr_trig,nvac_len
C
C... FORMERLY Variables in Common Block /TRIGGS/ ...
C    Keep 1x1 dummies for TCOS/TSIN/tsss/TSC (passed directly by
C    test_geometry_inputs and veqrec before mtaskb under -fcheck=all).
      allocate ( TCOS(1,1),TSIN(1,1),tsss(1,1),
     &     POL(NJK),TOR(NJK),TSC(1,1),stat=ierr_trig)
      if (ierr_trig .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_B TRIGGS',ierr_trig)
      TCOS(1,1) = 0.0
      TSIN(1,1) = 0.0
      tsss(1,1) = 0.0
      TSC(1,1) = 0.0
C... FORMERLY Variables in Common Block /VMCRSP/ ...
      allocate (RV(NJK,0:NI),ZV(NJK,0:NI),RVT(NJK,0:NI),ZVT(NJK,0:NI),
     &     RVP(NJK,0:NI),ZVP(NJK,0:NI),RVQ(NJK,0:NI),RVQT(NJK,0:NI),
     &     GTTV(NJK,0:NI) ,GTPV(NJK,0:NI),GPPV(NJK,0:NI),VJAC(NJK,0:NI),
     &     SIGMAV(NJK,0:NI),VBT(NJK,0:NI),VBP(NJK,0:NI) ,VBSQ(NJK,0:NI),
     &     TAUV(NJK,0:NI)  ,PARPV(NJK,0:NI)            ,PERPV(NJK,0:NI),
     &     stat=ierr21)
      if (ierr21 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_B VMCRSP',ierr21)
C... FORMERLY Variables in Common Block /LAMBDA/ ...
      allocate (VL(NJK,NI),vlt(NJK),vlp(NJK),PSIVT(NJK),PSIVP(NJK),
     &     PGPPV(NJK),PGTTV(NJK),PGTPV(NJK),stat=ierr10)
      if (ierr10 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_B LAMBDA',ierr10)
C... FORMERLY Variables in Common Block /BOOFOU/ ...
      allocate(FRI(LMNB,0:NI),     FZI(LMNB,0:NI),
     &        FR(LMNB,NI),FZ(LMNB,NI),FPHV(LMNB,NI),FPHVT(LMNB,NI),
     &        FPHVP(LMNB,NI) ,fbsq (lmnb,ni)       ,FBJAC(LMNB,0:NI),
     &        FSIGMB(LMNB,NI),FTAUB(LMNB,NI)       ,FGPARP(LMNB,NI),
     &        FGPERP(LMNB,NI),FPHVI(LMNB,0:NI)     ,FSIGBS(LMNB,0:NI)
     &       ,FPARJP(LMNB,NI),FPARK(LMNB,NI)
     &       ,FVGAM(LMNB),FVALF(LMNB),FVB(LMNB) ,fvq(lmnb)
     &       ,stat=ierr3)
      if (ierr3 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_B BOOFOU',ierr3)
C... FORMERLY Variables in Common Block /BOORSP/ ...
C    Only R, Z, RI, ZI, phvi are touched before mtaskb (by LGIKVM,
C    intext, and test_geometry_inputs).  Remaining BOORSP, BOOMET,
C    BDERIV, MAPPIN, COMERC, CWALLS and rvac are lazily allocated in
C    mtaskb after VMCRSP is released.
      allocate (R(NJK,0:NI),Z(NJK,0:NI),RI(NJK,0:NI),ZI(NJK,0:NI),
     &     phvi(njk,0:ni),stat=ierr5)
      if (ierr5 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_B BOORSP',ierr5)
C... FORMERLY Variables in Common Block /COLAMN/ ...
      allocate (AL(1,1),gla(1,1),dna(1,1,1),dnb(1,1,1),stat=ierr6)
      if (ierr6 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_B COLAMN',ierr6)
      AL(1,1) = 0.0
      gla(1,1) = 0.0
      dna(1,1,1) = 0.0
      dnb(1,1,1) = 0.0
C... FORMERLY Variables in Common Block /vacfun/ ...
C    vforce (called in veqrec) initializes rpvi..zsppvi when ivac/=0
C    and receives them as arguments even when ivac==0.
      if (ivac .ne. 0) then
        nvac_len = njk
      else
        nvac_len = 1
      end if
      allocate (rpvi(nvac_len),rppvi(nvac_len),rstpvi(nvac_len),
     &     vpvi(nvac_len),vppvi(nvac_len),vstpvi(nvac_len),
     &     zpvi(nvac_len),zppvi(nvac_len),zstpvi(nvac_len),
     &     rtpvi(nvac_len),rspvi(nvac_len),rsppvi(nvac_len),
     &     vtpvi(nvac_len),vspvi(nvac_len),vsppvi(nvac_len),
     &     ztpvi(nvac_len),zspvi(nvac_len),zsppvi(nvac_len),
     &     stat=ierr24)
      if (ierr24 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_B VACFUN',ierr24)
      if (ivac .eq. 0) then
        rpvi(1) = 0.0
        rppvi(1) = 0.0
        rstpvi(1) = 0.0
        vpvi(1) = 0.0
        vppvi(1) = 0.0
        vstpvi(1) = 0.0
        zpvi(1) = 0.0
        zppvi(1) = 0.0
        zstpvi(1) = 0.0
        rtpvi(1) = 0.0
        rspvi(1) = 0.0
        rsppvi(1) = 0.0
        vtpvi(1) = 0.0
        vspvi(1) = 0.0
        vsppvi(1) = 0.0
        ztpvi(1) = 0.0
        zspvi(1) = 0.0
        zsppvi(1) = 0.0
      end if
!
      end subroutine TPRALLOC_B
CDIRD NOLIST
!
C-----------------------------------------------------------------------
C  07.05.24        LAST MODIFICATION 07.05.24     UHS: tpralloc_a DATA D
C-----------------------------------------------------------------------
C
      subroutine TPRALLOC_A
C
      use tpr_param
      use physeq
C
      use triggs
      use auxsta
      use stamat
C
      implicit none
C.. Local Scalars ..
      integer ierr1,ierr14
C
      save
C
C.. ALLOCATE BLOCKS ..
C
C... FORMERLY Variables in Common Block /AUXSTA/ ...
C    Fused MTASKA_ASSEMBLE forms C0..C6, C9, C11 per surface locally;
C    only C7, C8, C10 are needed by PARVEC when MODELK /= 1.
      if (MODELK .ne. 1) then
        allocate (C7(LMNS,LMNS,NI),C8(LMNS,LMNS,NI),C10(LMNS,LMNS,NI),
     &            stat=ierr1)
      else
        allocate (C7(1,1,1),C8(1,1,1),C10(1,1,1),stat=ierr1)
      end if
      if (ierr1 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_A AUXSTA',ierr1)
      if (MODELK .eq. 1) then
        C7(1,1,1) = 0.0
        C8(1,1,1) = 0.0
        C10(1,1,1) = 0.0
      end if
C
C... FORMERLY Variables in Common Block /STAMAT/ ...
C    Exact symmetric compression: drop A=C^T, F=E^T, H=G^T, BA=BC^T,
C    BF=BE^T, BH=BG^T, and zero vacuum RHS slices ni+1..nvi.
      allocate
     &    (B(LMNS,LMNS,0:NvI),C(LMNS,LMNS,NvI),
     &     D(LMNS,LMNS,NvI),E(LMNS,LMNS,NvI),
     &     G(LMNS,LMNS,NvI),BL(LMNS,LMNS,NvI),
     &     BU(LMNS,LMNS,NvI),
     &     BB(LMNS,LMNS,0:NI),BC(LMNS,LMNS,NI),
     &     BD(LMNS,LMNS,NI),BE(LMNS,LMNS,NI),
     &     BG(LMNS,LMNS,NI),stat=ierr14)
      if (ierr14 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_A STAMAT',ierr14)
      end subroutine TPRALLOC_A
CDIRD NOLIST
!
C-----------------------------------------------------------------------
C  13.05.24        LAST MODIFICATION 13.05.24     UHS: tpralloc_s DATA D
C-----------------------------------------------------------------------
C
      subroutine TPRALLOC_S
C
      use tpr_param
C
      use triggs
      use pammat
      use copmat
      use vgreen
      use eigvec
      use recd2w
C
      implicit none
C.. Local Scalars ..
      integer ierr24,ierr25,ierr_ipiv,ierr_vgrn1,ierr_vgrn2,ierr_recd,
     &        ierr_eigv

      save
C
!
      allocate (IPIV_D(MDY,ND),IPIV_B(MD,ND1),stat=ierr_ipiv)
      if (ierr_ipiv .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_S PAMERA PIVOTS',ierr_ipiv)
      allocate(BT1(MD,MD)   ,BT2(MD,MD)    ,
     &          BTY1(MD,MD)  ,BTY2(MD,MD)   ,
     &          CTE1(MD,MD)  ,CTE2(MD,MD)   ,
     &          CTY1(MD,MDY) ,CTY2(MD,MDY)  ,
     &          DIX(MD,ND1)  ,DIY(MDY,ND)   ,
     &          DT1(MD)      ,DT2(MD)       ,DTT1(MD)  ,
     &          DTT2(MD)     ,DTTY1(MD)     ,DTTY2(MD) ,
     &          DTY1(MDY)    ,DTY2(MDY)     ,DX(MD,ND1),
     &          DY(MDY,ND)   ,RPM(MD,ND1)   ,
     &          RY(MDY,ND)   ,SC1(2*MD)     ,
     &          SC2(2*MD)    ,SCY1(2*MDY)   ,
     &          SCY2(2*MDY)  ,W(NA)         ,
     &          XPIVOT(MD)   ,YPIVOT(MDY)   ,stat=ierr24               )
      if (ierr24 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_S PAMERA WORK',ierr24)
C
C    Compressed COPMAT: drop AI=CC^T, FI=EI^T, HI=GI^T; keep BI.
      allocate (BI(MD,MD,ND1),Cc(MD,MD,ND),
     &     DI(MDY,MDY,ND),EI(MD,MDY,ND),GI(MDY,MD,ND),stat=ierr25)
      if (ierr25 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_S PAMERA MATRICES',ierr25)
!
C--   ARRAYS FOR GREEN'S FUNCTIOM VACUUM  (not fully implemented)
      allocate (nsw(MD), nbw(lmnb),stat=ierr_vgrn1)
      if (ierr_vgrn1 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_S VGREEN INDEX',ierr_vgrn1)
      allocate (wvac(MD,MD),frg(lmnb),fzg(lmnb),fvg(lmnb)
     &     ,stat=ierr_vgrn2)
      if (ierr_vgrn2 .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_S VGREEN',ierr_vgrn2)
C...  FORMERLY Variables in Common Block /RECD2W/ ...
      allocate ( WLK(1,1,1),WPSI(NvI),stat=ierr_recd)
      if (ierr_recd .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_S RECD2W',ierr_recd)
      WLK(1,1,1) = 0.0
C... FORMERLY Variables in Common Block /EIGVEC/ ...
      allocate (XI(MD,0:NvI),ETA(MD,NvI),XIO(MD,0:NvI),
     &     ETAO(MD,NvI),RMU(MD,NvI),RMUO(MD,NvI),stat=ierr_eigv)
      if (ierr_eigv .ne. 0) call tpr_allocation_failure(
     &     'TPRALLOC_S EIGVEC',ierr_eigv)
C
      end subroutine TPRALLOC_S
CDIRD NOLIST
!
C-----------------------------------------------------------------------
C  03.09.26        LAST MODIFICATION 03.09.26     UHS: tpralloc  DATA D
C-----------------------------------------------------------------------
C
      subroutine TPRALLOC
C
C     PER-RUN RESET, CALLED BY THE HOST BEFORE EQINVM
C     (stellopt_kink.f90: CALL TPRALLOC / CALL EQINVM / ...).  IT CLEARS
C     THE ERROR FLAG AND ARMS THE RESULT GLOBALS WITH THE SENTINEL, SO A
C     CASE THAT IS REJECTED BEFORE ENERGY CANNOT HAND THE HOST THE
C     PREVIOUS CASE'S EIGENPAIR.
C
C     IT ALLOCATES NOTHING.  THE ARRAY ALLOCATORS CANNOT RUN HERE
C     BECAUSE THEIR EXTENTS DO NOT EXIST YET: TPRALLOC_B IS SIZED BY
C     LMNB/LMNL, WHICH EQINVM DERIVES FROM THE BOOZER TABLE, AND
C     TPRALLOC_A/TPRALLOC_S ARE SIZED BY LMNS, WHICH STABIN DERIVES FROM
C     THE STABILITY TABLE.  THEY THEREFORE RUN AT THE TAIL OF EQINVM,
C     THE HEAD OF MTASKA AND THE HEAD OF MTASKS_AP RESPECTIVELY, AND
C     TPRDEALLOC BELOW IS THE SINGLE INVERSE OF ALL THREE.
C
      use tpr_param
C
      implicit none
      external tpr_set_blas_threads
C
      call tpr_set_blas_threads(1)
      call tpr_reset_output_records
      lradial_v1_sqrt_s   = .false.
      lradial_parity_half = .false.
      leq_gate_strict     = .false.
      leq_check_only      = .false.
      insol_eq            = 0
      eq_check_status     = 'UNSET'
      eq_check_min_vp     = 0.0
      eq_check_max_vp     = 0.0
      eq_check_pp1        = 0.0
      eq_check_pvpi1      = 0.0
      eq_check_equi1      = 0.0
      relgate_override    = 0.0
      lwall_angle_pvi_geom = .false.
      lrun_error          = .false.
      wp_global     = tpr_result_unset
      wk_global     = tpr_result_unset
      omega_global  = tpr_result_unset
      growth_global = tpr_result_unset
C
      end subroutine TPRALLOC
CDIRD NOLIST
!
C-----------------------------------------------------------------------
C  02.09.26        LAST MODIFICATION 02.09.26     UHS: tprdealloc DATA D
C-----------------------------------------------------------------------
C
C     RELEASE EVERY MODULE-SCOPE ALLOCATABLE THIS TREE OWNS, SO THAT A
C     HOST PROCESS (STELLOPT: CALL TPRALLOC ... CALL TPRDEALLOC) CAN RUN
C     A SECOND CASE WITHOUT HITTING 'ALREADY ALLOCATED'.  THIS IS THE
C     SINGLE INVERSE OF EVERY MODULE-VARIABLE ALLOCATE IN THE TREE, AND
C     THE GROUPS BELOW NAME THE ALLOCATOR THEY MIRROR:
C       TPRALLOC_B / TPRALLOC_A / TPRALLOC_S (this file, above),
C       EQINVM (LFRZ, THE MODE TABLES, THE RADIAL PROFILES, THE VMEC
C       FORCE FOURIER SET AND THE PRESCRIBED WALL SPECTRUM) AND STABIN
C       (THE STABILITY MODE TABLE, QL AND TSS).
C     EVERY RELEASE IS GUARDED BY ALLOCATED(), BECAUSE A REJECTED RUN
C     RETURNS FROM EQINVM PART WAY THROUGH ITS ALLOCATIONS AND A
C     COMPLETED RUN HAS ALREADY FREED PART OF THE SET IN MTASKS_AP.
C     ROUTINE-LOCAL ALLOCATABLES (FOURIN, PAMERA, THE EQINVM READ
C     BUFFERS) ARE NOT LISTED: THEY ARE FREED WHERE THEY ARE CREATED.
C
      subroutine TPRDEALLOC
C
      use tpr_param
C
      use triggs
      use vmcrsp
      use lambda
      use boomet
      use bderiv
      use mappin
      use boofou
      use boorsp
      use colamn
      use comerc
      use vacfun
      use cwalls
      use auxsta
      use stamat
      use staxtr
      use cotska
      use pammat
      use copmat
      use vgreen
      use recd2w
      use eigvec
      use radfct
      use vmcfou
      use walfou
C
      implicit none
C
C...  ALLOCATED IN TPRALLOC_B
C...  /TRIGGS/
      if (allocated(TCOS)) deallocate (TCOS)
      if (allocated(TSIN)) deallocate (TSIN)
      if (allocated(tsss)) deallocate (tsss)
      if (allocated(POL)) deallocate (POL)
      if (allocated(TOR)) deallocate (TOR)
      if (allocated(TSC)) deallocate (TSC)
C...  /VMCRSP/
      if (allocated(RV)) deallocate (RV)
      if (allocated(ZV)) deallocate (ZV)
      if (allocated(RVT)) deallocate (RVT)
      if (allocated(ZVT)) deallocate (ZVT)
      if (allocated(RVP)) deallocate (RVP)
      if (allocated(ZVP)) deallocate (ZVP)
      if (allocated(RVQ)) deallocate (RVQ)
      if (allocated(RVQT)) deallocate (RVQT)
      if (allocated(GTTV)) deallocate (GTTV)
      if (allocated(GTPV)) deallocate (GTPV)
      if (allocated(GPPV)) deallocate (GPPV)
      if (allocated(VJAC)) deallocate (VJAC)
      if (allocated(VBT)) deallocate (VBT)
      if (allocated(VBP)) deallocate (VBP)
      if (allocated(VBSQ)) deallocate (VBSQ)
      if (allocated(SIGMAV)) deallocate (SIGMAV)
      if (allocated(TAUV)) deallocate (TAUV)
      if (allocated(PARPV)) deallocate (PARPV)
      if (allocated(PERPV)) deallocate (PERPV)
C...  /LAMBDA/
      if (allocated(VL)) deallocate (VL)
      if (allocated(vlt)) deallocate (vlt)
      if (allocated(vlp)) deallocate (vlp)
      if (allocated(PSIVT)) deallocate (PSIVT)
      if (allocated(PSIVP)) deallocate (PSIVP)
      if (allocated(PGPPV)) deallocate (PGPPV)
      if (allocated(PGTTV)) deallocate (PGTTV)
      if (allocated(PGTPV)) deallocate (PGTPV)
C...  /BOOMET/
      if (allocated(BJAC)) deallocate (BJAC)
      if (allocated(BJACS)) deallocate (BJACS)
      if (allocated(GTTL)) deallocate (GTTL)
      if (allocated(GTPL)) deallocate (GTPL)
      if (allocated(GPPL)) deallocate (GPPL)
      if (allocated(GSSL)) deallocate (GSSL)
      if (allocated(GSTL)) deallocate (GSTL)
      if (allocated(GSPL)) deallocate (GSPL)
      if (allocated(GSsu)) deallocate (GSsu)
C...  /BDERIV/
      if (allocated(BT)) deallocate (BT)
      if (allocated(BP)) deallocate (BP)
      if (allocated(BSQ)) deallocate (BSQ)
      if (allocated(SIGBS)) deallocate (SIGBS)
C...  /MAPPIN/
      if (allocated(VQ)) deallocate (VQ)
      if (allocated(sqgbsq)) deallocate (sqgbsq)
      if (allocated(VALF)) deallocate (VALF)
      if (allocated(VGAM)) deallocate (VGAM)
      if (allocated(THV)) deallocate (THV)
      if (allocated(VALFT)) deallocate (VALFT)
      if (allocated(VGAMT)) deallocate (VGAMT)
      if (allocated(VJTOBJ)) deallocate (VJTOBJ)
C...  /BOOFOU/
      if (allocated(FRI)) deallocate (FRI)
      if (allocated(FZI)) deallocate (FZI)
      if (allocated(FR)) deallocate (FR)
      if (allocated(FZ)) deallocate (FZ)
      if (allocated(FPHV)) deallocate (FPHV)
      if (allocated(FPHVT)) deallocate (FPHVT)
      if (allocated(FPHVP)) deallocate (FPHVP)
      if (allocated(fbsq)) deallocate (fbsq)
      if (allocated(FBJAC)) deallocate (FBJAC)
      if (allocated(FSIGMB)) deallocate (FSIGMB)
      if (allocated(FTAUB)) deallocate (FTAUB)
      if (allocated(FGPARP)) deallocate (FGPARP)
      if (allocated(FGPERP)) deallocate (FGPERP)
      if (allocated(FPHVI)) deallocate (FPHVI)
      if (allocated(FSIGBS)) deallocate (FSIGBS)
      if (allocated(FPARJP)) deallocate (FPARJP)
      if (allocated(FPARK)) deallocate (FPARK)
      if (allocated(FVGAM)) deallocate (FVGAM)
      if (allocated(FVALF)) deallocate (FVALF)
      if (allocated(FVB)) deallocate (FVB)
      if (allocated(fvq)) deallocate (fvq)
C...  /BOORSP/
      if (allocated(R)) deallocate (R)
      if (allocated(Z)) deallocate (Z)
      if (allocated(phv)) deallocate (phv)
      if (allocated(RI)) deallocate (RI)
      if (allocated(ZI)) deallocate (ZI)
      if (allocated(phvi)) deallocate (phvi)
      if (allocated(RT)) deallocate (RT)
      if (allocated(ZT)) deallocate (ZT)
      if (allocated(rs)) deallocate (rs)
      if (allocated(RP)) deallocate (RP)
      if (allocated(ZP)) deallocate (ZP)
      if (allocated(zs)) deallocate (zs)
      if (allocated(RSq)) deallocate (RSq)
      if (allocated(vkernl)) deallocate (vkernl)
      if (allocated(SIGMAB)) deallocate (SIGMAB)
      if (allocated(TAUB)) deallocate (TAUB)
      if (allocated(GPARP)) deallocate (GPARP)
      if (allocated(GPERP)) deallocate (GPERP)
      if (allocated(PPHOTJ)) deallocate (PPHOTJ)
      if (allocated(PARJP)) deallocate (PARJP)
      if (allocated(PARKUR)) deallocate (PARKUR)
      if (allocated(PHVP)) deallocate (PHVP)
      if (allocated(PHVT)) deallocate (PHVT)
C...  /COLAMN/
      if (allocated(AL)) deallocate (AL)
      if (allocated(gla)) deallocate (gla)
      if (allocated(dna)) deallocate (dna)
      if (allocated(dnb)) deallocate (dnb)
C...  /COMERC/
      if (allocated(BGRADG)) deallocate (BGRADG)
C...  /VACFUN/
      if (allocated(rpvi)) deallocate (rpvi)
      if (allocated(rppvi)) deallocate (rppvi)
      if (allocated(rstpvi)) deallocate (rstpvi)
      if (allocated(vpvi)) deallocate (vpvi)
      if (allocated(vppvi)) deallocate (vppvi)
      if (allocated(vstpvi)) deallocate (vstpvi)
      if (allocated(zpvi)) deallocate (zpvi)
      if (allocated(zppvi)) deallocate (zppvi)
      if (allocated(zstpvi)) deallocate (zstpvi)
      if (allocated(rtpvi)) deallocate (rtpvi)
      if (allocated(rspvi)) deallocate (rspvi)
      if (allocated(rsppvi)) deallocate (rsppvi)
      if (allocated(vtpvi)) deallocate (vtpvi)
      if (allocated(vspvi)) deallocate (vspvi)
      if (allocated(vsppvi)) deallocate (vsppvi)
      if (allocated(ztpvi)) deallocate (ztpvi)
      if (allocated(zspvi)) deallocate (zspvi)
      if (allocated(zsppvi)) deallocate (zsppvi)
      if (allocated(rvac)) deallocate (rvac)
C...  /CWALLS/
      if (allocated(rwall)) deallocate (rwall)
      if (allocated(rtwall)) deallocate (rtwall)
      if (allocated(rpwall)) deallocate (rpwall)
      if (allocated(zwall)) deallocate (zwall)
      if (allocated(ztwall)) deallocate (ztwall)
      if (allocated(zpwall)) deallocate (zpwall)
C
C...  ALLOCATED IN TPRALLOC_A
C...  /AUXSTA/
      if (allocated(C0)) deallocate (C0)
      if (allocated(C1)) deallocate (C1)
      if (allocated(C2)) deallocate (C2)
      if (allocated(C3)) deallocate (C3)
      if (allocated(C4)) deallocate (C4)
      if (allocated(C5)) deallocate (C5)
      if (allocated(C6)) deallocate (C6)
      if (allocated(C7)) deallocate (C7)
      if (allocated(C8)) deallocate (C8)
      if (allocated(C9)) deallocate (C9)
      if (allocated(C10)) deallocate (C10)
      if (allocated(C11)) deallocate (C11)
C...  /STAMAT/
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
      if (allocated(BL)) deallocate (BL)
      if (allocated(BU)) deallocate (BU)
C...  /STAXTR/
      if (allocated(bBL)) deallocate (bBL)
      if (allocated(bBU)) deallocate (bBU)
C...  /COTSKA/
      if (allocated(cna)) deallocate (cna)
      if (allocated(cnb)) deallocate (cnb)
C
C...  ALLOCATED IN TPRALLOC_S
C...  /PAMMAT/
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
C...  /COPMAT/
      if (allocated(AI)) deallocate (AI)
      if (allocated(BI)) deallocate (BI)
      if (allocated(Cc)) deallocate (Cc)
      if (allocated(DI)) deallocate (DI)
      if (allocated(EI)) deallocate (EI)
      if (allocated(FI)) deallocate (FI)
      if (allocated(GI)) deallocate (GI)
      if (allocated(HI)) deallocate (HI)
C...  /VGREEN/
      if (allocated(nsw)) deallocate (nsw)
      if (allocated(nbw)) deallocate (nbw)
      if (allocated(wvac)) deallocate (wvac)
      if (allocated(frg)) deallocate (frg)
      if (allocated(fzg)) deallocate (fzg)
      if (allocated(fvg)) deallocate (fvg)
C...  /RECD2W/
      if (allocated(WLK)) deallocate (WLK)
      if (allocated(WPSI)) deallocate (WPSI)
C...  /EIGVEC/
      if (allocated(XI)) deallocate (XI)
      if (allocated(ETA)) deallocate (ETA)
      if (allocated(XIO)) deallocate (XIO)
      if (allocated(ETAO)) deallocate (ETAO)
      if (allocated(RMU)) deallocate (RMU)
      if (allocated(RMUO)) deallocate (RMUO)
C
C...  ALLOCATED IN EQINVM
C...  /TRIGGS/
      if (allocated(lfrz)) deallocate (lfrz)
      if (allocated(MX)) deallocate (MX)
      if (allocated(NX)) deallocate (NX)
      if (allocated(ML)) deallocate (ML)
      if (allocated(NL)) deallocate (NL)
      if (allocated(MB)) deallocate (MB)
      if (allocated(NB)) deallocate (NB)
      if (allocated(lfx)) deallocate (lfx)
      if (allocated(lsx)) deallocate (lsx)
      if (allocated(msx)) deallocate (msx)
      if (allocated(nsx)) deallocate (nsx)
C...  /RADFCT/
      if (allocated(AM)) deallocate (AM)
      if (allocated(PTH)) deallocate (PTH)
      if (allocated(PVP)) deallocate (PVP)
      if (allocated(PVPI)) deallocate (PVPI)
      if (allocated(FPP)) deallocate (FPP)
      if (allocated(FTP)) deallocate (FTP)
      if (allocated(PPI)) deallocate (PPI)
      if (allocated(PP)) deallocate (PP)
      if (allocated(FPPP)) deallocate (FPPP)
      if (allocated(FTPP)) deallocate (FTPP)
      if (allocated(AIOTA)) deallocate (AIOTA)
      if (allocated(VVP)) deallocate (VVP)
      if (allocated(f0)) deallocate (f0)
      if (allocated(f1)) deallocate (f1)
      if (allocated(f2)) deallocate (f2)
      if (allocated(f3)) deallocate (f3)
      if (allocated(fpppp)) deallocate (fpppp)
      if (allocated(ftppp)) deallocate (ftppp)
      if (allocated(WMAGV)) deallocate (WMAGV)
      if (allocated(WMAG)) deallocate (WMAG)
      if (allocated(CIV)) deallocate (CIV)
      if (allocated(CJV)) deallocate (CJV)
      if (allocated(CIVP)) deallocate (CIVP)
      if (allocated(CJVP)) deallocate (CJVP)
      if (allocated(CI)) deallocate (CI)
      if (allocated(CJ)) deallocate (CJ)
      if (allocated(CIP)) deallocate (CIP)
      if (allocated(CJP)) deallocate (CJP)
      if (allocated(CIPI)) deallocate (CIPI)
      if (allocated(CJPI)) deallocate (CJPI)
      if (allocated(ppp)) deallocate (ppp)
      if (allocated(glm)) deallocate (glm)
      if (allocated(VP)) deallocate (VP)
      if (allocated(VPP)) deallocate (VPP)
      if (allocated(EQUIV)) deallocate (EQUIV)
      if (allocated(EQUI)) deallocate (EQUI)
      if (allocated(PARPVI)) deallocate (PARPVI)
      if (allocated(PARPAV)) deallocate (PARPAV)
      if (allocated(s)) deallocate (s)
C...  /VMCFOU/
      if (allocated(FRV)) deallocate (FRV)
      if (allocated(FZV)) deallocate (FZV)
      if (allocated(FVL)) deallocate (FVL)
      if (allocated(FVLI)) deallocate (FVLI)
      if (allocated(FVJAC)) deallocate (FVJAC)
      if (allocated(FSIGMV)) deallocate (FSIGMV)
      if (allocated(FTAUV)) deallocate (FTAUV)
      if (allocated(FPARPV)) deallocate (FPARPV)
      if (allocated(FPERPV)) deallocate (FPERPV)
C...  /WALFOU/
      if (allocated(mwall)) deallocate (mwall)
      if (allocated(nwall)) deallocate (nwall)
      if (allocated(frwall)) deallocate (frwall)
      if (allocated(fzwall)) deallocate (fzwall)
C
C...  ALLOCATED IN STABIN
C...  /TRIGGS/
      if (allocated(MS)) deallocate (MS)
      if (allocated(NS)) deallocate (NS)
      if (allocated(QL)) deallocate (QL)
      if (allocated(TSS)) deallocate (TSS)
C
      end subroutine TPRDEALLOC
C     DIRD NOLIST
C-----------------------------------------------------------------------
C /20.09/89/ UHS        LAST MODIFIED /14.06.16/ UHS: EQINVMF DATA D
C-----------------------------------------------------------------------
C
      subroutine EQINVM
C
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use tpr_param
      use physeq
      use radfct
      use triggs
      use paprpl
      use vmcfou
      use cwalls
      use walfou
C
C.. Implicits ..
      implicit none
C
C.. Local Scalars ..
      logical equilibrium_open
      integer i,IFSQ,insol,J,K,KPRES,L,lc,LCL,LCX,lr,M0,MN,MN0,MPNT,
     &        MPOL,MRZ,MSOLOV,mtbl,mxdif,N0,NIT,NPERIODS,NRHO,
     &        NRZ,NSI,NSIN,ntbl,NTHSOL,NTOR,NTOR0,nxdif,nzero,m,n,
     &        ierr_lfrz,ierr_fmap,ierr_prof,ierr_mode,ierr_rprof,
     &        ierr_four,ierr_wallm,ierr_wallf,iosdeck,
     &        gatelen,gatestat,iosgate,iosextra,walllen,wallstat
      character zdat1*24,zdat3*24
C     One deck line, read as text so the optional dimension record can be
C     told from the comment banner before it is decoded.
      character deckln*132,lfrzln*256,gateopt*64,gateextra*8
      character wallopt*32
      real AIOTAX,AR,ASP,BTOR0,DVDSJ,ELONG,
     &     ENM1,EP2,FLAMP,GMN,PHIPAM,PRAX,PSIB,qonax,
     &     RHO,rhohaf,RSOL,signz,THETA,TWO,VOLI,xlc,XM,XN,XRC,XZC
     &    ,SMNC,TMNC,PBMNC,PPMNC,XNMODE,gateval
C
C.. Local Arrays ..
      integer IP_997, IP_36, IP_30, IP_999
      parameter( IP_997=997, IP_36=LFRZ_EQ_MMAX, IP_30=30, IP_999=999 )
      real ENM1_RECIP_TOL
C     ENM1 is serialized by converter format 1PE12.5 (six significant
C     digits).  Allow its maximum relative rounding error plus margin.
      parameter( ENM1_RECIP_TOL=5.1E-6 )
C.. External Calls ..
      external fdate
C
C.. Intrinsic Functions ..
      intrinsic ATAN, COS, INDEX, NINT, REAL, abs, adjustl, sqrt, SUM,
     &          trim
!      include 'tprcom.inc'
C
C ... Executable Statements ...
      real, allocatable :: AIOTAH(:) ,AMASS(:) ,PRES(:) ,PHIP1(:),VOL(:)
     &                    ,VPMOM(:)
      real, allocatable :: FLI(:,:,:)  ,RF(:,:,:)  ,ZF(:,:,:),VJB(:,:,:)
     &                    ,SMNF(:,:,:) ,TMNF(:,:,:)
     &                    ,PBMNF(:,:,:),PPMNF(:,:,:)
      allocate ( AIOTAH(IP_997),AMASS(IP_997),PRES(IP_997),PHIP1(IP_997)
     &           ,   VOL(IP_997),VPMOM(IP_997),stat=ierr_prof)
      if (ierr_prof .ne. 0) call tpr_allocation_failure(
     &     'EQINVM VMEC PROFILES',ierr_prof)
      MPNT = 0
      MSOLOV = 0
      NRHO = 0
      NTHSOL = 0
      zdat1 = ' '
      AR = 0.0
      ASP = 0.0
      BTOR0 = 0.0
      ELONG = 0.0
      ENM1 = 0.0
      EP2 = 0.0
      do i=1,IP_997
         AIOTAH(i) = 0.0
         AMASS(i) = 0.0
         PHIP1(i) = 0.0
         PRES(i) = 0.0
         VOL(i) = 0.0
         VPMOM(i) = 0.0
      end do
      leq_check_only = .false.
      insol_eq = 0
      call tpr_parse_eq_env(.true.)
      if (lrun_error) return
      relgate_override = 0.0
      gateopt = ' '
      gatelen = 0
      gatestat = 0
      call get_environment_variable('TERPS_RELGATE', gateopt,
     &                              length=gatelen, status=gatestat)
      if (gatestat .eq. -1 .or. gatestat .gt. 1) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: invalid ',
     &       'TERPS_RELGATE value'
        if (lscreen_trp) write (6,*)
     &       'TERPSICHORE INPUT ERROR: invalid ',
     &       'TERPS_RELGATE value'
        call tpr_input_error('invalid TERPS_RELGATE value')
        return
      else if (gatestat .eq. 0 .and. gatelen .gt. 0) then
        if (trim(adjustl(gateopt)) .eq. 'default') then
          relgate_override = 0.0
        else
          gateval = 0.0
          if (index(trim(gateopt), '/') .gt. 0 .or.
     &        index(trim(gateopt), ',') .gt. 0) then
            iosgate = 1
          else
            read (gateopt, *, iostat=iosgate) gateval
            if (iosgate .eq. 0) then
              read (gateopt, *, iostat=iosextra) gateval, gateextra
              if (iosextra .eq. 0) iosgate = 1
            end if
          end if
          if (iosgate .ne. 0 .or. .not. ieee_is_finite(gateval) .or.
     &        gateval .le. 0.0) then
            write (iunit_16,*) 'TERPSICHORE INPUT ERROR: invalid ',
     &           'TERPS_RELGATE=',trim(gateopt)
            if (lscreen_trp) write (6,*)
     &           'TERPSICHORE INPUT ERROR: invalid ',
     &           'TERPS_RELGATE=',trim(gateopt)
            call tpr_input_error('invalid TERPS_RELGATE value')
            return
          end if
          relgate_override = gateval
        end if
      end if
C     Opt-in wall-angle mapping.  Fail closed on a truncated or unknown
C     value; an empty value keeps the bit-for-bit legacy Boozer angle.
      lwall_angle_pvi_geom = .false.
      wallopt = ' '
      walllen = 0
      wallstat = 0
      call get_environment_variable('TERPS_WALL_ANGLE', wallopt,
     &                              length=walllen, status=wallstat)
      if (wallstat .eq. -1 .or. wallstat .gt. 1) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: invalid ',
     &       'TERPS_WALL_ANGLE value'
        if (lscreen_trp) write (6,*)
     &       'TERPSICHORE INPUT ERROR: invalid ',
     &       'TERPS_WALL_ANGLE value'
        call tpr_input_error('invalid TERPS_WALL_ANGLE value')
        return
      else if (wallstat .eq. 0 .and. walllen .gt. 0) then
        if (trim(adjustl(wallopt)) .eq. 'default' .or.
     &      trim(adjustl(wallopt)) .eq. 'boozer') then
          lwall_angle_pvi_geom = .false.
        else if (trim(adjustl(wallopt)) .eq. 'pvi_geom') then
          lwall_angle_pvi_geom = .true.
        else
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: invalid ',
     &         'TERPS_WALL_ANGLE=',trim(wallopt)
          if (lscreen_trp) write (6,*)
     &         'TERPSICHORE INPUT ERROR: invalid ',
     &         'TERPS_WALL_ANGLE=',trim(wallopt)
          call tpr_input_error('invalid TERPS_WALL_ANGLE value')
          return
        end if
      end if
C
C
C
C-----------------------------------------------------------------------
C     ---- INPUT FORMATTED -----
C     READ TABLE OF BC - COEFF AND PRESET MB AND NB
C     READ VMEC OUTPUT FROM 18 AND PRESET MX,NX,ML AND NL
C     ---- VMEC89 ----- /03.11.89/ -------
C-----------------------------------------------------------------------
C
C     initialise parameters
      nzero = 0
!      NI = 24
C     PI   = 3.1415926535898  D0
      NI = 24
C     NJ, NK, IVAC, LSSL, LSSD, MMAXDF and NMAXDF are deliberately not
C     defaulted here.  They come from the deck's dimension record below
C     or, when the deck omits it, from the host that assigned them into
C     tpr_param before calling EQINVM; a default here would silently
C     overwrite the host's values with numbers that fit no equilibrium.
      PI = 4.0 * ATAN(1.0)
      TPI = 2 * PI
      alpha = 0.
      djp = 0.
      leigpr = 0
C
      insol = 1
      mm = 3
      nmin = 0
      nmax = 0
      nprocs = 1
 1000 format (15x,a8,//)
C      READ (5,1000) zdat(3)
      read (iunit_in,1000,err=9000,end=9000) zdat3
! 1008 format (5x,8i6,/////)
      read (iunit_in,1008,err=9000,end=9000)
     &     mm, nmin, nmax, mms, nsmin,nsmax,nprocs,insol
 1008 format (5x,8i6,//)
C     The dimension record is optional, and its presence is decided by
C     looking at the next line rather than by a flag the host would have
C     to set, because the one host that omits the record does not set any
C     flag: STELLOPT assigns NJ, NK, IVAC, LSSL, LSSD, MMAXDF and NMAXDF
C     into tpr_param itself (stellopt_kink.f90:71-80,154-164) and its
C     deck (BENCHMARKS/STELLOPT_TEST/TERPSICHORE/terpsichore_input_00)
C     goes straight from the MM/NMIN/NMAX record to the Boozer table.  A
C     data line here is the record; a comment or blank line means the
C     record is absent and the host's values stand.  BACKSPACE is the
C     pushback: the deck is a file on every supported path, redirected
C     onto unit 5 standalone or OPENed by the host on iunit_in.
 1023 format (a)
      read (iunit_in,1023,iostat=iosdeck) deckln
      if (iosdeck .ne. 0) then
        call tpr_input_error('deck ended before the Boozer mode table')
        return
      end if
      if (.not. tpr_deck_comment(deckln)) then
        backspace (iunit_in)
C       Present: it must parse.  Falling back to the host's values on a
C       malformed record would run the case with dimensions the deck
C       does not describe.
        read (iunit_in,1017,iostat=iosdeck)
     &       NJ, NK, IVAC, LSSL, LSSD, MMAXDF, NMAXDF
        if (iosdeck .ne. 0) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: malformed ',
     &         'NJ/NK/IVAC/LSSL/LSSD/MMAXDF/NMAXDF record: ',
     &         trim(deckln)
          if (lscreen_trp) write (6,*)
     &         'TERPSICHORE INPUT ERROR: malformed ',
     &         'NJ/NK/IVAC/LSSL/LSSD/MMAXDF/NMAXDF record: ',
     &         trim(deckln)
          call tpr_input_error('unreadable dimension record')
          return
        end if
      else
C       Absent: the host's values are the only source, so they have to be
C       there.  IVAC is not tested because IVAC=0 is a legal deck (the
C       fixed-boundary path) and is indistinguishable from unset.
        if (nj .eq. 0 .or. nk .eq. 0 .or. lssl .eq. 0 .or.
     &      lssd .eq. 0 .or. mmaxdf .eq. 0 .or. nmaxdf .eq. 0) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: deck carries no',
     &         ' NJ/NK/IVAC/LSSL/LSSD/MMAXDF/NMAXDF record and',
     &         ' the host left NJ=',nj,' NK=',nk,' LSSL=',lssl,
     &         ' LSSD=',lssd,' MMAXDF=',mmaxdf,' NMAXDF=',nmaxdf
          if (lscreen_trp) write (6,*)
     &         'TERPSICHORE INPUT ERROR: deck carries no',
     &         ' NJ/NK/IVAC/LSSL/LSSD/MMAXDF/NMAXDF record and',
     &         ' the host left NJ=',nj,' NK=',nk,' LSSL=',lssl,
     &         ' LSSD=',lssd,' MMAXDF=',mmaxdf,' NMAXDF=',nmaxdf
          call tpr_input_error('missing dimension record')
          return
        end if
C       Skip the comment banner that separates the header from the mode
C       table, leaving the file on its first data line -- the position
C       the record's own trailing slashes reach when it is present.
        do while (tpr_deck_comment(deckln))
          read (iunit_in,1023,iostat=iosdeck) deckln
          if (iosdeck .ne. 0) then
            call tpr_input_error(
     &           'deck ended before the Boozer mode table')
            return
          end if
        end do
        backspace (iunit_in)
      end if
 1017 format (5x,5i6,2i7,/////)
C     Validate index ranges before allocating or indexing a mode table.
      if (nj .lt. 1 .or. nj .gt. IP_999 .or.
     &    nk .lt. 1 .or. nk .gt. IP_999) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: NJ=',nj,
     &       ' NK=',nk,' must each be in [1,',IP_999,']'
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT ERROR: NJ=',nj,
     &         ' NK=',nk,' must each be in [1,',IP_999,']'
        end if
        call tpr_input_error('invalid angular grid dimensions')
        return
      end if
      if (ivac .lt. 0) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: IVAC=',ivac,
     &       ' must be nonnegative'
        if (lscreen_trp) write (6,*)
     &       'TERPSICHORE INPUT ERROR: IVAC=',ivac,
     &       ' must be nonnegative'
        call tpr_input_error('invalid vacuum grid size')
        return
      end if
      if (mm .lt. 0 .or. mm .gt. LFRZ_EQ_MMAX) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: MM=',mm,
     &       ' must be in [0,',LFRZ_EQ_MMAX,']'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: MM=',mm,
     &       ' must be in [0,',LFRZ_EQ_MMAX,']'
        call tpr_input_error('invalid equilibrium mode bound')
        return
      end if
      if (nmin .gt. nmax) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: NMIN=',nmin,
     &       ' exceeds NMAX=',nmax
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: NMIN=',nmin,
     &       ' exceeds NMAX=',nmax
        call tpr_input_error('invalid equilibrium mode range')
        return
      end if
      if (mmaxdf .lt. 0 .or. nmaxdf .lt. 0) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: MMAXDF=',mmaxdf,
     &       ' NMAXDF=',nmaxdf,' must be nonnegative'
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: MMAXDF=',mmaxdf,
     &        ' NMAXDF=',nmaxdf,' must be nonnegative'
        end if
        call tpr_input_error('invalid mode-difference bounds')
        return
      end if
      if (nmin .lt. -nmaxdf .or. nmax .gt. nmaxdf) then
        write (iunit_16,*) 'TERPSICHORE INPUT: equilibrium N range ',
     &       nmin,nmax,' exceeds +/-NMAXDF=',nmaxdf
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: N range',nmin,nmax,
     &        ' exceeds +/-NMAXDF=',nmaxdf
        end if
        call tpr_input_error('invalid N table bounds')
        return
      end if
      if (nmin .gt. 0 .or. nmax .lt. 0) then
        write (iunit_16,*) 'TERPSICHORE INPUT: equilibrium mode range ',
     &       nmin,nmax,' must include N=0'
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: N range',nmin,nmax,
     &        ' must include N=0'
        end if
        call tpr_input_error('equilibrium mode table lacks N=0')
        return
      end if
      if (lssl .le. 0 .or. lssd .le. 0) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: LSSL=',lssl,
     &       ' LSSD=',lssd,' must be positive'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: LSSL=',lssl,
     &       ' LSSD=',lssd,' must be positive'
        call tpr_input_error('invalid mode-table capacity')
        return
      end if
C     Only the documented radial coordinate selectors are implemented.
      if (INSOL .lt. 0 .or. INSOL .gt. 2) then
        call tpr_input_error('INSOL must be 0, 1 or 2')
        return
      end if
      insol_eq = INSOL
      call tpr_check_emit_eq_compat(INSOL)
      if (lrun_error) return
      if (relgate_override .gt. 0.0) then
 1032   format (' TERPSICHORE COMPAT: TERPS_RELGATE =',1pe13.5,
     &          ' active')
        write (iunit_16,1032) relgate_override
        if (lscreen_trp) write (6,1032) relgate_override
      end if
C     INPUT FOR SOLOV'EV EQUILIBRIA
C--sh-000831      QONAX  = 0.35
      if (INSOL .gt. 0) then
        if (insol .eq. 1) then
 1010     format (
     &    5x,'Solov ev Equilibria with radial variable as radius')
          IF (lscreen_trp) write (6,1010)
        end if
        if (insol .eq. 2) then
 1011     format (
     &    5x,'Solov ev Equilibria with radial variable ',
     &    'as squared radius')
          IF (lscreen_trp) write (6,1011)
        end if
!        NRHO = NI + 1
        NRHO = 49
        ENM1 = 1.0
!        MSOLOV = MLMNV - 1
        MSOLOV = 10
        NTHSOL = 200
        AR = 1.0
        BTOR0 = 1.0
        ASP = 3.
        ELONG = 1.0
        GAM = 0.
        wct = 0.0001
      end if
C
      if (INSOL .eq. 0) then
C       Standalone input may be read-only; an implicit OPEN requests
C       read/write access. Embedding hosts keep their own connection.
        inquire (unit=iunit_eq,opened=equilibrium_open)
        if (.not. equilibrium_open) then
          open (unit=iunit_eq,status='old',form='formatted',
     &          action='read',err=9001)
        end if
        rewind (iunit_eq,err=9001)
C
C--sh-000831      IF (LIOTPL.EQ.1) THEN
C--sh-000831      DO 37 J=1,NSIN
C--sh-000831 37   AIOTAH(J)=AIOTA(J)/NPER
Cplot       CALL RADPLO (NI,AIOTAH,        'IOTA$', 1,0)
C--sh-000831      ENDIF
C
 40     format (1x,1pe22.12,1x,1p3e12.5,8i4,i1)
        IF (lscreen_trp) write(6,*) 'READING VMEC EQUILIBRIUM'
        read (iunit_eq,40,err=9001,end=9001)
     &       VOLI, GAM, ENM1, alpha, MPNT, NRHO, MPOL, NTOR, NTOR0, MN0,
     &       NIT, IFSQ, KPRES
      end if
!       WRITE (16,40)VOLI,GAM,ENM1,alpha  ,MPNT,NRHO,MPOL,
!     &  NTOR,NTOR0,MN0,NIT,IFSQ,KPRES
C ....   ALPHA .NE. 0  CORRESPONDS ONLY TO HELICAL SYMMETRY.
      if (.not. (ENM1 .ge. 1.0/REAL(HUGE(NPERIODS)) .and.
     &           ENM1 .le. 1.0)) then
        write (iunit_16,*) 'TERPSICHORE INPUT: ENM1=',ENM1,
     &       ' must be finite and in [1/HUGE(INTEGER),1]'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: ENM1=',ENM1,
     &       ' must be finite and in [1/HUGE(INTEGER),1]'
        call tpr_input_error('invalid equilibrium field period')
        return
      end if
      if (NRHO .lt. 4 .or. NRHO .gt. IP_997) then
        write (iunit_16,*) 'TERPSICHORE INPUT: NRHO=',NRHO,
     &       ' must be in [4,',IP_997,']'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: NRHO=',NRHO,
     &       ' must be in [4,',IP_997,']'
        call tpr_input_error('invalid equilibrium radial dimension')
        return
      end if
      NPERIODS = NINT(1/ENM1)
      if (ABS(ENM1*REAL(NPERIODS)-1.0) .gt. ENM1_RECIP_TOL) then
        write (iunit_16,*) 'TERPSICHORE INPUT: ENM1=',ENM1,
     &       ' is inconsistent with integer NPER=',NPERIODS
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: ENM1=',ENM1,
     &       ' is inconsistent with integer NPER=',NPERIODS
        call tpr_input_error('nonreciprocal equilibrium field period')
        return
      end if
      if (NPERIODS .gt. HUGE(NPERIODS)/2/
     &    MAX(IP_30,NMAXDF)) then
        write (iunit_16,*) 'TERPSICHORE INPUT: NPER=',NPERIODS,
     &       ' overflows mode-index sums/products for NMAXDF=',NMAXDF
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: NPER=',
     &       NPERIODS,' overflows mode-index sums/products for NMAXDF=',
     &       NMAXDF
        call tpr_input_error(
     &       'equilibrium field period overflows mode indices')
        return
      end if
      NPER = NPERIODS
      NSIN = NRHO - 1
      NSI = NSIN
      NI  = NSI
      NVI = NI  + IVAC
      NJK = NJ * NK
      dth = 1. / nj
      dph = 1. / nk
      dtdp = dth * dph
C       call fdate(zdat(1))
CNEC-SX4      call fdate(zdat1)
      call fdate(zdat1)
 1001 format (
     &//1x,
     &'###### TERPSICHORE #########  EQINVM  ######### TERPSICHORE ##',
     &'## '
     &,/8x,a24,3x,a24,/,//4x,'NIM',3x,'IVAC',3x,'NJ',4x,'NK',4x,'MM',2x,
     &     'NMIN',2x,'NMAX',2x,'LSSL',3x,'LSSD',2x,'MMAXDF',1x,'NMAXDF'
     & //1x,i6,7i6,4i7,//4x,'TABLE OF R AND Z COEFFICIENTS',
     &/)
C-CRAY      call date(zdat1)
C      call clock(zdat(2))
C      CALL DATJOB (ZDAT)
C      WRITE (16,1001) (ZDAT(K),K=1,3),NSI,ivac,NJ,NK,MM,NMIN,NMAX
C      WRITE ( 6,1001) (ZDAT(K),K=1,3),NSI,ivac,NJ,NK,MM,NMIN,NMAX
      write (iunit_16,1001)ZDAT1,ZDAT3, NSI, ivac, NJ, NK, MM, NMIN,NMAX
     &          ,LSSL, LSSD, MMAXDF, NMAXDF
      IF (lscreen_trp) write (6,1001) ZDAT1, ZDAT3, NSI, ivac, NJ, NK,
     &                     MM, NMIN, NMAX,LSSL, LSSD, MMAXDF, NMAXDF
 1021 format (//4x,'TABLE OF BOOZER MODE COEFFICIENTS',/)
      write (iunit_16,1021)
      IF (lscreen_trp) write (6,1021)
 1002 format (3x,'M=  0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 ...N',/)
C
C     READ MATRIX, CONTAINING THE WANTED MODE NUMBERS FOR R AND Z
C     IF (LFRZ(M,N) = 1, LMNB   = LMNB  +1, M/N(LMNB) = M/N
C
      write (iunit_16,1002)
      IF (lscreen_trp) write (6,1002)
      allocate (lfrz(0:LFRZ_MMAX,-NMAXDF:NMAXDF),stat=ierr_lfrz)
      if (ierr_lfrz .ne. 0) call tpr_allocation_failure(
     &     'EQINVM LFRZ',ierr_lfrz)
      lfrz = 0
C
      do N = NMIN,NMAX
C
 1003   format (5x,37i2,i3)
 1025   format (5x,101i2,i3)
C
        read (iunit_in,1023,err=9000,end=9000) lfrzln
        if (mm .le. 36 .and. len_trim(lfrzln) .le. 100) then
          if (len_trim(lfrzln) .lt. 5 + 2*(mm + 1)) goto 9000
          read (lfrzln,1003,err=9000,end=9000) (LFRZ(M,N), M = 0,36)
        else
          if (len_trim(lfrzln) .lt. 207) goto 9000
          read (lfrzln,1025,err=9000,end=9000)
     &       (LFRZ(M,N), M = 0,LFRZ_EQ_MMAX)
        end if
 1004   format (6x,37i2,i3)
 1026   format (6x,101i2,i3)
        if (mm .le. 36) then
          write (iunit_16,1004) (LFRZ(M,N), M = 0,36), N
          IF (lscreen_trp) write (6,1004)
     &         (LFRZ(M,N), M = 0,36), N
        else
          write (iunit_16,1026) (LFRZ(M,N), M = 0,LFRZ_EQ_MMAX), N
          IF (lscreen_trp) write (6,1026)
     &         (LFRZ(M,N), M = 0,LFRZ_EQ_MMAX), N
        end if
      end do
 1006 format (//,4i12,//,4i12,//,4i12,//,4i12,//,4i12)
C
C     READ PRINT AND PLOT PARAMETERS
C
C
C     PAPRPL: PRINT & PLOT SWITCHES
C
      read (iunit_in,1006,err=9000,end=9000)
     &     LLAMPR, LVMTPR, LMETPR, LFOUPR, LLHSPR, LRHSPR, LEIGPR,
     &     LEFCPR, LXYZPR, LIOTPL, LDW2PL, LEFCPL, LCURRF, LMESHP,
     &     LMESHV, LITERS, LXYZPL, LEFPLS, LEQVPL, LPRESS
      write (iunit_16,1006)
     &      LLAMPR, LVMTPR, LMETPR, LFOUPR, LLHSPR, LRHSPR, LEIGPR,
     &      LEFCPR, LXYZPR, LIOTPL, LDW2PL, LEFCPL, LCURRF, LMESHP,
     &      LMESHV, LITERS, LXYZPL, LEFPLS, LEQVPL, LPRESS
 1007 format (//,1p6e12.4,5x,i2)
C
      IF (LPRESS == 2)       THEN
       IF (lscreen_trp) write (6,1012)
        ELSE
       IF (lscreen_trp) write (6,1013)
      END IF
 1012 format(//,'   PRESSURE GRADIENT FROM VMEC USED :: LPRESS=2')
 1013 format(//,'   PRESSURE GRADIENT RECONSTRUCTED FROM RADIAL
     & FORCE BALANCE')
 1014 format(//,'  PARALLEL CURRENT COMPUTED FROM GEOMETRY :: LCURRF=9')
 1020 format(//,'  PARALLEL CURRENT COMPUTED FROM CHARGE CONSERVATION')
      IF (LCURRF == 9) THEN
       IF (lscreen_trp) write (6,1014)
        ELSE
       IF (lscreen_trp) write (6,1020)
      END IF
      read (iunit_in,1007,err=9000,end=9000)
     &     pvac, parfac, qonax, qn, dsvac, qvac, nowall
      read (iunit_in,1007,err=9000,end=9000)
     &     awall, ewall, dwall, gwall,drwal,dzwal,npwall
 1015 format (//,1p5e12.4)
      read (iunit_in,1015,err=9000,end=9000)
     &     rplmin, xplo, djp, wct, curfac
      if (qonax .eq. 0.) then
        write (iunit_16,*) 'TERPSICHORE INPUT: QONAX must be nonzero; ',
     &       'QONAX=',qonax
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: QONAX nonzero; QONAX=',qonax
        end if
        call tpr_input_error('invalid QONAX')
        return
      end if
      AIOTAX = 1.0 / QONAX
      if (ivac.ne.0 .and. (pvac.le.1.0 .or. qvac.le.1.0)) then
        write (iunit_16,*) 'TERPSICHORE INPUT: vacuum exponents > 1; ',
     &       'IVAC=',ivac,' PVAC=',pvac,' QVAC=',qvac
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: vacuum exponents > 1; ',
     &       'IVAC=',ivac,' PVAC=',pvac,' QVAC=',qvac
        end if
        call tpr_input_error('invalid vacuum exponents')
        return
      end if
 1016 format (
     &/
     &'   QN   QONAX  1/QONAX PARFAC SVMAX - 1    PVAC      QVAC',
     &'      NOWALL'
     &,/1x,1f4.1,3f8.4,1p3e10.3,i8/)
C
      IF (lscreen_trp) write (6,1016)
     &      QN, QONAX, aiotax, parfac, dsvac, pvac, qvac, nowall
      write (iunit_16,1016)
     &      QN, QONAX, aiotax, parfac, dsvac, pvac, qvac, nowall
 1018 format (
     &/
     &' npwall    awall     ewall     dwall     gwall     drwal ',
     &'    dzwal'
     &,/1x,i4,3x,1p6e10.3,/)
      IF (lscreen_trp) write(6,1018) npwall, awall, ewall, dwall, gwall,
     &                               drwal, dzwal
      write(iunit_16,1018)npwall, awall, ewall, dwall, gwall,drwal,dzwal
C     TERPS_WALL_ANGLE=pvi_geom is only defined for the axisymmetric
C     prescribed wall this map was validated against.  Fail closed.
      if (lwall_angle_pvi_geom) then
        if (ivac .eq. 0 .or. nowall .ne. 1 .or.
     &      npwall .ne. 0 .or. drwal .ne. 0.0 .or.
     &      dzwal .ne. 0.0 .or. .not. ieee_is_finite(gwall) .or.
     &      .not. ieee_is_finite(awall) .or.
     &      .not. ieee_is_finite(ewall) .or.
     &      .not. ieee_is_finite(dwall)) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: ',
     &         'TERPS_WALL_ANGLE=pvi_geom requires IVAC>0, ',
     &         'NOWALL=1, NPWALL=0, DRWAL=0, DZWAL=0, finite ',
     &         'GWALL/AWALL/EWALL/DWALL and EWALL>0'
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &         'TERPS_WALL_ANGLE=pvi_geom requires IVAC>0, ',
     &         'NOWALL=1, NPWALL=0, DRWAL=0, DZWAL=0, finite ',
     &         'GWALL/AWALL/EWALL/DWALL and EWALL>0'
          call tpr_input_error('TERPS_WALL_ANGLE=pvi_geom domain')
          return
        end if
        if (awall .le. 0.0 .or. ewall .le. 0.0) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: ',
     &         'TERPS_WALL_ANGLE=pvi_geom requires AWALL>0 and EWALL>0'
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &         'TERPS_WALL_ANGLE=pvi_geom requires AWALL>0 and EWALL>0'
          call tpr_input_error('TERPS_WALL_ANGLE=pvi_geom domain')
          return
        end if
        write (iunit_16,1033)
        if (lscreen_trp) write (6,1033)
 1033   format (' TERPSICHORE COMPAT: TERPS_WALL_ANGLE=pvi_geom active')
      end if
 1019 format ('rplmin =',1p1e12.4,' xplo =',1p1e12.4,' djp =',1p1e12.4,
     &' wct =',1p1e12.4,' curfac=',1p1e12.4/)
      IF (lscreen_trp) write (6,1019) rplmin, xplo, djp, wct ,curfac
      write (iunit_16,1019) rplmin, xplo, djp, wct ,curfac
C
      LMNV = MPNT
C     The analytic geometry has its own source spectrum, independent of
C     the selected mapping modes.  Size every source array before use.
      if (INSOL .gt. 0) LMNV = MSOLOV + 1
      LMNB = 0
      LMNL = 0
C.. COMPUTE NUMBER OF BOOZER MODES FROM INPUT TABLE
       do M = 0,MM
         do N = NMIN,NMAX
           if (LFRZ(M,N) .ne. 0)            LMNB = LMNB + 1
         end do
       end do
C     The axis mode must be present before ML(N) is built without it.
      if (LMNB .le. 0) then
        write (iunit_16,*) 'TERPSICHORE INPUT: no active Boozer modes',
     &       ' LMNB=',LMNB
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: no active Boozer modes',
     &       ' LMNB=',LMNB
        end if
        call tpr_input_error('Boozer mode table is empty')
        return
      end if
      if (LFRZ(0,0) .eq. 0) then
        write (iunit_16,*) 'TERPSICHORE INPUT: required (M,N)=(0,0) ',
     &       'Boozer mode is absent'
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: required (M,N)=(0,0)',
     &       ' Boozer mode is absent'
        end if
        call tpr_input_error('Boozer table lacks the axis mode')
        return
      end if
C...  Every LMNV-range loop below indexes TCOS/TSIN/FVJAC/FR/FZ, all
C...  allocated with first extent LMNB, so the invariant is LMNB >= LMNV.
      if (LMNB .lt. LMNV) then
        write (iunit_16,*) 'TERPSICHORE INPUT: LMNB=',LMNB,
     &       ' must be at least LMNV=',LMNV
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: LMNB=',LMNB,
     &       ' must be at least LMNV=',LMNV
        call tpr_input_error('Boozer table is too small')
        return
      end if
C... FORMERLY Variables in Common Block /TRIGGS/ ...
      allocate (MX(LMNV),NX(LMNV),ML(LMNB-1),NL(LMNB-1),
     &     MB(LMNB),NB(LMNB),
     &     lfx(-MMAXDF:MMAXDF,-NMAXDF:NMAXDF),
     &     lsx(-MMAXDF:MMAXDF,-NMAXDF:NMAXDF,0:1),
     &      msx(max(lssl,lssd)),  nsx(max(lssl,lssd))
     &     ,stat=ierr_mode)
      if (ierr_mode .ne. 0) call tpr_allocation_failure(
     &     'EQINVM MODE TABLES',ierr_mode)
C
C...  Reinitialise LMNB
      LMNB = 0
      do M = 0,MM
        do N = NMIN,NMAX
C
C        WRITE(6,*) M,N,LFRZ(M,N)
C       WRITE(16,*) M,N,LFRZ(M,N)
          if (LFRZ(M,N) .ne. 0) then
            LMNB = LMNB + 1
C        WRITE(6,*)M,N,LMNB,LFRZ(M,N)
C       WRITE(16,*)M,N,LMNB,LFRZ(M,N)
            MB(LMNB) = M
            NB(LMNB) = N * NPER
C
C     COMPUTE LAMBDA WITH BC SET
            if (M.ne.0 .or. N.ne.0) then
              LMNL = LMNL + 1
              ML(LMNL) = M
              NL(LMNL) = N * NPER
            end if
          end if
C     WRITE (16,*)LMNB,LMNL
        end do
      end do
C
C     WRITE (16,*)LMNB,LMNL
C... FORMERLY Variables in Common Block /RADFCT/ ...
      allocate (AM(NI),PTH(NI),PVP(NI),PVPI(NI),FPP(NI+1),FTP(NI+1),
     &     PPI(NI),PP(NI),FPPP(NI+1),FTPP(NI+1),AIOTA(NI),VVP(NI),
     &     f0(ni),f1(ni),f2(ni),f3(ni),fpppp(ni),ftppp(ni),WMAGV(NI),
     &     WMAG(NI),CIV(NI),CJV(NI),CIVP(NI),CJVP(NI),CI(NI),CJ(NI),
     &     CIP(NI),CJP(NI),CIPI(NI),CJPI(NI),ppp(ni),glm(ni,4),VP(NvI),
     &     VPP(NI),EQUIV(NI),EQUI(NI),PARPVI(NI),PARPAV(NI),s(0:nvi)
     &     ,stat=ierr_rprof)
      if (ierr_rprof .ne. 0) call tpr_allocation_failure(
     &     'EQINVM RADIAL PROFILES',ierr_rprof)
C
C... FORMERLY Variables in Common Block /VMCFOU/ ...
      allocate (FRV(LMNV,0:NI),FZV(LMNV,0:NI) ,FVL(LMNB,NI),
     &     FVLI(LMNB,0:NI) ,FVJAC(LMNB,0:NI)  ,FSIGMV(LMNV,0:NI),
     &     FTAUV(LMNV,0:NI),FPARPV(LMNV,0:NI) ,FPERPV(LMNV,0:NI)
     &     ,stat=ierr_four)
      if (ierr_four .ne. 0) call tpr_allocation_failure(
     &     'EQINVM VMEC FORCE FOURIER',ierr_four)
!
      M0 = 0
      N0 = 0
      LCX = 0
      LCL = 0
C
      if (INSOL .eq. 0) then
        allocate (       FLI(0:IP_36,-IP_30:IP_30,NRHO)
     &               ,    RF(0:IP_36,-IP_30:IP_30,NRHO)
     &               ,    ZF(0:IP_36,-IP_30:IP_30,NRHO)
     &               ,   VJB(0:IP_36,-IP_30:IP_30,NRHO)
     &               ,  SMNF(0:IP_36,-IP_30:IP_30,NRHO)
     &               ,  TMNF(0:IP_36,-IP_30:IP_30,NRHO)
     &               , PBMNF(0:IP_36,-IP_30:IP_30,NRHO)
     &               , PPMNF(0:IP_36,-IP_30:IP_30,NRHO)
     &               ,stat=ierr_fmap)
        if (ierr_fmap .ne. 0) call tpr_allocation_failure(
     &       'EQINVM VMEC FOURIER MAPS',ierr_fmap)
        FLI = 0.0
        RF = 0.0
        ZF = 0.0
        VJB = 0.0
        SMNF = 0.0
        TMNF = 0.0
        PBMNF = 0.0
        PPMNF = 0.0
        xlc = 0. !
        do J = 1,NRHO
C--sh-000831        LJ=(J-1)*MPNT
          do MN = 1,MPNT
C--sh-000831 50     FORMAT(1X,1P5E14.6,I3)
C--sh-000831 51     FORMAT(1X,1P2E10.2,1P2E22.14)
 52         format (1x,1p5e22.14)
 53         format (1x,1p4e22.14)
! 52         format (1x,1p5e14.6)
            read (iunit_eq,52,err=9002,end=9002) XM, XN, XRC, XZC, GMN
            read (iunit_eq,53,err=9003,end=9003)
     &     SMNC, TMNC, PBMNC, PPMNC
C       IF ( J.LE.2.OR.J.GE.NRHO-2)
C    $  WRITE(16,50)  XM, XN, XRC, XZC, GMN*VFVM, J
C    $  WRITE( 6,50)  XRC, XZC, XLC, XM, XN, J
C--sh-000831        NXM = XN/ NPER
            if (.not. (XM .ge. 0.0 .and. XM .le. REAL(IP_36))) then
              write (iunit_16,*) 'TERPSICHORE INPUT: XM=',XM,
     &             ' must be in [0,',IP_36,']'
              if (lscreen_trp) write (6,*)
     &             'TERPSICHORE INPUT: XM=',XM,
     &             ' must be in [0,',IP_36,']'
              call tpr_input_error('invalid equilibrium Fourier M mode')
              return
            end if
            MRZ = NINT(XM)
            if (XM .ne. REAL(MRZ)) then
              write (iunit_16,*) 'TERPSICHORE INPUT: XM=',XM,
     &             ' must be integral'
              if (lscreen_trp) write (6,*)
     &             'TERPSICHORE INPUT: XM=',XM,' must be integral'
              call tpr_input_error('nonintegral equilibrium Fourier M')
              return
            end if
            XNMODE = XN/REAL(NPER)
            if (.not. (XNMODE .ge. -REAL(IP_30) .and.
     &                 XNMODE .le. REAL(IP_30))) then
              write (iunit_16,*) 'TERPSICHORE INPUT: XN/NPER=',XNMODE,
     &             ' must be in [-',IP_30,',',IP_30,']'
              if (lscreen_trp) write (6,*)
     &             'TERPSICHORE INPUT: XN/NPER=',XNMODE,
     &             ' must be in [-',IP_30,',',IP_30,']'
              call tpr_input_error('invalid equilibrium Fourier N mode')
              return
            end if
            NRZ = NINT(XNMODE)
            if (XNMODE .ne. REAL(NRZ)) then
              write (iunit_16,*) 'TERPSICHORE INPUT: XN/NPER=',XNMODE,
     &             ' must be integral'
              if (lscreen_trp) write (6,*)
     &             'TERPSICHORE INPUT: XN/NPER=',XNMODE,
     &             ' must be integral'
              call tpr_input_error('nonintegral equilibrium Fourier N')
              return
            end if
C
C     PRESET INDIRECT INDEX ARRAYS FOR EQ. COOR.
C
            if (J .eq. 2) then
C
              LCX = LCX + 1
              MX(LCX) = MRZ
              NX(LCX) = NRZ * NPER
C
              if (MRZ.ne.0 .or. NRZ.ne.0) then
C
                LCL = LCL + 1
              end if
            end if
C
            RF(MRZ,NRZ,J) = XRC
            ZF(MRZ,NRZ,J) = XZC
            FLI(MRZ,NRZ,J) = XLC
            VJB(MRZ,NRZ,J) = GMN
            SMNF(MRZ,NRZ,J) = SMNC
            TMNF(MRZ,NRZ,J) = TMNC
            PBMNF(MRZ,NRZ,J) = PBMNC
            PPMNF(MRZ,NRZ,J) = PPMNC
            if (M0 .lt. MRZ) then
              M0 = MRZ
            end if
            if (N0 .lt. ABS(NRZ)) then
              N0 = ABS(NRZ)
            end if
          end do
C--sh-000831        LJ=(J-1)*MPNT
        end do
        signz = zf(1,0,nrho) / abs(zf(1,0,nrho))
C
CBC     LMNL = MPNT - 1
C
        EPS = 1. / RF(0,0,NRHO)
        EL = TPI / EPS * ENM1
C     COSPOL evaluates MX/NX directly; the mapping table limits only
C     the later Boozer expansion.  Preserve every input source mode.
        do J = 1,NRHO
          do L = 1,LMNV
            M = MX(L)
            N = NX(L) / NPER
            FRV(L,J-1) = RF(M,N,J)
            FZV(L,J-1) = signz * ZF(M,N,J)
            FVJAC(L,J-1) = signz * VJB(M,N,J)
            FSIGMV(L,J-1) = SMNF(M,N,J)
            FTAUV(L,J-1)  = TMNF(M,N,J)
            FPARPV(L,J-1) = PBMNF(M,N,J)
            FPERPV(L,J-1) = PPMNF(M,N,J)
            if (M.gt.0 .and. J.eq.1) then
              FRV(L,0) = 0.
              FZV(L,0) = 0.
            end if
          end do
        end do
C
        do J = 1,NRHO
          do M = 0,MM
            do N = NMIN,NMAX
              do L = 1,LMNL
                if (ML(L).eq.M .and. NL(L).eq.N*NPER) then
                  FVLI(L,J-1) = FLI(M,N,J)
                end if
              end do
            end do
          end do
        end do
        deallocate (FLI,RF,ZF,VJB,SMNF,TMNF,PBMNF,PPMNF)
      else
C
        LCX = 0
        do M = 0,MSOLOV
          LCX = LCX + 1
          MX(LCX) = M
          NX(LCX) = 0
        end do
        LMNV = LCX
C
C      FOURIER ANALYSIS OF R AND Z ON INTEGER GRID POINTS (SOLOV'EV).
C
        EPS = 1. / ASP
        EP2 = 2. * EPS
        EL = TPI / EPS * ENM1
        do M = 0,MSOLOV
          FRV(M+1,0) = 0.
          FZV(M+1,0) = 0.
        end do
        FRV(1,0) = AR * ASP
C
        do J = 1,NSI
          RHO = EP2 * J / NSI
          if (insol .eq. 2) then
            rho = ep2 * sqrt(REAL(j)/REAL(nsi))
          end if
          do M = 0,MSOLOV
            FRV(M+1,J) = 0.
            TWO = 2.0 * FRV(1,0) / NTHSOL
            if (M .eq. 0) then
              TWO = 0.5 * TWO
            end if
            do K = 1,NTHSOL
              THETA = TPI * (K-1) / NTHSOL
              FRV(M+1,J) =
     &          FRV(M+1,J) + SQRT(1.0+RHO*COS(THETA))*COS(MX(M+1)*THETA)
            end do
            FRV(M+1,J) = TWO * FRV(M+1,J)
            FZV(M+1,J) = MX(M+1) * ELONG * FRV(M+1,J)
          end do
        end do
C
C      FOURIER AMPLITUDES OF LAMBDA ON HALF-INTEGER GRID (SOLOV'EV).
C
C     The analytic equilibrium is isotropic (the converter uses the
C     same sigma=tau=1 and zero anisotropy source convention).
        FSIGMV = 0.
        FTAUV = 0.
        FPARPV = 0.
        FPERPV = 0.
        FSIGMV(1,:) = 1.
        FTAUV(1,:) = 1.
        FVJAC = 0.
        FVLI = 0.
        FLAMP = -ELONG*AR*AR*BTOR0/nthsol
        if (insol .eq. 1) then
          flamp = 2. * flamp
        end if
        do J = 1,NSI
          RHO = EP2 * (J-0.5) / NSI
          if (insol .eq. 2) then
            rho = ep2 * sqrt((j-0.5)/REAL(nsi))
          end if
C         The Jacobian is consumed in the MX/NX source basis, whereas
C         lambda uses ML/NL.  Their ordinal indices need not coincide.
          do M = 1,MSOLOV
            TWO = FLAMP * FRV(1,0) / BTOR0
            if (insol .eq. 1) TWO = TWO * (J-0.5)/REAL(NSI)
            do K = 1,NTHSOL
              THETA = TPI * (K-1) / NTHSOL
              RSOL = 1.0 / SQRT(1.0+RHO*COS(THETA))
              FVJAC(M+1,J) = FVJAC(M+1,J)
     &                        + TWO*RSOL*COS(M*THETA)
            end do
          end do
          do L = 1,LMNL
C           Toroidal mapping modes have exactly zero analytic lambda.
C           In particular ML=0,NL/=0 must never divide by zero.
            if (NL(L).eq.0 .and. ML(L).gt.0) then
              TWO = FLAMP / ML(L)
              if (insol.eq.1) TWO = TWO * (J-0.5)/REAL(NSI)
              do K = 1,NTHSOL
                THETA = TPI * (K-1) / NTHSOL
                RSOL = 1.0 / SQRT(1.0+RHO*COS(THETA))
                FVLI(L,J) = FVLI(L,J)
     &                     + TWO*RSOL**3*COS(ML(L)*THETA)
              end do
            end if
          end do
        end do
      end if
C
C--sh-000831       DO 29 I = 0,NI
C--sh-000831       DO 29 L = 1,LMNV
C
C         WRITE (16,1005) I,L,MX(L),NX(L), FRV (L,I), FZV(L,I)
C         WRITE ( 6,1005) I,L,MX(L),NX(L), FRV (L,I), FZV(L,I)
C--sh-000831   29     CONTINUE
C--sh-000831 1005 FORMAT (1X,'EQIN', 4I3,1P2E20.10)
C
C--sh-000831        IF ( N0 .LE. 1 )  N0 = 2
C--sh-000831 1111   FORMAT(4I3,1P5E12.4)
      if (INSOL .eq. 0) then
        read (iunit_eq,52,err=9004,end=9004)
     &       (AIOTAH(J), AMASS(J), PRES(J), PHIP1(J), VOL(J), J = 1,NRHO
     &       )
      end if
C--sh-000831 60     FORMAT(  ' I, FTP, FPP',(I3,1P3E15.6))
 70   format (
     &/,'      IOTA           M           VP          P ',/,
     &(1p2e10.2,1pe20.8,1pe10.2))
C
      write (iunit_16,70) (AIOTAH(J),AMASS(J),VOL(J),PRES(J), J= 1,NRHO)
      IF (lscreen_trp) write (6,70) (AIOTAH(J), AMASS(J), VOL(J),PRES(J)
     &                              , J = 1,NRHO)
         WALF = TPI*TPI*SUM(VOL)/NSIN                   ! STORE PLASMA VOLUME
C
C--sh-000831        GAM1 = GAM - 1
C
      if (INSOL .eq. 0) then
        s(0) = 0. !
                  !      SURFACE FUNCTIONS FOR SOLOV'EV EQUILIBRIA.
        do J = 1,NSIN
          s(j) = j / REAL(nsin)
          FTP(J) = PHIP1(J+1)
          FPP(J) = AIOTAH(J+1) * FTP(J)
          AIOTA(J) = FPP(J) / FTP(J)
          PTH(J) = PRES(J+1)
          VPMOM(J) = VOL(J+1)
          DVDSJ = VPMOM(J)
          AM(J) = PTH(J) * DVDSJ
          if (GAM .ne. 0) then
            AM(J) = (PTH(J))**(1/GAM) * DVDSJ
          end if
C          WRITE(16,60) J, FTP(J), FPP( J)
        end do
      else
        PHIPAM = -ELONG*AR*AR*BTOR0/NTHSOL
        if (insol .eq. 2) then
          phipam = 0.5 * phipam
        end if
        s(0) = 0.
        do J = 1,NSI
          VPMOM(J) = 0.
          FTP(J) = 0.
          s(j) = j / REAL(nsi)
          rhohaf = (j-0.5) / REAL(nsi)
          RHO = EP2 * rhohaf
          if (insol .eq. 2) then
            rho = ep2 * sqrt(rhohaf)
          end if
          do K = 1,NTHSOL
            THETA = TPI * (K-1) / NTHSOL
            RSOL = 1. / SQRT(1.0+RHO*COS(THETA))
            VPMOM(J) = VPMOM(J) + RSOL
            FTP(J) = FTP(J) + RSOL*RSOL*RSOL
          end do
          vpmom(j) = -phipam*frv(1,0)*vpmom(j)/btor0
          if (insol .eq. 1) then
            vpmom(j) = vpmom(j) * rhohaf
          end if
          ftp(j) = phipam * ftp(j)
          if (insol .eq. 1) then
            ftp(j) = ftp(j) * rhohaf
          end if
          FVJAC(1,J) = -VPMOM(J)
        end do
C
C       VPMOM is the positive surface-averaged volume Jacobian.
C       Integrate on the same half mesh used by the flux profiles.
        WALF = TPI*TPI*SUM(VPMOM(1:NSI))/REAL(NSI)
C
        PSIB = -0.5*ELONG*AR*AR*BTOR0*AIOTAX
        PRAX = 2. * (1.+ELONG*ELONG) * PSIB * PSIB /
     &         (AR**2*FRV(1,0)*FRV(1,0)*ELONG*ELONG)
        if (insol .eq. 1) then
          do J = 1,NSI
            RHO = (J-0.5) / NSI
            FPP(J) = 2. * PSIB * RHO
            AIOTA(J) = FPP(J) / FTP(J)
            PTH(J) = PRAX * (1.0-RHO*RHO)
C     WRITE (16,60) J, FTP(J), FPP(J), VPMOM(J)
          end do
        else
          do J = 1,NSI
            RHO = (J-0.5) / NSI
            FPP(J) = PSIB
            AIOTA(J) = FPP(J) / FTP(J)
            PTH(J) = PRAX * (1.0-RHO)
C     WRITE (16,60) J, FTP(J), FPP(J), VPMOM(J)
          end do
        end if
      end if
C
C     THE RADIAL FILLS ABOVE RUN J = 1 ... NI AND SO STOP AT FPP(NI) AND
C     FTP(NI).  THE REMAINING SLOT NI+1 OF BOTH ARRAYS IS THE VACUUM
C     EXTENSION OF THE POLOIDAL AND TOROIDAL FLUX DERIVATIVES, AND THE
C     ONLY STATEMENTS THAT EVER ASSIGN IT ARE IN VACMET, WHICH MTASKB
C     CALLS ONLY WHEN IVAC .NE. 0.  AT IVAC = 0 THERE IS NO VACUUM
C     REGION AT ALL: THE ONLY NUMERICAL CONSUMER OF THE SLOT IS LHSMAT'S
C     "i .gt. ni" BRANCH, WHICH THE LOOP TO NI+IVAC NEVER ENTERS, YET
C     PARVEC SERIALISES FPP AND FTP WHOLE TO UNIT 23.  DEFINE THE SLOT
C     AS THE ZERO IT PHYSICALLY IS RATHER THAN LEAVE ALLOCATOR RESIDUE
C     IN THE RECORD; VACMET OVERWRITES IT WHENEVER IVAC .NE. 0.
      FPP(NI+1) = 0.
      FTP(NI+1) = 0.
 1022 format (
     &/1x,' EPS',1pe10.3,'  EL',1pe10.3,' NPER',i5,' GAM',1pe10.3,
     &'  ALPHA',1pe10.2,//1x,'LMNV',i3,' LMNL',i3,' LMNB',i3,//)
C--sh-000831 90     FORMAT((6E12.4))
      deallocate (AIOTAH,PRES,AMASS,PHIP1,VOL,VPMOM)
C
      write (iunit_16,1022) EPS, EL, NPER, GAM, ALPHA, LMNV, LMNL, LMNB
      IF (lscreen_trp) write (6,1022) EPS, EL, NPER, GAM, ALPHA, LMNV,
     &                                LMNL, LMNB
C
C     AUXILIARY TABLE OF MODES FOR LAMBDA CALCULATION
!      do mtbl = -36,72  ;  do mtbl = -55,263;  do ntbl = -42,42
      do mtbl = -MMAXDF,MMAXDF
        do ntbl = -NMAXDF,NMAXDF
          lfx(mtbl,ntbl) = 0
        end do
      end do
      lss = 0
      do lc = 1,lmnl
        do lr = 1,lmnl
          mxdif = ml(lc) - ml(lr)
          nxdif = (nl(lc)-nl(lr)) / nper
          if (mxdif .lt. -mmaxdf .or. mxdif .gt. mmaxdf .or.
     &        nxdif .lt. -nmaxdf .or. nxdif .gt. nmaxdf) then
            write (iunit_16,*) 'TERPSICHORE ERROR: lambda difference ',
     &          mxdif,nxdif,' exceeds LFX bounds'
            if (lscreen_trp) then
              write (6,*) 'TERPSICHORE ERROR: lambda difference ',
     &            mxdif,nxdif,' exceeds LFX bounds'
            end if
            call tpr_input_error('lambda difference out of bounds')
            return
          end if
          if (lfx(mxdif,nxdif) .le. 0) then
            if (lss .ge. lssl) then
              write (iunit_16,1028) lssl,lss+1
              if (lscreen_trp) write (6,1028) lssl,lss+1
              call tpr_input_error('lambda mode table is undersized')
              return
            end if
            lfx(mxdif,nxdif) = 1
            lss = lss + 1
            msx(lss) = mxdif
            nsx(lss) = nxdif * nper
            lsx(mxdif,nxdif,0) = lss
          end if
        end do
      end do
      do lc = 1,lmnl
        do lr = 1,lmnl
          mxdif = ml(lc) + ml(lr)
          nxdif = (nl(lc)+nl(lr)) / nper
          if (mxdif .lt. -mmaxdf .or. mxdif .gt. mmaxdf .or.
     &        nxdif .lt. -nmaxdf .or. nxdif .gt. nmaxdf) then
            write (iunit_16,*) 'TERPSICHORE ERROR: lambda sum ',
     &          mxdif,nxdif,' exceeds LFX bounds'
            if (lscreen_trp) then
              write (6,*) 'TERPSICHORE ERROR: lambda sum ',mxdif,nxdif,
     &            ' exceeds LFX bounds'
            end if
            call tpr_input_error('lambda sum out of bounds')
            return
          end if
          if (lfx(mxdif,nxdif) .le. 0) then
            if (lss .ge. lssl) then
              write (iunit_16,1028) lssl,lss+1
              if (lscreen_trp) write (6,1028) lssl,lss+1
              call tpr_input_error('lambda mode table is undersized')
              return
            end if
            lfx(mxdif,nxdif) = 1
            lss = lss + 1
            msx(lss) = mxdif
            nsx(lss) = nxdif * nper
            lsx(mxdif,nxdif,0) = lss
          end if
        end do
      end do
 1027 format (/,'Number of Modes in the Lambda Reconstruction Table:',i4
     &)
C
      IF (lscreen_trp)  write (6,1027) lss
      write (iunit_16,1027) lss
 1028 format(' PARAMETER LSSL = ',i6,' IS TOO SMALL; MODIFY IT TO: ',i6)
 1029 format(' PARAMETER NI = ',i6,' MUST BE EQUAL TO: ',i6)
 1030 format(' PARAMETER MLMNB = ',i6,' MUST BE EQUAL TO: ',i6)
 1031 format(' PARAMETER MLMNV = ',i6,' IS TOO SMALL; MODIFY IT TO: ',i6
     &)
      if (NI /= NSI) then
         write (iunit_16,1029)ni,nsi
         IF (lscreen_trp) write (6,1029)ni,nsi
         call tpr_input_error('NI does not match equilibrium')
         return
      end if
!      if (lmnb /= mlmnb) then
!         IF (lscreen_trp)       write (6,1030)mlmnb,lmnb
!      stop
!      end if
!      if (lmnv > mlmnv) then
!         IF (lscreen_trp)       write (6,1031)mlmnv,lmnv
!
!      stop
!      end if
C
C... Variables in Common Block /walfou/ ...
      allocate ( mwall(13),nwall(13),stat=ierr_wallm)
      if (ierr_wallm .ne. 0) call tpr_allocation_failure(
     &     'EQINVM WALL MODE NUMBERS',ierr_wallm)
      allocate (frwall(13),fzwall(13),stat=ierr_wallf)
      if (ierr_wallf .ne. 0) call tpr_allocation_failure(
     &     'EQINVM WALL AMPLITUDES',ierr_wallf)
!      common /walfou/ frwall,fzwall,mwall,nwall
C--THE CONDUCTING WALL MODES AND FOURIER AMPLITUDES FOR LHD MODEL.
      rmxwal = 0.
      rinwal = 0.
      rmxpvi = 0.
      rinpvi = 0.
C
C     TPRALLOC_B: THE MAPPING AND VACUUM WORKSPACE.  IT BELONGS HERE
C     RATHER THAN IN THE CALLER BECAUSE IT IS SIZED BY LMNB/LMNL, WHICH
C     ONLY EXIST ONCE THE BOOZER TABLE ABOVE HAS BEEN READ.  THIS IS THE
C     LAST POINT PAST EVERY lrun_error RETURN AND AHEAD OF BOTH REMAINING
C     EXITS (THE OPTIONAL WALL-SPECTRUM BLOCK BELOW RETURNS EARLY WHEN
C     IVAC=0 OR NOWALL<=0), SO EVERY ACCEPTED DECK ALLOCATES EXACTLY
C     ONCE AND EVERY REJECTED ONE NOT AT ALL.
      call TPRALLOC_B
C
      if (ivac.eq.0 .or. nowall.le.0) return
C
      do i = 1,13
        frwall(i) = 0.
        fzwall(i) = 0.
      end do
      mwall(1) = 0
      nwall(1) = 0
      mwall(2) = 0
      nwall(2) = npwall
      mwall(3) = 0
      nwall(3) = 2 * npwall
      mwall(4) = 1
      nwall(4) = -npwall
      mwall(5) = 1
      nwall(5) = 0
      mwall(6) = 1
      nwall(6) = npwall
      mwall(7) = 1
      nwall(7) = 2 * npwall
      mwall(8) = 1
      nwall(8) = 3 * npwall
      mwall(9) = 2
      nwall(9) = 0
      mwall(10) = 3
      nwall(10) = npwall
      mwall(11) = 3
      nwall(11) = 2 * npwall
      mwall(12) = 2
      nwall(12) = 3 * npwall
      mwall(13) = 2
      nwall(13) = 4 * npwall
C
      do l = 1,lmnv
        if (mx(l).eq.0 .and. nx(l).eq.0) then
          frwall(1) = frv(l,nsi)
        end if
      end do
      frwall(1) = gwall
      fzwall(1) = 0.
      frwall(5) = 0.5 * (1.+ewall) * awall
      fzwall(5) = frwall(5)
      frwall(6) = 0.5 * (1.-ewall) * awall
      fzwall(6) = -frwall(6)
      frwall(10) = 0.5 * dwall
      fzwall(10) = frwall(10)
      frwall(11) = frwall(10)
      fzwall(11) = -frwall(10)
!--ADD TOROIDALLY VARYING HORIZONTAL DISPLACEMENT OF THE WALL WITH drwal
      frwall(2) = drwal
!--ADD TOROIDALLY VARYING VERTICAL DISPLACEMENT OF THE WALL WITH dzwal
      fzwall(2) = dzwal
!--AND AXISYMMETRIC ELONGATION OF WALL WITH dzwal
!      fzwall(5) = fzwall(5) + dzwal * awall
 1051 format ('  mwall  nwall      frwall      fzwall')
!.... PRINT PRESCRIBED WALL FOURIER SPECTRUM
C     STATUS='REPLACE', not 'NEW': the name is hard-wired, so an
C     embedding host that runs many cases in one working directory
C     would abort on the second one.  The unit is closed as soon as
C     the spectrum is written, for the same reason.
       open (89,file='tpr16_dat_wall',status='replace',
     &       form='formatted')
          rewind (89)
          if (npwall == 0) then
          write(89, *) 13, npwall+1
          else
          write(89, *) 13, npwall
          end if
           do 93 i=1,13
              write (89,1052) mwall(i), nwall(i), frwall(i), fzwall(i)
  93       end do
         close (89)
!      write (iunit_16,1051)
!      do i = 1,13
!        write (iunit_16,1052) mwall(i), nwall(i), frwall(i), fzwall(i)
!      end do
 1052   format (2i7,1p2e12.4)
C
C-WALL AT phi=0
      rmxwal = frwall(1) + frwall(2) + frwall(3) + frwall(4) + frwall(5)
     &         + frwall(6) + frwall(7) + frwall(8) + frwall(9) +
     &         frwall(10) + frwall(11) + frwall(12) + frwall(13)
      rinwal = rmxwal -
     &         2.*(frwall(4)+frwall(5)+frwall(6)+frwall(10)+frwall(11))
C-AVERAGE WALL
C
      if (npwall .ne. nzero) then
        rmxwal = frwall(1) + frwall(5)
        rinwal = frwall(1) - frwall(5)
      end if
C
      return
 9000 call tpr_input_error(
     &     'malformed or truncated equilibrium input deck')
      return
 9001 call tpr_input_error(
     &     'malformed or truncated equilibrium data (header)')
      return
 9002 call tpr_input_error(
     &     'malformed or truncated equilibrium data (geometry)')
      return
 9003 call tpr_input_error(
     &     'malformed or truncated equilibrium data (forces)')
      return
 9004 call tpr_input_error(
     &     'malformed or truncated equilibrium data (profiles)')
      return
      end subroutine eqinvm
C-----------------------------------------------------------------------
C  15.12.89        LAST MODIFICATION 14.06.16     UHS: cospol DATA D
C-----------------------------------------------------------------------
C
      subroutine veqrec
C
      use tpr_param
      use physeq
      use radfct
      use triggs
      use paprpl
      use vmcfou
      use vmcrsp
      use boofou
      use boorsp
      use colamn
      use lambda
      use vacfun
C
C.. Implicits ..
      implicit none
C
C.. Local Scalars ..
      integer lmap
C
C.. External Calls ..
      external LGIKVM, cospol, mtaskl, vforce
!      include 'tprcom.inc'
C
C ... Executable Statements ...
C
C
C-----------------------------------------------------------------------
C
C     COSPOL: COMPUTES ANGLES AND TRIGONOMETRIC FUNCTIONS.
C
C-----------------------------------------------------------------------
C     Guard: an EQINVM validation failure leaves the equilibrium tables
C     unbuilt, so an embedding host that ignores lrun_error must not run
C     this stage on them.
      if (lrun_error) return
      call cospol(nper,nj,njk,lmnv,lss,lmap,tpi,dth,dph,mx,nx,msx,nsx,
     &            tor,pol,tsin,tcos,tsc)
C-----------------------------------------------------------------------
C
C     LGIKVM: COMPUTES METRIC ELEMENTS IN EQUILIBRIUM SYSTEM,
C             COMPUTES LAMBDA AND, USING A STRAIGHTFORWARD DIS-
C                      CRETIZATION, EQUILIBRIUM QUANTITIES (S.A.).
C     SURPLO: PLOTS INPUT EQUILIBRIUM GRID
C
C-----------------------------------------------------------------------
C      do 10 i = 0,ni
      call LGIKVM(ni,nj,njk,lmnv,nper,tpi,dph,mx,nx,tcos,tsin,frv,fzv,
     &            fvjac,fsigmv,ftauv,fparpv,fperpv,r,z,ri,zi,phvi,vjac,
     &            rv,zv,rvt,zvt,rvp,zvp,rvq,rvqt,sigmav,tauv,parpv,
     &            perpv,gttv,gtpv,gppv,lmnb)
C 10   continue
C-----------------------------------------------------------------------
C
C     MTASKL: COMPUTES LAMBDA AND, USING A STRAIGHTFORWARD DIS-
C                      CRETIZATION, EQUILIBRIUM QUANTITIES (S.A.).
C             INTERPOLATES R/Z TO HALF INTEGER GRID.
C
C-----------------------------------------------------------------------
      call mtaskl(ni,njk,lmnv,lmnl,lss,nper,nprocs,mmaxdf,nmaxdf,llampr
     &          ,dtdp,s,ftp,fpp,civ,cjv,vvp,wmagv,mx,ml,nl,pol,tor,fr,fz
     &          ,frv,fzv,fvl,fvli,tcos,tsin,tsss,r,z,zv,zvt,rvq,rvqt
     &          ,vjac,vl,  gttv,gtpv,gppv,vbp,vbt,vbsq,tsc,lsx,lmnb,vlt
     &          ,vlp,psivt,psivp,sigmav,parpv,parpav,pgppv,pgttv,pgtpv
     &          ,al,gla,dna,dnb)
C
      if (allocated(al)) deallocate (al)
      if (allocated(gla)) deallocate (gla)
      if (allocated(dna)) deallocate (dna)
      if (allocated(dnb)) deallocate (dnb)
      if (allocated(tsss)) deallocate (tsss)
      if (allocated(gttv)) deallocate (gttv)
      if (allocated(gtpv)) deallocate (gtpv)
      if (allocated(gppv)) deallocate (gppv)
      if (allocated(rv)) deallocate (rv)
      if (allocated(zv)) deallocate (zv)
      if (allocated(rvt)) deallocate (rvt)
      if (allocated(zvt)) deallocate (zvt)
      if (allocated(rvp)) deallocate (rvp)
      if (allocated(zvp)) deallocate (zvp)
      if (allocated(rvq)) deallocate (rvq)
      if (allocated(rvqt)) deallocate (rvqt)
      if (allocated(fvli)) deallocate (fvli)
      if (allocated(fvjac)) deallocate (fvjac)
      if (allocated(fsigmv)) deallocate (fsigmv)
      if (allocated(fparpv)) deallocate (fparpv)
      if (allocated(fperpv)) deallocate (fperpv)
      if (allocated(ftauv)) deallocate (ftauv)
      if (allocated(vlt)) deallocate (vlt)
      if (allocated(vlp)) deallocate (vlp)
      if (allocated(psivt)) deallocate (psivt)
      if (allocated(psivp)) deallocate (psivp)
      if (allocated(pgppv)) deallocate (pgppv)
      if (allocated(pgttv)) deallocate (pgttv)
      if (allocated(pgtpv)) deallocate (pgtpv)
      if (allocated(WMAGV)) deallocate (WMAGV)
C-----------------------------------------------------------------------
C
C     VFORCE: COMPUTES MHD EQUILIBRIUM FORCE BALANCE IN VMEC COORDINATES
C
C-----------------------------------------------------------------------
C
C--------0---------0---------0---------0---------0---------0---------0-C
C
      call vforce(ni,njk,lmnb,nmin,nmax,ivac,mmaxdf,nmaxdf,lmeshv,dsvac,
     &            s,vvp,ftp,fpp,civ,cjv,civp,cjvp,pth,pvpi,equiv,pvp,mb,
     &            nb,pol,tor,tcos,tsin,lfrz,rpvi,vpvi,zpvi,rtpvi,vtpvi,
     &            ztpvi,rppvi,vppvi,zppvi,rspvi,vspvi,zspvi,rstpvi,
     &            vstpvi,zstpvi,rsppvi,vsppvi,zsppvi,parpvi,parpav)
      if (allocated(CIVP)) deallocate (CIVP)
      if (allocated(CJVP)) deallocate (CJVP)
      if (allocated(EQUIV)) deallocate (EQUIV)
      end subroutine veqrec
C-----------------------------------------------------------------------
C  22.06.88        LAST MODIFICATION 07.07.04     UHS: PLOTEQ DATA D
C-----------------------------------------------------------------------
C
      subroutine PLOTEQ(LMAP)
C
      use tpr_param
      use triggs
      use vmcfou
      use boofou
C
C.. Implicits ..
      implicit none
C
C     WRITES EQUILIBRIUM COEFFICIENTS TO UNIT 17
C     IF LMAP =1: ORIGINAL DATA ARE USED,
C     IF LMAP =2: BC AFTER THE MAPPING ARE USED
C
C.. Formal Arguments ..
C.. In/Out Status: Read, Not Written ..
      integer LMAP
C
C.. Local Scalars ..
      integer I,L
!      include 'tprcom.inc'
C
C ... Executable Statements ...
C
C
      if (LMAP .eq. 1) then
C
 1000   format (
     &  /' TERPSICHORE EQUILIBRIUM DATA'//,' LMAP = ',i2,' NI = ',i3,
     &  ' LMN =',i3,//)
C
        write (iunit_17,1000) LMAP, NI, LMNV !
                                       !
C
C
        do I = 0,NI
C
          do L = 1,LMNV
 1001       format (1x,4i5,1p2e25.14)
C
            write (iunit_17,1001) I, L, MX(L), NX(L), FRV(L,I), FZV(L,I)
C
          end do
C
        end do
      else
C
        write (iunit_17,1000) LMAP, NI, LMNB
C
        do I = 0,NI
C
          do L = 1,LMNB
C
            write (iunit_17,1001) I, L, MB(L), NB(L), FRI(L,I), FZI(L,I)
C
          end do
C
        end do
      end if
      end subroutine ploteq
C-----------------------------------------------------------------------
C  18.12.89        LAST MODIFICATION 13.07.17      UHS: mtaskb DATA   D
C-----------------------------------------------------------------------
C
      subroutine mtaskb
C
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use tpr_param
      use physeq
      use radfct
      use triggs
      use paprpl
      use vmcfou
      use vmcrsp
      use boofou
      use boorsp
      use lambda
      use vacfun
      use mappin
      use boomet
      use bderiv
      use cwalls
      use walfou
      use comerc
C
C.. Implicits ..
      implicit none
C
C.. Local Scalars ..
      integer ierr_b
C
C.. External Calls ..
      external BOPHYS, CONWAL, CONWAL_GEOM, PLAVAC_SEP, VACMET, extint,
     &         metric, vmtobo
!     &        ,gatvac
C
!      include 'tprcom.inc'
C
C ... Executable Statements ...
C
C
C     PERFORM MAPPING TO BOOZER COORDINATES.
C
C      do 10 i = 1,ni
C     Guard: an EQINVM validation failure leaves the equilibrium tables
C     unbuilt, so an embedding host that ignores lrun_error must not run
C     this stage on them.
      if (lrun_error) return
C     Lazy phase-2a allocations (MAPPIN + phv)
      allocate (VQ(NJK),sqgbsq(0:ni),VALF(NJK),VGAM(NJK),THV(NJK),
     &     VALFT(NJK),VGAMT(NJK),VJTOBJ(NJK),stat=ierr_b)
      if (ierr_b .ne. 0) call tpr_allocation_failure(
     &     'mtaskb MAPPIN',ierr_b)
      allocate (phv(njk,ni),stat=ierr_b)
      if (ierr_b .ne. 0) call tpr_allocation_failure(
     &     'mtaskb BOORSP phv',ierr_b)
      call vmtobo(ni,njk,nj,lmnb,lmnl,nper,lmnb0,lvmtpr,tpi,dtdp,dph,
     &            dth,fpp,ftp,cjv,civ,mb,nb,ml,nl,tsin,tcos,vbp,vbt,
     &            vbsq,vjac,r,z,vl,phv,fvl,fr,fz,fphv,fphvt,fphvp,fbsq,
     &            fbjac,fvalf,fvgam,fvb,fvq,valft,vgamt,valf,vgam,
     &            vjtobj,thv,vq,sqgbsq,sigmav,parpv,perpv,tauv,fsigmb,
     &            ftaub,fgparp,fgperp)
      if (lrun_error) return
C 10   continue
      if (allocated(vl)) deallocate (vl)
      if (allocated(vbt)) deallocate (vbt)
      if (allocated(vbp)) deallocate (vbp)
      if (allocated(vbsq)) deallocate (vbsq)
      if (allocated(sigmav)) deallocate (sigmav)
      if (allocated(parpv)) deallocate (parpv)
      if (allocated(perpv)) deallocate (perpv)
      if (allocated(tauv)) deallocate (tauv)
      if (allocated(fvalf)) deallocate (fvalf)
      if (allocated(fvgam)) deallocate (fvgam)
      if (allocated(fvb)) deallocate (fvb)
      if (allocated(fvq)) deallocate (fvq)
      if (allocated(fphvt)) deallocate (fphvt)
      if (allocated(fphvp)) deallocate (fphvp)
      if (allocated(vq)) deallocate (vq)
      if (allocated(sqgbsq)) deallocate (sqgbsq)
      if (allocated(valf)) deallocate (valf)
      if (allocated(vgam)) deallocate (vgam)
      if (allocated(thv)) deallocate (thv)
      if (allocated(valft)) deallocate (valft)
      if (allocated(vgamt)) deallocate (vgamt)
      if (allocated(vjtobj)) deallocate (vjtobj)
C
C     COMPUTE R/Z/PHI ON THE HALF INTEGER GRID.
C
C      do 20 l = 1,lmnb
      call extint(ni,njk,lmnb,mm,nmin,nmax,nper,lmetpr,
     &  rplmin,mb,nb,lfrz(0:LFRZ_EQ_MMAX,nmin:nmax),tsin,tcos,ri,zi,
     &  phvi,fr,fz,
     &  fphv,fri,fzi,fphvi)
C 20   continue
C
C     Lazy phase-2b allocations (BOOMET + BSQ + metric BOORSP) after
C     VMCRSP is freed, avoiding phase-1/phase-2 peak RAM overlap.
      allocate (BJAC(NJK,0:NvI),BJACS(NJK,0:NI),GTTL(NJK,0:NvI),
     &     GTPL(NJK,0:NvI),GPPL(NJK,0:NvI),GSSL(NJK,0:NvI),
     &     GSTL(NJK,0:NvI),GSPL(NJK,0:Nvi),GSsu(NJK,0:NvI),stat=ierr_b)
      if (ierr_b .ne. 0) call tpr_allocation_failure(
     &     'mtaskb BOOMET',ierr_b)
      allocate (BSQ(NJK,0:NI),stat=ierr_b)
      if (ierr_b .ne. 0) call tpr_allocation_failure(
     &     'mtaskb BDERIV BSQ',ierr_b)
      allocate (RT(NJK,NI),ZT(NJK,NI),rs(njk,ni),RP(NJK,NI),ZP(NJK,NI),
     &     zs(njk,ni),RSq(NJK,NI),SIGMAB(NJK,NI),GPARP(NJK,NI),
     &     GPERP(NJK,NI),PHVP(njk),PHVT(njk),stat=ierr_b)
      if (ierr_b .ne. 0) call tpr_allocation_failure(
     &     'mtaskb BOORSP metric',ierr_b)
C
C     CALCULATE METRIC ELEMENTS, JACOBIAN AND GEOMETRY (R/Z/PHI) ON
C     THE HALF INTEGER GRID IN REAL BOOZER COORDINATE SPACE.
C
C      do 30 i = 1,ni
      call metric(ni,njk,lmnb,s,fpp,ftp,cjv,civ,mb,nb,tsin,tcos,r,z,phv,
     &            rt,zt,rp,zp,rs,zs,rsq,ri,zi,phvi,bsq,bjac,vjac,gttl,
     &            gtpl,gppl,gssl,gstl,gspl,fr,fz,fbsq,fphv,phvp,phvt,
     &            fgparp,gparp,fgperp,gperp,fsigmb,sigmab)
C 30   continue
      if (allocated(fsigmb)) deallocate (fsigmb)
C
      if (ivac .ne. 0) then
C
 500    format (
     &  20x,'AT THE PLASMA-VACUUM INTERFACE',/,3x,'l',2x,'mb',2x,'nb'
     &  ,5x,'RMN',5x,'RMN-prime',5x,'ZMN',5x,'ZMN-prime',4x,'PHIMN',3x,
     &  'PHIMN-prime')
C
C     ANALYSIS OF THE PLASMA-VACUUM INTERFACE; DETERMINATION OF
C     DERIVATIVES OF COMPONENTS OF R, Z and PHI.
C
        write (iunit_16,500)
        allocate (rwall(njk),rtwall(njk),rpwall(njk),zwall(njk),
     &       ztwall(njk),zpwall(njk),rvac(njk),stat=ierr_b)
        if (ierr_b .ne. 0) call tpr_allocation_failure(
     &       'mtaskb CWALLS/rvac',ierr_b)
        call PLAVAC_SEP(lmnb,ni,nj,nk,njk,nowall,ivac,nper,dtdp,dsvac,
     &                  awall,wct,rmxpvi,rinpvi,rmxwal,rinwal,s,mb,nb,
     &                  fri,fzi,fphvi,fr,fz,fphv,rpvi,vpvi,zpvi,rtpvi,
     &                  vtpvi,ztpvi,rppvi,vppvi,zppvi,rspvi,vspvi,zspvi,
     &                  rstpvi,vstpvi,zstpvi,rsppvi,vsppvi,zsppvi,rwall,
     &                  zwall,rtwall,ztwall,rpwall,zpwall)
        if (lrun_error) return
C
        if (nowall .eq. 0) then
          rwall  = 0.
          rtwall = 0.
          rpwall = 0.
          zwall  = 0.
          ztwall = 0.
          zpwall = 0.
        end if
C
C     PRESCRIBED CONDUCTING WALL
C
        if (nowall .eq. 1) then
          if (lwall_angle_pvi_geom) then
            call CONWAL_GEOM(njk, tor, mwall, nwall, frwall, fzwall,
     &           rpvi, zpvi, rtpvi, ztpvi, rppvi, zppvi, gwall, ewall,
     &           rwall, zwall, rtwall, ztwall, rpwall, zpwall)
          else
            call CONWAL(njk, pol, tor, mwall, nwall, frwall, fzwall,
     &                  rwall, zwall, rtwall, ztwall, rpwall, zpwall)
          end if
          if (allocated(mwall)) deallocate (mwall)
          if (allocated(nwall)) deallocate (nwall)
          if (allocated(frwall)) deallocate (frwall)
          if (allocated(fzwall)) deallocate (fzwall)
          if (lrun_error) return
       end if
C
 550    format (
     &  20x,' In the VACUUM Region',/,8x,'Surface #',4x,
     &  'V-Prime   |Max-JACOBIAN|Minimum R value|')
C
C     METRIC ELEMENTS IN THE PSEUDO-VACUUM.
C
        write (iunit_16,550)
        call VACMET(ivac,ni,njk,nowall,lmeshv,dsvac,pvac,qvac,dtdp,
     &              alpha,s,vp,ftp,fpp,tor,bjac,gttl,gtpl,gppl,gssu,
     &              gstl,gssl,rpvi,vpvi,zpvi,rtpvi,vtpvi,ztpvi,rppvi,
     &              vppvi,zppvi,rspvi,vspvi,zspvi,rstpvi,vstpvi,zstpvi,
     &              rsppvi,vsppvi,zsppvi,rwall,zwall,rtwall,ztwall,
     &              rpwall,zpwall,rvac)
        if (lrun_error) return
        if (allocated(rpvi)) deallocate (rpvi)
        if (allocated(vpvi)) deallocate (vpvi)
        if (allocated(zpvi)) deallocate (zpvi)
        if (allocated(rtpvi)) deallocate (rtpvi)
        if (allocated(vtpvi)) deallocate (vtpvi)
        if (allocated(ztpvi)) deallocate (ztpvi)
        if (allocated(rppvi)) deallocate (rppvi)
        if (allocated(vppvi)) deallocate (vppvi)
        if (allocated(zppvi)) deallocate (zppvi)
        if (allocated(rspvi)) deallocate (rspvi)
        if (allocated(vspvi)) deallocate (vspvi)
        if (allocated(zspvi)) deallocate (zspvi)
        if (allocated(rstpvi)) deallocate (rstpvi)
        if (allocated(vstpvi)) deallocate (vstpvi)
        if (allocated(zstpvi)) deallocate (zstpvi)
        if (allocated(rsppvi)) deallocate (rsppvi)
        if (allocated(vsppvi)) deallocate (vsppvi)
        if (allocated(zsppvi)) deallocate (zsppvi)
        if (allocated(rwall)) deallocate (rwall)
        if (allocated(zwall)) deallocate (zwall)
        if (allocated(rtwall)) deallocate (rtwall)
        if (allocated(ztwall)) deallocate (ztwall)
        if (allocated(rpwall)) deallocate (rpwall)
        if (allocated(zpwall)) deallocate (zpwall)
        if (allocated(rvac)) deallocate (rvac)
      else
        if (allocated(rpvi)) deallocate (rpvi)
        if (allocated(vpvi)) deallocate (vpvi)
        if (allocated(zpvi)) deallocate (zpvi)
        if (allocated(rtpvi)) deallocate (rtpvi)
        if (allocated(vtpvi)) deallocate (vtpvi)
        if (allocated(ztpvi)) deallocate (ztpvi)
        if (allocated(rppvi)) deallocate (rppvi)
        if (allocated(vppvi)) deallocate (vppvi)
        if (allocated(zppvi)) deallocate (zppvi)
        if (allocated(rspvi)) deallocate (rspvi)
        if (allocated(vspvi)) deallocate (vspvi)
        if (allocated(zspvi)) deallocate (zspvi)
        if (allocated(rstpvi)) deallocate (rstpvi)
        if (allocated(vstpvi)) deallocate (vstpvi)
        if (allocated(zstpvi)) deallocate (zstpvi)
        if (allocated(rsppvi)) deallocate (rsppvi)
        if (allocated(vsppvi)) deallocate (vsppvi)
        if (allocated(zsppvi)) deallocate (zsppvi)
      end if
      if (allocated(RI)) deallocate (RI)
      if (allocated(ZI)) deallocate (ZI)
      if (allocated(PHVI)) deallocate (PHVI)
      if (allocated(RSQ)) deallocate (RSQ)
      if (allocated(PHVT)) deallocate (PHVT)
      if (allocated(PHVP)) deallocate (PHVP)
C
C     Lazy phase-2c allocations (BT, BP, SIGBS, BOPHYS BOORSP, BGRADG)
      allocate (BT(NJK,0:NI),BP(NJK,0:NI),SIGBS(NJK,0:NI),stat=ierr_b)
      if (ierr_b .ne. 0) call tpr_allocation_failure(
     &     'mtaskb BDERIV bophys',ierr_b)
      allocate (TAUB(NJK,NI),PPHOTJ(NJK,NI),PARJP(NJK,NI),
     &     PARKUR(NJK,NI),stat=ierr_b)
      if (ierr_b .ne. 0) call tpr_allocation_failure(
     &     'mtaskb BOORSP bophys',ierr_b)
      allocate (BGRADG(njk),stat=ierr_b)
      if (ierr_b .ne. 0) call tpr_allocation_failure(
     &     'mtaskb COMERC',ierr_b)
C
      call BOPHYS(ni,njk,lmnb,lmnb0,mm,nmin,nmax,lcurrf,
     &            lvmtpr,lpress,rplmin,djp,dtdp,s,ftp,fpp,ftpp,fppp,ci,
     &            cj,cip,cjp,pp,wmag,vp,cipi,cjpi,pvpi,pth,ppi,equi,civ,
     &            cjv,vvp,mb,nb,tsin,tcos,
     &            lfrz(0:LFRZ_EQ_MMAX,nmin:nmax),gttl,gtpl,gppl,gssu,
     &            gstl,
     &            gspl,bjac,bjacs,vjac,sigbs,bp,bt,bsq,fri,fbjac,fgparp,
     &            fsigbs,fphv,fbsq,glm,bgradg,gparp,parpav,parpvi,
     &            sigmab,taub,gperp,ftaub,fgperp,pphotj,fparjp,fpark,
     &            parjp,parkur,curfac)
      if (lrun_error .or. leq_check_only) return
      if (allocated(tcos)) deallocate (tcos)
      if (allocated(tsin)) deallocate (tsin)
      if (allocated(vjac)) deallocate (vjac)
      if (allocated(bgradg)) deallocate (bgradg)
      if (allocated(fsigbs)) deallocate (fsigbs)
      if (allocated(fparjp)) deallocate (fparjp)
      if (allocated(fpark)) deallocate (fpark)
      if (allocated(fri)) deallocate (fri)
      if (allocated(fzi)) deallocate (fzi)
      if (allocated(fphv)) deallocate (fphv)
      if (allocated(fphvi)) deallocate (fphvi)
      if (allocated(fgparp)) deallocate (fgparp)
      if (allocated(fgperp)) deallocate (fgperp)
      if (allocated(ftaub)) deallocate (ftaub)
      if (allocated(fz)) deallocate (fz)
      if (allocated(PPI)) deallocate (PPI)
      if (allocated(CIPI)) deallocate (CIPI)
      if (allocated(CJPI)) deallocate (CJPI)
      if (allocated(EQUI)) deallocate (EQUI)
      if (allocated(CIV)) deallocate (CIV)
      if (allocated(CJV)) deallocate (CJV)
      if (allocated(VVP)) deallocate (VVP)
      if (allocated(WMAG)) deallocate (WMAG)
      if (allocated(PARPAV)) deallocate (PARPAV)
      if (allocated(PARPVI)) deallocate (PARPVI)
      if (allocated(BP)) deallocate (BP)
      if (allocated(BT)) deallocate (BT)
      if (allocated(BSQ)) deallocate (BSQ)
      if (allocated(mwall)) deallocate (mwall)
      if (allocated(nwall)) deallocate (nwall)
      if (allocated(frwall)) deallocate (frwall)
      if (allocated(fzwall)) deallocate (fzwall)
c-- ALFVEN FREQUENCY SQUARED FOR NORMALISATION (INITIALLY WALF STORES VOLUME)
c-- NOTE: omega_alfven/2pi = v_alfven / distance to have omega_alfven in units
c-- of radians/sec (otherwise v_alfven / distance is in units of Hz)
c-- Choose distance = sqrt(Volume/2pi R_0) or R_0.
         IF (lscreen_trp)        write (6,1001) WALF
 1001   format  (/,20x,'PLASMA VOLUME  = ', 1p1e15.6,'  m^3')
      if (.not.ieee_is_finite(WALF) .or. WALF <= 0.) then
        call tpr_input_error(
     &       'plasma volume must be finite and positive')
        return
      end if
       WALF  = TPI * TPI * TPI * FR(lmnb0,NI)*FBSQ(lmnb0,NI) / WALF
      if (.not.ieee_is_finite(WALF) .or. WALF <= 0.) then
        call tpr_input_error(
     &       'Alfven normalization must be finite and positive')
        return
      end if
         IF (lscreen_trp)        write (6,1002) WALF
 1002   format  (/,20x,'AFVEN FREQUENCY SQUARED x MU_0 x MASS DENSITY
     &  = ',        1p1e15.6)
!       WALF  = tpi * tpi * fbsq(lmnb0,NI)/ (FR(lmnb0,NI)*FR(lmnb0,NI))
        if (allocated(FBSQ)) deallocate (FBSQ)
        if (allocated(FR)) deallocate (FR)
        end subroutine mtaskb
C--------0---------0---------0---------0---------0---------0---------0-C
C /17.04.88/ UHS        LAST MODIFIED /14.06.16/ UHS: STABIN  DATA D
C-----------------------------------------------------------------------
C
      subroutine STABIN
C
      use tpr_param
      use physeq
      use triggs
      use compam
C
C.. Implicits ..
      implicit none
C
C.. Local Scalars ..
      integer JK,LC,lr,LS,mxdif,nxdif,nxdifr
      integer ierr_msns,ierr_ql,ierr_tss
C
C.. Intrinsic Functions ..
      intrinsic ATAN, SIN, cos, mod, HUGE
!      include 'common_compam.inc'
!      include 'tprcom.inc'
C
C ... Executable Statements ...
C
C
C-----------------------------------------------------------------------
C
C     READ TABLE OF STAB-COEFF AND PRESET MS AND NS
C
C-----------------------------------------------------------------------
C
C     PI = 3.1415926535898  D0
      PI = 4. * ATAN(1.)
      TPI = 2 * PI
      PARITY = PARFAC * PI
      cospar = cos(2.*parity)
      cospr2 = 2. * cospar
      read (iunit_in,998,err=9000,end=9000) MODELK
 998  format (/,71x,i6)
C
      read (iunit_in,998,err=9000,end=9000) nsta
      if (nsta .le. 0) then
        write (iunit_16,*) 'TERPSICHORE INPUT: NSTA=',nsta,
     &       ' must be positive'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: NSTA=',nsta,
     &       ' must be positive'
        call tpr_input_error('invalid NSTA')
        return
      end if
      if (mms .lt. 0 .or. mms .gt. LFRZ_STAB_MMAX) then
        write (iunit_16,*) 'TERPSICHORE INPUT: MMS=',mms,
     &       ' must be in [0,',LFRZ_STAB_MMAX,']'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: MMS=',mms,
     &       ' must be in [0,',LFRZ_STAB_MMAX,']'
        call tpr_input_error('invalid stability mode bound')
        return
      end if
      if (nsmin .gt. nsmax) then
        write (iunit_16,*) 'TERPSICHORE INPUT: NSMIN=',nsmin,
     &       ' exceeds NSMAX=',nsmax
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: NSMIN=',nsmin,
     &       ' exceeds NSMAX=',nsmax
        call tpr_input_error('invalid stability mode range')
        return
      end if
      if (nsmin .lt. -nmaxdf .or. nsmax .gt. nmaxdf) then
        write (iunit_16,*) 'TERPSICHORE INPUT: stability N range',
     &       nsmin,nsmax,' exceeds +/-NMAXDF=',nmaxdf
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: stability N range',
     &       nsmin,nsmax,' exceeds +/-NMAXDF=',nmaxdf
        end if
        call tpr_input_error('stability N range exceeds table bounds')
        return
      end if
 999  format (///)
      read (iunit_in,999,err=9000,end=9000)
 1001 format (
     &'1'//1x,
     &'####### TERPSICHORE ########  STABIN  ####### TERPSICHORE ####',
     &'##'
     &,//4x,'NSTA',5x,'MMS',3x,'NSMIN',3x,'NSMAX',3x,'MODEL',//1x,5i8
     &,//4x,'TABLE OF R AND Z COEFFICIENTS FOR STABILITY',/)
      write (iunit_16,1001) NSTA, MMS, NSMIN, NSMAX, MODELK
      IF (lscreen_trp) write (6,1001) NSTA, MMS, NSMIN, NSMAX, MODELK
 1002 format (3x,'M=  0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 ...N',/)
C
C     READ MATRIX, CONTAINING THE WANTED MODE NUMBERS FOR R AND Z
C     IF (LFRZ(M,N) = 1, LMNS   = LMNS  +1, M/N(LMNS) = M/N
C
      write (iunit_16,1002)
      IF (lscreen_trp) write (6,1002)
C
      do N = NSMIN,NSMAX
C
 1003   format (5x,56i2)
C
        read (iunit_in,1003,err=9000,end=9000)
     &     (LFRZ(M,N), M = 0,LFRZ_STAB_MMAX)
 1004   format (6x,56i2,i3)
        write (iunit_16,1004) (LFRZ(M,N), M = 0,LFRZ_STAB_MMAX), N
        IF (lscreen_trp) write (6,1004)
     &       (LFRZ(M,N), M = 0,LFRZ_STAB_MMAX), N
      end do
 1005 format (//,2i7,1p2e12.3,2i7)
C
      read (iunit_in,1005,err=9000,end=9000)
     &     NEV, NITMAX, AL0, EPSPAM, IGREEN, MPINIT
 1006 format (
     &/,4x,'NEV NITMAX',9x,'AL0',6x,'EPSPAM IGREEN MPINIT'/,2i7,1p2e12.3
     &,2i7)
      IF (lscreen_trp) write (6,1006) NEV, NITMAX, AL0, EPSPAM, IGREEN,
     & MPINIT
      write (iunit_16,1006) NEV, NITMAX, AL0, EPSPAM, IGREEN, MPINIT
      if (NEV .ne. 1) then
        write (iunit_16,*) 'TERPSICHORE INPUT: NEV=',NEV,
     &       ' unsupported; the solver has no deflation, so every',
     &       ' extra pass republishes the same eigenpair'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: NEV=',NEV,
     &       ' unsupported; the solver has no deflation, so every',
     &       ' extra pass republishes the same eigenpair'
        call tpr_input_error('invalid NEV')
        return
      end if
      if (NITMAX .lt. 2) then
        write (iunit_16,*) 'TERPSICHORE INPUT: NITMAX=',NITMAX,
     &       ' must be at least 2; NITMAX=1 selects CONTROL',
     &       ' which publishes no eigenpair'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: NITMAX=',
     &       NITMAX,
     &       ' must be at least 2; NITMAX=1 selects CONTROL',
     &       ' which publishes no eigenpair'
        call tpr_input_error('invalid NITMAX')
        return
      end if
      if (.not. (EPSPAM .gt. 0.0 .and.
     &           EPSPAM .le. HUGE(EPSPAM))) then
        write (iunit_16,*) 'TERPSICHORE INPUT: EPSPAM=',EPSPAM,
     &       ' must be finite and positive'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT: EPSPAM=',
     &       EPSPAM,' must be finite and positive'
        call tpr_input_error('invalid EPSPAM')
        return
      end if
      if (ivac .eq. 0 .and. IGREEN .ne. 0) then
        write (iunit_16,*) 'TERPSICHORE INPUT: IGREEN=',IGREEN,
     &       ' unsupported at IVAC=0; only IGREEN=0 is implemented',
     &       ' (IGREEN is ignored when IVAC /= 0)'
        if (lscreen_trp) then
          write (6,*) 'TERPSICHORE INPUT: IGREEN=',IGREEN,
     &       ' unsupported at IVAC=0; only IGREEN=0 is implemented',
     &       ' (IGREEN is ignored when IVAC /= 0)'
        end if
        call tpr_input_error('Green vacuum operator is unavailable')
        return
      end if
!
      if (MODELK == 4) then
      IF (lscreen_trp) write (6,1016) MODELK
      write (iunit_16,1016) MODELK
      else if (MODELK ==3) then
      IF (lscreen_trp) write (6,1007) MODELK
      else if (MODELK == 2) then
      IF (lscreen_trp) write (6,1008) MODELK
      else if (MODELK ==1) then
      IF (lscreen_trp) write (6,1009) MODELK
      else if (MODELK == 0) then
      IF (lscreen_trp) write (6,1010) MODELK
      else
      IF (lscreen_trp) write (6,1015) MODELK
      write (iunit_16,1015) MODELK
      call tpr_input_error('invalid MODELK')
      return
      end if
 1007 format(/,4x,'FULLY INTERACTING FLUID KRUSKAL-OBERMAN MODEL
     & WITH PHYSICAL KINETIC ENERGY: modelk = ',i2)
 1008 format(/,4x,'NON-INTERACTING ENERGETIC PARTICLE MODEL
     & WITH PHYSICAL KINETIC ENERGY: modelk = ',i2)
 1009 format(/,4x,'FULLY INTERACTING FLUID KRUSKAL-OBERMAN MODEL
     & WITH REDUCED KINETIC ENERGY: modelk = ',i2)
 1010 format(/,4x,'NON-INTERACTING ENERGETIC PARTICLE MODEL
     & WITH REDUCED KINETIC ENERGY: modelk = ',i2)
 1015 format(/////,4x,'MODELK CHOSEN INCORRECTLY IN INPUT FILE:
     & SHOULD BE 0, 1, 2, 3 OR 4 INSTEAD OF : modelk = ',i2)
 1016 format(/////,4x,'NI GAMMA=0 PARALLEL-ENRICHED PHYSICAL QUOTIENT',
     & ' KINETIC ENERGY: modelk = ',i2)
C
      if (mod(nper,nsta) .ne. 0) then
 991    format (
     &  'INSTABILITY STRUCTURE PERIODICITY VIOLATED: CHANGE nsta')
        IF (lscreen_trp) write (6,991)
        write (iunit_16,991)
        call tpr_input_error('NSTA violates field periodicity')
        return
      end if
      do N = NSMIN,NSMAX
        do M = 0,MMS
C
C.. COMPUTE NUMBER OF STABILITY MODES FROM INPUT TABLE
C        WRITE(16,*)M,N,LMNS,LFRZ(M,N)
          if (LFRZ(M,N) .ne. 0) then
            LMNS = LMNS + 1
          end if
        end do
      end do
      if (LMNS .le. 0) then
        write (iunit_16,*)
     &       'TERPSICHORE INPUT: stability mode table is empty'
        if (lscreen_trp) write (6,*)
     &       'TERPSICHORE INPUT: stability mode table is empty'
        call tpr_input_error('stability mode table is empty')
        return
      end if
       allocate (MS(LMNS),NS(LMNS),stat=ierr_msns)
       if (ierr_msns .ne. 0) call tpr_allocation_failure(
     &     'STABIN STABILITY MODE TABLE',ierr_msns)
      LMNS = 0
C
      do N = NSMIN,NSMAX
        do M = 0,MMS
C
C        WRITE(16,*)M,N,LMNS,LFRZ(M,N)
          if (LFRZ(M,N) .ne. 0) then
            LMNS = LMNS + 1
C        WRITE(6,*)M,N,LMNS,LFRZ(M,N)
C        WRITE(16,*)M,N,LMNS,LFRZ(M,N)
            MS(LMNS) = M + MPINIT
            NS(LMNS) = N * nper / nsta
          end if
        end do
      end do
C
      allocate (QL(LMNS),stat=ierr_ql)
      if (ierr_ql .ne. 0) call tpr_allocation_failure(
     &     'STABIN QL',ierr_ql)
      do LC = 1,LMNS
        QL(LC) = 0.
        if (MS(LC) .eq. 1) then
          QL(LC) = QN
        end if
      end do
C
!      do m = -55,263
!        do n = -42,42
      do m = -mmaxdf,mmaxdf
         do n = -nmaxdf,nmaxdf
          lsx(m,n,0) = 0
          lsx(m,n,1) = 0
          lfx(m,n) = 0
        end do
      end do
      lss = 0
      do lc = 1,lmns
        do lr = 1,lmns
          mxdif = ms(lc) - ms(lr)
          nxdif = ns(lc) - ns(lr)
          if (mod(nxdif,nper) .eq. 0) then
            nxdifr = nxdif / nper
            if (mxdif .lt. -mmaxdf .or. mxdif .gt. mmaxdf .or.
     &          nxdifr .lt. -nmaxdf .or. nxdifr .gt. nmaxdf) then
              write (iunit_16,*) 'TERPSICHORE ERROR: stability diff ',
     &            mxdif,nxdifr,' exceeds LFX bounds'
              if (lscreen_trp) then
                write (6,*) 'TERPSICHORE ERROR: stability diff ',
     &              mxdif,nxdifr,' exceeds LFX bounds'
              end if
              call tpr_input_error('stability diff out of bounds')
              return
            end if
            if (lfx(mxdif,nxdifr) .le. 0) then
              if (lss .ge. lssd) then
                write (iunit_16,1028) lssd,lss+1
                if (lscreen_trp) write (6,1028) lssd,lss+1
                call tpr_input_error('stability table undersized')
                return
              end if
              lfx(mxdif,nxdifr) = 1
              lss = lss + 1
              msx(lss) = mxdif
              nsx(lss) = nxdif
              lsx(mxdif,nxdifr,0) = lss
            end if
          end if
        end do
      end do
      do lc = 1,lmns
        do lr = 1,lmns
          mxdif = ms(lc) + ms(lr)
          nxdif = ns(lc) + ns(lr)
          if (mod(nxdif,nper) .eq. 0) then
            nxdifr = nxdif / nper
            if (mxdif .lt. -mmaxdf .or. mxdif .gt. mmaxdf .or.
     &          nxdifr .lt. -nmaxdf .or. nxdifr .gt. nmaxdf) then
              write (iunit_16,*) 'TERPSICHORE ERROR: stability sum ',
     &            mxdif,nxdifr,' exceeds LFX bounds'
              if (lscreen_trp) then
                write (6,*) 'TERPSICHORE ERROR: stability sum ',
     &              mxdif,nxdifr,' exceeds LFX bounds'
              end if
              call tpr_input_error('stability sum out of bounds')
              return
            end if
            if (lfx(mxdif,nxdifr) .le. 0) then
              if (lss .ge. lssd) then
                write (iunit_16,1028) lssd,lss+1
                if (lscreen_trp) write (6,1028) lssd,lss+1
                call tpr_input_error('stability table undersized')
                return
              end if
              lfx(mxdif,nxdifr) = 1
              lss = lss + 1
              msx(lss) = mxdif
              nsx(lss) = nxdif
              lsx(mxdif,nxdifr,0) = lss
            end if
          end if
        end do
      end do
      allocate (TSS(1,1),stat=ierr_tss)
      if (ierr_tss .ne. 0) call tpr_allocation_failure(
     &     'STABIN TSS',ierr_tss)
      TSS(1,1) = 0.0
C     Keep MSX and NSX allocated for MTASKA_ASSEMBLE separable Fourier
C     analysis; MTASKA and TPRDEALLOC release them cleanly.
      if (allocated(pol)) deallocate (pol)
      if (allocated(tor)) deallocate (tor)
      if (allocated(LFX)) deallocate (LFX)
 1012 format (/,'Number of Modes in the Stability Table: LMNS=',i6,
     &     '   LSS=',i6)
C
      IF (lscreen_trp) write (6,1012) lmns, lss
      write (iunit_16,1012) lmns, lss
 1028 format(' PARAMETER LSSD = ',i6,' IS TOO SMALL; MODIFY IT TO: ',i6)
 1029 format(' PARAMETER MLMNS = ',i6,' MUST BE EQUAL TO: ',i6)
!      if (lmns /= mlmns) then
!         IF (lscreen_trp)       write (6,1029)mlmns,lmns
!      stop
!      end if
      return
C--sh-000831      RETURN
C
 9000 call tpr_input_error(
     &     'malformed or truncated stability input deck')
      return
      end subroutine stabin
CDIRD NOLIST
C----------------------------------------------------------------------C
C  22.07.88          LAST MODIFICATION 14.06.16   SPH:  MTASKA DATA A
C----------------------------------------------------------------------C
C
      subroutine MTASKA
C
      use tpr_param
      use physeq
      use radfct
      use triggs
      use paprpl
      use boomet
      use boorsp
      use bderiv
      use stamat
      use auxsta
      use cotska
      use staxtr
C
C.. Implicits ..
      implicit none
C
C----------------------------------------------------------------------C
C     MULTITASK THE COMPUTATION OF THE FOURIER INTEGRALS
C-----------------------------------------------------------------------
C
C.. External Calls ..
      external MTASKA_ASSEMBLE, TPRALLOC_A
C
C ... Executable Statements ...
C
C     A REJECTED DECK MUST NOT REACH THE MATRIX BUILD: STABIN NOW
C     RETURNS ON A BAD STABILITY RECORD INSTEAD OF TERMINATING, SO THE
C     HOST'S SEQUENCE RUNS THROUGH TO ITS CHECKPOINT.
      if (lrun_error) return
C
C     TPRALLOC_A: THE STABILITY MATRICES, SIZED BY LMNS, WHICH STABIN
C     DERIVES FROM THE STABILITY TABLE.  IT IS CALLED HERE, NOT IN THE
C     CALLER, EXACTLY AS MTASKS_AP CALLS TPRALLOC_S.
      call TPRALLOC_A
C
      call MTASKA_ASSEMBLE(ni,ivac,nj,nk,njk,lmns,lss,nper,mmaxdf,
     &            nmaxdf,llhspr,lrhspr,igreen,modelk,tpi,dtdp,cospar,
     &            cospr2,s,ftp,fpp,ftpp,fppp,ci,cj,cip,cjp,pp,ql,ms,ns,
     &            msx,nsx,lsx,bjac,bjacs,gssu,sigbs,gparp,gperp,sigmab,
     &            taub,pphotj,parjp,parkur,gssl,gstl,gspl,gttl,gtpl,
     &            gppl,b,c,d,e,g,bl,bu,bb,bc,bd,be,bg,c7,c8,c10)
C
      if (allocated(C0)) deallocate (C0)
      if (allocated(C1)) deallocate (C1)
      if (allocated(C2)) deallocate (C2)
      if (allocated(C3)) deallocate (C3)
      if (allocated(C4)) deallocate (C4)
      if (allocated(C5)) deallocate (C5)
      if (allocated(C6)) deallocate (C6)
      if (allocated(C9)) deallocate (C9)
      if (allocated(C11)) deallocate (C11)
      if (allocated(CNA)) deallocate (CNA)
      if (allocated(CNB)) deallocate (CNB)
      if (allocated(BBU)) deallocate (BBU)
      if (allocated(BBL)) deallocate (BBL)
      if (allocated(gtpl)) deallocate (gtpl)
      if (allocated(gppl)) deallocate (gppl)
      if (allocated(gspl)) deallocate (gspl)
      if (allocated(gssu)) deallocate (gssu)
      if (allocated(tss)) deallocate (tss)
      if (allocated(tsc)) deallocate (tsc)
      if (allocated(PPHOTJ)) deallocate (PPHOTJ)
      if (allocated(LSX)) deallocate (LSX)
      if (allocated(MSX)) deallocate (MSX)
      if (allocated(NSX)) deallocate (NSX)
      end subroutine mtaska
C----------------------------------------------------------------------C
C  18.08.88          LAST MODIFICATION 21.02.12     UHS:  ENERGY DATA D
C----------------------------------------------------------------------C
C
      subroutine ENERGY(NI,IVAC,LMNS,S,XI,ETA,BU,BL,CC,DI,EI,GI,
     &                  BB,BC,BD,BE,BG,WPSI,OMEGA2,WP,WK,WALF,LRHSPR,
     &                  FTP,FPP,GLM,MD,ND,ND1,MDY,growth)
C
C----------------------------------------------------------------------C
C     RECONSTRUCTION OF COMPONENTS OF THE POTENTIAL AND KINETIC ENERGY.
C----------------------------------------------------------------------C
C
C.. Implicits ..
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      USE tpr_param, ONLY: iunit_16, lscreen_trp, tpr_print_matrix,
     &                     tpr_input_error, tpr_allocation_failure
      implicit none
C
C
C.. Formal Arguments
      integer :: ni, ivac, lmns, lrhspr, MD, ND, ND1, MDY
      real, intent(out) :: growth
      real :: OMEGA2,WK,WP, WALF
      real, dimension(0:ND) :: s
      real, dimension(ND) :: wpsi
      real, dimension(lmns,0:ND) :: xi
      real, dimension(lmns,ND) :: eta
      real, dimension(ni,4) :: glm
      real, dimension(ni+1) :: ftp,fpp
      real, dimension(MD,MD,ND)     :: BL, BU, CC
      real, dimension(MD,MD,0:NI)   :: BB
      real, dimension(MD,MD,NI)     :: BC
      real, dimension(MD,MDY,ND)    :: EI
      real, dimension(MDY,MD,ND)    :: GI
      real, dimension(MDY,MDY,ND)   :: DI
      real, dimension(MD,MDY,NI)    :: BE
      real, dimension(MDY,MD,NI)    :: BG
      real, dimension(MDY,MDY,NI)   :: BD
C.. Local Scalars ..
      integer :: I,LC,LR,m2,istat
      real :: dsvar,gmer,gmerc,gmerni,gmecni,qedge,qsurf,sgn,wpi,wki
C.. Local Arrays ..
      real, allocatable :: tmp(:), tmpy(:), dx(:), sblk(:,:)
      real :: tblk(2,2), zblk(2,2)
C.. External Calls ..
      external tpr_dgemv
C
C.. Intrinsic Functions ..
      intrinsic abs, min, sign, sqrt
C
C ... Executable Statements ...
C
      allocate (tmp(lmns),tmpy(lmns),dx(lmns),sblk(lmns,lmns),
     &          stat=istat)
      if (istat .ne. 0) call tpr_allocation_failure(
     &     'ENERGY WORK',istat)
      WP = 0.0
      WK = 0.0
C
      do I = 1,NI+ivac
        dsvar = ni * (s(i)-s(i-1))
        wpi = 0.0
        do LC = 1,LMNS
          dx(LC) = XI(LC,I) - XI(LC,I-1)
        end do
        do LR = 1,LMNS
          do LC = 1,LMNS
            sblk(LC,LR) = BU(LC,LR,I) + BL(LC,LR,I) +
     &                    CC(LC,LR,I) + CC(LR,LC,I)
          end do
        end do
        call tpr_dgemv('N',lmns,lmns,1.0,sblk,lmns,XI(1,I-1),1,
     &                 0.0,tmp,1)
        do LC = 1,LMNS
          wpi = wpi + XI(LC,I-1)*tmp(LC)
        end do
        do LR = 1,LMNS
          do LC = 1,LMNS
            sblk(LC,LR) = BL(LC,LR,I) + CC(LC,LR,I)
          end do
        end do
        call tpr_dgemv('N',lmns,lmns,1.0,sblk,lmns,dx,1,0.0,tmp,1)
        do LC = 1,LMNS
          wpi = wpi + 2.0*XI(LC,I-1)*tmp(LC)
        end do
        call tpr_dgemv('N',lmns,lmns,1.0,BL(1,1,I),MD,dx,1,0.0,tmp,1)
        do LC = 1,LMNS
          wpi = wpi + dx(LC)*tmp(LC)
        end do
        do LR = 1,LMNS
          do LC = 1,LMNS
            sblk(LC,LR) = EI(LR,LC,I) + GI(LC,LR,I)
          end do
        end do
        call tpr_dgemv('N',lmns,lmns,1.0,sblk,lmns,XI(1,I-1),1,
     &                 0.0,tmpy,1)
        do LC = 1,LMNS
          wpi = wpi + 2.0*ETA(LC,I)*tmpy(LC)
        end do
        call tpr_dgemv('N',lmns,lmns,1.0,GI(1,1,I),MDY,dx,1,0.0,tmpy,1)
        do LC = 1,LMNS
          wpi = wpi + 2.0*ETA(LC,I)*tmpy(LC)
        end do
        call tpr_dgemv('N',lmns,lmns,1.0,DI(1,1,I),MDY,ETA(1,I),1,
     &                 0.0,tmpy,1)
        do LC = 1,LMNS
          wpi = wpi + ETA(LC,I)*tmpy(LC)
        end do
C
        if (I .le. NI) then
          wki = 0.0
          call tpr_dgemv('N',lmns,lmns,1.0,BB(1,1,I),MD,XI(1,I),1,
     &                   0.0,tmp,1)
          do LC = 1,LMNS
            wki = wki + XI(LC,I)*tmp(LC)
          end do
          call tpr_dgemv('N',lmns,lmns,1.0,BD(1,1,I),MDY,ETA(1,I),1,
     &                   0.0,tmpy,1)
          do LC = 1,LMNS
            wki = wki + ETA(LC,I)*tmpy(LC)
          end do
          call tpr_dgemv('N',lmns,lmns,1.0,BC(1,1,I),MD,XI(1,I),1,
     &                   0.0,tmp,1)
          do LC = 1,LMNS
            wki = wki + 2.0*XI(LC,I-1)*tmp(LC)
          end do
          call tpr_dgemv('N',lmns,lmns,1.0,BE(1,1,I),MD,ETA(1,I),1,
     &                   0.0,tmp,1)
          do LC = 1,LMNS
            wki = wki + 2.0*XI(LC,I-1)*tmp(LC)
          end do
          call tpr_dgemv('N',lmns,lmns,1.0,BG(1,1,I),MDY,XI(1,I),1,
     &                   0.0,tmpy,1)
          do LC = 1,LMNS
            wki = wki + 2.0*ETA(LC,I)*tmpy(LC)
          end do
          WK = WK + wki
        end if
C
        WPSI(I) = wpi / dsvar
        WP = WP + WPSI(I)*dsvar
      end do
      deallocate (tmp,tmpy,dx,sblk)
C
      if (.not.ieee_is_finite(WP) .or.
     &    .not.ieee_is_finite(WK) .or. WK <= 0. .or.
     &    .not.ieee_is_finite(WALF) .or. WALF <= 0.) then
        call tpr_input_error(
     &       'energy and normalization must be finite with WK,WALF>0')
        return
      end if
      OMEGA2 = WP / WK
      sgn = sign(1.,omega2)
      growth = -sgn*sqrt(abs(omega2)/WALF)
      if (.not.ieee_is_finite(OMEGA2) .or.
     &    .not.ieee_is_finite(growth)) then
        call tpr_input_error(
     &       'eigenvalue and growth rate must be finite')
        return
      end if
      if (LRHSPR .eq. 9) then
        m2 = min(2, lmns)
        zblk = 0.0
        do I = 1,NI+ivac
 1000     format (/'  LHSMAT1: AI,CC,DI,EI,FI,GI,HI,BL,BU'/)
          write (iunit_16,1000)
 1002     format (/)
          write (iunit_16,1002)
C
          do LR = 1,m2
            do LC = 1,m2
              tblk(LC,LR) = Cc(LR,LC,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i4')
          call tpr_print_matrix(Cc(:,:,i),i,'i4')
          call tpr_print_matrix(Di(:,:,i),i,'i4')
          call tpr_print_matrix(Ei(:,:,i),i,'i4')
          do LR = 1,m2
            do LC = 1,m2
              tblk(LC,LR) = Ei(LR,LC,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i4')
          call tpr_print_matrix(Gi(:,:,i),i,'i4')
          do LR = 1,m2
            do LC = 1,m2
              tblk(LC,LR) = Gi(LR,LC,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i4')
          call tpr_print_matrix(BL(:,:,i),i,'i4')
          call tpr_print_matrix(BU(:,:,i),i,'i4')
 1003     format (/'  RHSMAT1: BB,BA,BC,BD,BE,BF,BG,BH'/)
          write (iunit_16,1003)
C
          if (I .le. NI) then
            call tpr_print_matrix(BB(:,:,i),i,'i4')
            do LR = 1,m2
              do LC = 1,m2
                tblk(LC,LR) = BC(LR,LC,i)
              end do
            end do
            call tpr_print_matrix(tblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(BC(:,:,i),i,'i4')
            call tpr_print_matrix(BD(:,:,i),i,'i4')
            call tpr_print_matrix(BE(:,:,i),i,'i4')
            do LR = 1,m2
              do LC = 1,m2
                tblk(LC,LR) = BE(LR,LC,i)
              end do
            end do
            call tpr_print_matrix(tblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(BG(:,:,i),i,'i4')
            do LR = 1,m2
              do LC = 1,m2
                tblk(LC,LR) = BG(LR,LC,i)
              end do
            end do
            call tpr_print_matrix(tblk(1:m2,1:m2),i,'i4')
          else
            call tpr_print_matrix(zblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(zblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(zblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(zblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(zblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(zblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(zblk(1:m2,1:m2),i,'i4')
            call tpr_print_matrix(zblk(1:m2,1:m2),i,'i4')
          end if
          write (iunit_16,1002)
        end do
      end if
 889  format (2x,'I',8x,'Q(SI)',8x,'DELTAW(SI)',3x,'MERCIER CRITERION'/)
 891  format (36x,'KO-standard',1x,'KO-lambda',2x,'NON-INTER_st',1x,
     &        'NON-INTER_lamba'/)
C     WRITE (6,880)
C     WRITE(16,880)
C 880 FORMAT(2X,"I",3X,"L",3X,"ML",2X,"NL",3X,"K",3X,"MK",2X,"NK",3X,
C    >"DELTAW(L,K,I)"/)
C     DO 800  I = 1,NI
C     DO 800 LC = 1,LMNS
C     DO 800 LR = LC,LMNS
C      WRITE (6,888) I,LC,MS(LC),NS(LC),LR,MS(LR),NS(LR),WLK(LC,LR,I)
C 800 WRITE(16,888) I,LC,MS(LC),NS(LC),LR,MS(LR),NS(LR),WLK(LC,LR,I)
C 888 FORMAT (I3,I4,I5,I4,I4,I5,I4,1PE16.8)
C
      IF (lscreen_trp) write (6,889)
      write (iunit_16,889)
      IF (lscreen_trp) write (6,891)
      write (iunit_16,891)
      qedge = 1.5*ftp(ni)/fpp(ni) - 0.5*ftp(ni-1)/fpp(ni-1)
      do I = 1,NI+ivac
        qsurf = qedge
        gmerc = 0.
        gmer = 0.
        gmecni = 0.
        gmerni = 0.
        if (i .le. ni) then
          qsurf = ftp(i) / fpp(i)
          gmerc = glm(i,1)
          gmer = -glm(i,2)
          gmecni = glm(i,3)
          gmerni = -glm(i,4)
        end if
 890    format (i4,1p2e16.8,1p4e12.4)
        IF (lscreen_trp) write (6,890) I, qsurf, WPSI(I), gmerc, gmer,
     &                                 gmecni, gmerni
        write (iunit_16,890) I, qsurf, WPSI(I), gmerc,gmer,gmecni,gmerni
      end do
      end subroutine energy
C----------------------------------------------------------------------C
C  08.08.88       LAST MODIFICATION 14.06.16        UHS:  PARVEC DATA A
C----------------------------------------------------------------------C
C
      subroutine PARVEC(ni,nvi,lmns,nsta,mms,nsmin,nsmax,mmaxdf,nmaxdf,
     &        mpinit,lfrz,ms,ns,lefcpl,nper,nj,nk,njk,lmnb,mb,nb,omega2,
     &        xplo,pth,aiota,wpsi,am,pvp,pvpi,ftp,ql,xi,eta,rmu,c7,c8,
     &        c10,parity,s,fpp,cj,ci,pp,r,z,phv,rs,zs,rt,zt,rp,zp,bjac,
     &        sigbs,bjacs,gparp,gperp,sigmab,taub,parkur,parjp,curfac,
     &        gssl,gstl,gttl,fbjac,ftpp,fppp,cip,cjp,WP,WK,modelk)
C
C.. Implicits ..
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      USE tpr_param, ONLY: LFRZ_MMAX, LFRZ_STAB_MMAX, iunit_16,
     &                     iunit_22, iunit_23, lscreen_trp,
     &                     tpr_output_ok, tpr_input_error
      use iso_fortran_env, only: int64
      implicit none
C
C----------------------------------------------------------------------C
C     RECONSTRUCTION OF THE FOURIER AMPLITUDES OF THE PERTURBATION
C     ALONG THE EQUILIBRIUM MAGNETIC FIELD LINES IN BOOZER COORDINATES.
C----------------------------------------------------------------------C
C
C.. Formal Arguments
      integer :: ni,nvi,lmnb,lmns,nsta,mms,nsmin,nsmax,lefcpl,nper,nj,nk
     &           ,njk, mmaxdf, nmaxdf, mpinit, modelk
      integer, dimension(lmnb) :: mb,nb
      integer, dimension(lmns) :: ms,ns
!      integer, dimension(0:36,-36:36) :: lfrz
!      integer, dimension(0:55,-42:42) :: lfrz
      integer, dimension(0:LFRZ_MMAX,-nmaxdf:nmaxdf) :: lfrz
!     integer, dimension(0:mmaxdf/2,-nmaxdf:nmaxdf) :: lfrz
      real :: omega2,xplo,parity,WP,WK,curfac
      real, dimension(0:nvi) :: s
      real, dimension(nvi) :: wpsi
      real, dimension(ni) :: pth,aiota,am,pvp,pvpi,cj,ci,pp,cip,cjp
      real, dimension(ni+1) :: ftp,fpp,ftpp,fppp
      real, dimension(lmns) :: ql
      real, dimension(lmns,0:nvi) :: xi
      real, dimension(lmns,nvi) :: eta,rmu
      real, dimension(njk,0:nvi) :: gssl,gstl,gttl,bjac
      real, dimension(njk,0:ni) :: r,z,sigbs,bjacs
      real, dimension(njk,ni) :: phv  ,rs   ,zs    ,rt  ,zt    ,rp,zp
     &                          ,gparp,gperp,sigmab,taub,parkur,parjp
      real, dimension(lmnb,0:ni) :: fbjac
      real :: c7(*),c8(*),c10(*)
C
C.. Local Scalars ..
      integer I,LC,LR,mstab,m,n,write_status
      integer(int64) :: record_length, c_off, c_idx
      real CMN,ETAMAX,SI,T2DS,XIMAX,C7P,AXREG,ETREG
C
C.. Intrinsic Functions ..
      intrinsic ABS, MAX, MERGE, SQRT
!      include 'tprcom.inc'
C
C ... Executable Statements ...
C
C
C     RMU IS THE PARALLEL DISPLACEMENT AMPLITUDE, RECONSTRUCTED FROM
C     THE PLASMA COEFFICIENTS C7/C8/C10, WHICH ONLY EXIST ON THE PLASMA
C     COLUMN I = 1 ... NI.  THE VACUUM EXTENSION I = NI+1 ... NVI OF ITS
C     LMNS x NVI EXTENT CARRIES NO FLUID DISPLACEMENT AND MODELK=1
C     SKIPS THE RECONSTRUCTION ALTOGETHER, YET THE RECORD BELOW WRITES
C     THE WHOLE ARRAY TO UNIT 23.  ZERO IT FIRST SO THE UNRECONSTRUCTED
C     RANGE IS THE ZERO IT PHYSICALLY IS, NOT ALLOCATOR RESIDUE.
      RMU = 0.
C
      if (MODELK.ne.1) then
      do I = 1,NI
C
        T2DS = 2. / (s(i)-s(i-1))
        SI = 0.5 * (s(i)+s(i-1))
        c_off = int(I-1,int64)*int(LMNS,int64)*int(LMNS,int64)
C
        do LC = 1,LMNS
          CMN = MS(LC)*FPP(I) - NS(LC)*FTP(I)
!          if (ABS(CMN) .le. 1.e-06) then
!            CMN = 1.e-06
!          end if
           CMN=MERGE(CMN,1.0e-12,ABS(CMN)>=1.0e-12)
          RMU(LC,I) = 0.
          do LR = 1,LMNS
            c_idx = c_off + int(LR-1,int64)*int(LMNS,int64)
     &            + int(LC,int64)
C     FOURIN FACTORS PP OUT OF C7 FOR NI MODELS 0/2.  KO MODEL 3
C     ALSO CONTAINS ANISOTROPIC GRADIENTS WITHOUT THAT FACTOR.
            C7P = C7(c_idx)
            if (MODELK == 3) then
              if (PP(I) == 0.) then
                call tpr_input_error(
     &            'zero pressure gradient in KO parallel displacement')
                return
              end if
              C7P = C7P / PP(I)
            end if
            RMU(LC,I) =
     &        RMU(LC,I) -
     &        0.5/SI**QL(LR)*
     &     ((C7P-(T2DS+QL(LR)/SI)*C8(c_idx))*XI(LR,I-1)+
     &      (C7P+(T2DS-QL(LR)/SI)*C8(c_idx))*XI(LR,I))
     &     +    MS(LC)*C10(c_idx)*ETA(LR,I)/FTP(I)
          end do
          RMU(LC,I) = RMU(LC,I) / CMN
        end do
      end do
      end if
C
      if (.not.all(ieee_is_finite(RMU))) then
        call tpr_input_error(
     &       'parallel displacement must be finite')
        return
      end if
 1002 format (2i3,1p1e13.5)
C
      write (iunit_22,1002) ni, lmns, omega2
 1004 format (1p5e15.8)
      write (iunit_22,1004) (pth(i), i = 1,ni)
      write (iunit_22,1004) (aiota(i), i = 1,ni)
      write (iunit_22,1004) (wpsi(i), i = 1,ni)
 1003 format (14i5)
      write (iunit_22,1003) (ms(lc), lc = 1,lmns), (ns(lc), lc = 1,lmns)
C
C     Reinitialise Stability Table of Modes.
!      do m = 0,36
      do m = 0,LFRZ_STAB_MMAX
        do n = nsmin,nsmax
          lfrz(m,n) = 0
        end do
      end do
C
      do LC = 1,LMNS
        XIMAX = -10000.
        ETAMAX = -10000.
        do I = 1,NI
          XIMAX = MAX(XIMAX,ABS(XI(LC,I)))
          ETAMAX = MAX(ETAMAX,ABS(ETA(LC,I)))
C      SI = (I - .5) * DS
          SI = 0.5 * (s(i)+s(i-1))
          AM(I) = 0.5 * (XI(LC,I)+XI(LC,I-1)) / SI**QL(LC)
C        AM(I) =  XI(LC,I)
          pvp(I) = ETA(LC,I)
          if (I.eq.1.and.MS(LC).eq.1.and.QL(LC).eq.0.5) then
C           ETA remains its midpoint value. The regular first-cell lift
C           couples its singular coordinate part to the radial motion.
            call TPR_AXIS_CELL(S(I),SI,FTP(1),XI(LC,I),
     &                         ETA(LC,I),AXREG,ETREG)
            AM(I) = sqrt(SI)*AXREG
            pvp(I) = ETREG/sqrt(SI)
          end if
          pvpi(I) = RMU(LC,I)
        end do
C
        if (LEFCPL.eq.1 .and. (XIMAX.gt.XPLO.or.ETAMAX.gt.XPLO)) then
          do m = 0,mms
            do n = nsmin,nsmax
              if (ms(lc).eq.m+mpinit .and. ns(lc).eq.n*nper/nsta) then
                lfrz(m,n) = 1
              end if
            end do
          end do
 1234     format (
     &    /,' PARVEC: LC, MS(LC), NS(LC), XIMAX,    ETAMAX',
     &    /,1i11,2i8,1p2e10.3)
C
          write (iunit_16,1234) LC, MS(LC), NS(LC), XIMAX, ETAMAX
          IF (lscreen_trp) write(6,1234)LC, MS(LC), NS(LC), XIMAX,ETAMAX
 1236     format (1p7e10.3)
Cplot      CALL RADPLO (NI,AM,' XI$',1,  0 )
Cplot      CALL RADPLO (NI,CI,'ETA$',1,  0 )
Cplot      CALL RADPLO (NI,VP,' MU$',1,  0 )
C     CALL RADPLO (NI-1,AM(2),' XI$',2)
C     CALL RADPLO (NI-1,CI(2),'ETA$',2)
C     CALL RADPLO (NI-1,VP(2),' MU$',2)
          write (iunit_16,1236) (xi(lc,i), i = 0,nvi)
          write (iunit_16,1236) (eta(lc,i), i = 1,nvi)
        end if
        write (iunit_22,1004) (am(i), i = 1,ni)
        write (iunit_22,1004) (pvp(i), i = 1,ni)
        write (iunit_22,1004) (pvpi(i), i = 1,ni)
      end do
C
      mstab = 0
      do m = 0,mms
        do n = nsmin,nsmax
          mstab = mstab + lfrz(m,n)
        end do
      end do
 1036 format (
     &/
     &'Modes in the Stability Table in which Xi,Eta Fourier Ampl',
     &'itude exceeds:'
     &,/25x,1p1e13.5,3x,i4,/)
      IF (lscreen_trp) write (6,1036) xplo, mstab
      do n = nsmin,nsmax
! 1037   format (5x,37i2,i3)
 1037   format (5x,56i2,i3)
!       write (6,1037) (lfrz(m,n), m = 0,36), n
        IF (lscreen_trp) write (6,1037)
     &       (lfrz(m,n), m = 0,LFRZ_STAB_MMAX), n
      end do
C
      inquire (iolength=record_length) ni, nj, nk, nsta, nper, lmns
      write (iunit_23,iostat=write_status) ni, nj, nk, nsta, nper, lmns
      if (.not.tpr_output_ok(write_status,record_length)) return
      inquire (iolength=record_length)
     & s, pth, fpp, ftp, cj, ci, pp, parity
      write (iunit_23,iostat=write_status)
     & s, pth, fpp, ftp, cj, ci, pp, parity
      if (.not.tpr_output_ok(write_status,record_length)) return
      inquire (iolength=record_length) ms, ns, ql, xi, eta, rmu
      write (iunit_23,iostat=write_status) ms, ns, ql, xi, eta, rmu
      if (.not.tpr_output_ok(write_status,record_length)) return
      inquire (iolength=record_length)
     & r, z, phv, rs, zs, rt, zt, rp, zp
      write (iunit_23,iostat=write_status)
     & r, z, phv, rs, zs, rt, zt, rp, zp
      if (.not.tpr_output_ok(write_status,record_length)) return
C
      inquire (iolength=record_length) bjac, sigbs, gssl, gstl, gttl
      write (iunit_23,iostat=write_status) bjac, sigbs, gssl, gstl, gttl
      if (.not.tpr_output_ok(write_status,record_length)) return
!
      inquire (iolength=record_length)
     & lmnb,mb,nb,fbjac,bjacs,ftpp,fppp,cip,cjp,WP,WK
      write (iunit_23,iostat=write_status)
     & lmnb,mb,nb,fbjac,bjacs,ftpp,fppp,cip,cjp,WP,WK
      if (.not.tpr_output_ok(write_status,record_length)) return
!
      inquire (iolength=record_length)
     & gparp ,gperp ,sigmab,taub ,parkur ,parjp ,curfac,
     &                 modelk
      write (iunit_23,iostat=write_status)
     & gparp ,gperp ,sigmab,taub ,parkur ,parjp ,curfac,
     &                 modelk
      if (.not.tpr_output_ok(write_status,record_length)) return
      end subroutine parvec
      subroutine TPR_AXIS_CELL(H,S,FTP0,XI1,ETA1,XREG,ETAREG)
C     M=1, QN=1/2 first-cell lift in native Boozer coordinates.
C     Return x/sqrt(s) and sqrt(s)*eta, finite even at s=0.
C     ETA1 is the original solver midpoint value, not the regular
C     remainder. Both assembled forms retain the same midpoint rule.
C     Frozen DSHAPE has constant FTP; other inputs need their axis FTP.
      implicit none
      real H,S,FTP0,XI1,ETA1,XREG,ETAREG,SH,LEAD,REMAINDER
      SH = 0.5*H
      XREG = XI1/H
      LEAD = 0.5*FTP0*XREG
      REMAINDER = ETA1-LEAD/sqrt(SH)
      ETAREG = LEAD+REMAINDER*S/sqrt(SH)
      end subroutine TPR_AXIS_CELL
CDIRD NOLIST
C-----------------------------------------------------------------------
C  /24.01.89/ UHS        LAST MODIFIED /26.07.04/    UHS FILTERM DATA D
C-----------------------------------------------------------------------
C
      subroutine FILTER(B,C,D,E,G,BL,BU,BI,CC,DI,EI,GI,MD,ND,ND1,MDY)
C
C     ACTUAL MATRICES FROM TERPSICHORE ARE USED FOR PAMERA
C     BECAUSE OF NEGATIVE JACOBIAN LHS-> - LHS !
C
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16, lscreen_trp
      implicit none
C
C.. Formal Arguments ..
      integer ND,MD,ND1,MDY
      real B(MD,MD,ND1) ,C(MD,MD,ND) ,D(MDY,MDY,ND),
     &     E(MD,MDY,ND) ,G(MDY,MD,ND),
     &     BL(MD,MD,ND) ,BU(MD,MD,ND),
     &     BI(MD,MD,ND1),CC(MD,MD,ND),DI(MDY,MDY,ND),
     &     EI(MD,MDY,ND),GI(MDY,MD,ND)
C
C.. Local Scalars ..
      integer I,J,K
C
C ... Executable Statements ...
C
 1000 format (
     &/2x,'*************  FILTER  ************************'//2x,
     &' MATRICES FROM TERPSICHORE ARE USED FOR PAMERA '//2x,
     &' A -> -A ETC BECAUSE OF SIGN(BJAC)             '//2x,
     &'*************  FILTER  ************************'/)
C
C
      IF (lscreen_trp) write (6,1000)
      write (iunit_16,1000)
      IF (lscreen_trp) write (6,*) MD, ND, ND, ND1
      write (iunit_16,*) MD, ND, ND, ND1
C
C     SAVE B,C,D,E,G -> BI,CC,DI,EI,GI FOR CALCULATION OF RAYLEIGH QU.
C     SWITCH SIGNS DUE TO NEGATIVE JACOBIAN
C
!$omp parallel do default(none) shared(ND1,MD,B,BI)
!$omp& private(I,J,K) schedule(static)
      do I = 1,ND1
        do K = 1,MD
          do J = 1,MD
            B(J,K,I) = -B(J,K,I)
            BI(J,K,I) = B(J,K,I)
          end do
        end do
      end do
!$omp end parallel do
C
!$omp parallel do default(none)
!$omp& shared(ND,MD,MDY,BL,BU,C,CC,D,DI,E,EI,G,GI)
!$omp& private(I,J,K) schedule(static)
      do I = 1,ND
        do K = 1,MD
          do J = 1,MD
            BL(J,K,I) = -BL(J,K,I)
            BU(J,K,I) = -BU(J,K,I)
            C(J,K,I) = -C(J,K,I)
            CC(J,K,I) = C(J,K,I)
          end do
        end do
        do K = 1,MDY
          do J = 1,MDY
            D(J,K,I) = -D(J,K,I)
            DI(J,K,I) = D(J,K,I)
          end do
        end do
        do K = 1,MDY
          do J = 1,MD
            E(J,K,I) = -E(J,K,I)
            EI(J,K,I) = E(J,K,I)
          end do
        end do
        do K = 1,MD
          do J = 1,MDY
            G(J,K,I) = -G(J,K,I)
            GI(J,K,I) = G(J,K,I)
          end do
        end do
      end do
!$omp end parallel do
C
      end subroutine filter
!
!      END BLOCK TPRGL0
