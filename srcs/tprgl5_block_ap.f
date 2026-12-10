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

!   BLOCK TPRGL5
!      CONTAINS
C----------------------------------------------------------------------C
C     FUSED PER-SURFACE ASSEMBLY: FOURIN + LHSMAT + RHSMAT
C     USES SEPARABLE FOURIER ANALYSIS (NO TSS/TSC) AND COMPRESSED
C     SYMMETRIC LHS/RHS STORAGE (NO A,F,H,BA,BF,BH,bBL,bBU,3D C0..C6).
C----------------------------------------------------------------------C
      subroutine MTASKA_ASSEMBLE(ni,ivac,nj,nk,njk,lmns,lss,nper,
     &                  mmaxdf,nmaxdf,llhspr,lrhspr,igreen,modelk,
     &                  tpi,dtdp,cospar,cospr2,s,ftp,fpp,ftpp,fppp,
     &                  ci,cj,cip,cjp,pp,ql,ms,ns,msx,nsx,lsx,
     &                  bjac,bjacs,gssu,sigbs,gparp,gperp,sigmab,taub,
     &                  pphotj,parjp,parkur,gssl,gstl,gspl,gttl,gtpl,
     &                  gppl,b,c,d,e,g,bl,bu,bb,bc,bd,be,bg,c7,c8,c10)
C
      use tpr_param, only: int64, iunit_16, tpr_mode_product,
     &                     tpr_print_matrix, tpr_allocation_failure
      implicit none
C
C.. Formal Arguments ..
      integer ni,ivac,nj,nk,njk,lmns,lss,nper,mmaxdf,nmaxdf,llhspr,
     &        lrhspr,igreen,modelk
      integer ms(lmns),ns(lmns),msx(*),nsx(*),
     &        lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
      real tpi,dtdp,cospar,cospr2
      real s(0:ni+ivac),ftp(ni+1),fpp(ni+1),ftpp(ni+1),fppp(ni+1),
     &     ci(ni),cj(ni),cip(ni),cjp(ni),pp(ni),ql(lmns)
      real bjac(njk,0:ni+ivac),bjacs(njk,0:ni),gssu(njk,0:ni+ivac),
     &     sigbs(njk,0:ni),gparp(njk,ni),gperp(njk,ni),sigmab(njk,ni),
     &     taub(njk,ni),pphotj(njk,ni),parjp(njk,ni),parkur(njk,ni),
     &     gssl(njk,0:ni+ivac),gstl(njk,0:ni+ivac),gspl(njk,0:ni+ivac),
     &     gttl(njk,0:ni+ivac),gtpl(njk,0:ni+ivac),gppl(njk,0:ni+ivac)
      real b(lmns,lmns,0:ni+ivac),c(lmns,lmns,ni+ivac),
     &     d(lmns,lmns,ni+ivac),e(lmns,lmns,ni+ivac),
     &     g(lmns,lmns,ni+ivac),bl(lmns,lmns,ni+ivac),
     &     bu(lmns,lmns,ni+ivac)
      real bb(lmns,lmns,0:ni),bc(lmns,lmns,ni),bd(lmns,lmns,ni),
     &     be(lmns,lmns,ni),bg(lmns,lmns,ni)
      real c7(*),c8(*),c10(*)
C
C.. Local Scalars ..
      integer i,jk,lc,lr,ld,lp,niv,m2,lss_a,nf_c,nf_s,istat
      integer(int64) :: off,idx
      real si,t0,t1,t2,t3,t4,t5,t7,t8,sqgbsq,t2ds,tdss,dsvar,dsvar_r,
     &     gbts,siic,siir,siis,pmn,rmn,cmn,dmn,sip,sim,tdsvac,tdsvsq,
     &     fppfpp,ftpfpp,ftpftp,atmp,ftmp,f1tmp,f2tmp,h1tmp,h2tmp,htmp,
     &     stmp,sigtau,gsplm,pgradt,a0v,a1v,a2v,a3v,a4v,a5v,a6v,a7v,
     &     a8v,a10v,a11v,c7sc,bs_geom,bsq_metric
C
C.. Shared & Per-Thread Local Arrays ..
      integer, allocatable :: ld_tab(:,:),lp_tab(:,:)
      real, allocatable :: c_dbg(:,:,:,:)
      real, allocatable :: fin_c(:,:),fin_s(:,:),fc_out(:,:),
     &                     fs_out(:,:),fc_dum(:,:),fs_dum(:,:),
     &                     cna_l(:,:),cnb_l(:,:),
     &                     c0l(:,:),c1l(:,:),c2l(:,:),c3l(:,:),
     &                     c4l(:,:),c5l(:,:),c6l(:,:),c7l(:,:),
     &                     c8l(:,:),c9l(:,:),c10l(:,:),c11l(:,:)
      real tblk(2,2)
C
C.. External Calls ..
      external tpr_fourier_anl_batch
C
C.. Intrinsic Functions ..
      intrinsic max, merge, min, mod
C
C ... Executable Statements ...
C
 1000 format (/,'   FOURIN',i5,/)
 1001 format (/'   LHSMAT:       A,C,D,E,F,G,H,BL,BU',/)
 1002 format (//)
 1003 format (/)
 1004 format (/'  RHSMAT1: BB,BA,BC,BD,BE,BF,BG,BH'/)
C
      write (iunit_16,1000) lmns
      niv = ni + ivac
      m2 = min(2, lmns)
      lss_a = max(1, lss)
C
C     Precompute (ld, lp) difference/sum mode lookup tables once.
      allocate (ld_tab(lmns,lmns),lp_tab(lmns,lmns),stat=istat)
      if (istat .ne. 0) call tpr_allocation_failure(
     &     'MTASKA_ASSEMBLE MODE TABLES',istat)
      do lr = 1,lmns
        do lc = 1,lmns
          if (mod(ns(lc)-ns(lr),nper) .eq. 0) then
            ld_tab(lc,lr) = lsx(ms(lc)-ms(lr),(ns(lc)-ns(lr))/nper,0)
          else
            ld_tab(lc,lr) = 0
          end if
          if (mod(ns(lc)+ns(lr),nper) .eq. 0) then
            lp_tab(lc,lr) = lsx(ms(lc)+ms(lr),(ns(lc)+ns(lr))/nper,0)
          else
            lp_tab(lc,lr) = 0
          end if
        end do
      end do
C
      if (llhspr .eq. 9) then
        allocate (c_dbg(2,2,10,niv),stat=istat)
        if (istat .ne. 0) call tpr_allocation_failure(
     &       'MTASKA_ASSEMBLE DEBUG BUFFERS',istat)
        c_dbg = 0.0
      end if
C
!$omp parallel default(none)
!$omp& shared(ni,ivac,niv,nj,nk,njk,lmns,lss,lss_a,nper,llhspr,
!$omp&        igreen,modelk,tpi,dtdp,cospar,cospr2,s,ftp,fpp,ftpp,
!$omp&        fppp,ci,cj,cip,cjp,pp,ql,ms,ns,msx,nsx,ld_tab,lp_tab,
!$omp&        bjac,bjacs,gssu,sigbs,gparp,gperp,sigmab,taub,pphotj,
!$omp&        parjp,parkur,gssl,gstl,gspl,gttl,gtpl,gppl,c,d,e,g,
!$omp&        bl,bu,bb,bc,bd,be,bg,c7,c8,c10,c_dbg,m2)
!$omp& private(i,jk,lc,lr,ld,lp,nf_c,nf_s,istat,off,idx,si,t0,t1,t2,
!$omp&         t3,t4,t5,t7,t8,sqgbsq,t2ds,tdss,dsvar,dsvar_r,gbts,
!$omp&         siic,siir,siis,pmn,rmn,cmn,dmn,sip,sim,tdsvac,tdsvsq,
!$omp&         fppfpp,ftpfpp,ftpftp,atmp,ftmp,f1tmp,f2tmp,h1tmp,
!$omp&         h2tmp,htmp,stmp,sigtau,gsplm,pgradt,a0v,a1v,a2v,a3v,
!$omp&         a4v,a5v,a6v,a7v,a8v,a10v,a11v,c7sc,bs_geom,bsq_metric,
!$omp&         fin_c,fin_s,
!$omp&         fc_out,fs_out,fc_dum,fs_dum,cna_l,cnb_l,c0l,c1l,c2l,
!$omp&         c3l,c4l,c5l,c6l,c7l,c8l,c9l,c10l,c11l)
      allocate (fin_c(njk,8),fin_s(njk,3),fc_out(lss_a,8),
     &          fs_out(lss_a,3),fc_dum(lss_a,3),fs_dum(lss_a,8),
     &          cna_l(6,0:lss_a),cnb_l(6,0:lss_a),
     &          c0l(lmns,lmns),c1l(lmns,lmns),c2l(lmns,lmns),
     &          c3l(lmns,lmns),c4l(lmns,lmns),c5l(lmns,lmns),
     &          c6l(lmns,lmns),c7l(lmns,lmns),c8l(lmns,lmns),
     &          c9l(lmns,lmns),c10l(lmns,lmns),c11l(lmns,lmns),
     &          stat=istat)
      if (istat .ne. 0) call tpr_allocation_failure(
     &     'MTASKA_ASSEMBLE THREAD WORK',istat)
C
!$omp do schedule(static)
      do i = 1,niv
        t2ds = 2.0 / (s(i)-s(i-1))
        tdss = t2ds * t2ds
        si = 0.5 * (s(i)+s(i-1))
        dsvar = ni * (s(i)-s(i-1))
        cna_l(1:6,0) = 0.0
        cnb_l(1:6,0) = 0.0
C
        if (i .gt. ni) then
C         --- VACUUM DOMAIN ---
          do jk = 1,njk
            fin_c(jk,1) = gppl(jk,i)
            fin_c(jk,2) = gtpl(jk,i)
            fin_c(jk,3) = gttl(jk,i)
            fin_c(jk,4) = gssl(jk,i)
            fin_s(jk,1) = gstl(jk,i)
            fin_s(jk,2) = gssu(jk,i)
          end do
          nf_c = 4
          nf_s = 2
          if (lss .gt. 0) then
            call tpr_fourier_anl_batch(nj,nk,nper,tpi,1.0,lss,msx,nsx,
     &                                 nf_c,fin_c,.true.,.false.,
     &                                 fc_out,fs_dum)
            call tpr_fourier_anl_batch(nj,nk,nper,tpi,1.0,lss,msx,nsx,
     &                                 nf_s,fin_s,.false.,.true.,
     &                                 fc_dum,fs_out)
            do lr = 1,lss
              cna_l(1,lr) = fc_out(lr,1)
              cna_l(2,lr) = fc_out(lr,2)
              cna_l(3,lr) = fc_out(lr,3)
              cnb_l(2,lr) = fc_out(lr,4)
              cnb_l(1,lr) = fs_out(lr,1)
              cnb_l(3,lr) = fs_out(lr,2)
            end do
          end if
C
          do lr = 1,lmns
            do lc = 1,lmns
              ld = ld_tab(lc,lr)
              lp = lp_tab(lc,lr)
              c1l(lc,lr) = dtdp * (cna_l(1,ld)-cospar*cna_l(1,lp))
              c2l(lc,lr) = dtdp * (cna_l(2,ld)-cospar*cna_l(2,lp))
              c6l(lc,lr) = dtdp * (cna_l(3,ld)-cospar*cna_l(3,lp))
              c4l(lc,lr) = dtdp * (cnb_l(1,ld)+cospar*cnb_l(1,lp))
              c3l(lc,lr) = dtdp * (cnb_l(2,ld)+cospar*cnb_l(2,lp))
              c5l(lc,lr) = dtdp * (cnb_l(3,ld)+cospar*cnb_l(3,lp))
            end do
          end do
C
          if (llhspr .eq. 9) then
            do lr = 1,m2
              do lc = 1,m2
                c_dbg(lc,lr,1,i) = c1l(lc,lr)
                c_dbg(lc,lr,2,i) = c2l(lc,lr)
                c_dbg(lc,lr,3,i) = c3l(lc,lr)
                c_dbg(lc,lr,4,i) = c4l(lc,lr)
                c_dbg(lc,lr,5,i) = c5l(lc,lr)
                c_dbg(lc,lr,6,i) = c6l(lc,lr)
              end do
            end do
          end if
C
          sip = s(i)
          sim = s(i-1)
          dsvar = ni * (sip-sim)
          tdsvac = 2.0 / (sip-sim)
          tdsvsq = tdsvac * tdsvac
          fppfpp = fpp(ni+1) * fpp(ni+1)
          ftpfpp = 2.0 * ftp(ni+1) * fpp(ni+1)
          ftpftp = ftp(ni+1) * ftp(ni+1)
          do lc = 1,lmns
            pmn = ms(lc)*fpp(ni+1) - ns(lc)*ftp(ni+1)
            do lr = lc,lmns
              rmn = ms(lr)*fpp(ni+1) - ns(lr)*ftp(ni+1)
              atmp = tdsvsq *
     &               (fppfpp*c6l(lc,lr)+ftpfpp*c2l(lc,lr)+
     &                ftpftp*c1l(lc,lr))
              f1tmp = tdsvac * rmn *
     &                (fpp(ni+1)*c4l(lc,lr)+ftp(ni+1)*c5l(lc,lr))
              f2tmp = tdsvac * pmn *
     &                (fpp(ni+1)*c4l(lr,lc)+ftp(ni+1)*c5l(lr,lc))
              htmp = pmn * rmn * c3l(lc,lr)
              bu(lc,lr,i) = 0.25*(atmp+f1tmp+f2tmp+htmp)*dsvar
              bu(lr,lc,i) = bu(lc,lr,i)
              bl(lc,lr,i) = 0.25*(atmp-f1tmp-f2tmp+htmp)*dsvar
              bl(lr,lc,i) = bl(lc,lr,i)
              c(lc,lr,i) = 0.25*(-atmp+f1tmp-f2tmp+htmp)*dsvar
              c(lr,lc,i) = 0.25*(-atmp-f1tmp+f2tmp+htmp)*dsvar
              f1tmp = tdsvac *
     &          (ms(lr)*(fpp(ni+1)*c2l(lc,lr)+ftp(ni+1)*c1l(lc,lr))+
     &           ns(lr)*(fpp(ni+1)*c6l(lc,lr)+ftp(ni+1)*c2l(lc,lr)))
              f2tmp = tdsvac *
     &          (ms(lc)*(fpp(ni+1)*c2l(lc,lr)+ftp(ni+1)*c1l(lc,lr))+
     &           ns(lc)*(fpp(ni+1)*c6l(lc,lr)+ftp(ni+1)*c2l(lc,lr)))
              h1tmp = pmn * (ms(lr)*c5l(lr,lc)+ns(lr)*c4l(lr,lc))
              h2tmp = rmn * (ms(lc)*c5l(lc,lr)+ns(lc)*c4l(lc,lr))
              e(lc,lr,i) = 0.5 * (f1tmp+h1tmp) * dsvar
              e(lr,lc,i) = 0.5 * (f2tmp+h2tmp) * dsvar
              g(lc,lr,i) = 0.5 * (-f2tmp+h2tmp) * dsvar
              g(lr,lc,i) = 0.5 * (-f1tmp+h1tmp) * dsvar
              d(lc,lr,i) =
     &          (tpr_mode_product(ms(lc),ms(lr))*c1l(lc,lr)+
     &           tpr_mode_product(ns(lc),ns(lr))*c6l(lc,lr)+
     &          (tpr_mode_product(ms(lc),ns(lr))+
     &           tpr_mode_product(ms(lr),ns(lc)))*c2l(lc,lr)) * dsvar
              d(lr,lc,i) = d(lc,lr,i)
            end do
          end do
C
          if (i .eq. niv) then
            do lr = 1,lmns
              do lc = 1,lmns
                c(lc,lr,niv) = 0.0
                g(lc,lr,niv) = 0.0
                bl(lc,lr,niv) = 0.0
              end do
            end do
            do lc = 1,lmns
              bl(lc,lc,niv) = -3.0
            end do
          end if
        else
C         --- PLASMA DOMAIN ---
          t0 = fpp(i)*ftpp(i) - ftp(i)*fppp(i)
          sqgbsq = cj(i)*fpp(i) - ci(i)*ftp(i)
          t2 = t0 / sqgbsq
          t3 = t0 * t0 / sqgbsq
          t4 = (cj(i)*fppp(i) - ci(i)*ftpp(i)) / sqgbsq
          t8 = cj(i)*fppp(i) - ci(i)*ftpp(i)
     &       + cjp(i)*fpp(i) - cip(i)*ftp(i)
C
          if (modelk .eq. 1) then
            do jk = 1,njk
              sigtau = sigmab(jk,i) / taub(jk,i)
              gsplm = (sigbs(jk,i)/sigmab(jk,i)-fpp(i)*gstl(jk,i))
     &                / ftp(i)
              pgradt = bjac(jk,i)*pp(i)*(1.0+sigtau) + gparp(jk,i)
     &               + sigtau*gperp(jk,i)
              a0v = 1.0 / sigtau
              a1v = sigbs(jk,i) / sigtau
              a2v = pp(i)*bjac(jk,i) + gperp(jk,i)
              a3v = sigmab(jk,i)*gssl(jk,i)
     &            - (1.0-1.0/sigtau)*sigbs(jk,i)*sigbs(jk,i)/sqgbsq
              a4v = sigmab(jk,i)*(ci(i)*gstl(jk,i)+cj(i)*gsplm)
              a5v = parkur(jk,i)
              a6v = gssu(jk,i)
              a7v = 1.0/(1.0+sigtau)*pgradt*bjacs(jk,i)
     &            - (1.0/(1.0+sigtau)*(gparp(jk,i)-gperp(jk,i))*
     &              (pgradt+t8)+sigbs(jk,i)*pphotj(jk,i))/sqgbsq
              fin_c(jk,1) = a2v
              fin_c(jk,2) = a6v
              fin_c(jk,3) = a7v
              fin_c(jk,4) = a5v
              fin_c(jk,5) = bjac(jk,i)
              fin_c(jk,6) = a0v
              fin_c(jk,7) = a3v
              fin_s(jk,1) = a1v
              fin_s(jk,2) = a4v
            end do
            nf_c = 7
            nf_s = 2
          else if (modelk .eq. 0) then
            do jk = 1,njk
              gsplm = (sigbs(jk,i)/sigmab(jk,i)-fpp(i)*gstl(jk,i))
     &                / ftp(i)
              a0v = 1.0 / sigmab(jk,i)
              a1v = sigbs(jk,i) / sigmab(jk,i)
              a2v = pp(i)*bjac(jk,i)
              a3v = gssl(jk,i)
              a4v = ci(i)*gstl(jk,i) + cj(i)*gsplm
              a5v = parjp(jk,i)
              a6v = gssu(jk,i) / sigmab(jk,i)
              a7v = bjac(jk,i)*bjacs(jk,i)
              fin_c(jk,1) = a2v
              fin_c(jk,2) = a6v
              fin_c(jk,3) = a7v
              fin_c(jk,4) = a5v
              fin_c(jk,5) = bjac(jk,i)
              fin_c(jk,6) = a0v
              fin_c(jk,7) = a3v
              fin_s(jk,1) = a1v
              fin_s(jk,2) = a4v
            end do
            nf_c = 7
            nf_s = 2
          else if (modelk .eq. 3) then
            do jk = 1,njk
              sigtau = sigmab(jk,i) / taub(jk,i)
              gsplm = (sigbs(jk,i)/sigmab(jk,i)-fpp(i)*gstl(jk,i))
     &                / ftp(i)
              pgradt = bjac(jk,i)*pp(i)*(1.0+sigtau) + gparp(jk,i)
     &               + sigtau*gperp(jk,i)
              a0v = 1.0 / sigtau
              a1v = sigbs(jk,i) / sigtau
              a2v = pp(i)*bjac(jk,i) + gperp(jk,i)
              a3v = sigmab(jk,i)*gssl(jk,i)
     &            - (1.0-1.0/sigtau)*sigbs(jk,i)*sigbs(jk,i)/sqgbsq
              a4v = sigmab(jk,i)*(ci(i)*gstl(jk,i)+cj(i)*gsplm)
              a5v = parkur(jk,i)
              a6v = gssu(jk,i)
              a7v = 1.0/(1.0+sigtau)*pgradt*bjacs(jk,i)
     &            - (1.0/(1.0+sigtau)*(gparp(jk,i)-gperp(jk,i))*
     &              (pgradt+t8)+sigbs(jk,i)*pphotj(jk,i))/sqgbsq
              a8v = bjac(jk,i)*bjac(jk,i)*gssl(jk,i)
              a10v = bjac(jk,i)*bjac(jk,i)*a6v / sqgbsq
              a11v = -bjac(jk,i)*bjac(jk,i)*
     &               (ci(i)*gstl(jk,i)+cj(i)*gspl(jk,i)) / sqgbsq
              fin_c(jk,1) = a2v
              fin_c(jk,2) = a6v
              fin_c(jk,3) = a7v
              fin_c(jk,4) = a5v
              fin_c(jk,5) = a0v
              fin_c(jk,6) = a3v
              fin_c(jk,7) = a8v
              fin_c(jk,8) = a10v
              fin_s(jk,1) = a1v
              fin_s(jk,2) = a4v
              fin_s(jk,3) = a11v
            end do
            nf_c = 8
            nf_s = 3
          else
            do jk = 1,njk
              gsplm = (sigbs(jk,i)/sigmab(jk,i)-fpp(i)*gstl(jk,i))
     &                / ftp(i)
              a0v = 1.0 / sigmab(jk,i)
              a1v = sigbs(jk,i) / sigmab(jk,i)
              a2v = pp(i)*bjac(jk,i)
              a3v = gssl(jk,i)
              a4v = ci(i)*gstl(jk,i) + cj(i)*gsplm
              a5v = parjp(jk,i)
              a6v = gssu(jk,i) / sigmab(jk,i)
              a7v = bjac(jk,i)*bjacs(jk,i)
              a8v = bjac(jk,i)*bjac(jk,i)*gssl(jk,i)
              if (modelk .eq. 4) then
                bs_geom = fpp(i)*gstl(jk,i) + ftp(i)*gspl(jk,i)
                bsq_metric = (fpp(i)**2*gttl(jk,i) +
     &            2.0*fpp(i)*ftp(i)*gtpl(jk,i) +
     &            ftp(i)**2*gppl(jk,i)) / bjac(jk,i)
                a8v = a8v - bjac(jk,i)*bs_geom**2/bsq_metric
              end if
              a10v = bjac(jk,i)*bjac(jk,i)*a6v / sqgbsq
              a11v = -bjac(jk,i)*bjac(jk,i)*
     &               (ci(i)*gstl(jk,i)+cj(i)*gspl(jk,i)) / sqgbsq
              fin_c(jk,1) = a2v
              fin_c(jk,2) = a6v
              fin_c(jk,3) = a7v
              fin_c(jk,4) = a5v
              fin_c(jk,5) = a0v
              fin_c(jk,6) = a3v
              fin_c(jk,7) = a8v
              fin_c(jk,8) = a10v
              fin_s(jk,1) = a1v
              fin_s(jk,2) = a4v
              fin_s(jk,3) = a11v
            end do
            nf_c = 8
            nf_s = 3
          end if
C
          if (lss .gt. 0) then
            call tpr_fourier_anl_batch(nj,nk,nper,tpi,1.0,lss,msx,nsx,
     &                                 nf_c,fin_c,.true.,.false.,
     &                                 fc_out,fs_dum)
            call tpr_fourier_anl_batch(nj,nk,nper,tpi,1.0,lss,msx,nsx,
     &                                 nf_s,fin_s,.false.,.true.,
     &                                 fc_dum,fs_out)
            if (modelk .gt. 1) then
              do lr = 1,lss
                cna_l(1,lr) = fc_out(lr,1)
                cna_l(2,lr) = fc_out(lr,2)
                cna_l(3,lr) = fc_out(lr,3)
                cna_l(4,lr) = fc_out(lr,4)
                cna_l(6,lr) = fc_out(lr,5)
                cnb_l(2,lr) = fc_out(lr,6)
                cnb_l(5,lr) = fc_out(lr,7)
                cnb_l(4,lr) = fc_out(lr,8)
                cnb_l(1,lr) = fs_out(lr,1)
                cnb_l(3,lr) = fs_out(lr,2)
                cnb_l(6,lr) = fs_out(lr,3)
              end do
            else
              do lr = 1,lss
                cna_l(1,lr) = fc_out(lr,1)
                cna_l(2,lr) = fc_out(lr,2)
                cna_l(3,lr) = fc_out(lr,3)
                cna_l(4,lr) = fc_out(lr,4)
                cna_l(5,lr) = fc_out(lr,5)
                cna_l(6,lr) = fc_out(lr,6)
                cnb_l(2,lr) = fc_out(lr,7)
                cnb_l(1,lr) = fs_out(lr,1)
                cnb_l(3,lr) = fs_out(lr,2)
              end do
            end if
          end if
C
          if (modelk .gt. 1) then
            do lr = 1,lmns
              do lc = 1,lmns
                ld = ld_tab(lc,lr)
                lp = lp_tab(lc,lr)
                c2l(lc,lr) = dtdp * (cna_l(1,ld)-cospar*cna_l(1,lp))
                c6l(lc,lr) = dtdp * (cna_l(2,ld)-cospar*cna_l(2,lp))
                c7l(lc,lr) = dtdp * (cna_l(3,ld)-cospar*cna_l(3,lp))
                c5l(lc,lr) = dtdp * (cna_l(4,ld)-cospar*cna_l(4,lp))
                c0l(lc,lr) = dtdp * (cna_l(6,ld)-cospar*cna_l(6,lp))
                c1l(lc,lr) = dtdp * (cnb_l(1,ld)+cospar*cnb_l(1,lp))
                c3l(lc,lr) = dtdp * (cnb_l(2,ld)+cospar*cnb_l(2,lp))
                c4l(lc,lr) = dtdp * (cnb_l(3,ld)+cospar*cnb_l(3,lp))
                c8l(lc,lr) = dtdp * (cnb_l(5,ld)-cospar*cnb_l(5,lp))
                c10l(lc,lr) = dtdp * (cnb_l(4,ld)+cospar*cnb_l(4,lp))
                c11l(lc,lr) = dtdp * (cnb_l(6,ld)+cospar*cnb_l(6,lp))
              end do
            end do
          else
            do lr = 1,lmns
              do lc = 1,lmns
                ld = ld_tab(lc,lr)
                lp = lp_tab(lc,lr)
                c2l(lc,lr) = dtdp * (cna_l(1,ld)-cospar*cna_l(1,lp))
                c6l(lc,lr) = dtdp * (cna_l(2,ld)-cospar*cna_l(2,lp))
                c7l(lc,lr) = dtdp * (cna_l(3,ld)-cospar*cna_l(3,lp))
                c5l(lc,lr) = dtdp * (cna_l(4,ld)-cospar*cna_l(4,lp))
                c0l(lc,lr) = dtdp * (cna_l(6,ld)-cospar*cna_l(6,lp))
                c1l(lc,lr) = dtdp * (cnb_l(1,ld)+cospar*cnb_l(1,lp))
                c3l(lc,lr) = dtdp * (cnb_l(2,ld)+cospar*cnb_l(2,lp))
                c4l(lc,lr) = dtdp * (cnb_l(3,ld)+cospar*cnb_l(3,lp))
                c8l(lc,lr) = dtdp * (cna_l(5,ld)-cospar*cna_l(5,lp))
                c11l(lc,lr) = 0.0
                c10l(lc,lr) = (c8l(lc,lr)+dtdp*cospr2*cna_l(5,lp))
     &                        / (4.0*ftp(i)*ftp(i))
              end do
            end do
          end if
C
          if (modelk .ne. 1) then
            off = int(i-1,int64)*int(lmns,int64)*int(lmns,int64)
            do lr = 1,lmns
              do lc = 1,lmns
                idx = off + int(lr-1,int64)*int(lmns,int64)
     &              + int(lc,int64)
                c7(idx) = c7l(lc,lr)
                c8(idx) = c8l(lc,lr)
                c10(idx) = c10l(lc,lr)
              end do
            end do
          end if
C
          do lr = 1,lmns
            rmn = ms(lr)*fpp(i) - ns(lr)*ftp(i)
            do lc = 1,lmns
              pmn = ms(lc)*fpp(i) - ns(lc)*ftp(i)
              t7 = c7l(lc,lr)
              if (modelk .eq. 0 .or. modelk .eq. 2 .or.
     &            modelk .eq. 4) t7 = pp(i)*t7
              c9l(lc,lr) = t7 + t0*c5l(lc,lr) + t3*c6l(lc,lr)
     &          + (t4-ql(lc)/si)*(t4-ql(lr)/si)*sqgbsq*c0l(lc,lr)
     &          + (t4-(ql(lc)+ql(lr))/si)*c2l(lc,lr)
     &          + pmn*rmn*c3l(lc,lr)
     &          - rmn*(t2*c4l(lc,lr)+(t4-ql(lc)/si)*c1l(lc,lr))
     &          - pmn*(t2*c4l(lr,lc)+(t4-ql(lr)/si)*c1l(lr,lc))
            end do
          end do
C
          if (llhspr .eq. 9) then
            c7sc = merge(pp(i),1.0,modelk.eq.0.or.modelk.eq.2.or.
     &                   modelk.eq.4)
            do lr = 1,m2
              do lc = 1,m2
                c_dbg(lc,lr,1,i) = c0l(lc,lr)
                c_dbg(lc,lr,2,i) = c1l(lc,lr)
                c_dbg(lc,lr,3,i) = c2l(lc,lr)
                c_dbg(lc,lr,4,i) = c3l(lc,lr)
                c_dbg(lc,lr,5,i) = c4l(lc,lr)
                c_dbg(lc,lr,6,i) = c5l(lc,lr)
                c_dbg(lc,lr,7,i) = c6l(lc,lr)
                c_dbg(lc,lr,8,i) = c7l(lc,lr) * c7sc
                c_dbg(lc,lr,9,i) = c8l(lc,lr)
                c_dbg(lc,lr,10,i) = c9l(lc,lr)
              end do
            end do
          end if
C
C         --- LHS PLASMA BLOCKS ---
          t1 = fpp(i)*cj(i) - ftp(i)*ci(i)
          t2 = fpp(i)*ftpp(i) - ftp(i)*fppp(i)
          t4 = cj(i)*fppp(i) - ci(i)*ftpp(i)
          t5 = t1 / si
          gbts = tdss * t1
C
          if (i .eq. 1) then
            do lc = 1,lmns
              siic = 0.5 * dsvar / si**ql(lc)
              pmn = ms(lc)*fpp(i) - ns(lc)*ftp(i)
              cmn = ms(lc)*ci(i) - ns(lc)*cj(i)
              do lr = lc,lmns
                siir = 0.5 * dsvar / si**ql(lr)
                siis = siic * siir / dsvar
                rmn = ms(lr)*fpp(i) - ns(lr)*ftp(i)
                dmn = ms(lr)*ci(i) - ns(lr)*cj(i)
                atmp = t2ds *
     &            (rmn*c1l(lc,lr)+pmn*c1l(lr,lc)-2.0*c2l(lc,lr)-
     &             (2.0*t4-(ql(lc)+ql(lr))*t5)*c0l(lc,lr))
                ftmp = gbts * c0l(lc,lr)
                bl(lc,lr,i) = (ftmp-atmp+c9l(lc,lr)) * siis
                bl(lr,lc,i) = bl(lc,lr,i)
                c(lc,lr,i) = 0.0
                c(lr,lc,i) = 0.0
                g(lc,lr,i) = siir *
     &            (+t2ds*cmn*c0l(lc,lr) + (pmn *
     &             (rmn*c4l(lc,lr)-t1*c5l(lc,lr)-t2*c6l(lc,lr))
     &             + cmn*(c2l(lc,lr)-rmn*c1l(lc,lr)
     &                    +(t4-ql(lr)*t5)*c0l(lc,lr))) / t1)
                g(lr,lc,i) = siic *
     &            (+t2ds*dmn*c0l(lc,lr) + (rmn *
     &             (pmn*c4l(lr,lc)-t1*c5l(lc,lr)-t2*c6l(lc,lr))
     &             + dmn*(c2l(lc,lr)-pmn*c1l(lr,lc)
     &                    +(t4-ql(lc)*t5)*c0l(lc,lr))) / t1)
                e(lr,lc,i) = 0.0
                e(lc,lr,i) = 0.0
                bu(lc,lr,i) = 0.0
                bu(lr,lc,i) = 0.0
                d(lc,lr,i) =
     &            (pmn*rmn*c6l(lc,lr)+cmn*dmn*c0l(lc,lr))/t1*dsvar
                d(lr,lc,i) = d(lc,lr,i)
              end do
              bu(lc,lc,i) = -1.0
            end do
          else
            do lc = 1,lmns
              siic = 0.5 * dsvar / si**ql(lc)
              pmn = ms(lc)*fpp(i) - ns(lc)*ftp(i)
              cmn = ms(lc)*ci(i) - ns(lc)*cj(i)
              do lr = lc,lmns
                siir = 0.5 * dsvar / si**ql(lr)
                siis = siic * siir / dsvar
                rmn = ms(lr)*fpp(i) - ns(lr)*ftp(i)
                dmn = ms(lr)*ci(i) - ns(lr)*cj(i)
                atmp = t2ds *
     &            (rmn*c1l(lc,lr)+pmn*c1l(lr,lc)-2.0*c2l(lc,lr)-
     &             (2.0*t4-(ql(lc)+ql(lr))*t5)*c0l(lc,lr))
                ftmp = gbts * c0l(lc,lr)
                bu(lc,lr,i) = (ftmp+atmp+c9l(lc,lr)) * siis
                bu(lr,lc,i) = bu(lc,lr,i)
                bl(lc,lr,i) = (ftmp-atmp+c9l(lc,lr)) * siis
                bl(lr,lc,i) = bl(lc,lr,i)
                c(lc,lr,i) = siis *
     &            (-ftmp+c9l(lc,lr)+t2ds*
     &             (rmn*c1l(lc,lr)-pmn*c1l(lr,lc)+
     &              (ql(lr)-ql(lc))*t5*c0l(lc,lr)))
                c(lr,lc,i) = c(lc,lr,i) - 2.0*t2ds*siis*
     &            (rmn*c1l(lc,lr)-pmn*c1l(lr,lc)+
     &             (ql(lr)-ql(lc))*t5*c0l(lc,lr))
                e(lc,lr,i) = siic *
     &            (-t2ds*dmn*c0l(lc,lr) + (rmn *
     &             (pmn*c4l(lr,lc)-t1*c5l(lc,lr)-t2*c6l(lc,lr))
     &             + dmn*(c2l(lc,lr)-pmn*c1l(lr,lc)
     &                    +(t4-ql(lc)*t5)*c0l(lc,lr))) / t1)
                g(lc,lr,i) = siir *
     &            (+t2ds*cmn*c0l(lc,lr) + (pmn *
     &             (rmn*c4l(lc,lr)-t1*c5l(lc,lr)-t2*c6l(lc,lr))
     &             + cmn*(c2l(lc,lr)-rmn*c1l(lc,lr)
     &                    +(t4-ql(lr)*t5)*c0l(lc,lr))) / t1)
                g(lr,lc,i) = e(lc,lr,i) + 2.0*t2ds*siic*dmn*c0l(lc,lr)
                e(lr,lc,i) = g(lc,lr,i) - 2.0*t2ds*siir*cmn*c0l(lc,lr)
                d(lc,lr,i) =
     &            (pmn*rmn*c6l(lc,lr)+cmn*dmn*c0l(lc,lr))/t1*dsvar
                d(lr,lc,i) = d(lc,lr,i)
              end do
            end do
          end if
C
          if (ivac .eq. 0 .and. i .eq. ni .and. igreen .eq. 0) then
            do lr = 1,lmns
              do lc = 1,lmns
                c(lc,lr,ni) = 0.0
                g(lc,lr,ni) = 0.0
                bl(lc,lr,ni) = 0.0
              end do
            end do
            do lc = 1,lmns
              bl(lc,lc,ni) = -3.0
            end do
          end if
C
C         --- RHS PLASMA BLOCKS (ACTIVE FOR I = 1..NI ONLY) ---
          dsvar_r = -dsvar
          do lc = 1,lmns
            siic = 0.5 / si**ql(lc)
            do lr = lc,lmns
              siir = 0.5 / si**ql(lr)
              siis = siic * siir
              stmp = dsvar_r * siis * c8l(lc,lr)
              bb(lc,lr,i) = stmp
              bb(lr,lc,i) = stmp
              bc(lc,lr,i) = stmp
              be(lc,lr,i) = dsvar_r * siic * c11l(lc,lr)
              be(lr,lc,i) = dsvar_r * siir * c11l(lr,lc)
              bg(lr,lc,i) = be(lc,lr,i)
              bg(lc,lr,i) = be(lr,lc,i)
              if (i .eq. 1) then
                bc(lc,lr,i) = 0.0
                be(lc,lr,i) = 0.0
                be(lr,lc,i) = 0.0
              end if
              if (ivac .eq. 0 .and. i .eq. ni .and. igreen .eq. 0) then
                bc(lc,lr,i) = 0.0
                bg(lc,lr,i) = 0.0
                bg(lr,lc,i) = 0.0
              end if
              bd(lc,lr,i) = dsvar_r * c10l(lc,lr)
              bd(lr,lc,i) = bd(lc,lr,i)
              bc(lr,lc,i) = bc(lc,lr,i)
            end do
          end do
        end if
      end do
!$omp end do
      deallocate (fin_c,fin_s,fc_out,fs_out,fc_dum,fs_dum,cna_l,cnb_l,
     &            c0l,c1l,c2l,c3l,c4l,c5l,c6l,c7l,c8l,c9l,c10l,c11l)
!$omp end parallel
C
      deallocate (ld_tab,lp_tab)
C
C     Deterministic sequential pass for B(:,:,0:niv) and BB(:,:,0:ni)
      do lr = 1,lmns
        do lc = 1,lmns
          b(lc,lr,0) = 0.0
          bb(lc,lr,0) = 0.0
        end do
        b(lr,lr,0) = -2.0
      end do
      do i = 1,niv-1
        do lr = 1,lmns
          do lc = 1,lmns
            b(lc,lr,i) = bl(lc,lr,i) + bu(lc,lr,i+1)
          end do
        end do
      end do
      if (ivac .gt. 0 .or. igreen .eq. 0) then
        do lr = 1,lmns
          do lc = 1,lmns
            b(lc,lr,niv) = 0.0
          end do
          b(lr,lr,niv) = -4.0
        end do
      end if
      do i = 1,ni-1
        do lr = 1,lmns
          do lc = 1,lmns
            bb(lc,lr,i) = bb(lc,lr,i) + bb(lc,lr,i+1)
          end do
        end do
      end do
      if (ivac .eq. 0 .and. igreen .eq. 0) then
        do lr = 1,lmns
          do lc = 1,lmns
            bb(lc,lr,ni) = 0.0
          end do
        end do
      end if
C
C     Ordered sequential diagnostic prints matching FOURIN/LHSMAT/RHSMAT
      if (llhspr .eq. 9) then
        do i = 1,niv
          if (i .gt. ni) then
            do ld = 1,6
              call tpr_print_matrix(c_dbg(1:m2,1:m2,ld,i),i,'i6')
            end do
            write (iunit_16,1002)
          else
            do ld = 1,10
              call tpr_print_matrix(c_dbg(1:m2,1:m2,ld,i),i,'i6')
            end do
            write (iunit_16,1002)
          end if
        end do
        deallocate (c_dbg)
        do i = 1,niv
          write (iunit_16,1001)
          do lr = 1,m2
            do lc = 1,m2
              tblk(lc,lr) = c(lr,lc,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i6')
          call tpr_print_matrix(c(:,:,i),i,'i6')
          call tpr_print_matrix(d(:,:,i),i,'i6')
          call tpr_print_matrix(e(:,:,i),i,'i6')
          do lr = 1,m2
            do lc = 1,m2
              tblk(lc,lr) = e(lr,lc,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i6')
          call tpr_print_matrix(g(:,:,i),i,'i6')
          do lr = 1,m2
            do lc = 1,m2
              tblk(lc,lr) = g(lr,lc,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i6')
          call tpr_print_matrix(bl(:,:,i),i,'i6')
          call tpr_print_matrix(bu(:,:,i),i,'i6')
          write (iunit_16,1003)
        end do
      end if
C
      if (lrhspr .eq. 9) then
        write (iunit_16,1004)
        write (iunit_16,1003)
        do i = 1,ni
          call tpr_print_matrix(bb(:,:,i),i,'i6')
          do lr = 1,m2
            do lc = 1,m2
              tblk(lc,lr) = bc(lr,lc,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i6')
          call tpr_print_matrix(bc(:,:,i),i,'i6')
          call tpr_print_matrix(bd(:,:,i),i,'i6')
          call tpr_print_matrix(be(:,:,i),i,'i6')
          do lr = 1,m2
            do lc = 1,m2
              tblk(lc,lr) = be(lr,lc,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i6')
          call tpr_print_matrix(bg(:,:,i),i,'i6')
          do lr = 1,m2
            do lc = 1,m2
              tblk(lc,lr) = bg(lr,lc,i)
            end do
          end do
          call tpr_print_matrix(tblk(1:m2,1:m2),i,'i6')
          write (iunit_16,1003)
        end do
      end if
      end subroutine mtaska_assemble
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
      USE tpr_param, ONLY: iunit_16,tpr_mode_product,tpr_print_matrix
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
C
            call tpr_print_matrix(A(:,:,i),i,'i6')
            call tpr_print_matrix(C(:,:,i),i,'i6')
            call tpr_print_matrix(D(:,:,i),i,'i6')
            call tpr_print_matrix(E(:,:,i),i,'i6')
            call tpr_print_matrix(F(:,:,i),i,'i6')
            call tpr_print_matrix(G(:,:,i),i,'i6')
            call tpr_print_matrix(H(:,:,i),i,'i6')
            call tpr_print_matrix(BL(:,:,i),i,'i6')
            call tpr_print_matrix(BU(:,:,i),i,'i6')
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
            call tpr_print_matrix(A(:,:,i),i,'i6')
            call tpr_print_matrix(C(:,:,i),i,'i6')
            call tpr_print_matrix(D(:,:,i),i,'i6')
            call tpr_print_matrix(E(:,:,i),i,'i6')
            call tpr_print_matrix(F(:,:,i),i,'i6')
            call tpr_print_matrix(G(:,:,i),i,'i6')
            call tpr_print_matrix(H(:,:,i),i,'i6')
            call tpr_print_matrix(BL(:,:,i),i,'i6')
            call tpr_print_matrix(BU(:,:,i),i,'i6')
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
      USE tpr_param, ONLY: iunit_16,tpr_print_matrix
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
      real PMN,RMN,SI,T0,T2,T3,T4,T7,T8
      REAL :: SIGTAU ,PGRADT  ,GSPLM  ,SQGBSQ
      real :: BS_GEOM, BSQ_METRIC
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
            call tpr_print_matrix(C1(:,:,i),i,'i6')
            call tpr_print_matrix(C2(:,:,i),i,'i6')
            call tpr_print_matrix(C3(:,:,i),i,'i6')
            call tpr_print_matrix(C4(:,:,i),i,'i6')
            call tpr_print_matrix(C5(:,:,i),i,'i6')
            call tpr_print_matrix(C6(:,:,i),i,'i6')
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
         A7(JK) = BJAC(JK,I) * BJACS(JK,I)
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
      ELSE IF (MODELK == 2 .OR. MODELK == 4) THEN
       DO JK=1,NJK
         GSPLM = (SIGBS(JK,I) / SIGMAB(JK,I) -FPP(I)*GSTL(JK,I)) /FTP(I)
         A0(JK) = 1.0 / SIGMAB(JK,I)
         A1(JK) = SIGBS(JK,I) / SIGMAB(JK,I)
         A2(JK) = PP(I) * BJAC(JK,I)
         A3(JK) = GSSL(JK,I)
         A4(JK) = CI(I) * GSTL(JK,I) + CJ(I) * GSPLM
         A5(JK) = PARJP(JK,I)
         A6(JK) = GSSU(JK,I) / SIGMAB(JK,I)
         A7(JK) = BJAC(JK,I) * BJACS(JK,I)
         A8(JK) = BJAC(JK,I) * BJAC(JK,I) * GSSL(JK,I)
         IF (MODELK == 4) THEN
          BS_GEOM = FPP(I)*GSTL(JK,I) + FTP(I)*GSPL(JK,I)
          BSQ_METRIC = (FPP(I)**2*GTTL(JK,I) +
     &      2.*FPP(I)*FTP(I)*GTPL(JK,I) + FTP(I)**2*GPPL(JK,I)) /
     &      BJAC(JK,I)
          A8(JK) = A8(JK) - BJAC(JK,I)*BS_GEOM**2/BSQ_METRIC
         END IF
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
              cnb(4,lr) = cnb(4,lr) + a10(jk)*tsc(lr,jk)
              cnb(2,lr) = cnb(2,lr) + a3(jk)*tsc(lr,jk)
              cnb(5,lr) = cnb(5,lr) + a8(jk)*tsc(lr,jk)
              cnb(6,lr) = cnb(6,lr) + a11(jk)*tss(lr,jk)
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
C     NI MODELS STORE THE PRESSURE-INDEPENDENT C7/PP IN C7.
C     RESTORE PP HERE FOR THE FORCE OPERATOR, RETAINING ITS FINITE
C     FLAT-PRESSURE LIMIT FOR THE LATER PARALLEL RECONSTRUCTION.
              T7 = C7(LC,LR,I)
              IF (MODELK == 0 .OR. MODELK == 2 .OR.
     &            MODELK == 4) T7 = PP(I)*T7
              C9(LC,LR,I) = T7 + T0 * C5(LC,LR,I)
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
            call tpr_print_matrix(C0(:,:,i),i,'i6')
            call tpr_print_matrix(C1(:,:,i),i,'i6')
            call tpr_print_matrix(C2(:,:,i),i,'i6')
            call tpr_print_matrix(C3(:,:,i),i,'i6')
            call tpr_print_matrix(C4(:,:,i),i,'i6')
            call tpr_print_matrix(C5(:,:,i),i,'i6')
            call tpr_print_matrix(C6(:,:,i),i,'i6')
            call tpr_print_matrix(
     &        C7(:min(2,lmns),:min(2,lmns),i) *
     &        merge(pp(i),1.,modelk==0.or.modelk==2.or.modelk==4),
     &        i,'i6')
            call tpr_print_matrix(C8(:,:,i),i,'i6')
            call tpr_print_matrix(C9(:,:,i),i,'i6')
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
      USE tpr_param, ONLY: iunit_16,tpr_print_matrix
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
C
        DO  I = 1,NI
C      WRITE (16,1000)
C
        call tpr_print_matrix(BB(:,:,i),i,'i6')
        call tpr_print_matrix(BA(:,:,i),i,'i6')
        call tpr_print_matrix(BC(:,:,i),i,'i6')
        call tpr_print_matrix(BD(:,:,i),i,'i6')
        call tpr_print_matrix(BE(:,:,i),i,'i6')
        call tpr_print_matrix(BF(:,:,i),i,'i6')
        call tpr_print_matrix(BG(:,:,i),i,'i6')
        call tpr_print_matrix(BH(:,:,i),i,'i6')
C--sh-000831  400 WRITE (16,1002)
C--sh+000831>>>>>>>>>>
        write (iunit_16,1002)
        END DO
      end if
      end subroutine rhsmat
!
!      END BLOCK TPRGL5
