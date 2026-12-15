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

!   BLOCK TPRGL1
!      CONTAINS
C-----------------------------------------------------------------------
C  15.12.89        LAST MODIFICATION 01.02.94     UHS: cospol DATA D
C-----------------------------------------------------------------------
C
      subroutine cospol(nper,nj,njk,lmnv,lss,lmap,tpi,dth,dph,mx,nx,msx,
     &                  nsx,tor,pol,tsin,tcos,tsc)

      use tpr_param, only: leq_check_only
      implicit none
      integer njk,lss,nper,nj,lmnv,lmap,mx(*),nx(*),msx(*),nsx(*)
      real tpi,dth,dph,tor(*),pol(*),tsin(*),tcos(*),tsc(*)
      integer jk
      external ploteq

      do jk = 1,njk
        pol(jk) = tpi * dth * mod(jk-1,nj)
        tor(jk) = tpi * dph * ((jk-1)/nj) / nper
      end do
      lmap = 1
      if (.not. leq_check_only) call ploteq(lmap)
      end subroutine cospol
C-----------------------------------------------------------------------
C  27.03.88        LAST MODIFICATION 09.05.05     UHS: LGIKVM DATA D
C-----------------------------------------------------------------------
C
      subroutine LGIKVM(ni,nj,njk,lmnv,nper,tpi,dph,mx,nx,tcos,tsin,frv,
     &                  fzv,fvjac,fsigmv,ftauv,fparpv,fperpv,r,z,ri,zi,
     &                  phvi,vjac,rv,zv,rvt,zvt,rvp,zvp,rvq,rvqt,sigmav,
     &                  tauv,parpv,perpv,gttv,gtpv,gppv,lmnb)

      use tpr_param, only: tpr_allocation_failure
      implicit none
      integer njk,lmnv,lmnb,ni,nj,nper
      integer mx(lmnv),nx(lmnv)
      real fvjac(lmnb,0:ni),frv(lmnv,0:ni),fzv(lmnv,0:ni),
     &     fsigmv(lmnv,0:ni),ftauv(lmnv,0:ni),fparpv(lmnv,0:ni),
     &     fperpv(lmnv,0:ni)
      real, dimension(njk,0:ni) :: r,z,ri,zi,phvi,vjac,rv,zv,rvt,zvt,
     &     rvp,zvp,rvq,rvqt,sigmav,tauv,parpv,perpv,gttv,gtpv,gppv
      real tcos(*),tsin(*),tpi,dph,unused(1)
      integer i,jk,nk,ierr_lg
      real, allocatable :: fc(:,:),fs(:,:),values(:,:)
      external tpr_fourier_syn_batch

      nk = njk/nj
      unused(1) = 0.
!$omp parallel private(i,jk,fc,fs,values,ierr_lg)
      allocate(fc(lmnv,8),fs(lmnv,3),values(njk,11),stat=ierr_lg)
      if (ierr_lg /= 0) call tpr_allocation_failure('LGIKVM WORK',
     &     ierr_lg)
!$omp do schedule(static)
      do i = 0,ni
          fc(:,1) = frv(:,i)
          fc(:,2) = mx*fzv(:,i)
          fc(:,3) = -nx*fzv(:,i)
          fc(:,4) = fvjac(1:lmnv,i)
          fc(:,5) = fsigmv(:,i)
          fc(:,6) = ftauv(:,i)
          fc(:,7) = fparpv(:,i)
          fc(:,8) = fperpv(:,i)
          fs(:,1) = fzv(:,i)
          fs(:,2) = -mx*frv(:,i)
          fs(:,3) = nx*frv(:,i)
          call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnv,mx,nx,8,
     &         fc,unused,.true.,.false.,values(1,1))
          call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnv,mx,nx,3,
     &         unused,fs,.false.,.true.,values(1,9))
          rv(:,i) = values(:,1)
          zvt(:,i) = values(:,2)
          zvp(:,i) = values(:,3)
          vjac(:,i) = values(:,4)
          sigmav(:,i) = values(:,5)
          tauv(:,i) = values(:,6)
          parpv(:,i) = values(:,7)
          perpv(:,i) = values(:,8)
          zv(:,i) = values(:,9)
          rvt(:,i) = values(:,10)
          rvp(:,i) = values(:,11)

        do jk = 1,njk
          ri(jk,i) = 0.
          zi(jk,i) = 0.
          phvi(jk,i) = dph * ((jk-1)/nj) * tpi / nper
          rvq(jk,i) = rv(jk,i)**2
          rvqt(jk,i) = 2. * rv(jk,i) * rvt(jk,i)
          gttv(jk,i) = rvt(jk,i)**2 + zvt(jk,i)**2
          gppv(jk,i) = rvp(jk,i)**2 + zvp(jk,i)**2 + rvq(jk,i)
          gtpv(jk,i) = rvt(jk,i)*rvp(jk,i) + zvt(jk,i)*zvp(jk,i)
          r(jk,i) = 0.
          z(jk,i) = 0.
        end do
      end do
!$omp end do
      deallocate(fc,fs,values)
!$omp end parallel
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
      use tpr_param, only: lradial_parity_half
      implicit none
C
C.. Formal Arguments ..
      integer lmnv,lmnb,njk,lss,lmnl,ni,nper,nprocs,llampr,mx(*),ml(*),
     &     nl(*),mmaxdf,nmaxdf,lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
!     &        nl(*),lsx(-55:263,-42:42,0:1)
!     &        nl(*),lsx(-36:72,-42:42,0:1)
      real dtdp,s(0:*),ftp(*),fpp(*),civ(*),cjv(*),vvp(*),wmagv(*),
     &     pol(*),tor(*),fr(lmnb,*),fz(lmnb,*),frv(lmnv,0:*),
     &     fzv(lmnv,0:*),fvl(lmnb,*),fvli(lmnb,0:*),tcos(*),
     &     tsin(*),tsss(*),r(njk,0:*),z(njk,0:*),zv(njk,0:*),
     &     zvt(njk,0:*),rvq(njk,0:*),rvqt(njk,0:*),vjac(njk,0:*),
     &     vl(njk,*),gttv(njk,0:*),gtpv(njk,0:*),gppv(njk,0:*),
     &     vbp(njk,0:*),vbt(njk,0:*),vbsq(njk,0:*),tsc(*),vlt(*),
     &     vlp(*),psivt(*),psivp(*),pgppv(*),pgttv(*)
      real, dimension(njk,0:ni) :: sigmav ,parpv
      real, dimension(ni)       :: parpav
      real pgtpv(*),al(*),gla(*),dna(*),dnb(*)
C
C.. External Calls ..
      external intext, intext_parity_half, lamcal_trp
C
C ... Executable Statements ...
C
C
C     COMPUTE R/Z ON THE HALF INTEGER GRID.
C
      if (lradial_parity_half) then
        call intext_parity_half(ni,njk,lmnv,lmnb,mx,fr,fz,frv,fzv,
     &                          r,z,gttv,gtpv,gppv)
      else
        call intext(ni,njk,lmnv,lmnb,mx,fr,fz,frv,fzv,tcos,tsin,r,z)
      end if

C     Solve for lambda and reconstruct the covariant field.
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

      use tpr_param, only: nj,lradial_parity_half,
     &                     tpr_allocation_failure
      use physeq, only: nper,tpi
      use triggs, only: nx
      implicit none
      integer lmnv,lmnb,njk,ni,mx(lmnv)
      real fr(lmnb,*),fz(lmnb,*),frv(lmnv,0:*),fzv(lmnv,0:*),
     &     tcos(*),tsin(*),r(njk,0:*),z(njk,0:*)
      integer i,l,nk,ierr
      real fim,fip
      real, allocatable :: fc(:,:),fs(:,:),values(:,:)
      external tpr_fourier_syn_batch

      nk = njk/nj
!$omp parallel private(i,l,fim,fip,fc,fs,values,ierr)
      allocate(fc(lmnv,2),fs(lmnv,2),values(njk,2),stat=ierr)
      if (ierr /= 0) call tpr_allocation_failure('INTEXT WORK',ierr)
!$omp do schedule(static)
      do i = 1,ni
        do l = 1,lmnv
          if (lradial_parity_half) then
            if (i == 1) then
              if (mx(l) == 0) then
                fr(l,1) = 0.5 * (frv(l,1)+frv(l,0))
                fz(l,1) = 0.5 * (fzv(l,1)+fzv(l,0))
              else if (mod(abs(mx(l)),2) == 0) then
                fr(l,1) = 0.5 * frv(l,1)
                fz(l,1) = 0.5 * fzv(l,1)
              else
                fim = sqrt(0.5)
                fr(l,1) = fim * frv(l,1)
                fz(l,1) = fim * fzv(l,1)
              end if
            else
              if (mod(abs(mx(l)),2) == 0) then
                fip = 0.5
                fim = 0.5
              else
                fip = 0.5 * sqrt((i-.5)/i)
                fim = 0.5 * sqrt((i-.5)/(i-1))
              end if
              fr(l,i) = fip*frv(l,i) + fim*frv(l,i-1)
              fz(l,i) = fip*fzv(l,i) + fim*fzv(l,i-1)
            end if
          else
            if (i == 1) then
              if (mx(l) == 0) then
                fr(l,1) = 0.5 * (frv(l,1)+frv(l,0))
                fz(l,1) = 0.5 * (fzv(l,1)+fzv(l,0))
              else
                fim = 0.5**(mx(l)/2.)
                fr(l,1) = fim * frv(l,1)
                fz(l,1) = fim * fzv(l,1)
              end if
            else
              fip = 0.5 * ((i-.5)/i)**(mx(l)/2.)
              fim = 0.5 * ((i-.5)/(i-1))**(mx(l)/2.)
              fr(l,i) = fip*frv(l,i) + fim*frv(l,i-1)
              fz(l,i) = fip*fzv(l,i) + fim*fzv(l,i-1)
            end if
          end if
        end do
        fc(:,1) = fr(1:lmnv,i)
        fc(:,2) = 0.
        fs(:,1) = 0.
        fs(:,2) = fz(1:lmnv,i)
        call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnv,mx,nx,2,
     &       fc,fs,.true.,.true.,values)
        r(:,i) = r(:,i) + values(:,1)
        z(:,i) = z(:,i) + values(:,2)
      end do
!$omp end do
      deallocate(fc,fs,values)
!$omp end parallel
      end subroutine intext

C     Parity-consistent half-grid (FR, FZ) interpolation and direct
C     half-grid metric synthesis (gttv, gtpv, gppv) for parity_half.
C     Thread-local scratch arrays are heap-allocated once per thread.
      subroutine intext_parity_half(ni,njk,lmnv,lmnb,mx,fr,fz,frv,fzv,
     &                              r,z,gttv,gtpv,gppv)

      use tpr_param, only: nj,tpr_allocation_failure
      use physeq, only: nper,tpi
      use triggs, only: nx
      implicit none
      integer lmnv,lmnb,njk,ni,mx(lmnv)
      real fr(lmnb,*),fz(lmnb,*),frv(lmnv,0:*),fzv(lmnv,0:*),
     &     r(njk,0:*),z(njk,0:*),gttv(njk,0:*),gtpv(njk,0:*),
     &     gppv(njk,0:*)
      integer i,jk,l,nk,ierr
      real fim,fip,r_jk,z_jk,rt_jk,zt_jk,rp_jk,zp_jk,unused(1)
      real, allocatable :: fc(:,:),fs(:,:),values(:,:)
      external tpr_fourier_syn_batch

      nk = njk/nj
      unused(1) = 0.
!$omp parallel private(i,jk,l,fim,fip,r_jk,z_jk,rt_jk,zt_jk,
!$omp& rp_jk,zp_jk,fc,fs,values,ierr)
      allocate(fc(lmnv,3),fs(lmnv,3),values(njk,6),stat=ierr)
      if (ierr /= 0) call tpr_allocation_failure(
     &     'INTEXT_PARITY_HALF WORK',ierr)
!$omp do schedule(static)
      do i = 1,ni
        do l = 1,lmnv
          if (i == 1) then
            if (mx(l) == 0) then
              fr(l,1) = 0.5 * (frv(l,1)+frv(l,0))
              fz(l,1) = 0.5 * (fzv(l,1)+fzv(l,0))
            else if (mod(abs(mx(l)),2) == 0) then
              fr(l,1) = 0.5 * frv(l,1)
              fz(l,1) = 0.5 * fzv(l,1)
            else
              fim = sqrt(0.5)
              fr(l,1) = fim * frv(l,1)
              fz(l,1) = fim * fzv(l,1)
            end if
          else
            if (mod(abs(mx(l)),2) == 0) then
              fip = 0.5
              fim = 0.5
            else
              fip = 0.5 * sqrt((i-.5)/i)
              fim = 0.5 * sqrt((i-.5)/(i-1))
            end if
            fr(l,i) = fip*frv(l,i) + fim*frv(l,i-1)
            fz(l,i) = fip*fzv(l,i) + fim*fzv(l,i-1)
          end if
          fc(l,1) = fr(l,i)
          fc(l,2) = mx(l) * fz(l,i)
          fc(l,3) = -nx(l) * fz(l,i)
          fs(l,1) = fz(l,i)
          fs(l,2) = -mx(l) * fr(l,i)
          fs(l,3) = nx(l) * fr(l,i)
        end do
        call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnv,mx,nx,3,
     &       fc,unused,.true.,.false.,values(1,1))
        call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnv,mx,nx,3,
     &       unused,fs,.false.,.true.,values(1,4))
        do jk = 1,njk
          r_jk  = r(jk,i) + values(jk,1)
          zt_jk = values(jk,2)
          zp_jk = values(jk,3)
          z_jk  = z(jk,i) + values(jk,4)
          rt_jk = values(jk,5)
          rp_jk = values(jk,6)
          r(jk,i) = r_jk
          z(jk,i) = z_jk
          gttv(jk,i) = rt_jk*rt_jk + zt_jk*zt_jk
          gtpv(jk,i) = rt_jk*rp_jk + zt_jk*zp_jk
          gppv(jk,i) = rp_jk*rp_jk + zp_jk*zp_jk + r_jk*r_jk
        end do
      end do
!$omp end do
      deallocate(fc,fs,values)
!$omp end parallel
      end subroutine intext_parity_half
C-----------------------------------------------------------------------
C  18.12.89        LAST MODIFICATION 01.02.94     UHS: trgfun DATA   D
C-----------------------------------------------------------------------
C
      subroutine trgfun(njk,lmnl,ml,nl,pol,tor,tcos,tsin,tsss)

      implicit none
      integer njk,lmnl,ml(*),nl(*)
      real pol(*),tor(*),tcos(*),tsin(*),tsss(*)

C     Retain the legacy entry point. Lambda uses separable transforms.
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

      use tpr_param, only: nj,iunit_16,lradial_parity_half,
     &                     lrun_error,lscreen_trp,tpr_input_error
      use colamn, only: lam_ok,lam_singular,lam_no_memory
      use physeq, only: tpi
      implicit none
      integer lmnb,njk,lss,lmnl,ni,nper,nprocs,llampr,ml(lmnl),nl(lmnl),
     &     mmaxdf,nmaxdf,lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
      real sigmav(njk,0:ni),parpv(njk,0:ni),parpav(ni)
      real dtdp,s(0:*),ftp(*),fpp(*),civ(*),cjv(*),vvp(*),wmagv(*),
     &     fvl(lmnb,*),fvli(lmnb,0:*),tcos(*),tsin(*),tsss(*),
     &     zv(njk,0:*),zvt(njk,0:*),rvq(njk,0:*),rvqt(njk,0:*),
     &     vjac(njk,0:*),vl(njk,*),gttv(njk,0:*),gtpv(njk,0:*),
     &     gppv(njk,0:*),vbp(njk,0:*),vbt(njk,0:*),vbsq(njk,0:*),
     &     tsc(*),vlt(*),vlp(*),psivt(*),psivp(*),pgppv(*),pgttv(*),
     &     pgtpv(*),al(*),gla(*),dna(*),dnb(*)
      integer i,jk,l,nk,ierr
      integer surface_status,solve_status
      real dvol,sigovjac,psi_t,psi_p,unused(1)
      real, allocatable :: metric(:,:),lambda(:,:),fc(:,:)
      external lamnew,tpr_fourier_syn_batch

      nk = njk/nj
      unused(1) = 0.
      solve_status = lam_ok
!$omp parallel private(i,jk,dvol,sigovjac,psi_t,psi_p,
!$omp& metric,lambda,fc,ierr,surface_status)
!$omp& reduction(max:solve_status)
      allocate(metric(njk,3),lambda(njk,3),fc(max(1,lmnl),2),stat=ierr)
C     All threads must reach the worksharing loop, even on failure.
      if (ierr /= 0) solve_status = lam_no_memory
!$omp do schedule(static)
      do i = 1,ni
        if (solve_status == lam_no_memory) cycle
        if (lradial_parity_half) then
          do jk = 1,njk
            sigovjac = sigmav(jk,i) / vjac(jk,i)
            metric(jk,1) = gppv(jk,i)*sigovjac
            metric(jk,2) =-gtpv(jk,i)*sigovjac
            metric(jk,3) = gttv(jk,i)*sigovjac
          end do
        else
          do jk = 1,njk
            sigovjac = sigmav(jk,i) / vjac(jk,i)
            metric(jk,1) = 0.5*(gppv(jk,i)+gppv(jk,i-1))*sigovjac
            metric(jk,2) =-0.5*(gtpv(jk,i)+gtpv(jk,i-1))*sigovjac
            metric(jk,3) = 0.5*(gttv(jk,i)+gttv(jk,i-1))*sigovjac
          end do
        end if
        call lamnew(i,ni,njk,lmnl,lss,nper,mmaxdf,nmaxdf,0,ftp,
     &       fpp,ml,nl,fvl,fvli,tcos,tsin,tsc,lsx,metric(1,3),
     &       metric(1,2),metric(1,1),lmnb,al,gla,dna,dnb,surface_status)
        if (surface_status /= lam_ok) then
          solve_status = surface_status
          cycle
        end if

        if (lmnl > 0) then
          fc(1:lmnl,1) = ml*fvl(1:lmnl,i)
          fc(1:lmnl,2) = -nl*fvl(1:lmnl,i)
        end if
        call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnl,ml,nl,2,
     &       fc,unused,.true.,.false.,lambda(1,2))
        call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnl,ml,nl,1,
     &       unused,fvl(1,i),.false.,.true.,lambda(1,1))
        vl(:,i) = lambda(:,1)

        civ(i) = 0.
        cjv(i) = 0.
        vvp(i) = 0.
        wmagv(i) = 0.
        parpav(i) = 0.
        dvol = (s(i)-s(i-1))*dtdp
        do jk = 1,njk
          psi_t = ftp(i) + lambda(jk,2)
          psi_p = -fpp(i) + lambda(jk,3)
          vbp(jk,i) = metric(jk,1)*psi_t+metric(jk,2)*psi_p
          vbt(jk,i) = -(metric(jk,2)*psi_t+metric(jk,3)*psi_p)
          vbsq(jk,i) =
     &      (vbp(jk,i)*psi_t-vbt(jk,i)*psi_p)/vjac(jk,i)
     &      /sigmav(jk,i)
          civ(i) = civ(i) - dtdp*vbp(jk,i)
          cjv(i) = cjv(i) + dtdp*vbt(jk,i)
          vvp(i) = vvp(i) - dtdp*vjac(jk,i)
          wmagv(i) = wmagv(i) + 0.5*vbsq(jk,i)*vjac(jk,i)*dvol
          parpav(i) = parpav(i) + dtdp*vjac(jk,i)*parpv(jk,i)
        end do
      end do
!$omp end do
      if (allocated(metric)) deallocate(metric)
      if (allocated(lambda)) deallocate(lambda)
      if (allocated(fc)) deallocate(fc)
!$omp end parallel

C     Only the caller thread may report a failed case to the host.
      if (solve_status == lam_no_memory) then
        lrun_error = .true.
        write (iunit_16,*) 'Lambda workspace allocation failed'
        if (lscreen_trp) write (6,*)
     &     'Lambda workspace allocation failed'
        return
      else if (solve_status == lam_singular) then
        call tpr_input_error('LAMNEW: singular linear system')
        return
      end if

      if (llampr == 1) then
        do i = 1,ni
          do l = 1,lmnl
            write (iunit_16,1000) i,l,ml(l),nl(l),fvl(l,i),fvli(l,i)
          end do
        end do
      end if
 1000 format (1x,'FVL',4i3,1p2e12.4)
      end subroutine lamcal_trp
C-----------------------------------------------------------------------
C  15.02.88          LAST MODIFICATION 15.06.16  UHS:  LAMNEW DATA D
C-----------------------------------------------------------------------
C
      subroutine LAMNEW(I,ni,njk,lmnl,lss,nper,mmaxdf,nmaxdf,llampr,ftp,
     &                  fpp,ml,nl,fvl,fvli,tcos,tsin,tsc,lsx,pgttv,
     &                  pgtpv,pgppv,lmnb,al,gla,dna,dnb,solve_status)

C     Solve the Fourier Galerkin system for lambda on one surface.
C     On failure the caller must skip reconstruction for this surface.
      use tpr_param, only: nj,iunit_16,tpr_mode_product
      use colamn, only: lam_ok,lam_singular,lam_no_memory
      use physeq, only: tpi
      use triggs, only: msx,nsx
      implicit none
      integer lmnb,njk,lss,lmnl,i,ni,nper,llampr,ml(lmnl),nl(lmnl),
     &     mmaxdf,nmaxdf,lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
      real ftp(*),fpp(*),fvl(lmnb,*),fvli(lmnb,0:*),tcos(*),
     &     tsin(*),tsc(*),pgttv(njk),pgtpv(njk),pgppv(njk),al(*),
     &     gla(*),dna(*),dnb(*)
      integer l,lc,lr,ld,lp,nk,attempt,info,nneg,nzero,lwork,ierr_ln
      integer, intent(out) :: solve_status
      integer, allocatable :: ipiv(:)
      real fpp2,ftp2,unused(1)
      real, allocatable :: gla_loc(:,:),metric_modes(:,:)
      real, allocatable :: rhs_loc(:),rhs_modes(:,:)
      real, allocatable :: al_loc(:,:),work(:),fields(:,:)
      external tpr_fourier_anl_batch,tpr_dpotrf,tpr_dpotrs,
     &         tpr_dsytrf_inertia,tpr_dsytrs

      solve_status = lam_ok
      if (lmnl == 0) return
      nk = njk/nj
      unused(1) = 0.
      allocate(fields(njk,3),al_loc(lmnl,lmnl),gla_loc(3,lss),
     &         metric_modes(lss,3),rhs_loc(lmnl),rhs_modes(lmnl,2),
     &         stat=ierr_ln)
      if (ierr_ln /= 0) then
        solve_status = lam_no_memory
        return
      end if
      fields(:,1) = pgppv
      fields(:,2) = pgtpv
      fields(:,3) = pgttv
      call tpr_fourier_anl_batch(nj,nk,nper,tpi,1.,lss,msx,nsx,3,
     &     fields,.true.,.false.,metric_modes,unused)
      gla_loc = transpose(metric_modes)
      ftp2 = 2.*ftp(i)
      fpp2 = 2.*fpp(i)
      fields(:,1) = ftp2*pgppv-fpp2*pgtpv
      fields(:,2) = -fpp2*pgttv+ftp2*pgtpv
      call tpr_fourier_anl_batch(nj,nk,nper,tpi,1.,lmnl,ml,nl,2,
     &     fields,.true.,.false.,rhs_modes,unused)

C     The factor overwrites the upper triangle. Assemble it again only
C     when the Cholesky solve requires the indefinite fallback.
      do attempt = 1,2
        rhs_loc = ml*rhs_modes(:,1)-nl*rhs_modes(:,2)
        do lr = 1,lmnl
          do lc = 1,lr
            ld = lsx(ml(lc)-ml(lr),(nl(lc)-nl(lr))/nper,0)
            lp = lsx(ml(lc)+ml(lr),(nl(lc)+nl(lr))/nper,0)
            al_loc(lc,lr) = -(
     &          tpr_mode_product(ml(lc),ml(lr)) *
     &          (gla_loc(1,ld)+gla_loc(1,lp))
     &        - tpr_mode_product(ml(lc),nl(lr)) *
     &          (gla_loc(2,ld)+gla_loc(2,lp))
     &        - tpr_mode_product(ml(lr),nl(lc)) *
     &          (gla_loc(2,ld)+gla_loc(2,lp))
     &        + tpr_mode_product(nl(lc),nl(lr)) *
     &          (gla_loc(3,ld)+gla_loc(3,lp)))
          end do
        end do
        if (attempt == 1) then
          call tpr_dpotrf('U',lmnl,al_loc,lmnl,info)
          if (info == 0) then
            call tpr_dpotrs('U',lmnl,1,al_loc,lmnl,rhs_loc,lmnl,info)
            if (info == 0) exit
          end if
        else
          lwork = max(1,64*lmnl)
          allocate(ipiv(lmnl),work(lwork),stat=ierr_ln)
          if (ierr_ln /= 0) then
            solve_status = lam_no_memory
            return
          end if
          call tpr_dsytrf_inertia('U',lmnl,al_loc,lmnl,ipiv,work,
     &                            lwork,nneg,nzero,info)
          if (info /= 0 .or. nzero > 0) then
            solve_status = lam_singular
            return
          end if
          call tpr_dsytrs('U',lmnl,1,al_loc,lmnl,ipiv,rhs_loc,lmnl,info)
          if (info /= 0) then
            solve_status = lam_singular
            return
          end if
        end if
      end do

      fvl(1:lmnl,i) = rhs_loc
      if (i <= ni .and. llampr == 1) then
        do l = 1,lmnl
          write (iunit_16,1000) i,l,ml(l),nl(l),fvl(l,i),fvli(l,i)
        end do
      end if
 1000 format (1x,'FVL',4i3,1p2e12.4)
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
      USE tpr_param, ONLY: LFRZ_MMAX, iunit_16, lscreen_trp,
     &                     leq_check_only
      implicit none
C
C.. Formal Arguments ..
      integer njk,nmin,nmax,ni,lmnb,ivac,mmaxdf,nmaxdf,mb(*),nb(*)
     &       ,lfrz(0:LFRZ_MMAX,-nmaxdf:nmaxdf),lmeshv
     &
!     &        lfrz(0:36,nmin:nmax)
      real dsvac,s(0:*),vvp(*),ftp(*),fpp(*),civ(*),cjv(*),civp(*),
     &     cjvp(*),pth(*),pvpi(*),equiv(*),pvp(*),pol(*),tor(*),
     &     tcos(*),tsin(*),rpvi(*),vpvi(*),zpvi(*),rtpvi(*),
     &     vtpvi(*),ztpvi(*),rppvi(*),vppvi(*),zppvi(*),rspvi(*),
     &     vspvi(*),zspvi(*),rstpvi(*),vstpvi(*),zstpvi(*),rsppvi(*),
     &     vsppvi(*),zsppvi(*)
      real, dimension(ni) :: parpav ,parpvi
C
C.. Local Scalars ..
      integer I,jk,m,n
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
      intrinsic ABS, MAX, REAL, exp
C
C ... Executable Statements ...
C
C
C
!$omp parallel do schedule(static) private(tsi,ftpi,fppi,equin)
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
!$omp end parallel do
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
      if (.not. leq_check_only) then
        IF (lscreen_trp) write (6,1002)
        write (iunit_16,1002)
        do I = 1,NI-1
 1003     format (1x,i3,1pe19.7,1p6e14.4)
          IF (lscreen_trp) write (6,1003)
     &      I, VVP(I),PVP(I),PVPI(I),-PARPVI(I)/VVPH(I),CJVP(I),CIVP(I),
     &      EQUIV(I)
          write (iunit_16,1003)
     &      I, VVP(I),PVP(I),PVPI(I),-PARPVI(I)/VVPH(I),CJVP(I),CIVP(I),
     &      EQUIV(I)
        end do
      end if
C
C     reinitialise lfrz array
C
!      do m = 0,36
      do m = 0,LFRZ_MMAX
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
