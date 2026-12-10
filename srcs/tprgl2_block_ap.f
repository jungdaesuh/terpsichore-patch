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

C     Map the uniform VMEC grid to Boozer angles and project the fields.
      use tpr_param, only: iunit_16,lscreen_trp,tpr_input_error,
     &                     tpr_allocation_failure
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      integer njk,lmnb,lmnb0,ni,nj,lmnl,nper,lvmtpr,mb(lmnb),nb(lmnb),
     &        ml(*),nl(*)
      real tpi,dtdp,dph,dth,fpp(*),ftp(*),cjv(*),civ(*),tsin(*),
     &     tcos(*),vbp(njk,0:*),vbt(njk,0:*),vbsq(njk,0:*),
     &     vjac(njk,0:*),r(njk,0:*),z(njk,0:*),vl(njk,*),phv(njk,*),
     &     fvl(lmnb,*),fr(lmnb,*),fz(lmnb,*),fphv(lmnb,*),fphvt(lmnb,*),
     &     fphvp(lmnb,*),fbsq(lmnb,*),fbjac(lmnb,0:*),fvalf(*),fvgam(*),
     &     fvb(*),fvq(*),valft(*),vgamt(*),valf(*),vgam(*),vjtobj(*),
     &     thv(*),vq(*),sqgbsq(*)
      real sigmav(njk,0:ni),parpv(njk,0:ni),perpv(njk,0:ni),
     &     tauv(njk,0:ni)
      real fsigmb(lmnb,ni),fgparp(lmnb,ni),fgperp(lmnb,ni),
     &     ftaub(lmnb,ni)
      integer i,l,nk,nbpfp,ierr_v
      real theta(njk),phi(njk),mapping_norm(ni),unused(1)
      real, allocatable :: field(:,:),bv(:,:),qmode(:),q(:)
      real, allocatable :: angles_t(:),angles_p(:),deriv(:,:),jac(:)
      real, allocatable :: weighted(:,:),weighted_z(:),proj(:,:)
      external tpr_fourier_anl_batch,tpr_fourier_syn,
     &         tpr_fourier_syn_batch,tpr_vmtobo_project

      nk = njk/nj
      lmnb0 = 0
      do l = 1,lmnb
        if (mb(l) == 0 .and. nb(l) == 0) lmnb0 = l
      end do
      if (lmnb0 == 0) then
        call tpr_input_error('Boozer table lacks the axis mode')
        return
      end if

      fbjac(:,0) = 0.
      do i = 1,ni
        mapping_norm(i) = fpp(i)*cjv(i)-ftp(i)*civ(i)
        if (.not.ieee_is_finite(mapping_norm(i)) .or.
     &      mapping_norm(i) == 0.) then
          call tpr_input_error('invalid Boozer mapping denominator')
          return
        end if
      end do
      do i = 1,njk
        theta(i) = dth * mod(i-1,nj) * tpi
        phi(i) = dph * ((i-1)/nj) * tpi / nper
      end do

      unused(1) = 0.
!$omp parallel private(i,field,bv,qmode,q,angles_t,angles_p,deriv,
!$omp& jac,weighted,weighted_z,proj,ierr_v)
      allocate(field(njk,2),bv(lmnb,2),qmode(lmnb),q(njk),
     &         angles_t(njk),angles_p(njk),deriv(njk,2),jac(njk),
     &         weighted(njk,9),weighted_z(njk),proj(lmnb,9),stat=ierr_v)
      if (ierr_v /= 0) call tpr_allocation_failure('VMTOBO WORK',ierr_v)
!$omp do schedule(static)
      do i = 1,ni
        block
          integer l,ll,lb
          real norm,fppi,ftpi,two

          field(:,1) = vbp(:,i)
          field(:,2) = vbt(:,i)
          call tpr_fourier_anl_batch(nj,nk,nper,tpi,2.*dtdp,lmnb,
     &         mb,nb,2,field,.true.,.false.,bv,unused)
          do l = 1,lmnb
            qmode(l) = 0.
            if (nb(l) /= 0) then
              qmode(l) = -bv(l,1)/nb(l)
            else if (mb(l) /= 0) then
              qmode(l) = bv(l,2)/mb(l)
            end if
          end do
          call tpr_fourier_syn(nj,nk,nper,tpi,lmnb,mb,nb,
     &         unused,qmode,.false.,.true.,q)

          fppi = fpp(i)
          ftpi = ftp(i)
          norm = mapping_norm(i)
          angles_t = theta + (fppi*q-civ(i)*vl(:,i))/norm
          angles_p = phi + (ftpi*q-cjv(i)*vl(:,i))/norm
          phv(:,i) = phi
          jac = sigmav(:,i)*vjac(:,i)*vbsq(:,i)/norm

          bv = 0.
          do ll = 1,lmnl
            lb = merge(ll,ll+1,ll<lmnb0)
            bv(lb,1) = mb(lb)*(fppi*qmode(lb)-civ(i)*fvl(ll,i))/norm
            bv(lb,2) = mb(lb)*(ftpi*qmode(lb)-cjv(i)*fvl(ll,i))/norm
          end do
          call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,2,
     &         bv,unused,.true.,.false.,deriv)

          weighted(:,1) = r(:,i)*jac
          weighted_z = z(:,i)*jac
          weighted(:,2) = vbsq(:,i)*jac
          weighted(:,3) = vjac(:,i)
          weighted(:,4) = -deriv(:,2)
          weighted(:,5) = 1.+deriv(:,1)
          weighted(:,6) = sigmav(:,i)*jac
          weighted(:,7) = tauv(:,i)*jac
          weighted(:,8) = vjac(:,i)*parpv(:,i)
          weighted(:,9) = vjac(:,i)*perpv(:,i)
          call tpr_vmtobo_project(njk,lmnb,mb,nb,angles_t,angles_p,9,
     &         weighted,1,weighted_z,proj,fz(1,i))

          do l = 1,lmnb
            two = merge(1.,2.,l == lmnb0)
            fr(l,i) = dtdp*proj(l,1)*two
            fz(l,i) = dtdp*fz(l,i)*two
            fbsq(l,i) = dtdp*proj(l,2)*two
            fbjac(l,i) = dtdp*proj(l,3)*two
            fphvt(l,i) = dtdp*proj(l,4)*two
            fphvp(l,i) = dtdp*proj(l,5)*two
            fsigmb(l,i) = dtdp*proj(l,6)*two
            ftaub(l,i) = dtdp*proj(l,7)*two
            fgparp(l,i) = dtdp*proj(l,8)*two
            fgperp(l,i) = dtdp*proj(l,9)*two
            fphv(l,i) = 0.
            if (mb(l) /= 0) then
              fphv(l,i) = +1./mb(l)*fphvt(l,i)
            else if (nb(l) /= 0) then
              fphv(l,i) = -1./nb(l)*fphvp(l,i)
            end if
          end do
        end block
      end do
!$omp end do
      deallocate(field,bv,qmode,q,angles_t,angles_p,deriv,jac,
     &           weighted,weighted_z,proj)
!$omp end parallel

      if (lvmtpr == 1) then
        do i = 1,ni
          if (i > 4 .and. i <= ni-5) cycle
          do l = 1,lmnb
            nbpfp = nb(l)/nper
            write (iunit_16,1000)
     &        i,l,mb(l),nbpfp,fr(l,i),fz(l,i),fphv(l,i),fbsq(l,i)
            if (lscreen_trp) write (6,1000)
     &        i,l,mb(l),nbpfp,fr(l,i),fz(l,i),fphv(l,i),fbsq(l,i)
          end do
        end do
      end if
 1000 format (1x,'BOFOU',4i3,1p4e15.6)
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
      USE tpr_param, ONLY: LFRZ_EQ_MMAX, iunit_16, nj,
     &                     lradial_v1_sqrt_s, lradial_parity_half,
     &                     leq_check_only, tpr_allocation_failure
      use physeq, only: tpi
      implicit none
C
C.. Formal Arguments ..
      integer nmin,nmax,njk,lmnb,ni,mm,nper,lmetpr,mb(*),nb(*),
     &        lfrz(0:LFRZ_EQ_MMAX,nmin:nmax)
      real rplmin,tsin(*),tcos(*),ri(njk,0:*),zi(njk,0:*),
     &     phvi(njk,0:*),fr(lmnb,*),fz(lmnb,*),fphv(lmnb,*),
     &     fri(lmnb,0:*),fzi(lmnb,0:*),fphvi(lmnb,0:*)
C
C.. Local Scalars ..
      integer i,l,m,n,nk,ierr_ex
      real FIM,FIP,frzpmx,unused(1)
      real, allocatable :: fs(:,:),values(:,:)
C
C.. Intrinsic Functions ..
      intrinsic MAX, abs
      external tpr_fourier_syn,tpr_fourier_syn_batch
C
C ... Executable Statements ...
C
C
      if (leq_check_only .and.
     &    (lradial_v1_sqrt_s .or. lradial_parity_half)) return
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
          do I = 0,min(4,ni)
C--sh-000831   51    CONTINUE
 1001       format ('FR/ZI:',1p3e15.6,4i4)
            write (iunit_16,1001)
     &            FRI(L,I), FZI(L,I), FPHVI(L,I), L, MB(L), NB(L), I
          end do
          do I = max(0,ni-4),NI
            write (iunit_16,1001)
     &            FRI(L,I), FZI(L,I), FPHVI(L,I), L, MB(L), NB(L), I
          end do
        end if
C
      end do

      nk = njk/nj
      unused(1) = 0.
!$omp parallel private(i,fs,values,ierr_ex)
      allocate(fs(lmnb,2),values(njk,3),stat=ierr_ex)
      if (ierr_ex /= 0) call tpr_allocation_failure('EXTINT WORK',
     &     ierr_ex)
!$omp do schedule(static)
      do i = 0,ni
          fs(:,1) = fzi(:,i)
          fs(:,2) = fphvi(:,i)
          call tpr_fourier_syn(nj,nk,nper,tpi,lmnb,mb,nb,fri(1,i),
     &         unused,.true.,.false.,values(1,1))
          call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,2,
     &         unused,fs,.false.,.true.,values(1,2))
          ri(:,i) = ri(:,i) + values(:,1)
          zi(:,i) = zi(:,i) + values(:,2)
          phvi(:,i) = phvi(:,i) + values(:,3)
      end do
!$omp end do
      deallocate(fs,values)
!$omp end parallel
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
      use tpr_param, only: nj, lradial_v1_sqrt_s, lradial_parity_half,
     &                     tpr_allocation_failure
      use physeq, only: nper,tpi
      implicit none
C
C.. Formal Arguments ..
      integer njk,lmnb,ni,mb(lmnb),nb(lmnb)
      real s(0:*),fpp(*),ftp(*),cjv(*),civ(*),tsin(*),tcos(*),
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
      integer i,jk,nk,ierr_m
      logical lhalf_deriv
      real unused(1)
      real, allocatable :: fc(:,:),fs(:,:),values(:,:)
      real, allocatable :: phvt_loc(:),phvp_loc(:)
      external tpr_fourier_syn_batch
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
      nk = njk/nj
      lhalf_deriv = lradial_v1_sqrt_s .or. lradial_parity_half
      unused(1) = 0.
!$omp parallel private(i,jk,fc,fs,values,phvt_loc,phvp_loc,ierr_m)
      allocate(fc(lmnb,10),fs(lmnb,6),values(njk,16),
     &         phvt_loc(njk),phvp_loc(njk),stat=ierr_m)
      if (ierr_m /= 0) call tpr_allocation_failure('METRIC WORK',ierr_m)
!$omp do schedule(static)
      do i = 1,ni
        block
          integer l,i1,i2,i3
          real sh,x1,x2,x3,w1,w2,w3,power,a1,a2,a3
          real phvsjk,rsjk,zsjk,tsi

          fc(:,1) = fr(:,i)
          fc(:,2) = fbsq(:,i)
          fc(:,3) = fgparp(:,i)
          fc(:,4) = fgperp(:,i)
          fc(:,5) = fsigmb(:,i)
          fc(:,6) = mb*fz(:,i)
          fc(:,7) = -nb*fz(:,i)
          fc(:,8) = mb*fphv(:,i)
          fc(:,9) = -nb*fphv(:,i)
          fs(:,1) = fz(:,i)
          fs(:,2) = -mb*fr(:,i)
          fs(:,3) = nb*fr(:,i)
          fs(:,4) = fphv(:,i)
          if (lhalf_deriv) then
            sh = 0.5 * (s(i)+s(i-1))
            i1 = max(1,min(i-1,ni-2))
            i2 = i1+1
            i3 = i1+2
            x1 = 0.5 * (s(i1)+s(i1-1))
            x2 = 0.5 * (s(i2)+s(i2-1))
            x3 = 0.5 * (s(i3)+s(i3-1))
            w1 = (2.*sh-x2-x3) / ((x1-x2)*(x1-x3))
            w2 = (2.*sh-x1-x3) / ((x2-x1)*(x2-x3))
            w3 = (2.*sh-x1-x2) / ((x3-x1)*(x3-x2))
            do l = 1,lmnb
              power = 0.5 * mod(abs(mb(l)),2)
              a1 = w1 * (sh/x1)**power
              a2 = w2 * (sh/x2)**power
              a3 = w3 * (sh/x3)**power
              fc(l,10) = a1*fr(l,i1)+a2*fr(l,i2)+a3*fr(l,i3)
     &                 + power*fr(l,i)/sh
              fs(l,5) = a1*fz(l,i1)+a2*fz(l,i2)+a3*fz(l,i3)
     &                + power*fz(l,i)/sh
              fs(l,6) = a1*fphv(l,i1)+a2*fphv(l,i2)+a3*fphv(l,i3)
     &                + power*fphv(l,i)/sh
            end do
            call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,10,
     &           fc,unused,.true.,.false.,values(1,1))
            call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,6,
     &           unused,fs,.false.,.true.,values(1,11))
            z(:,i) = values(:,11)
            rt(:,i) = values(:,12)
            rp(:,i) = values(:,13)
            phv(:,i) = phv(:,i) + values(:,14)
          else
            call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,9,
     &           fc,unused,.true.,.false.,values(1,1))
            call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,4,
     &           unused,fs,.false.,.true.,values(1,10))
            z(:,i) = values(:,10)
            rt(:,i) = values(:,11)
            rp(:,i) = values(:,12)
            phv(:,i) = phv(:,i) + values(:,13)
            tsi = 1. / (s(i)-s(i-1))
          end if
          r(:,i) = values(:,1)
          bsq(:,i) = values(:,2)
          gparp(:,i) = values(:,3)
          gperp(:,i) = values(:,4)
          sigmab(:,i) = values(:,5)
          zt(:,i) = values(:,6)
          zp(:,i) = values(:,7)
          phvt_loc = values(:,8)
          phvp_loc = 1. + values(:,9)
C
        do JK = 1,NJK
C
C     S - DIFFERENCING (DEFAULT) OR HALF-GRID SQRT(S) DERIVATIVES
C
          if (lhalf_deriv) then
            RSJK = values(JK,10)
            ZSJK = values(JK,15)
            PHVSJK = values(JK,16)
          else
            RSJK = (RI(JK,I)-RI(JK,I-1)) * TSI
            ZSJK = (ZI(JK,I)-ZI(JK,I-1)) * TSI
            PHVSJK = (PHVI(JK,I)-PHVI(JK,I-1)) * TSI
          end if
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
     &      (rt(jk,i)*rt(jk,i)+rsq(jk,i)*phvt_loc(jk)*phvt_loc(jk)+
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
     &      (rsjk*rt(jk,i)+
     &       rsq(jk,i)*phvsjk*phvt_loc(jk)+zsjk*zt(jk,i)) /
     &      bjac(jk,i)
          GSPL(JK,I) =
     &      (rsjk*rp(jk,i)+
     &       rsq(jk,i)*phvsjk*phvp_loc(jk)+zsjk*zp(jk,i)) /
     &      bjac(jk,i)
          GSSL(JK,I) =
     &      (rsjk*rsjk+rsq(jk,i)*phvsjk*phvsjk+zsjk*zsjk) / bjac(jk,i)
C
C--THE BOOZER JACOBIAN COMPUTED FROM THE GEOMETRY STORED IN vjac.
          vjac(jk,i) =
     &      r(jk,i) *
     &      (rsjk*(phvt_loc(jk)*zp(jk,i)-phvp_loc(jk)*zt(jk,i))+
     &       phvsjk*(zt(jk,i)*rp(jk,i)-zp(jk,i)*rt(jk,i))+
     &       zsjk*(rt(jk,i)*phvp_loc(jk)-rp(jk,i)*phvt_loc(jk)))
C          vjac(jk,i) = 0.5 *
C     $ (rsqsjk * (phvt_loc(jk) * zp(jk,i) - phvp_loc(jk) * zt(jk,i))
C     $ +phvsjk * (  zt(jk,i) * rsqph   - zp(jk,i) * rsqth)
C     $ +zsjk * (   rsqth * phvp_loc(jk) - rsqph * phvt_loc(jk)))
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
          if (i == ni) then
            phvt(1:njk) = phvt_loc
            phvp(1:njk) = phvp_loc
          end if
        end block
      end do
!$omp end do
      deallocate(fc,fs,values,phvt_loc,phvp_loc)
!$omp end parallel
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
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      USE tpr_param, ONLY: LFRZ_EQ_MMAX, lradial_v1_sqrt_s,
     &                     lradial_parity_half, leq_gate_strict,
     &                     leq_check_only, insol_eq, eq_check_status,
     &                     eq_check_min_vp, eq_check_max_vp,
     &                     eq_check_pp1, eq_check_pvpi1, eq_check_equi1,
     &                     tpr_format_sci, tpr_input_error,
     &                     tpr_allocation_failure, iunit_16,
     &                     lscreen_trp, nj
      use physeq, only: nper,tpi
      implicit none
C
C.. Formal Arguments ..
      integer :: njk,nmin,nmax,lmnb,lmnb0,ni,mm,lcurrf,lvmtpr,lpress
      integer, dimension(0:LFRZ_EQ_MMAX,nmin:nmax) :: lfrz
      real, dimension(ni)  :: ci   ,cj    ,cip    ,cjp    ,pp    ,wmag
     &                       ,vp   ,cipi  ,cjpi   ,pvpi   ,pth   ,ppi
     &                       ,equi ,civ   ,cjv    ,vvp
      real, dimension(*)    :: tsin,tcos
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
      integer I,JK,L,m,mboo,n,nk,ierr_vp,ierr_bo
      real difjac,dvol,equin,fppi,ftpi,tds,tsi,djpboo,unused_bo(1)
      real vp_ratio,min_vp_ratio,max_vp_ratio,max_vp_dev
      real pp1,pvpi1,equi1
      logical vp_finite,pp1_flip,equi_warn,equi_strict
      character(len=16) :: eq_status
      character(len=24) :: s_minvp,s_maxvp,s_pp1,s_pvpi1,s_equi1
      character(len=200) :: eq_line
C
C.. Local Arrays ..
C     VPH(I) IS THE HALF MESH VP ON THE CELL [S(I),S(I+1)].  IT IS KEPT
C     PER ROW BECAUSE THE LISTING BELOW DIVIDES PARPVI(I) BY IT AFTER
C     THE FILL LOOP HAS ENDED; A SCALAR WOULD HOLD ONLY THE LAST CELL'S
C     VALUE FOR EVERY PRINTED ROW.
      real, dimension(ni)        :: VPH
      real, allocatable          :: vp_geom(:)
      real, allocatable          :: fc_bo(:,:),fs_bo(:,:),fields_bo(:,:)
C
C.. External Calls ..
      external mercie_sep,tpr_fourier_anl_batch,
     &         tpr_fourier_syn_batch
C
C.. Intrinsic Functions ..
      intrinsic ABS, MAX, MIN
C
!
C ... Executable Statements ...
C
C     Regularization belongs to this case, not an earlier host call.
      djpboo = max(djp,1.0e-16)
      nk = njk/nj
      fsigbs(:,0) = 0.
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
      if (.not. leq_check_only) then
        if (LCURRf .ne. 2) then
 2000     format (/'************** CI/J FROM BP/T *******************')
          write (iunit_16,2000)
        end if
        if (LCURRf .eq. 2) then
 2001     format (/'************** CI/J FROM VMEC *******************')
          write (iunit_16,2001)
        end if
      end if
!$omp parallel do schedule(static) private(jk,dvol)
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
!$omp end parallel do
 1033 format (
     &'DIFFERENTIAL VOLUMES FROM GEOMETRIC AND MAGNETIC BOOZER J',
     &'ACOBIANS'
     &)
C
      if (.not. leq_check_only) then
        write (iunit_16,1033)
        do i = 1,ni
 1034     format (23x,1p1e13.6,5x,1p1e13.6)
          write (iunit_16,1034) pvpi(i), vp(i)
        end do
      end if
      if (insol_eq .eq. 0) then
        allocate (vp_geom(ni), stat=ierr_vp)
        if (ierr_vp .ne. 0) call tpr_allocation_failure(
     &       'BOPHYS VP_GEOM', ierr_vp)
        vp_geom(1:ni) = pvpi(1:ni)
      end if
C
      if (.not. leq_check_only) then
        mboo = 0
        do m = 0,mm
          do n = nmin,nmax
            mboo = mboo + lfrz(m,n)
          end do
        end do
 1036   format (
     &/
     &'Modes in the Boozer Table in which R,Z,Phi Fourier Amplit',
     &'ude exceeds:'
     &,/25x,1p1e13.5,3x,i4,/)
        write (iunit_16,1036) rplmin, mboo
        do n = nmin,nmax
 1037     format (5x,37i2,i6)
 1038     format (5x,101i2,i6)
          if (mm .le. 36) then
            write (iunit_16,1037) (lfrz(m,n), m = 0,36), n
          else
            write (iunit_16,1038) (lfrz(m,n), m = 0,LFRZ_EQ_MMAX), n
          end if
        end do
      end if
C
!$omp parallel do schedule(static) private(tsi,ftpi,fppi,equin)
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
!$omp end parallel do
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
      if (.not. leq_check_only) then
        if (lscreen_trp) write (6,1002)
        do I = 1,NI-1
 1003     format (1x,i3,1p7e13.4)
          if (lscreen_trp) write (6,1003)
     &      I, VP(I), PPI(I), PVPI(I),-PARPVI(I)/VPH(I),
     &      CJPI(I),CIPI(I), EQUI(I)
        end do
      end if
C
C     INTER/EXTRAPOLATION TO HALF GRID
C
      if (lpress .eq. 2) then
        do i = 1,ni-1
          ppi(i) = pvpi(i)
        end do
      end if
C
!$omp parallel do schedule(static) private(tds,jk)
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
        if (.not. leq_check_only) then
          do JK = 1,NJK
            BJACS(JK,I) = TDS*(BJAC(JK,I+1)-BJAC(JK,I-1))/BJAC(JK,I)
          end do
        end if
C
      end do
C
!$omp end parallel do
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
      if (insol_eq .eq. 0) then
        vp_finite = .true.
        min_vp_ratio = 0.0
        max_vp_ratio = 0.0
        max_vp_dev = 0.0
        do i = 1,ni
          if (.not. ieee_is_finite(vp_geom(i)) .or.
     &        .not. ieee_is_finite(vp(i)) .or. vp(i) .eq. 0.0) then
            vp_finite = .false.
          else if (abs(vp(i)) .lt. 1.0) then
            if (abs(vp_geom(i)) .gt. 0.25 * huge(1.0) * abs(vp(i))) then
              vp_finite = .false.
            end if
          end if
        end do
        if (vp_finite) then
          do i = 1,ni
            vp_ratio = vp_geom(i) / vp(i)
            if (.not. ieee_is_finite(vp_ratio) .or.
     &          abs(vp_ratio) .gt. 0.25 * huge(1.0)) then
              vp_finite = .false.
              exit
            end if
            if (i .eq. 1) then
              min_vp_ratio = vp_ratio
              max_vp_ratio = vp_ratio
              max_vp_dev = abs(vp_ratio - 1.0)
            else
              min_vp_ratio = min(min_vp_ratio, vp_ratio)
              max_vp_ratio = max(max_vp_ratio, vp_ratio)
              max_vp_dev = max(max_vp_dev, abs(vp_ratio - 1.0))
            end if
          end do
        end if
        deallocate (vp_geom)
        pp1 = pp(1)
        pvpi1 = pvpi(1)
        equi1 = equi(1)
        pp1_flip = .false.
        equi_warn = .false.
        equi_strict = .false.
        if (ieee_is_finite(pvpi1) .and. abs(pvpi1) .gt. 1.0e-12) then
          if (lpress .eq. 0) then
            if (.not. ieee_is_finite(pp1) .or.
     &          (pp1 .gt. 0.0 .and. pvpi1 .lt. 0.0) .or.
     &          (pp1 .lt. 0.0 .and. pvpi1 .gt. 0.0)) then
              pp1_flip = .true.
            end if
          end if
          if (.not. ieee_is_finite(equi1) .or.
     &        abs(equi1) .gt. 0.15) then
            equi_warn = .true.
          end if
          if (.not. ieee_is_finite(equi1) .or.
     &        abs(equi1) .gt. 0.25) then
            equi_strict = .true.
          end if
        end if
        if (.not. vp_finite .or. min_vp_ratio .le. 0.0) then
          eq_status = 'FOLDED_SURFACE'
        else if (pp1_flip) then
          eq_status = 'PP1_SIGN_FLIP'
        else if (max_vp_dev .gt. 0.05 .or. equi_warn) then
          eq_status = 'WARN'
        else
          eq_status = 'OK'
        end if
        if (.not. vp_finite) then
          min_vp_ratio = -1.0
          max_vp_ratio = -1.0
        end if
        eq_check_status = eq_status
        eq_check_min_vp = min_vp_ratio
        eq_check_max_vp = max_vp_ratio
        eq_check_pp1 = pp1
        eq_check_pvpi1 = pvpi1
        eq_check_equi1 = equi1
        call tpr_format_sci(min_vp_ratio, s_minvp)
        call tpr_format_sci(max_vp_ratio, s_maxvp)
        call tpr_format_sci(pp1, s_pp1)
        call tpr_format_sci(pvpi1, s_pvpi1)
        call tpr_format_sci(equi1, s_equi1)
        eq_line = 'TERPSICHORE EQ CHECK: STATUS=' //
     &    trim(eq_status) // ' MIN_VP_RATIO=' // trim(s_minvp) //
     &    ' MAX_VP_RATIO=' // trim(s_maxvp) // ' PP1=' //
     &    trim(s_pp1) // ' PVPI1=' // trim(s_pvpi1) //
     &    ' EQUI1=' // trim(s_equi1)
        write (iunit_16, 1045) trim(eq_line)
        if (lscreen_trp) write (6, 1045) trim(eq_line)
 1045   format (1x,a)
        if (leq_gate_strict) then
          if (.not. vp_finite .or. min_vp_ratio .le. 0.0) then
            call tpr_input_error(
     &        'TERPS_EQ_GATE=strict rejected FOLDED_SURFACE')
            return
          else if (pp1_flip) then
            call tpr_input_error(
     &        'TERPS_EQ_GATE=strict rejected PP1_SIGN_FLIP')
            return
          else if (max_vp_dev .gt. 0.20) then
            call tpr_input_error(
     &        'TERPS_EQ_GATE=strict rejected VP_RATIO deviation > 0.20')
            return
          else if (equi_strict) then
            call tpr_input_error(
     &        'TERPS_EQ_GATE=strict rejected |EQUI1| > 0.25')
            return
          end if
        end if
        if (leq_check_only) return
      end if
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
      unused_bo(1) = 0.
!$omp parallel private(i,fc_bo,fs_bo,fields_bo,ierr_bo)
      allocate(fc_bo(lmnb,3),fs_bo(lmnb,2),fields_bo(njk,3),
     &         stat=ierr_bo)
      if (ierr_bo /= 0) call tpr_allocation_failure('BOPHYS WORK',
     &     ierr_bo)
!$omp do schedule(static)
      do i = 1,ni
        block
          integer l
          real pmn,t7,t8

          vjac(:,i) = (fpp(i)*cj(i)-ftp(i)*ci(i))/bsq(:,i)
          if (lcurrf == 9) then
            sigbs(:,i) = sigmab(:,i)*(fpp(i)*gstl(:,i)+ftp(i)*gspl(:,i))
            fields_bo(:,1) = vjac(:,i)
            fields_bo(:,2) = sigbs(:,i)
C           Only the Jacobian cosine and radial field sine are used.
            call tpr_fourier_anl_batch(nj,nk,nper,tpi,2.*dtdp,lmnb,
     &           mb,nb,2,fields_bo,.true.,.true.,fc_bo,fs_bo)
            fphv(:,i) = fc_bo(:,1)
            fsigbs(:,i) = fs_bo(:,2)
          else
            call tpr_fourier_anl_batch(nj,nk,nper,tpi,2.*dtdp,lmnb,
     &           mb,nb,1,vjac(1,i),.true.,.false.,fphv(1,i),unused_bo)
            fsigbs(:,i) = 0.
          end if
          fphv(lmnb0,i) = 0.5*fphv(lmnb0,i)
          fsigbs(lmnb0,i) = 0.
          fparjp(:,i) = 0.

          do l = 1,lmnb
            pmn = mb(l)*fpp(i)-nb(l)*ftp(i)
            fs_bo(l,1) = -pmn*(fgparp(l,i)-fgperp(l,i))
            if (lcurrf /= 9 .and. (mb(l) /= 0 .or. nb(l) /= 0)) then
              pmn = pmn/(pmn*pmn+djpboo*(pmn+fpp(i))*(pmn+fpp(i)))
              fsigbs(l,i) = (pp(i)*fbjac(l,i)+fgparp(l,i))*pmn
              fparjp(l,i) = (mb(l)*ci(i)-nb(l)*cj(i))*pp(i)*fbjac(l,i)
     &                     /(cj(i)*fpp(i)-ci(i)*ftp(i))*pmn
            end if
            fpark(l,i) = (mb(l)*ci(i)-nb(l)*cj(i))*fsigbs(l,i)
     &                  /(cj(i)*fpp(i)-ci(i)*ftp(i))
          end do
          fpark(lmnb0,i) = (cj(i)*cip(i)-ci(i)*cjp(i))
     &                    /(cj(i)*fpp(i)-ci(i)*ftp(i))
          fparjp(lmnb0,i) = curfac*fpark(lmnb0,i)

          t7 = (cj(i)*fpp(i)-ci(i)*ftp(i))/(ftp(i)*ftp(i))
          t8 = cj(i)*cj(i)/(ftp(i)*ftp(i))
          gssu(:,i) = t7*sigmab(:,i)*gttl(:,i)-t8
          fc_bo(:,1) = ftaub(:,i)
          fc_bo(:,2) = fpark(:,i)
          fc_bo(:,3) = fparjp(:,i)
          call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,
     &         merge(2,3,lcurrf==9),fc_bo,unused_bo,.true.,.false.,
     &         fields_bo)
          taub(:,i) = fields_bo(:,1)
          parkur(:,i) = fields_bo(:,2)
          if (lcurrf == 9) then
            parjp(:,i) = parkur(:,i)/sigmab(:,i)
            call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,1,
     &           unused_bo,fs_bo,.false.,.true.,pphotj(1,i))
          else
            parjp(:,i) = fields_bo(:,3)
            fs_bo(:,2) = fsigbs(:,i)
            call tpr_fourier_syn_batch(nj,nk,nper,tpi,lmnb,mb,nb,2,
     &           unused_bo,fs_bo,.false.,.true.,fields_bo)
            pphotj(:,i) = fields_bo(:,1)
            sigbs(:,i) = fields_bo(:,2)
          end if
        end block
      end do
!$omp end do
      deallocate(fc_bo,fs_bo,fields_bo)
!$omp end parallel

C     Report differences in radial and mode order.
      if (lvmtpr == 1) then
        do i = 1,ni
          do l = 1,lmnb
            difjac = 2.*(fbjac(l,i)-fphv(l,i))/(vp(i)+vvp(i))
            if (abs(difjac) >= 1.e-06) then
              write (iunit_16,1006)
     &          i,mb(l),nb(l),vp(i),vvp(i),fbjac(l,i),fphv(l,i),difjac
            end if
          end do
        end do
      end if
 1006 format (1x,3i4,1p2e20.8,1p3e10.2)
      if (.not. (lradial_v1_sqrt_s .or. lradial_parity_half)) then
        do JK = 1,NJK
          SIGBS(JK,1) = 2.*SIGBS(JK,2) - SIGBS(JK,3)
        end do
      end if
C
      if (lpress .ne. -9) then
        call mercie_sep(ni,njk,lmnb,dtdp,ftp,fpp,ftpp,fppp,ci,cj,pp,
     &       cjp,cip,mb,nb,nj,nk,nper,tpi,gssu,fbjac,bjac,bjacs,parkur,
     &       parjp,sigmab,taub,sigbs,gparp,gperp,glm,bgradg)
      else
        bgradg = 0.
        glm = 0.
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
      real :: pmn
      external tpr_mercie_surface
C
C ... Executable Statements ...
C
      do i = 1,ni
        do jk = 1,njk
          bgradg(jk) = 0.
        end do
        do l = 1,lmnb
          pmn = mb(l) * fpp(i) - nb(l) * ftp(i)
          do jk = 1,njk
            bgradg(jk) = bgradg(jk) - pmn * fbjac(l,i) * tsin(jk,l)
          end do
        end do
        call tpr_mercie_surface(njk,dtdp,ftp(i),fpp(i),ftpp(i),fppp(i),
     &       ci(i),cj(i),pp(i),cjp(i),cip(i),gssu(1,i),bjac(1,i),
     &       bjacs(1,i),parkur(1,i),parjp(1,i),sigmab(1,i),taub(1,i),
     &       sigbs(1,i),gparp(1,i),gperp(1,i),bgradg,glm(i,1),
     &       glm(i,2),glm(i,3),glm(i,4))
      end do
      end subroutine mercie

      subroutine mercie_sep(ni,njk,lmnb,dtdp,ftp,fpp,ftpp,fppp,ci,cj,
     &                  pp,cjp,cip,mb,nb,nj,nk,nper,tpi,gssu,fbjac,bjac,
     &               bjacs,parkur,parjp,sigmab,taub,sigbs,gparp,gperp,
     &                  glm,bgradg)
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer                   :: njk,ni,lmnb,nj,nk,nper
      integer, dimension(lmnb)  :: mb    ,nb
      real                      :: dtdp,tpi
!
      real, dimension(lmnb,0:ni):: fbjac
      real, dimension(njk,0:ni) :: sigbs ,bjacs ,bjac  ,gssu
      real, dimension(njk,ni)   :: parkur,parjp ,sigmab,taub ,gparp
     &                            ,gperp
      real, dimension(njk)      :: bgradg
      real, dimension(ni+1)     :: ftp   ,fpp   ,fppp  ,ftpp
      real, dimension(ni)       :: ci    ,cj    ,cjp   ,cip  ,pp
      real, dimension(ni,4)     :: glm
C
C.. Local Scalars ..
      integer i
C
C.. External Calls ..
      external tpr_fourier_syn, tpr_mercie_surface
C
C ... Executable Statements ...
C
!$omp parallel do schedule(static)
      do i = 1,ni
        block
          real coeff(lmnb),gradient(njk),unused(1)
          coeff = -(mb*fpp(i)-nb*ftp(i))*fbjac(:,i)
          call tpr_fourier_syn(nj,nk,nper,tpi,lmnb,mb,nb,unused,coeff,
     &                         .false.,.true.,gradient)
          if (i == ni) bgradg = gradient
          call tpr_mercie_surface(njk,dtdp,ftp(i),fpp(i),ftpp(i),
     &         fppp(i),ci(i),cj(i),pp(i),cjp(i),cip(i),gssu(1,i),
     &         bjac(1,i),bjacs(1,i),parkur(1,i),parjp(1,i),sigmab(1,i),
     &         taub(1,i),sigbs(1,i),gparp(1,i),gperp(1,i),gradient,
     &         glm(i,1),glm(i,2),glm(i,3),glm(i,4))
        end block
      end do
!$omp end parallel do
      end subroutine mercie_sep

      recursive subroutine tpr_mercie_surface(njk,dtdp,ftp_i,fpp_i,
     &  ftpp_i,fppp_i,ci_i,cj_i,pp_i,cjp_i,cip_i,gssu_i,bjac_i,bjacs_i,
     &  parkur_i,parjp_i,sigmab_i,taub_i,sigbs_i,gparp_i,gperp_i,
     &  gradient,glm1,glm2,glm3,glm4)
      implicit none
      integer njk
      real dtdp,ftp_i,fpp_i,ftpp_i,fppp_i,ci_i,cj_i,pp_i,cjp_i,cip_i
      real gssu_i(njk),bjac_i(njk),bjacs_i(njk),parkur_i(njk)
      real parjp_i(njk),sigmab_i(njk),taub_i(njk),sigbs_i(njk)
      real gparp_i(njk),gperp_i(njk),gradient(njk)
      real glm1,glm2,glm3,glm4
      integer jk
      real dper,dsca,dsec,hdsc,hdsq,hq
      real dperni,dscani,dsecni,hdscni,hdsqni,hqni
      real t0,t1,t2,t3,sigtau,pgradt,sqgbsq
      real weight,weight_ni,mean,mean_ni,var,var_ni,det_scale
      real anchor,anchor_ni,shift,shift_ni
      real, external :: tpr_mercie_root
C
      sqgbsq = fpp_i * cj_i - ftp_i * ci_i
      t0 = ftpp_i - ftp_i*fppp_i/fpp_i
      t1 = sqgbsq / (t0*t0)
      t2 = cj_i * fppp_i - ci_i * ftpp_i
      t3 = t2 + cjp_i * fpp_i - cip_i * ftp_i
C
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
      mean = 0.
      mean_ni = 0.
      anchor = parkur_i(1)
      anchor_ni = parjp_i(1)
C
      do jk = 1,njk
        weight = 1./gssu_i(jk)
        weight_ni = sigmab_i(jk)/gssu_i(jk)
        hq = hq + weight
        hqni = hqni + weight_ni
        mean = mean + weight*(parkur_i(jk)-anchor)
        mean_ni = mean_ni + weight_ni*(parjp_i(jk)-anchor_ni)
        sigtau = sigmab_i(jk) / taub_i(jk)
        pgradt = bjac_i(jk) * pp_i* (1. + sigtau) + gparp_i(jk)
     &           + sigtau * gperp_i(jk)
        dper   = dper + 1./(1.+sigtau) * pgradt * (pgradt
     &          - sqgbsq * bjacs_i(jk)
     &          + sigbs_i(jk) * gradient(jk) / bjac_i(jk) + t3)
        dperni = dperni + bjac_i(jk) * (sigmab_i(jk)*bjac_i(jk) *pp_i
     &          - sqgbsq * bjacs_i(jk) + t2)
        dsec   = dsec   - parkur_i(jk)
        dsecni = dsecni - parjp_i(jk)
        hdsc = hdsc - parkur_i(jk) / gssu_i(jk)
        hdsq = hdsq + parkur_i(jk) * parkur_i(jk) / gssu_i(jk)
        hdscni = hdscni - parjp_i(jk) * sigmab_i(jk) / gssu_i(jk)
        hdsqni = hdsqni + parjp_i(jk) * sigmab_i(jk) / gssu_i(jk) *
     &                    parjp_i(jk)
      end do
      if (hq /= 0.) mean = mean/hq
      if (hqni /= 0.) mean_ni = mean_ni/hqni
      var = 0.
      var_ni = 0.
      do jk = 1,njk
        shift = (parkur_i(jk)-anchor)-mean
        shift_ni = (parjp_i(jk)-anchor_ni)-mean_ni
        var = var + shift**2/gssu_i(jk)
        var_ni = var_ni + sigmab_i(jk)/gssu_i(jk)*shift_ni**2
      end do
      det_scale = dtdp*t1*dtdp*sqgbsq/(fpp_i*fpp_i)
      var = det_scale*hq*var
      var_ni = det_scale*hqni*var_ni
      hq     = dtdp * t1 * hq
      hqni   = dtdp * t1 * hqni
      dper   = dtdp * dper           / (fpp_i * fpp_i * sqgbsq)
      dperni = dtdp * dperni * pp_i / (fpp_i * fpp_i * sqgbsq)
      dsec   = dtdp * t0 * dsec   / fpp_i
      dsecni = dtdp * t0 * dsecni / fpp_i
      hdsc   = dtdp * t1 * t0 / fpp_i * hdsc
      hdscni = dtdp * t1 * t0 / fpp_i * hdscni
      hdsq   = dtdp * sqgbsq / (fpp_i*fpp_i) * hdsq
      hdsqni = dtdp * sqgbsq / (fpp_i*fpp_i) * hdsqni
      dsca   = hq   * (dper  -dsec  +hdsq)
      dscani = hqni * (dperni-dsecni+hdsqni)
      dper   = hq   * (dper  -dsec)   + hdsc
      dperni = hqni * (dperni-dsecni) + hdscni
      if (hq == 0.) var = -(hdsc*hdsc)
      if (hqni == 0.) var_ni = -(hdscni*hdscni)
      glm2 = tpr_mercie_root(dper,var)
      glm1 = (0.5-hdsc)  *(0.5-hdsc)   - dsca
      glm4 = tpr_mercie_root(dperni,var_ni)
      glm3 = (0.5-hdscni)*(0.5-hdscni) - dscani
      end subroutine tpr_mercie_surface

C     Evaluate 1+(d-sqrt(d*d+det))/(2*det) for positive det,
C     avoiding cancellation and intermediate overflow near det=0.
      real function tpr_mercie_root(d,det)
      implicit none
      real d,det,denom,root

      denom = merge(det,1.e-300,abs(det)>=1.e-300)
      if (denom > 0.) then
        root = hypot(d,sqrt(denom))
        if (d >= 0.) then
          tpr_mercie_root = 1. - 0.5/(d+root)
        else
          tpr_mercie_root = 1. + (0.5*d-0.5*root)/denom
        end if
      else
        root = sqrt(d*d+denom)
        tpr_mercie_root = 1. + (0.5*d+0.5*root)/denom
      end if
      end function tpr_mercie_root
!
!      END BLOCK TPRGL2
