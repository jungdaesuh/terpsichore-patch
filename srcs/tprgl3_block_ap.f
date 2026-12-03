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

!   BLOCK TPRGL3_BLOCK_AP
!      CONTAINS
C-----------------------------------------------------------------------
C  06.07.17        LAST MODIFICATION 31.08.23     UHS: PLAVAC DATA D
C-----------------------------------------------------------------------
C
      subroutine PLAVAC(lmnb,ni,nk,njk,nowall,ivac,nper,dtdp,dsvac,
     &                  awall,wct,rmxpvi,rinpvi,rmxwal,rinwal,s,mb,nb,
     &                  tsin,tcos,fri,fzi,fphvi,fr,fz,fphv,rpvi,vpvi,
     &                  zpvi,rtpvi,vtpvi,ztpvi,rppvi,vppvi,zppvi,rspvi,
     &                  vspvi,zspvi,rstpvi,vstpvi,zstpvi,rsppvi,vsppvi,
     &                  zsppvi,rwall,zwall,rtwall,ztwall,rpwall,zpwall)
C
C     Legacy-signature adapter delegating to production PLAVAC_SEP.
C
      use tpr_param, only: tpr_input_error
      implicit none
C
      integer :: njk,lmnb,ni,nk,nowall,ivac,nper
      integer, dimension (lmnb) :: mb,nb
      real :: dsvac,awall,wct,rmxpvi,rinpvi,rmxwal,rinwal,dtdp
      real, dimension (njk) :: rpvi,
     &                       vpvi,zpvi,rtpvi,vtpvi,ztpvi,rppvi,vppvi,
     &                       zppvi,rspvi,vspvi,zspvi,rstpvi,vstpvi,
     &                       zstpvi,rsppvi,vsppvi,zsppvi,rwall,zwall,
     &                       rtwall,ztwall,rpwall,zpwall
      real, dimension (0:ni+ivac) :: s
      real, dimension (njk,lmnb) :: tsin,tcos
      real, dimension (lmnb,0:ni) :: fri,fzi,fphvi
      real, dimension (lmnb,ni) :: fr,fz,fphv
C
      integer :: nj
      external PLAVAC_SEP
      intrinsic mod
C
      if (nk .le. 0 .or. njk .le. 0 .or. mod(njk, nk) .ne. 0) then
        call tpr_input_error('PLAVAC: invalid grid dimensions njk/nk')
        return
      end if
      nj = njk / nk
      call PLAVAC_SEP(lmnb,ni,nj,nk,njk,nowall,ivac,nper,dtdp,
     &  dsvac,awall,wct,rmxpvi,rinpvi,rmxwal,rinwal,s,mb,nb,
     &  fri,fzi,fphvi,fr,fz,fphv,rpvi,vpvi,zpvi,rtpvi,vtpvi,ztpvi,
     &  rppvi,vppvi,zppvi,rspvi,vspvi,zspvi,rstpvi,vstpvi,zstpvi,
     &  rsppvi,vsppvi,zsppvi,rwall,zwall,rtwall,ztwall,rpwall,zpwall)
      end subroutine PLAVAC

      subroutine PLAVAC_SEP(lmnb,ni,nj,nk,njk,nowall,ivac,nper,dtdp,
     &  dsvac,awall,wct,rmxpvi,rinpvi,rmxwal,rinwal,s,mb,nb,
     &  fri,fzi,fphvi,fr,fz,fphv,rpvi,vpvi,zpvi,rtpvi,vtpvi,ztpvi,
     &  rppvi,vppvi,zppvi,rspvi,vspvi,zspvi,rstpvi,vstpvi,zstpvi,
     &  rsppvi,vsppvi,zsppvi,rwall,zwall,rtwall,ztwall,rpwall,zpwall)
C
C.. nowall = -2; CONDUCTING WALL MODEL PROPOSED BY A. TURNBULL
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16, iunit_19, lscreen_trp, lrun_error,
     &                    lradial_parity_half,
     &                    tpr_mode_product,tpr_input_error
      implicit none
C
C.. Formal Arguments ..
      integer :: njk,lmnb,ni,nj,nk,nowall,ivac,nper
      integer, dimension (lmnb) :: mb,nb
      real :: dsvac,awall,wct,rmxpvi,rinpvi,rmxwal,rinwal, dtdp
      real, dimension (njk) :: rpvi,
     &                       vpvi,zpvi,rtpvi,vtpvi,ztpvi,rppvi,vppvi,
     &                       zppvi,rspvi,vspvi,zspvi,rstpvi,vstpvi,
     &                       zstpvi,rsppvi,vsppvi,zsppvi,rwall,zwall,
     &                       rtwall,ztwall,rpwall,zpwall
      real, dimension (0:ni+ivac) :: s
      real, dimension (lmnb,0:ni) :: fri,fzi,fphvi
      real, dimension (lmnb,ni) :: fr,fz,fphv
C
C.. Local Scalars ..
      integer jk,l,ln0,msign,lmnb1,k,j,i1,i2,i3
      real rmnpri,tsie,tsif,vmnpri,walrat,zmnpri,r00,twopi,pi,dxwlmn
     &    ,DSW,DPH,two,torwal,axis_tol,axis_amp,angle
      real sb,x1,x2,x3,l1,l2,l3,w1,w2,w3,power
      real c1,c2,c3,d1,d2,d3
C
C.. Local Arrays
      real rn1(nk),dxwl(nk)
      real fr_pvi(lmnb),fz_pvi(lmnb),fphv_pvi(lmnb)
      real frw(lmnb),fzw(lmnb),fc(lmnb,10),fs(lmnb,8)
      real values(njk,18),unused(1)
      external tpr_fourier_syn_batch,tpr_fourier_anl
C
C.. Intrinsic Functions ..
      intrinsic merge, mod, abs, sqrt, atan, max, min, sin, cos
C
C
C ... Executable Statements ...
C
C
C     CALCULATE R/Z/PHI EXPRESSIONS ON THE PLASMA-VACUUM INTERFACE
C     AND THEIR DERIVATIVES SUCH THAT THE GEOMETRY CONTINUES SMOOTHLY.
      ln0 = 0
      twopi = 8. * atan(1.0)
      if (lradial_parity_half) then
        sb = s(ni)
        if (ni >= 3) then
          i1 = ni - 2
          i2 = ni - 1
          i3 = ni
          x1 = 0.5 * (s(i1) + s(i1-1))
          x2 = 0.5 * (s(i2) + s(i2-1))
          x3 = 0.5 * (s(i3) + s(i3-1))
          l1 = (sb-x2)*(sb-x3) / ((x1-x2)*(x1-x3))
          l2 = (sb-x1)*(sb-x3) / ((x2-x1)*(x2-x3))
          l3 = (sb-x1)*(sb-x2) / ((x3-x1)*(x3-x2))
          w1 = (2.*sb-x2-x3) / ((x1-x2)*(x1-x3))
          w2 = (2.*sb-x1-x3) / ((x2-x1)*(x2-x3))
          w3 = (2.*sb-x1-x2) / ((x3-x1)*(x3-x2))
        else
          i1 = 1
          i2 = 2
          i3 = 2
          x1 = 0.5 * (s(1) + s(0))
          x2 = 0.5 * (s(2) + s(1))
          x3 = x2
          l1 = (sb-x2) / (x1-x2)
          l2 = (sb-x1) / (x2-x1)
          l3 = 0.
          w1 = 1. / (x1-x2)
          w2 = 1. / (x2-x1)
          w3 = 0.
        end if
      end if
C     STATUS='REPLACE', not 'NEW': the name is hard-wired, so an
C     embedding host that runs many cases in one working directory
C     would abort on the second one.  The unit is closed as soon as
C     the spectrum is written, for the same reason.
      open (89,file='tpr16_dat_pvi',status='replace',
     &      form='formatted')
         rewind (89)
         write(89, *) lmnb, nper
      do l = 1,lmnb
        if (lradial_parity_half) then
          power = 0.5 * mod(abs(mb(l)),2)
          c1 = l1 * (sb/x1)**power
          c2 = l2 * (sb/x2)**power
          c3 = l3 * (sb/x3)**power
          d1 = w1 * (sb/x1)**power
          d2 = w2 * (sb/x2)**power
          d3 = w3 * (sb/x3)**power
          fr_pvi(l) = c1*fr(l,i1) + c2*fr(l,i2) + c3*fr(l,i3)
          fz_pvi(l) = c1*fz(l,i1) + c2*fz(l,i2) + c3*fz(l,i3)
          rmnpri = d1*fr(l,i1) + d2*fr(l,i2) + d3*fr(l,i3)
     &           + power*fr_pvi(l)/sb
          zmnpri = d1*fz(l,i1) + d2*fz(l,i2) + d3*fz(l,i3)
     &           + power*fz_pvi(l)/sb
          if (mb(l) == 0 .and. nb(l) == 0) then
            fphv_pvi(l) = 0.
            vmnpri = 0.
          else
            fphv_pvi(l) = c1*fphv(l,i1) + c2*fphv(l,i2)
     &                  + c3*fphv(l,i3)
            vmnpri = d1*fphv(l,i1) + d2*fphv(l,i2) + d3*fphv(l,i3)
     &             + power*fphv_pvi(l)/sb
          end if
        else
          fr_pvi(l) = fri(l,ni)
          fz_pvi(l) = fzi(l,ni)
          fphv_pvi(l) = fphvi(l,ni)
          tsie = 1.5 / (s(ni)-s(ni-1))
          tsif = 1.0 / (s(ni)-s(ni-2))
          vmnpri = (fphvi(l,ni)-fphvi(l,ni-1))*tsie -
     &             (fphv(l,ni)-fphv(l,ni-1))*tsif
          rmnpri = (fri(l,ni)-fri(l,ni-1))*tsie -
     &             (fr(l,ni)-fr(l,ni-1))*tsif
          zmnpri = (fzi(l,ni)-fzi(l,ni-1))*tsie -
     &             (fz(l,ni)-fz(l,ni-1))*tsif
        end if
        fc(l,1) = fr_pvi(l)
        fc(l,2) = mb(l)*fphv_pvi(l)
        fc(l,3) = mb(l)*fz_pvi(l)
        fc(l,4) = -nb(l)*fphv_pvi(l)
        fc(l,5) = -nb(l)*fz_pvi(l)
        fc(l,6) = rmnpri
        fc(l,7) = mb(l)*vmnpri
        fc(l,8) = mb(l)*zmnpri
        fc(l,9) = -nb(l)*vmnpri
        fc(l,10) = -nb(l)*zmnpri
        fs(l,1) = fphv_pvi(l)
        fs(l,2) = fz_pvi(l)
        fs(l,3) = -mb(l)*fr_pvi(l)
        fs(l,4) = nb(l)*fr_pvi(l)
        fs(l,5) = vmnpri
        fs(l,6) = zmnpri
        fs(l,7) = -mb(l)*rmnpri
        fs(l,8) = nb(l)*rmnpri
C... PRINT FOURIER COMPONENTS OF THE PVI
                write (89,501)
     &        l, mb(l), nb(l), fr_pvi(l), rmnpri, fz_pvi(l), zmnpri,
     &        fphv_pvi(l), vmnpri
C
        ln0 = ln0 + merge(1,0,mb(l)==0)
!..THIS EVALUATES TOROIDALLY AVERAGED INNER AND OUTER PVI POSITIONS
        if (nb(l) .eq. 0) then
              rmxpvi = rmxpvi + fr_pvi(l)
            if (mod(mb(l),2) .eq. 0) then
              rinpvi = rinpvi + fr_pvi(l)
            else
              rinpvi = rinpvi - fr_pvi(l)
            end if
          if (nowall == 0) then
              rmxwal = rmxwal + fr_pvi(l) + dsvac*rmnpri
            if (mod(mb(l),2) .eq. 0) then
              rinwal = rinwal + fr_pvi(l) + dsvac*rmnpri
            else
              rinwal = rinwal - fr_pvi(l) - dsvac*rmnpri
            end if
          end if
        end if
      end do
 501    format (3i4,1p6e11.3)
      close (89)
      call tpr_fourier_syn_batch(nj,nk,nper,twopi,lmnb,mb,nb,10,
     &     fc,unused,.true.,.false.,values(1,1))
      call tpr_fourier_syn_batch(nj,nk,nper,twopi,lmnb,mb,nb,8,
     &     unused,fs,.false.,.true.,values(1,11))
      rpvi = rpvi + values(:,1)
      vtpvi = vtpvi + values(:,2)
      ztpvi = ztpvi + values(:,3)
      vppvi = vppvi + values(:,4)
      zppvi = zppvi + values(:,5)
      rspvi = rspvi + values(:,6)
      vstpvi = vstpvi + values(:,7)
      zstpvi = zstpvi + values(:,8)
      vsppvi = vsppvi + values(:,9)
      zsppvi = zsppvi + values(:,10)
      vpvi = vpvi + values(:,11)
      zpvi = zpvi + values(:,12)
      rtpvi = rtpvi + values(:,13)
      rppvi = rppvi + values(:,14)
      vspvi = vspvi + values(:,15)
      zspvi = zspvi + values(:,16)
      rstpvi = rstpvi + values(:,17)
      rsppvi = rsppvi + values(:,18)
C
C--PRESCRIBED CONDUCTING WALL BY SCALING THE SHAPE OF THE PVI
C--BY MULTIPLYING THE m>0 COMPONENTS OF R AND Z AT PVI BY awall.
      if (nowall .eq. -1) then
        do jk = 1,njk
          rwall(jk) = rpvi(jk) * awall
          zwall(jk) = zpvi(jk) * awall
          rtwall(jk) = rtpvi(jk) * awall
          ztwall(jk) = ztpvi(jk) * awall
          rpwall(jk) = rppvi(jk) * awall
          zpwall(jk) = zppvi(jk) * awall
        end do
C--Preserve the unscaled m=0 components.
        if (ln0 > 0) then
          block
            real wc(ln0,3),ws(ln0,3)
            wc(:,1) = (1.-awall)*fc(1:ln0,1)
            wc(:,2) = (1.-awall)*fc(1:ln0,3)
            wc(:,3) = (1.-awall)*fc(1:ln0,5)
            ws(:,1) = (1.-awall)*fs(1:ln0,2)
            ws(:,2) = (1.-awall)*fs(1:ln0,3)
            ws(:,3) = (1.-awall)*fs(1:ln0,4)
            call tpr_fourier_syn_batch(nj,nk,nper,twopi,ln0,mb,nb,3,
     &           wc,unused,.true.,.false.,values(1,1))
            call tpr_fourier_syn_batch(nj,nk,nper,twopi,ln0,mb,nb,3,
     &           unused,ws,.false.,.true.,values(1,4))
            rwall = rwall + values(:,1)
            ztwall = ztwall + values(:,2)
            zpwall = zpwall + values(:,3)
            zwall = zwall + values(:,4)
            rtwall = rtwall + values(:,5)
            rpwall = rpwall + values(:,6)
          end block
        end if
        rmxwal = 0.
        rinwal = 0.
        do l = 1,ln0
          rmxwal = rmxwal + fr_pvi(l)
          rinwal = rinwal + fr_pvi(l)
        end do
!--- FOR NOWALL=-1, WE EVALUATE PVI AND WALL POSITIONS AT phi=0
!--- PLANE RATHER THAN TOROIDALLY AVERAGED VALUES
        rmxpvi = rmxwal
        rinpvi = rinwal
        do l = ln0+1,lmnb
          rmxpvi = rmxpvi + fr_pvi(l)
          rmxwal = rmxwal + awall*fr_pvi(l)
          msign = merge(1,-1,mod(mb(l),2)==0)
          rinwal = rinwal + msign*awall*fr_pvi(l)
          rinpvi = rinpvi + msign*fr_pvi(l)
        end do
!---CORRECT FOR TOROIDALLY MODULATED DISPLACEMENT OF CONDUCTING WALL
!---THAT OCCURS IN SYSTEMS WITH HELICAL AXES.
!---AN AVAILABLE BASIS HARMONIC IS NOT EVIDENCE OF A HELICAL AXIS.
!---REQUIRE RESOLVED R OR Z GEOMETRY AT (m=0, |n|=NPER).
!---NJK*EPSILON*GEOMETRY SCALE IS THE ROUND-OFF SCALE OF THE DIRECT
!---ANGULAR FOURIER SUM; SMALLER COEFFICIENTS CANNOT ANCHOR THIS FINITE
!---DISPLACEMENT.  USE THE LARGEST AMPLITUDE IF BOTH SIGNS ARE PRESENT.
       axis_tol = real(njk)*epsilon(1.0)*
     &            max(maxval(abs(rpvi)),maxval(abs(zpvi)))
       axis_amp = axis_tol
       lmnb1 = 0
       do l=1,ln0
         if (abs(nb(l)).eq.nper)then
           if (max(abs(fr_pvi(l)),abs(fz_pvi(l))).gt.axis_amp)then
             axis_amp=max(abs(fr_pvi(l)),abs(fz_pvi(l)))
             lmnb1=l
           end if
         end if
       end do
       if (lmnb1 .gt. 0) then
         torwal = 0.5 * (rmxwal+rinwal-rmxpvi-rinpvi) * awall ** wct
         rmxwal = rmxwal - torwal
         rinwal = rinwal - torwal
         do jk=1,njk
           j = mod(jk-1,nj)
           k = (jk-1)/nj
           angle = mb(lmnb1)*(j*twopi/nj) -
     &             nb(lmnb1)*(k*twopi/(real(nk)*nper))
           rwall(jk) = rwall(jk) - 0.5*torwal*(1.0+cos(angle))
           rpwall(jk) = rpwall(jk) - 0.5*torwal*nb(lmnb1)*sin(angle)
         end do
       end if
C-- Fourier analysis of wall
        call tpr_fourier_anl(nj,nk,nper,twopi,1.,lmnb,mb,nb,rwall,
     &       .true.,.false.,frw,unused)
        call tpr_fourier_anl(nj,nk,nper,twopi,1.,lmnb,mb,nb,zwall,
     &       .false.,.true.,unused,fzw)
        do l=1,lmnb
          two = 2.0
          if (mb(l) == 0 .and. nb(l) == 0)two = 1.0
          frw(l) = two * dtdp * frw(l)
          fzw(l) = two * dtdp * fzw(l)
        end do
      end if          !NOWALL=-1 ENDIF
!
      if (nowall == -2) then
C
C--PRESCRIBED CONDUCTING WALL BY DETERMINING THE NORMAL TO THE PVI
c--POLOIDALLY VARYING CURVE AT EACH TOROIDAL CROSS-SECTION AND MULTIPLYING
C--THE PROJECTION BY awall-1. (PRESCRIPTION PROPOSED BY A. TURNBULL).
         pi    = 0.5 * twopi
         DPH = twopi / nper / NK
C--Average major radius
       if (.not.any(mb == 0 .and. nb == 0)) then
         call tpr_input_error('wall geometry lacks the axis mode')
         return
       end if
       r00 = 0.
       do l=1,lmnb
         if(mb(l)==0 .and. nb(l)==0)r00=fr_pvi(l)
       end do
       rn1 = 0.
C--Diameter of each cross section
! MODIFICATION SUGGESTED BY A. TURNBULL Sept. 2011
       do l=1,lmnb
        do k=1,NK
          RN1(k) = RN1(k) + 0.5 * fr_pvi(l) *
     &             (cos(-tpr_mode_product(nb(l),k-1)*DPH)-
     &              cos(mb(l)*pi-tpr_mode_product(nb(l),k-1)*DPH))
        end do
       end do
C--WALL SCALE FACTOR
        if (awall < 1.0) then
           if (lscreen_trp) write (6,203) awall
           lrun_error=.true.
           return
        end if
 203    format('AWALL MUST BE GREATER THAN UNITY:',1p1e15.6)
          dxwlmn = r00
        do k=1,NK
          DXWL(k) = (awall - 1.0) * RN1(k)
          dxwlmn = min(dxwlmn,DXWL(k))
        end do
        if (dxwlmn < 0.0) then
           if (lscreen_trp) write (6,204) dxwlmn
           lrun_error=.true.
           return
        end if
 204    format('DXWLMN MUST BE GREATER THAN ZERO:',1p1e15.6)
C-- Projection of normal direction at each point of PVI
c-- Maximal and minimal distances of wall and PVI from major axis
        rinwal = r00
        rmxwal = 0.
        rmxpvi = 0.
        rinpvi = r00
        do jk=1,njk
          k = 1 + (jk-1) / NJ
          DSW = sqrt(rtpvi(jk)*rtpvi(jk) + ztpvi(jk)*ztpvi(jk))
          rwall(jk) = rpvi(jk) + DXWL(k) * ztpvi(jk) / DSW
          zwall(jk) = zpvi(jk) - DXWL(k) * rtpvi(jk) / DSW
          rinwal = min(rinwal,rwall(jk))
          rinpvi = min(rinpvi,rpvi(jk))
          rmxwal = max(rmxwal,rwall(jk))
          rmxpvi = max(rmxpvi,rpvi(jk))
        end do
        if (rinwal < 0) then
          if (lscreen_trp) write (6,205) rinwal
           lrun_error=.true.
          return
        end if
 205    format('RWALL MUST NOT CROSS THE MAJOR AXIS:',1p1e15.6,
     &      //3x,'REDUCE MAGNITUDE OF AWALL')
C-- Fourier analysis of wall
        call tpr_fourier_anl(nj,nk,nper,twopi,1.,lmnb,mb,nb,rwall,
     &       .true.,.false.,frw,unused)
        call tpr_fourier_anl(nj,nk,nper,twopi,1.,lmnb,mb,nb,zwall,
     &       .false.,.true.,unused,fzw)
        do l=1,lmnb
          two = 2.0
          if (mb(l) == 0 .and. nb(l) == 0)two = 1.0
          frw(l) = two * dtdp * frw(l)
          fzw(l) = two * dtdp * fzw(l)
        end do
C-- Poloidal and toroidal derivatives of wall
        fc(:,1) = mb*fzw
        fc(:,2) = -nb*fzw
        fs(:,1) = -mb*frw
        fs(:,2) = nb*frw
        call tpr_fourier_syn_batch(nj,nk,nper,twopi,lmnb,mb,nb,2,
     &       fc,unused,.true.,.false.,values(1,1))
        call tpr_fourier_syn_batch(nj,nk,nper,twopi,lmnb,mb,nb,2,
     &       unused,fs,.false.,.true.,values(1,3))
        ztwall = values(:,1)
        zpwall = values(:,2)
        rtwall = values(:,3)
        rpwall = values(:,4)
      end if       !NOWALL=-2 ENDIF
C-- VMEC Toroidal angle of wall modelled as that of PVI.
C-- For this, change nowall to -1
        if (nowall == -2) nowall = -1
C
C
      walrat = (rmxwal-rinwal) / (rmxpvi-rinpvi)
 1038 format (
     &/,12x,'PLASMA-VACUUM INTERFACE AND WALL MIDPLANE POSITIONS',/,
     &'INTERIOR WALL|INTERIOR PVI|EXTERIOR PVI|EXTERIOR WALL| WALL / ',
     &'PVI'
     &)
      if (lscreen_trp) write (6,1038)
 1039 format (1p5e13.5)
      if (lscreen_trp) write(6,1039) rinwal, rinpvi,rmxpvi,rmxwal,walrat
      write (iunit_16,1038)
      write (iunit_16,1039) rinwal, rinpvi, rmxpvi, rmxwal, walrat
C-- Print ot wall for plotting
      if (nowall < 0) then
      write(iunit_19,212)njk, NJ, NK
      do jk=1,njk
       k = 1 + (jk-1)/NJ
       write(iunit_19,213) k, rwall(jk), zwall(jk), rpvi(jk), zpvi(jk)
      end do
C.... PRINT WALL FOURIER SPECTRUM FROM EXTENDED PVI OR GATO PVI
C     STATUS='REPLACE', not 'NEW': the name is hard-wired, so an
C     embedding host that runs many cases in one working directory
C     would abort on the second one.  The unit is closed as soon as
C     the spectrum is written, for the same reason.
      open (89,file='tpr16_dat_wall',status='replace',
     &      form='formatted')
         rewind (89)
         write(89, *) lmnb, nper
          do 93 l=1,lmnb
             write (89,*) mb(l),nb(l),frw(l),fzw(l)
 93       end do
         close (89)
      end if
 212  format(3i6)
 213  format(i6,1p4e15.6)
      end subroutine PLAVAC_SEP
C-----------------------------------------------------------------------
C  14.03.90        LAST MODIFICATION 07.02.94     UHS: CONWAL DATA D
C-----------------------------------------------------------------------
C
      subroutine CONWAL(njk,pol,tor,mwall,nwall,frwall,fzwall,rwall,
     &                  zwall,rtwall,ztwall,rpwall,zpwall)
C
C
C--THE CONDUCTING WALL DESCRIPTION.
C
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
      integer njk,mwall(*),nwall(*)
      real pol(*),tor(*),frwall(*),fzwall(*),rwall(*),zwall(*),
     &     rtwall(*),ztwall(*),rpwall(*),zpwall(*)
C
C.. Local Scalars ..
      integer jk,l
      real coswal,sinwal
C
C.. Intrinsic Functions ..
      intrinsic cos, sin
C
C ... Executable Statements ...
C
C
C--A CONDUCTING WALL BASED ON VARIANT OF DROZDOV'S 3-D SURFACE.
C
      do jk = 1,njk
        rwall(jk) = 0.
        zwall(jk) = 0.
        rtwall(jk) = 0.
        ztwall(jk) = 0.
        rpwall(jk) = 0.
        zpwall(jk) = 0.
      end do
      do l = 1,13
        do jk = 1,njk
          coswal = cos(mwall(l)*pol(jk)-nwall(l)*tor(jk))
          sinwal = sin(mwall(l)*pol(jk)-nwall(l)*tor(jk))
          rwall(jk) = rwall(jk) + frwall(l)*coswal
          zwall(jk) = zwall(jk) + fzwall(l)*sinwal
          rtwall(jk) = rtwall(jk) - mwall(l)*frwall(l)*sinwal
          ztwall(jk) = ztwall(jk) + mwall(l)*fzwall(l)*coswal
          rpwall(jk) = rpwall(jk) + nwall(l)*frwall(l)*sinwal
          zpwall(jk) = zpwall(jk) - nwall(l)*fzwall(l)*coswal
        end do
      end do
      end subroutine conwal
C-----------------------------------------------------------------------
C  Wall angle map: u = atan2(Zpvi/EWALL, Rpvi-GWALL).  Only the
C  poloidal angle is remapped; the (R,Z) wall curve is identical to the
C  legacy wall at the mapped angle.  Callers supply finite tor and
C  frwall/fzwall(1:13) (guaranteed by EQINVM); invalid PVI/scalars fail
C  closed via lrun_error instead of dividing by zero or atan2(0,0).
C-----------------------------------------------------------------------
      subroutine CONWAL_GEOM(njk,tor,mwall,nwall,frwall,fzwall,rpvi,
     &     zpvi,rtpvi,ztpvi,rppvi,zppvi,gwall,ewall,rwall,zwall,
     &     rtwall,ztwall,rpwall,zpwall)
C
      use tpr_param, only: iunit_16, lscreen_trp, lrun_error
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
C
      implicit none
C
C.. Formal Arguments ..
      integer njk,mwall(*),nwall(*)
      real tor(*),frwall(*),fzwall(*),rpvi(*),zpvi(*),rtpvi(*),
     &     ztpvi(*),rppvi(*),zppvi(*),gwall,ewall,rwall(*),zwall(*),
     &     rtwall(*),ztwall(*),rpwall(*),zpwall(*)
C
C.. Local Scalars ..
      integer jk,l
      real dx,dy,r2,u,upol,upol1,utor,arg,coswal,sinwal
C
C ... Executable Statements ...
C
      if (njk .lt. 0 .or. .not. ieee_is_finite(gwall) .or.
     &    .not. ieee_is_finite(ewall)) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: invalid ',
     &       'CONWAL_GEOM arguments'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &       'invalid CONWAL_GEOM arguments'
        lrun_error = .true.
        return
      end if
      if (ewall .le. 0.0) then
        write (iunit_16,*) 'TERPSICHORE INPUT ERROR: invalid ',
     &       'CONWAL_GEOM EWALL<=0'
        if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &       'invalid CONWAL_GEOM EWALL<=0'
        lrun_error = .true.
        return
      end if
      do jk = 1,njk
        rwall(jk) = 0.
        zwall(jk) = 0.
        rtwall(jk) = 0.
        ztwall(jk) = 0.
        rpwall(jk) = 0.
        zpwall(jk) = 0.
      end do
      upol1 = 0.0
      do jk = 1,njk
        dx = rpvi(jk) - gwall
        dy = zpvi(jk) / ewall
        r2 = dx*dx + dy*dy
        if (.not. ieee_is_finite(dx) .or. .not. ieee_is_finite(dy)) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: non-finite ',
     &         'PVI offset at jk=',jk
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &         'non-finite PVI offset at jk=',jk
          lrun_error = .true.
          return
        end if
        if (.not. ieee_is_finite(r2) .or.
     &      .not. ieee_is_finite(rtpvi(jk)) .or.
     &      .not. ieee_is_finite(ztpvi(jk)) .or.
     &      .not. ieee_is_finite(rppvi(jk)) .or.
     &      .not. ieee_is_finite(zppvi(jk))) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: non-finite ',
     &         'PVI geometry at jk=',jk,' r2=',r2
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &         'non-finite PVI geometry at jk=',jk,' r2=',r2
          lrun_error = .true.
          return
        end if
        if (r2 .le. 1.0e-20) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: degenerate ',
     &         'PVI angle at jk=',jk,' r2=',r2
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &         'degenerate PVI angle at jk=',jk,' r2=',r2
          lrun_error = .true.
          return
        end if
        u = atan2(dy,dx)
        upol = (dx*(ztpvi(jk)/ewall) - dy*rtpvi(jk)) / r2
        utor = (dx*(zppvi(jk)/ewall) - dy*rppvi(jk)) / r2
        if (.not. ieee_is_finite(u) .or.
     &      .not. ieee_is_finite(upol) .or.
     &      .not. ieee_is_finite(utor)) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: non-finite ',
     &         'wall angle derivative at jk=',jk
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &         'non-finite wall angle derivative at jk=',jk
          lrun_error = .true.
          return
        end if
        if (jk .eq. 1) then
          if (upol .eq. 0.0) then
            write (iunit_16,*) 'TERPSICHORE INPUT ERROR: ',
     &           'non-monotonic PVI wall angle (du/dpol=0) at jk=',jk
            if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &           'non-monotonic PVI wall angle (du/dpol=0) at jk=',jk
            lrun_error = .true.
            return
          end if
          upol1 = upol
        else if ((upol1 .gt. 0.0 .and. upol .le. 0.0) .or.
     &           (upol1 .lt. 0.0 .and. upol .ge. 0.0)) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: ',
     &         'non-monotonic PVI wall angle (PVI not star-shaped ',
     &         'about GWALL) at jk=',jk,' du/dpol=',upol
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &         'non-monotonic PVI wall angle (PVI not star-shaped ',
     &         'about GWALL) at jk=',jk,' du/dpol=',upol
          lrun_error = .true.
          return
        end if
        do l = 1,13
          arg = mwall(l)*u - nwall(l)*tor(jk)
          coswal = cos(arg)
          sinwal = sin(arg)
          rwall(jk) = rwall(jk) + frwall(l)*coswal
          zwall(jk) = zwall(jk) + fzwall(l)*sinwal
          rtwall(jk) = rtwall(jk) -
     &                 mwall(l)*upol*frwall(l)*sinwal
          ztwall(jk) = ztwall(jk) +
     &                 mwall(l)*upol*fzwall(l)*coswal
          rpwall(jk) = rpwall(jk) +
     &                 (nwall(l)-mwall(l)*utor)*frwall(l)*sinwal
          zpwall(jk) = zpwall(jk) -
     &                 (nwall(l)-mwall(l)*utor)*fzwall(l)*coswal
        end do
      end do
      end subroutine CONWAL_GEOM
C--------0---------0---------0---------0---------0---------0---------0-c
C  23.01.90          LAST MODIFICATION 19.06.97  UHS: VACMET DATA D
C-----------------------------------------------------------------------
C
      subroutine VACMET(ivac,ni,njk,nowall,lmeshv,dsvac,pvac,qvac,dtdp,
     &                  alpha,s,vp,ftp,fpp,tor,bjac,gttl,gtpl,gppl,gssu,
     &                  gstl,gssl,rpvi,vpvi,zpvi,rtpvi,vtpvi,ztpvi,
     &                  rppvi,vppvi,zppvi,rspvi,vspvi,zspvi,rstpvi,
     &                  vstpvi,zstpvi,rsppvi,vsppvi,zsppvi,rwall,zwall,
     &                  rtwall,ztwall,rpwall,zpwall,rvac)
C
C-----------------------------------------------------------------------
C
C     CALCULATE THE LOWER METRIC ELEMENTS DIVIDED BY THE JACOBIAN IN
C     THE PSEUDO-VACUUM.
C
Chelt      parameter (njkloc=2880)
Cl1t     parameter (njkloc=4320)
C--sh+000719>>>>>>>>>>
C
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16, lscreen_trp, lrun_error,
     &                     tpr_allocation_failure
      implicit none
C
C.. Parameters ..
      real huge
      parameter (huge = 1e300)
C
C.. Formal Arguments ..
      integer njk,ivac,ni,nowall,lmeshv
      real dsvac,pvac,qvac,dtdp,alpha,s(0:*),vp(*),ftp(*),fpp(*),tor(*),
     &     bjac(njk,0:*),gttl(njk,0:*),gtpl(njk,0:*),gppl(njk,0:*),
     &     gssu(njk,0:*),gstl(njk,0:*),gssl(njk,0:*),rpvi(*),vpvi(*),
     &     zpvi(*),rtpvi(*),vtpvi(*),ztpvi(*),rppvi(*),vppvi(*),
     &     zppvi(*),rspvi(*),vspvi(*),zspvi(*),rstpvi(*),vstpvi(*),
     &     zstpvi(*),rsppvi(*),vsppvi(*),zsppvi(*),rwall(*),zwall(*),
     &     rtwall(*),ztwall(*),rpwall(*)
      real zpwall(*),rvac(*)
C
C.. Local Scalars ..
      integer i,jk,nwalt,failed_i,ierr_vac
      real alphsq,bjacmx,dsvds,rkinv,rpvac,rsvac,rtvac,rvmin,svac0,
     &     svac1,svac2,svac3,svac4,svac5,svac6,svach,vpvac,vpwall,vsvac,
     &     vtvac,vtwall,vwall,zpvac,zsvac,ztvac
      real failed_rmin,failed_jac
      real, allocatable :: rad(:)
C
C
C.. Intrinsic Functions ..
!      real cvmgp
!      intrinsic cvmgp
      intrinsic ABS, MAX, MIN, merge
C
C ... Executable Statements ...
C
C
      dsvds = 1.0
C
      if (ivac == 0) return
      ftp(ni+1) = 1.5*ftp(ni) - 0.5*ftp(ni-1)
      fpp(ni+1) = 1.5*fpp(ni) - 0.5*fpp(ni-1)
      failed_i = 0
      failed_rmin = 0.
      failed_jac = 0.
!$omp parallel private(i,jk,nwalt,bjacmx,rpvac,rsvac,rtvac,rvmin,
!$omp& svac0,svac1,svac2,svac3,svac4,svac5,svac6,svach,
!$omp& vpvac,vpwall,vsvac,vtvac,vtwall,vwall,zpvac,zsvac,ztvac,
!$omp& rad,ierr_vac)
      allocate(rad(njk),stat=ierr_vac)
      if (ierr_vac /= 0) call tpr_allocation_failure('VACMET RAD',
     &     ierr_vac)
!$omp do schedule(static) ordered
      do i = 1,ivac
C      svach = 1. + dsvac * ((i - 0.5) / max0(ivac,1))**lmeshv
        nwalt = ABS(nowall)
        svach = 0.5 * (s(i+ni)+s(i+ni-1))
        svac0 = svach - 1.
        svac1 = 1. - nwalt*(svac0/dsvac)**pvac
        svac2 = svac0 * (1.-nwalt*(svac0/dsvac)**(pvac-1.)) / dsvds
        svac3 = nwalt * (svac0/dsvac)**qvac
        svac4 = -nwalt*pvac/dsvac*(svac0/dsvac)**(pvac-1.)
        svac5 = (1.-nwalt*pvac*(svac0/dsvac)**(pvac-1.)) / dsvds
        svac6 = nwalt * qvac / dsvac * (svac0/dsvac)**(qvac-1.)
        vp(ni+i) = 0.
C
C..TOROIDAL VACUUM REGION.
          do jk = 1,njk
C--PHI = TOR + A PERIODIC DISPLACEMENT.  INTERPOLATE ONLY THE
C--DISPLACEMENT: INTERPOLATING THE UNWRAPPED ANGLE SCALES A FULL TURN
C--BY SVAC1+SVAC3 WHEN PVAC /= QVAC AND MAKES METRICS NONPERIODIC.
C--THE TOROIDAL DERIVATIVE RETAINS ITS IDENTITY TERM EXACTLY.
            vwall = merge(0.0,vpvi(jk)-tor(jk),nowall>=0)
            vpwall = merge(0.0,vppvi(jk)-1.0,nowall>=0)
            vtwall = merge(0.0,vtpvi(jk),nowall>=0)
            rad(jk) =
     &        svac1*rpvi(jk) + svac3*rwall(jk) + svac2*rspvi(jk)
            rsvac = svac4*rpvi(jk) + svac6*rwall(jk) + svac5*rspvi(jk)
            vsvac = svac4*(vpvi(jk)-tor(jk)) + svac6*vwall +
     &              svac5*vspvi(jk)
            zsvac = svac4*zpvi(jk) + svac6*zwall(jk) + svac5*zspvi(jk)
            rtvac = svac1*rtpvi(jk) + svac3*rtwall(jk) +
     &              svac2*rstpvi(jk)
            vtvac = svac1*vtpvi(jk) + svac3*vtwall + svac2*vstpvi(jk)
            ztvac = svac1*ztpvi(jk) + svac3*ztwall(jk) +
     &              svac2*zstpvi(jk)
            rpvac = svac1*rppvi(jk) + svac3*rpwall(jk) +
     &              svac2*rsppvi(jk)
            vpvac = 1.0 + svac1*(vppvi(jk)-1.0) + svac3*vpwall +
     &              svac2*vsppvi(jk)
            zpvac = svac1*zppvi(jk) + svac3*zpwall(jk) +
     &              svac2*zsppvi(jk)
            bjac(jk,ni+i) =
     &        rad(jk) *
     &        (rsvac*(vtvac*zpvac-vpvac*ztvac)+
     &         vsvac*(ztvac*rpvac-zpvac*rtvac)+
     &         zsvac*(rtvac*vpvac-rpvac*vtvac))
            vp(ni+i) = vp(ni+i) - bjac(jk,ni+i)
            gppl(jk,ni+i) =
     &        (rad(jk)*rad(jk)*vpvac*vpvac+rpvac*rpvac+zpvac*zpvac) /
     &        bjac(jk,ni+i)
            gtpl(jk,ni+i) =
     &        (rad(jk)*rad(jk)*vpvac*vtvac+rpvac*rtvac+zpvac*ztvac) /
     &        bjac(jk,ni+i)
            gttl(jk,ni+i) =
     &        (rad(jk)*rad(jk)*vtvac*vtvac+rtvac*rtvac+ztvac*ztvac) /
     &        bjac(jk,ni+i)
            gssu(jk,ni+i) =
     &        (rad(jk)*rad(jk)*vsvac*vpvac+rsvac*rpvac+zsvac*zpvac) /
     &        bjac(jk,ni+i)
            gstl(jk,ni+i) =
     &        (rad(jk)*rad(jk)*vsvac*vtvac+rsvac*rtvac+zsvac*ztvac) /
     &        bjac(jk,ni+i)
            gssl(jk,ni+i) =
     &        (rad(jk)*rad(jk)*vsvac*vsvac+rsvac*rsvac+zsvac*zsvac) /
     &        bjac(jk,ni+i)
          end do !
C
        vp(ni+i) = dtdp * vp(ni+i) * dsvds
C--sh-000719      rvmin = 1.e999
C--sh-000719      bjacmx=-1.e999
C--sh+000719>>>>>>>>>>
        rvmin = huge
        bjacmx = -huge
C--sh+000719<<<<<<<<<<
        do jk = 1,njk
          bjacmx = MAX(bjacmx,bjac(jk,ni+i))
          rvmin = MIN(rvmin,rad(jk))
        end do
!$omp ordered
          if (failed_i == 0) then
            rvac(1:njk) = rad
            write (iunit_16,200) ni+i, vp(ni+i), bjacmx, rvmin
            if (rvmin < 0. .or. bjacmx >= 0.) then
              failed_i = i
              failed_rmin = rvmin
              failed_jac = bjacmx
            end if
          end if
!$omp end ordered
      end do
!$omp end do
      deallocate(rad)
!$omp end parallel
 200  format (11x,i4,3x,1p3e15.6)
      if (failed_i == 0) return
      i = failed_i
      rvmin = failed_rmin
      bjacmx = failed_jac
      if (rvmin .lt. 0.) then
 333    format (
     &  ' CONDUCTING WALL CROSSES MAJOR AXIS:  RVMIN =',1p1e12.4,
     &  'ON SURFACE =',i3)
        if (lscreen_trp) write (6,333) rvmin, i
      end if
      if (bjacmx .ge. 0.) then
 334    format (
     &  ' VACUUM PSEUDO-SURFACES INTERSECT:  BJACMX =',1p1e12.4,
     &  'ON SURFACE =',i3)
        if (lscreen_trp) write (6,334) bjacmx, i
      end if
      !stop
      lrun_error=.true.
      end subroutine VACMET
!
!      END BLOCK TPRGL3_BLOCK_AP
