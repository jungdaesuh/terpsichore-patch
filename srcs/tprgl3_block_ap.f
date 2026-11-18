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
C.. nowall = -2; CONDUCTING WALL MODEL PROPOSED BY A. TURNBULL
C.. Implicits ..
      USE tpr_param, ONLY: iunit_16, iunit_19, lscreen_trp, lrun_error,
     &                    tpr_mode_product
      implicit none
C
C.. Formal Arguments ..
      integer :: njk,lmnb,ni,nk,nowall,ivac,nper
      integer, dimension (lmnb) :: mb,nb
      real :: dsvac,awall,wct,rmxpvi,rinpvi,rmxwal,rinwal, dtdp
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
C.. Local Scalars ..
      integer jk,l,ln0,msign,lmnb1, ln1, k, j, NJ
      real rmnpri,tsie,tsif,vmnpri,walrat,zmnpri,r00,twopi,pi,dxwlmn
     &    ,DSW   ,DPH ,two,  torwal, axis_tol, axis_amp
C
C.. Local Arrays
      real, dimension (NK) :: RN0, ZN0, RN1, ZN1, DXWL
      real, dimension (LMNB) :: FRW, FZW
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
      ln1 = 1
C     STATUS='REPLACE', not 'NEW': the name is hard-wired, so an
C     embedding host that runs many cases in one working directory
C     would abort on the second one.  The unit is closed as soon as
C     the spectrum is written, for the same reason.
      open (89,file='tpr16_dat_pvi',status='replace',
     &      form='formatted')
         rewind (89)
         write(89, *) lmnb, nper
      do l = 1,lmnb
C--sh-000831      if (mb(l).eq.1 .and. nb(l).eq.0)lm1n0=l
        tsie = 1.5 / (s(ni)-s(ni-1))
        tsif = 1.0 / (s(ni)-s(ni-2))
        vmnpri = (fphvi(l,ni)-fphvi(l,ni-1))*tsie -
     &           (fphv(l,ni)-fphv(l,ni-1))*tsif
        rmnpri = (fri(l,ni)-fri(l,ni-1))*tsie -
     &           (fr(l,ni)-fr(l,ni-1))*tsif
        zmnpri = (fzi(l,ni)-fzi(l,ni-1))*tsie -
     &           (fz(l,ni)-fz(l,ni-1))*tsif
        do jk = 1,njk
          rpvi(jk) = rpvi(jk) + fri(l,ni)*tcos(jk,l)
          vpvi(jk) = vpvi(jk) + fphvi(l,ni)*tsin(jk,l)
          zpvi(jk) = zpvi(jk) + fzi(l,ni)*tsin(jk,l)
          rtpvi(jk) = rtpvi(jk) - mb(l)*fri(l,ni)*tsin(jk,l)
          vtpvi(jk) = vtpvi(jk) + mb(l)*fphvi(l,ni)*tcos(jk,l)
          ztpvi(jk) = ztpvi(jk) + mb(l)*fzi(l,ni)*tcos(jk,l)
          rppvi(jk) = rppvi(jk) + nb(l)*fri(l,ni)*tsin(jk,l)
          vppvi(jk) = vppvi(jk) - nb(l)*fphvi(l,ni)*tcos(jk,l)
          zppvi(jk) = zppvi(jk) - nb(l)*fzi(l,ni)*tcos(jk,l)
          rspvi(jk) = rspvi(jk) + rmnpri*tcos(jk,l)
          vspvi(jk) = vspvi(jk) + vmnpri*tsin(jk,l)
          zspvi(jk) = zspvi(jk) + zmnpri*tsin(jk,l)
          rstpvi(jk) = rstpvi(jk) - mb(l)*rmnpri*tsin(jk,l)
          vstpvi(jk) = vstpvi(jk) + mb(l)*vmnpri*tcos(jk,l)
          zstpvi(jk) = zstpvi(jk) + mb(l)*zmnpri*tcos(jk,l)
          rsppvi(jk) = rsppvi(jk) + nb(l)*rmnpri*tsin(jk,l)
          vsppvi(jk) = vsppvi(jk) - nb(l)*vmnpri*tcos(jk,l)
          zsppvi(jk) = zsppvi(jk) - nb(l)*zmnpri*tcos(jk,l)
        end do
C      if (l.eq.1)write (6,300)
C 300  format (/," In GATVAC",/)
C      write (6,301) l, mb(l), nb(l), fri(l,ni), fzi(l,ni), fphvi(l,ni)
C 301  format (3i5,1p3e10.3)
C
!     write (iunit_16,501)
C... PRINT FOURIER COMPONENTS OF THE PVI
                write (89,501)
     &        l, mb(l), nb(l), fri(l,ni), rmnpri, fzi(l,ni), zmnpri,
     &        fphvi(l,ni), vmnpri
C
        ln0 = ln0 + merge(1,0,mb(l)==0)
        ln1 = ln1 + merge(1,0,mb(l)==1)
!..THIS EVALUATES TOROIDALLY AVERAGED INNER AND OUTER PVI POSITIONS
        if (nb(l) .eq. 0) then
              rmxpvi = rmxpvi + fri(l,ni)
            if (mod(mb(l),2) .eq. 0) then
              rinpvi = rinpvi + fri(l,ni)
            else
              rinpvi = rinpvi - fri(l,ni)
            end if
          if (nowall == 0) then
              rmxwal = rmxwal + fri(l,ni) + dsvac*rmnpri
            if (mod(mb(l),2) .eq. 0) then
              rinwal = rinwal + fri(l,ni) + dsvac*rmnpri
            else
              rinwal = rinwal - fri(l,ni) - dsvac*rmnpri
            end if
          end if
        end if
      end do
 501    format (3i4,1p6e11.3)
      close (89)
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
C--SUBTRACT OUT m=0 COMPONENTS.
        do l = 1,ln0
          do jk = 1,njk
C      rwall (jk) = rwall (jk) + (1.-awall)       * fri(l,ni)* tcos(jk,l)
C      zwall (jk) = zwall (jk) + (1.-awall)       * fzi(l,ni)* tcos(jk,l)
C      rtwall(jk) = rtwall(jk) - (1.-awall)* mb(l)* fri(l,ni)* tsin(jk,l)
C      ztwall(jk) = ztwall(jk) + (1.-awall)* mb(l)* fzi(l,ni)* tcos(jk,l)
C      rpwall(jk) = rpwall(jk) + (1.-awall)* nb(l)* fri(l,ni)* tsin(jk,l)
C      zpwall(jk) = zpwall(jk) - (1.-awall)* nb(l)* fzi(l,ni)* tcos(jk,l)
            rwall(jk) = rwall(jk) + (1.-awall)*fri(l,ni)*tcos(jk,l)
            zwall(jk) = zwall(jk) + (1.-awall)*fzi(l,ni)*tsin(jk,l)
            rtwall(jk) =
     &        rtwall(jk) - (1.-awall)*mb(l)*fri(l,ni)*tsin(jk,l)
            ztwall(jk) =
     &        ztwall(jk) + (1.-awall)*mb(l)*fzi(l,ni)*tcos(jk,l)
            rpwall(jk) =
     &        rpwall(jk) + (1.-awall)*nb(l)*fri(l,ni)*tsin(jk,l)
            zpwall(jk) =
     &        zpwall(jk) - (1.-awall)*nb(l)*fzi(l,ni)*tcos(jk,l)
          end do
        end do
C      rmxwal = rmxpvi
C      rinwal = rinpvi
C      do l=ln0+1,lmnb
C      rmxwal = rmxwal +         (awall-1.) * fri(l,ni)
C      msign=merge(1,-1,mod(mb(l),2)==0)
C      rinwal = rinwal + msign * (awall-1.) * fri(l,ni)
C      enddo
        rmxwal = 0.
        rinwal = 0.
        do l = 1,ln0
          rmxwal = rmxwal + fri(l,ni)
!         msign = merge(1,-1,mod(mb(l),2)==0)
!         rinwal = rinwal + msign*fri(l,ni)
          rinwal = rinwal + fri(l,ni)
        end do
!--- FOR NOWALL=-1, WE EVALUATE PVI AND WALL POSITIONS AT phi=0
!--- PLANE RATHER THAN TOROIDALLY AVERAGED VALUES
        rmxpvi = rmxwal
        rinpvi = rinwal
        do l = ln0+1,lmnb
          rmxpvi = rmxpvi + fri(l,ni)
          rmxwal = rmxwal + awall*fri(l,ni)
          msign = merge(1,-1,mod(mb(l),2)==0)
          rinwal = rinwal + msign*awall*fri(l,ni)
          rinpvi = rinpvi + msign*fri(l,ni)
        end do
!---CORRECT FOR TOROIDALLY MODULATED DISPLACEMENT OF CONDUCTING WALL
!---THAT OCCURS IN SYSTEMS WITH HELICAL AXES.
!       torwal = 0.5 * (rmxwal+rinwal-rmxpvi-rinpvi) * sqrt(awall)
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
           if (max(abs(fri(l,ni)),abs(fzi(l,ni))).gt.axis_amp)then
             axis_amp=max(abs(fri(l,ni)),abs(fzi(l,ni)))
             lmnb1=l
           end if
         end if
       end do
       if (lmnb1 .gt. 0) then
         torwal = 0.5 * (rmxwal+rinwal-rmxpvi-rinpvi) * awall ** wct
         rmxwal = rmxwal - torwal
         rinwal = rinwal - torwal
         do jk=1,njk
           rwall(jk)  = rwall(jk)  - 0.5*torwal*(1.0+tcos(jk,lmnb1))
           rpwall(jk) = rpwall(jk) - 0.5*torwal*nb(lmnb1)*tsin(jk,lmnb1)
         end do
       end if
C-- Fourier analysis of wall
        do l=1,lmnb
          FRW(l) = 0.
          FZW(l) = 0.
          two = 2.0
          if (mb(l) == 0 .and. nb(l) == 0)two = 1.0
            do jk=1,njk
              frw(l) = frw(l) + rwall(jk)*tcos(jk,l)
              fzw(l) = fzw(l) + zwall(jk)*tsin(jk,l)
            end do
          FRW(l) = two * dtdp * FRW(l)
          FZW(l) = two * dtdp * FZW(l)
        end do
      end if          !NOWALL=-1 ENDIF
!
      if (nowall == -2) then
C
C--PRESCRIBED CONDUCTING WALL BY DETERMINING THE NORMAL TO THE PVI
c--POLOIDALLY VARYING CURVE AT EACH TOROIDAL CROSS-SECTION AND MULTIPLYING
C--THE PROJECTION BY awall-1. (PRESCRIPTION PROPOSED BY A. TURNBULL).
         NJ = NJK / NK
         twopi = 8. * atan(1.0)
         pi    = 0.5 * twopi
         DPH = twopi / nper / NK
C--Average major radius
       do l=1,lmnb
         if(mb(l)==0 .and. nb(l)==0)r00=fri(l,ni)
       end do
C--Initialise
       do k=1,NK
        RN0(k) = 0.
        ZN0(k) = 0.
        RN1(k) = 0.
        ZN1(k) = 0.
       end do
C--Helical excursion of PVI at each toroidal plane
       do l=1,ln0
        do k=1,NK
          RN0(k) = RN0(k) + fri(l,ni)*
     &             cos(-tpr_mode_product(nb(l),k-1)*DPH)
          ZN0(k) = ZN0(k) + fzi(l,ni)*
     &             sin(-tpr_mode_product(nb(l),k-1)*DPH)
        end do
       end do
C--Diameter and height of each cross section
!      do l=1+ln0,ln1+ln0
!        do k=1,NK
!          RN1(k) = RN1(k) + fri(l,ni) *
!     &             (cos(-nb(l)*(k-1)*DPH)-cos(pi-nb(l)*(k-1)*DPH))
!          ZN1(k) = ZN1(k) + fzi(l,ni) *
!     &             (sin(-nb(l)*(k-1)*DPH)-sin(pi-nb(l)*(k-1)*DPH))
!        end do
!      end do
! MODIFICATION SUGGESTED BY A. TURNBULL Sept. 2011
       do l=1,lmnb
        do k=1,NK
          RN1(k) = RN1(k) + 0.5 * fri(l,ni) *
     &             (cos(-tpr_mode_product(nb(l),k-1)*DPH)-
     &              cos(mb(l)*pi-tpr_mode_product(nb(l),k-1)*DPH))
          ZN1(k) = ZN1(k) + 0.5 * fzi(l,ni) *
     &             (sin(-tpr_mode_product(nb(l),k-1)*DPH)-
     &              sin(mb(l)*pi-tpr_mode_product(nb(l),k-1)*DPH))
        end do
       end do
C--WALL SCALE FACTOR
        if (awall < 1.0) then
           if (lscreen_trp) write (6,203) awall
           !stop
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
!           stop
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
!          stop
           lrun_error=.true.
          return
        end if
 205    format('RWALL MUST NOT CROSS THE MAJOR AXIS:',1p1e15.6,
     &      //3x,'REDUCE MAGNITUDE OF AWALL')
C-- Fourier analysis of wall
        do l=1,lmnb
          FRW(l) = 0.
          FZW(l) = 0.
          two = 2.0
          if (mb(l) == 0 .and. nb(l) == 0)two = 1.0
            do jk=1,njk
              frw(l) = frw(l) + rwall(jk)*tcos(jk,l)
              fzw(l) = fzw(l) + zwall(jk)*tsin(jk,l)
            end do
          FRW(l) = two * dtdp * FRW(l)
          FZW(l) = two * dtdp * FZW(l)
        end do
C-- Poloidal and toroidal derivatives of wall
        do jk=1,njk
          rtwall(jk) = 0.
          rpwall(jk) = 0.
          ztwall(jk) = 0.
          zpwall(jk) = 0.
        end do
        do l=1,lmnb
          do jk=1,njk
            rtwall(jk) = rtwall(jk) - mb(l) * frw(l) * tsin(jk,l)
            rpwall(jk) = rpwall(jk) + nb(l) * frw(l) * tsin(jk,l)
            ztwall(jk) = ztwall(jk) + mb(l) * fzw(l) * tcos(jk,l)
            zpwall(jk) = zpwall(jk) - nb(l) * fzw(l) * tcos(jk,l)
          end do
        end do
      end if       !NOWALL=-2 ENDIF
C-- VMEC Toroidal angle of wall modelled as that of PVI.
C-- For this, change nowall to -1
        if (nowall == -2) nowall = -1
C
C
C      if (ivac.eq.0) return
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
      NJ = NJK / NK
      write(iunit_19,212)njk, NJ, NK
      do jk=1,njk
!       j = 1+mod(jk-1,NJ)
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
!          lmn=min(LMNB,lmn)
!      print*, 'lmn=',lmn
          do 93 l=1,lmnb
             write (89,*) mb(l),nb(l),frw(l),fzw(l)
!            print*, 'mn=',mn,
 93       end do
         close (89)
      end if
 212  format(3i6)
 213  format(i6,1p4e15.6)
      end subroutine PLAVAC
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
      USE tpr_param, ONLY: iunit_16, lscreen_trp, lrun_error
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
      integer i,jk,nwalt
      real alphsq,bjacmx,dsvds,rkinv,rpvac,rsvac,rtvac,rvmin,svac0,
     &     svac1,svac2,svac3,svac4,svac5,svac6,svach,vpvac,vpwall,vsvac,
     &     vtvac,vtwall,vwall,xys,xyt,zpvac,zsvac,ztvac,zvac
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
            rvac(jk) =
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
     &        rvac(jk) *
     &        (rsvac*(vtvac*zpvac-vpvac*ztvac)+
     &         vsvac*(ztvac*rpvac-zpvac*rtvac)+
     &         zsvac*(rtvac*vpvac-rpvac*vtvac))
            vp(ni+i) = vp(ni+i) - bjac(jk,ni+i)
            gppl(jk,ni+i) =
     &        (rvac(jk)*rvac(jk)*vpvac*vpvac+rpvac*rpvac+zpvac*zpvac) /
     &        bjac(jk,ni+i)
            gtpl(jk,ni+i) =
     &        (rvac(jk)*rvac(jk)*vpvac*vtvac+rpvac*rtvac+zpvac*ztvac) /
     &        bjac(jk,ni+i)
            gttl(jk,ni+i) =
     &        (rvac(jk)*rvac(jk)*vtvac*vtvac+rtvac*rtvac+ztvac*ztvac) /
     &        bjac(jk,ni+i)
            gssu(jk,ni+i) =
     &        (rvac(jk)*rvac(jk)*vsvac*vpvac+rsvac*rpvac+zsvac*zpvac) /
     &        bjac(jk,ni+i)
            gstl(jk,ni+i) =
     &        (rvac(jk)*rvac(jk)*vsvac*vtvac+rsvac*rtvac+zsvac*ztvac) /
     &        bjac(jk,ni+i)
            gssl(jk,ni+i) =
     &        (rvac(jk)*rvac(jk)*vsvac*vsvac+rsvac*rsvac+zsvac*zsvac) /
     &        bjac(jk,ni+i)
          end do !
C
        ftp(ni+1) = 1.5*ftp(ni) - 0.5*ftp(ni-1)
        fpp(ni+1) = 1.5*fpp(ni) - 0.5*fpp(ni-1)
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
          rvmin = MIN(rvmin,rvac(jk))
        end do
 200    format (11x,i4,3x,1p3e15.6)
        write (iunit_16,200) ni+i, vp(ni+i), bjacmx, rvmin
C      if (i.eq.4)
C     $write (16,250) bjac(jk,ni-1),bjac(jk,ni),bjac(jk,ni+1)
C     $,bjac(jk,ni+2),bjac(jk,ni+3),bjac(ni+4)
C 25   continue
C      endif
C 250  format (1p6e10.3)
C
        if (rvmin.lt.0.0.or.bjacmx.ge.0.) goto 1000
      end do
      return
 1000 if (rvmin .lt. 0.) then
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
