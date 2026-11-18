! Exercise production PLAVAC/VACMET against analytic surfaces, including
! geometrically empty basis modes and the toroidal coordinate branch seam.
program test_wall_geometry
  use tpr_param, only: lscreen_trp, lrun_error, iunit_16, iunit_19
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: ni=2,nj=16,nk=8,njk=nj*nk
  real :: reference(njk,6), wall(njk,6), pi
  integer :: nsign, mode
  pi=4.*atan(1.)
  lscreen_trp=.false.
  open(unit=iunit_16,status='scratch')
  open(unit=iunit_19,status='scratch')
  call wall_case(0,0.,0.,reference)
  do nsign=-1,1,2
    call wall_case(nsign,0.,0.,wall)
    call close_to('zero harmonic leaves wall unchanged',maxval(abs(wall-reference)),0.,1.e-12)
    ! OFF17/OFF25 had fundamental R/Z coefficients of this order, despite
    ! almost twentyfold geometric symmetry. Their presence is transform noise.
    call wall_case(nsign,1.618e-14,2.782e-16,wall)
    call close_to('OFF17-sized noise leaves wall unchanged',maxval(abs(wall-reference)),0.,1.e-12)
    call wall_case(nsign,-5.968e-15,-2.625e-15,wall)
    call close_to('OFF25-sized noise leaves wall unchanged',maxval(abs(wall-reference)),0.,1.e-12)
    call wall_case(nsign,.1,.07,wall)
    call wall_case(nsign,0.,.07,wall)
  end do
  call authentic_helical_case()
  print *, 'PASS wall: empty/noisy basis modes, both signs and authentic QAS3 geometry'
  do mode=-1,2
    call vacuum_case(mode,1.6,1.65,.false.)
    call vacuum_case(mode,1.6,1.65,.true.)
    call vacuum_case(mode,1.6,1.6,.true.)
  end do
  print *, 'PASS vacuum: analytic metrics, axisymmetry and full-turn periodicity'
contains
  subroutine close_to(label,got,want,tolerance)
    character(*), intent(in) :: label
    real, intent(in) :: got,want,tolerance
    if (.not.ieee_is_finite(got).or.abs(got-want)>tolerance) then
      print *, 'FAIL ',label,': got, want, tolerance = ',got,want,tolerance
      stop 1
    end if
  end subroutine close_to

  subroutine wall_case(nsign,axis_r,axis_z,w)
    integer, intent(in) :: nsign
    real, intent(in) :: axis_r,axis_z
    real, intent(out) :: w(njk,6)
    integer :: lmnb,l,k,j,nowall,offset,idx
    integer, allocatable :: mb(:),nb(:)
    real :: s(0:ni+1),pviout,pviin,walout,walin,theta,phi,torwal,r_expected,rp_expected
    real, allocatable :: ts(:,:),tc(:,:),fri(:,:),fzi(:,:),fphvi(:,:),fr(:,:),fz(:,:),fphv(:,:)
    real :: p(njk,18),a
    lmnb=3; offset=0
    if(nsign/=0) then
      lmnb=4; offset=1
    end if
    allocate(mb(lmnb),nb(lmnb),ts(njk,lmnb),tc(njk,lmnb),fri(lmnb,0:ni), &
      fzi(lmnb,0:ni),fphvi(lmnb,0:ni),fr(lmnb,ni),fz(lmnb,ni),fphv(lmnb,ni))
    mb=0; nb=0
    if(nsign/=0) nb(2)=nsign
    mb(2+offset)=1; mb(3+offset)=2
    fri=0.; fzi=0.; fphvi=0.; fr=0.; fz=0.; fphv=0.
    fri(1,:)=3.; fri(2+offset,:)=1.; fri(3+offset,:)=.2
    fzi(2+offset,:)=1.
    if(nsign/=0) then
      fri(2,:)=axis_r; fzi(2,:)=axis_z
    end if
    do l=1,lmnb
      fr(l,:)=fri(l,ni); fz(l,:)=fzi(l,ni)
    end do
    do k=1,nk
      phi=2.*pi*(k-1)/nk
      do j=1,nj
        idx=(k-1)*nj+j; theta=2.*pi*(j-1)/nj
        do l=1,lmnb
          ts(idx,l)=sin(mb(l)*theta-nb(l)*phi)
          tc(idx,l)=cos(mb(l)*theta-nb(l)*phi)
        end do
      end do
    end do
    s=[0.,.5,1.,1.25];p=0.;w=0.;pviout=0.;pviin=0.;walout=0.;walin=0.;nowall=-1
    lrun_error=.false.
    call PLAVAC(lmnb,ni,nk,njk,nowall,1,1,1./njk,.25,1.2,2./3.,pviout,pviin,walout,walin,s,mb,nb, &
      ts,tc,fri,fzi,fphvi,fr,fz,fphv,p(:,1),p(:,2),p(:,3),p(:,4),p(:,5),p(:,6),p(:,7),p(:,8),p(:,9), &
      p(:,10),p(:,11),p(:,12),p(:,13),p(:,14),p(:,15),p(:,16),p(:,17),p(:,18), &
      w(:,1),w(:,2),w(:,3),w(:,4),w(:,5),w(:,6))
    if(lrun_error) stop 2
    torwal=0.
    if(max(abs(axis_r),abs(axis_z))>.01) torwal=.04*1.2**(2./3.)
    do k=1,nk
      phi=2.*pi*(k-1)/nk
      do j=1,nj
        idx=(k-1)*nj+j; theta=2.*pi*(j-1)/nj
        a=-nsign*phi
        r_expected=3.+1.2*cos(theta)+.24*cos(2.*theta)+axis_r*cos(a)-.5*torwal*(1.+cos(a))
        rp_expected=nsign*(axis_r-.5*torwal)*sin(a)
        call close_to('wall radius matches analytic prescribed surface',w(idx,1),r_expected,1.e-12)
        call close_to('wall toroidal derivative has the correct sign',w(idx,5),rp_expected,1.e-12)
        call close_to('wall height retains true helical axis',w(idx,2),1.2*sin(theta)+axis_z*sin(a),1.e-12)
      end do
    end do
  end subroutine wall_case

  subroutine authentic_helical_case()
    integer, parameter :: nja=64,nka=48,na=nja*nka
    integer :: lmnb,nper,l,k,j,idx,id,nowall,m,n
    integer, allocatable :: mb(:),nb(:)
    real :: s(0:3),theta,phi,pviout,pviin,walout,walin,coeff(6),rcoef,zcoef
    real, allocatable :: ts(:,:),tc(:,:),fri(:,:),fzi(:,:),fphvi(:,:),fr(:,:),fz(:,:),fphv(:,:)
    real :: p(na,18),w(na,6)
    logical :: found
    open(90,file='qas3_pvi.data',status='old');read(90,*)lmnb,nper
    allocate(mb(lmnb),nb(lmnb),ts(na,lmnb),tc(na,lmnb),fri(lmnb,0:ni), &
      fzi(lmnb,0:ni),fphvi(lmnb,0:ni),fr(lmnb,ni),fz(lmnb,ni),fphv(lmnb,ni))
    do l=1,lmnb
      read(90,'(3i4,6e11.3)')id,mb(l),nb(l),coeff
      fri(l,:)=coeff(1);fzi(l,:)=coeff(3);fphvi(l,:)=coeff(5)
      fr(l,:)=coeff(1);fz(l,:)=coeff(3);fphv(l,:)=coeff(5)
    end do
    close(90)
    p=0.;w=0.
    do k=1,nka
      phi=2.*pi*(k-1)/(nka*nper)
      do j=1,nja
        idx=(k-1)*nja+j;theta=2.*pi*(j-1)/nja;p(idx,2)=phi;p(idx,8)=1.
        do l=1,lmnb
          ts(idx,l)=sin(mb(l)*theta-nb(l)*phi)
          tc(idx,l)=cos(mb(l)*theta-nb(l)*phi)
        end do
      end do
    end do
    s=[0.,.5,1.,1.25];pviout=0.;pviin=0.;walout=0.;walin=0.;nowall=-1
    lrun_error=.false.
    call PLAVAC(lmnb,ni,nka,na,nowall,1,nper,1./na,.25,1.2,.66667,pviout,pviin,walout,walin,s,mb,nb, &
      ts,tc,fri,fzi,fphvi,fr,fz,fphv,p(:,1),p(:,2),p(:,3),p(:,4),p(:,5),p(:,6),p(:,7),p(:,8),p(:,9), &
      p(:,10),p(:,11),p(:,12),p(:,13),p(:,14),p(:,15),p(:,16),p(:,17),p(:,18), &
      w(:,1),w(:,2),w(:,3),w(:,4),w(:,5),w(:,6))
    if(lrun_error) stop 4
    ! This frozen geometry's fundamental wall coefficient comes from the
    ! pre-fix implementation: a resolved helical axis keeps that prescription.
    open(90,file='tpr16_dat_wall',status='old');read(90,*)lmnb,nper
    found=.false.
    do l=1,lmnb
      read(90,*)m,n,rcoef,zcoef
      if(m==0.and.n==nper) then
        found=.true.
        call close_to('authentic helical QAS3 wall radius coefficient preserved',rcoef,.062413822899818963,1.e-12)
        call close_to('authentic helical QAS3 wall height coefficient preserved',zcoef,-.1623,1.e-12)
      end if
    end do
    close(90)
    if(.not.found) stop 5
  end subroutine authentic_helical_case

  subroutine vacuum_case(nowall,pvac,qvac,helical)
    integer, intent(in) :: nowall
    real, intent(in) :: pvac,qvac
    logical, intent(in) :: helical
    integer, parameter :: nt=4,np=3,n=nt*np
    real :: tor(n),s(0:3),vp(3),ftp(3),fpp(3),metric(n,0:3,7),saved(n,7),rvac(n)
    real :: p(n,18),w(n,6),theta,phi,lambda,lp,lt,ls,lsp,lst
    real :: u,c1,c2,c3,c4,c5,c6,r,rs,rt,rp,zs,zt,zp,vs,vt,vphi,jac,expected(7),wall_lambda
    integer :: j,k,idx,turn,nn
    s=[0.,.5,1.,1.25]; u=.5; nn=abs(nowall)
    c1=1.-nn*u**pvac; c2=.125*(1.-nn*u**(pvac-1.)); c3=nn*u**qvac
    c4=-nn*pvac/.25*u**(pvac-1.); c5=1.-nn*pvac*u**(pvac-1.); c6=nn*qvac/.25*u**(qvac-1.)
    do turn=0,1
      do k=1,np
        ! Same physical poloidal point at three toroidal sections, including
        ! both sides of the angle branch seam, then a shifted coordinate chart.
        phi=pi*(k-1)+turn*2.*pi
        do j=1,nt
          idx=(k-1)*nt+j; theta=2.*pi*(j-1)/nt
          tor(idx)=phi
          lambda=0.; lp=0.; lt=0.; ls=0.; lsp=0.; lst=0.
          if(helical) then
            lambda=.03*sin(theta+phi); lp=.03*cos(theta+phi); lt=lp
            ls=.02*sin(theta+phi); lsp=.02*cos(theta+phi); lst=lsp
          end if
          p(idx,:)=[3.+cos(theta),phi+lambda,sin(theta),-sin(theta),lt,cos(theta), &
            0.,1.+lp,0.,.4*cos(theta),ls,.4*sin(theta),-.4*sin(theta),lst,.4*cos(theta),0.,lsp,0.]
          w(idx,:)=[3.+1.2*cos(theta),1.2*sin(theta),-1.2*sin(theta),1.2*cos(theta),0.,0.]
          r=c1*p(idx,1)+c3*w(idx,1)+c2*p(idx,10)
          rs=c4*p(idx,1)+c6*w(idx,1)+c5*p(idx,10)
          zs=c4*p(idx,3)+c6*w(idx,2)+c5*p(idx,12)
          rt=c1*p(idx,4)+c3*w(idx,3)+c2*p(idx,13)
          zt=c1*p(idx,6)+c3*w(idx,4)+c2*p(idx,15)
          rp=0.; zp=0.; wall_lambda=0.
          if(nowall<0) wall_lambda=1.
          vs=(c4+c6*wall_lambda)*lambda+c5*ls
          vt=(c1+c3*wall_lambda)*lt+c2*lst
          vphi=1.+(c1+c3*wall_lambda)*lp+c2*lsp
          jac=r*(-rs*vphi*zt+vs*(zt*rp-zp*rt)+zs*rt*vphi)
          expected=[jac,(r*r*vt*vt+rt*rt+zt*zt)/jac, &
            (r*r*vphi*vt+rp*rt+zp*zt)/jac,(r*r*vphi*vphi+rp*rp+zp*zp)/jac, &
            (r*r*vs*vphi+rs*rp+zs*zp)/jac,(r*r*vs*vt+rs*rt+zs*zt)/jac, &
            (r*r*vs*vs+rs*rs+zs*zs)/jac]
          if(turn==0) saved(idx,:)=expected
        end do
      end do
      metric=0.; vp=0.; ftp=0.; fpp=0.; lrun_error=.false.
      call VACMET(1,ni,n,nowall,1,.25,pvac,qvac,1./n,0.,s,vp,ftp,fpp,tor, &
        metric(:,:,1),metric(:,:,2),metric(:,:,3),metric(:,:,4),metric(:,:,5),metric(:,:,6),metric(:,:,7), &
        p(:,1),p(:,2),p(:,3),p(:,4),p(:,5),p(:,6),p(:,7),p(:,8),p(:,9), &
        p(:,10),p(:,11),p(:,12),p(:,13),p(:,14),p(:,15),p(:,16),p(:,17),p(:,18), &
        w(:,1),w(:,2),w(:,3),w(:,4),w(:,5),w(:,6),rvac)
      if(lrun_error) then
        print *, 'FAIL valid analytic vacuum was rejected: NOWALL, PVAC, QVAC = ',nowall,pvac,qvac
        stop 3
      end if
      do idx=1,n
        call close_to('vacuum metrics agree with analytic periodic map', &
          maxval(abs(metric(idx,3,:)-saved(idx,:))),0.,1.e-10)
      end do
      if(.not.helical) then
        do k=2,np
          call close_to('axisymmetric vacuum metrics independent of toroidal angle', &
            maxval(abs(metric((k-1)*nt+1:k*nt,3,:)-metric(1:nt,3,:))),0.,1.e-12)
        end do
      end if
    end do
  end subroutine vacuum_case
end program test_wall_geometry
