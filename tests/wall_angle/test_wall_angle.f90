! Regression tests for the opt-in TERPS_WALL_ANGLE=pvi_geom wall map.
program test_wall_angle
  use tpr_param, only: lscreen_trp, lrun_error, iunit_16, &
       lwall_angle_pvi_geom
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
       ieee_quiet_nan
  implicit none
  integer, parameter :: njk=128
  real, parameter :: pi=3.1415926535897932
  real :: pol(njk), tor(njk), rpvi(njk), zpvi(njk), rtpvi(njk), &
       ztpvi(njk), rppvi(njk), zppvi(njk)
  integer :: mwall(13), nwall(13)
  real :: frwall(13), fzwall(13)
  real :: rw(njk), zw(njk), rtw(njk), ztw(njk), rpw(njk), zpw(njk)
  real :: rw2(njk), zw2(njk), rtw2(njk), ztw2(njk), rpw2(njk), zpw2(njk)
  real :: ueval(njk)
  integer :: jk
  real :: h, fd, err, gwall, awall, ewall

  lscreen_trp = .false.
  open(unit=iunit_16, status='scratch')

  gwall = 0.90306
  awall = 0.145
  ewall = 0.89986
  call wall_spectrum_ref(mwall, nwall, frwall, fzwall, gwall, &
       0.17960, ewall, -0.00325)
  do jk = 1, njk
    pol(jk) = -pi + 2.0*pi*real(jk-1)/real(njk)
    tor(jk) = 0.37 + 0.19*real(mod(jk-1, 7))
    call pvi_shape(pol(jk), tor(jk), gwall, awall, ewall, rpvi(jk), &
         zpvi(jk), rtpvi(jk), ztpvi(jk), rppvi(jk), zppvi(jk))
  end do
  lrun_error = .false.
  call CONWAL_GEOM(njk, tor, mwall, nwall, frwall, fzwall, rpvi, &
       zpvi, rtpvi, ztpvi, rppvi, zppvi, gwall, ewall, rw, zw, rtw, &
       ztw, rpw, zpw)
  call expect('CONWAL_GEOM clean call', .not. lrun_error)
  call expect('nonzero toroidal wall derivatives exercised', &
       maxval(abs(rpw)) > 1.0e-2 .and. maxval(abs(zpw)) > 1.0e-2)
  ! Non-circular curve identity check against legacy CONWAL at u(jk).
  do jk = 1, njk
    ueval(jk) = atan2(zpvi(jk)/ewall, rpvi(jk)-gwall)
  end do
  call CONWAL(njk, ueval, tor, mwall, nwall, frwall, fzwall, &
       rw2, zw2, rtw2, ztw2, rpw2, zpw2)
  err = max(maxval(abs(rw - rw2)), maxval(abs(zw - zw2)))
  call close_to('physical wall curve identity vs legacy CONWAL', &
       err, 0.0, 1.0e-13)
  h = 1.0e-6
  err = 0.0
  do jk = 1, njk
    fd = (wall_r(pol(jk)+h, tor(jk)) - &
         wall_r(pol(jk)-h, tor(jk))) / (2.0*h)
    err = max(err, abs(rtw(jk)-fd))
    fd = (wall_z(pol(jk)+h, tor(jk)) - &
         wall_z(pol(jk)-h, tor(jk))) / (2.0*h)
    err = max(err, abs(ztw(jk)-fd))
    fd = (wall_r(pol(jk), tor(jk)+h) - &
         wall_r(pol(jk), tor(jk)-h)) / (2.0*h)
    err = max(err, abs(rpw(jk)-fd))
    fd = (wall_z(pol(jk), tor(jk)+h) - &
         wall_z(pol(jk), tor(jk)-h)) / (2.0*h)
    err = max(err, abs(zpw(jk)-fd))
  end do
  call close_to('wall derivatives vs central differences', err, &
       0.0, 1.0e-8)
  call expect('derivatives finite', all(ieee_is_finite(rtw)) .and. &
       all(ieee_is_finite(ztw)) .and. all(ieee_is_finite(rpw)) .and. &
       all(ieee_is_finite(zpw)))
  print *, 'PASS wall_angle: curve identity and derivatives'

  call test_fold_elimination()
  call test_fail_closed()

  lwall_angle_pvi_geom = .true.
  call TPRALLOC
  call expect('TPRALLOC resets pvi_geom flag', &
       .not. lwall_angle_pvi_geom)
  print *, 'PASS wall_angle: TPRALLOC reset'
  print *, 'PASS wall_angle: all tests'

contains

  real function wall_r(p, t)
    real, intent(in) :: p, t
    real :: r, z, rt, zt, rp, zp, u
    integer :: l
    call pvi_shape(p, t, gwall, awall, ewall, r, z, rt, zt, rp, zp)
    u = atan2(z/ewall, r-gwall)
    wall_r = 0.0
    do l = 1, 13
      wall_r = wall_r + frwall(l)*cos(mwall(l)*u - nwall(l)*t)
    end do
  end function wall_r

  real function wall_z(p, t)
    real, intent(in) :: p, t
    real :: r, z, rt, zt, rp, zp, u
    integer :: l
    call pvi_shape(p, t, gwall, awall, ewall, r, z, rt, zt, rp, zp)
    u = atan2(z/ewall, r-gwall)
    wall_z = 0.0
    do l = 1, 13
      wall_z = wall_z + fzwall(l)*sin(mwall(l)*u - nwall(l)*t)
    end do
  end function wall_z

  subroutine pvi_shape(p, t, g, a, e, r, z, rt, zt, rp, zp)
    real, intent(in) :: p, t, g, a, e
    real, intent(out) :: r, z, rt, zt, rp, zp
    real :: th, th_p, th_t, rad, rad_p, rad_t
    ! 3D Boozer-lagged PVI with strong poloidal and toroidal variation.
    th = p + 0.42*sin(p) + 0.18*sin(2.0*p - 5.0*t)
    th_p = 1.0 + 0.42*cos(p) + 0.36*cos(2.0*p - 5.0*t)
    th_t = -0.90*cos(2.0*p - 5.0*t)
    rad = a * (1.0 + 0.08*cos(p - 5.0*t))
    rad_p = -0.08*a*sin(p - 5.0*t)
    rad_t = 0.40*a*sin(p - 5.0*t)
    r = g + rad*cos(th)
    z = e * rad*sin(th)
    rt = rad_p*cos(th) - rad*sin(th)*th_p
    zt = e * (rad_p*sin(th) + rad*cos(th)*th_p)
    rp = rad_t*cos(th) - rad*sin(th)*th_t
    zp = e * (rad_t*sin(th) + rad*cos(th)*th_t)
  end subroutine pvi_shape

  subroutine test_fold_elimination()
    integer, parameter :: nf=128, nivac=8
    real :: pf(nf), rf(nf), zf(nf), rtf(nf), ztf(nf), rppf(nf), &
         zppf(nf), tw(nf), rwf(nf), zwf(nf), rtwf(nf), ztwf(nf), &
         rpwf(nf), zpwf(nf), vpv(nf), vtp(nf), vpp(nf), vsp(nf), &
         vstp(nf), vsp2(nf), vspp(nf), zsp2(nf)
    real :: sp(0:nivac+2), vp(0:nivac+2), ftp(0:nivac+2), &
         fpp(0:nivac+2), bjac(nf,0:nivac+2), gttl(nf,0:nivac+2), &
         gtpl(nf,0:nivac+2), gppl(nf,0:nivac+2), gssu(nf,0:nivac+2), &
         gstl(nf,0:nivac+2), gssl(nf,0:nivac+2), rvac(nf), &
         rsp(nf), zsp(nf), rstp(nf), zstp(nf), rspp(nf), zspp(nf)
    integer :: mw(13), nw(13), j, i
    real :: fw(13), fz(13), gw, ew, dw, ds, pv, qv
    logical :: ok_bjac
    gw = 0.90306
    ew = 0.89986
    dw = -0.00325
    ds = 0.25
    pv = 1.0001
    qv = 1.0001
    call wall_spectrum_ref(mw, nw, fw, fz, gw, 0.17960, ew, dw)
    do j = 1, nf
      pf(j) = -pi + 2.0*pi*real(j-1)/real(nf)
      tw(j) = 0.0
      call pvi_lagged(pf(j), gw, 0.128, ew, rf(j), zf(j), rtf(j), &
           ztf(j))
      rppf(j) = 0.0
      zppf(j) = 0.0
    end do
    sp = 0.0
    sp(0) = 0.0
    sp(1) = 0.5
    sp(2) = 1.0
    do i = 1, nivac
      sp(2+i) = 1.0 + real(i)*ds/real(nivac)
    end do
    ftp = 0.0
    fpp = 0.0
    rsp = 0.0
    zsp = 0.0
    rstp = 0.0
    zstp = 0.0
    rspp = 0.0
    zspp = 0.0
    vpv = 0.0
    vtp = 0.0
    vpp = 1.0
    vsp = 0.0
    vstp = 0.0
    vsp2 = 0.0
    vspp = 0.0
    zsp2 = 0.0
    lrun_error = .false.
    call CONWAL(nf, pf, tw, mw, nw, fw, fz, rwf, zwf, rtwf, ztwf, &
         rpwf, zpwf)
    call VACMET(nivac, 2, nf, 1, 2, ds, pv, qv, 1.0, 1.0, sp, vp, &
         ftp, fpp, tw, bjac, gttl, gtpl, gppl, gssu, gstl, gssl, rf, &
         vpv, zf, rtf, vtp, ztf, rppf, vpp, zppf, rsp, vsp, zsp, &
         rstp, vstp, zstp, rspp, vspp, zspp, rwf, zwf, rtwf, ztwf, &
         rpwf, zpwf, rvac)
    call expect('legacy Boozer wall folds vacuum', lrun_error)
    lrun_error = .false.
    call CONWAL_GEOM(nf, tw, mw, nw, fw, fz, rf, zf, rtf, ztf, rppf, &
         zppf, gw, ew, rwf, zwf, rtwf, ztwf, rpwf, zpwf)
    call expect('CONWAL_GEOM clean fold case', .not. lrun_error)
    call VACMET(nivac, 2, nf, 1, 2, ds, pv, qv, 1.0, 1.0, sp, vp, &
         ftp, fpp, tw, bjac, gttl, gtpl, gppl, gssu, gstl, gssl, rf, &
         vpv, zf, rtf, vtp, ztf, rppf, vpp, zppf, rsp, vsp, zsp, &
         rstp, vstp, zstp, rspp, vspp, zspp, rwf, zwf, rtwf, ztwf, &
         rpwf, zpwf, rvac)
    call expect('CONWAL_GEOM vacuum succeeds', .not. lrun_error)
    ok_bjac = .true.
    do i = 1, nivac
      do j = 1, nf
        if (.not. ieee_is_finite(bjac(j,2+i)) .or. &
             bjac(j,2+i) .ge. 0.0) ok_bjac = .false.
      end do
    end do
    call expect('all vacuum bjac negative', ok_bjac)
    print *, 'PASS wall_angle: fold elimination (legacy fail, geom pass)'
  end subroutine test_fold_elimination

  subroutine wall_spectrum_ref(m, n, fr, fz, g, a, e, d)
    integer, intent(out) :: m(13), n(13)
    real, intent(out) :: fr(13), fz(13)
    real, intent(in) :: g, a, e, d
    fr = 0.0
    fz = 0.0
    m = (/0,0,0,1,1,1,1,1,2,3,3,2,2/)
    n = 0
    fr(1) = g
    fr(5) = 0.5*(1.0+e)*a
    fz(5) = fr(5)
    fr(6) = 0.5*(1.0-e)*a
    fz(6) = -fr(6)
    fr(10) = 0.5*d
    fz(10) = fr(10)
    fr(11) = fr(10)
    fz(11) = -fr(10)
  end subroutine wall_spectrum_ref

  subroutine pvi_lagged(p, g, a, e, r, z, rt, zt)
    real, intent(in) :: p, g, a, e
    real, intent(out) :: r, z, rt, zt
    real :: lag, dlag
    lag = 0.45*sin(2.0*p)
    dlag = 0.90*cos(2.0*p)
    r = g + a*cos(p)
    z = e*(a*sin(p) + a*lag)
    rt = -a*sin(p)
    zt = e*(a*cos(p) + a*dlag)
  end subroutine pvi_lagged

  subroutine test_fail_closed()
    real :: r1(1), z1(1), rt1(1), zt1(1), rpp1(1), zpp1(1)
    real :: rw(1), zw(1), rtw(1), ztw(1), rpw(1), zpw(1)
    real :: r2p(2), z2p(2), rt2p(2), zt2p(2), rp2p(2), zp2p(2)
    real :: rw2p(2), zw2p(2), rtw2p(2), ztw2p(2), rpw2p(2), zpw2p(2)
    integer :: mw(13), nw(13)
    real :: fw(13), fz(13), nan
    mw = 0
    mw(5) = 1
    nw = 0
    fw = 0.0
    fz = 0.0
    fw(1) = 0.9
    fw(5) = 0.1
    fz(5) = 0.1
    r1 = 0.9
    z1 = 0.0
    rt1 = 0.0
    zt1 = 1.0
    rpp1 = 0.0
    zpp1 = 0.0
    lrun_error = .false.
    call CONWAL_GEOM(1, (/0.0/), mw, nw, fw, fz, r1, z1, rt1, zt1, &
         rpp1, zpp1, 0.9, 1.0, rw, zw, rtw, ztw, rpw, zpw)
    call expect('r2=0 fails closed', lrun_error)
    lrun_error = .false.
    call CONWAL_GEOM(1, (/0.0/), mw, nw, fw, fz, r1, z1, rt1, zt1, &
         rpp1, zpp1, 0.9, 0.0, rw, zw, rtw, ztw, rpw, zpw)
    call expect('EWALL=0 fails closed', lrun_error)
    nan = ieee_value(0.0, ieee_quiet_nan)
    r1 = 0.9
    z1 = nan
    lrun_error = .false.
    call CONWAL_GEOM(1, (/0.0/), mw, nw, fw, fz, r1, z1, rt1, zt1, &
         rpp1, zpp1, 0.9, 1.0, rw, zw, rtw, ztw, rpw, zpw)
    call expect('NaN input fails closed', lrun_error)
    if (.not. all(ieee_is_finite(rw))) stop 1
    ! Non-monotonic du/dpol sign flip fails closed.
    r2p = (/1.0, 1.0/)
    z2p = (/0.0, 0.0/)
    rt2p = (/0.0, 0.0/)
    zt2p = (/0.1, -0.1/)
    rp2p = (/0.0, 0.0/)
    zp2p = (/0.0, 0.0/)
    lrun_error = .false.
    call CONWAL_GEOM(2, (/0.0, 0.0/), mw, nw, fw, fz, r2p, z2p, &
         rt2p, zt2p, rp2p, zp2p, 0.9, 1.0, rw2p, zw2p, rtw2p, ztw2p, &
         rpw2p, zpw2p)
    call expect('non-monotonic upol fails closed', lrun_error)
    print *, 'PASS wall_angle: fail-closed degenerate inputs'
  end subroutine test_fail_closed

  subroutine expect(label, condition)
    character(*), intent(in) :: label
    logical, intent(in) :: condition
    if (.not. condition) then
      print *, 'FAIL ', label
      stop 1
    end if
  end subroutine expect

  subroutine close_to(label, got, want, tol)
    character(*), intent(in) :: label
    real, intent(in) :: got, want, tol
    if (.not. ieee_is_finite(got) .or. abs(got-want) > tol) then
      print *, 'FAIL ', label, ': got, want, tol = ', got, want, tol
      stop 1
    end if
  end subroutine close_to

end program test_wall_angle
