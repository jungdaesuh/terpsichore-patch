program test_modelk2_parity
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use tpr_param, only: iunit_16, int64
  implicit none

  interface
    subroutine MTASKA_ASSEMBLE(ni,ivac,nj,nk,njk,lmns,lss,nper, &
        mmaxdf,nmaxdf,llhspr,lrhspr,igreen,modelk,tpi,dtdp,cospar, &
        cospr2,s,ftp,fpp,ftpp,fppp,ci,cj,cip,cjp,pp,ql,ms,ns,msx,nsx, &
        lsx,bjac,bjacs,gssu,sigbs,gparp,gperp,sigmab,taub,pphotj, &
        parjp,parkur,gssl,gstl,gspl,gttl,gtpl,gppl,b,c,d,e,g,bl,bu, &
        bb,bc,bd,be,bg,c7,c8,c10)
      integer :: ni,ivac,nj,nk,njk,lmns,lss,nper,mmaxdf,nmaxdf,llhspr
      integer :: lrhspr,igreen,modelk
      integer :: ms(lmns),ns(lmns),msx(*),nsx(*)
      integer :: lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
      real :: tpi,dtdp,cospar,cospr2
      real :: s(0:ni+ivac),ftp(ni+1),fpp(ni+1),ftpp(ni+1),fppp(ni+1)
      real :: ci(ni),cj(ni),cip(ni),cjp(ni),pp(ni),ql(lmns)
      real :: bjac(njk,0:ni+ivac),bjacs(njk,0:ni),gssu(njk,0:ni+ivac)
      real :: sigbs(njk,0:ni),gparp(njk,ni),gperp(njk,ni),sigmab(njk,ni)
      real :: taub(njk,ni),pphotj(njk,ni),parjp(njk,ni),parkur(njk,ni)
      real :: gssl(njk,0:ni+ivac),gstl(njk,0:ni+ivac),gspl(njk,0:ni+ivac)
      real :: gttl(njk,0:ni+ivac),gtpl(njk,0:ni+ivac),gppl(njk,0:ni+ivac)
      real :: b(lmns,lmns,0:ni+ivac),c(lmns,lmns,ni+ivac)
      real :: d(lmns,lmns,ni+ivac),e(lmns,lmns,ni+ivac)
      real :: g(lmns,lmns,ni+ivac),bl(lmns,lmns,ni+ivac)
      real :: bu(lmns,lmns,ni+ivac),bb(lmns,lmns,0:ni)
      real :: bc(lmns,lmns,ni),bd(lmns,lmns,ni)
      real :: be(lmns,lmns,ni),bg(lmns,lmns,ni)
      real :: c7(*),c8(*),c10(*)
    end subroutine MTASKA_ASSEMBLE

    subroutine FOURIN(ni,ivac,njk,lmns,lss,nper,mmaxdf,nmaxdf,llhspr, &
        lssd,lssl,dtdp,cospar,cospr2,s,ftp,fpp,ftpp,fppp,ci,cj,cip, &
        cjp,pp,ql,ms,ns,lsx,bjac,bjacs,gssu,sigbs,gparp,gperp,sigmab, &
        taub,pphotj,parjp,parkur,gssl,gstl,gspl,gttl,gtpl,gppl,tss,tsc, &
        c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11,cna,cnb,modelk)
      integer :: ni,ivac,njk,lmns,lss,nper,mmaxdf,nmaxdf,llhspr
      integer :: lssd,lssl,modelk
      integer :: ms(*),ns(*)
      integer :: lsx(-mmaxdf:mmaxdf,-nmaxdf:nmaxdf,0:1)
      real :: dtdp,cospar,cospr2
      real :: s(0:*),ftp(*),fpp(*),ftpp(*),fppp(*)
      real :: ci(*),cj(*),cip(*),cjp(*),pp(*),ql(*)
      real :: bjac(njk,0:*),bjacs(njk,0:*),gssu(njk,0:*),sigbs(njk,0:*)
      real :: gparp(njk,ni),gperp(njk,ni),sigmab(njk,ni),taub(njk,ni)
      real :: pphotj(njk,ni),parjp(njk,ni),parkur(njk,ni)
      real :: gssl(njk,0:*),gstl(njk,0:*),gspl(njk,0:*)
      real :: gttl(njk,0:*),gtpl(njk,0:*),gppl(njk,0:*)
      real :: tss(lssd,*),tsc(max(lssl,lssd),*)
      real :: c0(lmns,lmns,*),c1(lmns,lmns,*),c2(lmns,lmns,*)
      real :: c3(lmns,lmns,*),c4(lmns,lmns,*),c5(lmns,lmns,*)
      real :: c6(lmns,lmns,*),c7(lmns,lmns,*),c8(lmns,lmns,*)
      real :: c9(lmns,lmns,*),c10(lmns,lmns,ni),c11(lmns,lmns,ni)
      real :: cna(6,0:*),cnb(6,0:*)
    end subroutine FOURIN
  end interface

  integer, parameter :: ni = 4, ivac = 0, nj = 24, nk = 16
  integer, parameter :: njk = nj * nk, nper = 3, lmns = 4
  integer, parameter :: mmaxdf = 12, nmaxdf = 12
  integer :: lss, lssd, lssl
  integer :: ms(lmns), ns(lmns)
  integer, allocatable :: msx(:), nsx(:), lsx(:,:,:)
  real :: tpi, dtdp, s(0:ni), ftp(ni+1), fpp(ni+1), ftpp(ni+1), fppp(ni+1)
  real :: ci(ni), cj(ni), cip(ni), cjp(ni), pp(ni), ql(lmns)
  real :: bjac(njk,0:ni), bjacs(njk,0:ni), gssu(njk,0:ni), sigbs(njk,0:ni)
  real :: gparp(njk,ni), gperp(njk,ni), sigmab(njk,ni), taub(njk,ni)
  real :: pphotj(njk,ni), parjp(njk,ni), parkur(njk,ni)
  real :: gssl(njk,0:ni), gstl(njk,0:ni), gspl(njk,0:ni)
  real :: gttl(njk,0:ni), gtpl(njk,0:ni), gppl(njk,0:ni)
  real :: th, ph, ang, sigtau, pgradt, dsvar, dsvar_r, si, siic, sqgbsq
  real :: t0, t8
  integer :: i, j, k, jk, lc, lr, md, nd, mxd, nxd, sc_unit
  integer :: mk_list(2), mcase, pcase
  real :: cp_list(2), cospar, cospr2

  tpi = 8.0 * atan(1.0)
  dtdp = 1.0 / real(nj * nk)
  ms = (/ 1, 2, 1, 3 /)
  ns = (/ 0, 1*nper, -1*nper, 2*nper /)
  do i = 0, ni
    s(i) = real(i) / real(ni)
  end do
  do i = 1, ni
    ftp(i) = 0.8 + 0.05 * i
    fpp(i) = 0.5 + 0.03 * i
    ftpp(i) = 0.02
    fppp(i) = 0.01
    ci(i) = -0.35 - 0.02 * i
    cj(i) = 1.40 + 0.04 * i
    cip(i) = 0.01
    cjp(i) = 0.02
    pp(i) = -0.05
  end do
  ftp(ni+1) = ftp(ni)
  fpp(ni+1) = fpp(ni)
  ftpp(ni+1) = ftpp(ni)
  fppp(ni+1) = fppp(ni)
  ql = 0.0

  allocate(lsx(-mmaxdf:mmaxdf, -nmaxdf:nmaxdf, 0:1))
  allocate(msx(2*lmns*lmns), nsx(2*lmns*lmns))
  lsx = 0
  lss = 0
  do lc = 1, lmns
    do lr = 1, lmns
      do mcase = 1, 2
        if (mcase == 1) then
          md = ms(lc) - ms(lr)
          nd = (ns(lc) - ns(lr)) / nper
        else
          md = ms(lc) + ms(lr)
          nd = (ns(lc) + ns(lr)) / nper
        end if
        if (lsx(md, nd, 0) == 0) then
          lss = lss + 1
          msx(lss) = md
          nsx(lss) = nd * nper
          lsx(md, nd, 0) = lss
        end if
      end do
    end do
  end do
  lssd = lss
  lssl = lss

  bjac = 1.0; bjacs = 0.0; gssu = 1.0; sigbs = 0.0
  gparp = 0.0; gperp = 0.0; sigmab = 1.0; taub = 1.0
  pphotj = 0.0; parjp = 0.0; parkur = 0.0
  gssl = 1.0; gstl = 0.0; gspl = 0.0
  gttl = 1.0; gtpl = 0.0; gppl = 1.0

  do i = 1, ni
    do k = 1, nk
      ph = (k - 1) * tpi / (nk * nper)
      do j = 1, nj
        th = (j - 1) * tpi / nj
        jk = (k - 1) * nj + j
        ! Stellarator-symmetric metric fields: EVEN functions of (th, ph)
        bjac(jk, i) = 1.4 + 0.15 * cos(th) + 0.08 * cos(2*th - nper*ph)
        gssl(jk, i) = 1.2 + 0.12 * cos(th + nper*ph) + 0.05 * cos(2*th)
        gssu(jk, i) = 1.6 + 0.18 * cos(th - nper*ph) + 0.07 * cos(2*nper*ph)
        sigmab(jk, i) = 1.1 + 0.05 * cos(th)
        taub(jk, i) = 1.05 + 0.04 * cos(th - nper*ph)
        gttl(jk, i) = 0.9 + 0.06 * cos(th)
        gtpl(jk, i) = 0.03 * cos(nper*ph)
        gppl(jk, i) = 1.3 + 0.05 * cos(th)
        gparp(jk, i) = 0.02 * cos(th)
        gperp(jk, i) = -0.01 * cos(nper*ph)
        parjp(jk, i) = 0.1 * cos(th - nper*ph)
        parkur(jk, i) = 0.11 * cos(th - nper*ph)
        ! Non-zero ODD off-diagonal metric coupling (sine harmonics)
        gstl(jk, i) = 0.14 * sin(th) + 0.09 * sin(th - nper*ph)
        gspl(jk, i) = -0.11 * sin(th + nper*ph) + 0.06 * sin(2*th - nper*ph)
        sigbs(jk, i) = sigmab(jk, i) * (fpp(i) * gstl(jk, i) + ftp(i) * gspl(jk, i))
        pphotj(jk, i) = 0.03 * sin(th - nper*ph)
      end do
    end do
  end do

  open(newunit=sc_unit, status='scratch', form='formatted')
  iunit_16 = sc_unit

  mk_list = (/ 2, 3 /)
  cp_list = (/ 1.0, -1.0 /)

  do mcase = 1, 2
    do pcase = 1, 2
      cospar = cp_list(pcase)
      cospr2 = 2.0 * cospar
      call check_one_case(mk_list(mcase), cospar, cospr2)
    end do
  end do

  close(sc_unit)
  deallocate(lsx, msx, nsx)
  print '(a)', 'MODELK=2/3 stellarator-symmetry parity (MTASKA_ASSEMBLE & FOURIN): PASS'

contains

  subroutine check_one_case(modelk_val, cpar, cpr2)
    integer, intent(in) :: modelk_val
    real, intent(in) :: cpar, cpr2
    real :: b(lmns,lmns,0:ni), c(lmns,lmns,ni), d(lmns,lmns,ni)
    real :: e(lmns,lmns,ni), g(lmns,lmns,ni), bl(lmns,lmns,ni)
    real :: bu(lmns,lmns,ni), bb(lmns,lmns,0:ni), bc(lmns,lmns,ni)
    real :: bd(lmns,lmns,ni), be(lmns,lmns,ni), bg(lmns,lmns,ni)
    real :: c7_pk(lmns*lmns*ni), c8_pk(lmns*lmns*ni), c10_pk(lmns*lmns*ni)
    real :: tss(lssd,njk), tsc(lssd,njk)
    real :: c0(lmns,lmns,ni), c1(lmns,lmns,ni), c2(lmns,lmns,ni)
    real :: c3(lmns,lmns,ni), c4(lmns,lmns,ni), c5(lmns,lmns,ni)
    real :: c6(lmns,lmns,ni), c7(lmns,lmns,ni), c8(lmns,lmns,ni)
    real :: c9(lmns,lmns,ni), c10(lmns,lmns,ni), c11(lmns,lmns,ni)
    real :: cna(6,0:lssd), cnb(6,0:lssd)
    real :: c8_ref(lmns,lmns), c10_ref(lmns,lmns), c11_ref(lmns,lmns)
    real :: a8v, a10v, a11v, xic, xir, etac, etar, max_c11
    real :: got_c8, got_c10, got_be, got_bg
    integer(int64) :: off, idx
    integer :: isurf, lr2, lc2

    do lr2 = 1, lss
      do k = 1, nk
        ph = (k - 1) * tpi / (nk * nper)
        do j = 1, nj
          th = (j - 1) * tpi / nj
          jk = (k - 1) * nj + j
          ang = msx(lr2) * th - nsx(lr2) * ph
          tsc(lr2, jk) = cos(ang)
          tss(lr2, jk) = sin(ang)
        end do
      end do
    end do

    call MTASKA_ASSEMBLE(ni,ivac,nj,nk,njk,lmns,lss,nper,mmaxdf,nmaxdf, &
        0,0,0,modelk_val,tpi,dtdp,cpar,cpr2,s,ftp,fpp,ftpp,fppp,ci,cj, &
        cip,cjp,pp,ql,ms,ns,msx,nsx,lsx,bjac,bjacs,gssu,sigbs,gparp, &
        gperp,sigmab,taub,pphotj,parjp,parkur,gssl,gstl,gspl,gttl,gtpl, &
        gppl,b,c,d,e,g,bl,bu,bb,bc,bd,be,bg,c7_pk,c8_pk,c10_pk)

    call FOURIN(ni,ivac,njk,lmns,lss,nper,mmaxdf,nmaxdf,0,lssd,lssl, &
        dtdp,cpar,cpr2,s,ftp,fpp,ftpp,fppp,ci,cj,cip,cjp,pp,ql,ms,ns, &
        lsx,bjac,bjacs,gssu,sigbs,gparp,gperp,sigmab,taub,pphotj,parjp, &
        parkur,gssl,gstl,gspl,gttl,gtpl,gppl,tss,tsc,c0,c1,c2,c3,c4,c5, &
        c6,c7,c8,c9,c10,c11,cna,cnb,modelk_val)

    ! Verify bulk interior plasma surface i = 2 against exact 2D quadrature
    isurf = 2
    sqgbsq = cj(isurf) * fpp(isurf) - ci(isurf) * ftp(isurf)
    si = 0.5 * (s(isurf) + s(isurf - 1))
    dsvar = ni * (s(isurf) - s(isurf - 1))
    dsvar_r = -dsvar
    c8_ref = 0.0; c10_ref = 0.0; c11_ref = 0.0

    do k = 1, nk
      ph = (k - 1) * tpi / (nk * nper)
      do j = 1, nj
        th = (j - 1) * tpi / nj
        jk = (k - 1) * nj + j
        a8v = bjac(jk, isurf)**2 * gssl(jk, isurf)
        if (modelk_val == 3) then
          a10v = bjac(jk, isurf)**2 * gssu(jk, isurf) / sqgbsq
        else
          a10v = bjac(jk, isurf)**2 * (gssu(jk, isurf) / sigmab(jk, isurf)) / sqgbsq
        end if
        a11v = -bjac(jk, isurf)**2 * (ci(isurf)*gstl(jk, isurf) + cj(isurf)*gspl(jk, isurf)) / sqgbsq
        do lr2 = 1, lmns
          if (cpar > 0.0) then
            xir = sin(ms(lr2) * th - ns(lr2) * ph)
            etar = cos(ms(lr2) * th - ns(lr2) * ph)
          else
            xir = cos(ms(lr2) * th - ns(lr2) * ph)
            etar = -sin(ms(lr2) * th - ns(lr2) * ph)
          end if
          do lc2 = 1, lmns
            if (cpar > 0.0) then
              xic = sin(ms(lc2) * th - ns(lc2) * ph)
              etac = cos(ms(lc2) * th - ns(lc2) * ph)
            else
              xic = cos(ms(lc2) * th - ns(lc2) * ph)
              etac = -sin(ms(lc2) * th - ns(lc2) * ph)
            end if
            c8_ref(lc2, lr2) = c8_ref(lc2, lr2) + 2.0 * dtdp * a8v * xic * xir
            c10_ref(lc2, lr2) = c10_ref(lc2, lr2) + 2.0 * dtdp * a10v * etac * etar
            c11_ref(lc2, lr2) = c11_ref(lc2, lr2) + 2.0 * dtdp * a11v * xic * etar
          end do
        end do
      end do
    end do

    off = int(isurf - 1, int64) * int(lmns, int64) * int(lmns, int64)
    max_c11 = 0.0
    do lr2 = 1, lmns
      if (.not. (ieee_is_finite(c10(lr2, lr2, isurf)) .and. &
          c10(lr2, lr2, isurf) > 0.1)) then
        error stop 'non-positive or non-finite diagonal C10'
      end if
      if (.not. (ieee_is_finite(bd(lr2, lr2, isurf)) .and. &
          bd(lr2, lr2, isurf) < -0.1 * dsvar)) then
        error stop 'unexpected or non-finite BD diagonal sign/scale'
      end if
      do lc2 = 1, lmns
        idx = off + int(lr2 - 1, int64) * int(lmns, int64) + int(lc2, int64)
        got_c8 = c8_pk(idx)
        got_c10 = c10_pk(idx)
        siic = 0.5 / si**ql(lc2)
        got_be = be(lc2, lr2, isurf) / (dsvar_r * siic)
        got_bg = bg(lr2, lc2, isurf) / (dsvar_r * siic)
        call assert_close('FOURIN C8 mismatch', c8(lc2, lr2, isurf), c8_ref(lc2, lr2))
        call assert_close('FOURIN C10 mismatch', c10(lc2, lr2, isurf), c10_ref(lc2, lr2))
        call assert_close('FOURIN C11 mismatch', c11(lc2, lr2, isurf), c11_ref(lc2, lr2))
        call assert_close('MTASKA C8 mismatch', got_c8, c8_ref(lc2, lr2))
        call assert_close('MTASKA C10 mismatch', got_c10, c10_ref(lc2, lr2))
        call assert_close('MTASKA BE mismatch', got_be, c11_ref(lc2, lr2))
        call assert_close('MTASKA BG mismatch', got_bg, c11_ref(lc2, lr2))
        call assert_close('MTASKA BD mismatch', bd(lc2, lr2, isurf), dsvar_r * c10_ref(lc2, lr2))
        if (.not. ieee_is_finite(got_be)) error stop 'non-finite MTASKA BE'
        max_c11 = max(max_c11, abs(got_be))
      end do
    end do
    if (.not. (ieee_is_finite(max_c11) .and. max_c11 >= 1.0e-4)) then
      error stop 'C11 collapsed to zero or non-finite'
    end if
    if (.not. (ieee_is_finite(c11_ref(1, 2)) .and. ieee_is_finite(c11_ref(2, 1)) .and. &
        abs(c11_ref(1, 2) - c11_ref(2, 1)) >= 1.0e-4)) then
      error stop 'expected finite non-symmetric C11 test fixture'
    end if
  end subroutine check_one_case

  subroutine assert_close(label, got, expect)
    character(len=*), intent(in) :: label
    real, intent(in) :: got, expect

    if (.not. (ieee_is_finite(got) .and. ieee_is_finite(expect) .and. &
        abs(got - expect) <= 1.0e-12)) then
      error stop label
    end if
  end subroutine assert_close

end program test_modelk2_parity
