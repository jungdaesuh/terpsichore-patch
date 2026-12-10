! Copyright 2026 terpsichore-patch contributors
! Part of terpsichore-patch, a modified TERPSICHORE (2025 SPC-EPFL).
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
! ----------------------------------------------------------------------
!
! Unit & in-process tests for:
!   1. Flag & diagnostic lifecycle (TPRALLOC / tpr_check_emit_eq_compat)
!   2. INTEXT & intext_parity_half parity exponent & bounded plateau
!   3. METRIC & PLAVAC_SEP 3-pt quadratic parity-Lagrange exactness
!      (plus NI == 2 2-pt boundary fallback)
!   4. BOPHYS TERPSICHORE EQ CHECK classification, SIGBS(:,1) preservation,
!      and TERPS_EQ_GATE=strict thresholds.

program test_eq_parity_unit
  use tpr_param
  use physeq, only: nper, tpi, pi, eps, dth, dph, dtdp
  use triggs, only: nx
  implicit none

  external :: TPRALLOC, TPRDEALLOC

  open (newunit=iunit_16, status='scratch', form='formatted')
  open (newunit=iunit_17, status='scratch', form='formatted')
  open (newunit=iunit_19, status='scratch', form='formatted')

  call test_flag_lifecycle()
  call test_intext_parity_exactness()
  call test_metric_and_plavac_quadratic_parity()
  call test_plavac_ni2_fallback()
  call test_bophys_eq_check_and_strict_gate()

  close (iunit_16)
  close (iunit_17)
  close (iunit_19)
  write (6, '(a)') 'EQ_PARITY_HALF FORTRAN UNIT DRIVER: ALL CHECKS PASSED'
contains

  subroutine require(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
      write (0, '(a,a)') 'FAIL: ', trim(msg)
      error stop 1
    end if
  end subroutine require

  subroutine test_flag_lifecycle()
    character(len=256) :: ln
    integer :: ios, n_ph, n_v1, n_st

    lradial_v1_sqrt_s = .true.
    lradial_parity_half = .true.
    leq_gate_strict = .true.
    leq_check_only = .true.
    insol_eq = 2
    eq_check_status = 'FOLDED_SURFACE'
    eq_check_min_vp = -9.0
    call TPRALLOC
    call require(.not. lradial_v1_sqrt_s, 'TPRALLOC resets lradial_v1_sqrt_s')
    call require(.not. lradial_parity_half, 'TPRALLOC resets lradial_parity_half')
    call require(.not. leq_gate_strict, 'TPRALLOC resets leq_gate_strict')
    call require(.not. leq_check_only, 'TPRALLOC resets leq_check_only')
    call require(insol_eq == 0, 'TPRALLOC resets insol_eq')
    call require(trim(eq_check_status) == 'UNSET', 'TPRALLOC resets eq_check_status')
    call require(eq_check_min_vp == 0.0, 'TPRALLOC resets eq_check_min_vp')

    ! INSOL=1 must reject parity_half just like v1_sqrt_s.
    lscreen_trp = .false.
    lradial_parity_half = .true.
    call tpr_check_emit_eq_compat(1)
    call require(lrun_error, 'parity_half rejected on INSOL=1')

    ! INSOL=0 with parity_half + strict gate emits exact disjoint COMPAT lines.
    call TPRALLOC
    lscreen_trp = .false.
    rewind (iunit_16)
    lradial_parity_half = .true.
    leq_gate_strict = .true.
    call tpr_check_emit_eq_compat(0)
    call require(.not. lrun_error, 'parity_half + strict accepted on INSOL=0')

    rewind (iunit_16)
    n_ph = 0
    n_v1 = 0
    n_st = 0
    do
      read (iunit_16, '(a)', iostat=ios) ln
      if (ios /= 0) exit
      if (index(ln, 'TERPSICHORE COMPAT: TERPS_RADIAL_DERIV=parity_half active') > 0) n_ph = n_ph + 1
      if (index(ln, 'TERPS_RADIAL_DERIV=v1_sqrt_s active') > 0) n_v1 = n_v1 + 1
      if (index(ln, 'TERPSICHORE COMPAT: TERPS_EQ_GATE=strict active') > 0) n_st = n_st + 1
    end do
    call require(n_ph == 1, 'parity_half COMPAT emitted once')
    call require(n_v1 == 0, 'parity_half never emits v1_sqrt_s active')
    call require(n_st == 1, 'TERPS_EQ_GATE=strict COMPAT emitted once')
    rewind (iunit_16)
    write (6, '(a)') '  PASS: test_flag_lifecycle'
  end subroutine test_flag_lifecycle

  subroutine test_intext_parity_exactness()
    integer, parameter :: ni_t = 4, lmnv_t = 5, lmnb_t = 5, nj_t = 16, nk_t = 8
    integer, parameter :: njk_t = nj_t * nk_t
    integer :: mx_t(lmnv_t), i, jk, j, k
    real :: frv_t(lmnv_t, 0:ni_t), fzv_t(lmnv_t, 0:ni_t)
    real :: fr_leg(lmnb_t, ni_t), fz_leg(lmnb_t, ni_t)
    real :: fr_par(lmnb_t, ni_t), fz_par(lmnb_t, ni_t)
    real :: fr_ph(lmnb_t, ni_t), fz_ph(lmnb_t, ni_t)
    real :: r_t(njk_t, 0:ni_t), z_t(njk_t, 0:ni_t)
    real :: gttv_t(njk_t, 0:ni_t), gtpv_t(njk_t, 0:ni_t), gppv_t(njk_t, 0:ni_t)
    real :: dummy_trig(4), s_int, s_half, th, ph
    real :: r_ex, rt_ex, rp_ex, zt_ex, zp_ex, gtt_ex, gtp_ex, gpp_ex
    external :: INTEXT, intext_parity_half

    call TPRALLOC
    pi = 4.0 * atan(1.0)
    tpi = 2.0 * pi
    nper = 2
    nj = nj_t
    dummy_trig = 0.0
    if (allocated(nx)) deallocate(nx)
    allocate(nx(lmnv_t))

    ! Modes: m = 0, 1, 2, 48 (core plateau), 49 (odd sqrt(s))
    mx_t = [0, 1, 2, 48, 49]
    nx   = [0, 0, nper, 0, -nper]
    frv_t = 0.0
    fzv_t = 0.0
    do i = 0, ni_t
      s_int = real(i) / real(ni_t)
      frv_t(1, i) = 3.0 + 0.4 * s_int               ! m=0: linear in s
      frv_t(2, i) = 0.25 * sqrt(s_int)              ! m=1: exact sqrt(s)
      fzv_t(2, i) = 0.30 * sqrt(s_int)
      frv_t(3, i) = 0.12 * s_int                    ! m=2: exact O(s)
      fzv_t(3, i) = -0.08 * s_int
      if (i == 1) frv_t(4, i) = 1.0e-4              ! m=48: VMEC core plateau at I=1 only!
      frv_t(5, i) = 0.05 * sqrt(s_int)              ! m=49: odd high-m sqrt(s)
      fzv_t(5, i) = 0.04 * sqrt(s_int)
    end do

    r_t = 0.0
    z_t = 0.0
    lradial_parity_half = .false.
    call INTEXT(ni_t, njk_t, lmnv_t, lmnb_t, mx_t, fr_leg, fz_leg, frv_t, fzv_t, &
                dummy_trig, dummy_trig, r_t, z_t)

    r_t = 0.0
    z_t = 0.0
    lradial_parity_half = .true.
    call INTEXT(ni_t, njk_t, lmnv_t, lmnb_t, mx_t, fr_par, fz_par, frv_t, fzv_t, &
                dummy_trig, dummy_trig, r_t, z_t)

    r_t = 0.0
    z_t = 0.0
    gttv_t = 0.0
    gtpv_t = 0.0
    gppv_t = 0.0
    call intext_parity_half(ni_t, njk_t, lmnv_t, lmnb_t, mx_t, fr_ph, fz_ph, &
                            frv_t, fzv_t, r_t, z_t, gttv_t, gtpv_t, gppv_t)

    ! Legacy INTEXT blows up m=48 plateau at I=2 by 0.5*(1.5)**24 = 8417.06x,
    ! whereas parity_half bounds it by 0.5x!
    call require(fr_leg(4, 2) > 8400.0 * 1.0e-4, 'legacy INTEXT m=48 I=2 8417x amplification')
    call require(abs(fr_par(4, 2) - 0.5e-4) < 1.0e-16, 'parity_half INTEXT m=48 I=2 bounded 0.5x')
    call require(maxval(abs(fr_par - fr_ph)) < 1.0e-15, 'INTEXT(parity_half) == intext_parity_half FR')
    call require(maxval(abs(fz_par - fz_ph)) < 1.0e-15, 'INTEXT(parity_half) == intext_parity_half FZ')

    ! Exact recovery of m=0, m=1 (sqrt(s)), m=2 (s), m=49 (sqrt(s)) at all half-grid cells!
    do i = 1, ni_t
      s_half = (real(i) - 0.5) / real(ni_t)
      call require(abs(fr_ph(1, i) - (3.0 + 0.4 * s_half)) < 1.0e-14, 'm=0 exact linear')
      call require(abs(fr_ph(2, i) - 0.25 * sqrt(s_half)) < 1.0e-14, 'm=1 exact sqrt(s)')
      call require(abs(fr_ph(3, i) - 0.12 * s_half) < 1.0e-14, 'm=2 exact linear O(s) incl I=1')
      call require(abs(fr_ph(5, i) - 0.05 * sqrt(s_half)) < 1.0e-14, 'm=49 exact sqrt(s)')
    end do

    ! Check half-grid metric synthesis (gttv, gtpv, gppv) on cell I=3 (where m=48 plateau is 0).
    i = 3
    s_half = (real(i) - 0.5) / real(ni_t)
    do k = 1, nk_t
      ph = tpi * real(k - 1) / real(nk_t * nper)
      do j = 1, nj_t
        th = tpi * real(j - 1) / real(nj_t)
        jk = (k - 1) * nj_t + j
        r_ex = (3.0 + 0.4*s_half) &
             + 0.25*sqrt(s_half)*cos(th) &
             + 0.12*s_half*cos(2.0*th - real(nper)*ph) &
             + 0.05*sqrt(s_half)*cos(49.0*th + real(nper)*ph)
        rt_ex = -0.25*sqrt(s_half)*sin(th) &
              - 2.0*0.12*s_half*sin(2.0*th - real(nper)*ph) &
              - 49.0*0.05*sqrt(s_half)*sin(49.0*th + real(nper)*ph)
        rp_ex = real(nper)*0.12*s_half*sin(2.0*th - real(nper)*ph) &
              - real(nper)*0.05*sqrt(s_half)*sin(49.0*th + real(nper)*ph)
        zt_ex = 0.30*sqrt(s_half)*cos(th) &
              + 2.0*(-0.08*s_half)*cos(2.0*th - real(nper)*ph) &
              + 49.0*0.04*sqrt(s_half)*cos(49.0*th + real(nper)*ph)
        zp_ex = -real(nper)*(-0.08*s_half)*cos(2.0*th - real(nper)*ph) &
              + real(nper)*0.04*sqrt(s_half)*cos(49.0*th + real(nper)*ph)
        gtt_ex = rt_ex**2 + zt_ex**2
        gtp_ex = rt_ex*rp_ex + zt_ex*zp_ex
        gpp_ex = rp_ex**2 + zp_ex**2 + r_ex**2
        call require(abs(gttv_t(jk, i) - gtt_ex) < 1.0e-11, 'intext_parity_half gttv exact')
        call require(abs(gtpv_t(jk, i) - gtp_ex) < 1.0e-11, 'intext_parity_half gtpv exact')
        call require(abs(gppv_t(jk, i) - gpp_ex) < 1.0e-11, 'intext_parity_half gppv exact')
      end do
    end do
    deallocate(nx)
    write (6, '(a)') '  PASS: test_intext_parity_exactness'
  end subroutine test_intext_parity_exactness

  subroutine test_metric_and_plavac_quadratic_parity()
    integer, parameter :: ni_t = 6, ivac_t = 4, lmnb_t = 4
    integer, parameter :: nj_t = 24, nk_t = 12, njk_t = nj_t * nk_t
    integer :: mb_t(lmnb_t), nb_t(lmnb_t), i, j, k, jk
    real :: s_t(0:ni_t+ivac_t), fpp_t(ni_t), ftp_t(ni_t), cjv_t(ni_t), civ_t(ni_t)
    real :: fr_t(lmnb_t, ni_t), fz_t(lmnb_t, ni_t), fphv_t(lmnb_t, ni_t)
    real :: fbsq_t(lmnb_t, ni_t), fgparp_t(lmnb_t, ni_t), fgperp_t(lmnb_t, ni_t)
    real :: fsigmb_t(lmnb_t, ni_t)
    real :: fri_t(lmnb_t, 0:ni_t), fzi_t(lmnb_t, 0:ni_t), fphvi_t(lmnb_t, 0:ni_t)
    real :: r_t(njk_t, 0:ni_t), z_t(njk_t, 0:ni_t), phv_t(njk_t, ni_t)
    real :: rt_t(njk_t, ni_t), zt_t(njk_t, ni_t), rp_t(njk_t, ni_t), zp_t(njk_t, ni_t)
    real :: rs_t(njk_t, ni_t), zs_t(njk_t, ni_t), rsq_t(njk_t, ni_t)
    real :: ri_t(njk_t, 0:ni_t), zi_t(njk_t, 0:ni_t), phvi_t(njk_t, 0:ni_t)
    real :: bsq_t(njk_t, 0:ni_t), bjac_t(njk_t, 0:ni_t), vjac_t(njk_t, 0:ni_t)
    real :: gttl_t(njk_t, 0:ni_t), gtpl_t(njk_t, 0:ni_t), gppl_t(njk_t, 0:ni_t)
    real :: gssl_t(njk_t, 0:ni_t), gstl_t(njk_t, 0:ni_t), gspl_t(njk_t, 0:ni_t)
    real :: phvp_t(njk_t), phvt_t(njk_t), gparp_t(njk_t, ni_t)
    real :: gperp_t(njk_t, ni_t), sigmab_t(njk_t, ni_t), trig_dummy(4)
    real :: rpvi(njk_t), vpvi(njk_t), zpvi(njk_t), rtpvi(njk_t), vtpvi(njk_t), ztpvi(njk_t)
    real :: rppvi(njk_t), vppvi(njk_t), zppvi(njk_t), rspvi(njk_t), vspvi(njk_t), zspvi(njk_t)
    real :: rstpvi(njk_t), vstpvi(njk_t), zstpvi(njk_t), rsppvi(njk_t), vsppvi(njk_t), zsppvi(njk_t)
    real :: rwall(njk_t), zwall(njk_t), rtwall(njk_t), ztwall(njk_t), rpwall(njk_t), zpwall(njk_t)
    real :: sh, th, ph, rmxpvi, rinpvi, rmxwal, rinwal
    real :: r_ex, z_ex, v_ex, rs_ex, zs_ex, vs_ex
    external :: METRIC, PLAVAC_SEP

    call TPRALLOC
    lscreen_trp = .false.
    lradial_parity_half = .true.
    pi = 4.0 * atan(1.0)
    tpi = 2.0 * pi
    nper = 3
    nj = nj_t
    dth = 1.0 / real(nj_t)
    dph = 1.0 / real(nk_t)
    dtdp = dth * dph
    trig_dummy = 0.0

    do i = 0, ni_t + ivac_t
      s_t(i) = real(i) / real(ni_t)
    end do

    ! Modes: (0,0), (1,0), (4, nper), (2, nper)
    mb_t = [0, 1, 4, 2]
    nb_t = [0, 0, nper, nper]
    fr_t = 0.0; fz_t = 0.0; fphv_t = 0.0
    fbsq_t = 0.0; fgparp_t = 0.0; fgperp_t = 0.0; fsigmb_t = 0.0
    fbsq_t(1, :) = 1.5
    fsigmb_t(1, :) = 1.0
    fpp_t = 0.3
    ftp_t = -1.0
    cjv_t = 0.1
    civ_t = -1.2

    do i = 1, ni_t
      sh = 0.5 * (s_t(i) + s_t(i - 1))
      fr_t(1, i)   = 4.0 - 0.15*sh + 0.06*sh**2
      fr_t(2, i)   = sqrt(sh) * (0.40 - 0.05*sh + 0.02*sh**2)
      fz_t(2, i)   = sqrt(sh) * (0.45 + 0.03*sh - 0.01*sh**2)
      fr_t(3, i)   = 0.04*sh - 0.015*sh**2
      fz_t(3, i)   = -0.03*sh + 0.012*sh**2
      fphv_t(4, i) = 0.02*sh + 0.008*sh**2
    end do

    ! Deliberately corrupt integer-grid fri_t/fzi_t/fphvi_t with huge sentinels
    ! to prove METRIC and PLAVAC_SEP under parity_half ignore EXTINT's s^(m/2) arrays!
    fri_t = 1.0e12; fzi_t = -1.0e12; fphvi_t = 1.0e12
    ri_t = 1.0e12; zi_t = -1.0e12; phvi_t = 1.0e12
    phv_t = 0.0

    call METRIC(ni_t, njk_t, lmnb_t, s_t, fpp_t, ftp_t, cjv_t, civ_t, mb_t, nb_t, &
                trig_dummy, trig_dummy, r_t, z_t, phv_t, rt_t, zt_t, rp_t, zp_t, &
                rs_t, zs_t, rsq_t, ri_t, zi_t, phvi_t, bsq_t, bjac_t, vjac_t, &
                gttl_t, gtpl_t, gppl_t, gssl_t, gstl_t, gspl_t, fr_t, fz_t, fbsq_t, &
                fphv_t, phvp_t, phvt_t, fgparp_t, gparp_t, fgperp_t, gperp_t, &
                fsigmb_t, sigmab_t)

    do i = 1, ni_t
      sh = 0.5 * (s_t(i) + s_t(i - 1))
      do k = 1, nk_t
        ph = tpi * real(k - 1) / real(nk_t * nper)
        do j = 1, nj_t
          th = tpi * real(j - 1) / real(nj_t)
          jk = (k - 1) * nj_t + j
          rs_ex = (-0.15 + 0.12*sh) &
                + (0.20/sqrt(sh) - 0.075*sqrt(sh) + 0.05*sh*sqrt(sh)) * cos(th) &
                + (0.04 - 0.03*sh) * cos(4.0*th - real(nper)*ph)
          zs_ex = (0.225/sqrt(sh) + 0.045*sqrt(sh) - 0.025*sh*sqrt(sh)) * sin(th) &
                + (-0.03 + 0.024*sh) * sin(4.0*th - real(nper)*ph)
          call require(abs(rs_t(jk, i) - rs_ex) < 1.0e-11, 'METRIC quadratic parity RS exact')
          call require(abs(zs_t(jk, i) - zs_ex) < 1.0e-11, 'METRIC quadratic parity ZS exact')
        end do
      end do
    end do

    rpvi = 0.0; vpvi = 0.0; zpvi = 0.0; rtpvi = 0.0; vtpvi = 0.0; ztpvi = 0.0
    rppvi = 0.0; vppvi = 0.0; zppvi = 0.0; rspvi = 0.0; vspvi = 0.0; zspvi = 0.0
    rstpvi = 0.0; vstpvi = 0.0; zstpvi = 0.0; rsppvi = 0.0; vsppvi = 0.0; zsppvi = 0.0
    rwall = 0.0; zwall = 0.0; rtwall = 0.0; ztwall = 0.0; rpwall = 0.0; zpwall = 0.0
    call PLAVAC_SEP(lmnb_t, ni_t, nj_t, nk_t, njk_t, -1, ivac_t, nper, dtdp, &
                    0.5, 0.5, 0.0, rmxpvi, rinpvi, rmxwal, rinwal, s_t, mb_t, nb_t, &
                    fri_t, fzi_t, fphvi_t, fr_t, fz_t, fphv_t, &
                    rpvi, vpvi, zpvi, rtpvi, vtpvi, ztpvi, rppvi, vppvi, zppvi, &
                    rspvi, vspvi, zspvi, rstpvi, vstpvi, zstpvi, rsppvi, vsppvi, zsppvi, &
                    rwall, zwall, rtwall, ztwall, rpwall, zpwall)
    call require(.not. lrun_error, 'PLAVAC_SEP succeeded without error')

    sh = 1.0
    do k = 1, nk_t
      ph = tpi * real(k - 1) / real(nk_t * nper)
      do j = 1, nj_t
        th = tpi * real(j - 1) / real(nj_t)
        jk = (k - 1) * nj_t + j
        r_ex = (4.0 - 0.15 + 0.06) &
             + (0.40 - 0.05 + 0.02) * cos(th) &
             + (0.04 - 0.015) * cos(4.0*th - real(nper)*ph)
        z_ex = (0.45 + 0.03 - 0.01) * sin(th) &
             + (-0.03 + 0.012) * sin(4.0*th - real(nper)*ph)
        v_ex = (0.02 + 0.008) * sin(2.0*th - real(nper)*ph)
        rs_ex = (-0.15 + 0.12) &
              + (0.20 - 0.075 + 0.05) * cos(th) &
              + (0.04 - 0.03) * cos(4.0*th - real(nper)*ph)
        zs_ex = (0.225 + 0.045 - 0.025) * sin(th) &
              + (-0.03 + 0.024) * sin(4.0*th - real(nper)*ph)
        vs_ex = (0.02 + 0.016) * sin(2.0*th - real(nper)*ph)
        call require(abs(rpvi(jk) - r_ex) < 1.0e-11, 'PLAVAC_SEP PVI R exact')
        call require(abs(zpvi(jk) - z_ex) < 1.0e-11, 'PLAVAC_SEP PVI Z exact')
        call require(abs(vpvi(jk) - v_ex) < 1.0e-11, 'PLAVAC_SEP PVI PHV exact')
        call require(abs(rspvi(jk) - rs_ex) < 1.0e-11, 'PLAVAC_SEP PVI RS exact')
        call require(abs(zspvi(jk) - zs_ex) < 1.0e-11, 'PLAVAC_SEP PVI ZS exact')
        call require(abs(vspvi(jk) - vs_ex) < 1.0e-11, 'PLAVAC_SEP PVI PHVS exact')
      end do
    end do
    write (6, '(a)') '  PASS: test_metric_and_plavac_quadratic_parity'
  end subroutine test_metric_and_plavac_quadratic_parity

  subroutine test_plavac_ni2_fallback()
    integer, parameter :: ni_t = 2, ivac_t = 2, lmnb_t = 2
    integer, parameter :: nj_t = 12, nk_t = 4, njk_t = nj_t * nk_t
    integer :: mb_t(lmnb_t), nb_t(lmnb_t), i, j, k, jk
    real :: s_t(0:ni_t+ivac_t), sh, th, rmxpvi, rinpvi, rmxwal, rinwal
    real :: fr_t(lmnb_t, ni_t), fz_t(lmnb_t, ni_t), fphv_t(lmnb_t, ni_t)
    real :: fri_t(lmnb_t, 0:ni_t), fzi_t(lmnb_t, 0:ni_t), fphvi_t(lmnb_t, 0:ni_t)
    real :: rpvi(njk_t), vpvi(njk_t), zpvi(njk_t), rtpvi(njk_t), vtpvi(njk_t), ztpvi(njk_t)
    real :: rppvi(njk_t), vppvi(njk_t), zppvi(njk_t), rspvi(njk_t), vspvi(njk_t), zspvi(njk_t)
    real :: rstpvi(njk_t), vstpvi(njk_t), zstpvi(njk_t), rsppvi(njk_t), vsppvi(njk_t), zsppvi(njk_t)
    real :: rwall(njk_t), zwall(njk_t), rtwall(njk_t), ztwall(njk_t), rpwall(njk_t), zpwall(njk_t)
    real :: r_ex, rs_ex
    external :: PLAVAC_SEP

    call TPRALLOC
    lscreen_trp = .false.
    lradial_parity_half = .true.
    pi = 4.0 * atan(1.0)
    tpi = 2.0 * pi
    nper = 1
    nj = nj_t
    dtdp = 1.0 / real(njk_t)
    do i = 0, ni_t + ivac_t
      s_t(i) = real(i) / real(ni_t)
    end do
    mb_t = [0, 1]
    nb_t = [0, 0]
    fphv_t = 0.0
    do i = 1, ni_t
      sh = 0.5 * (s_t(i) + s_t(i - 1))
      fr_t(1, i) = 3.5 - 0.10*sh
      fz_t(1, i) = 0.0
      fr_t(2, i) = sqrt(sh) * (0.30 + 0.04*sh)
      fz_t(2, i) = sqrt(sh) * 0.30
    end do
    fri_t = 1.0e9; fzi_t = 1.0e9; fphvi_t = 1.0e9
    rpvi = 0.0; vpvi = 0.0; zpvi = 0.0; rtpvi = 0.0; vtpvi = 0.0; ztpvi = 0.0
    rppvi = 0.0; vppvi = 0.0; zppvi = 0.0; rspvi = 0.0; vspvi = 0.0; zspvi = 0.0
    rstpvi = 0.0; vstpvi = 0.0; zstpvi = 0.0; rsppvi = 0.0; vsppvi = 0.0; zsppvi = 0.0
    rwall = 0.0; zwall = 0.0; rtwall = 0.0; ztwall = 0.0; rpwall = 0.0; zpwall = 0.0

    call PLAVAC_SEP(lmnb_t, ni_t, nj_t, nk_t, njk_t, -1, ivac_t, nper, dtdp, &
                    0.5, 0.5, 0.0, rmxpvi, rinpvi, rmxwal, rinwal, s_t, mb_t, nb_t, &
                    fri_t, fzi_t, fphvi_t, fr_t, fz_t, fphv_t, &
                    rpvi, vpvi, zpvi, rtpvi, vtpvi, ztpvi, rppvi, vppvi, zppvi, &
                    rspvi, vspvi, zspvi, rstpvi, vstpvi, zstpvi, rsppvi, vsppvi, zsppvi, &
                    rwall, zwall, rtwall, ztwall, rpwall, zpwall)
    call require(.not. lrun_error, 'PLAVAC_SEP NI=2 fallback succeeded')
    do k = 1, nk_t
      do j = 1, nj_t
        th = tpi * real(j - 1) / real(nj_t)
        jk = (k - 1) * nj_t + j
        r_ex  = 3.40 + 0.34 * cos(th)
        rs_ex = -0.10 + (0.15 + 0.06) * cos(th)
        call require(abs(rpvi(jk) - r_ex) < 1.0e-12, 'PLAVAC_SEP NI=2 R exact')
        call require(abs(rspvi(jk) - rs_ex) < 1.0e-12, 'PLAVAC_SEP NI=2 RS exact')
      end do
    end do
    write (6, '(a)') '  PASS: test_plavac_ni2_fallback'
  end subroutine test_plavac_ni2_fallback

  subroutine run_bophys_case(vp_scale_i2, pth_slope, cj_slope, lpress_in, insol_in, &
                             strict_in, parity_in, sigbs1_out)
    real, intent(in) :: vp_scale_i2, pth_slope, cj_slope
    integer, intent(in) :: lpress_in, insol_in
    logical, intent(in) :: strict_in, parity_in
    real, intent(out) :: sigbs1_out

    integer, parameter :: ni_t = 4, nj_t = 8, nk_t = 4, njk_t = nj_t * nk_t
    integer, parameter :: lmnb_t = 2, mm_t = 2, nmin_t = 0, nmax_t = 0
    integer :: lfrz_t(0:LFRZ_EQ_MMAX, nmin_t:nmax_t), mb_t(lmnb_t), nb_t(lmnb_t), i
    real :: s_t(0:ni_t), ftp_t(ni_t+1), fpp_t(ni_t+1), ftpp_t(ni_t+1), fppp_t(ni_t+1)
    real :: ci_t(ni_t), cj_t(ni_t), cip_t(ni_t), cjp_t(ni_t), pp_t(ni_t), wmag_t(ni_t)
    real :: vp_t(ni_t), cipi_t(ni_t), cjpi_t(ni_t), pvpi_t(ni_t), pth_t(ni_t), ppi_t(ni_t)
    real :: equi_t(ni_t), civ_t(ni_t), cjv_t(ni_t), vvp_t(ni_t), trig_dummy(4)
    real :: gttl_t(njk_t, 0:ni_t), gtpl_t(njk_t, 0:ni_t), gppl_t(njk_t, 0:ni_t)
    real :: gssu_t(njk_t, 0:ni_t), gstl_t(njk_t, 0:ni_t), gspl_t(njk_t, 0:ni_t)
    real :: bjac_t(njk_t, 0:ni_t), bjacs_t(njk_t, 0:ni_t), vjac_t(njk_t, 0:ni_t)
    real :: sigbs_t(njk_t, 0:ni_t), bp_t(njk_t, 0:ni_t), bt_t(njk_t, 0:ni_t)
    real :: bsq_t(njk_t, 0:ni_t), fri_t(lmnb_t, 0:ni_t), fbjac_t(lmnb_t, 0:ni_t)
    real :: fgparp_t(lmnb_t, ni_t), fsigbs_t(lmnb_t, 0:ni_t), fphv_t(lmnb_t, ni_t)
    real :: fbsq_t(lmnb_t, ni_t), glm_t(ni_t, 4), bgradg_t(njk_t)
    real :: gparp_t(njk_t, ni_t), parpav_t(ni_t), parpvi_t(ni_t), sigmab_t(njk_t, ni_t)
    real :: taub_t(njk_t, ni_t), gperp_t(njk_t, ni_t), ftaub_t(lmnb_t, ni_t)
    real :: fgperp_t(lmnb_t, ni_t), pphotj_t(njk_t, ni_t), fparjp_t(lmnb_t, ni_t)
    real :: fpark_t(lmnb_t, ni_t), parjp_t(njk_t, ni_t), parkur_t(njk_t, ni_t)
    real :: sh
    external :: BOPHYS

    call TPRALLOC
    lscreen_trp = .false.
    insol_eq = insol_in
    leq_gate_strict = strict_in
    lradial_parity_half = parity_in
    pi = 4.0 * atan(1.0)
    tpi = 2.0 * pi
    nper = 1
    nj = nj_t
    eps = 0.25
    dtdp = 1.0 / real(njk_t)
    trig_dummy = 0.0
    lfrz_t = 0
    lfrz_t(0, 0) = 1
    lfrz_t(1, 0) = 1
    mb_t = [0, 1]
    nb_t = [0, 0]

    do i = 0, ni_t
      s_t(i) = real(i) / real(ni_t)
    end do
    ftp_t = 1.0; ftp_t(ni_t+1) = 0.0
    fpp_t = 0.5; fpp_t(ni_t+1) = 0.0
    ftpp_t = 0.0; fppp_t = 0.0

    ! Use LCURRF = 2 so CI = CIV = -1.0 (CIPI = 0) and CJ = CJV = cj_slope * sh:
    ! with fpp(i) = 0.5 + 0.08*(sh - 0.25), FPPI(1) == 0.50 identically while
    ! magnetic shear fppp /= 0 everywhere (for Mercier), so PPI(1) = 0.5*cj_slope
    ! and PVPI(1) = pth_slope!
    do i = 1, ni_t
      sh = 0.5 * (s_t(i) + s_t(i - 1))
      fpp_t(i) = 0.5 + 0.08 * (sh - 0.25)
      civ_t(i) = -1.0
      cjv_t(i) = cj_slope * sh
      pth_t(i) = 1.0 + pth_slope * sh
    end do
    vvp_t = 1.0
    gttl_t = 1.0; gtpl_t = 0.0; gppl_t = 1.0
    gssu_t = 1.0; gstl_t = 0.0; gspl_t = 0.0
    bjac_t = -1.0
    vjac_t = -1.0
    vjac_t(:, 2) = -vp_scale_i2
    bsq_t = 1.0
    fri_t = 0.0; fri_t(1, :) = 4.0
    fbjac_t = 0.0; fbjac_t(1, 1:ni_t) = -1.0
    ! Give m=1 a distinct FBJAC on cell 1 vs cells 2,3 to verify SIGBS(:,1) handling!
    fbjac_t(2, 1) = -0.20
    fbjac_t(2, 2) = -0.02
    fbjac_t(2, 3) = -0.02
    fbjac_t(2, 4) = -0.02
    fgparp_t = 0.0; fsigbs_t = 0.0; fphv_t = 0.0
    fbsq_t = 0.0; fbsq_t(1, :) = 1.0
    glm_t = 0.0; bgradg_t = 0.0; gparp_t = 0.0
    parpav_t = 0.0; parpvi_t = 0.0; sigmab_t = 1.0
    taub_t = 1.0; gperp_t = 0.0; ftaub_t = 0.0; ftaub_t(1, :) = 1.0
    fgperp_t = 0.0; pphotj_t = 0.0; fparjp_t = 0.0; fpark_t = 0.0
    parjp_t = 0.0; parkur_t = 0.0

    call BOPHYS(ni_t, njk_t, lmnb_t, 1, mm_t, nmin_t, nmax_t, 2, 0, &
                lpress_in, 1.0e-5, 1.0e-3, dtdp, s_t, ftp_t, fpp_t, ftpp_t, fppp_t, &
                ci_t, cj_t, cip_t, cjp_t, pp_t, wmag_t, vp_t, cipi_t, cjpi_t, &
                pvpi_t, pth_t, ppi_t, equi_t, civ_t, cjv_t, vvp_t, mb_t, nb_t, &
                trig_dummy, trig_dummy, lfrz_t, gttl_t, gtpl_t, gppl_t, gssu_t, &
                gstl_t, gspl_t, bjac_t, bjacs_t, vjac_t, sigbs_t, bp_t, bt_t, &
                bsq_t, fri_t, fbjac_t, fgparp_t, fsigbs_t, fphv_t, fbsq_t, glm_t, &
                bgradg_t, gparp_t, parpav_t, parpvi_t, sigmab_t, taub_t, gperp_t, &
                ftaub_t, fgperp_t, pphotj_t, fparjp_t, fpark_t, parjp_t, parkur_t, &
                1.0)
    sigbs1_out = maxval(abs(sigbs_t(:, 1)))
  end subroutine run_bophys_case

  subroutine test_bophys_eq_check_and_strict_gate()
    real :: sig_leg, sig_par, dummy_sig
    character(len=24) :: s_fmt

    ! 1. Clean OK case: PPI = -1e-3 == PVPI = -1e-3, vp_ratio = 1.0
    call run_bophys_case(1.0, -1.0e-3, -2.0e-3, 0, 0, .true., .false., sig_leg)
    call require(trim(eq_check_status) == 'OK', 'BOPHYS STATUS=OK')
    call require(.not. lrun_error, 'STATUS=OK passes strict gate')

    call run_bophys_case(1.0, -1.0e-3, -2.0e-3, 0, 0, .true., .true., sig_par)
    call require(trim(eq_check_status) == 'OK', 'BOPHYS STATUS=OK under parity_half')
    call require(.not. lrun_error, 'STATUS=OK passes strict gate under parity_half')
    call require(sig_par > 5.0 * sig_leg, 'parity_half preserves reconstructed SIGBS(:,1)')

    ! 2. Mild WARN (max_vp_dev = 0.10: >0.05 WARN, <=0.20 strict passes)
    call run_bophys_case(1.10, -1.0e-3, -2.0e-3, 0, 0, .true., .true., dummy_sig)
    call require(trim(eq_check_status) == 'WARN', 'max_vp_dev=0.10 -> STATUS=WARN')
    call require(.not. lrun_error, 'max_vp_dev=0.10 allowed under strict gate (<=0.20)')

    ! 3. Severe VP deviation (max_vp_dev = 0.25 > 0.20 -> strict rejects)
    call run_bophys_case(1.25, -1.0e-3, -2.0e-3, 0, 0, .false., .true., dummy_sig)
    call require(trim(eq_check_status) == 'WARN', 'max_vp_dev=0.25 -> STATUS=WARN')
    call require(.not. lrun_error, 'max_vp_dev=0.25 non-fatal when gate!=strict')
    call run_bophys_case(1.25, -1.0e-3, -2.0e-3, 0, 0, .true., .true., dummy_sig)
    call require(lrun_error, 'max_vp_dev=0.25 rejected under strict gate')

    ! 4. Mild EQUI1 (PPI = -1.5e-3, PVPI = -1.0e-3 -> EQUI1 = -0.20: >0.15 WARN, <=0.25 passes)
    call run_bophys_case(1.0, -1.0e-3, -3.0e-3, 0, 0, .true., .true., dummy_sig)
    call require(trim(eq_check_status) == 'WARN', '|EQUI1|=0.20 -> STATUS=WARN')
    call require(.not. lrun_error, '|EQUI1|=0.20 allowed under strict gate (<=0.25)')

    ! 5. Severe EQUI1 (PPI = -1.8e-3, PVPI = -1.0e-3 -> |EQUI1| = 0.2857 > 0.25 -> strict rejects)
    call run_bophys_case(1.0, -1.0e-3, -3.6e-3, 0, 0, .true., .true., dummy_sig)
    call require(trim(eq_check_status) == 'WARN', '|EQUI1|=0.286 -> STATUS=WARN')
    call require(lrun_error, '|EQUI1|=0.286 rejected under strict gate')

    ! 6. PP1_SIGN_FLIP (PVPI = -1e-3 < 0, PPI = +2e-4 > 0 with LPRESS=0)
    call run_bophys_case(1.0, -1.0e-3, +4.0e-4, 0, 0, .false., .false., dummy_sig)
    call require(trim(eq_check_status) == 'PP1_SIGN_FLIP', 'PP1*PVPI1<0 -> PP1_SIGN_FLIP')
    call require(.not. lrun_error, 'PP1_SIGN_FLIP non-fatal by default')
    call run_bophys_case(1.0, -1.0e-3, +4.0e-4, 0, 0, .true., .false., dummy_sig)
    call require(lrun_error, 'PP1_SIGN_FLIP rejected under strict gate')

    ! With LPRESS=2 (input dP/ds used directly for PP), PP(1) == PVPI(1) < 0 -> no sign flip!
    call run_bophys_case(1.0, -1.0e-3, -2.0e-3, 2, 0, .true., .true., dummy_sig)
    call require(trim(eq_check_status) == 'OK', 'LPRESS=2 clean case -> OK')
    call require(.not. lrun_error, 'LPRESS=2 passes strict gate')

    ! 7. FOLDED_SURFACE (min_vp_ratio = -0.50 <= 0.0; takes precedence over PP1_SIGN_FLIP)
    call run_bophys_case(-0.50, -1.0e-3, +4.0e-4, 0, 0, .false., .false., dummy_sig)
    call require(trim(eq_check_status) == 'FOLDED_SURFACE', 'min_vp_ratio<=0 -> FOLDED_SURFACE')
    call require(.not. lrun_error, 'FOLDED_SURFACE non-fatal by default')
    call run_bophys_case(-0.50, -1.0e-3, +4.0e-4, 0, 0, .true., .false., dummy_sig)
    call require(lrun_error, 'FOLDED_SURFACE rejected under strict gate')

    ! 8. INSOL=1 (Solov'ev) skips EQ CHECK and strict gate
    call run_bophys_case(-0.50, -1.0e-3, +4.0e-4, 0, 1, .true., .false., dummy_sig)
    call require(trim(eq_check_status) == 'UNSET', 'INSOL=1 skips TERPSICHORE EQ CHECK')
    call require(.not. lrun_error, 'INSOL=1 never triggers VMEC EQ gate')

    ! 9. Extreme-scale FPE & 3-digit exponent formatting safety under -ffpe-trap
    call tpr_format_sci(9.9999999e+99, s_fmt)
    call require(index(s_fmt, 'E') > 0, 'tpr_format_sci preserves E near 1e100')
    call tpr_format_sci(1.0e-100, s_fmt)
    call require(index(s_fmt, 'E') > 0, 'tpr_format_sci preserves E at 1e-100')
    ! Underflow-free sign-flip check: pp1 = +1e-305, pvpi1 = -1e-11 (product would underflow!)
    call run_bophys_case(1.0, -1.0e-11, +2.0e-305, 0, 0, .true., .false., dummy_sig)
    call require(trim(eq_check_status) == 'PP1_SIGN_FLIP', 'underflow-free PP1_SIGN_FLIP')
    call require(lrun_error, 'underflow-free PP1_SIGN_FLIP rejected under strict gate')

    write (6, '(a)') '  PASS: test_bophys_eq_check_and_strict_gate'
  end subroutine test_bophys_eq_check_and_strict_gate

end program test_eq_parity_unit
