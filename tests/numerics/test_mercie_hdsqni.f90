program test_mercie_hdsqni
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  interface
    subroutine mercie(ni, njk, lmnb, dtdp, ftp, fpp, ftpp, fppp, ci, cj, &
        pp, cjp, cip, mb, nb, tsin, gssu, fbjac, bjac, bjacs, parkur, &
        parjp, sigmab, taub, sigbs, gparp, gperp, glm, bgradg)
      integer :: ni, njk, lmnb
      integer :: mb(lmnb), nb(lmnb)
      real :: dtdp, ftp(ni + 1), fpp(ni + 1), ftpp(ni + 1), fppp(ni + 1)
      real :: ci(ni), cj(ni), pp(ni), cjp(ni), cip(ni)
      real :: tsin(njk, lmnb), gssu(njk, 0:ni)
      real :: fbjac(lmnb, 0:ni), bjac(njk, 0:ni), bjacs(njk, 0:ni)
      real :: parkur(njk, ni), parjp(njk, ni), sigmab(njk, ni)
      real :: taub(njk, ni), sigbs(njk, 0:ni)
      real :: gparp(njk, ni), gperp(njk, ni), glm(ni, 4), bgradg(njk)
    end subroutine mercie
  end interface

  integer, parameter :: ni = 1, njk = 2, lmnb = 1
  integer :: mb(lmnb), nb(lmnb)
  real :: dtdp, ftp(ni + 1), fpp(ni + 1), ftpp(ni + 1), fppp(ni + 1)
  real :: ci(ni), cj(ni), pp(ni), cjp(ni), cip(ni)
  real :: tsin(njk, lmnb), gssu(njk, 0:ni)
  real :: fbjac(lmnb, 0:ni), bjac(njk, 0:ni), bjacs(njk, 0:ni)
  real :: parkur(njk, ni), parjp(njk, ni), sigmab(njk, ni)
  real :: taub(njk, ni), sigbs(njk, 0:ni)
  real :: gparp(njk, ni), gperp(njk, ni), glm(ni, 4), bgradg(njk)
  real :: tiny, expected_huge

  dtdp = 1.0
  ftp = 0.0
  fpp = 1.0
  ftpp = 1.0
  fppp = 0.0
  ci = 0.0
  cj = 1.0
  pp = 0.0
  cjp = 0.0
  cip = 0.0
  mb = 0
  nb = 0
  tsin = 0.0
  gssu = 0.0
  gssu(:, 1) = 1.0
  fbjac = 0.0
  bjac = 0.0
  bjac(:, 1) = 1.0
  bjacs = 0.0
  sigmab = 1.0
  taub = 1.0
  sigbs = 0.0
  gparp = 0.0
  gperp = 0.0
  bgradg = 0.0
  tiny = 1.0e-300
  expected_huge = 1.0 - 0.5 * sqrt(1.0 / tiny)

  ! hdsq is finite while hdsqni is below tiny.
  parkur(:, 1) = (/ -1.0, 1.0 /)
  parjp(:, 1) = 0.0
  call mercie(ni, njk, lmnb, dtdp, ftp, fpp, ftpp, fppp, ci, cj, pp, &
      cjp, cip, mb, nb, tsin, gssu, fbjac, bjac, bjacs, parkur, parjp, &
      sigmab, taub, sigbs, gparp, gperp, glm, bgradg)
  call assert_close('hdsq-large glm(1,1)', glm(1, 1), -3.75)
  call assert_close('hdsq-large glm(1,2)', glm(1, 2), 0.75)
  call assert_close('hdsq-large glm(1,3)', glm(1, 3), 0.25)
  call assert_close('hdsq-large glm(1,4)', glm(1, 4), expected_huge)

  ! hdsq is below tiny while hdsqni is finite.
  parkur(:, 1) = 0.0
  parjp(:, 1) = (/ -1.0, 1.0 /)
  call mercie(ni, njk, lmnb, dtdp, ftp, fpp, ftpp, fppp, ci, cj, pp, &
      cjp, cip, mb, nb, tsin, gssu, fbjac, bjac, bjacs, parkur, parjp, &
      sigmab, taub, sigbs, gparp, gperp, glm, bgradg)
  call assert_close('hdsq-small glm(1,1)', glm(1, 1), 0.25)
  call assert_close('hdsq-small glm(1,2)', glm(1, 2), expected_huge)
  call assert_close('hdsq-small glm(1,3)', glm(1, 3), -3.75)
  call assert_close('hdsq-small glm(1,4)', glm(1, 4), 0.75)

  print '(a)', 'Mercier asymmetric hdsq/hdsqni clamps: PASS'

contains

  subroutine assert_close(label, actual, expected)
    character(len=*), intent(in) :: label
    real, intent(in) :: actual, expected
    real :: tolerance

    if (.not. ieee_is_finite(actual)) then
      error stop label // ': non-finite output'
    end if
    tolerance = 1.0e-12 * max(1.0, abs(expected))
    if (abs(actual - expected) > tolerance) then
      error stop label // ': unexpected value'
    end if
  end subroutine assert_close

end program test_mercie_hdsqni
