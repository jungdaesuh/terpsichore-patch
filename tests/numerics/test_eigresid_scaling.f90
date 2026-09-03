program test_eigresid_scaling
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_positive_inf, &
      ieee_value
  use COMPAM, only: epspam
  implicit none

  integer, parameter :: md = 1, nd = 1, nd1 = nd + 1, mdy = 1
  logical :: residual_ok
  real :: ai(md, md, nd), bi(md, md, nd1), ci(md, md, nd)
  real :: di(mdy, mdy, nd), ei(md, mdy, nd), fi(mdy, md, nd)
  real :: gi(mdy, md, nd), hi(md, mdy, nd), ba(md, md, nd)
  real :: bb(md, md, nd1), bc(md, md, nd), bd(mdy, mdy, nd)
  real :: be(md, mdy, nd), bf(mdy, md, nd), bg(mdy, md, nd)
  real :: bh(md, mdy, nd), x(md, nd1), y(mdy, nd), r(md, nd1)
  real :: ry(mdy, nd), tmp1(md), tmpy1(mdy), alam, residual
  real :: subnormal_residual

  epspam = 1.0

  call zero_pencil()
  bi(1, 1, 1) = tiny(1.0)
  bb(1, 1, 1) = tiny(1.0)
  x(1, 1) = 1.0
  alam = 1.0
  call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
      bf, bg, bh, alam, x, y, r, ry, tmp1, tmpy1, residual, &
      residual_ok, md, nd, nd1, mdy)
  if (.not. ieee_is_finite(residual)) then
    error stop 'EIGRESID underflow case returned a non-finite value'
  end if
  if (residual /= 0.0 .or. .not. residual_ok) then
    error stop 'EIGRESID underflow exact cancellation was not zero'
  end if

  call zero_pencil()
  bi(1, 1, 1) = 1.0e154
  ci(1, 1, 1) = 1.0e154
  x(1, 1) = 1.0
  y(1, 1) = 1.0
  alam = 0.0
  call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
      bf, bg, bh, alam, x, y, r, ry, tmp1, tmpy1, residual, &
      residual_ok, md, nd, nd1, mdy)
  if (.not. ieee_is_finite(residual)) then
    error stop 'EIGRESID overflow case returned a non-finite value'
  end if
  if (abs(residual - 0.5) > 1.0e-13 .or. .not. residual_ok) then
    error stop 'EIGRESID overflow case was not 0.5'
  end if

  subnormal_residual = tiny(1.0) / 4.0
  if (subnormal_residual > 0.0) then
    call zero_pencil()
    bi(1, 1, 1) = subnormal_residual
    ci(1, 1, 1) = 1.0
    x(1, 1) = 1.0
    alam = 0.0
    epspam = subnormal_residual / 2.0
    call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
        bf, bg, bh, alam, x, y, r, ry, tmp1, tmpy1, residual, &
        residual_ok, md, nd, nd1, mdy)
    if (residual_ok) then
      error stop 'EIGRESID subnormal residual bypassed a smaller tolerance'
    end if
  end if

  epspam = 1.0

  call zero_pencil()
  bi(1, 1, 1) = ieee_value(0.0, ieee_positive_inf)
  x(1, 1) = 1.0
  alam = 0.0
  call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
      bf, bg, bh, alam, x, y, r, ry, tmp1, tmpy1, residual, &
      residual_ok, md, nd, nd1, mdy)
  if (residual /= huge(1.0) .or. residual_ok) then
    error stop 'EIGRESID non-finite residual was not rejected'
  end if

  call zero_pencil()
  bi(1, 1, 1) = 1.0
  x(1, 1) = 1.0
  alam = ieee_value(0.0, ieee_positive_inf)
  call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
      bf, bg, bh, alam, x, y, r, ry, tmp1, tmpy1, residual, &
      residual_ok, md, nd, nd1, mdy)
  if (residual /= huge(1.0) .or. residual_ok) then
    error stop 'EIGRESID non-finite eigenvalue was not rejected'
  end if

  call zero_pencil()
  epspam = 1.0e-250
  bb(1, 1, 1) = 1.0e-200
  bb(1, 1, 2) = 1.0e-200
  bi(1, 1, 2) = 1.0e100
  x(1, 1) = 1.0e-200
  x(1, 2) = 1.0
  alam = 1.0e300
  call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
      bf, bg, bh, alam, x, y, r, ry, tmp1, tmpy1, residual, &
      residual_ok, md, nd, nd1, mdy)
  if (residual < 1.0e-202 .or. residual > 1.0e-199) then
    error stop 'EIGRESID rescaled B-vector residual has wrong magnitude'
  end if
  if (residual <= epspam .or. residual_ok) then
    error stop 'EIGRESID rescaled B-vector underflow was accepted'
  end if

  print '(a)', 'EIGRESID scaled residual and finite-value checks: PASS'

contains

  subroutine zero_pencil()
    ai = 0.0
    bi = 0.0
    ci = 0.0
    di = 0.0
    ei = 0.0
    fi = 0.0
    gi = 0.0
    hi = 0.0
    ba = 0.0
    bb = 0.0
    bc = 0.0
    bd = 0.0
    be = 0.0
    bf = 0.0
    bg = 0.0
    bh = 0.0
    x = 0.0
    y = 0.0
    r = 0.0
    ry = 0.0
    tmp1 = 0.0
    tmpy1 = 0.0
  end subroutine zero_pencil

end program test_eigresid_scaling
