! Regression tests for PAMERA's EIGRESID publication gate.
!
! EIGRESID returns two receipts: RESIDUAL, the Frobenius backward error
! |A*v - lambda*B*v| / ((|A|_F + |lambda|*|B|_F) * |v|), and RELRESID,
! the eigenvalue-sensitive relative residual
! |A*v - lambda*B*v| / (|lambda| * |B*v|).  Publication is gated on
! RELRESID against RELGATE = sqrt(EPSPAM): lambda is a Rayleigh
! quotient of a symmetric definite pencil, so its error is quadratic in
! the eigenvector error RELRESID measures.  A zero, NaN or infinite
! |lambda|*|B*v| fails closed.
!
! The tests below pin, in order:
!   * the extreme-scale and non-finite fail-closed behaviour;
!   * the block wiring, against an independently assembled dense pencil;
!   * genuine scale invariance of both receipts;
!   * that the gate reacts to the eigenvalue, which the backward error
!     alone does not;
!   * the sqrt(EPSPAM) gate boundary from both sides.
program test_eigresid_scaling
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, &
      ieee_positive_inf, ieee_value
  use COMPAM, only: epspam
  use tpr_param, only: relgate_override
  implicit none

  ! The degenerate cases share one smallest-possible pencil through host
  ! association; Fortran forbids nesting CONTAINS inside a contained
  ! procedure, so their helpers live at program scope.
  integer, parameter :: sd = 1, sn = 1, sn1 = sn + 1, sdy = 1
  logical :: s_ok
  real :: s_ai(sd, sd, sn), s_bi(sd, sd, sn1), s_ci(sd, sd, sn)
  real :: s_di(sdy, sdy, sn), s_ei(sd, sdy, sn), s_fi(sdy, sd, sn)
  real :: s_gi(sdy, sd, sn), s_hi(sd, sdy, sn), s_ba(sd, sd, sn)
  real :: s_bb(sd, sd, sn1), s_bc(sd, sd, sn), s_bd(sdy, sdy, sn)
  real :: s_be(sd, sdy, sn), s_bf(sdy, sd, sn), s_bg(sdy, sd, sn)
  real :: s_bh(sd, sdy, sn), s_x(sd, sn1), s_y(sdy, sn), s_r(sd, sn1)
  real :: s_ry(sdy, sn), s_alam, s_residual, s_relresid, s_gate

  call degenerate_cases()
  call block_wiring_case()
  call scale_invariance_case()
  call eigenvalue_sensitivity_case()
  call gate_boundary_case()
  call exact_gate_case()

  print '(a)', 'EIGRESID scaling, wiring, invariance and gate checks: PASS'

contains

  ! Extreme-scale, exact-cancellation and non-finite inputs on the
  ! smallest pencil the routine accepts.
  subroutine degenerate_cases()
    real :: subnormal_residual

    epspam = 1.0

    ! Exact cancellation at the smallest normal magnitude: A*v equals
    ! lambda*B*v, so both receipts are zero and the pair publishes.
    call zero_small()
    s_bi(1, 1, 1) = tiny(1.0)
    s_bb(1, 1, 1) = tiny(1.0)
    s_x(1, 1) = 1.0
    s_alam = 1.0
    call run_small()
    if (.not. ieee_is_finite(s_residual) .or. &
        .not. ieee_is_finite(s_relresid)) then
      error stop 'EIGRESID underflow case returned a non-finite value'
    end if
    if (s_residual /= 0.0 .or. s_relresid /= 0.0 .or. .not. s_ok) then
      error stop 'EIGRESID underflow exact cancellation was not zero'
    end if

    ! lambda = 0 makes |lambda|*|B*v| zero.  The backward error is still
    ! reported as a receipt, but the gate must fail closed.
    call zero_small()
    s_bi(1, 1, 1) = 1.0e154
    s_ci(1, 1, 1) = 1.0e154
    s_x(1, 1) = 1.0
    s_y(1, 1) = 1.0
    s_alam = 0.0
    call run_small()
    if (.not. ieee_is_finite(s_residual)) then
      error stop 'EIGRESID overflow case returned a non-finite value'
    end if
    if (abs(s_residual - 0.5) > 1.0e-13) then
      error stop 'EIGRESID overflow case backward error was not 0.5'
    end if
    if (s_relresid /= huge(1.0) .or. s_ok) then
      error stop 'EIGRESID published with a zero |lambda|*|B*v|'
    end if

    ! A subnormal backward error still must not slip past a smaller
    ! tolerance, and the zero denominator keeps the gate shut.
    subnormal_residual = tiny(1.0) / 4.0
    if (subnormal_residual > 0.0) then
      call zero_small()
      s_bi(1, 1, 1) = subnormal_residual
      s_ci(1, 1, 1) = 1.0
      s_x(1, 1) = 1.0
      s_alam = 0.0
      epspam = subnormal_residual / 2.0
      call run_small()
      if (s_ok) then
        error stop 'EIGRESID subnormal residual bypassed a smaller tolerance'
      end if
    end if

    epspam = 1.0

    ! A non-finite pencil entry and a non-finite eigenvalue both fail
    ! closed with both receipts saturated.
    call zero_small()
    s_bi(1, 1, 1) = ieee_value(0.0, ieee_positive_inf)
    s_x(1, 1) = 1.0
    s_alam = 0.0
    call run_small()
    if (s_residual /= huge(1.0) .or. s_relresid /= huge(1.0) .or. s_ok) then
      error stop 'EIGRESID non-finite residual was not rejected'
    end if

    call zero_small()
    s_bi(1, 1, 1) = 1.0
    s_x(1, 1) = 1.0
    s_alam = ieee_value(0.0, ieee_positive_inf)
    call run_small()
    if (s_residual /= huge(1.0) .or. s_relresid /= huge(1.0) .or. s_ok) then
      error stop 'EIGRESID non-finite eigenvalue was not rejected'
    end if

    ! Extreme spread between the pencils and the vector.  The true
    ! numerator underflows an unscaled product, so this pins that the
    ! scaled accumulation keeps both receipts in range.
    call zero_small()
    epspam = 1.0e-250
    s_bb(1, 1, 1) = 1.0e-200
    s_bb(1, 1, 2) = 1.0e-200
    s_bi(1, 1, 2) = 1.0e100
    s_x(1, 1) = 1.0e-200
    s_x(1, 2) = 1.0
    s_alam = 1.0e300
    call run_small()
    if (s_residual < 1.0e-202 .or. s_residual > 1.0e-199) then
      error stop 'EIGRESID rescaled B-vector residual has wrong magnitude'
    end if
    if (s_relresid < 1.0e-201 .or. s_relresid > 1.0e-199) then
      error stop 'EIGRESID rescaled B-vector relative residual is wrong'
    end if
    ! The backward error is far below EPSPAM here, yet the verdict must
    ! follow the relative residual against sqrt(EPSPAM), not EPSPAM.
    if (s_ok .neqv. (s_relresid <= sqrt(epspam))) then
      error stop 'EIGRESID rescaled B-vector verdict ignored the gate'
    end if

    epspam = 1.0
  end subroutine degenerate_cases

  subroutine run_small()
    call eigresid(s_ai, s_bi, s_ci, s_di, s_ei, s_fi, s_gi, s_hi, s_ba, &
        s_bb, s_bc, s_bd, s_be, s_bf, s_bg, s_bh, s_alam, s_x, s_y, &
        s_r, s_ry, s_residual, s_relresid, s_gate, s_ok, sd, sn, sn1, sdy)
    if (s_gate /= sqrt(epspam)) then
      error stop 'EIGRESID did not report sqrt(EPSPAM) as the gate'
    end if
  end subroutine run_small

  subroutine zero_small()
    s_ai = 0.0
    s_bi = 0.0
    s_ci = 0.0
    s_di = 0.0
    s_ei = 0.0
    s_fi = 0.0
    s_gi = 0.0
    s_hi = 0.0
    s_ba = 0.0
    s_bb = 0.0
    s_bc = 0.0
    s_bd = 0.0
    s_be = 0.0
    s_bf = 0.0
    s_bg = 0.0
    s_bh = 0.0
    s_x = 0.0
    s_y = 0.0
    s_r = 0.0
    s_ry = 0.0
  end subroutine zero_small

  ! md /= mdy and nd > 1 with asymmetric block values, so a transposed
  ! or swapped off-diagonal block changes the answer.  The expectation
  ! is derived from an independently assembled dense pencil.
  subroutine block_wiring_case()
    integer, parameter :: md = 2, nd = 2, nd1 = nd + 1, mdy = 3
    integer, parameter :: nt = md * nd1 + mdy * nd
    logical :: residual_ok
    real :: ai(md, md, nd), bi(md, md, nd1), ci(md, md, nd)
    real :: di(mdy, mdy, nd), ei(md, mdy, nd), fi(mdy, md, nd)
    real :: gi(mdy, md, nd), hi(md, mdy, nd), ba(md, md, nd)
    real :: bb(md, md, nd1), bc(md, md, nd), bd(mdy, mdy, nd)
    real :: be(md, mdy, nd), bf(mdy, md, nd), bg(mdy, md, nd)
    real :: bh(md, mdy, nd), x(md, nd1), y(mdy, nd), r(md, nd1)
    real :: ry(mdy, nd), alam, residual, relresid, gate
    real :: ga(nt, nt), gb(nt, nt), v(nt), rvec(nt), bvec(nt)
    real :: expected_residual, expected_relresid
    integer :: counter

    epspam = 1.0e3
    counter = 0
    call fill(ai, size(ai), counter)
    call fill(bi, size(bi), counter)
    call fill(ci, size(ci), counter)
    call fill(di, size(di), counter)
    call fill(ei, size(ei), counter)
    call fill(fi, size(fi), counter)
    call fill(gi, size(gi), counter)
    call fill(hi, size(hi), counter)
    call fill(ba, size(ba), counter)
    call fill(bb, size(bb), counter)
    call fill(bc, size(bc), counter)
    call fill(bd, size(bd), counter)
    call fill(be, size(be), counter)
    call fill(bf, size(bf), counter)
    call fill(bg, size(bg), counter)
    call fill(bh, size(bh), counter)
    call fill(x, size(x), counter)
    call fill(y, size(y), counter)
    r = 0.0
    ry = 0.0
    alam = 0.75

    call assemble(ga, ai, bi, ci, di, ei, fi, gi, hi, md, nd, nd1, mdy, nt)
    call assemble(gb, ba, bb, bc, bd, be, bf, bg, bh, md, nd, nd1, mdy, nt)
    v(1:md * nd1) = reshape(x, [md * nd1])
    v(md * nd1 + 1:nt) = reshape(y, [mdy * nd])
    bvec = matmul(gb, v)
    rvec = matmul(ga, v) - alam * bvec
    if (norm2(bvec) <= 0.0) then
      error stop 'EIGRESID wiring case built a singular B*v'
    end if
    expected_residual = norm2(rvec) / &
        ((sqrt(sum(ga * ga)) + abs(alam) * sqrt(sum(gb * gb))) * norm2(v))
    expected_relresid = norm2(rvec) / (abs(alam) * norm2(bvec))

    call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
        bf, bg, bh, alam, x, y, r, ry, residual, relresid, gate, &
        residual_ok, md, nd, nd1, mdy)

    if (gate /= sqrt(epspam)) then
      error stop 'EIGRESID did not report sqrt(EPSPAM) as the gate'
    end if
    if (abs(residual - expected_residual) > 1.0e-12 * expected_residual) then
      print '(a,2(1x,es22.15))', 'backward error', residual, expected_residual
      error stop 'EIGRESID backward error disagrees with the dense pencil'
    end if
    if (abs(relresid - expected_relresid) > 1.0e-12 * expected_relresid) then
      print '(a,2(1x,es22.15))', 'relative residual', relresid, expected_relresid
      error stop 'EIGRESID relative residual disagrees with the dense pencil'
    end if
    if (residual_ok .neqv. (expected_relresid <= sqrt(epspam))) then
      error stop 'EIGRESID gate disagrees with the dense relative residual'
    end if

    epspam = 1.0
  end subroutine block_wiring_case

  ! Both receipts are invariant under A -> alpha*A, B -> beta*B,
  ! v -> gamma*v, lambda -> (alpha/beta)*lambda.
  subroutine scale_invariance_case()
    integer, parameter :: md = 2, nd = 2, nd1 = nd + 1, mdy = 3
    real, parameter :: alpha = 1.0e6, beta = 1.0e-6, gamma = 1.0e3
    logical :: residual_ok, scaled_ok
    real :: ai(md, md, nd), bi(md, md, nd1), ci(md, md, nd)
    real :: di(mdy, mdy, nd), ei(md, mdy, nd), fi(mdy, md, nd)
    real :: gi(mdy, md, nd), hi(md, mdy, nd), ba(md, md, nd)
    real :: bb(md, md, nd1), bc(md, md, nd), bd(mdy, mdy, nd)
    real :: be(md, mdy, nd), bf(mdy, md, nd), bg(mdy, md, nd)
    real :: bh(md, mdy, nd), x(md, nd1), y(mdy, nd), r(md, nd1)
    real :: ry(mdy, nd), alam, residual, relresid, gate
    real :: scaled_residual, scaled_relresid, scaled_gate
    integer :: counter

    epspam = 1.0e3
    counter = 17
    call fill(ai, size(ai), counter)
    call fill(bi, size(bi), counter)
    call fill(ci, size(ci), counter)
    call fill(di, size(di), counter)
    call fill(ei, size(ei), counter)
    call fill(fi, size(fi), counter)
    call fill(gi, size(gi), counter)
    call fill(hi, size(hi), counter)
    call fill(ba, size(ba), counter)
    call fill(bb, size(bb), counter)
    call fill(bc, size(bc), counter)
    call fill(bd, size(bd), counter)
    call fill(be, size(be), counter)
    call fill(bf, size(bf), counter)
    call fill(bg, size(bg), counter)
    call fill(bh, size(bh), counter)
    call fill(x, size(x), counter)
    call fill(y, size(y), counter)
    r = 0.0
    ry = 0.0
    alam = 0.75

    call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
        bf, bg, bh, alam, x, y, r, ry, residual, relresid, gate, &
        residual_ok, md, nd, nd1, mdy)

    ai = alpha * ai
    bi = alpha * bi
    ci = alpha * ci
    di = alpha * di
    ei = alpha * ei
    fi = alpha * fi
    gi = alpha * gi
    hi = alpha * hi
    ba = beta * ba
    bb = beta * bb
    bc = beta * bc
    bd = beta * bd
    be = beta * be
    bf = beta * bf
    bg = beta * bg
    bh = beta * bh
    x = gamma * x
    y = gamma * y
    alam = alam * (alpha / beta)
    r = 0.0
    ry = 0.0

    call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
        bf, bg, bh, alam, x, y, r, ry, scaled_residual, scaled_relresid, &
        scaled_gate, scaled_ok, md, nd, nd1, mdy)

    if (scaled_gate /= gate) then
      error stop 'EIGRESID gate value is not scale invariant'
    end if

    if (abs(scaled_residual - residual) > 1.0e-12 * residual) then
      print '(a,2(1x,es22.15))', 'backward error', residual, scaled_residual
      error stop 'EIGRESID backward error is not scale invariant'
    end if
    if (abs(scaled_relresid - relresid) > 1.0e-12 * relresid) then
      print '(a,2(1x,es22.15))', 'relative residual', relresid, scaled_relresid
      error stop 'EIGRESID relative residual is not scale invariant'
    end if
    if (scaled_ok .neqv. residual_ok) then
      error stop 'EIGRESID gate is not scale invariant'
    end if

    epspam = 1.0
  end subroutine scale_invariance_case

  ! An exact eigenpair of (lambda*I, I) publishes; doubling lambda alone
  ! must move the gated relative residual to 1/2 and stop publication.
  subroutine eigenvalue_sensitivity_case()
    integer, parameter :: md = 2, nd = 2, nd1 = nd + 1, mdy = 3
    logical :: residual_ok
    real :: ai(md, md, nd), bi(md, md, nd1), ci(md, md, nd)
    real :: di(mdy, mdy, nd), ei(md, mdy, nd), fi(mdy, md, nd)
    real :: gi(mdy, md, nd), hi(md, mdy, nd), ba(md, md, nd)
    real :: bb(md, md, nd1), bc(md, md, nd), bd(mdy, mdy, nd)
    real :: be(md, mdy, nd), bf(mdy, md, nd), bg(mdy, md, nd)
    real :: bh(md, mdy, nd), x(md, nd1), y(mdy, nd), r(md, nd1)
    real :: ry(mdy, nd), alam, residual, relresid, gate
    integer :: i, k, counter

    epspam = 1.0e-4
    alam = -4.87061836e-5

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
    do k = 1, nd1
      do i = 1, md
        bi(i, i, k) = alam
        bb(i, i, k) = 1.0
      end do
    end do
    do k = 1, nd
      do i = 1, mdy
        di(i, i, k) = alam
        bd(i, i, k) = 1.0
      end do
    end do
    counter = 5
    call fill(x, size(x), counter)
    call fill(y, size(y), counter)
    r = 0.0
    ry = 0.0

    call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
        bf, bg, bh, alam, x, y, r, ry, residual, relresid, gate, &
        residual_ok, md, nd, nd1, mdy)
    if (abs(gate - 1.0e-2) > 1.0e-14) then
      error stop 'EIGRESID gate for EPSPAM=1e-4 was not 1e-2'
    end if
    if (relresid /= 0.0 .or. .not. residual_ok) then
      error stop 'EIGRESID rejected an exact eigenpair'
    end if

    r = 0.0
    ry = 0.0
    call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
        bf, bg, bh, 2.0 * alam, x, y, r, ry, residual, relresid, gate, &
        residual_ok, md, nd, nd1, mdy)
    if (abs(relresid - 0.5) > 1.0e-12) then
      print '(a,1x,es22.15)', 'doubled-eigenvalue relative residual', relresid
      error stop 'EIGRESID relative residual is insensitive to lambda'
    end if
    if (residual_ok) then
      error stop 'EIGRESID published a doubled eigenvalue at gate 1e-2'
    end if

    epspam = 1.0
  end subroutine eigenvalue_sensitivity_case

  ! Pin the sqrt(EPSPAM) boundary from both sides.  With A = (1+t)*I and
  ! B = I the relative residual is exactly t for any eigenvector, so t
  ! can be placed just under and just over the gate.
  subroutine gate_boundary_case()
    real, parameter :: gate_value = 1.0e-2

    epspam = gate_value * gate_value
    call assert_boundary(0.99 * gate_value, .true.)
    call assert_boundary(1.01 * gate_value, .false.)
    epspam = 1.0
  end subroutine gate_boundary_case

  ! A = B = 1, x = 1, lambda = 2 gives a residual of exactly 1/2.
  ! Exercise the production symmetric storage and its full-block sibling
  ! at equality and the adjacent representable limits on either side.
  subroutine exact_gate_case()
    real, parameter :: limits(3) = [nearest(0.5,-1.0), 0.5, nearest(0.5,1.0)]
    real :: limit
    integer :: i, mode

    call zero_small()
    s_bi(1,1,1) = 1.0
    s_bb(1,1,1) = 1.0
    s_x(1,1) = 1.0
    s_alam = 2.0
    do i = 1, size(limits)
      limit = limits(i)
      do mode = 1, 2
        epspam = merge(limit**2, 1.0, mode == 1)
        relgate_override = merge(0.0, limit, mode == 1)
        call check_both_gates(0.5, limit, limit >= 0.5)
      end do
    end do

    ! The exact square root is just below 17/32 but SQRT(EPSPAM)
    ! rounds back to 17/32. Preserve the default log comparison even
    ! when the explicit rounded limit admits the same residual.
    limit = 17.0/32.0
    s_bi(1,1,1) = 1.0 - limit
    s_alam = 1.0
    epspam = nearest(limit**2, -1.0)
    relgate_override = 0.0
    call check_both_gates(limit, sqrt(epspam), log(limit) <= 0.5*log(epspam))
    relgate_override = limit
    call check_both_gates(limit, limit, .true.)
    relgate_override = 0.0
    epspam = 1.0
  end subroutine exact_gate_case

  subroutine check_both_gates(residual, limit, expect_ok)
    real, intent(in) :: residual, limit
    logical, intent(in) :: expect_ok
    call eigresid_sym(s_bi, s_ci, s_di, s_ei, s_gi, s_bb, s_bc, s_bd, &
        s_be, s_bg, s_alam, s_x, s_y, s_r, s_ry, s_residual, s_relresid, &
        s_gate, s_ok, sd, sn, sn1, sdy, sn)
    if (.not. ieee_is_finite(s_relresid) .or. s_gate /= limit .or. &
        abs(s_relresid-residual) > spacing(residual) .or. &
        (s_ok .neqv. expect_ok)) error stop 'symmetric gate boundary'
    call eigresid(s_ai, s_bi, s_ci, s_di, s_ei, s_fi, s_gi, s_hi, s_ba, &
        s_bb, s_bc, s_bd, s_be, s_bf, s_bg, s_bh, s_alam, s_x, s_y, &
        s_r, s_ry, s_residual, s_relresid, s_gate, s_ok, sd, sn, sn1, sdy)
    if (.not. ieee_is_finite(s_relresid) .or. s_gate /= limit .or. &
        abs(s_relresid-residual) > spacing(residual) .or. &
        (s_ok .neqv. expect_ok)) error stop 'full-block gate boundary'
  end subroutine check_both_gates

  subroutine assert_boundary(offset, expect_ok)
    real, intent(in) :: offset
    logical, intent(in) :: expect_ok
    integer, parameter :: md = 2, nd = 2, nd1 = nd + 1, mdy = 3
    logical :: residual_ok
    real :: ai(md, md, nd), bi(md, md, nd1), ci(md, md, nd)
    real :: di(mdy, mdy, nd), ei(md, mdy, nd), fi(mdy, md, nd)
    real :: gi(mdy, md, nd), hi(md, mdy, nd), ba(md, md, nd)
    real :: bb(md, md, nd1), bc(md, md, nd), bd(mdy, mdy, nd)
    real :: be(md, mdy, nd), bf(mdy, md, nd), bg(mdy, md, nd)
    real :: bh(md, mdy, nd), x(md, nd1), y(mdy, nd), r(md, nd1)
    real :: ry(mdy, nd), alam, residual, relresid, gate
    integer :: i, k, counter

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
    alam = 1.0
    do k = 1, nd1
      do i = 1, md
        bi(i, i, k) = 1.0 + offset
        bb(i, i, k) = 1.0
      end do
    end do
    do k = 1, nd
      do i = 1, mdy
        di(i, i, k) = 1.0 + offset
        bd(i, i, k) = 1.0
      end do
    end do
    counter = 23
    call fill(x, size(x), counter)
    call fill(y, size(y), counter)
    r = 0.0
    ry = 0.0

    call eigresid(ai, bi, ci, di, ei, fi, gi, hi, ba, bb, bc, bd, be, &
        bf, bg, bh, alam, x, y, r, ry, residual, relresid, gate, &
        residual_ok, md, nd, nd1, mdy)

    if (abs(relresid - offset) > 1.0e-12 * offset) then
      print '(a,2(1x,es22.15))', 'boundary residual', relresid, offset
      error stop 'EIGRESID boundary relative residual is not the offset'
    end if
    if (residual_ok .neqv. expect_ok) then
      print '(a,2(1x,es22.15))', 'boundary verdict', relresid, gate
      error stop 'EIGRESID verdict is wrong at the sqrt(EPSPAM) boundary'
    end if
  end subroutine assert_boundary

  ! Deterministic asymmetric fill; no two blocks receive the same values.
  subroutine fill(a, n, counter)
    integer, intent(in) :: n
    real, intent(out) :: a(n)
    integer, intent(inout) :: counter
    integer :: i

    do i = 1, n
      counter = counter + 1
      a(i) = real(mod(counter * 37, 97) - 48) / 8.0 &
          + 0.125 * real(mod(counter, 5))
    end do
  end subroutine fill

  ! Assemble the block pencil as one dense operator on the vector
  ! [X(:,1) ... X(:,nd1) Y(:,1) ... Y(:,nd)].  This mirrors the block
  ! layout EIGRESID documents but computes with an unrelated indexing
  ! scheme and a plain MATMUL.
  subroutine assemble(g, pa, pb, pc, pd, pe, pf, pg, ph, md, nd, nd1, mdy, nt)
    integer, intent(in) :: md, nd, nd1, mdy, nt
    real, intent(in) :: pa(md, md, nd), pb(md, md, nd1), pc(md, md, nd)
    real, intent(in) :: pd(mdy, mdy, nd), pe(md, mdy, nd), pf(mdy, md, nd)
    real, intent(in) :: pg(mdy, md, nd), ph(md, mdy, nd)
    real, intent(out) :: g(nt, nt)
    integer :: i, jx, kx, jy

    g = 0.0
    g(1:md, 1:md) = g(1:md, 1:md) + pb(:, :, 1)
    do i = 1, nd
      jx = (i - 1) * md
      kx = i * md
      jy = md * nd1 + (i - 1) * mdy
      g(kx + 1:kx + md, jx + 1:jx + md) = &
          g(kx + 1:kx + md, jx + 1:jx + md) + pa(:, :, i)
      g(kx + 1:kx + md, kx + 1:kx + md) = &
          g(kx + 1:kx + md, kx + 1:kx + md) + pb(:, :, i + 1)
      g(jx + 1:jx + md, kx + 1:kx + md) = &
          g(jx + 1:jx + md, kx + 1:kx + md) + pc(:, :, i)
      g(jx + 1:jx + md, jy + 1:jy + mdy) = &
          g(jx + 1:jx + md, jy + 1:jy + mdy) + pe(:, :, i)
      g(kx + 1:kx + md, jy + 1:jy + mdy) = &
          g(kx + 1:kx + md, jy + 1:jy + mdy) + ph(:, :, i)
      g(jy + 1:jy + mdy, jx + 1:jx + md) = &
          g(jy + 1:jy + mdy, jx + 1:jx + md) + pf(:, :, i)
      g(jy + 1:jy + mdy, kx + 1:kx + md) = &
          g(jy + 1:jy + mdy, kx + 1:kx + md) + pg(:, :, i)
      g(jy + 1:jy + mdy, jy + 1:jy + mdy) = &
          g(jy + 1:jy + mdy, jy + 1:jy + mdy) + pd(:, :, i)
    end do
  end subroutine assemble

end program test_eigresid_scaling
