program test_xminv_nonsingular
  implicit none

  interface
    subroutine xminv(ab, n, nd, ipvt, det, m, mode)
      integer :: n, nd, ipvt(*), m, mode
      real :: ab(nd, *), det
    end subroutine xminv
  end interface

  integer :: ipvt(2)
  integer :: mode
  real :: ab(2, 3), det

  ab = 0.0
  ab(1, 1) = 1.0
  ab(2, 1) = 3.0
  ab(1, 2) = 2.0
  ab(2, 2) = 4.0
  ab(1, 3) = 5.0
  ab(2, 3) = 11.0
  mode = 1

  call xminv(ab, 2, 2, ipvt, det, 1, mode)

  if (abs(ab(1, 1) + 2.0) > 1.0e-12 .or. &
      abs(ab(1, 2) - 1.0) > 1.0e-12 .or. &
      abs(ab(2, 1) - 1.5) > 1.0e-12 .or. &
      abs(ab(2, 2) + 0.5) > 1.0e-12) then
    error stop 'XMINV nonsingular inverse mismatch'
  end if

  if (abs(ab(1, 3) - 1.0) > 1.0e-12 .or. &
      abs(ab(2, 3) - 2.0) > 1.0e-12) then
    error stop 'XMINV nonsingular solve mismatch'
  end if

  if (abs(det + 2.0) > 1.0e-12) then
    error stop 'XMINV nonsingular determinant mismatch'
  end if

  print '(a)', 'XMINV nonsingular solve/inverse: PASS'
end program test_xminv_nonsingular
