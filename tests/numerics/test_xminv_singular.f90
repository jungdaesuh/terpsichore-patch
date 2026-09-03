program test_xminv_singular
  implicit none

  interface
    subroutine xminv(ab, n, nd, ipvt, det, m, mode)
      integer :: n, nd, ipvt(*), m, mode
      real :: ab(nd, *), det
    end subroutine xminv
  end interface

  integer :: ipvt(2)
  real :: ab(2, 3), det

  ab = 0.0
  ab(1, 1) = 1.0
  ab(2, 1) = 2.0
  ab(1, 2) = 2.0
  ab(2, 2) = 4.0
  ab(1, 3) = 5.0
  ab(2, 3) = 11.0

  call xminv(ab, 2, 2, ipvt, det, 1, 1)

  print '(a)', 'AFTER_XMINV'
  error stop 'XMINV singular factorization returned'
end program test_xminv_singular
