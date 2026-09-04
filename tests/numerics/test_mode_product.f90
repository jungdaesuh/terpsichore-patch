program test_mode_product
  use tpr_param, only: tpr_mode_product
  implicit none

  real, parameter :: expected = 9.0E14
  real, parameter :: expected_phase = 2.994E10
  real :: actual

  actual = tpr_mode_product(30000000,30000000)
  if (actual <= 0.0 .or. abs(actual-expected) > 1.0) then
    write (*,*) 'positive mode product overflowed or changed:',actual
    error stop 1
  end if

  actual = tpr_mode_product(30000000,-30000000)
  if (actual >= 0.0 .or. abs(actual+expected) > 1.0) then
    write (*,*) 'mixed-sign mode product overflowed or changed:',actual
    error stop 1
  end if

  actual = tpr_mode_product(30000000,998)
  if (actual <= 0.0 .or. abs(actual-expected_phase) > 1.0) then
    write (*,*) 'mode-grid phase product overflowed or changed:',actual
    error stop 1
  end if

  write (*,*) 'Large mode and phase products use solver precision: PASS'
end program test_mode_product
