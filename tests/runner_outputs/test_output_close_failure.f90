program test_output_close_failure
  use tpr_param, only: iunit_16, iunit_17, iunit_19, iunit_22, &
                       iunit_23, tpr_close_standalone_outputs
  implicit none

  integer :: open_status, write_status

  iunit_16 = 61
  iunit_17 = 62
  iunit_19 = 63
  iunit_22 = 64
  iunit_23 = 65

  open (unit=iunit_16, file='/dev/full', status='old', action='write', &
        iostat=open_status)
  if (open_status /= 0) error stop 'cannot open /dev/full'

  write (iunit_16,'(a)',iostat=write_status) 'buffered output'
  if (write_status /= 0) error stop 'write was not buffered until close'

  call tpr_close_standalone_outputs
  error stop 'output close failure was accepted'
end program test_output_close_failure
