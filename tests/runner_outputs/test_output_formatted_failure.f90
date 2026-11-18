program test_output_formatted_failure
  use tpr_param, only: iunit_16, iunit_17, iunit_19, iunit_22, iunit_23, &
                       tpr_close_standalone_outputs
  implicit none
  integer :: record, ignored_status
  iunit_16 = 61
  iunit_17 = 62
  iunit_19 = 63
  iunit_22 = 64
  iunit_23 = 65
  open(unit=iunit_16, file='formatted-output', status='replace', action='write')
  ! Reproduce the original ignored-write path with ordinary regular files.
  do record=1,400
    write(iunit_16,'(a)',iostat=ignored_status) repeat('x',100)
  end do
  call tpr_close_standalone_outputs
end program test_output_formatted_failure
