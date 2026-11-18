program test_output_record_integrity
  use iso_c_binding, only: c_char, c_int, c_long, c_null_char
  use iso_fortran_env, only: int64
  use tpr_param, only: tpr_output_ok, tpr_verify_output_records, &
                       tpr_reset_output_records
  implicit none
  interface
    function truncate_file(path, length) bind(C, name='truncate') result(status)
      import c_char, c_int, c_long
      character(kind=c_char), intent(in) :: path(*)
      integer(c_long), value :: length
      integer(c_int) :: status
    end function truncate_file
  end interface
  integer :: output_unit, io_status, cut
  integer(int64) :: record_length, file_bytes
  integer(c_int) :: status
  logical :: failed
  character(len=16) :: argument

  call get_command_argument(1, argument)
  read(argument,*) cut
  call tpr_reset_output_records
  open(newunit=output_unit, file='test-record', status='replace', form='unformatted')
  inquire(iolength=record_length) [1, 2, 3]
  write(output_unit, iostat=io_status) [1, 2, 3]
  if (.not.tpr_output_ok(io_status, record_length)) error stop 'fixture write'
  if (cut == -1) write(output_unit) [4, 5, 6]
  close(output_unit)
  if (cut > 0) then
    inquire(file='test-record', size=file_bytes)
    status = truncate_file('test-record'//c_null_char, int(file_bytes-cut,c_long))
    if (status /= 0) error stop 'fixture truncate'
  end if
  failed = .false.
  call tpr_verify_output_records('test-record', failed)
  if (failed .neqv. (cut /= 0)) error stop 'record integrity verdict'
end program test_output_record_integrity
