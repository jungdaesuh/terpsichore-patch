! Exercise the production equilibrium path with one failing OpenMP worker.
program test_lambda_recovery
  use iso_c_binding, only: c_int
  use tpr_param
  implicit none
  interface
    subroutine arm_fault(which, threads) bind(C)
      import c_int
      integer(c_int), value :: which, threads
    end subroutine
    integer(c_int) function fault_hit() bind(C)
      import c_int
    end function
  end interface
  integer :: trial, fault, threads
  character(8) :: arg
  character(256) :: line
  logical :: diagnosed

  call get_command_argument(1, arg)
  read(arg,*) threads
  iunit_in = 25
  open(iunit_in, file='accepted.data', status='old', action='read')
  open(iunit_eq, file='fort.18', status='old', action='read')
  ! Alternate a clean case with each of the five faults in lambda_faults.c.
  do trial = 0, 10
    fault = merge((trial+1)/2, 0, mod(trial,2) == 1)
    rewind(iunit_in)
    rewind(iunit_eq)
    open(iunit_16, status='scratch', action='readwrite')
    call TPRALLOC
    call EQINVM
    if (lrun_error) error stop 'fault test deck rejected before VEQREC'
    call arm_fault(fault, threads)
    call VEQREC
    call MTASKB
    if (fault_hit() /= fault) error stop 'lambda fault did not fire on the requested team'
    if (lrun_error .neqv. (fault /= 0)) error stop 'wrong host checkpoint status'
    if (fault /= 0) then
      if (any([wp_global, wk_global, omega_global, growth_global] /= tpr_result_unset)) &
          error stop 'failed equilibrium published a result'
      rewind(iunit_16)
      diagnosed = .false.
      do
        read(iunit_16,'(a)',end=100) line
        if (fault <= 2) then
          diagnosed = index(line, 'Lambda workspace allocation failed') > 0
        else
          diagnosed = index(line, 'LAMNEW: singular linear system') > 0
        end if
        if (diagnosed) exit
      end do
100   if (.not. diagnosed) error stop 'missing lambda failure diagnostic'
    end if
    call TPRDEALLOC
    close(iunit_16)
    print '(a,i0,a,i0)', 'lambda checkpoint passed, trial ', trial, ', fault ', fault
  end do
  print '(a,i0)', 'Lambda recovery passed with threads = ', threads
end program test_lambda_recovery
