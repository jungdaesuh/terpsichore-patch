! A STELLOPT-shaped host must reject invalid normalization, preserve unset
! result sentinels, then recover to the original ordinary-pressure result.
program test_profile_retry
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: ieee_exceptions, only: ieee_get_halting_mode, &
    ieee_invalid, ieee_divide_by_zero, ieee_overflow
  use tpr_param
  implicit none
  integer :: icase
  real :: reference(4), results(4)
  logical :: traps_enabled
  character(len=64) :: equilibrium
  external :: TPRALLOC, EQINVM, VEQREC, MTASKB, STABIN
  external :: MTASKA, MTASKS_AP, TPRDEALLOC

  call ieee_get_halting_mode(ieee_invalid, traps_enabled)
  if (.not.traps_enabled) error stop 'invalid-operation trap is disabled'
  call ieee_get_halting_mode(ieee_divide_by_zero, traps_enabled)
  if (.not.traps_enabled) error stop 'division-by-zero trap is disabled'
  call ieee_get_halting_mode(ieee_overflow, traps_enabled)
  if (.not.traps_enabled) error stop 'overflow trap is disabled'

  iunit_in = 25
  iunit_eq = 18
  lscreen_trp = .false.
  do icase = 1, 5
    equilibrium = 'control/fort.18'
    if (icase == 2) equilibrium = 'negative/fort.18'
    if (icase == 4) equilibrium = 'zero/fort.18'
    open(iunit_in, file='control/deck', status='old', action='read')
    open(iunit_eq, file=trim(equilibrium), status='old', action='read')
    open(iunit_16, status='scratch')
    open(iunit_17, status='scratch')
    open(iunit_19, status='scratch')
    open(iunit_22, status='scratch')
    open(iunit_23, status='scratch', form='unformatted')
    call TPRALLOC
    call EQINVM
    if (.not.lrun_error) call VEQREC
    if (.not.lrun_error) call MTASKB
    if (.not.lrun_error) call STABIN
    if (.not.lrun_error) call MTASKA
    if (.not.lrun_error) call MTASKS_AP
    if (icase == 2 .or. icase == 4) then
      if (.not.lrun_error) error stop 'invalid volume accepted by host'
      if (any([wp_global,wk_global,omega_global,growth_global] /= &
              tpr_result_unset)) error stop 'rejected normalization published results'
    else
      if (lrun_error) error stop 'valid case rejected by host'
      results = [wp_global,wk_global,omega_global,growth_global]
      if (.not.all(ieee_is_finite(results))) error stop 'nonfinite host results'
      if (any(results == tpr_result_unset)) error stop 'valid host results remain unset'
      if (icase == 1) reference = results
      if (icase == 3 .or. icase == 5) then
        if (any(abs(results-reference) > 1.e-10*abs(reference))) &
          error stop 'normalization failure contaminated next solve'
      end if
    end if
    call TPRDEALLOC
    close(iunit_in)
    close(iunit_eq)
    close(iunit_16)
    close(iunit_17)
    close(iunit_19)
    close(iunit_22)
    close(iunit_23)
  end do
  print *, 'PASS: trapped embedding valid/negative/valid/zero/valid recovery'
end program test_profile_retry
