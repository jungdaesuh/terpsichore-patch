! Copyright 2026 terpsichore-patch contributors
! Part of terpsichore-patch, a modified TERPSICHORE (2025 SPC-EPFL).
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.
!----------------------------------------------------------------------
!
! Adversarial Fortran unit & in-process embedding regression driver for:
!   1. Post-factorization failure exits (STPFWD zero/invalid norm, NITMAX,
!      EIGRESID) emitting OUTINERTIA strictly before failure diagnostics.
!   2. PAMERA INERTIA CHECK all 4 verdicts (LOWER_BOUND_CONSISTENT,
!      CERTIFIED_UNIQUE_BELOW_SHIFT, WARNING_MISSED_LOWER_MODES,
!      WARNING_INDEFINITE_MASS).
!   3. TERPS_SOLVER_MODE=certified_min & certified_enum on multi-root,
!      tightly-clustered, exact-degenerate (mult=2), near-degenerate
!      (1e-7 split), exact singular-pole, and IVAC>0 vacuum pencils.
!   4. Fail-closed env & WALF validation under -ffpe-trap=invalid,zero,overflow.
!   5. STELLOPT-style in-process retry across solver modes with zero state
!      leakage, lscreen_trp=.false. silence on unit 6, and reassigned iunit_16.
!
program test_solver_certified
  use iso_c_binding, only: c_char, c_int, c_null_char
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
                                           ieee_quiet_nan, ieee_positive_inf
  use, intrinsic :: ieee_exceptions, only: ieee_get_halting_mode, &
                                           ieee_invalid, ieee_divide_by_zero, &
                                           ieee_overflow
  use tpr_param
  use PHYSEQ, only: WALF
  use COMPAM
  use AUXINT
  implicit none

  interface
    integer(c_int) function c_setenv(name, val, overwrite) bind(C, name='setenv')
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: name(*), val(*)
      integer(c_int), value :: overwrite
    end function c_setenv

    integer(c_int) function c_unsetenv(name) bind(C, name='unsetenv')
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: name(*)
    end function c_unsetenv
  end interface

  logical :: traps_on
  character(len=256) :: out_dir

  call ieee_get_halting_mode(ieee_invalid, traps_on)
  if (.not. traps_on) error stop 'ieee_invalid trap not active'
  call ieee_get_halting_mode(ieee_divide_by_zero, traps_on)
  if (.not. traps_on) error stop 'ieee_divide_by_zero trap not active'
  call ieee_get_halting_mode(ieee_overflow, traps_on)
  if (.not. traps_on) error stop 'ieee_overflow trap not active'

  out_dir = '.'
  if (command_argument_count() >= 1) then
    call get_command_argument(1, out_dir)
  end if

  call clear_solver_env()
  call test_stpfwd_zero_norm_exit(trim(out_dir))
  call test_inertia_check_verdicts(trim(out_dir))
  call test_synthetic_certified_modes(trim(out_dir))
  call test_fpe_safe_env_and_walf_rejections(trim(out_dir))
  call test_extreme_scale_fpe_safety(trim(out_dir))
  call test_inprocess_embedding_modes(trim(out_dir))
  call clear_solver_env()

  write (*, '(a)') 'FORTRAN SOLVER_CERTIFIED DRIVER: ALL CHECKS PASSED'

contains

  subroutine set_env(name, val)
    character(len=*), intent(in) :: name, val
    integer(c_int) :: rc
    rc = c_setenv(trim(name) // c_null_char, trim(val) // c_null_char, 1_c_int)
    if (rc /= 0_c_int) error stop 'setenv failed'
  end subroutine set_env

  subroutine unset_env(name)
    character(len=*), intent(in) :: name
    integer(c_int) :: rc
    rc = c_unsetenv(trim(name) // c_null_char)
    if (rc /= 0_c_int) error stop 'unsetenv failed'
  end subroutine unset_env

  subroutine clear_solver_env()
    call unset_env('TERPS_SOLVER_MODE')
    call unset_env('TERPS_SIGMA_CEIL')
    call unset_env('TERPS_SIGMA_CEIL_GROWTH')
    call unset_env('TERPS_ENUM_MAX_ROOTS')
    call unset_env('TERPS_ENUM_SUMMARY_PATH')
    call unset_env('TERPS_RELGATE')
  end subroutine clear_solver_env

  subroutine read_file_text(path, buf)
    character(len=*), intent(in) :: path
    character(len=:), allocatable, intent(out) :: buf
    integer :: u, ios, sz
    inquire (file=path, size=sz)
    if (sz <= 0) then
      buf = ''
      return
    end if
    allocate (character(len=sz) :: buf)
    open (newunit=u, file=path, status='old', access='stream', &
          form='unformatted', action='read', iostat=ios)
    if (ios /= 0) error stop 'failed to open log file'
    read (u, iostat=ios) buf
    close (u)
  end subroutine read_file_text

  subroutine require_substr(haystack, needle, ctx)
    character(len=*), intent(in) :: haystack, needle, ctx
    if (index(haystack, needle) <= 0) then
      write (*, '(a,a,a,a)') 'MISSING SUBSTRING [', ctx, ']: ', needle
      error stop 'missing expected substring'
    end if
  end subroutine require_substr

  subroutine forbid_substr(haystack, needle, ctx)
    character(len=*), intent(in) :: haystack, needle, ctx
    if (index(haystack, needle) > 0) then
      write (*, '(a,a,a,a)') 'FORBIDDEN SUBSTRING [', ctx, ']: ', needle
      error stop 'found forbidden substring'
    end if
  end subroutine forbid_substr

  subroutine require_order(haystack, first_s, second_s, ctx)
    character(len=*), intent(in) :: haystack, first_s, second_s, ctx
    integer :: p1, p2
    p1 = index(haystack, first_s)
    p2 = index(haystack, second_s)
    if (p1 <= 0 .or. p2 <= 0 .or. p1 >= p2) then
      write (*, '(a,a,a,i0,a,i0)') 'ORDER VIOLATION [', ctx, ']: p1=', p1, &
        ' p2=', p2
      error stop 'expected output ordering violated'
    end if
  end subroutine require_order

  subroutine require_close_val(label, actual, expected, rel_tol, abs_tol)
    character(len=*), intent(in) :: label
    real, intent(in) :: actual, expected, rel_tol, abs_tol
    real :: tol
    if (.not. ieee_is_finite(actual)) error stop 'non-finite actual value'
    tol = max(abs_tol, rel_tol * max(abs(actual), abs(expected)))
    if (abs(actual - expected) > tol) then
      write (*, '(a,a,a,1pe18.10,a,1pe18.10,a,1pe12.4)') &
        'MISMATCH [', label, ']: actual=', actual, ' expected=', expected, &
        ' tol=', tol
      error stop 'numerical tolerance exceeded'
    end if
  end subroutine require_close_val

  ! 1. STPFWD zero-norm failure exit: B_rhs == 0 so XNORM == 0 on step 1,
  !    after factorization recorded exact NEGEIG == 2.
  subroutine test_stpfwd_zero_norm_exit(dir)
    character(len=*), intent(in) :: dir
    integer, parameter :: md_l = 2, mdy_l = 2, ni_l = 2, nd_l = 2, nd1_l = 3
    integer :: ipiv_d(mdy_l, nd_l), ipiv_b(md_l, nd1_l), ncase, k
    real :: B(md_l,md_l,nd1_l), C(md_l,md_l,nd_l), D(mdy_l,mdy_l,nd_l)
    real :: E(md_l,mdy_l,nd_l), G(mdy_l,md_l,nd_l)
    real :: BI(md_l,md_l,nd1_l), CI(md_l,md_l,nd_l), DI(mdy_l,mdy_l,nd_l)
    real :: EI(md_l,mdy_l,nd_l), GI(mdy_l,md_l,nd_l)
    real :: BB(md_l,md_l,ni_l+1), BC(md_l,md_l,ni_l), BD(mdy_l,mdy_l,ni_l)
    real :: BE(md_l,mdy_l,ni_l), BG(mdy_l,md_l,ni_l)
    real :: DX(md_l,nd1_l), DY(mdy_l,nd_l), DIX(md_l,nd1_l), DIY(mdy_l,nd_l)
    real :: R(md_l,nd1_l), RY(mdy_l,nd_l)
    real :: X(md_l,nd1_l), Y(mdy_l,nd_l), XOLD(md_l,nd1_l), YOLD(mdy_l,nd_l)
    real :: alam, alnorm, rnorm, xnorm
    character(len=512) :: fpath
    character(len=:), allocatable :: txt
    external :: PAMERA

    BI = 0.0; CI = 0.0; DI = 0.0; EI = 0.0; GI = 0.0
    BB = 0.0; BC = 0.0; BD = 0.0; BE = 0.0; BG = 0.0
    do k = 1, nd_l
      DI(1,1,k) = 2.0
      DI(2,2,k) = 3.0
    end do
    ! Two negative X pivots (-1.5 and -0.5) and four positive pivots:
    BI(1,1,1) = -1.5; BI(2,2,1) = 2.0
    BI(1,1,2) = -0.5; BI(2,2,2) = 4.0
    BI(1,1,3) =  3.0; BI(2,2,3) = 5.0
    B = BI; C = CI; D = DI; E = EI; G = GI
    DX = 0.0; DY = 0.0; DIX = 0.0; DIY = 0.0; R = 0.0; RY = 0.0
    X = 0.0; Y = 0.0; XOLD = 0.0; YOLD = 0.0
    ipiv_d = 0; ipiv_b = 0

    NITMAX = 10
    AL0 = -1.0e-3
    EPSPAM = 1.0e-12
    WALF = 1.0
    lrun_error = .false.
    lscreen_trp = .false.
    iunit_16 = 71
    fpath = dir // '/unit_stpfwd_fail_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)

    if (.not. lrun_error) error stop 'STPFWD zero-norm did not set lrun_error'
    if (NEGEIG /= 2) error stop 'STPFWD zero-norm wrong NEGEIG'
    call read_file_text(trim(fpath), txt)
    call require_order(txt, 'EIGENVALUE SHIFT              =', &
                       'PAMERA STPFWD: INVALID NORM =', 'stpfwd_order_shift')
    call require_order(txt, 'NUMBER OF NEGATIVE EIGENVALUES =', &
                       'PAMERA STPFWD: INVALID NORM =', 'stpfwd_order_negeig')
    call forbid_substr(txt, 'RAYLEIGH QUOTIENT', 'stpfwd_no_rq')
    call forbid_substr(txt, 'NORMALIZED GENERALIZED EIGEN-RESIDUAL', 'stpfwd_no_res')
    write (*, '(a)') '  PASS: test_stpfwd_zero_norm_exit'
  end subroutine test_stpfwd_zero_norm_exit

  ! 2. PAMERA INERTIA CHECK all 4 verdicts on exact diagonal pencil.
  subroutine test_inertia_check_verdicts(dir)
    character(len=*), intent(in) :: dir
    integer, parameter :: md_l = 2, mdy_l = 1, ni_l = 2, nd_l = 2, nd1_l = 3
    integer :: ipiv_d(mdy_l, nd_l), ipiv_b(md_l, nd1_l), ncase, ic
    real :: B(md_l,md_l,nd1_l), C(md_l,md_l,nd_l), D(mdy_l,mdy_l,nd_l)
    real :: E(md_l,mdy_l,nd_l), G(mdy_l,md_l,nd_l)
    real :: BI(md_l,md_l,nd1_l), CI(md_l,md_l,nd_l), DI(mdy_l,mdy_l,nd_l)
    real :: EI(md_l,mdy_l,nd_l), GI(mdy_l,md_l,nd_l)
    real :: BB(md_l,md_l,ni_l+1), BC(md_l,md_l,ni_l), BD(mdy_l,mdy_l,ni_l)
    real :: BE(md_l,mdy_l,ni_l), BG(mdy_l,md_l,ni_l)
    real :: DX(md_l,nd1_l), DY(mdy_l,nd_l), DIX(md_l,nd1_l), DIY(mdy_l,nd_l)
    real :: R(md_l,nd1_l), RY(mdy_l,nd_l)
    real :: X(md_l,nd1_l), Y(mdy_l,nd_l), XOLD(md_l,nd1_l), YOLD(mdy_l,nd_l)
    real :: alam, alnorm, rnorm, xnorm
    real, parameter :: shifts(5) = [-1.0e-2, -4.0e-3, -9.0e-4, -1.2e-3, -1.0e-2]
    character(len=32), parameter :: expected(5) = [character(len=32) :: &
      'LOWER_BOUND_CONSISTENT', &
      'CERTIFIED_UNIQUE_BELOW_SHIFT', &
      'WARNING_MISSED_LOWER_MODES', &
      'WARNING_MISSED_LOWER_MODES', &
      'WARNING_INDEFINITE_MASS']
    character(len=512) :: fpath
    character(len=:), allocatable :: txt
    external :: PAMERA

    do ic = 1, 5
      BI = 0.0; CI = 0.0; DI = 0.0; EI = 0.0; GI = 0.0
      BB = 0.0; BC = 0.0; BD = 0.0; BE = 0.0; BG = 0.0
      DI(1,1,1) = 4.0
      DI(1,1,2) = 4.0
      if (ic == 5) DI(1,1,1) = -4.0  ! Indefinite Y block at AL0 <= 0!
      ! Constrained boundary blocks (BB = 0, BI > 0) + 4 interior eigenvalues:
      ! lambda = -5.0e-3, -1.0e-3, +2.0e-2, +5.0e-2
      BI(1,1,1) = 2.0;     BI(2,2,1) = 2.0
      BI(1,1,2) = -5.0e-3; BI(2,2,2) = -1.0e-3
      BB(1,1,2) = 1.0;     BB(2,2,2) = 1.0
      BI(1,1,3) = 2.0e-2;  BI(2,2,3) = 5.0e-2
      BB(1,1,3) = 1.0;     BB(2,2,3) = 1.0

      B = BI; C = CI; D = DI; E = EI; G = GI
      DX = 0.0; DY = 0.0; DIX = 0.0; DIY = 0.0; R = 0.0; RY = 0.0
      X = 0.0; Y = 0.0; XOLD = 0.0; YOLD = 0.0
      ipiv_d = 0; ipiv_b = 0
      NITMAX = 500
      AL0 = shifts(ic)
      EPSPAM = 1.0e-12
      WALF = 1.0
      lrun_error = .false.
      lscreen_trp = .false.
      iunit_16 = 71
      write (fpath, '(a,a,i0,a)') dir, '/unit_verdict_', ic, '_fort.16'
      open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
      call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                  ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                  rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
      close (iunit_16)
      if (lrun_error) error stop 'verdict case failed unexpectedly'
      call read_file_text(trim(fpath), txt)
      call require_substr(txt, 'PAMERA INERTIA CHECK: STATUS=' // &
                          trim(expected(ic)), 'verdict_check')
    end do
    write (*, '(a)') '  PASS: test_inertia_check_verdicts (all 4 statuses)'
  end subroutine test_inertia_check_verdicts

  ! 3. Multi-root + overtone + exact degenerate (mult=2) + near-degenerate
  !    (1e-7 split) + singular pole + vacuum blocks (ND > NI_RHS).
  subroutine test_synthetic_certified_modes(dir)
    character(len=*), intent(in) :: dir
    integer, parameter :: md_l = 4, mdy_l = 2, ni_l = 3, nd_l = 5, nd1_l = 6
    integer :: ipiv_d(mdy_l, nd_l), ipiv_b(md_l, nd1_l), ncase, k, j
    real :: B(md_l,md_l,nd1_l), C(md_l,md_l,nd_l), D(mdy_l,mdy_l,nd_l)
    real :: E(md_l,mdy_l,nd_l), G(mdy_l,md_l,nd_l)
    real :: BI(md_l,md_l,nd1_l), CI(md_l,md_l,nd_l), DI(mdy_l,mdy_l,nd_l)
    real :: EI(md_l,mdy_l,nd_l), GI(mdy_l,md_l,nd_l)
    real :: BB(md_l,md_l,ni_l+1), BC(md_l,md_l,ni_l), BD(mdy_l,mdy_l,ni_l)
    real :: BE(md_l,mdy_l,ni_l), BG(mdy_l,md_l,ni_l)
    real :: DX(md_l,nd1_l), DY(mdy_l,nd_l), DIX(md_l,nd1_l), DIY(mdy_l,nd_l)
    real :: R(md_l,nd1_l), RY(mdy_l,nd_l)
    real :: X(md_l,nd1_l), Y(mdy_l,nd_l), XOLD(md_l,nd1_l), YOLD(mdy_l,nd_l)
    real :: Q(4,4), lam_blk2(4), lam_blk3(4)
    real :: alam, alnorm, rnorm, xnorm
    character(len=512) :: fpath
    character(len=:), allocatable :: txt
    external :: PAMERA

    ! Orthogonal 4x4 Hadamard-mixing matrix Q (Q^T Q = I) so blocks are dense
    ! symmetric rather than trivially diagonal:
    Q(:,1) = [ 0.5,  0.5,  0.5,  0.5]
    Q(:,2) = [ 0.5, -0.5,  0.5, -0.5]
    Q(:,3) = [ 0.5,  0.5, -0.5, -0.5]
    Q(:,4) = [ 0.5, -0.5, -0.5,  0.5]

    lam_blk2 = [-9.0658373e-4, -8.8511919e-4, -5.0000000e-4, -5.0000000e-4]
    lam_blk3 = [-2.0000000e-4, -1.9999998e-4, -5.0000000e-5,  2.5000000e-2]

    BI = 0.0; CI = 0.0; DI = 0.0; EI = 0.0; GI = 0.0
    BB = 0.0; BC = 0.0; BD = 0.0; BE = 0.0; BG = 0.0
    do k = 1, nd_l
      DI(1,1,k) = 3.0 + 0.2 * real(k)
      DI(2,2,k) = 4.0 + 0.3 * real(k)
    end do
    ! Block 1 (axis Dirichlet) & Blocks 5..6 (vacuum, K > ni_l+1=4): BB=0, BI>0
    do j = 1, md_l
      BI(j,j,1) = 2.0
      BI(j,j,4) = 0.08 * real(j)
      BB(j,j,4) = 1.0
      BI(j,j,5) = 3.5 + 0.1 * real(j)
      BI(j,j,6) = 4.0 + 0.1 * real(j)
    end do
    BI(:,:,2) = matmul(Q, matmul(diag4(lam_blk2), transpose(Q)))
    BB(:,:,2) = matmul(Q, transpose(Q))
    BI(:,:,3) = matmul(Q, matmul(diag4(lam_blk3), transpose(Q)))
    BB(:,:,3) = matmul(Q, transpose(Q))
    ! Couple vacuum block 5 to plasma boundary 4 (with zero BB in vacuum):
    CI(1,1,4) = -0.002

    ! (a) certified_min starting ABOVE all unstable roots (AL0 = +0.02) AND
    !     with TERPS_SIGMA_CEIL hitting exact singular pole -5.0000000e-4!
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_min')
    call set_env('TERPS_SIGMA_CEIL', '-5.0000000e-4')
    B = BI; C = CI; D = DI; E = EI; G = GI
    DX = 0.0; DY = 0.0; DIX = 0.0; DIY = 0.0; R = 0.0; RY = 0.0
    X = 0.0; Y = 0.0; XOLD = 0.0; YOLD = 0.0
    ipiv_d = 0; ipiv_b = 0
    NITMAX = 1000
    AL0 = +0.02
    EPSPAM = 1.0e-12
    WALF = 0.25
    lrun_error = .false.
    lscreen_trp = .false.
    iunit_16 = 71
    fpath = dir // '/unit_cert_min_pole_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'certified_min singular pole failed'
    call require_close_val('cert_min_pole_alam', alam, -9.0658373e-4, 1.0e-7, 1.0e-12)
    call read_file_text(trim(fpath), txt)
    call require_substr(txt, 'TERPSICHORE COMPAT: TERPS_SOLVER_MODE=certified_min active', &
                        'cert_min_compat')
    call require_substr(txt, 'PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN', &
                        'cert_min_status')
    call forbid_substr(txt, 'SINGULAR', 'cert_min_pole_quiet_retry')

    ! (b) certified_enum across all 7 unstable eigenvalues (5 clusters:
    !     1 + 1 + 2 + 2 + 1 = 7) with TERPS_SIGMA_CEIL = -1.0e-5:
    block
      logical :: leaked_json
      inquire (file=dir // '/certified_enum_roots.json', exist=leaked_json)
      if (leaked_json) error stop 'certified_min created certified_enum_roots.json'
    end block
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_enum')
    call set_env('TERPS_SIGMA_CEIL', '-1.0e-5')
    call set_env('TERPS_ENUM_MAX_ROOTS', '10')
    call set_env('TERPS_ENUM_SUMMARY_PATH', dir // '/unit_enum_all.json')
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    AL0 = -1.0e-6
    lrun_error = .false.
    fpath = dir // '/unit_cert_enum_all_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'certified_enum all failed'
    call require_close_val('cert_enum_root1', alam, -9.0658373e-4, 1.0e-7, 1.0e-12)
    call read_file_text(trim(fpath), txt)
    call require_substr(txt, 'PAMERA SPECTRUM TABLE: ROOTS_REPORTED=5 MAX_ROOTS=10 NU(SIGMA_CEIL)=7', &
                        'cert_enum_hdr_5_of_7')
    call require_substr(txt, 'mult=2', 'cert_enum_mult2')
    call require_substr(txt, 'top=(', 'cert_enum_top_field')
    call require_substr(txt, 'fwhm_c=', 'cert_enum_fwhm_field')
    call require_substr(txt, 'PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN', &
                        'cert_enum_cert')

    ! (c) certified_enum capped at TERPS_ENUM_MAX_ROOTS=2:
    call set_env('TERPS_ENUM_MAX_ROOTS', '2')
    call set_env('TERPS_ENUM_SUMMARY_PATH', dir // '/unit_enum_cap2.json')
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    AL0 = -8.5e-3
    lrun_error = .false.
    fpath = dir // '/unit_cert_enum_cap2_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'certified_enum cap2 failed'
    call read_file_text(trim(fpath), txt)
    call require_substr(txt, 'PAMERA SPECTRUM TABLE: ROOTS_REPORTED=2 MAX_ROOTS=2 NU(SIGMA_CEIL)=7', &
                        'cert_enum_cap2_hdr')

    ! (d) Degenerate global minimum (mult=2 at lambda_min = -1.25e-3):
    lam_blk2 = [-1.2500000e-3, -1.2500000e-3, -5.0000000e-4, 1.0000000e-2]
    BI(:,:,2) = matmul(Q, matmul(diag4(lam_blk2), transpose(Q)))
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_min')
    call set_env('TERPS_SIGMA_CEIL', '-1.0e-4')
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    AL0 = -5.0e-2
    lrun_error = .false.
    fpath = dir // '/unit_cert_min_degen_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'certified_min degenerate global min failed'
    call require_close_val('cert_min_degen_alam', alam, -1.25e-3, 1.0e-7, 1.0e-12)
    call read_file_text(trim(fpath), txt)
    call require_substr(txt, 'NU(LAMBDA-DELTA)=0 NU(LAMBDA+DELTA)=2', &
                        'cert_min_degen_nu2')

    call clear_solver_env()
    write (*, '(a)') '  PASS: test_synthetic_certified_modes'
  end subroutine test_synthetic_certified_modes

  pure function diag4(v) result(M)
    real, intent(in) :: v(4)
    real :: M(4,4)
    integer :: i
    M = 0.0
    do i = 1, 4
      M(i,i) = v(i)
    end do
  end function diag4

  ! 4. FPE-safe bad input & WALF rejections under -ffpe-trap=invalid,zero,overflow.
  subroutine test_fpe_safe_env_and_walf_rejections(dir)
    character(len=*), intent(in) :: dir
    integer, parameter :: md_l = 1, mdy_l = 1, ni_l = 1, nd_l = 1, nd1_l = 2
    integer :: ipiv_d(mdy_l, nd_l), ipiv_b(md_l, nd1_l), ncase, i
    real :: B(1,1,2), C(1,1,1), D(1,1,1), E(1,1,1), G(1,1,1)
    real :: BI(1,1,2), CI(1,1,1), DI(1,1,1), EI(1,1,1), GI(1,1,1)
    real :: BB(1,1,2), BC(1,1,1), BD(1,1,1), BE(1,1,1), BG(1,1,1)
    real :: DX(1,2), DY(1,1), DIX(1,2), DIY(1,1), R(1,2), RY(1,1)
    real :: X(1,2), Y(1,1), XOLD(1,2), YOLD(1,1)
    real :: alam, alnorm, rnorm, xnorm
    real :: bad_walfs(4)
    character(len=32), parameter :: bad_ceils(12) = [character(len=32) :: &
      '0', '0.0', '1.0e-4', 'NaN', 'Inf', '-Inf', '-1e9999', '-9e308', &
      '-1.0e307', '-1.0e-307', '-1e-4 extra', '-1e-4/2']
    character(len=32), parameter :: bad_growths(10) = [character(len=32) :: &
      '0', '-1e-3', 'NaN', 'Inf', '1e9999', '1e-9999', '1e200', &
      '5.0e153', '1e-3 extra', '1e-3,2']
    character(len=32), parameter :: bad_k(7) = [character(len=32) :: &
      '0', '-1', '201', '1.5', 'bogus', '999999999999', '10 extra']
    external :: PAMERA

    BI = 1.0; CI = 0.0; DI = 1.0; EI = 0.0; GI = 0.0
    BB = 1.0; BC = 0.0; BD = 1.0; BE = 0.0; BG = 0.0
    B = BI; C = CI; D = DI; E = EI; G = GI
    DX = 0.0; DY = 0.0; DIX = 0.0; DIY = 0.0; R = 0.0; RY = 0.0
    X = 0.0; Y = 0.0; XOLD = 0.0; YOLD = 0.0
    ipiv_d = 0; ipiv_b = 0
    NITMAX = 20; AL0 = -1.0; EPSPAM = 1.0e-12
    lscreen_trp = .false.
    iunit_16 = 71
    open (unit=iunit_16, file=dir // '/unit_rejections.log', &
          status='replace', form='formatted')

    do i = 1, size(bad_ceils)
      call clear_solver_env()
      call set_env('TERPS_SOLVER_MODE', 'certified_min')
      call set_env('TERPS_SIGMA_CEIL', trim(bad_ceils(i)))
      WALF = 1.0; lrun_error = .false.
      call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                  ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                  rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
      if (.not. lrun_error) error stop 'accepted bad TERPS_SIGMA_CEIL'
    end do

    do i = 1, size(bad_growths)
      call clear_solver_env()
      call set_env('TERPS_SOLVER_MODE', 'certified_min')
      call set_env('TERPS_SIGMA_CEIL_GROWTH', trim(bad_growths(i)))
      WALF = 1.0; lrun_error = .false.
      call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                  ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                  rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
      if (.not. lrun_error) error stop 'accepted bad TERPS_SIGMA_CEIL_GROWTH'
    end do

    bad_walfs = [0.0, -1.0, ieee_value(0.0, ieee_quiet_nan), &
                 ieee_value(0.0, ieee_positive_inf)]
    do i = 1, size(bad_walfs)
      call clear_solver_env()
      call set_env('TERPS_SOLVER_MODE', 'certified_min')
      call set_env('TERPS_SIGMA_CEIL_GROWTH', '1.0e-3')
      WALF = bad_walfs(i); lrun_error = .false.
      call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                  ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                  rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
      if (.not. lrun_error) error stop 'accepted invalid WALF'
    end do

    do i = 1, size(bad_k)
      call clear_solver_env()
      call set_env('TERPS_SOLVER_MODE', 'certified_enum')
      call set_env('TERPS_SIGMA_CEIL', '-1.0e-4')
      call set_env('TERPS_ENUM_MAX_ROOTS', trim(bad_k(i)))
      WALF = 1.0; lrun_error = .false.
      call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                  ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                  rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
      if (.not. lrun_error) error stop 'accepted invalid TERPS_ENUM_MAX_ROOTS'
    end do

    ! Bad TERPS_ENUM_SUMMARY_PATH rejections (empty, whitespace, missing dir, directory):
    block
      character(len=256) :: bad_paths(4)
      bad_paths(1) = ''
      bad_paths(2) = '   '
      bad_paths(3) = dir // '/no_such_subdir_xyz/roots.json'
      bad_paths(4) = dir
      do i = 1, 4
        call clear_solver_env()
        call set_env('TERPS_SOLVER_MODE', 'certified_enum')
        call set_env('TERPS_SIGMA_CEIL', '-1.0e-4')
        call set_env('TERPS_ENUM_SUMMARY_PATH', trim(bad_paths(i)))
        WALF = 1.0; lrun_error = .false.
        call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                    ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                    rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
        if (.not. lrun_error) error stop 'accepted invalid TERPS_ENUM_SUMMARY_PATH'
      end do
    end block

    close (iunit_16)
    call clear_solver_env()
    write (*, '(a)') '  PASS: test_fpe_safe_env_and_walf_rejections'
  end subroutine test_fpe_safe_env_and_walf_rejections

  ! 4b. Extreme-scale FPE safety under active -ffpe-trap=invalid,zero,overflow:
  !     - WALF=1e-200, TERPS_SIGMA_CEIL_GROWTH=1e200 (g^2 alone overflows!)
  !     - WALF=1e200,  TERPS_SIGMA_CEIL_GROWTH=1e-200 (g^2 alone underflows to 0!)
  !     - WALF=1e200,  TERPS_SIGMA_CEIL_GROWTH=1e-202 (certifies -1e-202!)
  !     - Macro-scale spectrum (-1e160, -2.5e158): geomean overflow + STPFWD
  !       underflow scaling + PAMERA_EMIT_SPECTRUM ratio overflow protection
  !     - Micro-scale spectrum (-1e-202, -3e-204): geomean underflow + STPFWD
  !       overflow scaling + 100*TINY bracket tolerance + PAMERA_SAFE_DELTA
  !     - Default fixed-shift extreme-scale solves (STPFWD & EIGEN ALNORM)
  subroutine test_extreme_scale_fpe_safety(dir)
    character(len=*), intent(in) :: dir
    integer, parameter :: md_l = 2, mdy_l = 1, ni_l = 1, nd_l = 1, nd1_l = 2
    integer :: ipiv_d(mdy_l, nd_l), ipiv_b(md_l, nd1_l), ncase
    real :: B(md_l,md_l,nd1_l), C(md_l,md_l,nd_l), D(mdy_l,mdy_l,nd_l)
    real :: E(md_l,mdy_l,nd_l), G(mdy_l,md_l,nd_l)
    real :: BI(md_l,md_l,nd1_l), CI(md_l,md_l,nd_l), DI(mdy_l,mdy_l,nd_l)
    real :: EI(md_l,mdy_l,nd_l), GI(mdy_l,md_l,nd_l)
    real :: BB(md_l,md_l,ni_l+1), BC(md_l,md_l,ni_l), BD(mdy_l,mdy_l,ni_l)
    real :: BE(md_l,mdy_l,ni_l), BG(mdy_l,md_l,ni_l)
    real :: DX(md_l,nd1_l), DY(mdy_l,nd_l), DIX(md_l,nd1_l), DIY(mdy_l,nd_l)
    real :: R(md_l,nd1_l), RY(mdy_l,nd_l)
    real :: X(md_l,nd1_l), Y(mdy_l,nd_l), XOLD(md_l,nd1_l), YOLD(mdy_l,nd_l)
    real :: alam, alnorm, rnorm, xnorm
    character(len=512) :: fpath
    character(len=:), allocatable :: txt
    external :: PAMERA

    BI = 0.0; CI = 0.0; DI = 1.0; EI = 0.0; GI = 0.0
    BB = 0.0; BC = 0.0; BD = 0.0; BE = 0.0; BG = 0.0
    BI(1,1,1) = 2.0; BI(2,2,1) = 2.0
    BB(1,1,2) = 1.0; BB(2,2,2) = 1.0
    NITMAX = 150
    EPSPAM = 1.0e-12
    lscreen_trp = .false.
    iunit_16 = 71

    ! (1a) WALF=1e-200, growth=1e200 -> SIGMA_CEIL = -1e200 without g^2 overflow,
    !      with well-separated stable modes (+2e200, +8e200) above ceiling:
    BI(1,1,2) = 2.0e200; BI(2,2,2) = 8.0e200
    B = BI; C = CI; D = DI; E = EI; G = GI
    DX = 0.0; DY = 0.0; DIX = 0.0; DIY = 0.0; R = 0.0; RY = 0.0
    X = 0.0; Y = 0.0; XOLD = 0.0; YOLD = 0.0
    ipiv_d = 0; ipiv_b = 0
    AL0 = -1.0e-198
    WALF = 1.0e-200
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_min')
    call set_env('TERPS_SIGMA_CEIL_GROWTH', '1.0e200')
    lrun_error = .false.
    fpath = dir // '/unit_fpe_growth_ovf_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'fpe_growth_ovf failed'
    call require_close_val('fpe_growth_ovf_al0', AL0, -1.0e200, 1.0e-12, 0.0)
    call require_close_val('fpe_growth_ovf_alam', alam, 2.0e200, 1.0e-7, 0.0)
    call read_file_text(trim(fpath), txt)
    call require_substr(txt, 'CERTIFIED_STABLE_ABOVE_CEILING', 'fpe_growth_ovf_cert')

    ! (1b) Same WALF=1e-200, growth=1e200 (-1e200 ceiling) with unresolved
    !      micro-cluster (-1e-202, -3e-204) 1e200 above ceiling: verifies
    !      CERTIFIED_STABLE_ABOVE_CEILING + OUTINERTIA before EIGRESID failure!
    BI(1,1,2) = -1.0e-202; BI(2,2,2) = -3.0e-204
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    lrun_error = .false.
    fpath = dir // '/unit_fpe_growth_ovf_cont_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (.not. lrun_error) error stop 'fpe_growth_ovf_cont expected residual gate'
    call require_close_val('fpe_growth_ovf_cont_al0', AL0, -1.0e200, 1.0e-12, 0.0)
    call read_file_text(trim(fpath), txt)
    call require_order(txt, 'PAMERA CERTIFICATE: STATUS=CERTIFIED_STABLE_ABOVE_CEILING', &
                       'NUMBER OF NEGATIVE EIGENVALUES =', 'fpe_cont_cert_before_inertia')
    call require_order(txt, 'NUMBER OF NEGATIVE EIGENVALUES =', &
                       'PAMERA: RELATIVE EIGEN-RESIDUAL FAILED', 'fpe_cont_inertia_before_err')

    ! (2) WALF=1e200, growth=1e-200 -> SIGMA_CEIL = -1e-200 (< 0, never -0.0!)
    BI(1,1,2) = -0.5e-200; BI(2,2,2) = 5.0e-200
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    AL0 = -1.0e-198
    WALF = 1.0e200
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_min')
    call set_env('TERPS_SIGMA_CEIL_GROWTH', '1.0e-200')
    lrun_error = .false.
    fpath = dir // '/unit_fpe_growth_udf_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'fpe_growth_udf failed'
    if (AL0 >= -0.5e-200) error stop 'fpe_growth_udf underflowed SIGMA_CEIL'
    call require_close_val('fpe_growth_udf_alam', alam, -0.5e-200, 1.0e-7, 0.0)

    ! (3) WALF=1e200, growth=1e-203 -> SIGMA_CEIL = -1e-206 > -1e-202 (NU=2):
    !     tests micro-scale certified_enum + geomean underflow + STPFWD overflow!
    BI(1,1,2) = -1.0e-202; BI(2,2,2) = -3.0e-204
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    AL0 = -1.0e-195
    WALF = 1.0e200
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_enum')
    call set_env('TERPS_SIGMA_CEIL_GROWTH', '1.0e-203')
    call set_env('TERPS_ENUM_MAX_ROOTS', '10')
    call set_env('TERPS_ENUM_SUMMARY_PATH', dir // '/unit_fpe_micro_enum.json')
    lrun_error = .false.
    fpath = dir // '/unit_fpe_micro_enum_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'fpe_micro_enum failed'
    call require_close_val('fpe_micro_alam', alam, -1.0e-202, 1.0e-7, 0.0)
    call read_file_text(trim(fpath), txt)
    call require_substr(txt, 'PAMERA SPECTRUM TABLE: ROOTS_REPORTED=2 MAX_ROOTS=10 NU(SIGMA_CEIL)=2', &
                        'fpe_micro_spec')
    call require_substr(txt, 'PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN', &
                        'fpe_micro_cert')

    ! (4) Macro-scale spectrum (-1e160, -2.5e158), AL0=-1e162 & WALF=1e-155:
    !     tests geomean overflow (-SQRT(|a|)*SQRT(|b|)), STPFWD underflow scaling,
    !     and PAMERA_EMIT_SPECTRUM SQRT(|ROOT_LAM|)/SQRT(WALF) overflow guard!
    BI(1,1,2) = -1.0e160; BI(2,2,2) = -2.5e158
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    AL0 = -1.0e162
    WALF = 1.0e-155
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_enum')
    call set_env('TERPS_SIGMA_CEIL', '-1.0e155')
    call set_env('TERPS_ENUM_SUMMARY_PATH', dir // '/unit_fpe_macro_enum.json')
    lrun_error = .false.
    fpath = dir // '/unit_fpe_macro_enum_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'fpe_macro_enum failed'
    call require_close_val('fpe_macro_alam', alam, -1.0e160, 1.0e-7, 0.0)
    call read_file_text(trim(fpath), txt)
    call require_substr(txt, 'PAMERA SPECTRUM TABLE: ROOTS_REPORTED=2 MAX_ROOTS=20 NU(SIGMA_CEIL)=2', &
                        'fpe_macro_spec')
    call require_substr(txt, 'PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN', &
                        'fpe_macro_cert')

    ! (5) Default fixed_shift extreme scales (STPFWD & EIGEN ALNORM safety):
    call clear_solver_env()
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    AL0 = -1.05e160
    WALF = 1.0
    lrun_error = .false.
    fpath = dir // '/unit_fpe_default_macro_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'fpe_default_macro failed'
    call require_close_val('fpe_def_macro_alam', alam, -1.0e160, 1.0e-7, 0.0)

    BI(1,1,2) = -1.0e-202; BI(2,2,2) = -3.0e-204
    B = BI; C = CI; D = DI; E = EI; G = GI
    ipiv_d = 0; ipiv_b = 0
    AL0 = -1.000001e-202
    lrun_error = .false.
    fpath = dir // '/unit_fpe_default_micro_fort.16'
    open (unit=iunit_16, file=trim(fpath), status='replace', form='formatted')
    call PAMERA(B,C,D,E,G,BB,BC,BD,BE,BG,BI,CI,DI,EI,GI, &
                ipiv_d,ipiv_b,DX,DY,DIX,DIY,R,RY,alam,alnorm, &
                rnorm,xnorm,X,Y,XOLD,YOLD,md_l,nd_l,nd1_l,mdy_l,ni_l,ncase)
    close (iunit_16)
    if (lrun_error) error stop 'fpe_default_micro failed'
    call require_close_val('fpe_def_micro_alam', alam, -1.0e-202, 1.0e-7, 0.0)

    call clear_solver_env()
    write (*, '(a)') '  PASS: test_extreme_scale_fpe_safety'
  end subroutine test_extreme_scale_fpe_safety

  ! 5. Full STELLOPT-style in-process retry across solver modes on QAS3.
  subroutine test_inprocess_embedding_modes(dir)
    character(len=*), intent(in) :: dir
    real, parameter :: ref_omega  = -4.87061836e-05
    real, parameter :: ref_growth =  8.31507674e-03
    real :: omega_case1, growth_case1
    logical :: rejected
    character(len=512) :: f16_path
    character(len=:), allocatable :: txt
    logical :: leaked_fort

    NI = 64; MMAXDF = 230; NMAXDF = 38; MLMNV = 94; MLMNB = 305
    IVAC = 16; NVI = NI + IVAC; ND = NVI; ND1 = ND + 1
    iunit_in = 25; iunit_eq = 18
    iunit_16 = 61; iunit_17 = 62; iunit_19 = 63; iunit_22 = 64; iunit_23 = 65

    open (unit=iunit_eq, file=dir // '/fort.18', status='old', action='read', &
          form='formatted')

    ! Case 1: Default mode, silent screen (lscreen_trp = .false.)
    call clear_solver_env()
    call run_embedded_case(dir, 1, 'qas3_good.data', .false., rejected, f16_path)
    if (rejected) error stop 'embedded case 1 failed'
    call require_close_val('embed_c1_omega', omega_global, ref_omega, 2.0e-7, 2.0e-10)
    call require_close_val('embed_c1_growth', growth_global, ref_growth, 2.0e-7, 2.0e-10)
    omega_case1 = omega_global
    growth_case1 = growth_global
    call read_file_text(trim(f16_path), txt)
    call forbid_substr(txt, 'TERPS_SOLVER_MODE', 'embed_c1_no_compat')
    call require_substr(txt, 'PAMERA INERTIA CHECK: STATUS=LOWER_BOUND_CONSISTENT', &
                        'embed_c1_inertia_chk')

    ! Case 2: Invalid TERPS_SOLVER_MODE -> rejected, sentinels preserved
    call set_env('TERPS_SOLVER_MODE', 'bogus_mode')
    call run_embedded_case(dir, 2, 'qas3_good.data', .false., rejected, f16_path)
    if (.not. rejected) error stop 'embedded case 2 accepted bogus mode'
    if (omega_global /= tpr_result_unset .or. growth_global /= tpr_result_unset) &
      error stop 'embedded case 2 leaked sentinel'

    ! Case 3: certified_min with BOTH ceilings set -> rejected, sentinels preserved
    call set_env('TERPS_SOLVER_MODE', 'certified_min')
    call set_env('TERPS_SIGMA_CEIL', '-1.0e-5')
    call set_env('TERPS_SIGMA_CEIL_GROWTH', '5.0e-3')
    call run_embedded_case(dir, 3, 'qas3_good.data', .false., rejected, f16_path)
    if (.not. rejected) error stop 'embedded case 3 accepted dual ceilings'
    if (omega_global /= tpr_result_unset) error stop 'embedded case 3 leaked sentinel'

    ! Case 4: certified_min with TERPS_SIGMA_CEIL_GROWTH from deck shifted ABOVE root!
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_min')
    call set_env('TERPS_SIGMA_CEIL_GROWTH', '5.0e-3')
    call run_embedded_case(dir, 4, 'qas3_shift_above.data', .false., rejected, f16_path)
    if (rejected) error stop 'embedded case 4 certified_min failed'
    call require_close_val('embed_c4_omega', omega_global, ref_omega, 2.0e-7, 2.0e-10)
    call require_close_val('embed_c4_growth', growth_global, ref_growth, 2.0e-7, 2.0e-10)
    call read_file_text(trim(f16_path), txt)
    call require_substr(txt, 'TERPSICHORE COMPAT: TERPS_SOLVER_MODE=certified_min active', &
                        'embed_c4_compat')
    call require_substr(txt, 'PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN', &
                        'embed_c4_cert')

    ! Case 5: certified_enum on QAS3
    inquire (file=dir // '/certified_enum_roots.json', exist=leaked_fort)
    if (leaked_fort) error stop 'embedded cases 1..4 created certified_enum_roots.json'
    call clear_solver_env()
    call set_env('TERPS_SOLVER_MODE', 'certified_enum')
    call set_env('TERPS_SIGMA_CEIL', '-1.0e-6')
    call set_env('TERPS_ENUM_MAX_ROOTS', '5')
    call set_env('TERPS_ENUM_SUMMARY_PATH', dir // '/embed_case5_roots.json')
    call run_embedded_case(dir, 5, 'qas3_shift_above.data', .false., rejected, f16_path)
    if (rejected) error stop 'embedded case 5 certified_enum failed'
    call require_close_val('embed_c5_omega', omega_global, ref_omega, 2.0e-7, 2.0e-10)
    call read_file_text(trim(f16_path), txt)
    call require_substr(txt, 'PAMERA SPECTRUM TABLE:', 'embed_c5_spec')
    call require_substr(txt, 'PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN', &
                        'embed_c5_cert')
    inquire (file=dir // '/embed_case5_roots.json', exist=leaked_fort)
    if (.not. leaked_fort) error stop 'embedded case 5 missing embed_case5_roots.json'

    ! Case 6: Unset TERPS_SOLVER_MODE (leave stale TERPS_SIGMA_CEIL &
    !         TERPS_ENUM_SUMMARY_PATH set!) -> must return bit-for-bit to
    !         fixed_shift Case 1 without creating Case 6 JSON!
    call unset_env('TERPS_SOLVER_MODE')
    call set_env('TERPS_ENUM_SUMMARY_PATH', dir // '/embed_case6_should_not_exist.json')
    call run_embedded_case(dir, 6, 'qas3_good.data', .false., rejected, f16_path)
    if (rejected) error stop 'embedded case 6 recovery failed'
    inquire (file=dir // '/embed_case6_should_not_exist.json', exist=leaked_fort)
    if (leaked_fort) error stop 'embedded case 6 created JSON in default mode'
    if (omega_global /= omega_case1 .or. growth_global /= growth_case1) then
      error stop 'embedded case 6 was not bit-identical to case 1'
    end if
    call read_file_text(trim(f16_path), txt)
    call forbid_substr(txt, 'TERPS_SOLVER_MODE', 'embed_c6_no_leak')
    call forbid_substr(txt, 'PAMERA CERTIFICATE:', 'embed_c6_no_cert_leak')

    close (iunit_eq)
    call clear_solver_env()

    inquire (file=dir // '/fort.16', exist=leaked_fort)
    if (leaked_fort) error stop 'literal unit 16 write escaped iunit_16'
    write (*, '(a)') '  PASS: test_inprocess_embedding_modes (zero state leak)'
  end subroutine test_inprocess_embedding_modes

  subroutine run_embedded_case(dir, icase, deck_name, screen_on, case_rejected, f16_out)
    character(len=*), intent(in) :: dir, deck_name
    integer, intent(in) :: icase
    logical, intent(in) :: screen_on
    logical, intent(out) :: case_rejected
    character(len=*), intent(out) :: f16_out
    character(len=512) :: f17, f19, f22, f23
    external :: TPRALLOC, EQINVM, VEQREC, MTASKB, STABIN, MTASKA, MTASKS_AP, TPRDEALLOC

    NJ = 91; NK = 73; NJK = NJ * NK; MLMNS = 191
    LSSL = 4920; LSSD = 1065; MD = MLMNS; MDY = MLMNS
    NA = (MD + MDY) * ND + MD
    lscreen_trp = screen_on

    rewind (iunit_eq)
    open (unit=iunit_in, file=dir // '/' // trim(deck_name), status='old', action='read')
    write (f16_out, '(a,a,i0)') dir, '/embed_16.case', icase
    write (f17, '(a,a,i0)') dir, '/embed_17.case', icase
    write (f19, '(a,a,i0)') dir, '/embed_19.case', icase
    write (f22, '(a,a,i0)') dir, '/embed_22.case', icase
    write (f23, '(a,a,i0)') dir, '/embed_23.case', icase
    open (unit=iunit_16, file=trim(f16_out), status='replace', form='formatted')
    open (unit=iunit_17, file=trim(f17), status='replace', form='formatted')
    open (unit=iunit_19, file=trim(f19), status='replace', form='formatted')
    open (unit=iunit_22, file=trim(f22), status='replace', form='formatted')
    open (unit=iunit_23, file=trim(f23), status='replace', form='unformatted')

    call TPRALLOC
    call EQINVM
    call VEQREC
    call MTASKB
    if (lrun_error) then
      case_rejected = .true.
    else
      call STABIN
      call MTASKA
      call MTASKS_AP
      case_rejected = lrun_error
    end if
    call TPRDEALLOC

    close (iunit_in)
    close (iunit_16)
    close (iunit_17)
    close (iunit_19)
    close (iunit_22)
    close (iunit_23)
  end subroutine run_embedded_case

end program test_solver_certified
