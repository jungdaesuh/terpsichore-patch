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
!     Embedding driver: repeated TERPSICHORE cases in ONE process, shaped
!     like STELLOPT's host loop (STELLOPTV2/Sources/General/
!     stellopt_kink.f90 on develop).
!
!     Per that file:
!       :71-80   the host sets NI, MMAXDF, NMAXDF, MLMNV, MLMNB, IVAC,
!                NVI, ND, ND1 and iunit_in once, before the case loop;
!       :154-164 it sets NJ, NK, NJK, MLMNS, LSSL, LSSD, MD, MDY, NA and
!                lscreen_trp per case, opens its own unit numbers, and
!                REWINDs the equilibrium unit it keeps open across cases;
!       :176-205 it calls TPRALLOC, EQINVM, VEQREC, MTASKB back to back
!                with NO error test between them, tests lrun_error once
!                after MTASKB (on failure: TPRDEALLOC and CYCLE), and
!                otherwise runs STABIN, MTASKA, MTASKS_AP, TPRDEALLOC and
!                reads wp/wk/omega/growth_global.
!     This driver also changes regularization and retries malformed,
!     truncated, empty-mode and singular inputs before solving again.
!
!     Two contracts are under test.  The lifecycle: without TPRDEALLOC
!     the second EQINVM dies on "TERPSICHORE ALLOCATE FAILED: EQINVM
!     LFRZ STAT=5014", libgfortran's already-allocated status.  The
!     result contract: a rejected case must leave all four globals at
!     tpr_result_unset (STELLOPT's bigno) so the host cannot mistake the
!     previous case's eigenpair for this one's.
!
!     Deck note: the "NJ NK IVAC LSSL LSSD MMAXDF NMAXDF" record is
!     optional.  The bundled deck carries it, so cases 1-3 have their
!     host assignments re-read from the deck; STELLOPT's shipped decks
!     (BENCHMARKS/STELLOPT_TEST/TERPSICHORE/terpsichore_input_00) do not,
!     so case 4 feeds a deck of that shape and the host's assignments are
!     the only source, and case 5 feeds the same deck with those
!     assignments cleared and requires EQINVM to reject it rather than
!     run on invented dimensions.  See README.
!
program test_inprocess_retry

   use tpr_param
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
                                          ieee_quiet_nan, ieee_positive_inf

   implicit none

   character(len=*), parameter :: good_deck = 'accepted.data'
   character(len=*), parameter :: bad_deck  = 'rejected.data'
!  The bundled deck with its dimension record removed, so that its header
!  layout is the one STELLOPT ships.
   character(len=*), parameter :: host_deck = 'stellopt_shaped.data'

!  The eigenpair the bundled deck publishes, and the tolerances the QAS3
!  oracle applies to these same four fields
!  (tests/QAS3_fx_cur_bench_n1/check_QAS3_fx_cur_bench_n1.py:69-70:
!  SIX_DIGIT_TOLERANCE = (2e-5, 1e-9) for WP and WK,
!  HIGH_PRECISION_TOLERANCE = (2e-7, 2e-10) for the eigenvalue and the
!  growth rate).
   real, parameter :: ref_wp     = -9.94991E-05
   real, parameter :: ref_wk     =  2.04284E+00
   real, parameter :: ref_omega  = -4.87061836E-05
   real, parameter :: ref_growth =  8.31507674E-03
   real, parameter :: six_rel = 2.0E-05, six_abs = 1.0E-09
   real, parameter :: high_rel = 2.0E-07, high_abs = 2.0E-10

   integer :: icase
   logical :: rejected, checkpoint_error
   character(len=32) :: oracle_probe
   character(len=32), parameter :: invalid_decks(*) = [character(len=32) :: &
      'truncated_header.data', 'malformed_header.data', &
      'truncated_parameters.data', 'truncated_stability.data', &
      'malformed_eigenvalue.data', 'accepted.data', &
      'accepted.data', 'accepted.data']
   integer :: invalid_case

!  These subprocess probes must fail before running a solver case.
   call get_command_argument(1, oracle_probe)
   if (trim(oracle_probe) == 'nan') then
      call require_close('nan probe', ieee_value(0.0, ieee_quiet_nan), &
                         0.0, high_rel, high_abs, 0)
      error stop 'NaN oracle probe was accepted'
   else if (trim(oracle_probe) == 'infinity') then
      call require_close('infinity probe', &
                         ieee_value(0.0, ieee_positive_inf), &
                         0.0, high_rel, high_abs, 0)
      error stop 'infinity oracle probe was accepted'
   end if

   call host_dimensions

!  The host opens the equilibrium once and REWINDs it per case.
   open (unit=iunit_eq, file='fort.18', status='old', action='read',    &
         form='formatted')

   do icase = 1, 5

!     Case 2 is rejected on the deck's own content (QONAX=0); case 5 is
!     rejected because neither the deck nor the host names the
!     dimensions.  Cases 1, 3 and 4 must publish the same eigenpair --
!     4 from the record-less deck, on the host's assignments alone.
      if (icase == 2 .or. icase == 5) then

         if (icase == 2) then
            call run_case(icase, bad_deck, .true., rejected)
         else
            call run_case(icase, host_deck, .false., rejected)
         end if
         if (.not. rejected) then
            write (6,'(a,i0,a)') ' EMBEDDING FAILURE: case ', icase,   &
               ' was accepted'
            error stop 'embedding rejection case was accepted'
         end if
         call require_sentinel(icase)
         write (6,'(a,i0,a)') ' EMBEDDING CASE ', icase,               &
            ' REJECTED AS EXPECTED'

      else

         if (icase == 4) then
            call run_case(icase, host_deck, .true., rejected)
         else
            call run_case(icase, good_deck, .true., rejected)
         end if
         if (rejected) then
            write (6,*) 'EMBEDDING FAILURE: good deck rejected, case', &
                        icase
            error stop 'embedding good case was rejected'
         end if
         call require_reference(icase)
         write (6,*) 'EMBEDDING CASE COMPLETED, CASE', icase

      end if

   end do

!  Change regularization in one image, then restore the original deck.
!  DATA-initialized djpboo used to retain 0.20 during the final 0.04 case.
   call run_case(6, 'high_regularization.data', .true., rejected)
   if (rejected) error stop 'high regularization case was rejected'
   call require_finite_results(6)
   call require_close('omega_global', omega_global, -4.07872555E-05, &
                      high_rel, high_abs, 6)
   call run_case(7, good_deck, .true., rejected)
   if (rejected) error stop 'restored regularization case was rejected'
   call require_reference(7)
   write (6,*) 'EMBEDDING REGULARIZATION 0.04/0.20/0.04 PASSED'

!  Exercise deck reads before allocation, during equilibrium setup and in
!  STABIN, plus all three equilibrium record groups. The process must
!  survive every failure and still solve the original case afterwards.
   do invalid_case = 1, size(invalid_decks)
      icase = invalid_case + 7
      if (invalid_case >= 6) then
         close (iunit_eq)
         select case (invalid_case)
         case (6)
            open (unit=iunit_eq, file='malformed_equilibrium.data', &
                  status='old', action='read')
         case (7)
            open (unit=iunit_eq, file='truncated_geometry.data', &
                  status='old', action='read')
         case (8)
            open (unit=iunit_eq, file='truncated_profiles.data', &
                  status='old', action='read')
         end select
      end if
      call run_case(icase, trim(invalid_decks(invalid_case)), .true., rejected)
      if (.not. rejected) error stop 'malformed/truncated input was accepted'
      call require_sentinel(icase)
      write (6,'(a,i0,a)') ' EMBEDDING CASE ', icase, ' REJECTED AS EXPECTED'
   end do
   close (iunit_eq)
   open (unit=iunit_eq, file='fort.18', status='old', action='read')
   call run_case(16, good_deck, .true., rejected)
   if (rejected) error stop 'valid case after input errors was rejected'
   call require_reference(16)
   write (6,*) 'EMBEDDING INPUT FAILURE RECOVERY PASSED'

!  A previous successful case must not supply modes to an empty table.
   call run_case(17, 'empty_stability.data', .true., rejected, checkpoint_error)
   if (checkpoint_error) error stop 'empty table rejected before STABIN'
   if (.not. rejected) error stop 'empty stability table was accepted'
   call require_sentinel(17)
   write (6,*) 'EMBEDDING CASE 17 REJECTED AS EXPECTED'
   call run_case(18, good_deck, .true., rejected)
   if (rejected) error stop 'valid case after empty table was rejected'
   call require_reference(18)
   close (iunit_eq)

!  A singular surface must be reported at the host's sole checkpoint.
   open (unit=iunit_eq, file='zero_sigma.data', status='old', action='read')
   call run_case(19, good_deck, .true., rejected, checkpoint_error)
   if (.not. checkpoint_error) error stop 'singular solve missed host checkpoint'
   call require_sentinel(19)
   write (6,*) 'EMBEDDING CASE 19 REJECTED AS EXPECTED'
   close (iunit_eq)
   open (unit=iunit_eq, file='fort.18', status='old', action='read')
   call run_case(20, good_deck, .true., rejected)
   if (rejected) error stop 'valid case after singular solve was rejected'
   call require_reference(20)

!  A failed STABIN that has already allocated MS, NS and QL must leave
!  them for TPRDEALLOC, publish nothing, and allow the next host retry.
   call run_case(21, 'undersized_stability.data', .true., rejected, &
                 checkpoint_error, .true.)
   if (checkpoint_error) error stop 'undersized table rejected before STABIN'
   if (.not. rejected) error stop 'undersized stability table was accepted'
   call require_sentinel(21)
   write (6,*) 'EMBEDDING CASE 21 REJECTED AS EXPECTED'
   call run_case(22, good_deck, .true., rejected)
   if (rejected) error stop 'valid case after undersized table was rejected'
   call require_reference(22)
   write (6,*) 'EMBEDDING CASE 22 COMPLETED'
   write (6,*) 'EMBEDDING PARTIAL STABIN RECOVERY PASSED'
   close (iunit_eq)

   write (6,*) 'EMBEDDING RETRY CONTRACT PASSED'

contains

!  stellopt_kink.f90:71-80 -- assigned once, before the case loop.
   subroutine host_dimensions

      NI     = 64
      MMAXDF = 230
      NMAXDF = 38
      MLMNV  = 94
      MLMNB  = 305
      IVAC   = 16
      NVI    = NI + IVAC
      ND     = NVI
      ND1    = ND + 1
      iunit_in = 25

!     Unit numbers deliberately away from their defaults: a write that
!     still names a literal unit would land in fort.16/17/19/22/23,
!     which the suite asserts are never created.
      iunit_16 = 61
      iunit_17 = 62
      iunit_19 = 63
      iunit_22 = 64
      iunit_23 = 65

   end subroutine host_dimensions

!  stellopt_kink.f90:154-164 -- assigned per case.
   subroutine per_case_dimensions

      NJ    = 91
      NK    = 73
      NJK   = NJ * NK
      MLMNS = 191
      LSSL  = 4920
      LSSD  = 1065
      MD    = MLMNS
      MDY   = MLMNS
      NA    = (MD+MDY)*ND + MD
      lscreen_trp = .true.

   end subroutine per_case_dimensions

!  The negative half of the optional-record contract: with no record in
!  the deck and nothing from the host, EQINVM has no dimensions at all
!  and must say so instead of inventing them.  IVAC is left alone
!  because IVAC=0 is a legal fixed-boundary setting, not an unset one.
   subroutine clear_host_dimensions

      NJ     = 0
      NK     = 0
      NJK    = 0
      LSSL   = 0
      LSSD   = 0
      MMAXDF = 0
      NMAXDF = 0

   end subroutine clear_host_dimensions

!  One host case, stellopt_kink.f90:154-205. Optionally record whether
!  the error was visible immediately after MTASKB, before stability work.
!  Optionally require a failed STABIN to leave MS/NS/QL allocated until
!  TPRDEALLOC releases them.
   subroutine run_case(icase, deck, supply_dimensions, case_rejected, &
                       error_after_mtaskb, partial_stabin_state)

      use triggs, only: lmns, ms, ns, ql

      integer,          intent(in)  :: icase
      character(len=*), intent(in)  :: deck
      logical,          intent(in)  :: supply_dimensions
      logical,          intent(out) :: case_rejected
      logical, optional, intent(out) :: error_after_mtaskb
      logical, optional, intent(in)  :: partial_stabin_state

      external :: TPRALLOC, EQINVM, VEQREC, MTASKB, STABIN, MTASKA
      external :: MTASKS_AP, TPRDEALLOC

      logical :: expect_partial_stabin

      call per_case_dimensions
      if (.not. supply_dimensions) call clear_host_dimensions

      expect_partial_stabin = .false.
      if (present(partial_stabin_state)) &
         expect_partial_stabin = partial_stabin_state

      rewind (iunit_eq)
      open (unit=iunit_in, file=deck, status='old', action='read')
      call open_case_unit(iunit_16, '16', icase, 'formatted')
      call open_case_unit(iunit_17, '17', icase, 'formatted')
      call open_case_unit(iunit_19, '19', icase, 'formatted')
      call open_case_unit(iunit_22, '22', icase, 'formatted')
      call open_case_unit(iunit_23, '23', icase, 'unformatted')

      call TPRALLOC
      call EQINVM
      call VEQREC
      call MTASKB

      if (present(error_after_mtaskb)) error_after_mtaskb = lrun_error
      if (lrun_error) then
         case_rejected = .true.
      else
         call STABIN
         if (expect_partial_stabin) then
            if (.not. lrun_error) &
               error stop 'partial STABIN case was accepted'
            if (.not. allocated(ms) .or. .not. allocated(ns) .or. &
                .not. allocated(ql)) &
               error stop 'failed STABIN did not leave MS/NS/QL allocated'
            if (size(ms) /= mlmns .or. size(ns) /= mlmns .or. &
                size(ql) /= mlmns) &
               error stop 'partial STABIN arrays have wrong extent'
            write (6,'(a,i0)') &
               'EMBEDDING PARTIAL STABIN ARRAYS LIVE CASE ', icase
         end if
!        Even when LMNS is recounted correctly, the storage allocated
!        before the recount must not include a previous case's modes.
         if (.not. lrun_error) then
            if (.not. allocated(ms) .or. .not. allocated(ns)) &
               error stop 'STABIN did not allocate the mode arrays'
            if (lmns /= mlmns .or. size(ms) /= mlmns .or. size(ns) /= mlmns) then
               write (6,*) 'EMBEDDING FAILURE: case, expected, LMNS, MS size, NS size', &
                            icase, mlmns, lmns, size(ms), size(ns)
               error stop 'wrong stability mode count or array extent'
            end if
         end if
         call MTASKA
         call MTASKS_AP
         case_rejected = lrun_error
      end if

      call TPRDEALLOC
      if (expect_partial_stabin) then
         if (allocated(ms) .or. allocated(ns) .or. allocated(ql)) &
            error stop 'TPRDEALLOC did not release partial STABIN arrays'
         write (6,'(a,i0)') &
            'EMBEDDING PARTIAL STABIN ARRAYS RELEASED CASE ', icase
      end if

      close (iunit_in)
      close (iunit_16)
      close (iunit_17)
      close (iunit_19)
      close (iunit_22)
      close (iunit_23)

   end subroutine run_case

   subroutine open_case_unit(unit_number, tag, icase, file_form)

      integer,          intent(in) :: unit_number, icase
      character(len=*), intent(in) :: tag, file_form

      character(len=32) :: file_name

      write (file_name,'(a,a,a,i0)') 'embed_', tag, '.case', icase
      open (unit=unit_number, file=file_name, status='replace',         &
            form=file_form)

   end subroutine open_case_unit

!  A completed case must publish the bundled deck's eigenpair.
   subroutine require_finite_results(icase)

      integer, intent(in) :: icase

      if (.not. all(ieee_is_finite([wp_global, wk_global, omega_global, &
                                    growth_global]))) then
         write (6,*) 'EMBEDDING FAILURE: nonfinite result, case', icase
         error stop 'published result is not finite'
      end if

   end subroutine require_finite_results

   subroutine require_reference(icase)

      integer, intent(in) :: icase

      call require_close('wp_global', wp_global, ref_wp,               &
                         six_rel, six_abs, icase)
      call require_close('wk_global', wk_global, ref_wk,               &
                         six_rel, six_abs, icase)
      call require_close('omega_global', omega_global, ref_omega,      &
                         high_rel, high_abs, icase)
      call require_close('growth_global', growth_global, ref_growth,   &
                         high_rel, high_abs, icase)

   end subroutine require_reference

!  A rejected case must publish nothing.
   subroutine require_sentinel(icase)

      integer, intent(in) :: icase

      call require_unset('wp_global', wp_global, icase)
      call require_unset('wk_global', wk_global, icase)
      call require_unset('omega_global', omega_global, icase)
      call require_unset('growth_global', growth_global, icase)

   end subroutine require_sentinel

   subroutine require_unset(name, actual, icase)

      character(len=*), intent(in) :: name
      real,             intent(in) :: actual
      integer,          intent(in) :: icase

      if (actual /= tpr_result_unset) then
         write (6,'(a,i0,a,a,a,1p1e16.8)')                             &
            ' EMBEDDING FAILURE: case ', icase, ' left ', name,        &
            ' off the sentinel: ', actual
         error stop 'rejected case published a result'
      end if
      write (6,'(a,a,a,i0)') ' EMBEDDING SENTINEL OK ', name,          &
                             ' CASE ', icase

   end subroutine require_unset

!  The oracle's rule: |a-e| <= max(abs_tol, rel_tol*max(|a|,|e|)).
   subroutine require_close(name, actual, expected, rel_tol, abs_tol,  &
                            icase)

      character(len=*), intent(in) :: name
      real,             intent(in) :: actual, expected, rel_tol, abs_tol
      integer,          intent(in) :: icase

      real :: tolerance

      if (.not. ieee_is_finite(actual)) then
         write (6,*) 'EMBEDDING FAILURE: nonfinite result ', name
         error stop 'published result is not finite'
      end if
      tolerance = max(abs_tol, rel_tol*max(abs(actual), abs(expected)))
      if (abs(actual-expected) > tolerance) then
         write (6,'(a,i0,a,a)') ' EMBEDDING FAILURE: case ', icase,    &
            ' published a wrong ', name
         write (6,'(a,1p1e16.8,a,1p1e16.8,a,1p1e16.8)')                &
            ' actual ', actual, ' expected ', expected,                &
            ' tolerance ', tolerance
         error stop 'published result is outside the oracle tolerance'
      end if
      write (6,'(a,a,a,i0,a,1p1e16.8)') ' EMBEDDING RESULT OK ', name, &
                                        ' CASE ', icase, ' = ', actual

   end subroutine require_close

end program test_inprocess_retry
