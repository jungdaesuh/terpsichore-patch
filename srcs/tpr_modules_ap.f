! Copyright 2025 SPC-EPFL
! Modified 2026 in terpsichore-patch; changes listed in README_tags.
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

      module tpr_param
      use iso_c_binding, only: c_int
      use iso_fortran_env, only: int64, iostat_end
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,
     &                                         ieee_is_nan
      interface
        function tpr_fsync(file_descriptor) bind(C,name='fsync')
     &    result(sync_status)
          import c_int
          integer(c_int), value :: file_descriptor
          integer(c_int) :: sync_status
        end function tpr_fsync
      end interface
C
!      integer, parameter :: NI=100  !!119  !!256  !!84  !!108  !!160  !!144  !!192  !!72  !!96   !!128    !!!64 !!
!      integer, parameter :: NJ=173 !!541  !!331     !!421     !!
!      integer, parameter :: NK=85  !!541 !!84  !!313  !!423    !!
!      integer, parameter :: NJK=NJ*NK
!      integer, parameter :: MLMNV=313  !!218  !!213  !!196        !!98
!      integer, parameter :: MLMNS=349   !!382      !!294      !!76         !!140
!      integer, parameter :: IVAC=25   !!30 !!64  !!21  !!27  !!40 !!36  !!48 !!18  !!24  !!32   !!16 !!42  !!0
!      integer, parameter :: MLMNB=438   !!433   !!264   !!459   !!
!      integer, parameter :: NVI=NI+IVAC
!      integer, parameter :: LSSL=2535  !!4446        !!1365
!      integer, parameter :: LSSD=1062 !!2705  !!2905     !!646
!      integer, parameter :: MMAXDF=230
!      integer, parameter :: NMAXDF=42
!      integer, parameter :: MD=MLMNS
!      integer, parameter :: MDY=MLMNS
!      integer, parameter :: ND=NVI
!      integer, parameter :: ND1=ND+1
!      integer, parameter :: NA=(MD+MDY)*ND+MD
C     Grid and mode-table dimensions.  NJ, NK, IVAC, LSSL, LSSD, MMAXDF
C     and NMAXDF reach EQINVM from one of two places: the deck's
C     dimension record, or an embedding host that assigns them before it
C     calls EQINVM (stellopt_kink.f90:71-80,154-164).  They start at zero
C     so that "nobody supplied it" is a state EQINVM can detect and
C     reject when the deck carries no record; IVAC is exempt from that
C     test because IVAC=0 legitimately selects the fixed-boundary path.
      integer :: NI = 0, IVAC = 0, NVI = 0, NJ = 0, NK = 0, NJK = 0,
     &           LSSL = 0, LSSD = 0, MMAXDF = 0, NMAXDF = 0,
     &           MD = 0, MDY = 0, ND = 0, ND1 = 0, NA = 0
C     Equilibrium input/callers allow M=0:LFRZ_EQ_MMAX (100); stability
C     input/callers use M=0:LFRZ_STAB_MMAX (55).  Shared LFRZ_MMAX covers
C     both extents while 37-column legacy decks keep their old width.
      integer, parameter :: LFRZ_EQ_MMAX = 100
      integer, parameter :: LFRZ_STAB_MMAX = 55
      integer, parameter :: LFRZ_MMAX =
     &                      MAX(LFRZ_EQ_MMAX,LFRZ_STAB_MMAX)
C     Opt-in radial derivative modes (TERPS_RADIAL_DERIV):
C       v1_sqrt_s   : 3-pt parity-Lagrange metric derivative + SIGBS(:,1)
C       parity_half : unified parity-factorized INTEXT/LAMCAL/METRIC/PVI
C     Both are rejected on INSOL=1 (linear r/a).
      logical :: lradial_v1_sqrt_s = .false.
      logical :: lradial_parity_half = .false.
C     Equilibrium reconstruction gate (TERPS_EQ_GATE=strict) and
C     standalone fort.18 checker state.
      logical :: leq_gate_strict = .false.
      logical :: leq_check_only = .false.
      integer :: insol_eq = 0
      character(len=16) :: eq_check_status = 'UNSET'
      real :: eq_check_min_vp = 0.0
      real :: eq_check_max_vp = 0.0
      real :: eq_check_pp1 = 0.0
      real :: eq_check_pvpi1 = 0.0
      real :: eq_check_equi1 = 0.0
C     Opt-in publication residual gate override (TERPS_RELGATE=<val>):
C     positive finite value replaces SQRT(EPSPAM) in EIGRESID/EIGRESID_SYM
C     without altering EPSPAM iteration stopping.  0.0 means default.
      real :: relgate_override = 0.0
C     Opt-in wall-angle map (TERPS_WALL_ANGLE): 'default'/'boozer' keep
C     the legacy Boozer angle pol(jk); 'pvi_geom' evaluates the wall at
C     the PVI's own ellipticity-scaled geometric poloidal angle.
      logical :: lwall_angle_pvi_geom = .false.
C
!     Added by S. Lazerson for STELLOPT
C     Record lengths are retained only to verify standalone delivery;
C     embedded hosts keep their units open and their positions untouched.
      integer(int64) :: output_record_lengths(7)
      integer :: output_record_count = 0
      logical :: lrun_error = .false.
      logical :: lscreen_trp = .true.
      integer :: iunit_in = 5
      integer :: iunit_16 = 16
      integer :: iunit_17 = 17
      integer :: iunit_eq = 18
      integer :: iunit_19 = 19
      integer :: iunit_22 = 22
      integer :: iunit_23 = 23
C
C     Sentinel the result globals below carry until a run computes them.
C     It is STELLOPT's bigno, declared in
C     LIBSTELL/Sources/STELLOPT/stellopt_globals.f90:22 as
C     "REAL(rprec), PARAMETER :: bigno = 1.0E+10" and re-exported through
C     stellopt_runtime; stellopt_kink.f90 assigns exactly that value to
C     wp_kink/wk_kink/omega_kink/growth_kink when a case is rejected.
      real, parameter :: tpr_result_unset = 1.0E+10
C
C     MTASKS_AP publishes these only after ENERGY and PARVEC succeed.
C     Embedding hosts recognize rejected cases by the unset values.
      real :: wp_global     = tpr_result_unset
      real :: wk_global     = tpr_result_unset
      real :: omega_global  = tpr_result_unset
      real :: growth_global = tpr_result_unset
C
C     Host-assigned mode-count bounds (stellopt_kink.f90:74,75,157).
C     Declared so the host can set them; this tree derives LMNV, LMNB
C     and LMNS from the deck in EQINVM and STABIN and never reads these.
      integer :: MLMNV, MLMNB, MLMNS

      contains

      subroutine tpr_allocation_failure(allocation_name,
     &                                  allocation_status)
        implicit none
        character(len=*), intent(in) :: allocation_name
        integer, intent(in) :: allocation_status

        write (iunit_16,1000) trim(allocation_name), allocation_status
        if (lscreen_trp) write (6,1000) trim(allocation_name),
     &                                  allocation_status
 1000   format ('TERPSICHORE ALLOCATE FAILED: ',a,' STAT=',i8)
        error stop 'TERPSICHORE allocation failure'
      end subroutine tpr_allocation_failure

C     Report a rejected input value without terminating the process.  An
C     embedding host (STELLOPT) checks lrun_error after MTASKB and must
C     be able to recover; the standalone driver terminates in MATERP.
      subroutine tpr_input_error(message)
        implicit none
        character(len=*), intent(in) :: message

        write (iunit_16,1010) trim(message)
        if (lscreen_trp) write (6,1010) trim(message)
 1010   format ('TERPSICHORE INPUT ERROR: ',a)
        lrun_error = .true.
      end subroutine tpr_input_error

C     At most the leading two modes in each direction are printed.
      subroutine tpr_print_matrix(matrix,surface,index_format)
        implicit none
        real, intent(in) :: matrix(:,:)
        integer, intent(in) :: surface
        character(*), intent(in) :: index_format

        if (min(size(matrix,1),size(matrix,2)) == 1) then
          write (iunit_16,'(1x,1pe14.6,'//index_format//')')
     &      matrix(1,1),surface
        else
          write (iunit_16,'(1x,1p4e14.6,'//index_format//')')
     &      matrix(1,1),matrix(1,2),matrix(2,1),matrix(2,2),surface
        end if
      end subroutine tpr_print_matrix

C     True for a deck line that carries no input data.  TERPSICHORE decks
C     separate their records with fixed-form comment lines (a marker in
C     column 1) and blank lines, and every data line in the header block
C     and the mode tables starts with a digit or a sign once the leading
C     blanks are stripped.  EQINVM uses this to tell an optional record
C     apart from the comment banner that would follow it.
      logical function tpr_deck_comment(deck_line)
        implicit none
        character(len=*), intent(in) :: deck_line
        character(len=1) :: marker

        marker = adjustl(deck_line)
        tpr_deck_comment = marker .eq. ' ' .or. marker .eq. 'C' .or.
     &                     marker .eq. 'c' .or. marker .eq. '!' .or.
     &                     marker .eq. '*' .or. marker .eq. '#'
      end function tpr_deck_comment

C     Form mode-index products in solver precision.  Multiplying two
C     default INTEGER values first can overflow before Fortran converts
C     the result for a REAL matrix expression.
      pure real function tpr_mode_product(left_mode,right_mode)
        implicit none
        integer, intent(in) :: left_mode,right_mode

        tpr_mode_product = REAL(left_mode)*REAL(right_mode)
      end function tpr_mode_product

C     Check each record before later I/O can clear a runtime write error.
C     Embedded callers receive failure status and unset scientific results.
      logical function tpr_output_ok(write_status,record_length)
        implicit none
        integer, intent(in) :: write_status
        integer(int64), intent(in), optional :: record_length
        tpr_output_ok = write_status.eq.0
        if (tpr_output_ok .and. present(record_length)) then
          if (output_record_count.eq.size(output_record_lengths)) then
            tpr_output_ok = .false.
          else
            output_record_count = output_record_count+1
            output_record_lengths(output_record_count) = record_length
          end if
        end if
        if (tpr_output_ok) return
        lrun_error = .true.
        wp_global = tpr_result_unset
        wk_global = tpr_result_unset
        omega_global = tpr_result_unset
        growth_global = tpr_result_unset
        if (lscreen_trp) write (6,*)
     &    'TERPSICHORE ERROR: output write failed'
      end function tpr_output_ok
C
C     Called at the same per-run boundary as the public result reset.
      subroutine tpr_reset_output_records
        implicit none
        output_record_count = 0
      end subroutine tpr_reset_output_records
C
C     Independently read the required payload of every record and require
C     EOF immediately afterwards.  This catches lost bytes even when the
C     runtime reports successful WRITE/FLUSH/fsync/CLOSE.  Native unformatted
C     reads preserve the compiler's record-marker and subrecord conventions.
      subroutine tpr_verify_output_records(output_name,output_failed)
        implicit none
        character(len=*), intent(in) :: output_name
        logical, intent(inout) :: output_failed
        character, allocatable :: payload(:)
        character :: extra_byte
        integer :: check_unit,io_status,record,close_status
        integer(int64) :: file_bytes,physical_position
        if (output_record_count.eq.0) return
        open(newunit=check_unit,file=trim(output_name),status='old',
     &    form='unformatted',action='read',iostat=io_status)
        if (io_status.ne.0) then
          output_failed = .true.
          return
        end if
        inquire(unit=check_unit,size=file_bytes)
        allocate(payload(maxval(
     &    output_record_lengths(1:output_record_count))))
        do record=1,output_record_count
          read(check_unit,iostat=io_status)
     &      payload(1:output_record_lengths(record))
          if (io_status.ne.0) exit
C         GNU sequential reads may seek across an absent trailing marker;
C         their physical position must still lie inside the actual file.
          call ftell(check_unit,physical_position)
          if (physical_position.lt.0 .or.
     &        physical_position.gt.file_bytes) then
            io_status = 1
            exit
          end if
        end do
        if (io_status.eq.0) then
          read(check_unit,iostat=io_status) extra_byte
          if (io_status.ne.iostat_end) output_failed = .true.
        else
          output_failed = .true.
        end if
        close(check_unit,iostat=close_status)
        if (close_status.ne.0) output_failed = .true.
      end subroutine tpr_verify_output_records
C
C     Flush and close the standalone program's output units explicitly.
C     Embedding hosts own their reassigned units and do not call this routine.
      subroutine tpr_close_standalone_outputs
        implicit none
        logical :: output_failed

        output_failed = .false.
        call tpr_flush_close(iunit_16,output_failed)
        call tpr_flush_close(iunit_17,output_failed)
        call tpr_flush_close(iunit_19,output_failed)
        call tpr_flush_close(iunit_22,output_failed)
        call tpr_flush_close(iunit_23,output_failed)
        if (output_failed) then
          write (6,1020)
 1020     format ('TERPSICHORE ERROR: output writeback failed')
          error stop 'TERPSICHORE output writeback failed'
        end if
      end subroutine tpr_close_standalone_outputs

      subroutine tpr_flush_close(output_unit,output_failed)
        implicit none
        integer, intent(in) :: output_unit
        logical, intent(inout) :: output_failed
        integer :: close_status,flush_status,inquiry_status
        character(len=4096) :: output_name
        integer(int64) :: expected_bytes,actual_bytes
        integer(c_int) :: sync_status
        logical :: unit_open

        inquire (unit=output_unit,opened=unit_open)
        if (.not.unit_open) return
        inquire(unit=output_unit,name=output_name,iostat=inquiry_status)
        if (inquiry_status.ne.0) output_failed = .true.
C       FTELL includes buffered bytes and native record delimiters.  A
C       separate post-close size inquiry detects lost ordinary-file bytes
C       even when the runtime forgets a previous write error.
        call ftell(output_unit,expected_bytes)
        if (expected_bytes.lt.0) output_failed = .true.
        flush (output_unit,iostat=flush_status)
        sync_status = tpr_fsync(fnum(output_unit))
        close (output_unit,iostat=close_status)
        if (flush_status.ne.0 .or. sync_status.ne.0 .or.
     &      close_status.ne.0) output_failed = .true.
        inquire(file=trim(output_name),size=actual_bytes,
     &    iostat=inquiry_status)
        if (inquiry_status.ne.0 .or. actual_bytes.ne.expected_bytes)
     &    output_failed = .true.
        if (output_unit.eq.iunit_23 .and. .not.output_failed)
     &    call tpr_verify_output_records(output_name,output_failed)
      end subroutine tpr_flush_close

C     Parse TERPS_RADIAL_DERIV and TERPS_EQ_GATE into module flags.
C     Shared by EQINVM and standalone tpr_eq_check.x; fails closed via
C     tpr_input_error on any unrecognized or truncated value.
      subroutine tpr_parse_eq_env(write_unit16)
        implicit none
        logical, intent(in) :: write_unit16
        character(len=32) :: radopt, eqopt
        integer :: radlen, radstat, eqlen, eqstat

        lradial_v1_sqrt_s = .false.
        lradial_parity_half = .false.
        leq_gate_strict = .false.
        radopt = ' '
        radlen = 0
        radstat = 0
        call get_environment_variable('TERPS_RADIAL_DERIV', radopt,
     &                                length=radlen, status=radstat)
        if (radstat .eq. -1 .or. radstat .gt. 1) then
          if (write_unit16) write (iunit_16,*)
     &      'TERPSICHORE INPUT ERROR: invalid TERPS_RADIAL_DERIV value'
          if (lscreen_trp) write (6,*)
     &      'TERPSICHORE INPUT ERROR: invalid TERPS_RADIAL_DERIV value'
          call tpr_input_error('invalid TERPS_RADIAL_DERIV value')
          return
        else if (radstat .eq. 0 .and. radlen .gt. 0) then
          if (trim(radopt) .eq. 'default' .or.
     &        trim(radopt) .eq. 'legacy_s') then
            lradial_v1_sqrt_s = .false.
            lradial_parity_half = .false.
          else if (trim(radopt) .eq. 'v1_sqrt_s') then
            lradial_v1_sqrt_s = .true.
            lradial_parity_half = .false.
          else if (trim(radopt) .eq. 'parity_half') then
            lradial_v1_sqrt_s = .false.
            lradial_parity_half = .true.
          else
            if (write_unit16) write (iunit_16,*)
     &        'TERPSICHORE INPUT ERROR: invalid TERPS_RADIAL_DERIV=',
     &        trim(radopt)
            if (lscreen_trp) write (6,*)
     &        'TERPSICHORE INPUT ERROR: invalid TERPS_RADIAL_DERIV=',
     &        trim(radopt)
            call tpr_input_error('invalid TERPS_RADIAL_DERIV value')
            return
          end if
        end if

        eqopt = ' '
        eqlen = 0
        eqstat = 0
        call get_environment_variable('TERPS_EQ_GATE', eqopt,
     &                                length=eqlen, status=eqstat)
        if (eqstat .eq. -1 .or. eqstat .gt. 1) then
          if (write_unit16) write (iunit_16,*)
     &      'TERPSICHORE INPUT ERROR: invalid TERPS_EQ_GATE value'
          if (lscreen_trp) write (6,*)
     &      'TERPSICHORE INPUT ERROR: invalid TERPS_EQ_GATE value'
          call tpr_input_error('invalid TERPS_EQ_GATE value')
          return
        else if (eqstat .eq. 0 .and. eqlen .gt. 0) then
          if (trim(eqopt) .eq. 'default' .or.
     &        trim(eqopt) .eq. 'warn') then
            leq_gate_strict = .false.
          else if (trim(eqopt) .eq. 'strict') then
            leq_gate_strict = .true.
          else
            if (write_unit16) write (iunit_16,*)
     &        'TERPSICHORE INPUT ERROR: invalid TERPS_EQ_GATE=',
     &        trim(eqopt)
            if (lscreen_trp) write (6,*)
     &        'TERPSICHORE INPUT ERROR: invalid TERPS_EQ_GATE=',
     &        trim(eqopt)
            call tpr_input_error('invalid TERPS_EQ_GATE value')
            return
          end if
        end if
      end subroutine tpr_parse_eq_env

C     Validate radial-derivative compatibility with INSOL and emit
C     TERPSICHORE COMPAT lines once per run.
      subroutine tpr_check_emit_eq_compat(insol_val)
        implicit none
        integer, intent(in) :: insol_val

        if (lradial_v1_sqrt_s .and. insol_val .eq. 1) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: ',
     &         'TERPS_RADIAL_DERIV=v1_sqrt_s incompatible with INSOL=1'
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &         'TERPS_RADIAL_DERIV=v1_sqrt_s incompatible with INSOL=1'
          call tpr_input_error(
     &         'incompatible radial derivative mode for INSOL=1')
          return
        end if
        if (lradial_parity_half .and. insol_val .eq. 1) then
          write (iunit_16,*) 'TERPSICHORE INPUT ERROR: ',
     &      'TERPS_RADIAL_DERIV=parity_half incompatible with INSOL=1'
          if (lscreen_trp) write (6,*) 'TERPSICHORE INPUT ERROR: ',
     &      'TERPS_RADIAL_DERIV=parity_half incompatible with INSOL=1'
          call tpr_input_error(
     &         'incompatible radial derivative mode for INSOL=1')
          return
        end if
        if (lradial_v1_sqrt_s) then
          write (iunit_16,*) 'TERPSICHORE COMPAT: ',
     &         'TERPS_RADIAL_DERIV=v1_sqrt_s active'
          if (lscreen_trp) write (6,*) 'TERPSICHORE COMPAT: ',
     &         'TERPS_RADIAL_DERIV=v1_sqrt_s active'
        else if (lradial_parity_half) then
          write (iunit_16,1040)
          if (lscreen_trp) write (6,1040)
        end if
        if (leq_gate_strict) then
          write (iunit_16,1041)
          if (lscreen_trp) write (6,1041)
        end if
 1040   format (' TERPSICHORE COMPAT: ',
     &          'TERPS_RADIAL_DERIV=parity_half active')
 1041   format (' TERPSICHORE COMPAT: TERPS_EQ_GATE=strict active')
      end subroutine tpr_check_emit_eq_compat

C     Format a scientific scalar without whitespace or exponent drop.
      subroutine tpr_format_sci(val, out_str)
        implicit none
        real, intent(in) :: val
        character(len=*), intent(out) :: out_str
        character(len=32) :: buf
        real :: aval

        if (.not. ieee_is_finite(val)) then
          if (ieee_is_nan(val)) then
            out_str = 'NaN'
          else if (val .gt. 0.0) then
            out_str = 'Inf'
          else
            out_str = '-Inf'
          end if
          return
        end if
        aval = abs(val)
        if (val .eq. 0.0 .or.
     &      (aval .ge. 1.0e-98 .and. aval .lt. 1.0e+99)) then
          write (buf, '(es14.6)') val
        else
          write (buf, '(es15.6e3)') val
        end if
        out_str = adjustl(buf)
      end subroutine tpr_format_sci

      end module tpr_param
C
C
C.. ALLOCATE BLOCKS ..
C
      module AUXSTA
      use tpr_param
C
C... FORMERLY Variables in Common Block /AUXSTA/ ...
!      real, allocatable ::
!     &     A0(:),A1(:),A2(:),A3(:),A4(:),A5(:),A6(:),A7(:)
      real, allocatable ::
     &     C0(:,:,:),C1(:,:,:),C2(:,:,:),
     &     C3(:,:,:),C4(:,:,:),C5(:,:,:),
     &     C6(:,:,:),C7(:,:,:),C8(:,:,:),
     &     C9(:,:,:),C10(:,:,:),C11(:,:,:)
      end module AUXSTA
C
      module BDERIV
      use tpr_param
C
C... FORMERLY Variables in Common Block /BDERIV/ ...
      real , allocatable :: BT(:,:),BP(:,:),BSQ(:,:),SIGBS(:,:)
      end module BDERIV
C
      module BOOFOU
      use tpr_param
C
C... In/Out Status of Common:
C     For FR to FZ: Maybe Read, Maybe Written
C     For FPHV: Not Read, Not Written
C     For FRI to FZI: Maybe Read, Not Written
C     For FPHVI to FPARK: Not Read, Not Written
C     For FVGAM to fvq: Not Read, Not Written
C
C... FORMERLY Variables in Common Block /BOOFOU/ ...
      real , allocatable ::
     &     FR(:,:),FZ(:,:),FPHV(:,:),FRI(:,:),
     &     FZI(:,:),FPHVI(:,:),FPHVT(:,:),
     &     FPHVP(:,:),fbsq(:,:),FBJAC(:,:),
     &     FSIGMB(:,:),FTAUB(:,:),FGPARP(:,:),
     &     FGPERP(:,:),FSIGBS(:,:),FPARJP(:,:),FPARK(:,:),
     &     FVGAM(:)  ,FVALF(:)  ,FVB(:)    ,fvq(:)
      end module BOOFOU
C
      module BOOMET
      use tpr_param
C
C... FORMERLY Variables in Common Block /BOOMET/ ...
      real, allocatable ::
     &     BJAC(:,:),BJACS(:,:),GTTL(:,:),
     &     GTPL(:,:),GPPL(:,:),GSSL(:,:),
     &     GSTL(:,:),GSPL(:,:),GSsu(:,:)
      end module BOOMET
C
      module BOORSP
      use tpr_param
C
C... In/Out Status of Common:
C     For R to Z: Maybe Read, Maybe Written
C     For phv: Not Read, Not Written
C     For RI to phvi: Not Read, Maybe Written
C     For RT to PHVT: Not Read, Not Written
C
C... FORMERLY Variables in Common Block /BOORSP/ ...
      real, allocatable ::
     &      R(:,:),Z(:,:),phv(:,:),RI(:,:),
     &     ZI(:,:),phvi(:,:),RT(:,:),ZT(:,:),rs(:,:),
     &     RP(:,:),ZP(:,:),zs(:,:),RSq(:,:),vkernl(:),
     &     SIGMAB(:,:),TAUB(:,:),GPARP(:,:),GPERP(:,:),
     &     PPHOTJ(:,:),PARJP(:,:),PARKUR(:,:),PHVP(:),PHVT(:)
      end module BOORSP
C
      module COLAMN
      use tpr_param
C
C... In/Out Status of Common:
C     For AL to dnb: Maybe Read, Maybe Written
C
C... FORMERLY Variables in Common Block /COLAMN/ ...
      real, allocatable ::
     &     AL(:,:),gla(:,:),dna(:,:,:),
     &     dnb(:,:,:)
      end module COLAMN
C
      module COMERC
      use tpr_param
C
C
C... FORMERLY Variables in Common Block /COMERC/ ...
      real, allocatable :: BGRADG(:)
      end module COMERC
C
      module COTSKA
      use tpr_param
C
!
C... FORMERLY Variables in Common Block /COTSKA/ ...
      real, allocatable :: cna(:,:),cnb(:,:)
      end module COTSKA
C
      module EIGVEC
      use tpr_param
C
C
C... FORMERLY Variables in Common Block /EIGVEC/ ...
      real, allocatable :: XI(:,:),ETA(:,:),XIO(:,:),
     &                   ETAO(:,:),RMU(:,:),RMUO(:,:)
      end module EIGVEC
C
      module LAMBDA
      use tpr_param
C
C... In/Out Status of Common:
C     For VL to PGTPV: Maybe Read, Maybe Written
C
C... FORMERLY Variables in Common Block /LAMBDA/ ...
      real, allocatable ::
     &     VL(:,:),vlt(:),vlp(:),PSIVT(:),PSIVP(:),
     &     PGPPV(:),PGTTV(:),PGTPV(:)
      end module LAMBDA
C
      module MAPPIN
      use tpr_param
C
C
C... FORMERLY Variables in Common Block /MAPPIN/ ...
      real, allocatable ::
     &     VQ(:),sqgbsq(:),VALF(:),VGAM(:),THV(:),VALFT(:),
     &     VGAMT(:),VJTOBJ(:)
      end module MAPPIN
C
      module PHYSEQ
C
C
C... In/Out Status of Common:
C     For GAM: Not Read, Not Written
C     For NPER: Maybe Read, Not Written
C     For PI: Not Read, Not Written
C     For TPI: Maybe Read, Not Written
C     For EPS to qvac: Not Read, Not Written
C     For dsvac: Maybe Read, Not Written
C     For mms to mm: Not Read, Not Written
C     For nmin to nmax: Read, Not Written
C     For rplmin to dsta: Not Read, Not Written
C     For dth to dtdp: Maybe Read, Not Written
C     For nsta to djp: Not Read, Not Written
C
C... FORMERLY Variables in Common Block /PHYSEQ/ ...
      integer :: NPER,nprocs,mms,nsmin,nsmax,nowall,npwall,mm,nmin,nmax,
     &        nsta,igreen, MODELK, LMNB0
      real :: GAM,PI,TPI,EPS,EL,TPONP,parfac,pvac,qvac,dsvac,qn,awall,
     &     ewall,dwall,gwall,drwal,dzwal,rplmin,xplo,dsta,dth,dph,dtdp,
     &     omega2,alpha,djp,curfac, wct, walf
      end module PHYSEQ
C
      module RADFCT
      use tpr_param
C
C... In/Out Status of Common:
C     For AM: Not Read, Not Written
C     For PTH: Maybe Read, Not Written
C     For PVP to PVPI: Maybe Read, Maybe Written
C     For FPP to FTP: Maybe Read, Not Written
C     For PPI to AIOTA: Not Read, Not Written
C     For VVP: Maybe Read, Maybe Written
C     For f0 to ftppp: Not Read, Not Written
C     For WMAGV: Maybe Read, Maybe Written
C     For WMAG: Not Read, Not Written
C     For CIV to CJVP: Maybe Read, Maybe Written
C     For CI to VPP: Not Read, Not Written
C     For EQUIV: Maybe Read, Maybe Written
C     For EQUI: Not Read, Not Written
C     For PARPVI to PARPAV: Not Read, Maybe Written
C     For s: Maybe Read, Maybe Written
C
C... FORMERLY Variables in Common Block /RADFCT/ ...
      real, allocatable ::
     &     AM(:),PTH(:),PVP(:),PVPI(:),FPP(:),FTP(:),PPI(:),
     &     PP(:),FPPP(:),FTPP(:),AIOTA(:),VVP(:),f0(:),f1(:),
     &     f2(:),f3(:),fpppp(:),ftppp(:),WMAGV(:),WMAG(:),CIV(:),
     &     CJV(:),CIVP(:),CJVP(:),CI(:),CJ(:),CIP(:),CJP(:),
     &     CIPI(:),CJPI(:),ppp(:),glm(:,:),VP(:),VPP(:),
     &     EQUIV(:),EQUI(:),PARPVI(:),PARPAV(:),s(:)
      end module RADFCT
C
      module RECD2W
      use tpr_param
C
C
C... FORMERLY Variables in Common Block /RECD2W/ ...
      real, allocatable ::  WLK(:,:,:),WPSI(:)
      end module RECD2W
C
      module STAMAT
      use tpr_param
C
C
C... FORMERLY Variables in Common Block /STAMAT/ ...
      real, allocatable ::
     &     A(:,:,:),B(:,:,:),C(:,:,:),
     &     D(:,:,:),E(:,:,:),F(:,:,:),
     &     G(:,:,:),H(:,:,:),BA(:,:,:),
     &     BB(:,:,:),BC(:,:,:),
     &     BD(:,:,:),BE(:,:,:),BF(:,:,:),
     &     BG(:,:,:),BH(:,:,:),BL(:,:,:),
     &     BU(:,:,:)
      end module STAMAT
C
      module COPMAT
      use tpr_param
C
C... FORMERLY Variables in Common Block /copmat/ ...
      real, allocatable ::
     &     AI(:,:,:),BI(:,:,:),Cc(:,:,:),DI(:,:,:),
     &     EI(:,:,:),FI(:,:,:),GI(:,:,:),HI(:,:,:)
      end module COPMAT
C
      module TRIGGS
      use tpr_param
C
C... In/Out Status of Common:
C     For TCOS to TOR: Maybe Read, Maybe Written
C     For TSS: Not Read, Not Written
C     For TSC: Maybe Read, Maybe Written
C     For MX to LMNV: Maybe Read, Not Written
C     For LMNL: Read, Maybe Written
C     For LMNB: Read, Not Written
C     For MS to LMNS: Not Read, Not Written
C     For lfrz: Not Read, Maybe Written
C     For lfx: Not Read, Not Written
C     For lsx to nsx: Maybe Read, Not Written
C     For lss: Read, Not Written
C     For cospar to parity: Not Read, Not Written
C
C... FORMERLY Variables in Common Block /TRIGGS/ ...
      integer :: LMNV,LMNL,LMNB,LMNS,lss,mpinit
      real :: cospar,cospr2,parity
      integer, allocatable ::
     &        MX(:),NX(:),ML(:),NL(:),MB(:),
     &        NB(:),MS(:),NS(:),lfrz(:,:),
     &        lfx(:,:),lsx(:,:,:),msx(:),
     &        nsx(:)
      real, allocatable ::
     &     TCOS(:,:),TSIN(:,:),tsss(:,:),POL(:),
     &     TOR(:),TSS(:,:),TSC(:,:),QL(:)
      end module TRIGGS
C
      module VGREEN
      use tpr_param
C
C... FORMERLY Variables in Common Block /VGREEN/ ...
      integer, allocatable ::  nsw(:),nbw(:)
      real, allocatable ::  wvac(:,:),frg(:),fzg(:),fvg(:)
      end module VGREEN
C
      module VMCFOU
      use tpr_param
C
C... In/Out Status of Common:
C     For FRV to FZV: Maybe Read, Not Written
C     For FVL: Maybe Read, Maybe Written
C     For FVLI to FVJAC: Maybe Read, Not Written
C     For FSIGMV to FPERPV: Maybe Read, Not Written
C
C... FORMERLY Variables in Common Block /VMCFOU/ ...
      real, allocatable ::
     &     FRV(:,:)  ,FZV(:,:)  ,FVL(:,:),
     &     FVLI(:,:) ,FVJAC(:,:),FSIGMV(:,:),
     &     FTAUV(:,:),FPARPV(:,:),FPERPV(:,:)
      end module VMCFOU
C
      module VMCRSP
      use tpr_param
C
C... In/Out Status of Common:
C     For RV to RVQ: Maybe Read, Maybe Written
C     For RVQT: Not Read, Maybe Written
C     For GTTV to PERPV: Maybe Read, Maybe Written
C
C... FORMERLY Variables in Common Block /VMCRSP/ ...
      real, allocatable ::
     &      RV(:,:),ZV(:,:),RVT(:,:),ZVT(:,:),
     &     RVP(:,:),ZVP(:,:),RVQ(:,:),RVQT(:,:),
     &     GTTV(:,:),GTPV(:,:),GPPV(:,:),VJAC(:,:),
     &     VBT(:,:),VBP(:,:),VBSQ(:,:),SIGMAV(:,:),
     &     TAUV(:,:),PARPV(:,:),PERPV(:,:)
      end module VMCRSP
C
      module CWALLS
      use tpr_param
C
C... FORMERLY Variables in Common Block /cwalls/ ...
      real :: rmxwal,rinwal,rmxpvi,rinpvi
      real, allocatable ::
     &     rwall(:),rtwall(:),rpwall(:),zwall(:),ztwall(:),
     &     zpwall(:)
      end module CWALLS
C
      module STAXTR
      use tpr_param
C
C... FORMERLY Variables in Common Block /staxtr/ ...
      real, allocatable :: bBL(:,:,:),bBU(:,:,:)
      end module STAXTR
C
      module VACFUN
      use tpr_param
C
C... In/Out Status of Common:
C     For rpvi to zsppvi: Not Read, Maybe Written
C     For rvac: Not Read, Not Written
C
C... FORMERLY Variables in Common Block /vacfun/ ...
      real, allocatable ::
     &     rpvi(:),rppvi(:),rstpvi(:),vpvi(:),vppvi(:),
     &     vstpvi(:),zpvi(:),zppvi(:),zstpvi(:),rtpvi(:),
     &     rspvi(:),rsppvi(:),vtpvi(:),vspvi(:),vsppvi(:),
     &     ztpvi(:),zspvi(:),zsppvi(:),rvac(:)
      end module VACFUN
C
      module WALFOU
      use tpr_param
C
C... Variables in Common Block /walfou/ ...
      integer, allocatable ::  mwall(:),nwall(:)
      real, allocatable :: frwall(:),fzwall(:)
      end module WALFOU
!
      module PAPRPL
C
C... In/Out Status of Common:
C     For LLAMPR: Maybe Read, Not Written
C     For LVMTPR to LMESHP: Not Read, Not Written
C     For LMESHV: Maybe Read, Not Written
C     For LITERS to LPRESS: Not Read, Not Written
C
C... FORMERLY Variables in Common Block /PAPRPL/ ...
      integer LLAMPR,LVMTPR,LMETPR,LFOUPR,LLHSPR,LRHSPR,LEIGPR,LEFCPR,
     &        LXYZPR,LIOTPL,LDW2PL,LEFCPL,LCURRF,LMESHP,LMESHV,LITERS,
     &        LXYZPL,LEFPLS,LEQVPL,LPRESS
!      common /PAPRPL/ LLAMPR,LVMTPR,LMETPR,LFOUPR,LLHSPR,LRHSPR,
!     &                LEIGPR,LEFCPR,LXYZPR,LIOTPL,LDW2PL,LEFCPL,LCURRF,
!     &                LMESHP,LMESHV,LITERS,LXYZPL,LEFPLS,LEQVPL,LPRESS
      end module PAPRPL
!
      module COMPAM
!
C...  Variables in Common Block /COMPAM/ ...
      integer :: NEV,NITMAX,M,N,MY,NS2
      real :: AL0,EPSPAM
!      common /common_compam/ NEV,NITMAX,AL0,EPSPAM,M,N,MY,NS2
      end module COMPAM
C
      module AUXINT
C
C...  Variables in Common Block /auxint/ ...
      integer :: NEG,NEGEIG,NIT,NXCOMP,NYCOMP,NXPNEG,NYPNEG
!      common /common_auxint/ NEG,NEGEIG,NIT,NXCOMP,NYCOMP,NXPNEG,NYPNEG
      end module AUXINT
C
      module PAMMAT
      use tpr_param
C
C... Variables in Common Block /auxint/ ...
      integer, allocatable :: IPIV_D(:,:), IPIV_B(:,:)
      real, allocatable ::
     &     BT1(:,:)    ,BT2(:,:)   ,
     &     BTY1(:,:)   ,BTY2(:,:)  ,
     &     CTE1(:,:)   ,CTE2(:,:)  ,
     &     CTY1(:,:)   ,CTY2(:,:)  ,
     &     DIX(:,:)    ,DIY(:,:)   ,
     &     DT1(:)      ,DT2(:)     ,DTT1(:) ,
     &     DTT2(:)     ,DTTY1(:)   ,DTTY2(:),
     &     DTY1(:)     ,DTY2(:)    ,DX(:,:) ,
     &     DY(:,:)     ,RPM(:,:)   ,
     &     RY(:,:)     ,SC1(:)     ,
     &     SC2(:)      ,SCY1(:)    ,
     &     SCY2(:)     ,W(:)       ,
     &     XPIVOT(:)   ,YPIVOT(:)
!
      end module PAMMAT
