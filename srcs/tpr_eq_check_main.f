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
C
C     Standalone fort.18 equilibrium reconstruction & diagnostic tool:
C       tpr_eq_check.x [--mm <MM>] [--lpress <0|1>] [--lcurrf <0|1>]
C                      [--nmax <NMAX>] [--nj <NJ>] [--nk <NK>]
C                      [--nsurf <K>] [--deck <deck_path>] [--tsv]
C                      <fort18_path>
C
C     Evaluates VMEC->Boozer equilibrium reconstruction (VEQREC+MTASKB)
C     and emits the exact BOPHYS 'TERPSICHORE EQ CHECK:' receipt without
C     requiring a deck.data file or running MTASKA_ASSEMBLE / PAMERA.
C
      program TPR_EQ_CHECK
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use iso_fortran_env, only: error_unit, int64
      use tpr_param
      use physeq
      use radfct
      use triggs
      use paprpl
      use vmcfou
      use cwalls
      use walfou
      implicit none

      integer, parameter :: IP_997 = 997, IP_30 = 30, IP_999 = 999
      real, parameter :: ENM1_RECIP_TOL = 5.1E-6

      integer :: nargs, iarg, ios, u_eq, u_dk
      integer :: mm_cli, nmax_cli, nj_cli, nk_cli, nsurf_cli
      integer :: lpress_cli, lcurrf_cli
      logical :: has_mm, has_nmax, has_nj, has_nk, has_nsurf
      logical :: has_lpress, has_lcurrf, has_r00_edge
      logical :: has_deck, ltsv
      character(len=512) :: arg, val_str, fort18_path, deck_path
      character(len=24) :: rad_label, s_minvp, s_maxvp
      character(len=24) :: s_pp1, s_pvpi1, s_equi1
      character(len=1) :: tab_ch

      integer :: insol_dk, mms_dk, nsmin_dk, nsmax_dk, nprocs_dk
      integer :: ivac_dk, lssl_dk, lssd_dk, mmaxdf_dk, nmaxdf_dk
      integer :: nmin_dk, nmax_dk, mm_dk
      character(len=132) :: deckln
      character(len=256) :: lfrzln

      integer :: IFSQ, KPRES, MPNT, MPOL, MN0, NIT, NRHO, NTOR, NTOR0
      integer :: NPERIODS, NSI, NSIN, NRHO_EVAL, NI_FULL
      integer :: J, MN, L, M, N, MRZ, NRZ, idx_10
      integer :: LCX, mtbl, ntbl, lc, lr, mxdif, nxdif, max_m_eq
      integer :: max_n_eq, ierr, l_match
      real :: VOLI, ENM1, XM, XN, XRC, XZC, GMN
      real :: SMNC, TMNC, PBMNC, PPMNC, XNMODE, signz, DVDSJ, r00_edge
      real :: log_am

      integer(int64) :: fsize, ibyte, p1
      integer :: nlines_tot, nlines_geom, nlines_need, iline, lidx
      integer :: nslots_in, islot, j_surf, ios_geom, ios_forc
      character(len=256) :: line_buf, line_buf2
      character(len=1), allocatable :: fbuf(:)
      integer(int64), allocatable :: line_s(:), line_e(:)
      integer, allocatable :: slot_j(:), parse_err(:,:)
      real, allocatable :: AIOTAH(:), AMASS(:), PRES(:)
      real, allocatable :: PHIP1(:), VOL(:)
      integer, allocatable :: mrz_in(:,:), nrz_in(:,:)
      real, allocatable :: xm_in(:,:), xn_in(:,:)
      real, allocatable :: xrc_in(:,:), xzc_in(:,:), gmn_in(:,:)
      real, allocatable :: smn_in(:,:), tmn_in(:,:)
      real, allocatable :: pbm_in(:,:), ppm_in(:,:)

      external TPRALLOC, TPRDEALLOC, veqrec, mtaskb

      tab_ch = char(9)
      mm_cli = 64
      nmax_cli = 20
      nj_cli = 288
      nk_cli = 120
      nsurf_cli = 0
      lpress_cli = 0
      lcurrf_cli = 1
      has_mm = .false.
      has_nmax = .false.
      has_nj = .false.
      has_nk = .false.
      has_nsurf = .false.
      has_lpress = .false.
      has_lcurrf = .false.
      has_deck = .false.
      ltsv = .false.
      fort18_path = ' '
      deck_path = ' '

      nargs = command_argument_count()
      if (nargs .le. 0) then
        call print_usage(error_unit)
        error stop 'missing fort.18 path'
      end if

      iarg = 1
      do while (iarg .le. nargs)
        call get_command_argument(iarg, arg)
        if (trim(arg) .eq. '-h' .or. trim(arg) .eq. '--help') then
          call print_usage(6)
          stop
        else if (trim(arg) .eq. '--tsv') then
          ltsv = .true.
          iarg = iarg + 1
        else if (trim(arg) .eq. '--mm') then
          if (iarg + 1 .gt. nargs) call cli_err('missing --mm value')
          call get_command_argument(iarg + 1, val_str)
          call parse_int_strict(val_str, mm_cli, ios)
          if (ios .ne. 0 .or. mm_cli .lt. 0 .or.
     &        mm_cli .gt. LFRZ_EQ_MMAX) then
            call cli_err('invalid --mm (expected 0..100)')
          end if
          has_mm = .true.
          iarg = iarg + 2
        else if (trim(arg) .eq. '--nmax') then
          if (iarg + 1 .gt. nargs) call cli_err('missing --nmax value')
          call get_command_argument(iarg + 1, val_str)
          call parse_int_strict(val_str, nmax_cli, ios)
          if (ios .ne. 0 .or. nmax_cli .lt. 0 .or.
     &        nmax_cli .gt. 62) then
            call cli_err('invalid --nmax (expected 0..62)')
          end if
          has_nmax = .true.
          iarg = iarg + 2
        else if (trim(arg) .eq. '--nj') then
          if (iarg + 1 .gt. nargs) call cli_err('missing --nj value')
          call get_command_argument(iarg + 1, val_str)
          call parse_int_strict(val_str, nj_cli, ios)
          if (ios .ne. 0 .or. nj_cli .lt. 1 .or.
     &        nj_cli .gt. IP_999) then
            call cli_err('invalid --nj (expected 1..999)')
          end if
          has_nj = .true.
          iarg = iarg + 2
        else if (trim(arg) .eq. '--nk') then
          if (iarg + 1 .gt. nargs) call cli_err('missing --nk value')
          call get_command_argument(iarg + 1, val_str)
          call parse_int_strict(val_str, nk_cli, ios)
          if (ios .ne. 0 .or. nk_cli .lt. 1 .or.
     &        nk_cli .gt. IP_999) then
            call cli_err('invalid --nk (expected 1..999)')
          end if
          has_nk = .true.
          iarg = iarg + 2
        else if (trim(arg) .eq. '--nsurf') then
          if (iarg + 1 .gt. nargs) call cli_err('missing --nsurf value')
          call get_command_argument(iarg + 1, val_str)
          call parse_int_strict(val_str, nsurf_cli, ios)
          if (ios .ne. 0 .or. nsurf_cli .lt. 4 .or.
     &        nsurf_cli .gt. IP_997) then
            call cli_err('invalid --nsurf (expected 4..997)')
          end if
          has_nsurf = .true.
          iarg = iarg + 2
        else if (trim(arg) .eq. '--lpress') then
          if (iarg + 1 .gt. nargs) then
            call cli_err('missing --lpress value')
          end if
          call get_command_argument(iarg + 1, val_str)
          call parse_int_strict(val_str, lpress_cli, ios)
          if (ios .ne. 0 .or. (lpress_cli .ne. 0 .and.
     &        lpress_cli .ne. 1 .and. lpress_cli .ne. 2)) then
            call cli_err('invalid --lpress (expected 0, 1, or 2)')
          end if
          has_lpress = .true.
          iarg = iarg + 2
        else if (trim(arg) .eq. '--lcurrf') then
          if (iarg + 1 .gt. nargs) then
            call cli_err('missing --lcurrf value')
          end if
          call get_command_argument(iarg + 1, val_str)
          call parse_int_strict(val_str, lcurrf_cli, ios)
          if (ios .ne. 0 .or. (lcurrf_cli .ne. 0 .and.
     &        lcurrf_cli .ne. 1 .and. lcurrf_cli .ne. 2 .and.
     &        lcurrf_cli .ne. 9)) then
            call cli_err('invalid --lcurrf (expected 0, 1, 2, or 9)')
          end if
          has_lcurrf = .true.
          iarg = iarg + 2
        else if (trim(arg) .eq. '--deck') then
          if (iarg + 1 .gt. nargs) call cli_err('missing --deck path')
          call get_command_argument(iarg + 1, deck_path)
          has_deck = .true.
          iarg = iarg + 2
        else if (arg(1:1) .eq. '-') then
          call cli_err('unknown option: ' // trim(arg))
        else
          if (len_trim(fort18_path) .gt. 0) then
            call cli_err('unexpected extra positional argument')
          end if
          fort18_path = arg
          iarg = iarg + 1
        end if
      end do

      if (len_trim(fort18_path) .eq. 0) then
        call cli_err('missing <fort18_path>')
      end if

      open (newunit=iunit_16, status='scratch', form='formatted')
      open (newunit=iunit_17, status='scratch', form='formatted')
      call TPRALLOC
      lscreen_trp = .not. ltsv
      call tpr_parse_eq_env(.true.)
      if (lrun_error) call abort_eq_check(ltsv)
      insol_eq = 0
      leq_check_only = .true.

      PI = 4.0 * atan(1.0)
      TPI = 2.0 * PI
      alpha = 0.0
      djp = 1.0e-3
      curfac = 1.0
      rplmin = 1.0e-5
      LLAMPR = 0
      LVMTPR = 0
      LMETPR = 0
      LFOUPR = 0
      LCURRF = lcurrf_cli
      LPRESS = lpress_cli
      IVAC = 0

      open (newunit=u_eq, file=trim(fort18_path), status='old',
     &      access='stream', form='unformatted', action='read',
     &      iostat=ios)
      if (ios .ne. 0) then
        call tpr_input_error('cannot open fort.18: ' //
     &                       trim(fort18_path))
        call abort_eq_check(ltsv)
      end if
      inquire (unit=u_eq, size=fsize, iostat=ios)
      if (ios .ne. 0 .or. fsize .le. 0_int64) then
        close (u_eq)
        call tpr_input_error(
     &       'malformed or truncated equilibrium data (header)')
        call abort_eq_check(ltsv)
      end if
      allocate (fbuf(fsize), stat=ierr)
      if (ierr .ne. 0) call tpr_allocation_failure('EQCHK FBUF', ierr)
      read (u_eq, iostat=ios) fbuf
      close (u_eq)
      if (ios .ne. 0) then
        deallocate (fbuf)
        call tpr_input_error(
     &       'malformed or truncated equilibrium data (header)')
        call abort_eq_check(ltsv)
      end if

      nlines_tot = 0
      do ibyte = 1_int64, fsize
        if (fbuf(ibyte) .eq. char(10)) nlines_tot = nlines_tot + 1
      end do
      if (fbuf(fsize) .ne. char(10)) nlines_tot = nlines_tot + 1
      allocate (line_s(nlines_tot), line_e(nlines_tot), stat=ierr)
      if (ierr .ne. 0) call tpr_allocation_failure('EQCHK LINES', ierr)
      iline = 0
      p1 = 1_int64
      do ibyte = 1_int64, fsize
        if (fbuf(ibyte) .eq. char(10)) then
          iline = iline + 1
          line_s(iline) = p1
          if (ibyte .gt. p1 .and.
     &        fbuf(ibyte - 1_int64) .eq. char(13)) then
            line_e(iline) = ibyte - 2_int64
          else
            line_e(iline) = ibyte - 1_int64
          end if
          p1 = ibyte + 1_int64
        end if
      end do
      if (p1 .le. fsize) then
        iline = iline + 1
        line_s(iline) = p1
        if (fbuf(fsize) .eq. char(13)) then
          line_e(iline) = fsize - 1_int64
        else
          line_e(iline) = fsize
        end if
      end if

 40   format (1x,1pe22.12,1x,1p3e12.5,8i4,i1)
      call extract_line(fbuf, line_s(1), line_e(1), line_buf)
      if (index(line_buf, 'N') .gt. 0 .or.
     &    index(line_buf, 'n') .gt. 0) then
        ios = 1
      else
        read (line_buf, 40, iostat=ios)
     &       VOLI, GAM, ENM1, alpha, MPNT, NRHO, MPOL, NTOR, NTOR0,
     &       MN0, NIT, IFSQ, KPRES
      end if
      if (ios .ne. 0 .or. .not. ieee_is_finite(VOLI) .or.
     &    .not. ieee_is_finite(GAM) .or.
     &    .not. ieee_is_finite(ENM1) .or.
     &    .not. ieee_is_finite(alpha)) then
        deallocate (fbuf, line_s, line_e)
        call tpr_input_error(
     &       'malformed or truncated equilibrium data (header)')
        call abort_eq_check(ltsv)
      end if
      if (.not. (ENM1 .ge. 1.0/real(huge(NPERIODS)) .and.
     &           ENM1 .le. 1.0)) then
        deallocate (fbuf, line_s, line_e)
        call tpr_input_error('invalid equilibrium field period')
        call abort_eq_check(ltsv)
      end if
      if (NRHO .lt. 4 .or. NRHO .gt. IP_997) then
        deallocate (fbuf, line_s, line_e)
        call tpr_input_error('invalid equilibrium radial dimension')
        call abort_eq_check(ltsv)
      end if
      NPERIODS = nint(1.0 / ENM1)
      if (abs(ENM1*real(NPERIODS) - 1.0) .gt. ENM1_RECIP_TOL) then
        deallocate (fbuf, line_s, line_e)
        call tpr_input_error('nonreciprocal equilibrium field period')
        call abort_eq_check(ltsv)
      end if
      NPER = NPERIODS
      NI_FULL = NRHO - 1
      if (has_nsurf .and. nsurf_cli .lt. NI_FULL) then
        NSIN = nsurf_cli
        NRHO_EVAL = NSIN + 1
        nslots_in = NRHO_EVAL + 1
      else
        NSIN = NI_FULL
        NRHO_EVAL = NRHO
        nslots_in = NRHO_EVAL
      end if
      NSI = NSIN
      NI = NSI
      NVI = NI
      LMNV = MPNT
      if (LMNV .le. 0) then
        deallocate (fbuf, line_s, line_e)
        call tpr_input_error('invalid MPNT in equilibrium header')
        call abort_eq_check(ltsv)
      end if
      nlines_geom = 1 + 2 * MPNT * NRHO
      nlines_need = nlines_geom + NRHO
      if (nlines_tot .lt. nlines_geom) then
        deallocate (fbuf, line_s, line_e)
        call tpr_input_error(
     &       'malformed or truncated equilibrium data (geometry)')
        call abort_eq_check(ltsv)
      end if
      if (nlines_tot .lt. nlines_need) then
        deallocate (fbuf, line_s, line_e)
        call tpr_input_error(
     &       'malformed or truncated equilibrium data (profiles)')
        call abort_eq_check(ltsv)
      end if

      allocate (AIOTAH(NRHO), AMASS(NRHO), PRES(NRHO), PHIP1(NRHO),
     &          VOL(NRHO), stat=ierr)
      if (ierr .ne. 0) call tpr_allocation_failure('EQCHK PROF', ierr)
      allocate (slot_j(nslots_in), parse_err(2,nslots_in),
     &          mrz_in(MPNT,nslots_in), nrz_in(MPNT,nslots_in),
     &          xm_in(MPNT,nslots_in), xn_in(MPNT,nslots_in),
     &          xrc_in(MPNT,nslots_in), xzc_in(MPNT,nslots_in),
     &          gmn_in(MPNT,nslots_in), smn_in(MPNT,nslots_in),
     &          tmn_in(MPNT,nslots_in), pbm_in(MPNT,nslots_in),
     &          ppm_in(MPNT,nslots_in), stat=ierr)
      if (ierr .ne. 0) call tpr_allocation_failure('EQCHK RAW', ierr)
      do islot = 1, NRHO_EVAL
        slot_j(islot) = islot
      end do
      if (nslots_in .gt. NRHO_EVAL) slot_j(nslots_in) = NRHO
      parse_err = 0

      allocate (MX(LMNV), NX(LMNV), stat=ierr)
      if (ierr .ne. 0) call tpr_allocation_failure('EQCHK MXNX', ierr)
      LCX = 0
      max_m_eq = 0
      max_n_eq = 0
      idx_10 = 0
      signz = 1.0
      r00_edge = 0.0
      has_r00_edge = .false.

 52   format (1x,1p5e22.14)
 53   format (1x,1p4e22.14)
!$omp parallel do schedule(static)
!$omp& private(islot,j_surf,MN,lidx,line_buf,line_buf2,
!$omp&         ios_geom,ios_forc)
      do islot = 1, nslots_in
        j_surf = slot_j(islot)
        do MN = 1, MPNT
          lidx = 1 + 2 * ((j_surf - 1) * MPNT + (MN - 1)) + 1
          call extract_line(fbuf, line_s(lidx), line_e(lidx), line_buf)
          if (index(line_buf, 'N') .gt. 0 .or.
     &        index(line_buf, 'n') .gt. 0) then
            ios_geom = 1
          else
            read (line_buf, 52, iostat=ios_geom)
     &        xm_in(MN,islot), xn_in(MN,islot), xrc_in(MN,islot),
     &        xzc_in(MN,islot), gmn_in(MN,islot)
          end if
          if (ios_geom .ne. 0) then
            parse_err(1,islot) = 1
            exit
          end if
          call extract_line(fbuf, line_s(lidx+1), line_e(lidx+1),
     &                      line_buf2)
          if (index(line_buf2, 'N') .gt. 0 .or.
     &        index(line_buf2, 'n') .gt. 0) then
            ios_forc = 1
          else
            read (line_buf2, 53, iostat=ios_forc)
     &        smn_in(MN,islot), tmn_in(MN,islot), pbm_in(MN,islot),
     &        ppm_in(MN,islot)
          end if
          if (ios_forc .ne. 0) then
            parse_err(2,islot) = 1
            exit
          end if
        end do
      end do
!$omp end parallel do

      do islot = 1, nslots_in
        if (parse_err(1,islot) .ne. 0) then
          deallocate (fbuf, line_s, line_e)
          call tpr_input_error(
     &      'malformed or truncated equilibrium data (geometry)')
          call abort_eq_check(ltsv)
        end if
        if (parse_err(2,islot) .ne. 0) then
          deallocate (fbuf, line_s, line_e)
          call tpr_input_error(
     &      'malformed or truncated equilibrium data (forces)')
          call abort_eq_check(ltsv)
        end if
        j_surf = slot_j(islot)
        do MN = 1, MPNT
          XM = xm_in(MN,islot)
          XN = xn_in(MN,islot)
          XRC = xrc_in(MN,islot)
          XZC = xzc_in(MN,islot)
          GMN = gmn_in(MN,islot)
          SMNC = smn_in(MN,islot)
          TMNC = tmn_in(MN,islot)
          PBMNC = pbm_in(MN,islot)
          PPMNC = ppm_in(MN,islot)
          if (.not. (ieee_is_finite(XM) .and. ieee_is_finite(XN) .and.
     &        ieee_is_finite(XRC) .and. ieee_is_finite(XZC) .and.
     &        ieee_is_finite(GMN) .and. ieee_is_finite(SMNC) .and.
     &        ieee_is_finite(TMNC) .and. ieee_is_finite(PBMNC) .and.
     &        ieee_is_finite(PPMNC))) then
            deallocate (fbuf, line_s, line_e)
            call tpr_input_error(
     &        'non-finite equilibrium Fourier coefficient')
            call abort_eq_check(ltsv)
          end if
          if (.not. (XM .ge. 0.0 .and.
     &               XM .le. real(LFRZ_EQ_MMAX))) then
            deallocate (fbuf, line_s, line_e)
            call tpr_input_error('invalid equilibrium Fourier M mode')
            call abort_eq_check(ltsv)
          end if
          MRZ = nint(XM)
          if (XM .ne. real(MRZ)) then
            deallocate (fbuf, line_s, line_e)
            call tpr_input_error('nonintegral equilibrium Fourier M')
            call abort_eq_check(ltsv)
          end if
          if (abs(XN) .gt. real(IP_30 * NPER)) then
            deallocate (fbuf, line_s, line_e)
            call tpr_input_error('invalid equilibrium Fourier N mode')
            call abort_eq_check(ltsv)
          end if
          XNMODE = XN / real(NPER)
          if (.not. (XNMODE .ge. -real(IP_30) .and.
     &               XNMODE .le. real(IP_30))) then
            deallocate (fbuf, line_s, line_e)
            call tpr_input_error('invalid equilibrium Fourier N mode')
            call abort_eq_check(ltsv)
          end if
          NRZ = nint(XNMODE)
          if (XNMODE .ne. real(NRZ)) then
            deallocate (fbuf, line_s, line_e)
            call tpr_input_error('nonintegral equilibrium Fourier N')
            call abort_eq_check(ltsv)
          end if
          mrz_in(MN,islot) = MRZ
          nrz_in(MN,islot) = NRZ
          if (j_surf .eq. 2) then
            LCX = LCX + 1
            MX(LCX) = MRZ
            NX(LCX) = NRZ * NPER
            if (MRZ .eq. 1 .and. NRZ .eq. 0) idx_10 = LCX
          end if
          if (j_surf .eq. NRHO) then
            if (MRZ .eq. 0 .and. NRZ .eq. 0) then
              has_r00_edge = .true.
              r00_edge = XRC
            end if
            if (MRZ .eq. 1 .and. NRZ .eq. 0) then
              if (XZC .lt. 0.0) then
                signz = -1.0
              else if (XZC .gt. 0.0) then
                signz = 1.0
              end if
            end if
          end if
          if (MRZ .gt. max_m_eq) max_m_eq = MRZ
          if (abs(NRZ) .gt. max_n_eq) max_n_eq = abs(NRZ)
        end do
      end do

      if (.not. has_r00_edge .or. .not. ieee_is_finite(r00_edge) .or.
     &    r00_edge .le. 100.0 * tiny(1.0) .or.
     &    r00_edge .gt. 0.01 * huge(1.0)) then
        deallocate (fbuf, line_s, line_e)
        call tpr_input_error(
     &    'invalid or nonpositive edge R00 in equilibrium')
        call abort_eq_check(ltsv)
      end if

      do J = 1, NRHO
        lidx = nlines_geom + J
        call extract_line(fbuf, line_s(lidx), line_e(lidx), line_buf)
        if (index(line_buf, 'N') .gt. 0 .or.
     &      index(line_buf, 'n') .gt. 0) then
          ios = 1
        else
          read (line_buf, 52, iostat=ios)
     &      AIOTAH(J), AMASS(J), PRES(J), PHIP1(J), VOL(J)
        end if
        if (ios .ne. 0 .or. .not. ieee_is_finite(AIOTAH(J)) .or.
     &      .not. ieee_is_finite(AMASS(J)) .or.
     &      .not. ieee_is_finite(PRES(J)) .or.
     &      .not. ieee_is_finite(PHIP1(J)) .or.
     &      .not. ieee_is_finite(VOL(J)) .or.
     &      abs(VOL(J)) .gt. 1.0e140) then
          deallocate (fbuf, line_s, line_e)
          call tpr_input_error(
     &      'malformed or truncated equilibrium data (profiles)')
          call abort_eq_check(ltsv)
        end if
      end do
      deallocate (fbuf, line_s, line_e, slot_j, parse_err, xm_in, xn_in)

C     Determine Boozer table and grid parameters (from --deck or CLI).
      if (has_deck) then
        open (newunit=u_dk, file=trim(deck_path), status='old',
     &        form='formatted', action='read', iostat=ios)
        if (ios .ne. 0) then
          call tpr_input_error('cannot open deck: ' // trim(deck_path))
          call abort_eq_check(ltsv)
        end if
 1000   format (15x,a8,//)
 1008   format (5x,8i6,//)
 1023   format (a)
 1017   format (5x,5i6,2i7,/////)
        read (u_dk, 1000, iostat=ios) deckln
        if (ios .eq. 0) then
          read (u_dk, 1008, iostat=ios) mm_dk, nmin_dk, nmax_dk,
     &      mms_dk, nsmin_dk, nsmax_dk, nprocs_dk, insol_dk
        end if
        if (ios .ne. 0) then
          close (u_dk)
          call tpr_input_error('malformed deck header')
          call abort_eq_check(ltsv)
        end if
        if (insol_dk .ne. 0) then
          close (u_dk)
          if (insol_dk .eq. 1 .and.
     &        (lradial_v1_sqrt_s .or. lradial_parity_half)) then
            call tpr_check_emit_eq_compat(1)
          else
            call tpr_input_error(
     &        'tpr_eq_check requires a VMEC deck (INSOL must be 0)')
          end if
          call abort_eq_check(ltsv)
        end if
        if (mm_dk .lt. 0 .or. mm_dk .gt. LFRZ_EQ_MMAX .or.
     &      nmin_dk .gt. nmax_dk .or. abs(nmin_dk) .gt. IP_30 .or.
     &      abs(nmax_dk) .gt. IP_30) then
          close (u_dk)
          call tpr_input_error('invalid deck Boozer mode bounds')
          call abort_eq_check(ltsv)
        end if
        read (u_dk, 1023, iostat=ios) deckln
        if (ios .ne. 0) then
          close (u_dk)
          call tpr_input_error('truncated deck before Boozer table')
          call abort_eq_check(ltsv)
        end if
        if (.not. tpr_deck_comment(deckln)) then
          backspace (u_dk)
          read (u_dk, 1017, iostat=ios) NJ, NK, ivac_dk, lssl_dk,
     &      lssd_dk, mmaxdf_dk, nmaxdf_dk
          if (ios .ne. 0) then
            close (u_dk)
            call tpr_input_error('malformed deck dimension record')
            call abort_eq_check(ltsv)
          end if
        else
          do while (tpr_deck_comment(deckln))
            read (u_dk, 1023, iostat=ios) deckln
            if (ios .ne. 0) exit
          end do
          if (ios .eq. 0) backspace (u_dk)
          NJ = nj_cli
          NK = nk_cli
          mmaxdf_dk = 230
          nmaxdf_dk = 62
        end if
        MM = mm_dk
        NMIN = nmin_dk
        NMAX = nmax_dk
        MMAXDF = max(230, 2*MM, mmaxdf_dk)
        NMAXDF = max(62, 2*max(abs(NMIN),abs(NMAX)), nmaxdf_dk)
        allocate (lfrz(0:LFRZ_MMAX,-NMAXDF:NMAXDF), stat=ierr)
        if (ierr .ne. 0) call tpr_allocation_failure('EQCHK LFRZ', ierr)
        lfrz = 0
        do N = NMIN, NMAX
          read (u_dk, 1023, iostat=ios) lfrzln
          if (ios .ne. 0) then
            close (u_dk)
            call tpr_input_error('truncated deck Boozer table')
            call abort_eq_check(ltsv)
          end if
          if (mm_dk .le. 36 .and. len_trim(lfrzln) .le. 100) then
            if (len_trim(lfrzln) .lt. 5 + 2*(mm_dk + 1)) then
              close (u_dk)
              call tpr_input_error('truncated deck Boozer row')
              call abort_eq_check(ltsv)
            end if
            read (lfrzln, '(5x,37i2)', iostat=ios)
     &        (lfrz(M,N), M = 0, 36)
          else
            if (len_trim(lfrzln) .lt. 207) then
              close (u_dk)
              call tpr_input_error('truncated deck Boozer row')
              call abort_eq_check(ltsv)
            end if
            read (lfrzln, '(5x,101i2)', iostat=ios)
     &        (lfrz(M,N), M = 0, LFRZ_EQ_MMAX)
          end if
          if (ios .ne. 0) then
            close (u_dk)
            call tpr_input_error('malformed deck Boozer row')
            call abort_eq_check(ltsv)
          end if
        end do
 1006   format (//,4i12,//,4i12,//,4i12,//,4i12,//,4i12)
        read (u_dk, 1006, iostat=ios)
     &    LLAMPR, LVMTPR, LMETPR, LFOUPR, LLHSPR, LRHSPR, LEIGPR,
     &    LEFCPR, LXYZPR, LIOTPL, LDW2PL, LEFCPL, LCURRF, LMESHP,
     &    LMESHV, LITERS, LXYZPL, LEFPLS, LEQVPL, LPRESS
        close (u_dk)
        if (ios .ne. 0) then
          call tpr_input_error('malformed deck print/switch block')
          call abort_eq_check(ltsv)
        end if
        LLAMPR = 0
        LVMTPR = 0
        LMETPR = 0
        if (has_mm) MM = mm_cli
        if (has_nj) NJ = nj_cli
        if (has_nk) NK = nk_cli
        if (has_lpress) LPRESS = lpress_cli
        if (has_lcurrf) LCURRF = lcurrf_cli
        MMAXDF = max(MMAXDF, 2*MM)
        if (NJ .lt. 1 .or. NJ .gt. IP_999 .or.
     &      NK .lt. 1 .or. NK .gt. IP_999) then
          call tpr_input_error('invalid angular grid dimensions')
          call abort_eq_check(ltsv)
        end if
        if (LPRESS .ne. 0 .and. LPRESS .ne. 1 .and. LPRESS .ne. 2) then
          call tpr_input_error('invalid LPRESS in deck')
          call abort_eq_check(ltsv)
        end if
        if (LCURRF .ne. 0 .and. LCURRF .ne. 1 .and.
     &      LCURRF .ne. 2 .and. LCURRF .ne. 9) then
          call tpr_input_error('invalid LCURRF in deck')
          call abort_eq_check(ltsv)
        end if
      else
        MM = mm_cli
        if (.not. has_mm .and. max_m_eq .gt. MM) MM = max_m_eq
        if (has_nmax) then
          NMAX = nmax_cli
        else if (NTOR .eq. 0 .and. max_n_eq .eq. 0) then
          NMAX = 0
        else
          NMAX = max(20, max_n_eq)
        end if
        NMIN = -NMAX
        NJ = nj_cli
        if (has_nk) then
          NK = nk_cli
        else if (NMAX .eq. 0) then
          NK = 16
        else
          NK = 120
        end if
        MMAXDF = max(230, 2*MM)
        NMAXDF = max(62, 2*NMAX)
        allocate (lfrz(0:LFRZ_MMAX,-NMAXDF:NMAXDF), stat=ierr)
        if (ierr .ne. 0) call tpr_allocation_failure('EQCHK LFRZ', ierr)
        lfrz = 0
        do N = NMIN, NMAX
          do M = 0, MM
            if (M .eq. 0 .and. N .lt. 0) then
              lfrz(M,N) = 0
            else
              lfrz(M,N) = 1
            end if
          end do
        end do
      end if

      call tpr_check_emit_eq_compat(0)
      if (lrun_error) call abort_eq_check(ltsv)

      NJK = NJ * NK
      dth = 1.0 / real(NJ)
      dph = 1.0 / real(NK)
      dtdp = dth * dph
      nprocs = 1

      LMNB = 0
      LMNL = 0
      do M = 0, MM
        do N = NMIN, NMAX
          if (lfrz(M,N) .ne. 0) LMNB = LMNB + 1
        end do
      end do
      if (LMNB .le. 0 .or. lfrz(0,0) .eq. 0) then
        call tpr_input_error('Boozer table lacks the axis mode')
        call abort_eq_check(ltsv)
      end if
      if (LMNB .lt. LMNV) then
        call tpr_input_error('Boozer table is too small')
        call abort_eq_check(ltsv)
      end if

      LSSL = (3*MM + 1) * (4*max(abs(NMIN),abs(NMAX)) + 1) + 16
      LSSD = 16
      allocate (ML(max(1,LMNB-1)), NL(max(1,LMNB-1)),
     &          MB(LMNB), NB(LMNB),
     &          lfx(-MMAXDF:MMAXDF,-NMAXDF:NMAXDF),
     &          lsx(-MMAXDF:MMAXDF,-NMAXDF:NMAXDF,0:1),
     &          msx(max(LSSL,LSSD)), nsx(max(LSSL,LSSD)), stat=ierr)
      if (ierr .ne. 0) call tpr_allocation_failure('EQCHK MODES', ierr)

      LMNB = 0
      LMNL = 0
      do M = 0, MM
        do N = NMIN, NMAX
          if (lfrz(M,N) .ne. 0) then
            LMNB = LMNB + 1
            MB(LMNB) = M
            NB(LMNB) = N * NPER
            if (M .ne. 0 .or. N .ne. 0) then
              LMNL = LMNL + 1
              ML(LMNL) = M
              NL(LMNL) = N * NPER
            end if
          end if
        end do
      end do

      allocate (AM(NI), PTH(NI), PVP(NI), PVPI(NI), FPP(NI+1),
     &          FTP(NI+1), PPI(NI), PP(NI), FPPP(NI+1), FTPP(NI+1),
     &          AIOTA(NI), VVP(NI), f0(NI), f1(NI), f2(NI), f3(NI),
     &          fpppp(NI), ftppp(NI), WMAGV(NI), WMAG(NI), CIV(NI),
     &          CJV(NI), CIVP(NI), CJVP(NI), CI(NI), CJ(NI), CIP(NI),
     &          CJP(NI), CIPI(NI), CJPI(NI), ppp(NI), glm(NI,4),
     &          VP(NVI), VPP(NI), EQUIV(NI), EQUI(NI), PARPVI(NI),
     &          PARPAV(NI), s(0:NVI), stat=ierr)
      if (ierr .ne. 0) call tpr_allocation_failure('EQCHK RAD', ierr)

      allocate (FRV(LMNV,0:NI), FZV(LMNV,0:NI), FVL(LMNB,NI),
     &          FVLI(LMNB,0:NI), FVJAC(LMNB,0:NI), FSIGMV(LMNV,0:NI),
     &          FTAUV(LMNV,0:NI), FPARPV(LMNV,0:NI), FPERPV(LMNV,0:NI),
     &          stat=ierr)
      if (ierr .ne. 0) call tpr_allocation_failure('EQCHK VMCFOU', ierr)
      FRV = 0.0
      FZV = 0.0
      FVL = 0.0
      FVLI = 0.0
      FVJAC = 0.0
      FSIGMV = 0.0
      FTAUV = 0.0
      FPARPV = 0.0
      FPERPV = 0.0

      EPS = 1.0 / r00_edge
      EL = TPI / EPS * ENM1
      do J = 1, NRHO_EVAL
        do MN = 1, MPNT
          MRZ = mrz_in(MN,J)
          NRZ = nrz_in(MN,J)
          if (MX(MN) .eq. MRZ .and. NX(MN) .eq. NRZ*NPER) then
            l_match = MN
          else
            l_match = 0
            do L = 1, LMNV
              if (MX(L) .eq. MRZ .and. NX(L) .eq. NRZ*NPER) then
                l_match = L
                exit
              end if
            end do
          end if
          if (l_match .gt. 0) then
            FRV(l_match,J-1) = xrc_in(MN,J)
            FZV(l_match,J-1) = signz * xzc_in(MN,J)
            FVJAC(l_match,J-1) = signz * gmn_in(MN,J)
            FSIGMV(l_match,J-1) = smn_in(MN,J)
            FTAUV(l_match,J-1) = tmn_in(MN,J)
            FPARPV(l_match,J-1) = pbm_in(MN,J)
            FPERPV(l_match,J-1) = ppm_in(MN,J)
            if (MRZ .gt. 0 .and. J .eq. 1) then
              FRV(l_match,0) = 0.0
              FZV(l_match,0) = 0.0
            end if
          end if
        end do
      end do
      deallocate (mrz_in, nrz_in, xrc_in, xzc_in, gmn_in,
     &            smn_in, tmn_in, pbm_in, ppm_in)

      WALF = TPI * TPI * sum(VOL) / real(NI_FULL)
      s(0) = 0.0
      do J = 1, NSIN
        s(J) = real(J) / real(NI_FULL)
        if (abs(PHIP1(J+1)) .le. 100.0 * tiny(1.0) .or.
     &      abs(PHIP1(J+1)) .gt. 1.0e140 .or.
     &      abs(AIOTAH(J+1)) .gt. 1.0e140 .or.
     &      abs(PRES(J+1)) .gt. 1.0e140) then
          call tpr_input_error(
     &      'invalid or zero PHIP1/profile value in equilibrium')
          call abort_eq_check(ltsv)
        end if
        FTP(J) = PHIP1(J+1)
        FPP(J) = AIOTAH(J+1) * FTP(J)
        AIOTA(J) = FPP(J) / FTP(J)
        PTH(J) = PRES(J+1)
        DVDSJ = VOL(J+1)
        AM(J) = PTH(J) * DVDSJ
        if (GAM .ne. 0.0) then
          if (abs(GAM) .le. 100.0 * tiny(1.0) .or.
     &        PTH(J) .lt. 0.0 .or.
     &        (PTH(J) .eq. 0.0 .and. GAM .lt. 0.0)) then
            call tpr_input_error(
     &        'invalid pressure or GAM in adiabatic equilibrium')
            call abort_eq_check(ltsv)
          else if (PTH(J) .eq. 0.0) then
            AM(J) = 0.0
          else
            log_am = log(PTH(J)) / GAM
            if (log_am .gt. 650.0) then
              call tpr_input_error(
     &          'overflow in adiabatic mass profile PTH**(1/GAM)')
              call abort_eq_check(ltsv)
            else if (log_am .lt. -650.0) then
              AM(J) = 0.0
            else
              AM(J) = (PTH(J))**(1.0/GAM) * DVDSJ
            end if
          end if
        end if
      end do
      FPP(NI+1) = 0.0
      FTP(NI+1) = 0.0
      deallocate (AIOTAH, AMASS, PRES, PHIP1, VOL)

      do mtbl = -MMAXDF, MMAXDF
        do ntbl = -NMAXDF, NMAXDF
          lfx(mtbl,ntbl) = 0
        end do
      end do
      lss = 0
      do lc = 1, LMNL
        do lr = 1, LMNL
          mxdif = ML(lc) - ML(lr)
          nxdif = (NL(lc) - NL(lr)) / NPER
          if (lfx(mxdif,nxdif) .le. 0) then
            lfx(mxdif,nxdif) = 1
            lss = lss + 1
            msx(lss) = mxdif
            nsx(lss) = nxdif * NPER
            lsx(mxdif,nxdif,0) = lss
          end if
        end do
      end do
      do lc = 1, LMNL
        do lr = 1, LMNL
          mxdif = ML(lc) + ML(lr)
          nxdif = (NL(lc) + NL(lr)) / NPER
          if (lfx(mxdif,nxdif) .le. 0) then
            lfx(mxdif,nxdif) = 1
            lss = lss + 1
            msx(lss) = mxdif
            nsx(lss) = nxdif * NPER
            lsx(mxdif,nxdif,0) = lss
          end if
        end do
      end do

      call TPRALLOC_B
      call veqrec
      if (lrun_error) call abort_eq_check(ltsv)
      call mtaskb
      if (lrun_error) call abort_eq_check(ltsv)

      if (ltsv .and. trim(eq_check_status) .ne. 'UNSET') then
        if (lradial_parity_half) then
          rad_label = 'parity_half'
        else if (lradial_v1_sqrt_s) then
          rad_label = 'v1_sqrt_s'
        else
          rad_label = 'default'
        end if
        call tpr_format_sci(eq_check_min_vp, s_minvp)
        call tpr_format_sci(eq_check_max_vp, s_maxvp)
        call tpr_format_sci(eq_check_pp1, s_pp1)
        call tpr_format_sci(eq_check_pvpi1, s_pvpi1)
        call tpr_format_sci(eq_check_equi1, s_equi1)
        write (6, '(a)') trim(fort18_path) // tab_ch //
     &    trim(rad_label) // tab_ch // trim(eq_check_status) //
     &    tab_ch // trim(s_minvp) // tab_ch // trim(s_maxvp) //
     &    tab_ch // trim(s_pp1) // tab_ch // trim(s_pvpi1) //
     &    tab_ch // trim(s_equi1)
      end if

      call TPRDEALLOC
      close (iunit_16)
      close (iunit_17)
      stop

      contains

      subroutine print_usage(unit_out)
        integer, intent(in) :: unit_out
        write (unit_out, '(a)')
     &    'Usage: tpr_eq_check.x [--mm <MM>] [--lpress <0|1|2>] ' //
     &    '[--lcurrf <0|1|2|9>] [--tsv] <fort18_path>'
        write (unit_out, '(a)')
     &    '  Optional: [--nmax <NMAX>] [--nj <NJ>] [--nk <NK>] ' //
     &    '[--nsurf <K>] [--deck <deck_path>]'
        write (unit_out, '(a)')
     &    '  Note: default evaluates full 1..NI to match tpr_ap.x ' //
     &    'exact digits; pass --nsurf 4 for <0.2 s near-axis sweeps.'
      end subroutine print_usage

      subroutine cli_err(msg)
        character(len=*), intent(in) :: msg
        write (error_unit, '(a,a)') 'tpr_eq_check.x error: ', trim(msg)
        call print_usage(error_unit)
        error stop 'tpr_eq_check CLI error'
      end subroutine cli_err

      subroutine parse_int_strict(txt, out_val, iost)
        character(len=*), intent(in) :: txt
        integer, intent(out) :: out_val, iost
        character(len=16) :: extra
        integer :: ios_extra
        out_val = 0
        if (len_trim(txt) .eq. 0 .or. len_trim(txt) .gt. 9 .or.
     &      index(txt, '.') .gt. 0 .or.
     &      index(txt, '/') .gt. 0 .or. index(txt, ',') .gt. 0) then
          iost = 1
          return
        end if
        read (txt, *, iostat=iost) out_val
        if (iost .eq. 0) then
          read (txt, *, iostat=ios_extra) out_val, extra
          if (ios_extra .eq. 0) iost = 1
        end if
      end subroutine parse_int_strict

      pure subroutine extract_line(buf, s_pos, e_pos, out_line)
        character(len=1), intent(in) :: buf(:)
        integer(int64), intent(in) :: s_pos, e_pos
        character(len=*), intent(out) :: out_line
        integer :: k, ncopy
        out_line = ' '
        if (e_pos .lt. s_pos) return
        ncopy = int(min(e_pos - s_pos + 1_int64,
     &                  int(len(out_line), int64)))
        do k = 1, ncopy
          out_line(k:k) = buf(s_pos + int(k - 1, int64))
        end do
      end subroutine extract_line

      subroutine abort_eq_check(tsv_mode)
        logical, intent(in) :: tsv_mode
        character(len=256) :: errln
        integer :: ios_e
        if (tsv_mode) then
          rewind (iunit_16, iostat=ios_e)
          do while (ios_e .eq. 0)
            read (iunit_16, '(a)', iostat=ios_e) errln
            if (ios_e .ne. 0) exit
            if (len_trim(errln) .gt. 0) then
              write (error_unit, '(a)') trim(errln)
            end if
          end do
          write (error_unit, '(a)')
     &      'TERPSICHORE EQ CHECK ERROR: equilibrium check failed'
        end if
        call TPRDEALLOC
        close (iunit_16)
        close (iunit_17)
        error stop 'TERPSICHORE equilibrium check failed'
      end subroutine abort_eq_check

      end program TPR_EQ_CHECK
