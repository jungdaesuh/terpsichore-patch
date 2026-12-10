#!/usr/bin/env bash
# Copyright 2026 terpsichore-patch contributors
# Part of terpsichore-patch, a modified TERPSICHORE (2025 SPC-EPFL).
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
# ----------------------------------------------------------------------
#
# Selector coverage.
#
# The bundled deck pins one point of the input space: MODELK=0, NOWALL=+1,
# IVAC=16, LCURRF=1.  Every other branch of those four selectors is, as far as
# the test suite is concerned, dead code -- and that is exactly where unwritten
# memory survives review, because an array slot that only the untaken branch
# fills is still serialised to units 16/22/23 by the common exit path.
#
# This suite walks the selectors one at a time off the bundled point and, for
# each deck that completes, asserts four things:
#
#   * the solver exits zero,
#   * the eigenpair receipts are on stdout (iteration count, negative-eigenvalue
#     count, the WP/WK eigenvalue, the growth rate),
#   * the published relative eigen-residual is at or under the solver's own
#     publication gate sqrt(EPSPAM) and the eigenvalue is finite and negative,
#   * the run is byte-identical under two different MALLOC_PERTURB_ fills.
#
# The last of those is the load-bearing one.  glibc fills freshly malloc'd
# bytes with the complement of MALLOC_PERTURB_, so two runs differing only in
# that byte diverge exactly where the solver writes out memory it never
# assigned.  tests/determinism does this for the bundled deck; this suite does
# it for the branches the bundled deck never enters.
#
# ---------------------------------------------------------------------------
# UNINITIALISED-MEMORY DEFECTS PINNED HERE -- fixed, and kept honest below.
# ---------------------------------------------------------------------------
#
# IVAC=0 (fixed boundary) used to be excluded from the passing set: it
# completed and published a converged eigenpair, but its fort.23 was not
# reproducible across allocator fills.  Sixteen bytes differed and carried the
# two MALLOC_PERTURB_ fill patterns verbatim (0xFE against 0xAA).  Byte-offset
# arithmetic against the unformatted layout put them at elements 194 and 259
# of the second record written by tprgl0_block_ap.f
#
#     write (iunit_23) s, pth, fpp, ftp, cj, ci, pp, parity
#
# whose element counts are s(0:nvi)=ni+1, pth(ni), fpp(ni+1), ftp(ni+1), ...
# with ni=64 and ivac=0, element 194 is fpp(ni+1) and element 259 is
# ftp(ni+1).  Those two slots are the vacuum extension of the poloidal and
# toroidal flux derivatives.  The radial fill in EQINVM runs J=1,NSIN and so
# stops at fpp(ni)/ftp(ni); the only statements that ever write index ni+1 are
#
#     tprgl3_block_ap.f   ftp(ni+1) = 1.5*ftp(ni) - 0.5*ftp(ni-1)
#                         fpp(ni+1) = 1.5*fpp(ni) - 0.5*fpp(ni-1)
#
# inside VACMET, which mtaskb calls only under "if (ivac .ne. 0)".  At IVAC=0
# nothing assigned them and PARVEC serialised them anyway.  EQINVM now defines
# both slots as zero where its radial fill ends -- at IVAC=0 there is no vacuum
# region and LHSMAT's "i .gt. ni" branch, the only numerical consumer of the
# slot, is never entered -- and VACMET still overwrites them whenever IVAC is
# non-zero, so the bundled deck's output is unchanged.  The fixed-boundary case
# below is what keeps that true.
#
# NOWALL=0 additionally read six wall arrays that nothing on that path ever
# wrote.  rwall/rtwall/rpwall/zwall/ztwall/zpwall are allocated uninitialised
# in TPRALLOC_B; CONWAL fills them only when NOWALL=1 and PLAVAC only in its
# NOWALL=-1 and NOWALL=-2 branches, yet VACMET reads rwall(jk) and its five
# siblings unconditionally (tprgl3_block_ap.f:527-541).  It was benign only
# because their coefficients svac3 and svac6 both carry the factor
# nwalt=ABS(NOWALL)=0 (tprgl3_block_ap.f:510-517), so the residue was
# multiplied by zero -- and it would have stopped being benign the moment that
# residue was an Inf or a NaN, since 0*Inf is NaN.  mtaskb now zeroes the six
# arrays on the NOWALL=0 branch, which is the "no prescribed wall" that NOWALL=0
# means.  The NOWALL=0 case stays in the passing set so that any change making
# that residue reachable again shows up as a determinism failure rather than as
# a silent wrong answer.
#
# Several otherwise-legal wall decks are rejected by this equilibrium's own
# geometry in VACMET ("VACUUM PSEUDO-SURFACES INTERSECT"), which is a property
# of the bundled equilibrium and not a defect: at the deck's DSVAC=1.0,
# NOWALL=-1 needs AWALL near 2.0 (1.1, 1.2, 3.0 and the deck's own 6.5 all
# fail, 6.5 by driving the wall through the major axis), and NOWALL=-2 needs
# both AWALL>1 and a thin pseudo-vacuum.  The values used below were found by
# sweeping; they are not the only ones that work.

set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
source_deck="$repo_root/QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data"
source_equilibrium="$repo_root/QAS3_fx_benchmark/fort.18"
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-coverage.XXXXXX")
cleanup() { rm -rf -- "$scratch_dir"; }
trap cleanup EXIT

build_dir="$scratch_dir/srcs"
case_root="$scratch_dir/cases"
mkdir -p "$build_dir" "$case_root"
cp -R "$repo_root/srcs/." "$build_dir/"
make -C "$build_dir" clean >/dev/null
make -C "$build_dir" >/dev/null
solver="$build_dir/tpr_ap.x"
test -x "$solver"
python3 "$repo_root/tests/coverage/test_single_mode.py" "$solver" \
  "$repo_root/tests/axisymmetric_wall" "$case_root"

# Neither fill may be zero: MALLOC_PERTURB_=0 disables the fill and would make
# every determinism comparison below vacuous.
perturb_a=1
perturb_b=85

# A mutation that silently stopped matching would turn every assertion below
# into a re-run of the bundled deck, so the fixture columns are pinned first.
assert_fixture_line() {
  local line_number=$1
  local expected=$2
  local actual
  actual=$(sed -n "${line_number}p" "$source_deck")
  if [[ "$actual" != *"$expected"* ]]; then
    printf 'fixture line %s no longer contains %q: %s\n' \
      "$line_number" "$expected" "$actual" >&2
    exit 1
  fi
}

# Builds the two per-fill working directories for one case and runs both.  The
# runs are independent processes in separate directories, so they are started
# together; each needs about 1 GB of resident memory.
run_case() {
  local case_name=$1
  shift
  local perturb dir
  for perturb in "$perturb_a" "$perturb_b"; do
    dir="$case_root/$case_name.$perturb"
    mkdir -p "$dir"
    sed "$@" "$source_deck" >"$dir/input.data"
    if cmp -s "$source_deck" "$dir/input.data"; then
      printf 'mutation for %s did not change the fixture\n' "$case_name" >&2
      exit 1
    fi
    cp "$source_equilibrium" "$dir/fort.18"
  done
  local status_a=0 status_b=0 pid_a pid_b
  (
    cd "$case_root/$case_name.$perturb_a"
    MALLOC_PERTURB_="$perturb_a" "$solver" <input.data >stdout 2>stderr
  ) &
  pid_a=$!
  (
    cd "$case_root/$case_name.$perturb_b"
    MALLOC_PERTURB_="$perturb_b" "$solver" <input.data >stdout 2>stderr
  ) &
  pid_b=$!
  wait "$pid_a" || status_a=$?
  wait "$pid_b" || status_b=$?
  if (( status_a != 0 || status_b != 0 )); then
    printf '%s exited %s/%s, expected 0/0\n' \
      "$case_name" "$status_a" "$status_b" >&2
    tail -40 "$case_root/$case_name.$perturb_a/stdout" >&2
    tail -20 "$case_root/$case_name.$perturb_a/stderr" >&2
    exit 1
  fi
}

require_receipt() {
  local case_name=$1
  local receipt=$2
  if ! grep -Fq "$receipt" "$case_root/$case_name.$perturb_a/stdout"; then
    printf '%s lacked receipt %q\n' "$case_name" "$receipt" >&2
    exit 1
  fi
}

# The complement of require_receipt: proof that a branch was *not* entered.
require_absent() {
  local case_name=$1
  local receipt=$2
  if grep -Fq "$receipt" "$case_root/$case_name.$perturb_a/stdout"; then
    printf '%s unexpectedly printed %q\n' "$case_name" "$receipt" >&2
    exit 1
  fi
}

# The solver applies the publication gate itself and refuses to exit zero when
# it is missed, so this re-derives the comparison from the printed numbers
# rather than trusting the exit status: a gate that stopped being applied would
# still leave both numbers on stdout.
require_residual_within_gate() {
  local case_name=$1
  local stdout="$case_root/$case_name.$perturb_a/stdout"
  if ! awk -F'=' '
    /RELATIVE EIGEN-RESIDUAL/ {
      residual = $2 + 0
      gate = $3 + 0
      seen = 1
      if (residual != residual || gate <= 0) exit 1
      if (residual > gate) exit 1
    }
    END { if (!seen) exit 1 }
  ' "$stdout"; then
    printf '%s failed the eigen-residual gate:\n' "$case_name" >&2
    grep -F 'RELATIVE EIGEN-RESIDUAL' "$stdout" >&2 || true
    exit 1
  fi
}

# An eigenvalue that came back NaN, Inf, or as Fortran's asterisk overflow
# would still satisfy every grep above, so the published value is parsed.  The
# bundled deck and every case here sit on the unstable side, so the eigenvalue
# is negative and of order 1e-7 to 1e-4.
require_negative_finite_eigenvalue() {
  local case_name=$1
  local stdout="$case_root/$case_name.$perturb_a/stdout"
  if ! awk -F'=' '
    /EIGENVALUE FROM WP \/ WK/ {
      value = $2 + 0
      seen = 1
      if (value != value) exit 1
      if (value >= 0 || value < -1e30) exit 1
    }
    END { if (!seen) exit 1 }
  ' "$stdout"; then
    printf '%s published a non-physical eigenvalue:\n' "$case_name" >&2
    grep -F 'EIGENVALUE FROM WP / WK' "$stdout" >&2 || true
    exit 1
  fi
}

# Wall-clock timing is machine dependent and is deliberately not part of any
# output contract, so it is filtered out of the stdout comparison.
strip_timing() {
  grep -v -e 'Timing in ' -e 'Total running time' "$1" >"$2" || true
}

require_deterministic_and_discard() {
  local case_name=$1
  shift
  local dir_a="$case_root/$case_name.$perturb_a"
  local dir_b="$case_root/$case_name.$perturb_b"
  local product
  for product in "$@"; do
    # A missing or empty product would make the comparison vacuous.
    test -s "$dir_a/$product"
    test -s "$dir_b/$product"
    if ! cmp -s "$dir_a/$product" "$dir_b/$product"; then
      printf '%s: %s differs between MALLOC_PERTURB_=%s and =%s\n' \
        "$case_name" "$product" "$perturb_a" "$perturb_b" >&2
      printf 'the solver serialised memory it never assigned\n' >&2
      cmp -l "$dir_a/$product" "$dir_b/$product" | head -5 >&2 || true
      exit 1
    fi
  done
  strip_timing "$dir_a/stdout" "$dir_a/stdout.untimed"
  strip_timing "$dir_b/stdout" "$dir_b/stdout.untimed"
  test -s "$dir_a/stdout.untimed"
  test -s "$dir_b/stdout.untimed"
  if ! cmp -s "$dir_a/stdout.untimed" "$dir_b/stdout.untimed"; then
    printf '%s: stdout differs between MALLOC_PERTURB_=%s and =%s\n' \
      "$case_name" "$perturb_a" "$perturb_b" >&2
    diff "$dir_a/stdout.untimed" "$dir_b/stdout.untimed" | head -10 >&2 || true
    exit 1
  fi
  # fort.23 is about 76 MB per run.  All callers invoke this helper only after
  # their last assertion, so discard each successful pair immediately instead
  # of retaining roughly 1.2 GB until the EXIT trap.
  rm -rf -- "$dir_a" "$dir_b"
}

# Every completing case publishes these; together they are what makes an
# assertion about the eigenpair non-vacuous.
require_eigenpair_receipts() {
  local case_name=$1
  require_receipt "$case_name" 'NORMALIZED GENERALIZED EIGEN-RESIDUAL'
  require_receipt "$case_name" 'ITERATIONS DONE'
  require_receipt "$case_name" 'NUMBER OF NEGATIVE EIGENVALUES'
  require_receipt "$case_name" 'EIGENVALUE FROM WP / WK'
  require_receipt "$case_name" 'GROWTH RATE'
  require_residual_within_gate "$case_name"
  require_negative_finite_eigenvalue "$case_name"
}

# --- fixture pins -----------------------------------------------------------
#
# Deck line 7 carries IVAC, line 42 LCURRF, line 47 the vacuum scalars and
# NOWALL, line 50 the wall scalars, line 55 MODELK (read as 71x,i6, so the
# selector lives in the trailing columns of what looks like a comment) and
# line 93 the eigenvalue shift and the tolerance.
assert_fixture_line 7 '91    73    16  4920  1065'
assert_fixture_line 42 '           1           1           2           1'
assert_fixture_line 47 '  1.0000e-00  1.6001e+00     +1'
assert_fixture_line 50 '  6.5000e+00  1.5000e+00'
assert_fixture_line 55 'MODELK =      0'
assert_fixture_line 93 '  -6.000E-05  1.0000E-04'

# --- MODELK: the three kinetic-energy models the bundled deck never selects --
#
# MODELK=1 is the one that matters most here.  It is the single path on which
# PARVEC skips the RMU reconstruction entirely (tprgl0_block_ap.f:2717,
# "if (MODELK.ne.1) then"), so every element of RMU reaches unit 23 from the
# zeroing at tprgl0_block_ap.f:2715 rather than from a computation.  Drop that
# "RMU = 0." and this is the case that fails.

run_case modelk_1_ko_reduced -e '55s/MODELK =      0/MODELK =      1/'
require_receipt modelk_1_ko_reduced \
  'FULLY INTERACTING FLUID KRUSKAL-OBERMAN MODEL'
require_receipt modelk_1_ko_reduced 'modelk =  1'
require_eigenpair_receipts modelk_1_ko_reduced
require_deterministic_and_discard modelk_1_ko_reduced fort.16 fort.22 fort.23
printf '%-24s PASS (KO model, reduced kinetic energy)\n' modelk_1_ko_reduced

run_case modelk_2_ni_physical -e '55s/MODELK =      0/MODELK =      2/'
require_receipt modelk_2_ni_physical 'NON-INTERACTING ENERGETIC PARTICLE MODEL'
require_receipt modelk_2_ni_physical 'modelk =  2'
require_eigenpair_receipts modelk_2_ni_physical
require_deterministic_and_discard modelk_2_ni_physical fort.16 fort.22 fort.23
printf '%-24s PASS (NI model, physical kinetic energy)\n' modelk_2_ni_physical

run_case modelk_3_ko_physical -e '55s/MODELK =      0/MODELK =      3/'
require_receipt modelk_3_ko_physical \
  'FULLY INTERACTING FLUID KRUSKAL-OBERMAN MODEL'
require_receipt modelk_3_ko_physical 'modelk =  3'
require_eigenpair_receipts modelk_3_ko_physical
require_deterministic_and_discard modelk_3_ko_physical fort.16 fort.22 fort.23
printf '%-24s PASS (KO model, physical kinetic energy)\n' modelk_3_ko_physical

# --- NOWALL: the three wall models the bundled deck never selects -----------
#
# NOWALL=-1 scales the m>0 harmonics of the plasma-vacuum interface by AWALL
# (tprgl3_block_ap.f:142).  It is the path whose helical-axis wall term needs
# the m=0, |n|=NPER anchor (skipped without one; tests/failure_paths covers
# that as missing_wall_anchor), and one
# of the two paths that write unit 19 and re-derive the wall spectrum file from
# the PVI, so both extra products are compared here.  AWALL=2.0 keeps the
# pseudo-vacuum surfaces from intersecting on this equilibrium.

run_case nowall_m1_scaled_pvi \
  -e '47s/     +1$/     -1/' \
  -e '50s/  6.5000e+00/  2.0000e+00/'
require_receipt nowall_m1_scaled_pvi \
  'PLASMA-VACUUM INTERFACE AND WALL MIDPLANE POSITIONS'
require_eigenpair_receipts nowall_m1_scaled_pvi
require_deterministic_and_discard nowall_m1_scaled_pvi \
  fort.16 fort.22 fort.23 fort.19 tpr16_dat_wall tpr16_dat_pvi
printf '%-24s PASS (wall scaled from PVI shape)\n' nowall_m1_scaled_pvi

# NOWALL=-2 is Turnbull's construction: the wall is the PVI displaced along its
# own normal (tprgl3_block_ap.f:236).  It carries three rejections of its own --
# AWALL<1, a negative wall offset, and a wall crossing the major axis
# (tprgl3_block_ap.f:282, :294, :317) -- so the deck has to clear all three,
# and the branch then rewrites NOWALL to -1 in place
# (tprgl3_block_ap.f:356) before VACMET sees it.  A thin pseudo-vacuum
# (DSVAC=0.1) is what keeps the surfaces from intersecting at AWALL=2.0 here.

run_case nowall_m2_turnbull \
  -e '47s/     +1$/     -2/' \
  -e '47s/  1.0000e-00  1.6001e+00/  1.0000e-01  1.6001e+00/' \
  -e '50s/  6.5000e+00/  2.0000e+00/'
require_receipt nowall_m2_turnbull \
  'PLASMA-VACUUM INTERFACE AND WALL MIDPLANE POSITIONS'
require_eigenpair_receipts nowall_m2_turnbull
require_deterministic_and_discard nowall_m2_turnbull \
  fort.16 fort.22 fort.23 fort.19 tpr16_dat_wall tpr16_dat_pvi
printf '%-24s PASS (Turnbull normal-offset wall)\n' nowall_m2_turnbull

# NOWALL=0 extrapolates the wall position from the PVI instead of prescribing
# it (tprgl3_block_ap.f:127), and takes the early return in EQINVM
# (tprgl0_block_ap.f:1602) that skips the entire prescribed-wall spectrum.  It
# is also the case that reads the six wall arrays mtaskb now zeroes on this
# branch, described in the header above.  DSVAC=0.2 keeps the extrapolated
# surfaces from intersecting; the eigenvalue then sits close enough to marginal
# that its residual needs EPSPAM=1e-6 to clear sqrt(EPSPAM), and AL0 is moved
# onto the same scale so the inverse iteration converges in tens of steps
# rather than the ~900 it takes from the bundled shift.

run_case nowall_0_extrapolated \
  -e '47s/     +1$/     +0/' \
  -e '47s/  1.0000e-00  1.6001e+00/  2.0000e-01  1.6001e+00/' \
  -e '93s/  -6.000E-05/  -7.000E-07/' \
  -e '93s/1.0000E-04/1.0000E-06/'
require_receipt nowall_0_extrapolated \
  'PLASMA-VACUUM INTERFACE AND WALL MIDPLANE POSITIONS'
require_eigenpair_receipts nowall_0_extrapolated
require_deterministic_and_discard nowall_0_extrapolated \
  fort.16 fort.22 fort.23 tpr16_dat_pvi
printf '%-24s PASS (wall extrapolated from PVI)\n' nowall_0_extrapolated

# --- LCURRF: the parallel current taken from the geometry -------------------
#
# LCURRF=9 makes BOPHYS take the parallel current from the geometry rather than
# from charge conservation, which changes PARJP/PARKUR and with them the A5
# coefficient of every model in tprgl5_block_ap.f.

run_case lcurrf_9_geometric -e '42s/^           1/           9/'
require_receipt lcurrf_9_geometric \
  'PARALLEL CURRENT COMPUTED FROM GEOMETRY :: LCURRF=9'
require_eigenpair_receipts lcurrf_9_geometric
require_deterministic_and_discard lcurrf_9_geometric fort.16 fort.22 fort.23
printf '%-24s PASS (parallel current from geometry)\n' lcurrf_9_geometric

# --- IVAC: the fixed-boundary run with no vacuum region at all --------------
#
# IVAC=0 removes the pseudo-vacuum entirely: NVI collapses onto NI, mtaskb
# skips PLAVAC/CONWAL/VACMET wholesale, and LHSMAT's "i .gt. ni" branch -- the
# only numerical consumer of fpp(ni+1)/ftp(ni+1) -- is never entered, so the
# two slots reach unit 23 from the zeroing in EQINVM rather than from VACMET's
# extrapolation.  Drop that zeroing and this is the case that fails, on the
# determinism assertion, by exactly the sixteen bytes described in the header.
# The eigenvalue of the fixed-boundary mode is three orders of magnitude
# smaller than the free-boundary one, so AL0 and EPSPAM are moved onto its
# scale: from the bundled shift the inverse iteration converges to the wrong
# end of the spectrum, and the residual needs EPSPAM=1e-6 to clear
# sqrt(EPSPAM).

run_case ivac_0_fixed_boundary \
  -e '7s/    16  4920/     0  4920/' \
  -e '93s/  -6.000E-05/  -7.000E-07/' \
  -e '93s/1.0000E-04/1.0000E-06/'
require_receipt ivac_0_fixed_boundary '    64     0    91    73'
require_absent ivac_0_fixed_boundary \
  'PLASMA-VACUUM INTERFACE AND WALL MIDPLANE POSITIONS'
require_eigenpair_receipts ivac_0_fixed_boundary
require_deterministic_and_discard ivac_0_fixed_boundary fort.16 fort.22 fort.23
printf '%-24s PASS (fixed boundary, no vacuum region)\n' ivac_0_fixed_boundary

printf '%s\n' 'Coverage regressions passed'
