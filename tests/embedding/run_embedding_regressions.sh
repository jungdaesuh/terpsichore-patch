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
# Embedding regressions: prove this tree links into a STELLOPT-shaped
# host loop and survives repeated in-process runs.  The driver mirrors
# STELLOPTV2/Sources/General/stellopt_kink.f90 (develop) in one image.
# It checks the four result globals, regularization reset, stability
# mode extents and recovery from bad decks and equilibria.
#
# Two failures this guards.  Before TPRDEALLOC existed, the second
# EQINVM died on "TERPSICHORE ALLOCATE FAILED: EQINVM LFRZ STAT=5014"
# (libgfortran's already-allocated status, reported rather than aborted
# because every ALLOCATE carries a STAT= specifier).  Before TPRALLOC
# armed the sentinel, a rejected case handed the host the previous
# case's eigenpair.
#
# Cases 4 and 5 cover a third: the deck's dimension record used to be
# mandatory, so a STELLOPT-shaped deck -- which has no such record --
# made EQINVM read the record out of the comment banner and overwrite
# the dimensions the host had assigned.

set -euo pipefail

test_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "$test_dir/../.." && pwd)
source_dir="$repo_root/srcs"
benchmark_dir="$repo_root/QAS3_fx_benchmark"
source_deck="$benchmark_dir/QAS3_fx_cur_bench_n1.data"
source_equilibrium="$benchmark_dir/fort.18"
driver_source="$test_dir/test_inprocess_retry.f90"

# The receipt the solver writes on its unit-16 stream.  The driver moves
# that stream off unit 16, so finding it in embed_16.* is also the proof
# that the write went through iunit_16 and not a literal unit number.
expected_receipt='EIGENVALUE FROM WP / WK =  -4.87061836E-05'

scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-embedding.XXXXXX")
cleanup() {
  rm -rf -- "$scratch_dir"
}
trap cleanup EXIT

build_dir="$scratch_dir/srcs"
run_dir="$scratch_dir/run"
mkdir -p "$build_dir" "$run_dir"
cp -R "$source_dir/." "$build_dir/"

# Build the solver library with the shipped target, then reuse the
# shipped compiler and flags for the driver so the two halves agree on
# -fdefault-real-8 and on the module format.
make -C "$build_dir" clean >/dev/null
make -C "$build_dir" lib >/dev/null

library="$build_dir/libterpsichore.a"
test -f "$library"
if ar t "$library" | grep -Fqx materp_ap.o; then
  printf 'libterpsichore.a must not carry the main program\n' >&2
  exit 1
fi

# Read a variable out of the shipped Makefile so the driver cannot drift
# from the solver's flags.  Each is assigned once, uncommented, with
# "?=" so a caller can override it, and may carry a trailing "#" note
# that make itself discards.
read_make_variable() {
  local name=$1
  sed -n "s/^${name}[[:space:]]*?\{0,1\}=[[:space:]]*//p" \
    "$build_dir/Makefile" | tail -1 | sed -e 's/#.*$//' -e 's/[[:space:]]*$//'
}

f90=$(read_make_variable F90)
fflags=$(read_make_variable FFLAGS)
if [[ -z "$f90" || -z "$fflags" ]]; then
  printf 'could not read F90/FFLAGS from the shipped Makefile\n' >&2
  exit 1
fi

driver="$scratch_dir/test_inprocess_retry.x"
# shellcheck disable=SC2086
(
  cd "$build_dir"
  "$f90" $fflags -I"$build_dir" -J"$build_dir" -o "$driver" \
    "$driver_source" "$library"
)
test -x "$driver"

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

# Same fixture anchor and same width-preserving rewrite the failure-path
# suite uses for its qonax_zero case.  Line 7 carries the dimension
# record the driver mirrors.
assert_fixture_line 6 'NJ    NK  IVAC  LSSL  LSSD MMAXDF NMAXDF'
assert_fixture_line 7 '91    73    16  4920  1065    230     38'
assert_fixture_line 8 'C'
assert_fixture_line 47 '0.6500e-00'
assert_fixture_line 53 '4.0000e-02'

cp "$source_deck" "$run_dir/accepted.data"
sed -e '47s/0.6500e-00/0.0000e+00/' "$source_deck" >"$run_dir/rejected.data"
if cmp -s "$run_dir/accepted.data" "$run_dir/rejected.data"; then
  printf 'the QONAX mutation did not change the fixture\n' >&2
  exit 1
fi

# The STELLOPT-shaped deck: same physics, no dimension record.  Deck
# lines 6-8 are that record's comment header, the record itself and the
# comment line that closes the group; deleting all three leaves exactly
# the header layout of the deck STELLOPT ships,
# BENCHMARKS/STELLOPT_TEST/TERPSICHORE/terpsichore_input_00 on develop:
#   1 title, 2-3 comment, 4 MM/NMIN/NMAX/MMS/NSMIN/NSMAX/NPROCS/INSOL,
#   5-9 comment banner, 10 first Boozer row,
# with lines 6 and 7 of the banner carrying upstream's text verbatim.
# That layout, not the physics, is what cases 4 and 5 exercise.
stellopt_deck="$run_dir/stellopt_shaped.data"
sed -e '6,8d' "$source_deck" >"$stellopt_deck"

header_shape() {
  awk 'NR<=10 {
         line = $0
         sub(/^[[:space:]]+/, "", line)
         if (line == "") {
           kind = "COMMENT"
         } else {
           marker = substr(line, 1, 1)
           if (marker == "C" || marker == "c" || marker == "!" ||
               marker == "*" || marker == "#") {
             kind = "COMMENT"
           } else {
             kind = "DATA"
           }
         }
         printf "%s%s", (NR == 1 ? "" : " "), kind
       }
       END { printf "\n" }' "$1"
}

upstream_shape='DATA COMMENT COMMENT DATA COMMENT COMMENT COMMENT COMMENT COMMENT DATA'
actual_shape=$(header_shape "$stellopt_deck")
if [[ "$actual_shape" != "$upstream_shape" ]]; then
  printf 'derived deck header is %q, terpsichore_input_00 is %q\n' \
    "$actual_shape" "$upstream_shape" >&2
  exit 1
fi

assert_derived_line() {
  local line_number=$1
  local expected=$2
  local actual
  actual=$(sed -n "${line_number}p" "$stellopt_deck")
  if [[ "$actual" != "$expected" ]]; then
    printf 'derived deck line %s is %q, upstream has %q\n' \
      "$line_number" "$actual" "$expected" >&2
    exit 1
  fi
}

assert_derived_line 6 'C     TABLE OF FOURIER COEFFIENTS FOR BOOZER COORDINATES'
assert_derived_line 7 'C     EQUILIBRIUM SETTINGS ARE COMPUTED FROM FIT/VMEC'
if grep -Fq 'MMAXDF' "$stellopt_deck"; then
  printf 'the derived deck still carries the dimension record\n' >&2
  exit 1
fi
cp "$source_equilibrium" "$run_dir/fort.18"
sed '53s/4.0000e-02/2.0000e-01/' "$source_deck" >"$run_dir/high_regularization.data"
# Trigger the table-size check after STABIN allocates MS, NS and QL.
sed '7s/1065/   1/' "$source_deck" >"$run_dir/undersized_stability.data"
head -3 "$source_deck" >"$run_dir/truncated_header.data"
sed '4s/./X/6' "$source_deck" >"$run_dir/malformed_header.data"
head -50 "$source_deck" >"$run_dir/truncated_parameters.data"
head -54 "$source_deck" >"$run_dir/truncated_stability.data"
sed '93s/./X/7' "$source_deck" >"$run_dir/malformed_eigenvalue.data"
# Clear all 56 fixed-width flags per row, preserving the toroidal labels.
assert_fixture_line 62 '0 1 1 1 1 1'
assert_fixture_line 90 '1 1 1 1 1 1'
zero_stability_flags=$(printf ' 0%.0s' {1..56})
sed "62,90s/^\(.\{5\}\).\{112\}/\1$zero_stability_flags/" \
  "$source_deck" >"$run_dir/empty_stability.data"
# Zero only the constant sigma coefficient on the first physical surface.
sed '191s/1\.00000000000000E+00/0.00000000000000E+00/' \
  "$source_equilibrium" >"$run_dir/zero_sigma.data"
if cmp -s "$source_equilibrium" "$run_dir/zero_sigma.data"; then
  printf 'the sigma mutation did not change the fixture\n' >&2
  exit 1
fi
printf ' malformed header\n' >"$run_dir/malformed_equilibrium.data"
head -2 "$source_equilibrium" >"$run_dir/truncated_geometry.data"
# Drop the radial-profile block, preserving all Fourier records. The
# equilibrium header stores MPNT and NRHO in its first two integer fields.
python3 - "$source_equilibrium" "$run_dir/truncated_profiles.data" <<'PY_PROFILE'
from pathlib import Path
import sys
source = Path(sys.argv[1]).read_text().splitlines(keepends=True)
mpnt, nrho = int(source[0][60:64]), int(source[0][64:68])
assert mpnt > 0 and nrho > 0
Path(sys.argv[2]).write_text(''.join(source[:1 + 2 * mpnt * nrho]))
PY_PROFILE

for probe in nan infinity; do
  if "$driver" "$probe" >"$run_dir/oracle_$probe.log" 2>&1; then
    printf 'oracle accepted %s\n' "$probe" >&2
    exit 1
  fi
  if ! grep -Fq 'published result is not finite' "$run_dir/oracle_$probe.log"; then
    cat "$run_dir/oracle_$probe.log" >&2
    exit 1
  fi
done

set +e
(
  cd "$run_dir"
  "$driver" >stdout 2>stderr
)
driver_status=$?
set -e
cat "$run_dir/stdout" "$run_dir/stderr" >"$run_dir/combined"

if (( driver_status != 0 )); then
  printf 'in-process retry driver exited %s\n' "$driver_status" >&2
  tail -40 "$run_dir/combined" >&2
  exit 1
fi

require_marker() {
  local marker=$1 stream=${2:-stdout}
  if ! grep -Fq "$marker" "$run_dir/$stream"; then
    printf '%s lacked %q\n' "$stream" "$marker" >&2
    exit 1
  fi
}

require_marker 'EMBEDDING CASE COMPLETED, CASE           1'
require_marker 'EMBEDDING CASE 2 REJECTED AS EXPECTED'
require_marker 'EMBEDDING CASE COMPLETED, CASE           3'
require_marker 'EMBEDDING CASE COMPLETED, CASE           4'
require_marker 'EMBEDDING CASE 5 REJECTED AS EXPECTED'
require_marker 'EMBEDDING RETRY CONTRACT PASSED'
require_marker 'EMBEDDING REGULARIZATION 0.04/0.20/0.04 PASSED'
require_marker 'EMBEDDING INPUT FAILURE RECOVERY PASSED'
require_marker 'EMBEDDING CASE 22 COMPLETED'
require_marker 'EMBEDDING PARTIAL STABIN RECOVERY PASSED'
require_marker 'EMBEDDING PARTIAL STABIN ARRAYS LIVE CASE 21'
require_marker 'EMBEDDING PARTIAL STABIN ARRAYS RELEASED CASE 21'
for case_number in {8..15} 17 19 21; do
  require_marker "EMBEDDING CASE $case_number REJECTED AS EXPECTED"
done
require_marker 'malformed or truncated equilibrium input deck'
require_marker 'malformed or truncated stability input deck'
require_marker 'malformed or truncated equilibrium data'

# Each rejection has to be the validated one, not an incidental failure.
require_marker 'TERPSICHORE INPUT ERROR: invalid QONAX'
require_marker 'TERPSICHORE INPUT ERROR: missing dimension record'
require_marker 'stability mode table is empty' embed_16.case17
require_marker 'LAMNEW: singular linear system' embed_16.case19
require_marker 'TERPSICHORE INPUT ERROR: stability table undersized'
require_marker 'TERPSICHORE INPUT ERROR: stability table undersized' \
  embed_16.case21

# Every result assertion the driver makes must have actually run: four
# reference checks per baseline case, one high-regularization check,
# and four sentinel checks per rejected case.
count_lines() {
  grep -Fc "$1" "$run_dir/stdout" || true
}
result_ok=$(count_lines 'EMBEDDING RESULT OK')
sentinel_ok=$(count_lines 'EMBEDDING SENTINEL OK')
if [[ "$result_ok" != 33 || "$sentinel_ok" != 52 ]]; then
  printf 'expected 33 result and 52 sentinel assertions, got %s and %s\n' \
    "$result_ok" "$sentinel_ok" >&2
  exit 1
fi

# A retry that re-enters the allocators must not report a live array.
# The exit status already covers this; naming the receipt keeps the
# regression legible when it fires.
if grep -Eq 'ALLOCATE FAILED|already allocated' "$run_dir/combined"; then
  printf 'driver hit an allocation failure on a retry\n' >&2
  grep -E 'ALLOCATE FAILED|already allocated' "$run_dir/combined" >&2
  exit 1
fi

# Literal unit numbers: the driver moved the solver's streams to units
# 61-65, so a surviving "write (16,...)" would create fort.16 here.
for unit in 16 17 19 22 23; do
  if [[ -e "$run_dir/fort.$unit" ]]; then
    printf 'a literal unit %s write escaped the module unit numbers\n' \
      "$unit" >&2
    exit 1
  fi
done

# Each reference case must write its unit-16 receipt through iunit_16,
# and rejected cases must publish none.
for case_number in 1 3 4 7 16 18 20 22; do
  if ! grep -Fq "$expected_receipt" "$run_dir/embed_16.case$case_number"
  then
    printf 'case %s unit-16 stream lacked %q\n' \
      "$case_number" "$expected_receipt" >&2
    exit 1
  fi
done
for case_number in 2 5 {8..15} 17 19 21; do
  if grep -Fq 'EIGENVALUE FROM WP / WK' \
      "$run_dir/embed_16.case$case_number"; then
    printf 'rejected case %s published an eigenvalue on unit 16\n' \
      "$case_number" >&2
    exit 1
  fi
done

# STATUS='REPLACE' contract: the hard-wired unit-89 scratch files are
# rewritten by every case rather than aborting the second one.
for artifact in tpr16_dat_pvi tpr16_dat_wall; do
  if [[ ! -s "$run_dir/$artifact" ]]; then
    printf '%s was not written by the repeated cases\n' "$artifact" >&2
    exit 1
  fi
done

printf '%-24s PASS (%s result, %s sentinel assertions; NaN/Inf rejected)\n' \
  'inprocess_retry' "$result_ok" "$sentinel_ok"
grep -F 'EMBEDDING REGULARIZATION 0.04/0.20/0.04 PASSED' "$run_dir/stdout"
grep -F 'EMBEDDING INPUT FAILURE RECOVERY PASSED' "$run_dir/stdout"
printf '%s\n' 'Embedding regressions passed'
