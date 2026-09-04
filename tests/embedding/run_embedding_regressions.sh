#!/usr/bin/env bash
# Copyright 2025 SPC-EPFL
#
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
# STELLOPTV2/Sources/General/stellopt_kink.f90 (develop) three times in
# one image -- good deck, a deck EQINVM rejects, good deck again -- and
# checks the four result globals, not printed text.
#
# Two failures this guards.  Before TPRDEALLOC existed, the second
# EQINVM died on "TERPSICHORE ALLOCATE FAILED: EQINVM LFRZ STAT=5014"
# (libgfortran's already-allocated status, reported rather than aborted
# because every ALLOCATE carries a STAT= specifier).  Before TPRALLOC
# armed the sentinel, a rejected case handed the host the previous
# case's eigenpair.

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
"$f90" $fflags -I"$build_dir" -J"$build_dir" -o "$driver" \
  "$driver_source" "$library"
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
assert_fixture_line 7 '91    73    16  4920  1065    230     38'
assert_fixture_line 47 '0.6500e-00'

cp "$source_deck" "$run_dir/accepted.data"
sed -e '47s/0.6500e-00/0.0000e+00/' "$source_deck" >"$run_dir/rejected.data"
if cmp -s "$run_dir/accepted.data" "$run_dir/rejected.data"; then
  printf 'the QONAX mutation did not change the fixture\n' >&2
  exit 1
fi
cp "$source_equilibrium" "$run_dir/fort.18"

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
  local marker=$1
  if ! grep -Fq "$marker" "$run_dir/stdout"; then
    printf 'driver output lacked %q\n' "$marker" >&2
    exit 1
  fi
}

require_marker 'EMBEDDING CASE COMPLETED, CASE           1'
require_marker 'EMBEDDING CASE 2 REJECTED AS EXPECTED'
require_marker 'EMBEDDING CASE COMPLETED, CASE           3'
require_marker 'EMBEDDING RETRY CONTRACT PASSED'

# The rejection has to be the validated one, not an incidental failure.
require_marker 'TERPSICHORE INPUT ERROR: invalid QONAX'

# Every result assertion the driver makes must have actually run: four
# reference checks per completed case, four sentinel checks for the
# rejected one.
count_lines() {
  grep -Fc "$1" "$run_dir/stdout" || true
}
result_ok=$(count_lines 'EMBEDDING RESULT OK')
sentinel_ok=$(count_lines 'EMBEDDING SENTINEL OK')
if [[ "$result_ok" != 8 || "$sentinel_ok" != 4 ]]; then
  printf 'expected 8 result and 4 sentinel assertions, got %s and %s\n' \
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

# Both completed cases must have written their unit-16 receipt through
# iunit_16, and the rejected case must have published none.
for case_number in 1 3; do
  if ! grep -Fq "$expected_receipt" "$run_dir/embed_16.case$case_number"
  then
    printf 'case %s unit-16 stream lacked %q\n' \
      "$case_number" "$expected_receipt" >&2
    exit 1
  fi
done
if grep -Fq 'EIGENVALUE FROM WP / WK' "$run_dir/embed_16.case2"; then
  printf 'the rejected case published an eigenvalue on unit 16\n' >&2
  exit 1
fi

# STATUS='REPLACE' contract: the hard-wired unit-89 scratch files are
# rewritten by every case rather than aborting the second one.
for artifact in tpr16_dat_pvi tpr16_dat_wall; do
  if [[ ! -s "$run_dir/$artifact" ]]; then
    printf '%s was not written by the repeated cases\n' "$artifact" >&2
    exit 1
  fi
done

printf '%-24s PASS\n' 'inprocess_retry'
printf '%s\n' 'Embedding regressions passed'
