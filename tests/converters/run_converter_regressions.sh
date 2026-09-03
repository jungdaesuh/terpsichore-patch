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

set -euo pipefail
export LC_ALL=C

test_dir=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
repo_root=$(CDPATH= cd -- "$test_dir/../.." && pwd -P)
source_dir="$repo_root/srcs"
benchmark_dir="$repo_root/QAS3_fx_benchmark"
wout_input="$benchmark_dir/wout_QAS3_fx_cur75_bench.txt"
reference_fort18="$benchmark_dir/fort.18"

[[ -r "$wout_input" ]] || {
    printf 'missing converter input: %s\n' "$wout_input" >&2
    exit 1
}
[[ -r "$reference_fort18" ]] || {
    printf 'missing converter reference: %s\n' "$reference_fort18" >&2
    exit 1
}

scratch_dir=$(mktemp -d "${TMPDIR:-/var/tmp}/terpsichore-converters.XXXXXXXX")
cleanup() {
    cleanup_status=$?
    trap - EXIT
    rm -r -- "$scratch_dir"
    exit "$cleanup_status"
}
trap cleanup EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 131' QUIT
trap 'exit 143' TERM

fail() {
    printf 'converter regression failed: %s\n' "$*" >&2
    exit 1
}

build_dir="$scratch_dir/srcs"
mkdir -- "$build_dir"
cp -- "$source_dir/vmecv92terps.f" \
    "$source_dir/vmec2terps.f" \
    "$source_dir/Makefile_vmecv92terps" \
    "$build_dir/"

printf 'scratch: %s\n' "$scratch_dir"
printf 'reference fort.18: %s bytes, ' "$(wc -c < "$reference_fort18")"
sha256sum "$reference_fort18"

make -C "$build_dir" -f Makefile_vmecv92terps clean \
    > "$scratch_dir/vmecv92terps-clean.log" 2>&1
make -C "$build_dir" -f Makefile_vmecv92terps newcase \
    > "$scratch_dir/vmecv92terps-build.log" 2>&1
vmecv92terps="$build_dir/vmecv92terps.x"
[[ -x "$vmecv92terps" ]] || fail "vmecv92terps build did not produce an executable"
printf 'build: vmecv92terps newcase PASS\n'

gfortran -fdefault-real-8 -O3 -o "$build_dir/vmec2terps.x" \
    "$build_dir/vmec2terps.f" \
    > "$scratch_dir/vmec2terps-build.log" 2>&1
vmec2terps="$build_dir/vmec2terps.x"
[[ -x "$vmec2terps" ]] || fail "vmec2terps build did not produce an executable"
printf 'build: vmec2terps PASS\n'

lasym_input="$scratch_dir/wout_lasym.txt"
unequal_mode_input="$scratch_dir/wout_unequal_mode_counts.txt"
original_iasym=$(awk 'NR == 3 { print $9; exit }' "$wout_input")
[[ "$original_iasym" == 0 ]] || \
    fail "bundled wout header field 9 is not iasym=0 (got $original_iasym)"
awk 'NR == 3 { if ($9 != 0) exit 2; $9 = 1 } { print }' \
    "$wout_input" > "$lasym_input"
mutated_iasym=$(awk 'NR == 3 { print $9; exit }' "$lasym_input")
[[ "$mutated_iasym" == 1 ]] || \
    fail "LASYM fixture mutation did not set header field 9 to 1"
[[ "$(wc -l < "$lasym_input")" == "$(wc -l < "$wout_input")" ]] || \
    fail "LASYM fixture changed the input line count"
printf 'fixture: bundled wout iasym=%s -> LASYM probe iasym=%s\n' \
    "$original_iasym" "$mutated_iasym"

original_mpnt=$(awk 'NR == 3 { print $5; exit }' "$wout_input")
original_mpntf=$(awk 'NR == 3 { print $6; exit }' "$wout_input")
[[ "$original_mpnt" == "$original_mpntf" ]] || \
    fail "bundled wout mode counts differ ($original_mpnt != $original_mpntf)"
awk 'NR == 3 { $6 = $5 + 1 } { print }' "$wout_input" > "$unequal_mode_input"
mutated_mpnt=$(awk 'NR == 3 { print $5; exit }' "$unequal_mode_input")
mutated_mpntf=$(awk 'NR == 3 { print $6; exit }' "$unequal_mode_input")
[[ "$mutated_mpnt" != "$mutated_mpntf" ]] || \
    fail "unequal-mode fixture did not create MPNT != MPNTF"
[[ "$(wc -l < "$unequal_mode_input")" == "$(wc -l < "$wout_input")" ]] || \
    fail "unequal-mode fixture changed the input line count"
printf 'fixture: bundled MPNT/MPNTF=%s/%s -> bounded-rejection probe %s/%s\n' \
    "$original_mpnt" "$original_mpntf" "$mutated_mpnt" "$mutated_mpntf"

nonpositive_ns_input="$scratch_dir/wout_nonpositive_ns.txt"
original_ns=$(awk 'NR == 3 { print $2; exit }' "$wout_input")
[[ "$original_ns" -ge 1 ]] || \
    fail "bundled wout header field 2 is not a positive NS (got $original_ns)"
awk 'NR == 3 { $2 = 0 } { print }' "$wout_input" > "$nonpositive_ns_input"
mutated_ns=$(awk 'NR == 3 { print $2; exit }' "$nonpositive_ns_input")
[[ "$mutated_ns" == 0 ]] || \
    fail "non-positive-NS fixture did not set header field 2 to 0"
[[ "$(wc -l < "$nonpositive_ns_input")" == "$(wc -l < "$wout_input")" ]] || \
    fail "non-positive-NS fixture changed the input line count"
printf 'fixture: bundled wout NS=%s -> non-positive-NS probe NS=%s\n' \
    "$original_ns" "$mutated_ns"

run_success() {
    local name=$1
    local converter=$2
    local run_dir="$scratch_dir/$name-success"
    local status

    mkdir -- "$run_dir"
    cp -- "$wout_input" "$run_dir/fort.8"
    set +e
    (
        cd -- "$run_dir"
        "$converter" > stdout.txt 2> stderr.txt
    )
    status=$?
    set -e
    [[ "$status" == 0 ]] || {
        cat "$run_dir/stdout.txt" "$run_dir/stderr.txt" >&2
        fail "$name normal conversion exited $status"
    }
    [[ -s "$run_dir/fort.18" ]] || fail "$name normal conversion produced no fort.18"
    if ! cmp -s "$run_dir/fort.18" "$reference_fort18"; then
        fail "$name fort.18 is not byte-identical to the bundled reference"
    fi
    printf 'convert: %s normal input PASS (exact fort.18, %s bytes)\n' \
        "$name" "$(wc -c < "$run_dir/fort.18")"
}

run_lasym_rejection() {
    local name=$1
    local converter=$2
    local run_dir="$scratch_dir/$name-lasym"
    local status

    mkdir -- "$run_dir"
    cp -- "$lasym_input" "$run_dir/fort.8"
    set +e
    (
        cd -- "$run_dir"
        "$converter" > stdout.txt 2> stderr.txt
    )
    status=$?
    set -e
    [[ "$status" != 0 ]] || fail "$name LASYM=T input unexpectedly succeeded"
    [[ ! -e "$run_dir/fort.18" ]] || \
        fail "$name LASYM=T input created fort.18 despite rejection"
    if ! grep -Fq 'does not support LASYM=T' "$run_dir/stdout.txt" \
        && ! grep -Fq 'does not support LASYM=T' "$run_dir/stderr.txt"; then
        cat "$run_dir/stdout.txt" "$run_dir/stderr.txt" >&2
        fail "$name LASYM=T rejection omitted its diagnostic"
    fi
    printf 'convert: %s LASYM=T rejection PASS (status %s, no fort.18)\n' \
        "$name" "$status"
}

run_unequal_mode_count_rejection() {
    local run_dir="$scratch_dir/vmec2terps-unequal-mode-counts"
    local status

    mkdir -- "$run_dir"
    cp -- "$unequal_mode_input" "$run_dir/fort.8"
    set +e
    (
        cd -- "$run_dir"
        "$vmec2terps" > stdout.txt 2> stderr.txt
    )
    status=$?
    set -e
    [[ "$status" != 0 ]] || \
        fail "vmec2terps MPNT != MPNTF input unexpectedly succeeded"
    [[ ! -e "$run_dir/fort.18" ]] || \
        fail "vmec2terps MPNT != MPNTF input created fort.18 despite rejection"
    if ! grep -Fq 'does not support unequal MPNT/MPNTF' "$run_dir/stdout.txt" \
        && ! grep -Fq 'does not support unequal MPNT/MPNTF' "$run_dir/stderr.txt"; then
        cat "$run_dir/stdout.txt" "$run_dir/stderr.txt" >&2
        fail "vmec2terps MPNT != MPNTF rejection omitted its diagnostic"
    fi
    printf 'convert: vmec2terps MPNT != MPNTF rejection PASS (status %s, no fort.18)\n' \
        "$status"
}

run_nonpositive_ns_rejection() {
    local run_dir="$scratch_dir/vmecv92terps-nonpositive-ns"
    local status

    mkdir -- "$run_dir"
    cp -- "$nonpositive_ns_input" "$run_dir/fort.8"
    set +e
    (
        cd -- "$run_dir"
        "$vmecv92terps" > stdout.txt 2> stderr.txt
    )
    status=$?
    set -e
    [[ "$status" != 0 ]] || \
        fail "vmecv92terps NS < 1 input unexpectedly succeeded"
    [[ ! -e "$run_dir/fort.18" ]] || \
        fail "vmecv92terps NS < 1 input created fort.18 despite rejection"
    if ! grep -Fq 'requires NS >= 1' "$run_dir/stdout.txt" \
        && ! grep -Fq 'requires NS >= 1' "$run_dir/stderr.txt"; then
        cat "$run_dir/stdout.txt" "$run_dir/stderr.txt" >&2
        fail "vmecv92terps NS < 1 rejection omitted its diagnostic"
    fi
    printf 'convert: vmecv92terps NS < 1 rejection PASS (status %s, no fort.18)\n' \
        "$status"
}

run_success vmecv92terps "$vmecv92terps"
run_success vmec2terps "$vmec2terps"
run_lasym_rejection vmecv92terps "$vmecv92terps"
run_lasym_rejection vmec2terps "$vmec2terps"
run_unequal_mode_count_rejection
run_nonpositive_ns_rejection

printf 'converter regressions: PASS\n'
