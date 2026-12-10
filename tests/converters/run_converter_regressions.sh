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

below_minimum_ns_input="$scratch_dir/wout_below_minimum_ns.txt"
original_ns=$(awk 'NR == 3 { print $2; exit }' "$wout_input")
[[ "$original_ns" -ge 4 ]] || \
    fail "bundled wout header field 2 is below NS=4 (got $original_ns)"
awk 'NR == 3 { $2 = 3 } { print }' "$wout_input" > "$below_minimum_ns_input"
mutated_ns=$(awk 'NR == 3 { print $2; exit }' "$below_minimum_ns_input")
[[ "$mutated_ns" == 3 ]] || \
    fail "below-minimum-NS fixture did not set header field 2 to 3"
[[ "$(wc -l < "$below_minimum_ns_input")" == "$(wc -l < "$wout_input")" ]] || \
    fail "below-minimum-NS fixture changed the input line count"
printf 'fixture: bundled wout NS=%s -> below-minimum-NS probe NS=%s\n' \
    "$original_ns" "$mutated_ns"

make_header_fixture() {
    local destination=$1
    local field=$2
    local invalid_value=$3
    local label=$4
    local original_value
    local mutated_value

    original_value=$(awk -v header_field="$field" \
        'NR == 3 { print $header_field; exit }' "$wout_input")
    [[ "$original_value" =~ ^-?[0-9]+$ ]] || \
        fail "bundled wout header field $field is not integral ($original_value)"
    awk -v header_field="$field" -v invalid_value="$invalid_value" \
        'NR == 3 { $header_field = invalid_value } { print }' \
        "$wout_input" > "$destination"
    mutated_value=$(awk -v header_field="$field" \
        'NR == 3 { print $header_field; exit }' "$destination")
    [[ "$mutated_value" == "$invalid_value" ]] || \
        fail "$label fixture did not set header field $field to $invalid_value"
    [[ "$(wc -l < "$destination")" == "$(wc -l < "$wout_input")" ]] || \
        fail "$label fixture changed the input line count"
    printf 'fixture: bundled wout %s=%s -> invalid probe %s=%s\n' \
        "$label" "$original_value" "$label" "$mutated_value"
}

nonpositive_nfp_input="$scratch_dir/wout_nonpositive_nfp.txt"
nonpositive_mpnt_input="$scratch_dir/wout_nonpositive_mpnt.txt"
nonpositive_mpntf_input="$scratch_dir/wout_nonpositive_mpntf.txt"
make_header_fixture "$nonpositive_nfp_input" 1 0 NFP
make_header_fixture "$nonpositive_mpnt_input" 5 0 MPNT
make_header_fixture "$nonpositive_mpntf_input" 6 0 MPNTF

nbsets_input="$scratch_dir/wout_nbsets.txt"
nextcur_input="$scratch_dir/wout_nextcur.txt"
original_nbsets=$(awk 'NR == 4 { print $3; exit }' "$wout_input")
original_nextcur=$(awk 'NR == 4 { print $5; exit }' "$wout_input")
[[ "$original_nbsets" == 0 ]] || \
    fail "bundled wout header field 4.3 is not nbsets=0 (got $original_nbsets)"
[[ "$original_nextcur" == 0 ]] || \
    fail "bundled wout header field 4.5 is not nextcur=0 (got $original_nextcur)"
# VMEC writes one NBFLD record between the counts record and the MGRID
# name when NBSETS > 0; the geometry that follows is unchanged, so the
# converted fort.18 must stay byte-identical to the bundled reference.
awk 'NR == 4 { $3 = 1; print; print "           3"; next } { print }' \
    "$wout_input" > "$nbsets_input"
[[ "$(awk 'NR == 4 { print $3; exit }' "$nbsets_input")" == 1 ]] || \
    fail "NBSETS fixture did not set header field 4.3 to 1"
[[ "$(wc -l < "$nbsets_input")" == "$(( $(wc -l < "$wout_input") + 1 ))" ]] || \
    fail "NBSETS fixture did not add exactly one NBFLD record"
printf 'fixture: bundled wout NBSETS=%s -> NBFLD-record probe NBSETS=1\n' \
    "$original_nbsets"

# NEXTCUR > 0 adds EXTCUR/CURLABEL records only after the Mercier block,
# past every record these converters read, so it must be a no-op here.
awk 'NR == 4 { $5 = 1 } { print }' "$wout_input" > "$nextcur_input"
[[ "$(awk 'NR == 4 { print $5; exit }' "$nextcur_input")" == 1 ]] || \
    fail "NEXTCUR fixture did not set header field 4.5 to 1"
[[ "$(wc -l < "$nextcur_input")" == "$(wc -l < "$wout_input")" ]] || \
    fail "NEXTCUR fixture changed the input line count"
printf 'fixture: bundled wout NEXTCUR=%s -> free-boundary probe NEXTCUR=1\n' \
    "$original_nextcur"

run_success() {
    local name=$1
    local converter=$2
    local input=${3:-$wout_input}
    local label=${4:-normal input}
    local run_dir="$scratch_dir/$name-success-${label// /-}"
    local status

    mkdir -- "$run_dir"
    cp -- "$input" "$run_dir/fort.8"
    set +e
    (
        cd -- "$run_dir"
        "$converter" > stdout.txt 2> stderr.txt
    )
    status=$?
    set -e
    [[ "$status" == 0 ]] || {
        cat "$run_dir/stdout.txt" "$run_dir/stderr.txt" >&2
        fail "$name $label conversion exited $status"
    }
    [[ -s "$run_dir/fort.18" ]] || fail "$name $label conversion produced no fort.18"
    if ! cmp -s "$run_dir/fort.18" "$reference_fort18"; then
        fail "$name $label fort.18 is not byte-identical to the bundled reference"
    fi
    printf 'convert: %s %s PASS (exact fort.18, %s bytes)\n' \
        "$name" "$label" "$(wc -c < "$run_dir/fort.18")"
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

run_header_rejection() {
    local name=$1
    local converter=$2
    local input=$3
    local diagnostic=$4
    local label=$5
    local run_dir="$scratch_dir/$name-${label// /-}"
    local status

    mkdir -- "$run_dir"
    cp -- "$input" "$run_dir/fort.8"
    set +e
    (
        cd -- "$run_dir"
        "$converter" > stdout.txt 2> stderr.txt
    )
    status=$?
    set -e
    [[ "$status" != 0 ]] || \
        fail "$name $label input unexpectedly succeeded"
    [[ ! -e "$run_dir/fort.18" ]] || \
        fail "$name $label input created fort.18 despite rejection"
    if ! grep -Fq "$diagnostic" "$run_dir/stdout.txt" \
        && ! grep -Fq "$diagnostic" "$run_dir/stderr.txt"; then
        cat "$run_dir/stdout.txt" "$run_dir/stderr.txt" >&2
        fail "$name $label rejection omitted its diagnostic"
    fi
    printf 'convert: %s %s rejection PASS (status %s, no fort.18)\n' \
        "$name" "$label" "$status"
}

# Exercise both the equilibrium and auxiliary spline products.  A failed
# WRITE may be forgotten by a later successful FLUSH/fsync/CLOSE.
run_output_failure() {
    local name=$1 converter=$2 output=$3 mode=$4
    local run_dir="$scratch_dir/$name-output-$output-$mode"
    local status
    mkdir -- "$run_dir"
    cp -- "$wout_input" "$run_dir/fort.8"
    if [[ "$mode" == full ]]; then
        ln -s /dev/full "$run_dir/fort.$output"
    fi
    set +e
    (
        cd -- "$run_dir"
        if [[ "$mode" == limit ]]; then
            # Blocking SIGXFSZ makes the file limit an ordinary EFBIG
            # WRITE failure rather than a signal-termination test.
            python3 - "$converter" <<'LIMIT'
import os
import resource
import signal
import sys
signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGXFSZ})
resource.setrlimit(resource.RLIMIT_FSIZE, (1048576, 1048576))
os.execv(sys.argv[1], [sys.argv[1]])
LIMIT
        elif [[ "$mode" == short ]]; then
            strace -yy -e trace=write,fsync \
                -e inject=write:retval=1:when=1 -o trace "$converter"
        else
            "$converter"
        fi
    ) > "$run_dir/stdout.txt" 2> "$run_dir/stderr.txt"
    status=$?
    set -e
    [[ "$status" != 0 ]] || fail "$name output failure unexpectedly succeeded"
    grep -Fq 'VMEC converter output writeback failed' \
        "$run_dir/stdout.txt" "$run_dir/stderr.txt" || \
        fail "$name output failure omitted its diagnostic"
    printf 'convert: %s fort.%s %s failure PASS (status %s)\n' \
        "$name" "$output" "$mode" "$status"
}

run_success vmecv92terps "$vmecv92terps"
run_success vmec2terps "$vmec2terps"
run_success vmecv92terps "$vmecv92terps" "$nbsets_input" "NBSETS>0 input"
run_success vmec2terps "$vmec2terps" "$nbsets_input" "NBSETS>0 input"
run_success vmecv92terps "$vmecv92terps" "$nextcur_input" "NEXTCUR>0 input"
run_success vmec2terps "$vmec2terps" "$nextcur_input" "NEXTCUR>0 input"
run_lasym_rejection vmecv92terps "$vmecv92terps"
run_lasym_rejection vmec2terps "$vmec2terps"
run_unequal_mode_count_rejection
run_header_rejection vmecv92terps "$vmecv92terps" \
    "$nonpositive_nfp_input" 'requires NFP >= 1' 'NFP=0'
run_header_rejection vmec2terps "$vmec2terps" \
    "$nonpositive_nfp_input" 'requires NFP >= 1' 'NFP=0'
run_header_rejection vmecv92terps "$vmecv92terps" \
    "$below_minimum_ns_input" 'requires NS >= 4' 'NS=3'
run_header_rejection vmec2terps "$vmec2terps" \
    "$below_minimum_ns_input" 'requires NS >= 4' 'NS=3'
run_header_rejection vmecv92terps "$vmecv92terps" \
    "$nonpositive_mpnt_input" 'requires MPNT >= 1' 'MPNT=0'
run_header_rejection vmec2terps "$vmec2terps" \
    "$nonpositive_mpnt_input" 'requires MPNT >= 1' 'MPNT=0'
run_header_rejection vmecv92terps "$vmecv92terps" \
    "$nonpositive_mpntf_input" 'requires MPNTF >= 1' 'MPNTF=0'

for converter in "$vmecv92terps" "$vmec2terps"; do
    converter_name=$(basename "$converter" .x)
    run_output_failure "$converter_name" "$converter" 18 full
    run_output_failure "$converter_name" "$converter" 73 full
    run_output_failure "$converter_name" "$converter" 18 limit
    if command -v strace >/dev/null; then
        run_output_failure "$converter_name" "$converter" 18 short
        short_trace="$scratch_dir/$converter_name-output-18-short/trace"
        grep -Eq 'write\(.*fort.18>.*INJECTED' "$short_trace" || \
            fail "$converter_name short-write probe missed fort.18"
        grep -Eq 'fsync\(.*fort.18>\) += 0' "$short_trace" || \
            fail "$converter_name short-write probe lacked successful fsync"
    fi
done

printf 'converter regressions: PASS\n'
