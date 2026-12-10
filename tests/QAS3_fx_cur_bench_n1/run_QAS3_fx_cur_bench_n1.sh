#!/bin/sh
# Copyright 2025 SPC-EPFL
# Modified 2026 in terpsichore-patch; changes listed in README_tags.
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

set -eu

test_dir=$(CDPATH= cd "$(dirname "$0")" && pwd -P)
repo_root=$(CDPATH= cd "$test_dir/../.." && pwd -P)
source_dir="$repo_root/srcs"
benchmark_dir="$repo_root/QAS3_fx_benchmark"
reference_output="$test_dir/QAS3_fx_cur_bench_n1.out_reference"
converter_makefile="Makefile_vmecv92terps"
solver_deck="QAS3_fx_cur_bench_n1.data"
wout_input="wout_QAS3_fx_cur75_bench.txt"

qas3_work_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-qas3.XXXXXXXX")
cleanup() {
    cleanup_status=$?
    trap - 0
    rm -rf "$qas3_work_dir"
    exit "$cleanup_status"
}
trap cleanup 0
trap 'exit 129' 1
trap 'exit 130' 2
trap 'exit 131' 3
trap 'exit 143' 15

# Build in a disposable source copy so the test never removes or overwrites
# generated binaries, objects, or concurrent work in the checkout.
build_source_dir="$qas3_work_dir/srcs"
run_dir="$qas3_work_dir/run"
mkdir "$build_source_dir" "$run_dir"
cp -R "$source_dir/." "$build_source_dir/"

# The converter is a required part of this regression.  Its Makefile target
# writes vmecv92terps.x in the disposable source copy, then the generated
# fort.18 is consumed by the solver below.
make -C "$build_source_dir" -f "$converter_makefile" clean
make -C "$build_source_dir" -f "$converter_makefile"
converter_executable="$build_source_dir/vmecv92terps.x"
test -x "$converter_executable"
cp "$benchmark_dir/$wout_input" "$run_dir/fort.8"
(
    cd "$run_dir"
    "$converter_executable"
)
test -s "$run_dir/fort.18"
cmp "$run_dir/fort.18" "$benchmark_dir/fort.18"

# Build and execute the solver in the same disposable run directory.  A fresh
# directory makes STATUS='NEW' files and solver stdout independent of stale
# artifacts from an earlier invocation.
make -C "$build_source_dir" clean
make -C "$build_source_dir"
cp "$benchmark_dir/$solver_deck" "$run_dir/$solver_deck"
solver_output="$run_dir/QAS3_fx_cur_bench_n1.out"
(
    cd "$run_dir"
    "$build_source_dir/tpr_ap.x" < "$solver_deck" > "$solver_output"
)
test -s "$solver_output"

run_oracle() {
    python3 "$test_dir/check_QAS3_fx_cur_bench_n1.py" "$1" "$reference_output"
}

# Mutation harness.  Each case rewrites the accepted solver stdout, guards
# with cmp that the rewrite actually changed something (so a silently
# non-matching sed cannot turn into a vacuous pass), and then asserts the
# oracle's verdict on the mutant.
mutate() {
    mutation_name=$1
    mutated_output="$run_dir/QAS3_fx_cur_bench_n1.$mutation_name.out"
    shift
    sed "$@" "$solver_output" > "$mutated_output"
    if cmp -s "$solver_output" "$mutated_output"; then
        printf 'QAS3 %s mutation did not change the output\n' "$mutation_name" >&2
        exit 1
    fi
}

expect_rejected() {
    if run_oracle "$mutated_output"; then
        printf 'QAS3 oracle accepted the %s mutation\n' "$mutation_name" >&2
        exit 1
    fi
}

expect_accepted() {
    if ! run_oracle "$mutated_output"; then
        printf 'QAS3 oracle rejected the %s mutation it must ignore\n' \
            "$mutation_name" >&2
        exit 1
    fi
}

run_oracle "$solver_output"

# Wall-clock timing is machine dependent and is deliberately not part of the
# contract.  Rewriting it must not change the verdict.
mutate timing \
    -e 's/\(Total running time[[:space:]]*=[[:space:]]*\)[-+0-9.EeDd]*/\19.999999E+03/'
expect_accepted

# A run that leaves components unconverged is not a published eigenpair.
mutate nonconvergence \
    -e 's/\(NUMBER OF NON CONVERGED X COMPONENTS =[[:space:]]*\)0/\11/'
expect_rejected

# The reported eigenvalue is a regression field: a 1e-3 relative move is far
# outside its 2e-7 contract and must be caught.
mutate eigenvalue \
    -e 's|\(EIGENVALUE FROM WP / WK =[[:space:]]*\)[-+0-9.EeDd]*|\1-4.87548898E-05|'
expect_rejected

# Both residual receipts are mandatory.  An output that simply omits them is
# not a receipt-free pass.
mutate no-residual \
    -e '/NORMALIZED GENERALIZED EIGEN-RESIDUAL/d' \
    -e '/RELATIVE EIGEN-RESIDUAL/d'
expect_rejected

# A residual is a norm.  The oracle must reject a syntactically valid but
# physically impossible negative receipt, rather than treating it as below the
# tolerance.
mutate negative-residual \
    -e 's/\(NORMALIZED GENERALIZED EIGEN-RESIDUAL =[[:space:]]*\)[-+0-9.EeDd]*/\1-1.00000E+00/'
expect_rejected

mutate negative-relative-residual \
    -e 's/\(RELATIVE EIGEN-RESIDUAL |AX-LBX|\/(|L||BX|) =[[:space:]]*\)[-+0-9.EeDd]*/\1-1.00000E+00/'
expect_rejected

# The gate itself: a relative residual above the printed PUBLICATION GATE
# must not be published even when every other field is untouched.  0.5 is the
# value the lambda-doubling source mutation produces.
mutate relative-residual-above-gate \
    -e 's/\(RELATIVE EIGEN-RESIDUAL |AX-LBX|\/(|L||BX|) =[[:space:]]*\)[-+0-9.EeDd]*/\1 5.00000E-01/'
expect_rejected
