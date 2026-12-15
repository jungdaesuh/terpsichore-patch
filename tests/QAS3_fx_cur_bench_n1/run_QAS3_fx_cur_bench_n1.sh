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

# Each limit must come from the stock deck, even if the residual itself
# passes or both printed limits have been changed consistently.
mutate inflated-gate \
    -e 's/\(PUBLICATION GATE SQRT(EPSPAM) =[[:space:]]*\)[-+0-9.EeDd]*/\11.00000E+00/'
expect_rejected

mutate inflated-tolerance \
    -e 's/\(CONVERGED IF ERROR SMALLER THEN[[:space:]]*\)[-+0-9.EeDd]*/\11.00000E+00/'
expect_rejected

mutate inflated-limits-and-residual \
    -e 's/\(CONVERGED IF ERROR SMALLER THEN[[:space:]]*\)[-+0-9.EeDd]*/\11.00000E+00/' \
    -e 's/\(PUBLICATION GATE SQRT(EPSPAM) =[[:space:]]*\)[-+0-9.EeDd]*/\11.00000E+00/' \
    -e 's/\(RELATIVE EIGEN-RESIDUAL |AX-LBX|\/(|L||BX|) =[[:space:]]*\)[-+0-9.EeDd]*/\15.00000E-01/'
expect_rejected

# A legacy override could still have the default label and even the same
# numeric gate.  Its activation banner disqualifies it as a stock run.
mutate override-banner \
    -e '1i\
 TERPSICHORE COMPAT: TERPS_RELGATE =  1.00000E-02 active'
expect_rejected

# IVAC=0 yields a relative residual above sqrt(EPSPAM) but below 0.1.
# A tight override rejects the ordinary deck despite its stock pass.
loose="$qas3_work_dir/loose"
strict="$qas3_work_dir/strict"
mkdir "$loose" "$strict"
cp "$run_dir/fort.18" "$loose/"
cp "$run_dir/fort.18" "$strict/"
sed '7s/    16  4920/     0  4920/' "$run_dir/$solver_deck" > "$loose/input"
if cmp -s "$run_dir/$solver_deck" "$loose/input"; then
    printf 'QAS3 loose deck sed did not change the solver deck\n' >&2
    exit 1
fi
(
    cd "$loose"
    TERPS_RELGATE=0.1 "$build_source_dir/tpr_ap.x" < input > stdout
)
if (
    cd "$strict" || exit 1
    TERPS_RELGATE=1e-15 "$build_source_dir/tpr_ap.x" \
        < "$run_dir/$solver_deck" > stdout 2> stderr
); then
    printf 'QAS3 unexpectedly passed the tight TERPS_RELGATE\n' >&2
    exit 1
fi

python3 - "$loose" "$strict" <<'PY'
from pathlib import Path
import re
import sys

full_precision = re.compile(r"[-+]?[0-9]\.[0-9]{16}[EeDd][-+][0-9]{3}")
for directory, gate in [(Path(sys.argv[1]), 0.1), (Path(sys.argv[2]), 1e-15)]:
    published = gate == 0.1
    label = "RELATIVE EIGEN-RESIDUAL |AX-LBX|/(|L||BX|)" if published else "RELATIVE RESIDUAL"
    pattern = re.compile(
        re.escape(label) + r" = (\S+) PUBLICATION GATE TERPS_RELGATE = (\S+)"
        r" NOMINAL SQRT\(EPSPAM\) = (\S+)"
    )
    for name in ("stdout", "fort.16"):
        source = directory / name
        text = source.read_text()
        lines = [" ".join(line.split()) for line in text.splitlines()
                 if "PUBLICATION GATE" in line or "RELATIVE RESIDUAL," in line]
        match = pattern.fullmatch(lines[0]) if len(lines) == 1 else None
        if not match or text.count("PAMERA: RELATIVE EIGEN-RESIDUAL FAILED") != int(not published):
            raise SystemExit(f"{source}: incorrect override receipt {lines}")
        for token in match.groups():
            if not full_precision.fullmatch(token):
                raise SystemExit(
                    f"{source}: override receipt lacks full precision: {token!r}"
                )
        residual, active, nominal = map(float, match.groups())
        if active != gate or nominal != 0.01:
            raise SystemExit(f"{source}: incorrect override limits {lines}")
        if not (nominal < residual <= active if published else active < residual <= nominal):
            raise SystemExit(f"{source}: incorrect override decision {lines}")
PY
