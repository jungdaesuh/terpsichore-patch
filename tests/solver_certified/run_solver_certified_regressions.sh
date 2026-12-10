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
# Regression suite for PAMERA post-factorization failure-exit inertia,
# PAMERA INERTIA CHECK missed-root detection, TERPS_SOLVER_MODE=certified_min
# & certified_enum, TERPS_SIGMA_CEIL_GROWTH, fail-closed input validation
# under -ffpe-trap=invalid,zero,overflow, in-process embedding retry safety,
# and single-match parser regex invariants.

set -euo pipefail

test_dir=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
repo_root=$(CDPATH= cd -- "$test_dir/../.." && pwd -P)
source_dir="$repo_root/srcs"
benchmark_dir="$repo_root/QAS3_fx_benchmark"

scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-solver-certified.XXXXXXXX")
cleanup() {
  cleanup_status=$?
  trap - EXIT
  if [[ ${TPR_KEEP_TEST_SCRATCH:-0} != 1 ]]; then
    rm -rf -- "$scratch_dir"
  fi
  exit "$cleanup_status"
}
trap cleanup EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 131' QUIT
trap 'exit 143' TERM

build_dir="$scratch_dir/srcs"
fortran_run_dir="$scratch_dir/fortran_run"
mkdir -p "$build_dir" "$fortran_run_dir"
cp -R "$source_dir/." "$build_dir/"

make -C "$build_dir" clean >/dev/null
make -C "$build_dir" tpr_ap.x lib >/dev/null

solver="$build_dir/tpr_ap.x"
test -x "$solver"
test -f "$build_dir/libterpsichore.a"

driver="$scratch_dir/test_solver_certified.x"
make -C "$test_dir" BUILD_DIR="$build_dir" DRIVER="$driver" driver >/dev/null
test -x "$driver"

cp "$benchmark_dir/fort.18" "$fortran_run_dir/fort.18"
cp "$benchmark_dir/QAS3_fx_cur_bench_n1.data" "$fortran_run_dir/qas3_good.data"
sed -e '93s/-6.000E-05/-1.000E-06/' \
    -e '93s/1.0000E-04/1.0000E-08/' \
    "$benchmark_dir/QAS3_fx_cur_bench_n1.data" >"$fortran_run_dir/qas3_shift_above.data"
if cmp -s "$fortran_run_dir/qas3_good.data" "$fortran_run_dir/qas3_shift_above.data"; then
  printf 'qas3_shift_above mutation did not modify deck\n' >&2
  exit 1
fi

if ! (
  cd "$fortran_run_dir"
  "$driver" . >driver_stdout.txt 2>driver_stderr.txt
); then
  cat "$fortran_run_dir/driver_stdout.txt" >&2 || true
  cat "$fortran_run_dir/driver_stderr.txt" >&2 || true
  exit 1
fi
cat "$fortran_run_dir/driver_stdout.txt"

# Build OpenMP solver ahead of check_solver_certified.py so both live ST01
# enum verification and t=1 vs t=2 thread-determinism checks use it.
build_omp="$scratch_dir/srcs_omp"
mkdir -p "$build_omp"
cp -R "$source_dir/." "$build_omp/"
make -C "$build_omp" clean >/dev/null
make -C "$build_omp" -j4 USE_OPENMP=1 tpr_ap.x >/dev/null

python3 "$test_dir/check_solver_certified.py" "$repo_root" "$solver" "$scratch_dir" "$build_omp/tpr_ap.x"

# Verify OpenMP 1-thread vs 2-thread invariance on certified_enum outputs & JSON
for t in 1 2; do
  omp_case="$scratch_dir/omp_t$t"
  mkdir -p "$omp_case"
  ln -s "$benchmark_dir/fort.18" "$omp_case/fort.18"
  (
    cd "$omp_case"
    OMP_NUM_THREADS="$t" TERPS_SOLVER_MODE=certified_enum TERPS_SIGMA_CEIL=-1.0e-6 \
      "$build_omp/tpr_ap.x" <"$fortran_run_dir/qas3_shift_above.data" >stdout.txt 2>stderr.txt
  )
  sed -e '/^ Timing in /d' -e '/^ Total running time/d' \
      -e 's/WALL_S=[^ ]*/WALL_S=REDACTED/' "$omp_case/stdout.txt" >"$omp_case/stdout.norm"
  sed -e 's/WALL_S=[^ ]*/WALL_S=REDACTED/' "$omp_case/fort.16" >"$omp_case/fort.16.norm"
  sed -e 's/"wall_s": [0-9.]*/"wall_s": 0.000/' \
      "$omp_case/certified_enum_roots.json" >"$omp_case/certified_enum_roots.json.norm"
done
cmp -s "$scratch_dir/omp_t1/stdout.norm" "$scratch_dir/omp_t2/stdout.norm"
cmp -s "$scratch_dir/omp_t1/fort.16.norm" "$scratch_dir/omp_t2/fort.16.norm"
cmp -s "$scratch_dir/omp_t1/certified_enum_roots.json.norm" \
       "$scratch_dir/omp_t2/certified_enum_roots.json.norm"
cmp -s "$scratch_dir/omp_t1/fort.22" "$scratch_dir/omp_t2/fort.22"
cmp -s "$scratch_dir/omp_t1/fort.23" "$scratch_dir/omp_t2/fort.23"
printf '  PASS: OpenMP t=1 vs t=2 byte-identical certified_enum outputs & JSON\n'

printf '%s\n' 'Solver certified regressions passed'
