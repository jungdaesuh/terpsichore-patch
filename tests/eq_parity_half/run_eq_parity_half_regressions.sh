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
# Regressions for:
#   - TERPS_RADIAL_DERIV=parity_half (Mode D2 parity-consistent axis & PVI)
#   - BOPHYS default 'TERPSICHORE EQ CHECK:' + TERPS_EQ_GATE=strict
#   - Standalone fort.18 checker tpr_eq_check.x
#   - 100% preservation of default (legacy_s) & v1_sqrt_s
#   - OpenMP & allocator determinism under parity_half

set -euo pipefail

test_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "$test_dir/../.." && pwd)
source_dir="$repo_root/srcs"
qas3_deck="$repo_root/QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data"
qas3_f18="$repo_root/QAS3_fx_benchmark/fort.18"

scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-eq-parity.XXXXXX")
trap 'rm -rf -- "$scratch_dir"' EXIT

build_dir="$scratch_dir/srcs"
mkdir -p "$build_dir"
cp -R "$source_dir/." "$build_dir/"

# 1. Verify standalone Makefile targets & libterpsichore.a symbol hygiene
make -C "$build_dir" clean >/dev/null
make -C "$build_dir" USE_OPENMP=1 tpr_eq_check.x >/dev/null
test -x "$build_dir/tpr_eq_check.x"

make -C "$build_dir" clean >/dev/null
make -C "$build_dir" USE_OPENMP=1 "FFLAGS=-fdefault-real-8 -O3 -fbacktrace" -j4 all lib >/dev/null
test -x "$build_dir/tpr_ap.x"
test -x "$build_dir/tpr_eq_check.x"
test -f "$build_dir/libterpsichore.a"

if ar t "$build_dir/libterpsichore.a" | grep -Eqx 'materp_ap\.o|tpr_eq_check_main\.o'; then
  printf 'libterpsichore.a must not carry main-program objects\n' >&2
  exit 1
fi
printf '  PASS: Makefile builds tpr_ap.x, tpr_eq_check.x, and clean libterpsichore.a\n'

# 2. Build & run Fortran unit/in-process driver + FPE-trapped tpr_eq_check_fpe.x
#    Also verify compiling from a directory polluted with a stale tpr_param.mod
#    succeeds because compilation runs inside unit_run with -J/-I isolated.
dbg_dir="$scratch_dir/srcs_dbg"
stale_cwd="$scratch_dir/stale_mod_cwd"
mkdir -p "$dbg_dir" "$scratch_dir/unit_run" "$stale_cwd"
printf 'corrupt stale module file\n' >"$stale_cwd/tpr_param.mod"

cp -R "$source_dir/." "$dbg_dir/"
make -C "$dbg_dir" clean >/dev/null
make -C "$dbg_dir" USE_OPENMP=1 DEBUG_CHECKS=1 \
  "FFLAGS=-fdefault-real-8 -O0 -fbacktrace -fbounds-check -ffpe-trap=invalid,zero,overflow" \
  -j4 lib tpr_eq_check.x >/dev/null
mv "$dbg_dir/tpr_eq_check.x" "$dbg_dir/tpr_eq_check_fpe.x"

read_make_variable() {
  local name=$1
  sed -n "s/^${name}[[:space:]]*?\{0,1\}=[[:space:]]*//p" \
    "$dbg_dir/Makefile" | tail -1 | sed -e 's/#.*$//' -e 's/[[:space:]]*$//'
}
f90=$(read_make_variable F90)
(
  cd "$stale_cwd"
  (
    cd "$scratch_dir/unit_run"
    "$f90" -fdefault-real-8 -O0 -fbacktrace -fbounds-check -fcheck=all \
      -ffpe-trap=invalid,zero,overflow -fopenmp \
      -J"$scratch_dir/unit_run" -I"$dbg_dir" \
      "$test_dir/test_eq_parity_unit.f90" "$dbg_dir/libterpsichore.a" \
      -o "$scratch_dir/unit_run/test_eq_parity_unit.x"
  )
)
printf '  PASS: isolated unit compile ignores stale CWD .mod files\n'

(
  cd "$scratch_dir/unit_run"
  MALLOC_PERTURB_=85 OMP_NUM_THREADS=2 ./test_eq_parity_unit.x
)

# 3. End-to-end Python verifier (QAS3, axisym_wall, high-m plateau, strict gate, tpr_eq_check.x)
python3 "$test_dir/check_eq_parity_half.py" \
  "$repo_root" "$build_dir" "$scratch_dir/e2e" "$dbg_dir/tpr_eq_check_fpe.x"

# 4. OpenMP (t=1 vs t=4) & MALLOC_PERTURB_ (1 vs 85) byte-identity under parity_half
run_det_case() {
  local label=$1
  local threads=$2
  local perturb=$3
  local cdir="$scratch_dir/det_$label"
  mkdir -p "$cdir"
  cp "$qas3_f18" "$cdir/fort.18"
  (
    cd "$cdir"
    TERPS_RADIAL_DERIV=parity_half TERPS_EQ_GATE=strict \
      OMP_NUM_THREADS="$threads" MALLOC_PERTURB_="$perturb" \
      "$build_dir/tpr_ap.x" <"$qas3_deck" >stdout.txt
    grep -v -e 'Timing in ' -e 'Total running time' stdout.txt >stdout.untimed
    TERPS_RADIAL_DERIV=parity_half TERPS_EQ_GATE=strict \
      OMP_NUM_THREADS="$threads" MALLOC_PERTURB_="$perturb" \
      "$build_dir/tpr_eq_check.x" --deck "$qas3_deck" --tsv fort.18 >eq_check.tsv
  )
}

run_det_case "t1_p1" 1 1
run_det_case "t4_p85" 4 85

for prod in fort.16 fort.22 fort.23 stdout.untimed eq_check.tsv; do
  test -s "$scratch_dir/det_t1_p1/$prod"
  test -s "$scratch_dir/det_t4_p85/$prod"
  if ! cmp -s "$scratch_dir/det_t1_p1/$prod" "$scratch_dir/det_t4_p85/$prod"; then
    printf 'parity_half determinism mismatch in %s between (t=1,p=1) and (t=4,p=85)\n' "$prod" >&2
    exit 1
  fi
done
printf '  PASS: OpenMP (t=1 vs t=4) and MALLOC_PERTURB_ byte-identity under parity_half\n'

printf '%s\n' 'Equilibrium parity_half & EQ CHECK regressions passed'
