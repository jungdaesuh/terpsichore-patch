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
# Output determinism against the allocator.
#
# Every number the solver writes must come from something it computed.  A slot
# that is allocated but never assigned reads back as whatever the allocator
# left in the page, so the same deck can produce different files on two runs of
# the same binary.  glibc's MALLOC_PERTURB_ makes that visible on demand: it
# fills freshly malloc'd bytes with the complement of the given byte, so two
# runs that differ only in MALLOC_PERTURB_ differ exactly where the solver
# serialises memory it never wrote.
#
# This suite runs the bundled QAS3 deck twice under two different
# MALLOC_PERTURB_ values and requires the solver's own products -- the fort.16
# listing, the fort.22 radial profiles, the fort.23 unformatted restart, and
# stdout excluding the wall-clock timing lines -- to be byte-identical.

set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
source_deck="$repo_root/QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data"
source_equilibrium="$repo_root/QAS3_fx_benchmark/fort.18"
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-determinism.XXXXXX")
trap 'rm -rf -- "$scratch_dir"' EXIT

build_dir="$scratch_dir/srcs"
mkdir -p "$build_dir"
cp -R "$repo_root/srcs/." "$build_dir/"
make -C "$build_dir" clean >/dev/null
make -C "$build_dir" >/dev/null
solver="$build_dir/tpr_ap.x"
test -x "$solver"

# The two perturbation bytes are arbitrary but must differ, and neither may be
# zero: MALLOC_PERTURB_=0 disables the fill and would make the comparison
# vacuous.
perturb_a=1
perturb_b=85

run_case() {
  local perturb=$1
  local case_dir="$scratch_dir/perturb_$perturb"
  mkdir "$case_dir"
  cp "$source_deck" "$case_dir/input.data"
  cp "$source_equilibrium" "$case_dir/fort.18"
  (
    cd "$case_dir"
    MALLOC_PERTURB_="$perturb" "$solver" <input.data >stdout 2>stderr
  )
}

# Wall-clock timing is machine dependent and is deliberately not part of any
# output contract, so it is filtered out of the stdout comparison.  fort.16,
# fort.22 and fort.23 carry no timing and are compared byte for byte.
strip_timing() {
  grep -v -e 'Timing in ' -e 'Total running time' "$1" >"$2" || true
}

require_identical() {
  local label=$1
  local left=$2
  local right=$3
  if ! cmp -s "$left" "$right"; then
    printf '%s differs between MALLOC_PERTURB_=%s and MALLOC_PERTURB_=%s\n' \
      "$label" "$perturb_a" "$perturb_b" >&2
    printf 'the solver serialised memory it never assigned\n' >&2
    cmp -l "$left" "$right" | head -5 >&2 || true
    exit 1
  fi
  printf '%-28s PASS (identical under both allocator fills)\n' "$label"
}

run_case "$perturb_a"
run_case "$perturb_b"

dir_a="$scratch_dir/perturb_$perturb_a"
dir_b="$scratch_dir/perturb_$perturb_b"

for product in fort.16 fort.22 fort.23; do
  # A missing or empty product would make the comparison vacuous.
  test -s "$dir_a/$product"
  test -s "$dir_b/$product"
  require_identical "$product" "$dir_a/$product" "$dir_b/$product"
done

strip_timing "$dir_a/stdout" "$dir_a/stdout.untimed"
strip_timing "$dir_b/stdout" "$dir_b/stdout.untimed"
test -s "$dir_a/stdout.untimed"
test -s "$dir_b/stdout.untimed"
require_identical "stdout (without timing)" \
  "$dir_a/stdout.untimed" "$dir_b/stdout.untimed"

printf '%s\n' 'Determinism regressions passed'
