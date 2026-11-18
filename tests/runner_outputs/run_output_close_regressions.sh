#!/usr/bin/env bash
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-output-close.XXXXXX")
cleanup() { rm -rf -- "$scratch_dir"; }
trap cleanup EXIT

cp "$repo_root/srcs/tpr_modules_ap.f" "$scratch_dir/"
cp "$repo_root/tests/runner_outputs/test_output_close_failure.f90" \
  "$scratch_dir/"

(
  cd "$scratch_dir"
  gfortran -fdefault-real-8 -c tpr_modules_ap.f
  gfortran -fdefault-real-8 -o test_output_close_failure \
    tpr_modules_ap.o test_output_close_failure.f90
)

set +e
"$scratch_dir/test_output_close_failure" \
  >"$scratch_dir/stdout" 2>"$scratch_dir/stderr"
status=$?
set -e

if (( status == 0 )); then
  printf '%s\n' 'output close failure returned status 0' >&2
  exit 1
fi
if ! grep -Fq 'TERPSICHORE ERROR: output writeback failed' \
  "$scratch_dir/stdout"; then
  printf '%s\n' 'output writeback diagnostic was absent' >&2
  cat "$scratch_dir/stdout" "$scratch_dir/stderr" >&2
  exit 1
fi
if ! grep -Fq 'TERPSICHORE output writeback failed' \
  "$scratch_dir/stderr"; then
  printf '%s\n' 'output writeback ERROR STOP was absent' >&2
  cat "$scratch_dir/stdout" "$scratch_dir/stderr" >&2
  exit 1
fi

printf '%s\n' 'Standalone output-close regression passed'

cp "$repo_root/tests/runner_outputs/test_output_record_integrity.f90" \
  "$scratch_dir/"
(
  cd "$scratch_dir"
  gfortran -fdefault-real-8 -o test_output_record_integrity \
    tpr_modules_ap.o test_output_record_integrity.f90
  for removed_bytes in 0 1 4 12 -1; do
    ./test_output_record_integrity "$removed_bytes"
  done
)
printf '%s\n' 'Output record payload/trailer/EOF regressions passed'

cp "$repo_root/tests/runner_outputs/test_output_formatted_failure.f90" \
  "$scratch_dir/"
(
  cd "$scratch_dir"
  gfortran -fdefault-real-8 -o test_output_formatted_failure \
    tpr_modules_ap.o test_output_formatted_failure.f90
  ./test_output_formatted_failure
  if command -v strace >/dev/null; then
    set +e
    strace -yy -e trace=write,fsync -e inject=write:error=ENOSPC:when=1+ \
      -o formatted-trace ./test_output_formatted_failure >formatted-stdout 2>formatted-stderr
    status=$?
    set -e
    (( status != 0 )) || { echo 'formatted lost writes reported success' >&2; exit 1; }
    grep -Fq 'TERPSICHORE output writeback failed' formatted-stderr
    grep -Eq 'fsync\(.*formatted-output>\) += 0' formatted-trace
  fi
)
printf '%s\n' 'Formatted regular-file lost-write regression passed'

# Reuse an explicitly supplied production solver, or build the same entry
# point the user runs.  Keep all generated files in this script's scratch.
solver=${TERPSICHORE_TEST_SOLVER:-}
if [[ -z "$solver" ]]; then
  mkdir "$scratch_dir/build"
  cp "$repo_root"/srcs/*.f "$repo_root/srcs/Makefile" "$scratch_dir/build/"
  make -C "$scratch_dir/build" >"$scratch_dir/build.log" 2>&1
  solver="$scratch_dir/build/tpr_ap.x"
fi
python3 "$repo_root/tests/runner_outputs/check_solver_output_delivery.py" \
  "$solver" "$repo_root/tests/axisymmetric_wall" "$scratch_dir"
