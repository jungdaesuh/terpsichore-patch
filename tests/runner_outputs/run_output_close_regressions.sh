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
