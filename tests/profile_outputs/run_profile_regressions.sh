#!/usr/bin/env bash
# Standalone profile outputs and trapped in-process normalization recovery.
set -euo pipefail

test_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "$test_dir/../.." && pwd)
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-profiles.XXXXXX")
trap 'rm -rf -- "$scratch_dir"' EXIT
build_dir="$scratch_dir/build"
mkdir -p "$build_dir"
cp "$repo_root"/srcs/*.f "$repo_root/srcs/Makefile" "$build_dir/"

compiler=${F90:-gfortran}
flags=${FFLAGS:--fdefault-real-8 -O3 -fbacktrace -fbounds-check}
# The same precision and compiler options must be used by solver and host.
read -r -a compile_flags <<< "$flags"
if ! make -s -C "$build_dir" F90="$compiler" FFLAGS="$flags" tpr_ap.x lib \
    >"$scratch_dir/build.log" 2>&1; then
  cat "$scratch_dir/build.log" >&2
  exit 1
fi
for model in 0 1 2 3; do
  python3 "$test_dir/test_profiles.py" --model "$model" \
    --executable "$build_dir/tpr_ap.x" \
    --scratch "$scratch_dir/model$model"
done

# gfortran sets hardware traps in the main program, covering the linked solver
# library too. Inputs contain literal negative/zero volumes, with no invalid
# arithmetic used to manufacture them. The host must survive both rejections.
(
  cd "$build_dir"
  "$compiler" "${compile_flags[@]}" -ffpe-trap=invalid,zero,overflow \
    "$test_dir/test_retry.f90" libterpsichore.a -o "$scratch_dir/retry.x"
)
if ! (cd "$scratch_dir/model0" && "$scratch_dir/retry.x") \
    >"$scratch_dir/retry.log" 2>&1; then
  cat "$scratch_dir/retry.log" >&2
  exit 1
fi
tail -n 1 "$scratch_dir/retry.log"
printf 'profile output regressions: PASS\n'
