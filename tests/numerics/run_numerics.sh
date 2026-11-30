#!/usr/bin/env bash
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-numerics.XXXXXX")
trap 'rm -rf -- "$scratch_dir"' EXIT
cd "$scratch_dir"

gfortran -fdefault-real-8 -O0 -std=legacy \
  -c "$repo_root/srcs/blas3rf90.f" -o "$scratch_dir/blas3rf90.o"
gfortran -fdefault-real-8 -O0 -std=legacy \
  -c "$repo_root/srcs/functions90_it.f" -o "$scratch_dir/functions90_it.o"
gfortran -fdefault-real-8 -O0 -std=legacy \
  "$repo_root/tests/numerics/test_xminv_nonsingular.f90" \
  "$scratch_dir/blas3rf90.o" "$scratch_dir/functions90_it.o" \
  -o "$scratch_dir/test_xminv_nonsingular"
gfortran -fdefault-real-8 -O0 -std=legacy \
  "$repo_root/tests/numerics/test_xminv_singular.f90" \
  "$scratch_dir/blas3rf90.o" "$scratch_dir/functions90_it.o" \
  -o "$scratch_dir/test_xminv_singular"

"$scratch_dir/test_xminv_nonsingular"

set +e
singular_output=$("$scratch_dir/test_xminv_singular" 2>&1)
singular_status=$?
set -e
if [[ "$singular_status" -ne 1 ]]; then
  printf 'XMINV singular case exited %s, expected STOP 1\n%s\n' \
    "$singular_status" "$singular_output" >&2
  exit 1
fi
if [[ "$singular_output" == *AFTER_XMINV* ]]; then
  printf 'XMINV singular case reached code after the factorization failure\n' >&2
  exit 1
fi
printf '%s\n' 'XMINV singular factorization stops before solve/inversion: PASS'

gfortran -fdefault-real-8 -O0 -std=legacy -ffunction-sections \
  -c "$repo_root/srcs/tpr_modules_ap.f" \
  -J"$scratch_dir" -o "$scratch_dir/tpr_modules_ap.o"
gfortran -fdefault-real-8 -O0 -std=legacy \
  -I"$scratch_dir" "$repo_root/tests/numerics/test_mode_product.f90" \
  "$scratch_dir/tpr_modules_ap.o" -o "$scratch_dir/test_mode_product"
"$scratch_dir/test_mode_product"
gfortran -fdefault-real-8 -O0 -std=legacy -ffunction-sections \
  -I"$scratch_dir" -c "$repo_root/srcs/tprgl2_block_ap.f" \
  -o "$scratch_dir/tprgl2_block_ap.o"
gfortran -fdefault-real-8 -O0 -std=legacy -ffunction-sections \
  -c "$repo_root/tests/numerics/test_mercie_hdsqni.f90" \
  -o "$scratch_dir/test_mercie_hdsqni.o"
gfortran -fdefault-real-8 -O0 -std=legacy -Wl,--gc-sections \
  "$scratch_dir/test_mercie_hdsqni.o" \
  "$scratch_dir/tprgl2_block_ap.o" "$scratch_dir/tpr_modules_ap.o" \
  -o "$scratch_dir/test_mercie_hdsqni"
"$scratch_dir/test_mercie_hdsqni"

gfortran -fdefault-real-8 -O0 -std=legacy -ffunction-sections \
  -I"$scratch_dir" -c "$repo_root/srcs/pamera_block_24.f" \
  -o "$scratch_dir/pamera_block_24.o"
gfortran -fdefault-real-8 -O0 -std=legacy -ffunction-sections \
  -I"$scratch_dir" -c "$repo_root/tests/numerics/test_eigresid_scaling.f90" \
  -o "$scratch_dir/test_eigresid_scaling.o"
gfortran -fdefault-real-8 -O0 -std=legacy -Wl,--gc-sections \
  "$scratch_dir/test_eigresid_scaling.o" \
  "$scratch_dir/pamera_block_24.o" "$scratch_dir/blas3rf90.o" \
  "$scratch_dir/functions90_it.o" "$scratch_dir/tpr_modules_ap.o" \
  -o "$scratch_dir/test_eigresid_scaling"
"$scratch_dir/test_eigresid_scaling"

gfortran -fdefault-real-8 -O0 -std=legacy -ffunction-sections \
  -c "$repo_root/srcs/tpr_linalg_native.f" \
  -o "$scratch_dir/tpr_linalg_native.o"
gfortran -fdefault-real-8 -O0 -std=legacy -ffunction-sections \
  -c "$repo_root/srcs/tpr_fourier.f" \
  -o "$scratch_dir/tpr_fourier.o"
gfortran -fdefault-real-8 -O0 -std=legacy -ffunction-sections \
  -I"$scratch_dir" -c "$repo_root/srcs/tprgl5_block_ap.f" \
  -o "$scratch_dir/tprgl5_block_ap.o"
gfortran -fdefault-real-8 -O0 -ffunction-sections \
  -I"$scratch_dir" -c "$repo_root/tests/numerics/test_modelk2_parity.f90" \
  -o "$scratch_dir/test_modelk2_parity.o"
gfortran -fdefault-real-8 -O0 -Wl,--gc-sections \
  "$scratch_dir/test_modelk2_parity.o" \
  "$scratch_dir/tprgl5_block_ap.o" "$scratch_dir/tpr_fourier.o" \
  "$scratch_dir/tpr_linalg_native.o" "$scratch_dir/tpr_modules_ap.o" \
  -o "$scratch_dir/test_modelk2_parity"
"$scratch_dir/test_modelk2_parity"

printf '%s\n' "Numerics regressions passed (scratch: $scratch_dir)"
