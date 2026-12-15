#!/usr/bin/env bash
# GNU/Linux test. The linker wraps only this executable's calls.
set -euo pipefail
ulimit -c 0
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/terps-lambda.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
cd "$scratch"
cp -r "$root/srcs" build
make -C build clean
make -C build USE_OPENMP=1 USE_BLAS="${USE_BLAS:-0}" lib
libs=()
if [[ ${USE_BLAS:-0} == 1 ]]; then
    libs=(-lopenblas)
fi
gcc -std=c11 -Wall -Wextra -O2 -fopenmp -c "$here/lambda_faults.c"
gfortran -fopenmp -fbounds-check -fdefault-real-8 -Ibuild \
    "$here/test_lambda_recovery.f90" lambda_faults.o build/libterpsichore.a \
    -Wl,--wrap=malloc,--wrap=tpr_dpotrf_,--wrap=tpr_dsytrf_inertia_,--wrap=tpr_dsytrs_ \
    "${libs[@]}" -o test_lambda

export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=64M
cp "$root/QAS3_fx_benchmark/fort.18" .
cp "$root/QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data" accepted.data
for threads in 1 2; do
    OMP_NUM_THREADS=$threads ./test_lambda "$threads" >output || {
        tail -40 output >&2
        exit 1
    }
    grep -Fx "Lambda recovery passed with threads = $threads" output
    grep '^lambda checkpoint passed' output
done
