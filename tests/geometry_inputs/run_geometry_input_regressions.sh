#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$here/../.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-geometry.XXXXXX")
if [[ ${TPR_KEEP_TEST_SCRATCH:-0} != 1 ]]; then
  trap 'rm -rf -- "$scratch"' EXIT
fi
printf 'Geometry scratch: %s\n' "$scratch"
mkdir -p "$scratch/build" "$scratch/run"
cp -R "$repo/srcs/." "$scratch/build/"
make -C "$scratch/build" clean >/dev/null
make -C "$scratch/build" lib FFLAGS='-fdefault-real-8 -O1 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow' >"$scratch/build.log" 2>&1
(cd "$scratch/build"; gfortran -fdefault-real-8 -O1 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow \
  -I"$scratch/build" -o "$scratch/test_geometry" "$here/test_geometry_inputs.f90" "$scratch/build/libterpsichore.a")
python3 "$here/make_decks.py" "$repo/QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data" "$scratch/run"
cp "$repo/QAS3_fx_benchmark/fort.18" "$scratch/run/fort.18"
for case in source_high_m source_high_n wide_mapping solovev_radius solovev_flux solovev_3d_mapping invalid_selector solovev_small_mapping; do
  selector=0
  case "$case" in solovev_radius) selector=1;; solovev_flux|solovev_3d_mapping) selector=2;; invalid_selector|solovev_small_mapping) selector=-1;; esac
  mkdir -p "$scratch/run/$case"
  ln -s ../fort.18 "$scratch/run/$case/fort.18"
  (cd "$scratch/run/$case"; "$scratch/test_geometry" "../$case.data" "$selector" >"$case.stdout" 2>"$case.stderr") || {
    cat "$scratch/run/$case/$case.stdout" "$scratch/run/$case/$case.stderr" >&2; exit 1;
  }
  grep -E 'PRESERVED|PASSED|REJECTED' "$scratch/run/$case/$case.stdout"
  if [[ $case == invalid_selector ]]; then
    grep -Fq 'INSOL must be 0, 1 or 2' "$scratch/run/$case/geometry.log"
  elif [[ $case == solovev_small_mapping ]]; then
    grep -Fq 'Boozer table is too small' "$scratch/run/$case/geometry.log"
  fi
done
printf 'Geometry input regressions passed\n'
