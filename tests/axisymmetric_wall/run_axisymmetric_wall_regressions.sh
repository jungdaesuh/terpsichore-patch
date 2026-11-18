#!/usr/bin/env bash
# NOWALL=-1 on an axisymmetric equilibrium (F-26).
#
# An axisymmetric (NFP=1, n=0 only) Boozer table has no (m=0, |n|=NPER)
# harmonic, so the helical-axis wall modulation in PLAVAC has no anchor.  The
# solver must skip that term and complete: rejecting the deck would make
# NOWALL=-1 unusable for every tokamak.  The fixture is a SPARC-class
# fixed-current VMEC2000 equilibrium (q_edge = 1.6, conformal wall b/a = 1.2,
# DSVAC = b/a - 1, EPSPAM = 1e-6 because the n=1 external kink here sits close
# to marginal stability and must clear the r_rel <= sqrt(EPSPAM) gate).
# The reference eigenvalue was produced by this tree and agrees to 4e-4
# (relative) with an independently patched tag-1.2 build that skips the same
# term.
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
fixture_dir="$repo_root/tests/axisymmetric_wall"
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-axisym.XXXXXX")
trap 'rm -rf -- "$scratch_dir"' EXIT

build_dir="$scratch_dir/srcs"
case_dir="$scratch_dir/case"
mkdir -p "$build_dir" "$case_dir"
cp -R "$repo_root/srcs/." "$build_dir/"
make -C "$build_dir" clean >/dev/null
make -C "$build_dir" >/dev/null
make -C "$build_dir" lib >/dev/null
read -r -a test_fflags <<< "${FFLAGS:--fdefault-real-8 -O3 -fbacktrace -fbounds-check}"
"${F90:-gfortran}" "${test_fflags[@]}" -I"$build_dir" \
  "$fixture_dir/test_wall_geometry.f90" "$build_dir/libterpsichore.a" \
  -o "$scratch_dir/test_wall_geometry"
cp "$fixture_dir/qas3_pvi.data" "$case_dir/"
(cd "$case_dir" && "$scratch_dir/test_wall_geometry")
"${F90:-gfortran}" "${test_fflags[@]}" \
  "$fixture_dir/check_vacuum_output.f90" -o "$scratch_dir/check_vacuum_output"
solver="$build_dir/tpr_ap.x"
test -x "$solver"

reference_eigenvalue=3.22049281E-03
relative_tolerance=1.0e-3

cp "$fixture_dir/fort.18" "$fixture_dir/axisym_wall.data" "$case_dir/"
set +e
(
  cd "$case_dir"
  "$solver" <axisym_wall.data >stdout 2>stderr
)
status=$?
set -e
cat "$case_dir/stdout" "$case_dir/stderr" >"$case_dir/combined"

if (( status != 0 )); then
  printf 'axisymmetric NOWALL=-1 deck failed with status %s\n' "$status" >&2
  tail -40 "$case_dir/combined" >&2
  exit 1
fi
if grep -Fq 'MISSING M=0 WALL HARMONIC' "$case_dir/combined"; then
  printf 'axisymmetric deck was rejected for the skippable helical-axis wall term\n' >&2
  exit 1
fi
for receipt in \
  'PLASMA-VACUUM INTERFACE AND WALL MIDPLANE POSITIONS' \
  'RELATIVE EIGEN-RESIDUAL |AX-LBX|/(|L||BX|)' \
  'EIGENVALUE FROM WP / WK ='; do
  if ! grep -Fq "$receipt" "$case_dir/stdout"; then
    printf 'axisymmetric deck lacked receipt %q\n' "$receipt" >&2
    exit 1
  fi
done

eigenvalue=$(awk '/EIGENVALUE FROM WP \/ WK =/ {value=$NF} END {print value}' "$case_dir/stdout")
if ! awk -v got="$eigenvalue" -v want="$reference_eigenvalue" -v tol="$relative_tolerance" \
    'BEGIN { d = got - want; if (d < 0) d = -d; exit !(d <= tol * (want < 0 ? -want : want)) }'; then
  printf 'eigenvalue %s outside %s relative of reference %s\n' \
    "$eigenvalue" "$relative_tolerance" "$reference_eigenvalue" >&2
  exit 1
fi
printf '%-24s PASS (eigenvalue %s, reference %s)\n' axisym_nowall_m1 "$eigenvalue" "$reference_eigenvalue"

(cd "$case_dir" && "$scratch_dir/check_vacuum_output" 32)

# Unequal exponents must retain a full toroidal turn and axisymmetric metrics.
# QVAC=1.65 formerly failed with crossing vacuum surfaces on this real deck.
unequal_dir="$scratch_dir/unequal"
mkdir -p "$unequal_dir"
cp "$fixture_dir/fort.18" "$unequal_dir/"
awk '/PARFAC/ { print; getline; printf "%s%12.4e%s\n", substr($0,1,60), 1.65, substr($0,73); next } {print}' \
  "$fixture_dir/axisym_wall.data" > "$unequal_dir/axisym_wall.data"
(cd "$unequal_dir" && "$solver" <axisym_wall.data >stdout 2>stderr)
if ! grep -Fq 'EIGENVALUE FROM WP / WK =' "$unequal_dir/stdout"; then
  printf 'unequal-exponent vacuum deck lacked eigenvalue receipt\n' >&2
  tail -40 "$unequal_dir/stdout" >&2
  exit 1
fi
(cd "$unequal_dir" && "$scratch_dir/check_vacuum_output" 32)
printf '%-24s PASS\n' axisym_unequal_pvac_qvac
