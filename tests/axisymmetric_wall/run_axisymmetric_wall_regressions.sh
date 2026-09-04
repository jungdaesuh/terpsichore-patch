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
