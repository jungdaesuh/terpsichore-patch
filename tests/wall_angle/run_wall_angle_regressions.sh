#!/usr/bin/env bash
# TERPS_WALL_ANGLE=pvi_geom regression: unit map checks, default parity,
# physical-curve agreement and fail-closed CLI cases.  All builds happen in
# a scratch copy so the checked-out srcs/ tree stays clean.
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
fixture_dir="$repo_root/tests/axisymmetric_wall"
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-wallangle.XXXXXX")
trap 'rm -rf -- "$scratch_dir"' EXIT

build_dir="$scratch_dir/srcs"
mkdir -p "$build_dir"
cp -R "$repo_root/srcs/." "$build_dir/"
make -C "$build_dir" clean >/dev/null
make -C "$build_dir" USE_OPENMP="${USE_OPENMP:-0}" >/dev/null
make -C "$build_dir" USE_OPENMP="${USE_OPENMP:-0}" lib >/dev/null
read -r -a test_fflags <<< "${FFLAGS:--fdefault-real-8 -O3 -fbacktrace -fbounds-check}"
if [[ "${USE_OPENMP:-0}" == "1" ]]; then
  test_fflags+=(-fopenmp)
fi
"${F90:-gfortran}" "${test_fflags[@]}" -I"$build_dir" \
  "$repo_root/tests/wall_angle/test_wall_angle.f90" \
  "$build_dir/libterpsichore.a" -o "$scratch_dir/test_wall_angle"
(cd "$scratch_dir" && ./test_wall_angle)

solver="$build_dir/tpr_ap.x"
test -x "$solver"

# Adapt the SPARC-class axisymmetric fixture from its conformal NOWALL=-1
# wall to an explicit circular NOWALL=1 wall centred on the PVI.
make_deck() {
  awk -v nowall="$1" -v ivac="$2" -v awall="$3" -v ewall="$4" \
      -v dwall="$5" -v gwall="$6" -v drwal="$7" -v dzwal="$8" \
      -v npwall="${9}" '
    /^C[ ]+NJ[ ]+NK[ ]+IVAC/ {print; getline; \
      if (ivac != 32) { \
        if (!sub(/   32 12000/, "    " ivac " 12000")) exit 1 \
      } \
      print; next}
    /^C[ ]+PVAC/ {print; getline; \
      printf "%12.4e%12.4e%12.4e%12.4e%12.4e%12.4e%5s%2d\n", \
        1.6001, 0.0, 1.0, 0.0, 0.25, 1.6001, "", nowall; next}
    /^C[ ]+AWALL/ {print; getline; \
      printf "%12.4e%12.4e%12.4e%12.4e%12.4e%12.4e%5s%2d\n", \
        awall, ewall, dwall, gwall, drwal, dzwal, "", npwall; next}
    {print}
  ' "$fixture_dir/axisym_wall.data"
}

case_dir="$scratch_dir/case"
mkdir -p "$case_dir"
cp "$fixture_dir/fort.18" "$case_dir/"
make_deck 1 32 1.2000e+00 1.0000e+00 0.0000e+00 1.8500e+00 \
  0.0000e+00 0.0000e+00 0 >"$case_dir/axisym_nowall1.data"

run_case() {
  local label=$1 data=$2 tag=$3 mode=${4:-unset}
  local dir="$scratch_dir/$tag"
  mkdir -p "$dir"
  cp "$fixture_dir/fort.18" "$data" "$dir/"
  set +e
  if [[ "$mode" == unset ]]; then
    (cd "$dir" && env -u TERPS_WALL_ANGLE "$solver" \
        <"$(basename "$data")" >stdout 2>stderr)
  else
    (cd "$dir" && env TERPS_WALL_ANGLE="$mode" "$solver" \
        <"$(basename "$data")" >stdout 2>stderr)
  fi
  local rc=$?
  set -e
  cat "$dir/stdout" "$dir/stderr" >"$dir/combined"
  eval "rc_${tag}=$rc"
  eval "dir_${tag}=\$dir"
  printf '%-28s rc=%s\n' "$label" "$rc"
}

extract_eigen() {
  awk '/EIGENVALUE FROM WP \/ WK =/ {v=$NF} END {print v}' "$1/stdout"
}

run_case default_unset "$case_dir/axisym_nowall1.data" default_unset
run_case default_boozer "$case_dir/axisym_nowall1.data" default_boozer boozer
run_case default_named "$case_dir/axisym_nowall1.data" default_named default
run_case pvi_geom "$case_dir/axisym_nowall1.data" pvi_geom pvi_geom

for tag in default_unset default_boozer default_named; do
  if (( $(eval echo \$rc_$tag) != 0 )); then
    printf '%s failed\n' "$tag" >&2
    tail -20 "$(eval echo \$dir_$tag)/combined" >&2
    exit 1
  fi
  if grep -Fq 'TERPS_WALL_ANGLE=pvi_geom active' \
      "$(eval echo \$dir_$tag)/combined"; then
    printf '%s unexpectedly emitted the pvi_geom compat line\n' "$tag" >&2
    exit 1
  fi
done
e_default=$(extract_eigen "$dir_default_unset")
e_boozer=$(extract_eigen "$dir_default_boozer")
e_named=$(extract_eigen "$dir_default_named")
if [[ "$e_default" != "3.21928133E-03" ]]; then
  printf 'default NOWALL=1 eigenvalue drifted from baseline 3.21928133E-03: got %s\n' \
    "$e_default" >&2
  exit 1
fi
if [[ "$e_default" != "$e_boozer" || "$e_default" != "$e_named" ]]; then
  printf 'default/boozer eigenvalues differ: %s %s %s\n' \
    "$e_default" "$e_boozer" "$e_named" >&2
  exit 1
fi
cmp -s "$dir_default_unset/fort.23" "$dir_default_boozer/fort.23"
cmp -s "$dir_default_unset/fort.23" "$dir_default_named/fort.23"
printf '%-28s PASS (eigenvalue %s, fort.23 bit-identical across unset/boozer/default)\n' \
  default_nowall1 "$e_default"

if (( rc_pvi_geom != 0 )); then
  printf 'pvi_geom deck failed\n' >&2
  tail -20 "$dir_pvi_geom/combined" >&2
  exit 1
fi
if ! grep -Fq 'TERPSICHORE COMPAT: TERPS_WALL_ANGLE=pvi_geom active' \
    "$dir_pvi_geom/combined"; then
  printf 'pvi_geom compat line missing\n' >&2
  exit 1
fi
e_geom=$(extract_eigen "$dir_pvi_geom")
if [[ -z "$e_geom" ]]; then
  printf 'pvi_geom run produced no eigenvalue\n' >&2
  exit 1
fi
if ! awk -v a="$e_default" -v b="$e_geom" '
    BEGIN { d=a-b; if (d<0) d=-d; s=a; if (s<0) s=-s
            r=(s>0)?d/s:0; printf "default=%s pvi_geom=%s relative_diff=%.3e\n",a,b,r
            exit !(r < 1.0e-5) }'; then
  printf 'pvi_geom eigenvalue differs from default by >= 1e-5\n' >&2
  exit 1
fi
printf '%-28s PASS\n' pvi_geom_nowall1

# Thread-count and MALLOC_PERTURB_ byte-identity under pvi_geom.
for spec in "t1_p42:1:42" "t4_p171:4:171"; do
  IFS=: read -r tag nthr perturb <<< "$spec"
  ddir="$scratch_dir/det_$tag"
  mkdir -p "$ddir"
  cp "$fixture_dir/fort.18" "$case_dir/axisym_nowall1.data" "$ddir/"
  (cd "$ddir" && env OMP_NUM_THREADS="$nthr" MALLOC_PERTURB_="$perturb" \
      TERPS_WALL_ANGLE=pvi_geom "$solver" <axisym_nowall1.data >stdout 2>stderr)
done
cmp -s "$scratch_dir/det_t1_p42/fort.23" "$scratch_dir/det_t4_p171/fort.23"
printf '%-28s PASS (fort.23 bit-identical across t=1/MALLOC_PERTURB_=42 vs t=4/171)\n' \
  pvi_geom_determinism

expect_rejected() {
  local label=$1 needle=$2 rc=$3 dir=$4
  if (( rc == 0 )); then
    printf '%-28s FAIL (exit 0)\n' "$label" >&2
    exit 1
  fi
  if ! grep -Fq "$needle" "$dir/combined"; then
    printf '%-28s FAIL (missing receipt %q)\n' "$label" "$needle" >&2
    tail -20 "$dir/combined" >&2
    exit 1
  fi
  printf '%-28s PASS (exit %s)\n' "$label" "$rc"
}

run_case reject_bogus "$case_dir/axisym_nowall1.data" reject_bogus bogus
expect_rejected TERPS_WALL_ANGLE=bogus 'invalid TERPS_WALL_ANGLE=' \
  "$rc_reject_bogus" "$dir_reject_bogus"

run_case reject_spaces "$case_dir/axisym_nowall1.data" reject_spaces "   "
expect_rejected TERPS_WALL_ANGLE=spaces 'invalid TERPS_WALL_ANGLE=' \
  "$rc_reject_spaces" "$dir_reject_spaces"

run_case reject_long "$case_dir/axisym_nowall1.data" reject_long aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa
expect_rejected TERPS_WALL_ANGLE=truncated 'invalid TERPS_WALL_ANGLE value' \
  "$rc_reject_long" "$dir_reject_long"

run_case reject_nowall_m1 "$fixture_dir/axisym_wall.data" reject_nowall_m1 pvi_geom
expect_rejected NOWALL=-1 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_nowall_m1" "$dir_reject_nowall_m1"

make_deck 0 32 1.2000e+00 1.0000e+00 0.0000e+00 1.8500e+00 \
  0.0000e+00 0.0000e+00 0 >"$case_dir/nowall0.data"
run_case reject_nowall0 "$case_dir/nowall0.data" reject_nowall0 pvi_geom
expect_rejected NOWALL=0 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_nowall0" "$dir_reject_nowall0"

make_deck 1 0 1.2000e+00 1.0000e+00 0.0000e+00 1.8500e+00 \
  0.0000e+00 0.0000e+00 0 >"$case_dir/ivac0.data"
run_case reject_ivac0 "$case_dir/ivac0.data" reject_ivac0 pvi_geom
expect_rejected IVAC=0 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_ivac0" "$dir_reject_ivac0"

make_deck 1 32 1.2000e+00 1.0000e+00 0.0000e+00 1.8500e+00 \
  0.0000e+00 0.0000e+00 1 >"$case_dir/npwall1.data"
run_case reject_npwall1 "$case_dir/npwall1.data" reject_npwall1 pvi_geom
expect_rejected NPWALL=1 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_npwall1" "$dir_reject_npwall1"

make_deck 1 32 1.2000e+00 1.0000e+00 0.0000e+00 1.8500e+00 \
  0.0100e+00 0.0000e+00 0 >"$case_dir/drwal.data"
run_case reject_drwal "$case_dir/drwal.data" reject_drwal pvi_geom
expect_rejected DRWAL=0.01 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_drwal" "$dir_reject_drwal"

make_deck 1 32 1.2000e+00 1.0000e+00 0.0000e+00 1.8500e+00 \
  0.0000e+00 0.0100e+00 0 >"$case_dir/dzwal.data"
run_case reject_dzwal "$case_dir/dzwal.data" reject_dzwal pvi_geom
expect_rejected DZWAL=0.01 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_dzwal" "$dir_reject_dzwal"

make_deck 1 32 1.2000e+00 0.0000e+00 0.0000e+00 1.8500e+00 \
  0.0000e+00 0.0000e+00 0 >"$case_dir/ewall0.data"
run_case reject_ewall0 "$case_dir/ewall0.data" reject_ewall0 pvi_geom
expect_rejected EWALL=0.0 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_ewall0" "$dir_reject_ewall0"

make_deck 1 32 1.2000e+00 -1.0000e+00 0.0000e+00 1.8500e+00 \
  0.0000e+00 0.0000e+00 0 >"$case_dir/ewall_neg.data"
run_case reject_ewall_neg "$case_dir/ewall_neg.data" reject_ewall_neg pvi_geom
expect_rejected EWALL=-1.0 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_ewall_neg" "$dir_reject_ewall_neg"

make_deck 1 32 -1.2000e+00 1.0000e+00 0.0000e+00 1.8500e+00 \
  0.0000e+00 0.0000e+00 0 >"$case_dir/awall_neg.data"
run_case reject_awall_neg "$case_dir/awall_neg.data" reject_awall_neg pvi_geom
expect_rejected AWALL=-1.2 'TERPS_WALL_ANGLE=pvi_geom domain' \
  "$rc_reject_awall_neg" "$dir_reject_awall_neg"

# End-to-end CONWAL_GEOM runtime fail-closed path through mtaskb:
# GWALL=0.5 lies outside the PVI, so du/dpol flips sign.
make_deck 1 32 1.2000e+00 1.0000e+00 0.0000e+00 5.0000e-01 \
  0.0000e+00 0.0000e+00 0 >"$case_dir/nonstar.data"
run_case reject_nonstar "$case_dir/nonstar.data" reject_nonstar pvi_geom
expect_rejected non_star_shaped_PVI 'non-monotonic PVI wall angle' \
  "$rc_reject_nonstar" "$dir_reject_nonstar"

printf '%-28s PASS (all wall-angle regressions)\n' suite
