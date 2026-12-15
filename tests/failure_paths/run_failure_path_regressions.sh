#!/usr/bin/env bash
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
source_deck="$repo_root/QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data"
source_equilibrium="$repo_root/QAS3_fx_benchmark/fort.18"
scratch_dir=$(mktemp -d "${TMPDIR:-/tmp}/terpsichore-failures.XXXXXX")
trap 'rm -rf -- "$scratch_dir"' EXIT

build_dir="$scratch_dir/srcs"
case_root="$scratch_dir/cases"
mkdir -p "$build_dir" "$case_root"
cp -R "$repo_root/srcs/." "$build_dir/"
make -C "$build_dir" clean >/dev/null
make -C "$build_dir" >/dev/null
solver="$build_dir/tpr_ap.x"
test -x "$solver"

assert_fixture_line() {
  local line_number=$1
  local expected=$2
  local actual
  actual=$(sed -n "${line_number}p" "$source_deck")
  if [[ "$actual" != *"$expected"* ]]; then
    printf 'fixture line %s no longer contains %q: %s\n' \
      "$line_number" "$expected" "$actual" >&2
    exit 1
  fi
}

make_case() {
  local case_name=$1
  shift
  local case_dir="$case_root/$case_name"
  mkdir "$case_dir"
  sed "$@" "$source_deck" >"$case_dir/input.data"
  if cmp -s "$source_deck" "$case_dir/input.data"; then
    printf 'mutation for %s did not change the fixture\n' "$case_name" >&2
    exit 1
  fi
  cp "$source_equilibrium" "$case_dir/fort.18"
}

make_equilibrium_case() {
  local case_name=$1
  shift
  local case_dir="$case_root/$case_name"
  mkdir "$case_dir"
  cp "$source_deck" "$case_dir/input.data"
  sed "$@" "$source_equilibrium" >"$case_dir/fort.18"
  if cmp -s "$source_equilibrium" "$case_dir/fort.18"; then
    printf 'equilibrium mutation for %s did not change the fixture\n' \
      "$case_name" >&2
    exit 1
  fi
}

run_solver() {
  local case_name=$1
  local case_dir="$case_root/$case_name"
  set +e
  (
    cd "$case_dir"
    "$solver" <input.data >stdout 2>stderr
  )
  CASE_STATUS=$?
  set -e
  cat "$case_dir/stdout" "$case_dir/stderr" >"$case_dir/combined"
}

require_failure() {
  local case_name=$1
  local diagnostic=$2
  run_solver "$case_name"
  if (( CASE_STATUS == 0 )); then
    printf '%s unexpectedly exited zero\n' "$case_name" >&2
    exit 1
  fi
  if ! grep -Fq "$diagnostic" "$case_root/$case_name/combined"; then
    printf '%s lacked diagnostic %q\n' "$case_name" "$diagnostic" >&2
    exit 1
  fi
  printf '%-24s PASS (status %s)\n' "$case_name" "$CASE_STATUS"
}

require_success() {
  local case_name=$1
  local receipt=$2
  run_solver "$case_name"
  if (( CASE_STATUS != 0 )); then
    printf '%s failed with status %s\n' "$case_name" "$CASE_STATUS" >&2
    tail -40 "$case_root/$case_name/combined" >&2
    exit 1
  fi
  if ! grep -Fq "$receipt" "$case_root/$case_name/stdout"; then
    printf '%s lacked success receipt %q\n' "$case_name" "$receipt" >&2
    exit 1
  fi
  printf '%-24s PASS (status 0)\n' "$case_name"
}

assert_fixture_line 4 '14   -10   +10'
assert_fixture_line 7 '91    73    16  4920  1065'
assert_fixture_line 47 '0.6500e-00'
assert_fixture_line 50 '6.5000e+00'
assert_fixture_line 57 'NSTA =      3'
assert_fixture_line 93 '1   1500  -6.000E-05  1.0000E-04      0'

make_case equilibrium_mm_101 -e '4s/^[[:space:]]*14/        101/'
require_failure equilibrium_mm_101 'invalid equilibrium mode bound'

mkdir "$case_root/radial_deriv_bogus"
cp "$source_deck" "$case_root/radial_deriv_bogus/input.data"
cp "$source_equilibrium" "$case_root/radial_deriv_bogus/fort.18"
TERPS_RADIAL_DERIV=bogus require_failure radial_deriv_bogus \
  'invalid TERPS_RADIAL_DERIV value'

for bad_gate in bogus 0 -1e-5 '1e-5 extra' '1e-5/2' NaN; do
  slug=${bad_gate//[^a-zA-Z0-9]/_}
  mkdir "$case_root/relgate_${slug}"
  cp "$source_deck" "$case_root/relgate_${slug}/input.data"
  cp "$source_equilibrium" "$case_root/relgate_${slug}/fort.18"
  TERPS_RELGATE="$bad_gate" require_failure "relgate_${slug}" \
    'invalid TERPS_RELGATE value'
done

make_case modelk_5 -e '55s/MODELK =      0/MODELK =      5/'
require_failure modelk_5 'invalid MODELK'

make_case insol1_v1_sqrt_s \
  -e '4s/^[[:space:]]*14   -10   +10/         14     0     0/' \
  -e '4s/     1     0$/     1     1/' \
  -e '7s/    73    16/     1     0/' \
  -e '47s/1.6001e+00/1.0000e+00/' \
  -e '57s/NSTA =      3/NSTA =      1/'
TERPS_RADIAL_DERIV=v1_sqrt_s require_failure insol1_v1_sqrt_s \
  'incompatible radial derivative mode for INSOL=1'

make_case nj_zero -e '7s/^[[:space:]]*91/          0/'
require_failure nj_zero 'invalid angular grid dimensions'

make_case nk_zero -e '7s/    73    16/     0    16/'
require_failure nk_zero 'invalid angular grid dimensions'

make_case ivac_negative -e '7s/    16  4920/    -1  4920/'
require_failure ivac_negative 'invalid vacuum grid size'

make_equilibrium_case nrho_three \
  -e '1s/  94  65   9/  94   3   9/'
require_failure nrho_three 'invalid equilibrium radial dimension'

make_equilibrium_case enm1_zero \
  -e '1s/3.33333E-01/0.00000E+00/'
require_failure enm1_zero 'invalid equilibrium field period'

make_equilibrium_case enm1_nonreciprocal \
  -e '1s/3.33333E-01/6.00000E-01/'
require_failure enm1_nonreciprocal 'nonreciprocal equilibrium field period'

make_equilibrium_case nper_mode_overflow \
  -e '1s/3.33333E-01/1.00000E-08/' \
  -e '4s/3.00000000000000E+00/3.00000000000000E+09/'
require_failure nper_mode_overflow \
  'equilibrium field period overflows mode indices'

make_equilibrium_case xm_out_of_range \
  -e '2s/0.00000000000000E+00/1.01000000000000E+02/'
require_failure xm_out_of_range 'invalid equilibrium Fourier M mode'

make_equilibrium_case xm_nonintegral \
  -e '2s/0.00000000000000E+00/5.00000000000000E-01/'
require_failure xm_nonintegral 'nonintegral equilibrium Fourier M'

make_equilibrium_case xn_out_of_range \
  -e '4s/3.00000000000000E+00/9.90000000000000E+01/'
require_failure xn_out_of_range 'invalid equilibrium Fourier N mode'

make_equilibrium_case xn_nonintegral \
  -e '4s/3.00000000000000E+00/1.00000000000000E+00/'
require_failure xn_nonintegral 'nonintegral equilibrium Fourier N'

# Zero the constant sigma coefficient on the first physical surface.
make_equilibrium_case singular_lambda \
  -e '191s/1.00000000000000E+00/0.00000000000000E+00/'
require_failure singular_lambda 'LAMNEW: singular linear system'
grep -Fq 'equilibrium reconstruction failed' "$case_root/singular_lambda/combined"
if grep -Eq 'BOPHYS, RECONSTRUCTED|EIGENVALUE FROM WP / WK|GROWTH RATE' \
    "$case_root/singular_lambda/stdout"; then
  printf 'singular_lambda continued past equilibrium reconstruction\n' >&2
  exit 1
fi

make_case qonax_zero -e '47s/0.6500e-00/0.0000e+00/'
require_failure qonax_zero 'invalid QONAX'

make_case nsta_zero -e '57s/NSTA =      3/NSTA =      0/'
require_failure nsta_zero 'invalid NSTA'

# IGREEN only reaches the solver on the fixed-boundary path (its two reads
# in tprgl5_block_ap.f both sit under ivac.eq.0), so the rejection is scoped
# to IVAC=0 and a free-boundary deck carrying a stale IGREEN=1 must still run.
make_case igreen_unsupported \
  -e '7s/    16  4920/     0  4920/' \
  -e '93s/      0      0$/      1      0/'
require_failure igreen_unsupported 'Green vacuum operator is unavailable'

make_case igreen_inert_ivac -e '93s/      0      0$/      1      0/'
require_success igreen_inert_ivac 'NORMALIZED GENERALIZED EIGEN-RESIDUAL'

make_case nev_zero -e '93s/^[[:space:]]*1   1500/      0   1500/'
require_failure nev_zero 'invalid NEV'

make_case nitmax_zero -e '93s/   1500/      0/'
require_failure nitmax_zero 'invalid NITMAX'

make_case nitmax_one -e '93s/1   1500/1      1/'
require_failure nitmax_one 'NITMAX=1 selects CONTROL'
if grep -Eq 'EIGENVALUE FROM WP / WK|GROWTH RATE' \
    "$case_root/nitmax_one/stdout"; then
  printf 'nitmax_one published an eigenpair despite the CONTROL path\n' >&2
  exit 1
fi

make_case epspam_zero -e '93s/1.0000E-04/0.0000E+00/'
require_failure epspam_zero 'invalid EPSPAM'

make_case lssl_too_small -e '7s/  4920/     1/'
require_failure lssl_too_small 'lambda mode table is undersized'

# The Boozer table occupies deck lines 13-33 (N=-10..10), each row a
# fixed-width run of 37 0/1 flags in columns 7-79 followed by its N label.
# Blanking every row but N=0 and N=1 leaves 30 Boozer modes once the M>MM=14
# columns are discarded, below the LMNV=94 equilibrium modes, while keeping
# the (M,N)=(0,0) flag on line 23 set so the axis check does not fire first.
assert_fixture_line 13 '0 1 1 1'
assert_fixture_line 33 '1 1 1 1'
blank_boozer_row=$(printf '0 %.0s' $(seq 37) | sed 's/ $//')
make_case boozer_table_too_small \
  -e "13,22s/^\\(.\\{6\\}\\).\\{73\\}/\\1$blank_boozer_row/" \
  -e "25,33s/^\\(.\\{6\\}\\).\\{73\\}/\\1$blank_boozer_row/"
require_failure boozer_table_too_small 'Boozer table is too small'
if grep -Fq 'Boozer table lacks the axis mode' \
    "$case_root/boozer_table_too_small/combined"; then
  printf 'boozer_table_too_small tripped the axis-mode check instead\n' >&2
  exit 1
fi

assert_fixture_line 62 '0 1 1 1 1 1'
assert_fixture_line 90 '1 1 1 1 1 1'
zero_stability_flags=$(printf ' 0%.0s' {1..56})
make_case stability_table_empty \
  -e "62,90s/^\(.\{5\}\).\{112\}/\1$zero_stability_flags/"
require_failure stability_table_empty 'stability mode table is empty'

make_case wall_intersection -e '50s/6.5000e+00/0.5000e+00/'
require_failure wall_intersection 'vacuum stage failed'
if grep -Fq 'BOPHYS, RECONSTRUCTED' "$case_root/wall_intersection/stdout"; then
  printf 'wall_intersection reached BOPHYS after VACMET failure\n' >&2
  exit 1
fi

make_case iteration_exhaustion \
  -e '93s/   1500/      2/' \
  -e '93s/1.0000E-04/1.0000E-20/'
require_failure iteration_exhaustion 'INVERSE ITERATION DID NOT CONVERGE'
if grep -Eq 'RAYLEIGH QUOTIENT|PARVEC:' \
    "$case_root/iteration_exhaustion/stdout"; then
  printf 'iteration_exhaustion published eigenvalue or PARVEC output\n' >&2
  exit 1
fi

# NOWALL=-1 with the (m=0, |n|=NPER) anchor dropped from this helical
# equilibrium (deck row N=1 is n=NPER=3).  The helical-axis wall term is skipped
# rather than rejected (F-26; the axisymmetric success case lives in
# tests/axisymmetric_wall), and the run then fails for the real reason: without
# its main helical harmonic the QAS3 boundary self-intersects in the vacuum.
assert_fixture_line 24 '1 1 1 1 1 1'
make_case missing_wall_anchor \
  -e '47s/     +1$/     -1/' \
  -e '24s/^[[:space:]]*1/      0/'
require_failure missing_wall_anchor 'VACUUM PSEUDO-SURFACES INTERSECT'
if grep -Fq 'MISSING M=0 WALL HARMONIC' "$case_root/missing_wall_anchor/combined"; then
  printf 'missing_wall_anchor was rejected for a skippable wall term\n' >&2
  exit 1
fi

# The fixed-boundary eigenvalue sits close to marginal stability, so its
# relative eigen-residual is about 340*EPSPAM (3.4e-2 at 1e-4, 3.3e-4 at
# 1e-6); the publication gate r_rel <= sqrt(EPSPAM) therefore needs 1e-6.
make_case fixed_boundary_qvac \
  -e '7s/    16  4920/     0  4920/' \
  -e '47s/1.6001e+00     +1$/0.5000e+00     +1/' \
  -e '93s/1.0000E-04/1.0000E-06/'
require_success fixed_boundary_qvac 'NORMALIZED GENERALIZED EIGEN-RESIDUAL'

make_case two_eigenpairs -e '93s/^[[:space:]]*1   1500/      2   1500/'
require_failure two_eigenpairs 'invalid NEV'
if grep -Eq 'RAYLEIGH QUOTIENT|PARVEC:|NORMALIZED GENERALIZED EIGEN-RESIDUAL' \
    "$case_root/two_eigenpairs/stdout"; then
  printf 'two_eigenpairs published eigenpair output despite rejection\n' >&2
  exit 1
fi

printf '%s\n' 'Failure-path regressions passed'
