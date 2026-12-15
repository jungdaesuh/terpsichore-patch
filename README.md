# Copyright 2025 SPC-EPFL, Licensed under the Apache License, Version 2.0 (the ["License"](LICENSE))
*Unofficial modified version (terpsichore-patch) of SPC-EPFL TERPSICHORE 1.2, not endorsed by SPC-EPFL; changes are listed in [README_tags](README_tags).*

[**Fixes by priority**](FIXES.md) explains which changes can affect numerical results, with short code excerpts and links to the Git diffs.

## Installation and test

### Prerequisites

`gfortran`, GNU `make`, and `python3` >= 3.10 (used by the QAS3 labelled
oracle). `ar` (binutils) is needed for the `libterpsichore.a` target, and
`bash` for every regression script except the QAS3 runner, which is POSIX
`sh`.

### To compile, simply:

```sh
cd srcs
make
```

### To compile and test:

```sh
tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh
```

The QAS3 regression builds `vmecv92terps.x` with
`srcs/Makefile_vmecv92terps` in a disposable source tree, converts the bundled
`QAS3_fx_benchmark/wout_QAS3_fx_cur75_bench.txt` to `fort.18`, and runs
`tpr_ap.x` with the bundled deck. Its labelled oracle ignores timing lines,
requires `1 <= ITERATIONS DONE <= MAX. NUMBER OF ITERATIONS`, requires zero
non-converged X/Y components, checks the discrete negative-pivot and mode
occupancy fields exactly, and checks selected physics fields with these
field-specific tolerances.

Publication of an eigenpair is gated on an eigenvalue-sensitive relative
residual `r_rel = ||Ax - lambda*Bx|| / (|lambda| * ||Bx||)`. By default it must
satisfy `r_rel <= sqrt(EPSPAM)`. The square root follows from the Rayleigh-quotient
relation for the symmetric definite pencil: the eigenvalue error is quadratic in
the eigenvector error, so an eigenvalue accurate to `EPSPAM` corresponds to a
residual of order `sqrt(EPSPAM)`. Decks whose eigenvalue lies close to marginal
stability have a larger residual for the same `EPSPAM` and may need a tighter
`EPSPAM` to publish. The solver prints both residual lines with the gate value:
the relative residual that gates publication, and the older Frobenius-normalized
backward error, which is retained only as a receipt. The oracle requires both
lines to be present.

Setting `TERPS_RELGATE` to a positive finite number changes the publication
limit without changing the iteration tolerance. A larger limit can admit a
result that fails the default check. For both acceptance and rejection the
residual line identifies the active `TERPS_RELGATE` and the nominal
`SQRT(EPSPAM)` on unit 16 and, when enabled, stdout. With an override, the
solver prints the relative residual and both limits with 17 significant
digits. Unset the variable or use `default` for the stock QAS3 benchmark.
Its checker requires the deck's
`EPSPAM = 0.0001`, a limit of `0.01`, and no numeric override.

Field-specific tolerances:

| Fields | Relative | Absolute |
| --- | ---: | ---: |
| Shift, Rayleigh quotient, normalization eigenvalue, WP, WK | `2e-5` | `1e-9` |
| Eigenvalue from WP/WK, growth rate | `2e-7` | `2e-10` |
| Wall positions | `5e-5` | `5e-5` |
| Selected PARVEC amplitudes | `5e-3` | `5e-8` |

The solver records a fixed seed for its random start vector, and the oracle
requires that receipt to read `104729`. This is reproducible with the same
compiler/runtime, but Fortran does not standardize
the random-number algorithm, so exact iteration-count comparisons remain
inappropriate across toolchains. Build products, converter output, solver
output, and comparison scratch files are removed when the test exits.

The QAS3 runner also self-checks its own oracle with seven mutations of the
captured output: a timing mutation must still pass, while a nonconvergence
mutation, an eigenvalue perturbation, removal of both residual receipts, a
negative backward error, a negative relative residual, and a relative residual
above the stock publication limit must each fail. The runner also tests
altered limits and explicit overrides.

The focused numerical and failure-contract regressions are separate so they
can be run directly while changing the relevant code:

```sh
tests/numerics/run_numerics.sh
tests/failure_paths/run_failure_path_regressions.sh
tests/converters/run_converter_regressions.sh
tests/runner_signals/run_runner_signal_regressions.sh
tests/runner_outputs/run_output_close_regressions.sh
tests/embedding/run_embedding_regressions.sh
tests/embedding/run_lambda_recovery.sh
tests/determinism/run_determinism_regressions.sh
tests/coverage/run_coverage_regressions.sh
tests/axisymmetric_wall/run_axisymmetric_wall_regressions.sh
tests/geometry_inputs/run_geometry_input_regressions.sh
tests/profile_outputs/run_profile_regressions.sh
```

The numerical suite exercises singular factorization, large mode-index products,
the Mercier denominator clamps, and scale-safe generalized eigen-residuals. The failure-path suite
builds once in a disposable workspace, then runs 28 mutations — 26 that
must be rejected nonzero at a named diagnostic and 2 that must still complete —
covering deck and equilibrium-header validation, angular/vacuum/radial bounds,
integer-reciprocal field-period consistency and safe mode-index products,
integral in-range equilibrium Fourier modes, mode-table capacity, vacuum
failure propagation, iteration exhaustion, a wall deck whose helical-axis
anchor harmonic is dropped (fails in the vacuum, not at the anchor), the
`IGREEN` scoping, fixed-boundary operation, and rejection of `NEV /= 1` and
`NITMAX = 1`. The axisymmetric-wall suite runs a bundled SPARC-class
tokamak equilibrium with `NOWALL=-1`, which has no `(m=0, |n|=NPER)` harmonic,
and requires the run to complete with the helical-axis wall term skipped and
the eigenvalue within 1e-3 of its reference. It also checks invariance under
adding empty harmonics and toroidal periodicity for unequal vacuum exponents.
The converter suite builds both converter CLIs in
a disposable workspace, checks exact `fort.18` equality against the bundled
reference for the bundled wout and for `NBSETS>0` and `NEXTCUR>0` variants of
it, and verifies that asymmetric input, unequal `MPNT`/`MPNTF` mode counts, and
invalid `NFP`, `NS`, `MPNT`, or `MPNTF` dimensions are rejected without
`fort.18`.
The signal-status suite terminates the two long-running regression entry points
it covers — the QAS3 runner and the converter runner only — in a controlled
build stage and requires status 143 plus scratch cleanup.
The output suite checks write failures on full devices and truncated regular
files. The embedding suite runs a host linked to `libterpsichore.a`. It checks
the result after a change in current regularization, per-case mode counts,
recovery after malformed files, an empty or undersized stability table or a singular
equilibrium solve, and rejection of nonfinite results by its oracle.
The lambda recovery test uses GCC and GNU linker wrappers on Linux to force
allocation, factorization and solve failures on one worker. It checks the
host checkpoint and subsequent recovery with one and two OpenMP threads.
Set `USE_BLAS=1` to run it with OpenBLAS.
The geometry suite compares retained input harmonics to the source file and
both analytic equilibria to their closed-form geometry. The profile suite
checks the exported parallel displacement at flat pressure and exercises
rejection and recovery for invalid plasma volume.
The determinism suite checks that the solver serializes nothing it did not
compute. It runs the bundled deck twice in a disposable workspace under two
different `MALLOC_PERTURB_` values — glibc fills freshly allocated bytes with
the complement of that byte, so an allocated-but-never-assigned slot reads back
differently on the two runs — and requires `fort.16`, `fort.22`, `fort.23` and
stdout excluding the wall-clock timing lines to be byte-identical.
The coverage suite checks verbose single-mode matrix output. It also checks
determinism on branches the bundled deck never enters. It walks the four selectors the deck pins one at a
time off their bundled values — `MODELK` 1, 2 and 3, `NOWALL` -1, -2 and 0,
`LCURRF=9`, and `IVAC=0` — and requires each of the eight cases to exit zero,
publish the eigenpair receipts, keep its published relative eigen-residual at
or under the printed `sqrt(EPSPAM)` publication gate with a finite negative
eigenvalue, and produce byte-identical output under the two `MALLOC_PERTURB_`
fills. Each compared pair is discarded before the next selector runs, bounding
scratch use to one pair instead of retaining all eight pairs until exit.
Set `TMPDIR` to select the scratch filesystem; point it at a disk-backed
directory when `/tmp` is a tmpfs under memory pressure, since a tmpfs that
fills mid-run truncates the solver's output files and shows up as a spurious
determinism failure. The standalone driver explicitly flushes and closes units
16, 17, 19, 22, and 23, checks each descriptor with POSIX `fsync`, and
terminates nonzero if buffered output cannot be written back;
embedding hosts continue to own and close their reassigned units.

### Embedding / repeated in-process runs

TERPSICHORE can be linked into a host that runs many cases in one process.
`make -C srcs lib` builds `libterpsichore.a`, which is every object except the
main program, so the host supplies its own.

The sequence, and STELLOPT's `stellopt_kink.f90` on `develop` as the reference
host, is:

```
call TPRALLOC          ! per-run reset
call EQINVM            ! reads the deck on iunit_in and fort.18 on iunit_eq
call VEQREC
call MTASKB
if (lrun_error) then   ! the host's single checkpoint
   call TPRDEALLOC     ! and move to the next case
else
   call STABIN
   call MTASKA
   call MTASKS_AP
   call TPRDEALLOC
end if
```

`VEQREC`, `MTASKB`, `MTASKA` and `MTASKS_AP` each return immediately when
`lrun_error` is set, so no stage between `EQINVM` and the checkpoint needs its
own test, and no stage terminates the process on a rejected deck. The
standalone `materp` checks for errors after `EQINVM`, `VEQREC`, `MTASKB`,
`STABIN` and `MTASKS_AP`. A singular lambda solve or a failed workspace
allocation in `LAMCAL_TRP` or `LAMNEW` sets `lrun_error` after the workers
finish. The standalone run exits with a nonzero status. A host can discard
the failed case at its checkpoint and proceed with the next case. Other
allocators can still terminate the process.

**Lifecycle.** `TPRALLOC` (no arguments) clears `lrun_error` and arms the
result globals; it allocates nothing, because the array extents come from the
deck. The three array allocators therefore run where those extents exist:
`TPRALLOC_B` at the tail of `EQINVM` (sized by `LMNB`/`LMNL`), `TPRALLOC_A` at
the head of `MTASKA` and `TPRALLOC_S` at the head of `MTASKS_AP` (both sized by
`LMNS`). `TPRDEALLOC` (no arguments) is their single inverse: it releases every
module-scope allocatable in the tree, is guarded by `allocated()` so a
partially built run is safe, and may be called twice. Call it on the rejected
path as well as the completed one — without it the next `EQINVM` fails its
`LFRZ` allocation.

**Results.** After `MTASKS_AP` the host reads `wp_global`, `wk_global`,
`omega_global` and `growth_global` from `tpr_param`. `TPRALLOC` arms all four
with `tpr_result_unset = 1.0E+10`, which is STELLOPT's `bigno`
(`LIBSTELL/Sources/STELLOPT/stellopt_globals.f90:22`), so the host can identify a
rejected case. The solver publishes all four values together after the energy
checks and displacement reconstruction succeed.

**Units.** The host owns `iunit_in`, `iunit_16`, `iunit_17`, `iunit_19`,
`iunit_22`, `iunit_23` and `iunit_eq` in `tpr_param` and may point them
anywhere; `iunit_23` is unformatted. The two scratch files `tpr16_dat_pvi` and
`tpr16_dat_wall` are written on hard-wired unit 89 under hard-wired names with
`STATUS='REPLACE'`, so repeated cases in one working directory overwrite them
instead of failing; a host that needs to keep them must copy them out between
cases.

**Deck record.** The `NJ NK IVAC LSSL LSSD MMAXDF NMAXDF` record (format 1017,
deck line 7 of the bundled deck) is optional, because STELLOPT's shipped decks
do not carry it: `BENCHMARKS/STELLOPT_TEST/TERPSICHORE/terpsichore_input_00` on
`develop` goes straight from the `MM NMIN NMAX MMS NSMIN NSMAX NPROCS INSOL`
record to the Boozer table, and `stellopt_kink.f90` assigns those seven
dimensions into `tpr_param` itself (`:71-80`, `:154-164`).

`EQINVM` decides which shape it has by reading the next deck line as text and
backspacing, rather than by a flag the host would have to set — STELLOPT sets
none:

- a **data line** is the record. It is read exactly as before and overwrites
  whatever the host assigned, so the standalone deck format is unchanged. A
  record that is present but unreadable is rejected (`unreadable dimension
  record`); it is never treated as absent.
- a **comment or blank line** means the record is absent. The host's values
  stand, and `EQINVM` then skips the comment banner to the first line of the
  Boozer table. A host that supplies neither is rejected (`missing dimension
  record`) instead of running on invented dimensions: `NJ`, `NK`, `LSSL`,
  `LSSD`, `MMAXDF` and `NMAXDF` must all be nonzero. `IVAC` is exempt because
  `IVAC=0` is a legal deck — the fixed-boundary path — and is indistinguishable
  from unset.

A comment line is one whose first non-blank character is `C`, `c`, `!`, `*` or
`#`; the deck is read as a file on both paths (redirected onto unit 5
standalone, `OPEN`ed by the host on `iunit_in`), which is what makes the
`BACKSPACE` pushback valid.

`MLMNV`, `MLMNB` and `MLMNS` are declared for the host's benefit and are not
read by this tree, which derives `LMNV`, `LMNB` and `LMNS` from the deck.

## License
The code is open source with Apache 2.0 license, see [`License`](LICENSE)

## Contributing
You are very welcome to contribute to the code, see [`CONTRIBUTING.md`](CONTRIBUTING.md)

## Repository
TERPSICHORE is presently maintained at https://gitlab.epfl.ch/spc/public/terpsichore

## References
* Anderson, D.V., Cooper, W.A., Gruber, R., Merazzi, S., Schwenn, U. (1990). TERPSICHORE: A Three-Dimensional Ideal Magnetohydrodynamic Stability Program. In: Devreese, J.T., Van Camp, P.E. (eds) Scientific Computing on Supercomputers II. Springer, Boston, MA. [https://doi.org/10.1007/978-1-4613-0659-7_8]

## Contact person
Jonathan Graves, SPC-EPFL: jonathan.graves@epfl.ch
