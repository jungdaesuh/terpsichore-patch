# Copyright 2025 SPC-EPFL, Licensed under the Apache License, Version 2.0 (the ["License"](LICENSE))

## Installation and test

### Prerequisites

`gfortran`, GNU `make`, and `python3` >= 3.10 (used by the QAS3 labelled oracle).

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
residual `r_rel = ||Ax - lambda*Bx|| / (|lambda| * ||Bx||)`, which must satisfy
`r_rel <= sqrt(EPSPAM)`. The square root follows from the Rayleigh-quotient
relation for the symmetric definite pencil: the eigenvalue error is quadratic in
the eigenvector error, so an eigenvalue accurate to `EPSPAM` corresponds to a
residual of order `sqrt(EPSPAM)`. Decks whose eigenvalue lies close to marginal
stability have a larger residual for the same `EPSPAM` and may need a tighter
`EPSPAM` to publish. The solver prints both residual lines with the gate value:
the relative residual that gates publication, and the older Frobenius-normalized
backward error, which is retained only as a receipt. The oracle requires both
lines to be present.

Field-specific tolerances:

| Fields | Relative | Absolute |
| --- | ---: | ---: |
| Shift, Rayleigh quotient, normalization eigenvalue, WP, WK | `2e-5` | `1e-9` |
| Eigenvalue from WP/WK, growth rate | `2e-7` | `2e-10` |
| Wall positions | `5e-5` | `5e-5` |
| Selected PARVEC amplitudes | `5e-3` | `5e-8` |

The solver records a fixed seed for its random start vector. This is
reproducible with the same compiler/runtime, but Fortran does not standardize
the random-number algorithm, so exact iteration-count comparisons remain
inappropriate across toolchains. Build products, converter output, solver
output, and comparison scratch files are removed when the test exits.

The QAS3 runner also self-checks its own oracle with five mutations of the
captured output: a timing mutation must still pass, while a nonconvergence
mutation, an eigenvalue perturbation, removal of the residual receipt, and a
negative residual must each fail.

The focused numerical and failure-contract regressions are separate so they
can be run directly while changing the relevant code:

```sh
tests/numerics/run_numerics.sh
tests/failure_paths/run_failure_path_regressions.sh
tests/converters/run_converter_regressions.sh
tests/runner_signals/run_runner_signal_regressions.sh
tests/embedding/run_embedding_regressions.sh
tests/determinism/run_determinism_regressions.sh
```

The numerical suite exercises singular factorization, the Mercier denominator
clamps, and scale-safe generalized eigen-residuals. The failure-path suite
builds once in a disposable workspace, then checks invalid input, bounds,
vacuum propagation, iteration exhaustion, fixed-boundary operation, and
multiple-eigenpair behavior. The converter suite builds both converter CLIs in
a disposable workspace, checks exact `fort.18` equality against the bundled
reference, and verifies that asymmetric input, unequal `MPNT`/`MPNTF` mode
counts, and a non-positive `NS` header dimension are each rejected without
`fort.18`.
The signal-status suite terminates the two long-running regression entry points
it covers — the QAS3 runner and the converter runner only — in a controlled
build stage and requires status 143 plus scratch cleanup.
The embedding suite builds `libterpsichore.a`, links a STELLOPT-shaped driver
against it, and runs three cases in one process to assert the contract below.
The determinism suite checks that the solver serializes nothing it did not
compute. It runs the bundled deck twice in a disposable workspace under two
different `MALLOC_PERTURB_` values — glibc fills freshly allocated bytes with
the complement of that byte, so an allocated-but-never-assigned slot reads back
differently on the two runs — and requires `fort.16`, `fort.22`, `fort.23` and
stdout excluding the wall-clock timing lines to be byte-identical.
Set `TMPDIR` to select the scratch filesystem.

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
standalone `materp` runs the same sequence and terminates nonzero after
`EQINVM`, after `STABIN` and after `MTASKS_AP`.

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
(`LIBSTELL/Sources/STELLOPT/stellopt_globals.f90:22`), so a case that never
reaches `ENERGY` — rejected, nonconverged, or failing the residual gate —
leaves the sentinel in place rather than the previous case's eigenpair.

**Units.** The host owns `iunit_in`, `iunit_16`, `iunit_17`, `iunit_19`,
`iunit_22`, `iunit_23` and `iunit_eq` in `tpr_param` and may point them
anywhere; `iunit_23` is unformatted. The two scratch files `tpr16_dat_pvi` and
`tpr16_dat_wall` are written on hard-wired unit 89 under hard-wired names with
`STATUS='REPLACE'`, so repeated cases in one working directory overwrite them
instead of failing; a host that needs to keep them must copy them out between
cases.

**Deck record.** This tree's `EQINVM` reads an `NJ NK IVAC LSSL LSSD MMAXDF
NMAXDF` record (format 1017, deck line 7 of the bundled deck) that STELLOPT's
shipped decks do not carry. A host must add that record to each deck it writes;
the values the host assigns to the same module variables before the call are
overwritten by it. `MLMNV`, `MLMNB` and `MLMNS` are declared for the host's
benefit and are not read by this tree, which derives `LMNV`, `LMNB` and `LMNS`
from the deck.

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
