# TERPSICHORE 1.2 bug list

_Local review artifact of published tag 1.2. Not an SPC-EPFL document. Whole-tree Crucible audit, 2026-08-29; source/physics correction, 2026-08-30; catalog review with scratch-build probes, 2026-09-02; resolution review and final Crucible PASS, 2026-09-03._

## Resolution status (2026-09-03)

The current implementation worktree addresses all 35 confirmed defects in this
catalog: the 29 confirmed in the original tag-1.2 audit, F-38 and F-39 (both
added 2026-09-03), F-40 (added 2026-09-03 by the selector-coverage sweep, and
like F-39 a defect of the corrected tree as well as of tag 1.2), F-41 (added
2026-09-03 by the output-writeback investigation), and F-20 and
F-21, which were promoted from uncertain after direct verification. F-25's exact catalog allegation is dismissed after
tracing its geometric consumer as dead; the non-9 magnetic-construction current
path remains outside the physics validation evidence. F-34's production
reachability remains uncertain, but its demonstrated publication hazard is
closed by an eigenvalue-sensitive relative eigen-residual gate. The historical tag-1.2
findings below are retained as the before-state and should not be read as claims
about the corrected tree.

This is defect-closure evidence, not a general certification of TERPSICHORE's
physics, convergence for arbitrary equilibria, or publication suitability. The
final Crucible review passed this implementation and its regression evidence
within that explicit claim ceiling.

| Status | Count | IDs |
| --- | ---: | --- |
| **resolved confirmed defects** | 35 | F-01, F-02, F-03, F-04, F-05, F-06, F-07, F-08, F-09, F-10, F-11, F-12, F-13, F-15, F-16, F-17, F-19, F-20, F-21, F-22, F-23, F-24, F-26, F-28, F-29, F-31, F-32, F-33, F-35, F-36, F-37, F-38, F-39, F-40, F-41 |
| **uncertain, not classified as defects** | 1 | F-34 |
| **dismissed or merged** | 17 | F-25 plus the 16 historical dismissed/merged entries |
| **final Crucible verdict** | **PASS** | 2026-09-03; no actionable finding |

### Resolution and disposition matrix

The residual limits in this matrix describe the default configuration.
See the publication gate below for `TERPS_RELGATE`. The historical F-21
repair changed the bounds of the `FVLI` fill loop. The current reader
initializes that diagnostic directly, without the intermediate table.

| IDs | Corrected behavior | Verification |
| --- | --- | --- |
| F-01, F-03, F-04 | Both converters parse the bundled equal-count VMEC 8.52 wout and emit the same `fort.18`. `vmecv92terps` initializes the fine-grid arrays over `MPNTF` and copies coarse geometry by mode identity; that copy now executes unconditionally rather than only when `MPNT /= MPNTF`. Legacy `vmec2terps` rejects unequal `MPNT`/`MPNTF` before geometry reads. Both reject `NFP < 1`, `NS < 4`, and `MPNT < 1` before division or output; `vmecv92terps` additionally rejects `MPNTF < 1`, `MPOL < 1`, and `NTOR < 0` before allocation. | Bundled-wout conversion through both programs produced byte-identical 12,286-line output with SHA-256 `fb7e5cd2c812615f9cb481f1fb39e187f349f39e31f6e858b056725466caa906`, which verifies the equal-count copy path byte-for-byte as an identity. An unequal-count probe verifies `vmec2terps` exits nonzero without `fort.18`; `NFP=0`, `NS=3`, and `MPNT=0` probes do the same for both converters, and an `MPNTF=0` probe covers `vmecv92terps`. The unequal-count `vmecv92terps` copy path is not exercised by any fixture (no unequal-count wout is bundled), so only its equal-count behavior is evidenced. |
| F-02 | Converter linking is platform-neutral on Linux and adds Accelerate only on Darwin. | Linux converter build and link passed; the Darwin branch was inspected but cannot be executed on this host. |
| F-05, F-19, F-35 | The QAS3 runner fails at the first failed stage; signals retain nonzero conventional status; its label-based oracle excludes timing, requires convergence and both residual lines, and checks discrete and numerical physics fields explicitly. | End-to-end QAS3 passed. The runner's seven automated self-mutations of its own captured output behaved as required: the timing mutation still passed, while the nonconvergence mutation, the eigenvalue perturbation, removal of both residual receipts, a negative backward error, a negative relative residual, and a relative residual above the printed publication gate each failed. Controlled TERM probes returned 143 and removed scratch state. |
| F-16 | QAS3 builds and runs `vmecv92terps` on the bundled wout and compares the generated `fort.18` with the shipped equilibrium before solving. | End-to-end QAS3 exercised converter, exact `fort.18` comparison, solver, and oracle. |
| F-36 | The runner uses a `mktemp` workspace with trap cleanup and creates no test artifacts in the checkout. | Repeated runner execution left repository status unchanged; legacy `titi_*` names are classified as generated files. |
| F-07 | PAMERA seeds the full runtime-sized `RANDOM_SEED` vector from fixed seed 104729 and prints a replay receipt. | Same-toolchain replay and QAS3 receipt checks passed. Fortran does not standardize the RNG algorithm, so cross-runtime iteration identity is not claimed. |
| F-15 | Input validation requires `NITMAX >= 2` (`NITMAX = 1` selects the CONTROL path and publishes no eigenpair, so it is rejected) and finite, positive `EPSPAM`; exhausted inverse iteration terminates nonzero before eigenvalue or PARVEC publication. A converged vector must also pass the eigenvalue-sensitive relative residual `r_rel = norm(Ax - lambda*Bx) / (abs(lambda) * norm(Bx))`, gated as `r_rel <= sqrt(EPSPAM)` (the eigenvalue error of the symmetric definite pencil is quadratic in the vector error, so an eigenvalue accurate to `EPSPAM` corresponds to a residual of order `sqrt(EPSPAM)`; a sweep on the fixed-boundary probe deck showed `r_rel` tracking `EPSPAM` with a deck-dependent factor of about 340, so a gate of `r_rel <= EPSPAM` is unsatisfiable there). The older Frobenius-normalized backward error is still printed but only as a receipt. Decks near marginal stability may need a tighter `EPSPAM` to publish. | Permanent regressions reject `NITMAX < 2` and invalid `EPSPAM`, and reject forced two-iteration nonconvergence with no eigenvalue/PARVEC output. The bundled QAS3 deck passes the gate at `r_rel = 8.0e-5` against `sqrt(EPSPAM) = 1e-2`; a mutant that doubles the published eigenvalue gives `r_rel = 0.50` and is rejected (its backward error, 2.1e-9, would have passed the old gate). The fixed-boundary probe publishes at `EPSPAM = 1e-6` (`r_rel = 3.3e-4` against `1e-3`). Production-linked scale tests cover underflow, overflow, subnormal tolerances, and non-finite data. |
| F-08 | The dead post-deallocation `PHIP1` read is removed. | Bounds-checked QAS3 passed. |
| F-09 | Every allocation in `srcs/tprgl0_block_ap.f`, the PAMERA `RANDOM_SEED` seed vector, and both converters now carries `STAT=` and is checked immediately, reporting the allocation owner and status before nonzero termination; allocator locals are explicitly typed. PAMERA's `TMP*` locals are not explicitly deallocated and rely on automatic deallocation at procedure exit. | Restricted-address-space solver and converter probes exited 1 at the causal allocation diagnostic. |
| F-10 | The equilibrium `deallocate` is moved after the eigenloop, so the use-after-free is gone. Independently, `NEV /= 1` is now rejected at input, because the `NEV>1` loop could not deflate: at tag 1.2 the `AL0 = 1.0001*W(IEF)` spectrum shift was commented out (`srcs/mtasks_ap.f:176`) and the only per-pass update, `AL0 = 0.95*max(AL0,ALAM)` (`:248`), re-targeted the same neighbourhood, so a second pass would have republished the same pair. That per-pass update is gone from the current tree along with the dead `NEV>1` branch (F-28); the commented-out shift remains at `srcs/mtasks_ap.f:172`. | The permanent failure-path suite rejects `NEV=2` before solver allocation, with no eigenpair output. |
| F-11 | `QONAX=0` is rejected before division; output labels the derived value as `1/QONAX`. | Zero-QONAX probe exited 1 with the input diagnostic. |
| F-12 | Vacuum-exponent validation is scoped entirely under `IVAC != 0`. | `IVAC=0,QVAC=0.5` completed with status 0. |
| F-13 | Unsupported `IGREEN != 0` is rejected instead of silently selecting a different vacuum model. The rejection is scoped to `IVAC=0`, the fixed-boundary path where the two `IGREEN`-gated branches (`srcs/tprgl5_block_ap.f:409`, `:1025`) can fire; with `IVAC /= 0` the flag is inert and a free-boundary deck carrying a stale `IGREEN=1` runs normally. | Failure-path suite: `IVAC=0, IGREEN=1` exits 1 with the diagnostic; `IVAC=16, IGREEN=1` (bundled deck) completes and publishes. |
| F-20 | Contribution guidance uses the live `Bug Report` and `Feature Request` labels and does not promise a nonexistent CI pipeline. | GitLab project metadata and the empty pipeline list were queried on 2026-09-03; `origin/master` contains no GitLab CI configuration. |
| F-21 | Empty, axis-less, and undersized Boozer mode tables are rejected before allocation/indexing; the enforced invariant is now `LMNB >= LMNV` (it was `LMNV+1` only because the `FVLI` fill loop was bounded by `LMNV`, which is corrected to `LMNL`), and the `fr`/`fz` dummies in `mtaskl`/`INTEXT` now match the `LMNB` allocation. | Sparse-table probes exited 1 before invalid indexing; the checks precede `ML/NL` allocation and fill; `boozer_table_too_small` covers the relaxed gate and the fixes are bit-identical on the bundled deck. |
| F-22 | Equilibrium input plus `EXTINT` and `BOPHYS` use `LFRZ_EQ_MMAX=100` (with width-aware 37-column legacy and 101-column extended Boozer row decoding); stability input and `VFORCE` use `LFRZ_STAB_MMAX=55`. Shared storage is allocated at `0:LFRZ_MMAX` (`MAX(LFRZ_EQ_MMAX,LFRZ_STAB_MMAX)=100`), while the two equilibrium consumers receive explicit `0:LFRZ_EQ_MMAX` sections and `VFORCE`/`PARVEC` use `0:LFRZ_MMAX`. | The failure-path suite rejects equilibrium `MM=101` and `XM=101`; equilibrium `MM <= 100` (both 37-col legacy and 101-col extended decks) and stability `MMS <= 55` checks, a bounds-checked build, and QAS3 pass. Low `MMAXDF` no longer sizes `LFRZ`. For legacy `MM <= 36` decks, the unit-16 `LFRZ` table stays 37 columns wide. |
| F-23 | Fourier difference/sum bounds and LSSL/LSSD capacity are checked before the first table store. | Low-capacity and out-of-range probes exited 1 before mutation. |
| F-24 | `XMINV` changes from the eight-argument interface `AB,N,ND,SCR,DET,EPS,M,MODE` to seven arguments `AB,N,ND,IPVT,DET,M,MODE`, using a typed integer pivot vector and stopping before solve/inversion when `SGEFA` reports singularity. The in-tree `tprgl1_block_ap.f` caller is migrated and declares an explicit interface block for `XMINV` (`srcs/tprgl1_block_ap.f:505-510`, with the `integer, dimension(lmnl) :: IPVT` actual at `:501`), so the association is now checked at compile time. | Conformance rests on that explicit interface block plus the typed `integer :: IPVT` pivot vector it declares, not on a warning flag: the compiler now diagnoses any mismatched call. `XMINV` stops with a message when `SGEFA` reports a singular pivot; a nonsingular inverse/solve test and a singular fail-fast test both passed. Removing `-Wno-argument-mismatch` from `srcs/Makefile` is cleanup only — tag 1.2 also builds without it — and is not evidence of the fix. |
| F-25 | The exact geometric `FPARJP` allegation is dismissed: with `LCURRF=9`, no downstream geometric consumer uses `FPARJP`; `PARJP` is rebuilt from `PARKUR/SIGMAB`. The non-9 magnetic-construction `FPARJP`/`PARJP` path remains outside the physics validation ceiling. | Static consumer trace establishes the dead geometric use. No independent parallel-current oracle with the same normalization was available, so non-9 numerical correctness is not claimed. |
| F-34 | Production reachability remains uncertain. The corrected publication path gates eigenvalue/PARVEC output on the eigenvalue-sensitive relative residual `r_rel = norm(Ax - lambda*Bx) / (abs(lambda) * norm(Bx)) <= sqrt(EPSPAM)`, which fails for a wrong `lambda` even when the vector is unchanged; the older Frobenius-normalized backward error is still printed, but only as a receipt. This closes the demonstrated publication hazard only. `NITMAX = 1` is additionally rejected at input, so the CONTROL path can no longer be entered in place of an eigensolve. | Residual review confirmed the gate is on the publication path. The bundled QAS3 deck passes the gate; a mutant that doubles the published eigenvalue is rejected by it. Production-linked small-pencil tests validate its scale-safe arithmetic. This does not certify the full physical operator, mode identity, lowest eigenvalue, or discretization/convergence. |
| F-31 | The NI denominator clamp tests `hdsqni` itself. | Both asymmetric `hdsq`/`hdsqni` threshold cases passed against independent scalar expectations. |
| F-32, F-33 | Input, allocation, convergence, and propagated internal failures terminate nonzero; `NSTA` is validated before `MOD`. `EQINVM` rejects non-positive angular grids, negative `IVAC`, invalid `NRHO`/`ENM1`, an `ENM1` that is not an integer field-period reciprocal at the converter's `1PE12.5` precision, a field-period count that would overflow stored mode indices or their pairwise sums, out-of-range or nonintegral equilibrium Fourier indices, and an empty stability table before unsafe division or indexing. Products between two already-scaled mode indices, and between a mode index and a toroidal-plane index, are formed by `tpr_mode_product` after converting each operand to solver precision, rather than overflowing in default-integer arithmetic first. Its fixed-capacity equilibrium buffers are allocated on entry, before the header is read; dimension-dependent downstream allocations remain after validation. Normal completion remains status 0. `EQINVM` validation sets `lrun_error` and returns, so the embedding host's only checkpoint (`stellopt_kink.f90:178`, the `lrun_error` test after `MTASKB`) can recover; the standalone program terminates nonzero in `materp` immediately after `EQINVM`. `STABIN` and `PAMERA` now report through `lrun_error` and return as well, so no stage terminates after the host's `MTASKB` checkpoint (F-38); allocation failure keeps `error stop` because it has no recoverable state. The standalone program terminates nonzero at four points in `materp` (after `EQINVM`, after `MTASKB` — the standalone stand-in for the host's checkpoint — after `STABIN`, and after `MTASKS_AP`). Recovering from a return leaves module-scope arrays live and result globals stale, so the retry contract is `TPRALLOC` before the sequence and the argument-less `TPRDEALLOC` after it, on the rejected path as well as after a completed run. | The permanent failure-path suite covers QONAX, NSTA, IGREEN, NEV, NITMAX, EPSPAM, angular/vacuum/radial dimensions, zero, nonreciprocal, and overflow-prone equilibrium field periods, Fourier indices, empty/undersized mode tables, wall propagation, nonconvergence, and fixed-boundary success; a production-module numerical regression covers `30,000,000^2` and `30,000,000*998`, both of which overflow default integer; restricted-address-space probes cover causal allocation failure; the embedding suite runs a rejected deck between two bundled-deck cases in one process. |
| F-41 | The standalone driver explicitly flushes, POSIX-`fsync`s, and closes units 16, 17, 19, 22, and 23 before returning success. The routine is not called by the library path, where the embedding host owns its reassigned units. The selector-coverage runner discards each fully checked output pair before starting the next, bounding scratch use to one pair. | A production-module regression writes buffered output to `/dev/full` and requires the `TERPSICHORE output writeback failed` diagnostic plus nonzero status. The full eight-case coverage suite passes from the quota-constrained `/tmp` after cleanup was made incremental. |
| F-38 | The tree links into STELLOPT's `stellopt_kink.f90` sequence. `TPRALLOC` (per-run reset) and `TPRDEALLOC` (the single inverse of every module-scope allocation) exist with the argument-less forms the host calls; `MLMNV`, `MLMNB`, `MLMNS` and `wp_global`, `wk_global`, `omega_global`, `growth_global` are declared in `tpr_param`, published by `ENERGY` and `MTASKS_AP`, and armed with the sentinel `tpr_result_unset = 1.0E+10` (STELLOPT's `bigno`, `LIBSTELL/Sources/STELLOPT/stellopt_globals.f90:22`) so a rejected case publishes nothing. The array allocators moved to where their extents exist: `TPRALLOC_B` to the tail of `EQINVM`, `TPRALLOC_A` to the head of `MTASKA`. No stage terminates after the host's checkpoint, `PAMERA`'s two `error stop 1` sites return instead, the last literal `write (16,...)` statements use `iunit_16`, and the hard-wired unit-89 scratch files use `STATUS='REPLACE'` with an explicit `close`. `srcs/Makefile` builds `libterpsichore.a` from every object but the main program. The `NJ NK IVAC LSSL LSSD MMAXDF NMAXDF` record is optional: `EQINVM` no longer defaults those seven dimensions, and it decides whether the record is present by reading the next deck line as text and backspacing -- a data line is the record and is read by format 1017 exactly as before, a comment or blank line means the record is absent, the host's assignments stand and the comment banner is skipped to the Boozer table. Detection is by inspection rather than a host-set flag because STELLOPT sets none. Neither half is silent: an unreadable record is rejected (`unreadable dimension record`), and an absent record with any of `NJ`, `NK`, `LSSL`, `LSSD`, `MMAXDF`, `NMAXDF` still zero is rejected (`missing dimension record`); `IVAC` is exempt because `IVAC=0` is the legal fixed-boundary setting. | The embedding suite drives a STELLOPT-shaped loop -- host dimensions, per-case dimensions, one equilibrium unit rewound per case, `TPRALLOC`/`EQINVM`/`VEQREC`/`MTASKB` with no test between them -- for a good deck, a rejected deck, and the good deck again, asserting the four globals against the QAS3 reference at the oracle's own tolerances, the sentinel after the rejection, and that no `fort.16/17/19/22/23` is created when the host moves those streams to units 61-65. Two further cases cover the optional record: case 4 feeds a deck derived from the bundled one by deleting its dimension record with that record's comment header and closing comment (deck lines 6-8), which reproduces `terpsichore_input_00`'s header layout line for line -- title, two comments, the `MM NMIN NMAX ...` record, a five-line comment banner whose middle two lines carry upstream's text verbatim, then the first Boozer row -- and requires the same four globals from the host's assignments alone; case 5 feeds that deck with the host's dimensions cleared and requires `missing dimension record` plus the sentinel. Both are non-vacuous: on the pre-fix tree case 4 dies at `tprgl0_block_ap.f:849` with "Bad value during integer read". The bundled-deck path is byte-identical to the pre-fix build (`fort.16`, `fort.22`, `fort.23`, `tpr16_dat_pvi`, `tpr16_dat_wall` and stdout excluding the timing lines), and every regression suite under `tests/` passes. |
| F-39 | Every value the solver serialises is now a value it computed. The two `RECONSTRUCTED EQUILIBRIUM` listings print `I = 1 ... NI-1`, the range their half-mesh differences actually define, and say so in the header. `PARVEC` zeroes `RMU` before reconstructing it, so the vacuum range `I = NI+1 ... NVI` (and the whole array under `MODELK=1`) is the zero it physically is rather than allocator residue. `METRIC`, `VMTOBO` and `BOPHYS` zero the padding slots of the half-mesh arrays they fill: `R`/`Z`/`BSQ`/`BJAC`/`GTTL`/`GTPL`/`GPPL`/`GSSL`/`GSTL`/`GSPL` at `I=0` (`METRIC`), `FBJAC` at `I=0` (`VMTOBO`), and `BJACS`/`SIGBS` at `I=0` plus `FTPP`/`FPPP` at `I=NI+1` (`BOPHYS`). Twelve of those slots — `RMU` and `R`, `Z`, `BJAC`, `GTTL`, `GSSL`, `GSTL`, `FBJAC`, `BJACS`, `SIGBS`, `FTPP`, `FPPP` — lie inside the `write (iunit_23)` records (`srcs/tprgl0_block_ap.f:2921-2930`); `BSQ`, `GTPL`, `GPPL` and `GSPL` are not serialised on any unit and are zeroed for the same never-assigned reason, not because they reach a file. Both `RECONSTRUCTED EQUILIBRIUM` listings also divide column 4 by the per-row half-mesh volume — `VVPH(I)` (`srcs/tprgl1_block_ap.f:708,711`) and `VPH(I)` (`srcs/tprgl2_block_ap.f:771`) — instead of the scalar left over from the fill loop's last cell. The record layouts of units 16, 22 and 23 are unchanged, so existing post-processors still read them. | `tests/determinism/run_determinism_regressions.sh` runs the bundled deck twice under `MALLOC_PERTURB_=1` and `MALLOC_PERTURB_=85` and requires `fort.16`, `fort.22`, `fort.23` and stdout-without-timing to be byte-identical. It fails on the pre-fix tree (41 bytes of `fort.16`, about 452 kB of `fort.23`, two stdout rows) and passes after. The fix is otherwise inert: the corrected run's stdout is byte-identical to the pre-fix run's outside the two dropped rows and the two added header lines, `fort.17` and `fort.22` are unchanged, and `fort.23` differs only in the twelve pad ranges named above. Every regression suite under `tests/` passes. |
| F-40 | The `NOWALL=0` branch of `mtaskb` defines `rwall`, `rtwall`, `rpwall`, `zwall`, `ztwall`, `zpwall` as zero before `VACMET` reads them, which is the "no prescribed wall" that `NOWALL=0` means. `VACMET`'s unconditional read is unchanged, and so is every path that fills the arrays (`CONWAL` at `NOWALL=1`, `PLAVAC` at `NOWALL=-1`/`-2`), so no output moves on any deck that prescribes a wall. | `tests/coverage/run_coverage_regressions.sh` walks the four selectors off the bundled deck's single point and asserts, for each completing deck, exit status, the eigenpair receipts, the published relative eigen-residual against the solver's own `sqrt(EPSPAM)` gate, and byte-identical `fort.16`/`fort.22`/`fort.23` under two `MALLOC_PERTURB_` fills; the `nowall_0_extrapolated` case carries that determinism assertion for this path. The defect was latent — the residue is multiplied by `ABS(NOWALL)=0` — so there is no failing pre-fix control for it, and the case exists to catch any change that makes the residue reachable. The bundled deck is byte-identical across the change. |
| F-37 | `mtaskb` returns immediately after a failing applicable vacuum stage, and the main program terminates nonzero. The post-`CONWAL` `lrun_error` check is removed as dead code, since `CONWAL` has no failure path that sets it. | Wall-intersection probe exited 1 after `VACMET`; `BOPHYS` was absent. |
| F-26 | `lmnb1` is initialized and resolved only within the `m=0` prefix. When no `(m=0, |n|=NPER)` harmonic exists the axis is not helical, so the helical-axis wall modulation that indexes `lmnb1` is skipped rather than rejected: every axisymmetric (`NFP=1`, `n=0`) equilibrium lacks that harmonic, and rejecting it would make `NOWALL=-1` unusable for tokamaks. The 2026-09-03 tree rejected such decks (`MISSING M=0 WALL HARMONIC`); that was reverted on 2026-09-04. | `tests/axisymmetric_wall/run_axisymmetric_wall_regressions.sh` runs a bundled SPARC-class axisymmetric equilibrium with `NOWALL=-1` (`b/a = 1.2`, `EPSPAM = 1e-6`) and requires completion, the wall-midplane and eigen-residual receipts, no anchor rejection, and the eigenvalue `3.22049E-03` to 1e-3 relative; an independently patched tag-1.2 build that skips the same term gives `3.22175E-03` at `EPSPAM = 1e-4`. The `failure_paths` case `missing_wall_anchor` drops the anchor from the helical QAS3 deck and now fails at `VACUUM PSEUDO-SURFACES INTERSECT` (the boundary without its main helical harmonic self-intersects), never at the anchor. |
| F-06 | Both `newcase` targets remove the correct object idempotently and invoke the configured make implementation; the converter target explicitly recurses through `Makefile_vmecv92terps` rather than accidentally selecting the solver Makefile. | `make newcase` on `srcs/Makefile` was run manually in a clean disposable source tree and passed; it is not automated. The converter regression suite starts clean and automates `Makefile_vmecv92terps`'s `newcase` target. |
| F-17 | NOTICE identifies TERPSICHORE as a 3-D ideal-MHD stability code and links the actual `README_tags` file. | Static link/description check passed. |
| F-28 | `NEV /= 1` is rejected before solver allocation; the dead dense `CHECK` path and the dead `NEV>1` branch with its `RESTOR` call are removed. | `NEV=0` and `NEV=2` probes exited 1 before solver work. |
| F-29 | Both converters reject asymmetric VMEC input explicitly. Both reject `NFP < 1`, `NS < 4`, and `MPNT < 1`; `vmecv92terps` additionally rejects `MPNTF < 1`, `MPOL < 1`, and `NTOR < 0`, while `vmec2terps` rejects unequal `MPNT`/`MPNTF`, all before division, allocation, output, or geometry reads. Both converters also skipped the `NBFLD` record that VMEC writes between the `imse/itse/nbsets/nobd/nextcur/nstore_seq` record and the MGRID file name when `nbsets > 0` (`VMEC2000/Sources/Input_Output/wrout.f`, `IF (nbsets .gt. 0)`), so every later record was read one off for diagnostics-carrying wouts; they now skip it as LIBSTELL's `read_wout_mod.f90` does. `nextcur > 0` needs no handling: its `EXTCUR`/`CURLABEL` records follow the Mercier block, past the last record these converters read. | `LASYM=T`, invalid-header, and unequal-mode-count probes exited 1 and produced no `fort.18`. `nbsets > 0` and `nextcur > 0` fixtures derived from the bundled wout convert to a `fort.18` byte-identical to the shipped reference; removing the skip makes the `nbsets` case fail. |

The converter evidence above is replayed by
`tests/converters/run_converter_regressions.sh`, which builds both converter
CLIs in a `mktemp` workspace, checks byte-identical `fort.18` output against
the bundled reference, and verifies nonzero rejection without `fort.18` for
`LASYM=T`, for unequal `MPNT`/`MPNTF`, and for invalid `NFP`, `NS`, `MPNT`,
or `MPNTF` header dimensions.

### Public behavior and rollback contract

- **Observable changes:** invalid inputs and failed numerical/integrity gates now
  return nonzero; inverse iteration is deterministic on the same runtime and
  publishes a seed/residual receipt; the regression runner uses disposable
  files and a field-aware oracle.
- **Observable changes (deck restrictions):** `NEV` is now restricted to exactly
  `1`, and `NITMAX` must be `>= 2`. Decks that set `NEV > 1` or `NITMAX = 1` were
  previously accepted and are now rejected nonzero; they must be migrated to
  `NEV = 1` and `NITMAX >= 2`.
- **Observable changes (equilibrium restrictions):** `fort.18` inputs require
  `4 <= NRHO <= 997`, a finite `ENM1` consistent with an integer reciprocal
  field period at the converter's six-significant-digit precision, small
  enough that stored mode indices and their pairwise sums fit the default
  integer model, and integral Fourier indices within the solver's
  fixed `M=0:100`, `N=-30:30` source storage. The deck may request a wider
  toroidal range for the lambda solve. The file supplies no lambda coefficients,
  so the input diagnostic starts at zero across the entire deck basis.
  The VMEC converters enforce the matching
  `NFP >= 1`, `NS >= 4`, and positive mode-count header contract before they
  create `fort.18`.
- **Observable changes (publication gate):** by default, a converged eigenpair
  must satisfy `r_rel <= sqrt(EPSPAM)`, where
  `r_rel = norm(Ax - lambda*Bx) / (abs(lambda) * norm(Bx))`.
  A numeric `TERPS_RELGATE` overrides the publication threshold. On acceptance
  and rejection, `OUTRESIDUAL` reports the override and the nominal limit
  separately on `iunit_16` and, when enabled, unit 6. The stock QAS3 checker
  rejects overrides and verifies both limits against the benchmark deck.
- **Observable changes (listings):** the unit-16 `LFRZ` table and the `mboo`
  diagnostics differ from the tag-1.2 captures because `LFRZ` is now sized
  independently of `MMAXDF` (F-22), the two
  `RECONSTRUCTED EQUILIBRIUM` listings print `I = 1 ... NI-1`, say so in
  their header, and divide column 4 by the per-row half-mesh volume rather than
  the fill loop's last scalar (F-39; the column changes only on decks with a
  nonzero parallel pressure, and is identically zero on the bundled deck), and
  `tpr16_dat_pvi` / `tpr16_dat_wall` are opened
  `STATUS='REPLACE'` instead of `STATUS='NEW'`, so a rerun in a dirty working
  directory overwrites them instead of aborting. Record layouts of units 16, 22
  and 23 are unchanged.
- **Observable changes (embedding):** `make -C srcs lib` builds
  `libterpsichore.a` (every object but the main program). A host drives
  `TPRALLOC` / `EQINVM` / `VEQREC` / `MTASKB` / `lrun_error` checkpoint /
  `STABIN` / `MTASKA` / `MTASKS_AP` / `TPRDEALLOC`, reads `wp_global`,
  `wk_global`, `omega_global` and `growth_global` from `tpr_param` (armed with
  `tpr_result_unset = 1.0E+10`), and may repoint `iunit_in`, `iunit_16`,
  `iunit_17`, `iunit_19`, `iunit_22`, `iunit_23` and `iunit_eq`. The
  `NJ NK IVAC LSSL LSSD MMAXDF NMAXDF` deck record is now optional: when it is
  absent the host's `tpr_param` assignments stand, and a host that supplies
  neither is rejected rather than run on defaults. `STABIN` counts the current
  table before allocation on every call. An empty table or a singular
  `LAMNEW` solve sets `lrun_error` with the results still unset. The host can
  deallocate and run a new case in the same process.
- **Callers:** the public `tpr_ap.x` deck/stdout contract, both converter CLIs,
  the QAS3 shell runner, `materp -> mtaskb -> PAMERA`, and the new
  `libterpsichore.a` embedding surface (`TPRALLOC`/`TPRDEALLOC`, the four
  `tpr_param` result globals and the `iunit_*` handles) are the affected
  surfaces. No deck field was added or removed. The internal `XMINV` interface
  changed from eight arguments to seven; the in-tree `tprgl1_block_ap.f` caller
  is migrated, but no backward-compatible out-of-tree ABI is claimed.
- **Migration:** shell callers must treat nonzero status as a rejected run and
  must not consume output artifacts from that run. Existing decks require input
  migration only if they set `NEV > 1` or `NITMAX = 1`; all other supported deck
  fields are unchanged. Malformed equilibrium artifacts outside the documented
  radial, field-period, or Fourier-index bounds must be regenerated or corrected
  rather than consumed. A deck whose eigenvalue lies close to marginal stability
  may need a tighter `EPSPAM` to clear `r_rel <= sqrt(EPSPAM)`. An embedding
  host must call `TPRALLOC` before each case and the argument-less
  `TPRDEALLOC` after it, on the rejected path as well as the completed one, and
  must copy `tpr16_dat_pvi` / `tpr16_dat_wall` out between cases if it needs to
  keep them. Any out-of-tree caller that invokes `XMINV` must
  replace the old `SCR,EPS` arguments with an integer `IPVT` vector and use the
  seven-argument interface; an unmigrated caller must remain on the old
  implementation.
- **Compatibility evidence:** clean build, `make newcase`, exact converter
  round-trip, QAS3, fixed-boundary, allocation-failure, validation,
  wall-propagation, nonconvergence, XMINV, Mercier, scale-safe residual,
  allocator-perturbation determinism, and in-process embedding checks are
  listed above. The failure-path matrix is retained as
  `tests/failure_paths/run_failure_path_regressions.sh` rather than as a
  documentation-only receipt, and the embedding and determinism contracts as
  `tests/embedding/run_embedding_regressions.sh` and
  `tests/determinism/run_determinism_regressions.sh`, and
  `tests/coverage/run_coverage_regressions.sh`.
- **Deprecation:** no deck field was removed, but `NEV > 1` and `NITMAX = 1` are
  deprecated to the point of rejection; the old eight-argument
  `XMINV` interface is not retained as a compatibility shim; direct out-of-tree
  callers must migrate or remain on the old implementation.
- **Rollback:** revert the `XMINV` callee and its in-tree caller together to
  restore the eight-argument interface; do not mix old and new interfaces. More
  generally, revert the implementation changes as one unit. There is no
  persistent schema or data migration; outputs produced by a rejected run must
  remain discarded.

---

## Historical tag-1.2 snapshot and verdict

The following snapshot is intentionally the pre-fix tag-1.2 baseline. Its
`FAIL_ITERATE` verdict and `29 confirmed / 4 uncertain / 16 dismissed` scoring
remain unchanged for historical traceability; they are not the current
worktree's resolution counts above.

| Field | Value |
| --- | --- |
| Tree | local checkout of `https://gitlab.epfl.ch/spc/public/terpsichore.git`; paths below are relative to its root |
| Audited source SHA | `04dcf9af3ceea7ef36198508f2beb5fafd9cef20` |
| Tag | `1.2` (`origin/master`) |
| Catalog introduced at | `3d44274a38e8eec7bf3b4eb2c103de901a5100bb` (adds only `BUGS.md`); corrected at `ba0ae55689cb686aec905ccbb805cb999646c1e5`; revised 2026-09-02. Audited source/tests remain byte-identical to tag 1.2 |
| Upstream | [gitlab.epfl.ch/spc/public/terpsichore](https://gitlab.epfl.ch/spc/public/terpsichore) |
| Review date | 2026-08-29 |
| Correction date | 2026-08-30 |
| Revision date | 2026-09-02 (catalog review of the correction; scratch-build probes) |
| Review type | Whole-tree file-set audit (not a PR delta) |
| Verdict (historical tag-1.2 baseline) | **FAIL_ITERATE** |
| Discovery | 69 candidates from 5 lenses, then independent audit |
| Scoring (historical tag-1.2 baseline) | 29 confirmed, 4 uncertain, 16 dismissed |
| Execution evidence | 2026-08-29 audit: native build, official QAS3 harness (exit 1), converter parse and link probes; no solver mutation or failure-deck probes. 2026-08-30 correction: source/static rechecks and official model documentation only; no solver run. 2026-09-02 revision: clean `git archive` build of `04dcf9af` in a scratch tree (exit 0); QAS3 baseline run (exit 0, λ string identical to the reference, window diff exit 1 on timings only); `NSTA=0`, `QVAC=0.5`, and `AWALL=0.5` probe decks; harness window comparison against an edited copy of the reference. Commands are in the Phase-3 block |

> **What failed the review:** the core energy-principle solver is a real 3-D ideal-MHD code. The advertised VMEC conversion path and the QAS3 test contract do not match the shipped files. Quoted eigenvalues remain fail-open when inverse iteration does not converge and are accepted by a component-magnitude test with no normalized generalized eigen-residual (F-15; the sign-insensitivity consequence is open as F-34). Input validation and internal vacuum failures terminate with process status 0 (F-32), so shell automation cannot distinguish a rejected deck from a completed run.

Anderson, Cooper, Gruber, Merazzi, and Schwenn (1990) describe TERPSICHORE as a three-dimensional ideal MHD **stability** program, not an equilibrium solver[^1].

```mermaid
flowchart TD
    accTitle: Advertised versus shipped operator path
    accDescr: README claims the QAS3 test differs only in CPU time. The tree also ships a VMEC wout the live test never reads. Converter parse/link and the timing oracle fail before tpr_ap.x physics can be trusted as a certificate.

    wout["QAS3 ASCII wout"]
    v92["vmecv92terps.x"]
    v2["vmec2terps.x"]
    f18["shipped fort.18"]
    tpr["tpr_ap.x"]
    test["QAS3 test script"]
    fail1["F-01 parse abort"]
    fail2["F-02 Linux link fail"]
    fail3["F-04 header NTOR0=1 vs 94"]
    fail4["F-05 timing in oracle"]

    wout --> v92
    wout --> v2
    v92 --> fail1
    v92 -.-> fail2
    v2 --> fail3
    f18 --> tpr
    tpr --> test
    test --> fail4

    classDef bad fill:#fecaca,stroke:#b91c1c,color:#7f1d1d
    classDef ok fill:#dcfce7,stroke:#16a34a,color:#14532d
    classDef mid fill:#fef9c3,stroke:#ca8a04,color:#713f12
    class v92,fail1,fail2,fail4 bad
    class f18,tpr ok
    class v2,test,wout,fail3 mid
```

---

## How to read this list

Stable IDs never move if line numbers later shift. `F-01` … `F-30` are the 2026-08-29 Crucible IDs. `F-31` … `F-36` were added by the independent 2026-08-30 correction audit; its lens labels (`NUM-001`, `ERR-001`, `RD-002`, `NUM-002`, `TV-003`, `RB-004`) are kept as **Prior audit ID** bullets only for traceability. `F-37` was re-filed on 2026-09-02 from text that the correction had deleted with F-18. `F-38` was added on 2026-09-03 from a read-only analysis of STELLOPT's `STELLOPTV2/Sources/General/stellopt_kink.f90` (develop) against this tree. `F-39` was added on 2026-09-03 from an allocator-perturbation probe (`MALLOC_PERTURB_`) of the current worktree on the bundled deck; it is a defect of the corrected tree as well as of tag 1.2, not a tag-1.2-only finding. `F-40` was added on 2026-09-03 by the selector-coverage sweep (`tests/coverage/run_coverage_regressions.sh`), which walks `MODELK`, `NOWALL`, `LCURRF` and `IVAC` one at a time off the bundled deck's single point; like F-39 it is a defect of the corrected tree as well as of tag 1.2. `F-41` was added on 2026-09-03 after a quota-exhausted selector run exposed silent buffered-output truncation at process termination. At the tag-1.2 snapshot, uncertain: `F-20`, `F-21`, `F-25`, `F-34`; current dispositions are F-20/F-21 resolved, F-25 dismissed, and F-34 still uncertain. Dismissed or merged, retained rather than renumbered: `F-14`, `F-18`, `F-27`, `F-30`.

| Status | Meaning |
| --- | --- |
| **confirmed** | Static reachable path and/or a Phase-3 command that distinguished the claim from its null |
| **uncertain** | Strong static hint; not executed, or no independent physics oracle |
| **dismissed** | Not a defect of this tree, or method contract, or worktree dirt |

**Severity**

| Severity | Meaning |
| --- | --- |
| **critical** | Wrong physics quoted, or crash, on an advertised path (README test, shipped wout, QAS3 deck) |
| **major** | Reachable latent corruption, fail-open integrity boundary, or operator-facing contract lie on a realistic deck |
| **minor** | Docs/build footgun, unused UAF result, or untested extra path |

**QAS3 column:** whether the bundled `QAS3_fx_cur_bench_n1` deck / wout **hits** the bug, **hides** it (sizes/flags avoid the path), leaves it **latent** (the path runs or is reachable, but the failing condition needs a prior failure, an invalid input, a resource limit, or a numeric condition this review did not establish for the deck), or is **n/a**.

Retained unsigned review records report that the 2026-08-29 Phase-3 commands ran under `/tmp/terpsichore-crucible-verify/` and the 2026-09-02 probes ran in a separate per-session scratch tree materialized from `04dcf9af` with `git archive`. Both scratch locations and their outputs remain in ephemeral `/tmp` storage, but they were not durably archived or contemporaneously hash-sealed; their current presence does not prove immutability since execution. The records report that neither run modified this git tree.

---

## Index of confirmed tag-1.2 bugs (historical)

This index preserves the 29 findings that were confirmed in the original
tag-1.2 audit. F-20 and F-21 were originally listed below as uncertain and are
resolved in the current worktree; they remain in those original sections for
traceability. F-38, F-39 and F-40 were added on 2026-09-03 and are listed
here as well, so this table has 32 rows. The current 34-item resolution set —
those 32 plus F-20 and F-21 — is the table at the top.

| ID | Sev | QAS3 | One-line claim |
| --- | --- | --- | --- |
| [F-01](#f-01-vmecv92terps-cannot-parse-the-shipped-qas3-wout) | critical | hits | `vmecv92terps` aborts on shipped wout (`it1` vs real `1.000`) |
| [F-03](#f-03-mnptf-typo-and-skipped-rz-copy-when-mpntmpntf) | critical | latent (F-01 aborts first) | `MNPTF` typo; `XRC/XZC` not copied when `mpnt==mpntf` |
| [F-19](#f-19-oracle-is-hard-coded-line-windows-and-omits-load-bearing-fields) | critical | hits | Fixed line windows omit convergence, inertia count, wall, and most mode output |
| [F-15](#f-15-nitmax-exhaustion-still-prints-the-rayleigh-quotient) | major | hides (6/1500 iters) | Truncated inverse iteration still published as an eigenpair |
| [F-26](#f-26-nowall-1-lmnb1-may-be-uninitialized) | major | hides (`NOWALL=+1`) | Helical-axis wall index unset if no matching mode |
| [F-31](#f-31-hdsqni-guard-tests-hdsq) | major | latent | NI Mercier denominator is clamped using the wrong variable |
| [F-05](#f-05-qas3-oracle-includes-cpu-timings) | major | hits | Modern test path diffs Timing; README says only CPU time may differ |
| [F-02](#f-02-converter-makefile-uses-macos-accelerate-on-linux) | major | n/a | `Makefile_vmecv92terps` Darwin `LDFLAGS`; Linux link fails |
| [F-07](#f-07-unseeded-random_number-start-vector) | major | hits | No deck-controlled or receipt-replayable RNG seed |
| [F-09](#f-09-allocate-stat-never-tested) | major | latent | Failed `ALLOCATE` is fail-open |
| [F-10](#f-10-nev1-use-after-free-inside-the-eigenloop) | major | hides (`NEV=1`) | Module arrays freed inside `do IEF=1,NEV` |
| [F-12](#f-12-qvac-stop-fires-for-ivac0) | major | hides (`QVAC=1.6`) | Fortran `.or. qvac.le.1.0` aborts unused vacuum zeros |
| [F-13](#f-13-igreen-is-not-a-green-function-vacuum) | major | hides (`IGREEN=0`) | `IGREEN` only skips PVI conducting BC |
| [F-16](#f-16-bench-never-runs-the-converters) | major | hits | Test copies frozen `fort.18`; converter bugs cannot fail it |
| [F-22](#f-22-stabin-reads-lfrz-m055-past-mmaxdf2) | major | hides (`MMAXDF=230`) | Default `MMAXDF=80` → last index 40; read uses 0:55 |
| [F-23](#f-23-lssllssd-checks-run-after-the-out-of-range-stores) | major | hides | `STOP` after `msx`/`TSS` already indexed |
| [F-24](#f-24-xminv-scratch-interface-is-nonconforming-sgefa-info-ignored) | major | hits | Every lambda solve; `INFO` unused |
| [F-32](#f-32-bare-stop-reports-validation-failures-as-success) | major | latent | Validation and internal failures can return shell exit 0 |
| [F-33](#f-33-nsta0-reaches-mod-before-validation) | major | hides (`NSTA=3`) | External `NSTA=0` causes integer division by zero |
| [F-35](#f-35-test-script-masks-intermediate-command-failures) | major | latent | Only the final `diff` reliably controls script status |
| [F-37](#f-37-mtaskb-keeps-computing-after-plavacvacmet-set-lrun_error) | major | hides (valid wall) | Vacuum failure is not propagated; `VACMET`/`BOPHYS` still run before the exit-0 `STOP` |
| [F-38](#f-38-the-tree-is-not-linkable-into-stellopts-stellopt_kinkf90) | major | latent | No `TPRALLOC`/`TPRDEALLOC`, no result globals, literal unit numbers, `STATUS='NEW'` scratch files, and `error stop` after the host's checkpoint |
| [F-39](#f-39-uninitialised-half-mesh-pad-slots-are-serialised-to-units-16-and-23) | major | hits | Never-assigned half-mesh pad slots and the `RMU` vacuum tail are written to stdout, `fort.16` and `fort.23` |
| [F-41](#f-41-buffered-output-writeback-failure-can-return-success) | major | latent | Termination-time writeback can truncate solver products while returning exit 0 |
| [F-04](#f-04-two-fort18-writers-disagree-on-header-fields-shipped-file-provenance-is-unverified) | minor | hits | `vmec2terps` header differs from the shipped file; `vmecv92terps` cannot run (F-01) |
| [F-06](#f-06-make-newcase-removes-the-wrong-object-name) | minor | n/a | `rm blas3r90.o`; real object is `blas3rf90.o` |
| [F-08](#f-08-phip1-use-after-free-on-the-qas3-wall-path) | minor | hits | Dead `phsign` reads deallocated `PHIP1` |
| [F-11](#f-11-printed-aiotax-is-1qonax-not-reconstructed-iota) | minor | hits | Deck echo; operators can treat 1.538 as equilibrium iota |
| [F-17](#f-17-notice-misidentifies-the-product-and-breaks-the-tags-link) | minor | n/a | “Fixed-boundary equilibrium code”; `README_tags.md` missing |
| [F-28](#f-28-nev1-check-allocates-a-dense-amatnana) | minor | hides (`NEV=1`) | ~7.05 GiB local array; `RS()` commented |
| [F-29](#f-29-iasym-is-read-and-never-consumed) | minor | hides (`iasym=0`) | `LASYM=T` wout desynchronizes |
| [F-36](#f-36-test-runner-leaves-untracked-titi-artifacts) | minor | hits | Normal modern-runtime test leaves two generated files untracked |
| [F-40](#f-40-nowall0-reads-six-wall-arrays-that-nothing-on-that-path-writes) | minor | misses | Six undefined wall arrays are read by `VACMET` on the `NOWALL=0` path and survive only because their coefficients carry `ABS(NOWALL)=0` |

---

## Confirmed tag-1.2 bugs (historical)

### Converters and `fort.18`

#### F-01 vmecv92terps cannot parse the shipped QAS3 wout

- **Severity:** critical
- **Locations:** `srcs/vmecv92terps.f:70`
- **QAS3:** hits
- **Trigger:** `cp QAS3_fx_benchmark/wout_QAS3_fx_cur75_bench.txt fort.8 && ./vmecv92terps.x`
- **Impact:** Fortran runtime abort. No `fort.18`. The ANIMEC-adapted converter cannot ingest the bundled VMEC 8.52 ASCII wout.

Wout line 2 is seven reals, including `1.0000000000000000`. The converter reads item 4 as `INTEGER it1`. gfortran list-directed input rejects a token with a decimal point as an integer.

```fortran
read (8,*) wb, wp, gamma, it1, pt2, pt3 ,pt1
```

Phase-3 (Linux, gfortran 15.2, `-fdefault-real-8 -O0 -g -fbounds-check`):

```text
At line 70 of file vmecv92terps.f (unit = 8, file = 'fort.8')
Fortran runtime error: Bad integer for item 4 in list input
V92_EXIT:2
NO_FORT18
```

Sibling `srcs/vmec2terps.f:66` reads the same record as all reals (`pt1, pt2, pt3, pt1`) and succeeds.

- **Fix:** Match `vmecv92terps` header types to the VMEC 8.52 ASCII layout, or document and ship the exact ANIMEC wout dialect this reader expects. Add a round-trip test on `wout_QAS3_fx_cur75_bench.txt`.

---

#### F-03 MNPTF typo and skipped R,Z copy when mpnt==mpntf

- **Severity:** critical
- **Locations:** `srcs/vmecv92terps.f:16-47` (no `implicit none`), `:95-103`, `:114-144`, `:176`
- **QAS3:** latent — F-01 aborts first; wout header `mpnt=mpntf=94` would then hit both defects
- **Trigger:** Any wout that survives the header parse with `mpnt == mpntf`
- **Impact:** Geometry written to unit 18 is zero or leftover heap. TERPSICHORE then reconstructs a false equilibrium.

Two stacked defects:

1. Zero-init loop bound is undeclared `MNPTF`, not declared `MPNTF`. Implicit `INTEGER`, never set.
2. Copy from coarse `RC/ZS` into Nyquist `XRC/XZC` runs only inside `if (mpntf .NE. mpnt)`. Equality skips the copy.

```fortran
           DO 12 MN=1,MNPTF
              XRC(mn,j)=0.
              XZC(mn,j)=0.
              ...
         if (mpntf .NE. mpnt) then
           DO 16 l=1,MPNT
              if (ixm(mn)==jxm(l) .and. ixn(mn)==jxn(l)) THEN
                 XRC(mn,j)=RC(l,j)
                 XZC(mn,j)=ZS(l,j)
```

Shipped QAS3 wout header: `mpnt=94`, `mpntf=94`. Same-count spectra are the common non-Nyquist dump.

Also: `DNC` and `PBPC` are `ALLOCATE`d twice (`:100-101`) with `STAT=ierr6` ignored (see F-09).

- **Fix:** `implicit none`; loop `1,MPNTF`; copy on mode-index match including `mpntf==mpnt`; delete the duplicate allocate.

---

#### F-02 converter Makefile uses macOS Accelerate on Linux

- **Severity:** major
- **Locations:** `srcs/Makefile_vmecv92terps:38`, `:50-51`
- **QAS3:** n/a
- **Trigger:** `cd srcs && make -f Makefile_vmecv92terps` on Linux
- **Impact:** No `vmecv92terps.x` from the shipped build graph. README is silent on building converters.

```make
LDFLAGS = ${FFLAGS} -Wl,-framework -Wl,accelerate
```

The main `srcs/Makefile` has the same flags commented `!For MAC`. Phase-3:

```text
/usr/bin/x86_64-linux-gnu-ld.bfd: -f may not be used without -shared
collect2: error: ld returned 1 exit status
DARWIN_LINK_EXIT:1
```

Bypassing LDFLAGS, `gfortran -fdefault-real-8 -o vmecv92terps.x vmecv92terps.f` compiles.

- **Fix:** Empty/Linux `LDFLAGS` by default; Darwin Accelerate behind an explicit branch. Document the converter target in `README.md`.

---

#### F-04 two fort.18 writers disagree on header fields; shipped-file provenance is unverified

- **Severity:** minor (provenance/reproducibility)
- **Locations:** `srcs/vmec2terps.f:67-87`, `srcs/vmecv92terps.f:74-107`, `srcs/tprgl0_block_ap.f:419-421`, `QAS3_fx_benchmark/fort.18:1`
- **QAS3:** hits
- **Trigger:** Compare each writer's format-840 field mapping for the shipped wout against line 1 of the shipped `fort.18`; only `vmec2terps` is executable until F-01 is fixed
- **Impact:** The two format-840 `WRITE` statements specify different headers for the same wout. The shipped header falsifies `vmec2terps` and is statically compatible with `vmecv92terps`. Because `vmecv92terps` cannot run on the shipped wout (F-01), that compatibility neither proves it wrote the file nor establishes complete provenance. A general `MPNT`/`MPNTF` mismatch can change the number of records consumed; the QAS3-only `NTOR0` difference is read and unused.

`EQINVM` always interprets field 5 as `MPNT` (loop count) in format 40: `VOLI, GAM, ENM1, alpha, MPNT, NRHO, MPOL, NTOR, NTOR0, MN0, NIT, IFSQ, KPRES`.

| Writer | Field 5 | NTOR0 (field 9) | MN0 (field 10) |
| --- | --- | --- | --- |
| `vmec2terps` (format label 840) | `mpnt` | hardcoded `1` | hardcoded `1` |
| `vmecv92terps` (format label 840) | `mpntf` | raw `mpnt` | hardcoded `1` |
| shipped `fort.18` | `94` | `94` | `1` |

Executed (Phase-3, 2026-08-29): `vmec2terps` on the QAS3 wout gives exit 0, 12286 lines, header `NTOR0=1`; the header does not match the shipped file.

Static (not executed, blocked by F-01): `vmecv92terps` writes `WB, GAMMA, ofp, helsym, mpntf, NS, MPOL, NTOR, MPNT, 1, IT1, IT2, kpres` with the same format label. From the shipped wout (`mpnt=mpntf=94`, `ns=65`, `mpol=9`, `ntor=5`, `it1=100`, `it2=0`), the resulting formatted record has the same field values and layout as the shipped record. Shown without its five leading ASCII spaces, it is `4.429621700633E-02 0.00000E+00 3.33333E-01 0.00000E+00  94  65   9   5  94   1 100   00`. This establishes header compatibility only; it is not an executed round trip.

`NTOR0` is read in `EQINVM` and then unused, so this field does not change λ. The `vmec2terps` mismatch still falsifies “this `fort.18` came from that wout via `vmec2terps`.”

- **Fix:** Establish one SSOT writer. Once F-01 is fixed, round-trip the shipped wout through it and compare every integer/header field consumed by `EQINVM`, then record count and geometry, before treating the shipped `fort.18` as reproducible.

---

#### F-16 bench never runs the converters

- **Severity:** major
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:22-23`; `srcs/tpr_modules_ap.f:45` (`iunit_eq=18`; no `OPEN` of unit 18 under `srcs/`)
- **QAS3:** hits
- **Trigger:** Break `vmecv92terps.f` or swap `QAS3_fx_benchmark/wout_QAS3_fx_cur75_bench.txt`; rerun the README test
- **Impact:** README does not mention VMEC. The bundled case still ships that wout, but the live test copies frozen `fort.18` and never reads the wout. F-01, F-03, and F-04 cannot fail the only in-tree test.

`vmec2terps.f` has no Makefile target at all.

- **Fix:** Test must build a converter (Linux flags) and round-trip `wout → fort.18` before `tpr_ap.x`.

---

#### F-29 iasym is read and never consumed

- **Severity:** minor
- **Locations:** `srcs/vmec2terps.f:67-80`, `:93-104`; `srcs/vmecv92terps.f:74-79`
- **QAS3:** hides (`iasym=0`)
- **Trigger:** ASCII wout with `LASYM=T` extra sine/cosine records
- **Impact:** Extra records are not consumed; subsequent mode/profile reads desynchronize. `vmec2terps` still has static `MNMAX=501`, `NRHO=999` caps (the v92 checks are commented out).

NetCDF `wout.nc` was never claimed in README; that part is not a finding.

- **Fix:** Terminate nonzero if `iasym /= 0` until stellarator-asymmetric records are parsed. Keep the `ns`/`mpnt` caps loud.

---

### Tests and operator contract

#### F-05 QAS3 oracle includes CPU timings

- **Severity:** major
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:26-38`; `README.md:14`; `tests/QAS3_fx_cur_bench_n1/QAS3_fx_cur_bench_n1.out_reference:976-981`
- **QAS3:** hits on modern gfortran (`libgfortran.so.5`)
- **Trigger:** `./run_QAS3_fx_cur_bench_n1.sh` when `ldd tpr_ap.x | grep libgfortran.so.3` is empty
- **Impact:** A bit-identical λ/γ/occupancy run still exits 1. Operators cannot treat green as “physics matched” or red as “physics broke.”

README: “compares the output with expected values, only CPU time should be different.”

Live else-branch concatenates stdout lines **365–367** and **941–981**. Reference lines 976–981 (the tail of that window) are:

```text
 Timing in subroutine eqinvm =   4.200000E-02 seconds
 Timing in subroutine veqrec =   3.712000E+00 seconds
 Timing in subroutine mtaskb =   1.267300E+01 seconds
 Timing in subroutine mtaska =   1.988000E+00 seconds
 Timing in solver subroutines=   5.765000E+00 seconds
 Total running time          =   2.418000E+01 seconds
```

Dirty-tree `titi_out` vs `titi_out_reference` on this host: 44 lines each; the only diffs are those six Timing / Total lines (titi indices 39–44).

The `libgfortran.so.3` branch diffs the **entire** stdout. Timing-only diffs still fail there too (`f6_QAS3_fx_cur_bench_n1_OS` vs reference). There is no implemented path where “only CPU time differs” is PASS.

- **Fix:** Drop `^ Timing` / `Total running time` from the compared set. Prefer keyword match of WP/WK/λ/growth/`NEGEIG` (see F-19).

---

#### F-19 oracle is hard-coded line windows and omits load-bearing fields

- **Severity:** critical
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:33-36`; `srcs/tprgl0_block_ap.f:1773-1775` (format 879), `:1970-2016`; `srcs/pamera_block_24.f:2588-2616`
- **QAS3:** hits
- **Trigger:** Change `IVAC`, `NI`, `XPLO`, PARVEC occupancy, convergence state, inertia count, or any omitted scientific field while the selected windows remain unchanged
- **Impact:** The official harness can false-FAIL unchanged physics because positions move, or false-PASS a scientifically invalid run because convergence, inertia count, Mercier diagnostics, wall geometry, and most eigenfunction amplitudes are not observed. λ and the growth rate are compared as printed `1pe16.8` strings under `diff -b`; there is no numeric tolerance, and no `NEGEIG` gate.

Reference map:

| Lines | Content |
| ---: | --- |
| 365 | `WP` / `WK` / `EIGENVALUE FROM WP / WK = -4.87061836E-05` |
| 366 | blank |
| 367 | `GROWTH RATE = 8.31507674E-03` |
| 941 | `PARVEC:` header |
| 942 | last amplitude row `LC=191`, `MS=10`, `NS=14` |
| 944–975 | 1e-6 occupancy bitmask (163 modes) |
| 976–981 | CPU timings |

Each extra PARVEC block is 3 lines (`LEFCPL=1` and amplitude > `XPLO`). Mercier is `NI+IVAC` rows at 370–454, **after** 365–367 and **before** 941. Large-`LMNB` `***` banner is **not** live (`srcs/tprgl0_block_ap.f:926-929` commented).

Uncompared load-bearing fields include:

- `NUMBER OF NEGATIVE EIGENVALUES`, X/Y pivot counts, `NON CONVERGED`, and `ITERATIONS DONE` (reference lines 346–358)
- `EIGENVALUE FROM NORMALIZATION` (341)
- Mercier / `DELTAW` table (370–454)
- Wall midplane coordinates (200–202)
- PARVEC amplitudes except the last printed row; occupancy is reduced to a 1e-6 bitmask

Executed (2026-09-02): a copy of the reference with line 356 (`NUMBER OF NON CONVERGED X COMPONENTS`) changed from `0` to `1` gives a window comparison (`sed -n '365,367p;941,981p'`, `diff -b`) that exits 0, while a whole-file `diff -b` exits 1. The convergence block is invisible to the compared windows. On the shipped harness this blindness is masked by F-05: the window contains the timing lines, so every live run exits 1 whatever the physics did. Once timings are excluded, as README describes the intent, a non-converged run with an unchanged λ string passes. No solver mutation was run; the claim is about the comparison, which is fully determined by the script.

The maintainers' comment “output different at 1e-12 or so in consecutive runs” (`run_QAS3_fx_cur_bench_n1.sh:32`) is not implemented as a tolerance anywhere: the window check still string-compares λ.

- **Fix:** Parse labels, not line numbers. Gate iteration/convergence status (`NIT<NITMAX`, zero non-converged counts), an inertia/shift relation consistent with the claimed ordering (`NEGEIG==0` only when `AL0` is a justified lower-bound shift below the candidate), λ/growth with documented field-specific tolerances, dominant `(m,n)` identity, and a normalized generalized eigen-residual once one is computed (F-15, F-34). Exclude timings. Shell status handling is F-35.

---

#### F-35 test script masks intermediate command failures

- **Severity:** major
- **Prior audit ID:** `TV-003`
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:17-38`
- **QAS3:** latent when an intermediate command fails and stale output survives
- **Trigger:** Failed `cd`, `make clean`, `make`, `cp`, solver, `ldd`, or `sed` followed by a final `diff` that can still consume stale or partial files
- **Impact:** The script has no fail-fast mode and does not check required command statuses. In both branches, only the final `diff` reliably determines the script exit status, so an earlier build/run failure can be replaced by a secondary comparison result or, with stale matching artifacts, success.

This is distinct from F-19: F-19 is an unsound scientific oracle even when every command succeeds; F-35 is shell failure-routing and stale-artifact dependence.

- **Fix:** Make every required stage fail the script immediately and remove stale outputs before the build/run. POSIX `sh` can use `set -eu` plus explicit pipeline handling; if `pipefail` is required, select and declare a shell that supports it.

---

#### F-36 test runner leaves untracked titi artifacts

- **Severity:** minor
- **Prior audit ID:** `RB-004`
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:33-36`; `.gitignore`
- **QAS3:** hits on the modern-runtime branch
- **Trigger:** Run the advertised test when `libgfortran.so.3` is absent
- **Impact:** The normal test path creates `titi_out` and `titi_out_reference` in the tracked test directory. Neither path is ignored or removed; the live worktree demonstrates both files as untracked. This is reproducible test pollution, not merely unrelated local dirt.

- **Fix:** Use a temporary directory with cleanup, or explicitly ignore and remove these generated comparison files.

---

### Eigenvalue quoting (fail-open)

```mermaid
flowchart TD
    accTitle: Quoted lambda fail-open paths
    accDescr: PAMERA accepts an iterate when a component-magnitude change test reports zero counts, and prints a Rayleigh quotient after NITMAX exhaustion without any gate. Neither path computes a normalized generalized eigen-residual.

    start["INITX0 random_number F-07"]
    shift["SHIFT about AL0 targets a nearby discrete mode"]
    iter["inverse iteration"]
    test["magnitude-only component test F-15 (sign question open, F-34)"]
    cap["IK = NITMAX F-15"]
    out["OUTEIG prints ALAM"]

    start --> shift --> iter --> test
    test -->|"counts zero"| out
    test -->|"counts nonzero"| iter
    iter -.->|"cap reached"| cap
    cap -.->|"fall through, no gate"| out

    classDef bad fill:#fecaca,stroke:#b91c1c,color:#7f1d1d
    classDef mid fill:#fef9c3,stroke:#ca8a04,color:#713f12
    class start,cap,out bad
    class test mid
```

---

#### F-07 unseeded `random_number` start vector

- **Severity:** major
- **Locations:** `srcs/pamera_block_24.f:538-546`, `:847-861`; no `random_seed` anywhere in `srcs/*.f`
- **QAS3:** hits (`NITMAX=1500`)
- **Trigger:** Every PAMERA eigenrun with `NITMAX>1`
- **Impact:** Start vector is processor/runtime RNG state and is not deck-controlled or receipt-replayable. Reproducibility is therefore unspecified across implementations and runs. Last-digit variation of the printed λ is established by the evidence below; a change of mode identity or of which `(m,n)` exceed `XPLO` is not established.

`INITX0` writes `X` and `Y` via `random_number`; this is initialized memory, not garbage (F-RT-08). The defect is the missing reproducibility contract.

Repeated-run evidence in the tree and from executed runs:

- `run_QAS3_fx_cur_bench_n1.sh:32` (maintainers' comment): “output different at 1e-12 or so in consecutive runs, so check only main results”; line 28 says output is fixed to all digits only under the old `libgfortran.so.3` runtime (pre-GCC-7 fixed default `RANDOM_SEED`).
- Two shipped goldens of the same deck differ in the last printed λ digit: `QAS3_fx_benchmark/f6_QAS3_fx_cur75_bench_n1_m2n1:365` is `-4.87061837E-05`; `tests/QAS3_fx_cur_bench_n1/QAS3_fx_cur_bench_n1.out_reference:365` is `-4.87061836E-05` (first differing hunk `365c365`; the Mercier table at 374–453 also differs in the 4th digit).
- The 2026-08-29 audit run recorded a last-digit λ difference against the reference; the 2026-09-02 scratch-build run printed the reference string exactly. Both are consistent with an unseeded start.

- **Fix:** Seed from the deck or `RANDOM_SEED` with a documented integer and receipt the seed. Treat any `NITMAX`-capped run as nonconverged independently of the seed.

---

#### F-15 NITMAX exhaustion still prints the Rayleigh quotient

- **Current-worktree resolution:** Input validation rejects `NITMAX < 2` and
  non-finite or non-positive `EPSPAM`; exhausted iteration is rejected before
  eigenvalue/PARVEC publication, and accepted vectors must pass the
  eigenvalue-sensitive relative residual gate
  `r_rel = norm(Ax - lambda*Bx) / (abs(lambda) * norm(Bx)) <= sqrt(EPSPAM)`,
  with the Frobenius-normalized backward error retained only as a printed
  receipt. The
  bullets below retain the tag-1.2 before-state.

- **Severity:** major (fail-open integrity boundary; the QAS3 deck converges, so the rubric's advertised-path condition for critical is not met)
- **Locations:** `srcs/pamera_block_24.f:577-667`, `:2298-2318`, `:2596-2611`
- **QAS3:** hides (reference converged in 6 of 1500)
- **Trigger:** `NXCOMP+NYCOMP /= 0` after `IK=NITMAX` (tight `EPSPAM`, bad `AL0`, degenerate subspace)
- **Impact:** The stopping test is not a generalized-eigenproblem residual. After normalizing `X,Y`, the code counts components for which `abs(abs(old)-abs(new)) > EPSPAM`. If either count remains nonzero after `NITMAX`, execution still reaches `EIGEN` and `OUTEIG`, printing `ALAM`, `ALNORM`, and `NIT=NITMAX` for a nonconverged iterate.

- **Fix:** Treat `NIT=NITMAX` with `NXCOMP+NYCOMP /= 0` as a nonzero failure before eigenvalue/artifact publication. Never call these component-change counts residuals. Compute and gate a normalized generalized residual separately; whether the magnitude-only test can accept a sign-inconsistent iterate is the open question filed as F-34.

---

#### F-11 printed AIOTAX is 1/QONAX, not reconstructed iota

- **Severity:** minor
- **Locations:** `srcs/tprgl0_block_ap.f:514-528`, `:777-801`, `:843`
- **QAS3:** hits (`QONAX=0.6500` → printed `AIOTAX=1.5385` at `tests/QAS3_fx_cur_bench_n1/QAS3_fx_cur_bench_n1.out_reference:46`; first interior `IOTA` in the same file is `6.73E-01` at line 57). Axis row of that table is `0.00E+00` because the converters force `aiota(1)=0`.
- **Trigger:** Any `INSOL=0` run
- **Impact:** Banner looks like an equilibrium check. It is a deck echo. `QONAX=0` is unguarded (`AIOTAX=1/QONAX`).

For `INSOL=0`, `AIOTA(J)=FPP/FTP` from `PHIP1/AIOTAH`. Solov’ev-only use of `AIOTAX` is `PSIB`.

- **Fix:** Label the print `1/QONAX`. Compare reconstructed \(q\) to wout `1/iotas`. Guard `QONAX==0`.

---

### Memory, bounds, and lifetime

#### F-08 PHIP1 use-after-free on the QAS3 wall path

- **Severity:** minor
- **Locations:** `srcs/tprgl0_block_ap.f:868`, `:945-947`
- **QAS3:** hits (`IVAC=16`, `NOWALL=+1`)
- **Trigger:** `IVAC/=0` and `NOWALL>0`
- **Impact:** Fortran undefined behavior. `phsign` is computed then unused (`npwall = npwall * phsign` is commented). `-fbounds-check` does not catch deallocated allocatable access. A runtime may abort or silently continue; the unused result is why the QAS3 path can still print a golden.

```fortran
      deallocate (AIOTAH,PRES,AMASS,PHIP1,VOL,VPMOM)
      ...
      if (ivac.eq.0 .or. nowall.le.0) return
      phsign = phip1(nsin) / abs(phip1(nsin))
```

- **Fix:** Compute `phsign` before `deallocate`, or delete the dead read. Do not leave UAF even if unused.

---

#### F-10 NEV>1 use-after-free inside the eigenloop

- **Severity:** major
- **Locations:** `srcs/mtasks_ap.f:173-254`
- **QAS3:** hides (`NEV=1`)
- **Trigger:** STABIN line `NEV>=2`
- **Impact:** After eigenpair 1, `deallocate(r,z,phv,...,s,fpp,ftp,...,mb,nb,glm,vp)`. Eigenpair 2 calls `PAMERA` (stability matrices, still live), then `ENERGY`/`PARVEC`, which still read the freed equilibrium arrays (`s`, `ftp`, `fpp`, `r`, `z`, …). Use-after-free.

`RESTOR` restores stability matrices, not that geometry. `AL0` is then updated as `AL0 = 0.95*max(AL0,ALAM)` (`srcs/mtasks_ap.f:248`), which moves a negative shift toward zero on every pass, and the loop continues. The `AL0 = 1.0001*W(IEF)` spectrum shift is commented out (`:176`), so the `NEV>1` loop can neither deflate the pair it already found nor reach a more-negative mode; it re-targets the same neighbourhood with freed geometry.

PAMERA `TMP*` arrays are never deallocated (leak per call; not the same class of bug).

- **Fix:** Move the equilibrium `deallocate` after `end do`. If `NEV>1` must rebuild geometry, do not free it per eigenpair.

---

#### F-09 ALLOCATE STAT never tested

- **Severity:** major
- **Locations:** `srcs/tprgl0_block_ap.f:50-55, 62-69, 96-103, 125-126, 177-201`; `srcs/vmecv92terps.f:95-103`
- **QAS3:** latent (every allocation succeeds at the bundled sizes)
- **Trigger:** `ALLOCATE` failure (tight RAM, huge `NJ*NK*LMNS*NVI`)
- **Impact:** With `STAT=`, Fortran leaves the object unallocated and continues. Next use is undefined. Without `STAT`, gfortran would abort. `STAT` turns a fatal into fail-open.

`TPRALLOC_B` TCOS/TSIN, `TPRALLOC_S` nsw/wvac/XI, `EQINVM` MX/ML/FRV have **no** `STAT` (hard abort). Mix of policies.

`TPRALLOC_B/A/S` lack `implicit none`; `ierr*` are implicit `INTEGER` only because the names start with I.

- **Fix:** Check every `STAT=` immediately and terminate nonzero with the exact allocation name/status. Prefer one allocation-owner routine. Add `implicit none` in the allocators.

---

#### F-22 STABIN reads LFRZ M=0:55 past MMAXDF/2

- **Current-worktree resolution:** The shared `LFRZ` allocation uses
  `LFRZ_MMAX = MAX(LFRZ_EQ_MMAX,LFRZ_STAB_MMAX) = 100` with
  `LFRZ_EQ_MMAX=100` and `LFRZ_STAB_MMAX=55`. `EQINVM` decodes both 37-column
  legacy (`MM <= 36`) and 101-column extended Boozer rows; `EXTINT` and
  `BOPHYS` receive explicit `0:LFRZ_EQ_MMAX` sections; `STABIN`, `VFORCE`,
  and `PARVEC` use `0:LFRZ_MMAX` (reading `M=0:55` in `STABIN`). The deck
  checks `MM <= 100` and `MMS <= 55` before table access.

- **Severity:** major
- **Locations:** `srcs/tprgl0_block_ap.f:360` (default `MMAXDF=80`), `:471` `allocate lfrz(0:MMAXDF/2,-NMAXDF:NMAXDF)`, `:477` Boozer read `M=0:36`, `:1408` STABIN `M=0:55`; `PARVEC` dummy `lfrz(0:55,-nmaxdf:nmaxdf)` at `:1884`
- **QAS3:** hides (`MMAXDF=230` → last index 115)
- **Trigger:** Deck omits/lowers `MMAXDF` so `MMAXDF/2 < 55` (default 80 → 0:40). STABIN still reads 56 columns.
- **Impact:** Heap write past the `lfrz` object. Sequence-association of 2-D `lfrz` with dummy lda 37 or 56 vs `MMAXDF/2+1` maps the wrong `(m,n)` in `vforce`/`BOPHYS`/`PARVEC`.

Commented PARVEC declaration shows the matching shape was known and reverted.

- **Fix:** Allocate `0:max(55,MMAXDF/2)` (and the Boozer 0:36 consistently), or read only `M=0,MMAXDF/2` and terminate nonzero if the table is wider. Make the PARVEC dummy match the allocation.

---

#### F-23 LSSL/LSSD checks run after the out-of-range stores

- **Severity:** major
- **Locations:** `srcs/tprgl0_block_ap.f:553-557`, `:881-916` (lambda), `:1504-1558` (STABIN)
- **QAS3:** hides (lambda `lss=1752` vs `LSSL=4920`; stability `lss=553` vs `LSSD=1065`)
- **Trigger:** Set `LSSL` or `LSSD` below the coupling-table size
- **Impact:** First unguarded index is `msx(max(lssl,lssd)+1)` during nested `lc,lr` loops, then `TSS(lss,jk)` with `TSS` allocated `(lssd,njk)`. The `STOP` is dead if `-fbounds-check` aborts first; without the flag, silent heap corruption then a late diagnostic. `lsx(mxdif,nxdif)` in EQINVM has no range check before the index.

Old `LMNS` equality `STOP` is commented out (`:1560-1563`).

- **Fix:** Check `lss > lssl/lssd` **before** the store, or size `msx`/`TSS` from a counted first pass.

---

#### F-24 XMINV scratch interface is nonconforming; SGEFA INFO ignored

- **Current-worktree resolution:** The in-tree `XMINV` interface is migrated from
  eight arguments (`AB,N,ND,SCR,DET,EPS,M,MODE`) to seven
  (`AB,N,ND,IPVT,DET,M,MODE`), and the `tprgl1_block_ap.f` caller now supplies a
  typed integer pivot vector. The old call shown below is retained as the
  tag-1.2 before-state; out-of-tree callers must migrate or remain on the old
  implementation.

- **Severity:** major
- **Locations:** `srcs/tprgl1_block_ap.f:607`; `srcs/blas3rf90.f:107-129`, `:414`; `srcs/Makefile:38` `-Wno-argument-mismatch`
- **QAS3:** hits (once per radial surface in `LAMNEW`)
- **Trigger:** Every lambda solve (`MODE=0`)
- **Impact:** `AL` is `REAL`, while `XMINV`/`SGEFA` declare the scratch pivot array `INTEGER`; the implicit interface therefore permits nonconforming argument association that the build suppresses with `-Wno-argument-mismatch`. The source does not establish a particular endian-dependent failure, so none is claimed. Independently and conclusively, `SGEFA` can set `INFO/=0` for a zero pivot, but `XMINV` ignores it and calls `SGESL`, which can divide by `A(K,K)`. `EPSMNV` is declared (`srcs/tprgl1_block_ap.f:500`), its only assignment is commented out (`:604`), and it is passed uninitialized as `XMINV`'s `EPS` (`:607`), which `XMINV` never reads.

```fortran
      call XMINV(AL(1,1),LMNL,LMNL,AL(1,LMNL+2),DET,EPSMNV,1,MODE)
```

In-tree BLAS is always linked (`LIBRARY` system BLAS commented out). That is self-contained, not a defect; the nonconforming scratch interface and ignored `INFO` are.

- **Fix:** Use a typed `integer :: ipvt(LMNL)` work array and a conforming explicit interface. If `INFO /= 0`, terminate nonzero before `SGESL`; do not publish a solve after a zero pivot. Remove the warning suppression only after the interface is conforming.

---

#### F-31 hdsqni guard tests hdsq

- **Severity:** major (reachable latent corruption; not established on the advertised deck, so not critical under the rubric)
- **Prior audit ID:** `NUM-001`
- **Locations:** `srcs/tprgl2_block_ap.f:1062-1073`
- **QAS3:** latent — the Mercier path runs, but this review did not establish that the QAS3 denominators straddle `tiny`
- **Trigger:** Independently accumulated `hdsq` and `hdsqni` lie on different sides of `tiny`
- **Impact:** The `hdsqni` clamp is predicated on `abs(hdsq)`, not `abs(hdsqni)`. It can replace a valid NI denominator with `tiny`, or leave a near-zero/zero NI denominator unchanged before `1./hdsqni`. The resulting NI Mercier terms can be silently corrupted or become non-finite.

```fortran
         hdsq  =merge(hdsq  ,tiny,abs(hdsq)>=tiny)
         hdsqni=merge(hdsqni,tiny,abs(hdsq)>=tiny)
C--sh+000719<<<<<<<<<<
        hdsq   = 1. / hdsq
        hdsqni = 1. / hdsqni
```

- **Fix:** Predicate the second merge on `abs(hdsqni)`. Regression-test both asymmetric threshold cases against an independent scalar calculation and require finite outputs.

---

#### F-32 bare STOP reports validation failures as success

- **Severity:** major
- **Prior audit ID:** `ERR-001`
- **Locations:** `srcs/tprgl0_block_ap.f:436-440, 519, 913-924, 1431-1451, 1554-1567`; `srcs/materp_ap.f:183-184`; `srcs/vmec2terps.f:71-79`
- **QAS3:** latent on invalid input or propagated `lrun_error`
- **Trigger:** Invalid dimensions, `PVAC/QVAC`, model selector, periodicity, table bounds, converter caps, or an internal vacuum error reaches a bare `STOP`
- **Impact:** Bare Fortran `STOP` returns process status 0. Executed (2026-09-02, scratch build of `04dcf9af`): the QAS3 deck with `QVAC=0.5` is rejected at `srcs/tprgl0_block_ap.f:519` after 43 lines of output, prints no diagnostic, and exits 0; the `AWALL=0.5` deck of F-37 reaches the `materp_ap.f:184` `STOP` through `lrun_error` and also exits 0. Shell automation therefore classifies a rejected or internally failed run as successful. The final bare `STOP` at normal program completion (`srcs/materp_ap.f:277`, `srcs/vmec2terps.f:156`) is not the defect; failure paths sharing the same success status are.

- **Fix:** Give every validation/internal failure a nonzero termination status (`ERROR STOP` or an explicit nonzero process-status mechanism supported by the chosen Fortran baseline). Preserve zero only for normal completion and test the shell-visible status for representative failures.

---

#### F-33 NSTA=0 reaches MOD before validation

- **Severity:** major
- **Prior audit ID:** `RD-002`
- **Locations:** `srcs/tprgl0_block_ap.f:1385, 1447-1451`
- **QAS3:** hides (`NSTA=3`)
- **Trigger:** External stability input sets `NSTA=0`
- **Impact:** `mod(nper,nsta)` executes before any positive-value check, causing integer division by zero. Executed (2026-09-02, scratch build of `04dcf9af`): the QAS3 deck with `NSTA = 0` on line 57 runs through `mtaskb` (293 lines of output) and then dies with exit 136 (`SIGFPE`) instead of reporting an invalid deck.

- **Fix:** Validate `NSTA>0` immediately after reading it, before `MOD`, and terminate nonzero with the rejected value. Then validate the divisibility condition.

---

#### F-28 NEV<1 CHECK allocates a dense AMAT(NA,NA)

- **Severity:** minor
- **Locations:** `srcs/mtasks_ap.f:56-61, 160-165`; `srcs/pamera_block_24.f:2657`; `srcs/materp_ap.f:80-84`
- **QAS3:** hides (`NEV=1`)
- **Trigger:** `NEV=0` (or negative) on the STABIN line
- **Impact:** QAS3: `LMNS=191` so `MD=MDY=191`; `NI=64`, `IVAC=16` so `ND=80`. Then `NA=(MD+MDY)*ND+MD=30751`. `AMAT(NA,NA)` at 8-byte real is `30751² × 8 = 7 564 992 008` bytes ≈ **7.05 GiB**. `RS()` (EISPACK) is commented (`srcs/pamera_block_24.f:2660`); `W` is never filled then printed as “EIGENVALUES.” This is an unfilled dump plus a huge local array; whether that storage is placed on stack or heap is compiler/toolchain-specific. `srcs/materp_ap.f:80-84` already warned `NA*NA` vs `15*NJK*(NI+1)`.

- **Fix:** Guard `NEV<1` before `CHECK`, or heap-allocate with `STAT` and restore `RS()`, or delete the dead path.

---

#### F-39 uninitialised half-mesh pad slots are serialised to units 16 and 23

- **Severity:** major
- **Locations:** `srcs/tprgl1_block_ap.f:669` vs `:692` (VFORCE fills `I = 1 ... NI-1`, prints `I = 1 ... NI`); `srcs/tprgl2_block_ap.f:690` vs `:714` (BOPHYS, the same off-by-one on its own listing); `srcs/tprgl0_block_ap.f:2708-2731` vs `:2817` (PARVEC reconstructs `RMU(:,1:NI)` and writes `RMU(:,1:NVI)`); `srcs/tprgl2_block_ap.f:433` (METRIC fills `I = 1 ... NI` of arrays declared `0:NI`), `:78` (VMTOBO, `FBJAC`), `:742,:747` (BOPHYS, `BJACS` and the `NI+1` slot of `FTPP`/`FPPP`)
- **QAS3:** hits — the bundled `QAS3_fx_cur_bench_n1.data` deck (`NOWALL=+1`, `IVAC=16`, `NI=64`, `NVI=80`, `LMNS=191`, `NJK=6643`, `LMNB=305`) exercises every one of them
- **Trigger:** Any run. The values are heap-dependent, so a fresh process usually gets zero-filled pages and the corruption is invisible; it appears whenever the allocator hands back reused memory.
- **Impact:** Two independent shapes of the same defect.

  1. **Off-by-one listings.** `VFORCE` and `BOPHYS` each compute `PVP`/`PVPI`/`PARPVI`/`CJVP`/`CIVP`/`EQUIV` (respectively `PPI`/`PVPI`/`PARPVI`/`CJPI`/`CIPI`/`EQUI`) as half-mesh differences across `[S(I),S(I+1)]`, which defines `I = 1 ... NI-1`, then print `I = 1 ... NI`. There is no cell above `S(NI)`, so the last row of each `***** RECONSTRUCTED EQUILIBRIUM *****` table is whatever the allocator left behind. `BOPHYS` already zeroed one of its six columns explicitly (`pvpi(ni) = 0.`, `srcs/tprgl2_block_ap.f:706`), which is the shape of the bug in miniature.

  2. **Unwritten extents in the unit-23 restart record.** `PARVEC` writes seven unformatted records to `fort.23`. Four of them serialise arrays whose full extent it never fills: `RMU(LMNS,NVI)` is reconstructed only over the plasma column `I = 1 ... NI` from `C7`/`C8`/`C10`, which exist only there, and is not written at all under `MODELK=1`; `R`, `Z`, `BJAC`, `SIGBS`, `GSSL`, `GSTL`, `GTTL`, `BJACS` and `FBJAC` are declared with a `0:` lower bound but filled from `I = 1`; and `FTPP`/`FPPP` carry an `NI+1` slot only to match `FTP`/`FPP`, which do use it.

  On the bundled deck, two runs of the same binary that differ only in `MALLOC_PERTURB_` produce a `fort.23` differing in 452,056 bytes across exactly twelve ranges -- `RMU(:,65:80)`, then `R(:,0)`, `Z(:,0)`, `BJAC(:,0)`, `SIGBS(:,0)`, `GSSL(:,0)`, `GSTL(:,0)`, `GTTL(:,0)`, `FBJAC(:,0)`, `BJACS(:,0)`, `FTPP(65)`, `FPPP(65)` -- plus 41 bytes of `fort.16` and one row of each stdout listing. Nothing reads these slots: the eigenvalue, growth rate, iteration counts and every other published field are bit-identical between the two runs, so the damage is confined to what downstream consumers of `fort.16` and `fort.23` read back.

  3. **The IVAC=0 vacuum-extension slots.** `FPP` and `FTP` are allocated `(NI+1)` (`srcs/tprgl0_block_ap.f:1257`) and filled by `EQINVM` over `J = 1 ... NI`; the only statements in the tree that assign index `NI+1` are `ftp(ni+1) = 1.5*ftp(ni) - 0.5*ftp(ni-1)` and its `fpp` twin (`srcs/tprgl3_block_ap.f:567-568`), inside `VACMET`, which `mtaskb` calls only under `if (ivac .ne. 0)`. On the fixed-boundary path the slots are therefore never assigned, and `PARVEC` serialises both arrays whole (`srcs/tprgl0_block_ap.f:2922`). The bundled deck hides this because it runs `IVAC=16`; with the deck's `IVAC` set to 0 (and `AL0`/`EPSPAM` moved onto the fixed-boundary eigenvalue's scale, `-7.000E-07` and `1.0000E-06`), two runs differing only in `MALLOC_PERTURB_` produce a `fort.23` differing in exactly sixteen bytes, at elements 194 and 259 of the record `write (iunit_23) s, pth, fpp, ftp, cj, ci, pp, parity` — `fpp(ni+1)` and `ftp(ni+1)` — carrying the two fill patterns verbatim (`0xFE` against `0xAA`). Nothing numerical reads them on that path: the sole consumer of index `NI+1` is `LHSMAT`'s vacuum branch (`srcs/tprgl5_block_ap.f:113-150`), guarded by `if (i .gt. ni)` inside a loop to `NI+IVAC`. **Fix:** `EQINVM` defines `FPP(NI+1) = 0.` and `FTP(NI+1) = 0.` where its radial fill ends (`srcs/tprgl0_block_ap.f:1552-1553`) — zero because a deck with no vacuum region has no vacuum-side flux derivative, the same padding convention as the `I=0` and `FTPP`/`FPPP` slots above — and `VACMET` still overwrites both whenever `IVAC` is non-zero, so every free-boundary output is bit-identical. **Verification:** `tests/coverage/run_coverage_regressions.sh` case `ivac_0_fixed_boundary`, which fails the determinism assertion on the pre-fix tree by exactly those sixteen bytes and passes after; the bundled deck's `fort.16`, `fort.22` and `fort.23` are byte-identical across the change.

- **Fix:** Print the range that is defined and say so: both listings loop `I = 1 ... NI-1` under a `HALF MESH QUANTITIES, DEFINED ON I = 1 ... NI-1` header line. Assign the ranges that are written: `RMU = 0.` at the head of `PARVEC`, because a vacuum region carries no fluid parallel displacement, so zero is the value there and not merely a safe filler; and an explicit zeroing of the `I=0` pad in `METRIC`/`VMTOBO`/`BOPHYS` and the `I=NI+1` pad of `FTPP`/`FPPP`, because those slots are indexing padding for which no physical value exists. Narrowing the `write` extents instead would change the `fort.23` record layout and break every external post-processor, so the padding is defined rather than dropped.
- **Also fixed, same statements:** both listings now divide by the per-row half-mesh volume, `VVPH(I)` in `srcs/tprgl1_block_ap.f:708,711` and `VPH(I)` in `srcs/tprgl2_block_ap.f:771`, instead of the scalar left over from the fill loop's last cell. Invisible on the bundled deck (`PARPAV` is identically zero), but with a uniform hot-species parallel pressure `PBMNC = 1e-2` in `fort.18` the correct column is exactly `1.0000E-02` on every row and the old code printed `1.0000E-02` to `1.1068E-02`.

---

#### F-41 buffered output writeback failure can return success

- **Severity:** major
- **Locations:** `srcs/materp_ap.f:323-325` (normal standalone exit); `srcs/tpr_modules_ap.f:147-181` (corrected flush/sync/close path); `tests/coverage/run_coverage_regressions.sh:239-270` (paired-output lifetime)
- **QAS3:** latent — the bundled run needs a filesystem writeback failure
- **Trigger:** A solver output filesystem that exhausts its quota or capacity after formatted and unformatted unit buffers have accepted records but before process termination.
- **Impact:** The standalone program originally left units 16, 17, 19, 22, and 23 to implicit process-termination closure. In an executed selector-coverage run on the user-quota `/tmp` tmpfs, both solvers printed complete success receipts and returned status 0, but one run's `fort.16`, `fort.22`, and `fort.23` were truncated together at their final buffered writes. This produces apparently successful but unusable or incomplete downstream artifacts. It is distinct from F-39: the bytes that reached storage were deterministic; later bytes never reached storage at all.
- **Fix:** On the standalone path only, flush each connected output unit, call POSIX `fsync` on its gfortran `FNUM` descriptor, close it, and terminate nonzero if any step reports failure. The library path does not call this routine because an embedding host owns the reassigned units. Independently, discard each selector pair only after all its receipt and byte-comparison assertions pass, bounding the coverage runner's live scratch footprint to one pair rather than roughly 1.2 GB.
- **Verification:** `tests/runner_outputs/run_output_close_regressions.sh` links the production module, buffers a record to `/dev/full`, and requires the production writeback diagnostic plus nonzero status. The full eight-case coverage suite passed on the quota-constrained `/tmp` after incremental deletion; it also passed on disk-backed `/var/tmp`.

---

### Vacuum, wall, and IGREEN

#### F-12 QVAC STOP fires for IVAC=0

- **Severity:** major
- **Locations:** `srcs/tprgl0_block_ap.f:519`
- **QAS3:** hides (`IVAC=16`, `QVAC=1.6001`)
- **Trigger:** Fixed-boundary deck (`IVAC=0`) with unused vacuum line `QVAC<=1` (zeros)
- **Impact:** Abort on a parameter that is not used in that mode.

```fortran
      if (ivac.ne.0.and.pvac.le.1.0 .or. qvac.le.1.0) stop
```

Fortran `.and.` binds tighter than `.or.`:

```text
(ivac.ne.0 .and. pvac.le.1.0) .or. (qvac.le.1.0)
```

No error message, and the bare failure `STOP` shares the process-success problem in F-32.

- **Fix:** Apply the vacuum guard only when `IVAC/=0`, then terminate nonzero with a diagnostic if either active parameter is invalid.

---

#### F-13 IGREEN is not a Green-function vacuum

- **Severity:** major
- **Locations:** `srcs/tprgl5_block_ap.f:409-424`, `:1025-1032`; `srcs/tprgl0_block_ap.f:241` (`GREEN'S FUNCTIOM VACUUM (not fully implemented)`), `:1415-1421`
- **QAS3:** hides (`IGREEN=0`, `IVAC=16`)
- **Trigger:** `IVAC=0` and `IGREEN/=0`
- **Impact:** `IGREEN` does not activate a Green-function exterior-vacuum calculation. Official STELLOPT documentation describes it as intended for that purpose but not implemented.[^2] In this source, with `IVAC=0`, `IGREEN/=0` disables the fixed-boundary outer-surface matrix zeroing. This is an unsupported boundary-relaxation path, not a physical Green-vacuum result; the source alone does not establish a mode classification or quantitative bias.

`IVAC>0` is a pressureless pseudoplasma to a `NOWALL` conducting wall (Drozdov / scaled-PVI / extrapolated), not VMEC free-boundary + `MGRID`. Converter reads `mgrid_file` and discards it. That method contract is documented in `srcs/materp_ap.f:86-108` and is **not** F-13; F-13 is the stubbed `IGREEN` switch.

`GATVAC` is commented in `MTASKB` and is not in the Makefile. `NOWALL=-2` is mutated to `-1` inside `PLAVAC` before `VACMET`.

- **Fix:** Reject `IGREEN/=0` with a nonzero failure unless and until an implemented, verified Green-vacuum operator is supplied. Otherwise use and explicitly report the supported `IVAC`/conducting-wall pseudoplasma model.

---

#### F-37 mtaskb keeps computing after PLAVAC/VACMET set lrun_error

- **Severity:** major
- **Locations:** `srcs/tprgl0_block_ap.f:1191-1344` (`mtaskb`: `PLAVAC` at `:1282`, `CONWAL` at `:1294`, `VACMET` at `:1307`, `BOPHYS` at `:1319`, no `lrun_error` test); `srcs/tprgl3_block_ap.f:269-273, 281-285, 304-308` (`PLAVAC` `NOWALL=-2` rejections return before `rwall/zwall` are filled at `:298-299`), `:577-580` (`VACMET` intersection sets `lrun_error` at its end); `srcs/materp_ap.f:184`
- **QAS3:** hides (valid `AWALL=6.5` wall; no vacuum rejection)
- **Trigger:** `IVAC>0` with a wall that `PLAVAC` or `VACMET` rejects (`AWALL<1`, `DXWLMN<0`, wall crossing the axis, or intersecting pseudo-surfaces)
- **Impact:** `lrun_error` is only tested once, in `materp` after `mtaskb` returns. Inside `mtaskb` the failure is not propagated: after a `PLAVAC` `NOWALL=-2` early return, `VACMET` reads `rwall/zwall` that were never filled; after either routine flags an error, `BOPHYS` still rebuilds the Boozer physics. The operator gets downstream diagnostics computed from an invalid vacuum instead of the root cause, and the eventual bare `STOP` exits 0 (F-32).

Executed (2026-09-02, scratch build of `04dcf9af`, `NOWALL=+1`, `AWALL=0.5`): `VACMET` prints `VACUUM PSEUDO-SURFACES INTERSECT:  BJACMX =  1.8196E+00ON SURFACE =  3` (format 334 has no separator) and sets `lrun_error`; `BOPHYS, RECONSTRUCTED EQUILIBRIUM` follows with the full table, plasma volume, and Alfvén frequency; the process exits 0 after 277 lines. The `PLAVAC` `NOWALL=-2` early returns were not executed.

This was described inside the pre-correction F-18 section, which the 2026-08-30 correction dismissed as a whole; it is a separate defect from F-18's `STATUS='NEW'` behavior and from F-32's exit status.

- **Fix:** Test `lrun_error` (or a returned status) immediately after `PLAVAC`, `CONWAL`, and `VACMET` and return from `mtaskb` before the next stage. Terminate nonzero in `materp` (F-32).

---

#### F-40 NOWALL=0 reads six wall arrays that nothing on that path writes

- **Severity:** minor
- **Locations:** `srcs/tprgl0_block_ap.f:175-178` (TPRALLOC_B allocates `rwall`, `rtwall`, `rpwall`, `zwall`, `ztwall`, `zpwall` and leaves them undefined); `srcs/tprgl3_block_ap.f:527-541` (VACMET reads all six unconditionally); `srcs/tprgl3_block_ap.f:142,236` (PLAVAC fills them only on its `NOWALL=-1` and `NOWALL=-2` branches); `srcs/tprgl3_block_ap.f:432-447` (CONWAL fills them only at `NOWALL=1`, called from `srcs/tprgl0_block_ap.f:2063`); `srcs/tprgl3_block_ap.f:510-518` (`nwalt = ABS(nowall)` in the `svac3`/`svac6` coefficients)
- **QAS3:** misses — the bundled deck runs `NOWALL=+1`, where CONWAL fills all six; the defect needs `NOWALL=0`
- **Trigger:** Any run with `NOWALL=0` (wall extrapolated from the plasma-vacuum interface) and `IVAC` non-zero. Heap-dependent, like F-39: a fresh process usually gets zero-filled pages.
- **Impact:** Latent, not observed. `VACMET` forms `svac3*rwall(jk)` and `svac6*rwall(jk)` (and the five siblings) from memory no branch on this path assigned. It survives only because `svac3` and `svac6` both carry the factor `nwalt = ABS(NOWALL)`, which is 0 here, so the residue is multiplied by zero and the `NOWALL=0` results are reproducible across allocator fills today. That is an accident of the coefficient, not a guarantee: `0*Inf` and `0*NaN` are NaN, so any allocator residue that happens to decode as an infinity or a NaN propagates into the pseudo-vacuum metric and from there into every published number. The defect is the unconditional read of undefined memory, not the arithmetic that currently absorbs it.
- **Fix:** `mtaskb` defines all six arrays as zero on the `NOWALL=0` branch, immediately after `PLAVAC` returns and before the `NOWALL=1` `CONWAL` call (`srcs/tprgl0_block_ap.f:2050-2057`). Zero is the value, not a filler: `NOWALL=0` prescribes no wall at all. Guarding the read inside `VACMET` instead was rejected — it would duplicate the `nwalt` selector logic in a second place and leave the arrays undefined for any future reader.
- **Verification:** `tests/coverage/run_coverage_regressions.sh` case `nowall_0_extrapolated` asserts exit status, the eigenpair receipts and residual gate, and `fort.16`/`fort.22`/`fort.23`/`tpr16_dat_pvi`/stdout determinism under `MALLOC_PERTURB_=1` against `=85`, so any change that makes the residue reachable again surfaces as a determinism failure rather than a silent wrong answer. The bundled deck (`NOWALL=+1`) is byte-identical across the change and every regression suite under `tests/` passes.

---

#### F-38 the tree is not linkable into STELLOPT's stellopt_kink.f90

- **Severity:** major
- **Locations:** `srcs/tpr_modules_ap.f:53` (the result globals present only as a comment; no `MLMNV`/`MLMNB`/`MLMNS`); `srcs/tprgl0_block_ap.f` (`TPRALLOC_B`/`TPRALLOC_A`/`TPRALLOC_S` only, no `TPRALLOC`, no `TPRDEALLOC`; 14 `error stop` sites in `STABIN`); `srcs/pamera_block_24.f` (two `error stop 1` sites; 11 literal `write (16,...)` statements); `srcs/materp_ap.f` (the allocator calls live in the main program); `srcs/tprgl0_block_ap.f` and `srcs/tprgl3_block_ap.f` (`tpr16_dat_pvi`/`tpr16_dat_wall` opened `STATUS='NEW'` on hard-wired unit 89, never closed in `EQINVM`); `srcs/tprgl0_block_ap.f:825-831,849-850` (the seven dimension defaults and the mandatory format-1017 record read); `srcs/Makefile` (no library target)
- **QAS3:** latent — the standalone program runs one case per process, so none of this is observable through the bundled deck
- **Trigger:** Link this tree into a host that runs more than one case per process, i.e. STELLOPT's `stellopt_kink.f90` loop
- **Impact:** The host calls `CALL TPRALLOC` before `EQINVM` and `CALL TPRDEALLOC` before its `CYCLE` and after `MTASKS_AP` (`stellopt_kink.f90:176-205`); neither symbol exists here, so the link fails. Even with the link satisfied, five further gaps break the contract independently:
  1. the module-scope arrays stay live after a run, so the second `EQINVM` fails its `LFRZ` allocation with libgfortran status 5014;
  2. the host reads `wp_global`, `wk_global`, `omega_global`, `growth_global` (`:203-206`) and sets `MLMNV`/`MLMNB`/`MLMNS` (`:74,75,157`), none of which are declared, and without a sentinel a rejected case would return the previous case's eigenpair;
  3. `STABIN` and `PAMERA` terminate the process *after* the host's only checkpoint (its `lrun_error` test following `MTASKB`), so a deck the host meant to skip kills the optimizer instead;
  4. the literal `write (16,...)` statements ignore `iunit_16`, so the host's per-case unit assignment silently interleaves solver output into whatever occupies unit 16;
  5. `tpr16_dat_pvi`/`tpr16_dat_wall` are opened `STATUS='NEW'` under hard-wired names, so the second case in the host's working directory aborts on "File exists" — see the F-18 dismissal, which is superseded by this entry;
  6. `EQINVM` defaults `NJ`, `NK`, `IVAC`, `LSSL`, `LSSD`, `MMAXDF`, `NMAXDF` internally and then reads them from a *mandatory* deck record (format 1017), so the host's assignments (`:71-80`, `:154-164`) are discarded twice over — and STELLOPT's shipped deck `BENCHMARKS/STELLOPT_TEST/TERPSICHORE/terpsichore_input_00` carries no such record: it goes straight from `MM NMIN NMAX MMS NSMIN NSMAX NPROCS INSOL` to the Boozer table, so the `1017` read lands on the deck's comment banner and libgfortran terminates the host process with "Bad value during integer read".

  The allocator split is the reason `TPRALLOC` cannot simply allocate: `TPRALLOC_B` is sized by `LMNB`/`LMNL`, which `EQINVM` derives from the Boozer table, and `TPRALLOC_A`/`TPRALLOC_S` by `LMNS`, which `STABIN` derives from the stability table. None of those extents exist at the point the host calls `TPRALLOC`.

- **Fix:** Add `TPRALLOC` (reset `lrun_error`, arm the four globals with `tpr_result_unset`) and `TPRDEALLOC` (the single guarded inverse of every module-scope allocation) next to the existing allocators; move `TPRALLOC_B` to the tail of `EQINVM` and `TPRALLOC_A` to the head of `MTASKA`, where their extents exist, mirroring `MTASKS_AP`'s existing `TPRALLOC_S` call. Declare the globals and the `MLMN*` bounds in `tpr_param`; publish growth in `ENERGY` and `WP`/`WK`/`OMEGA2` in `MTASKS_AP`. Convert `STABIN`'s and `PAMERA`'s terminations to `lrun_error` + `return`, guard `MTASKA` and `MTASKS_AP` on entry, and terminate in `materp` instead so the standalone status contract (F-32) is unchanged. Route the literal unit-16 writes through `iunit_16`, open the unit-89 files `STATUS='REPLACE'` and close them, and add a `libterpsichore.a` target. Make the dimension record optional rather than mandatory: drop the seven internal defaults so the host's assignments survive, and have `EQINVM` read the next deck line as text and `BACKSPACE` — a data line is the record and is read as before, a comment or blank line means the record is absent, the host's values stand and the comment banner is skipped to the Boozer table. Detection has to be by inspection, not by a host-set flag, because STELLOPT sets no such flag. Neither half may be silent: a present-but-unreadable record is rejected, and an absent record with `NJ`, `NK`, `LSSL`, `LSSD`, `MMAXDF` or `NMAXDF` still zero is rejected too (`IVAC` is exempt, since `IVAC=0` is the legal fixed-boundary setting).

---

#### F-26 NOWALL=-1 lmnb1 may be uninitialized

- **Current-worktree resolution:** `lmnb1` is initialized to 0 and the
  helical-axis wall modulation (`torwal` shift of `rwall`/`rpwall`/`rmxwal`/
  `rinwal`) runs only when an `(m=0, |n|=NPER)` anchor exists. An earlier
  revision of this tree rejected the anchorless case; that rejected every
  axisymmetric wall deck and was reverted on 2026-09-04. The bullets below
  retain the tag-1.2 before-state.

- **Severity:** major (latent crash off the advertised path; not critical under the rubric)
- **Locations:** `srcs/tprgl3_block_ap.f:199-206`
- **QAS3:** hides (`NOWALL=+1`)
- **Trigger:** `IVAC>0`, `NOWALL=-1` (wall scaled from PVI), Boozer table lacking `m=0`, `|n|=nper` in the first `ln0` slots
- **Impact:** `lmnb1` unset, then used as `tcos(jk,lmnb1)` / `nb(lmnb1)` index.

```fortran
       do l=1,ln0
         if (abs(nb(l)).eq.nper)then
           lmnb1=l
         end if
       end do
       ...
         rwall(jk)  =  rwall(jk)  - 0.5*torwal*(1.0+tcos(jk,lmnb1))
```

The loop bound is correct as written: `MB/NB` are filled m-major (`srcs/tprgl0_block_ap.f:561-571`, `do M=0,MM / do N=NMIN,NMAX`), so the `m=0` modes occupy slots `1..ln0`, and `ln0` counts exactly those (`srcs/tprgl3_block_ap.f:112`). Widening the search to the full table would pick the last `(m>0, |n|=nper)` entry and feed `tcos(jk,lmnb1)` with the wrong poloidal harmonic. The only failure is a table with no `(m=0, |n|=nper)` entry.

- **Fix:** Initialize `lmnb1=0` before the loop and skip the helical-axis wall modulation when no `(m=0, |n|=nper)` anchor was found: the term corrects for a helical axis, and a table without that harmonic has none (every axisymmetric equilibrium). Rejecting instead would make `NOWALL=-1` unusable for tokamaks. Do not widen the search to `m/=0` modes.

---

### Build and docs

#### F-06 `make newcase` removes the wrong object name

- **Severity:** minor
- **Locations:** `srcs/Makefile:123-125` vs `:67-77`, `:102-103`, `:117-118`
- **QAS3:** n/a
- **Trigger:** `cd srcs && make newcase`
- **Impact:** `rm: cannot remove 'blas3r90.o': No such file or directory`, then `make: *** [Makefile:124: newcase] Error 1` and `make` exits 2 (GNU make 4.4.1; the `1` in the message is `rm`'s status). Default `make tpr_ap.x` works via suffix rules on the real names.

Stale explicit rules also name `tprgl3.module_ap.f` / `blas3r90.f`. Those rules are not executed by default `make`; they poison `newcase`.

- **Fix:** `rm -f … blas3rf90.o`; align explicit rules with `tprgl3_block_ap.f` / `blas3rf90.f`.

---

#### F-17 NOTICE misidentifies the product and breaks the tags link

- **Severity:** minor
- **Locations:** `NOTICE.md:3,7`
- **QAS3:** n/a
- **Impact:** `NOTICE.md` calls TERPSICHORE “an open source **fixed-boundary equilibrium** code.” It is a 3-D ideal-MHD **stability** solver[^1]. `NOTICE` points at `README_tags.md`; the committed file is `README_tags` (no `.md`).

- **Fix:** “3-D ideal-MHD stability code.” Point at `README_tags`.

---

## Originally uncertain at tag 1.2

These historical records stay on the list so they are not silently dropped.
Current dispositions are recorded in the resolution matrix above: F-20 and F-21
were subsequently confirmed and resolved, F-25's exact catalog allegation was
dismissed, and F-34 remains uncertain. Do not quote historical production
reachability as proven.

### F-34 sign-insensitive convergence with no generalized eigen-residual

- **2026-09-03 resolution:** Production reachability remains uncertain. The
  corrected solver independently computes and gates the normalized generalized
  residual before publication, so the demonstrated publication hazard from the
  sign-insensitive component test is closed even if such an iterate occurs. This
  is not full physical certification: the residual gate does not establish the
  correctness of the assembled operator, mode identity, lowest eigenvalue,
  model/wall interpretation, or discretization/convergence.

- **Score:** 88
- **Prior audit ID:** `NUM-002`
- **Locations:** `srcs/pamera_block_24.f:653-667, 2298-2318`; `CONTROL` residual path at `:2367-2437` is called only when `NITMAX==1` (`:673-681`)
- **Claim:** The eigenvalue path accepts convergence solely when `NXCOMP==NYCOMP==0`. Those counts compare `abs(abs(old)-abs(new))`, so independent component sign flips can satisfy the test. The eigenvalue path does not compute or gate a normalized generalized residual such as
  \[
  \frac{\lVert Ax-\lambda Bx\rVert}
       {\lVert A\rVert\lVert x\rVert+|\lambda|\lVert B\rVert\lVert x\rVert}.
  \]
- **QAS3:** latent (reaches the component-change test; the archived output reports zero counts, but no independent residual)
- **Why uncertain:** The criterion is sign-insensitive by construction: for `XOLD=(1,1)` and `X=(1,-1)` every `ABS(ABS(XOLD)-ABS(X))` is zero, so both counts are zero although the two vectors are orthogonal. That shows the test cannot distinguish an iterate from a component-wise sign-flipped one; it does not show that inverse iteration in PAMERA ever produces such a pair. This review did not construct a reachable counterexample for PAMERA's structured matrix representation, so the missing residual remains an unresolved potential major numerical defect rather than a confirmed wrong QAS3 eigenpair. The absence of any residual gate is itself confirmed under F-15.
- **Probe:** Reconstruct the production generalized pencil, compute the normalized residual independently for every accepted iteration result, and search repeated seeds/near-degenerate mode families for zero component counts with a non-small residual. If reachable, replace acceptance with a sign-consistent vector metric plus the residual gate.

---

### F-21 LMNB vs LMNV unenforced heap / assumed-size OOB

- **2026-09-03 resolution:** **Confirmed and resolved.** Sparse-table probes
  reached the invalid cases; the corrected reader rejects empty, axis-less, or
  `LMNB < LMNV+1` tables before allocation and indexing.

- **Score:** 88
- **Locations:** `srcs/tprgl0_block_ap.f:42-43, 96-97, 543-557, 681-687, 926-934`; `srcs/tprgl1_block_ap.f:58-60, 135-144, 271-287`
- **Claim:** Boozer `LMNB` (count of 1s in the LFRZ table) sizes `TCOS/TSIN/FR/FZ/FVJAC`. Mapping loops `L=1,LMNV` with `LMNV=MPNT` from `fort.18`. `ML/NL` are `LMNB-1`, indexed by `L=1,LMNV` ⇒ invariant **`LMNB >= LMNV+1`** for `ML`. Assumed-size `tcos(njk,*)` and dummy `fr(lmnv,*)` are **not** covered by `-fbounds-check` when `lmnv` exceeds the actual allocation. Old `MLMNV`/`MLMNB` STOPs are commented out.
- **QAS3:** hides (`LMNB=305`, `LMNV=94`)
- **Why uncertain:** Complete static call-path, **not executed** on a sparse Boozer table in this review. Auditor left it unresolved rather than confirmed.

`LMNB=0` (all-zero table) is `ALLOCATE ML(-1)` / `AL(-1,*)`. Missing `(0,0)` leaves `lmnb0=0` and `FR(0,NI)`. Related, also unexecuted on QAS3 (table includes `(0,0)`).

- **Probe:** Deck with `MM=0`, `NMIN=NMAX=0` against QAS3 `fort.18` (`MPNT=94`) under `-fcheck=all`.

---

### F-25 BOPHYS FPARJP “NOT QUITE RIGHT”

- **2026-09-03 resolution:** **Dismissed as an exact catalog allegation.** The
  alleged geometric consumer is dead: when `LCURRF=9`, downstream `PARJP` is
  rebuilt from `PARKUR/SIGMAB`, and no geometric path consumes `FPARJP`. This
  does not validate the non-9 magnetic-construction path: for `LCURRF != 9`,
  `FPARJP` feeds `PARJP` and the `MODELK=0/2` `A5` term, but no independent
  parallel-current oracle with the same Boozer normalization was available.
  Its non-9 physics therefore remains outside the validation ceiling.

- **Score:** 82
- **Locations:** `srcs/tprgl2_block_ap.f:862-864`; used as NI current in `merce` and as `A5=PARJP` when `MODELK=0` (`srcs/tprgl5_block_ap.f:664-675`)
- **Claim:** Live assignment, outside the `LCURRF==9` branch:

```fortran
           FPARJP(LMNB0,I) = curfac * FPARK(LMNB0,I)       !NOT QUITE RIGHT FOR GEOMETRIC CONSTRUCTION
```

- **QAS3:** latent (the assignment runs with `LCURRF=1`; no independent parallel-current oracle). With `LCURRF==9`, the code later overwrites `PARJP`.
- **Why uncertain:** Author comment flags a physics defect. This review had no independent parallel-current oracle, so it is not confirmed as a wrong number.

---

### F-20 CONTRIBUTING cites pipelines that are not in the published tree

- **2026-09-03 resolution:** **Confirmed and resolved.** The live GitLab API
  reported no configured CI path and an empty pipeline list, while
  `origin/master` had no CI definition. CONTRIBUTING now requires local tests
  without promising a remote pipeline.

- **Score:** 70
- **Locations:** `CONTRIBUTING.md:34`; no CI configuration in the reviewed tag
- **Claim:** “It will be tested on gitlab.epfl.ch as well (see pipelines).” The published tree has no `.gitlab-ci.yml`, `.github/`, Jenkinsfile, or Travis file, so a clone cannot inspect or reproduce that gate.
- **QAS3:** n/a (repository CI metadata, not deck behavior)
- **Why uncertain:** GitLab can provide remotely configured or parent-project pipelines that are not stored in this artifact. Source-only review proves only that the pipeline contract is absent from the published tree, not that upstream never runs one.
- **Fix if confirmed upstream:** Link the authoritative remote pipeline configuration and pin the tested source identity; otherwise ship the CI definition or remove the sentence.

`CONTRIBUTING.md:18` “As per the license, we kindly ask that you do not fork” is project policy, not an Apache-2.0 prohibition.

---

## Dismissed (with reason)

| Source | Why it is not a code finding |
| --- | --- |
| F-30 FILTER always negates \(A,B,\ldots\) | Intended VMEC negative-Jacobian contract (`srcs/tprgl0_block_ap.f:2035-2108`). QAS3 is VMEC. No BJAC-sign check is a limitation if someone feeds a positive-Jacobian equilibrium — advisory only |
| Vacuum `BJAC` at `ni+i` (old F-RT-15) | `NvI`-sized metric arrays match `IVAC`; not an off-by-one |
| Dirty `srcs/vmecv92terps.x` | Local worktree artifact, not part of tag 1.2. The repeatable `titi_*` pollution is separately confirmed as F-36 |
| `-O3` plus `-fbounds-check` | Quality/perf; no demonstrated wrong answer |
| “As per the license, do not fork” | Policy vs Apache-2.0; CLA is separate and real |
| No n-family isolation in `LFRZ` | Operator table; QAS3 lights both \(n \equiv 1\) and \(n \equiv 2\). Not a silent code error |
| Boozer `LMNB ≫` VMEC `LMNV` | Mapping truncation, method limitation |
| `IVAC` is not VMEC+MGRID free-boundary | Documented `NOWALL` models in `srcs/materp_ap.f:86-108` |
| Missing `implicit none` in `TPRALLOC_*` | Style except as the cause of F-03 |
| In-tree BLAS instead of `-lblas` | Self-contained |
| Unused `f6_*` goldens / `QAS3_fx_benchmark/run_terp.sh` | Duplicate harness; README points at `tests/` |
| “README claims conformal n=1 kink” | README does not claim a conformal wall |
| No OpenMP / ignored `NPROCS` | Official documentation says `NPROCS` is not used and should remain 1.[^2] The inert input is a documented capability limit, not a demonstrated solver-correctness defect |
| F-14 `NEGEIG/=0` as a code-error condition | The old entry already made the `STOP` conditional on a lowest-eigenvalue claim; that is a claim-acceptance rule, not a defect of the code. Shifted inverse iteration is documented to seek the discrete eigenvalue closest to `AL0`; it need not return the ordered minimum.[^2] The verified facts from that entry are retained elsewhere: `NEGEIG` and its accumulated pivot counts (`NXPNEG`, `NYPNEG`) are written to units 6 and 16 only and never consumed (`srcs/pamera_block_24.f:575, 2548-2549, 2605-2606`); the `NEV>1` shift and the commented-out spectrum deflation are under F-10 and Method limits; the direction-qualified inertia/shift gate is under F-19 |
| F-18 `STATUS='NEW'` wall files | Intentional no-overwrite behavior; the official runner removes both files before solving. A dirty-cwd rerun fails closed rather than silently overwriting evidence. The compute-after-failure paragraph that lived in this entry is re-filed as F-37. **Superseded 2026-09-03:** the behavior was changed to `STATUS='REPLACE'` with an explicit `close` under F-38. The dismissal reasoning held only for one run per directory; an embedding host runs many cases in one working directory, where a hard-wired name opened `STATUS='NEW'` aborts the second case. The evidence a rerun would have overwritten is `tpr16_dat_pvi`/`tpr16_dat_wall`, which no oracle reads |
| F-27 omitted physics fields | Merged into F-19, which now carries F-27's content: the omitted-field list, the string-only λ comparison with no numeric tolerance, and the direction-qualified inertia/shift gate. Limited observation and the fixed-line false-pass mechanism are one test-oracle defect, not two independent findings |
| F-25 exact geometric `FPARJP` allegation | The alleged geometric consumer is dead: with `LCURRF=9`, `PARJP` is rebuilt from `PARKUR/SIGMAB`, so no geometric path consumes `FPARJP`. The non-9 magnetic-construction `FPARJP`/`PARJP` path remains outside the physics validation ceiling because no independent same-normalization parallel-current oracle was available |

---

## Method limits that are not bugs

TERPSICHORE can still be the wrong instrument even when every `F-*` is fixed.

- **Not an equilibrium code.** VMEC/DESC/etc. must already have a 3-D \(wout\). 3-D coils (e.g. RMP coils) enter only as that equilibrium, not as a TERPSICHORE namelist.
- **One targeted discrete eigenpair near `AL0`, not the ordered MHD spectrum.** Official documentation says `NITMAX` converges the eigenvalue closest to `AL0`; EISPACK `RS()` is dead (F-28). `NEV>1` does not walk the spectrum: at tag 1.2 each pass set `AL0 = 0.95*max(AL0,ALAM)` (`srcs/mtasks_ap.f:248` at tag 1.2), which moves a negative shift toward zero, and the `1.0001*W(IEF)` deflating shift is commented out (`:176` at tag 1.2, `:172` here), so a more-negative mode below the first hit was never targeted (and F-10 corrupted the second pass anyway). The current tree rejects `NEV /= 1` at input and has dropped that per-pass update, so the limit is enforced rather than latent. `NEGEIG` is the Sylvester inertia count of eigenvalues below `AL0`; it is printed and never consumed. A lowest-eigenvalue claim therefore additionally requires a justified lower-bound shift below the candidate with `NEGEIG==0`, or an equivalent inertia-bracketing/shift scan, plus mode identity and resolution scans.[^2]
- **For `IVAC>0`, the vacuum region is a pressureless pseudoplasma terminated at a prescribed conducting wall.** It is not a Green-function exterior or coil-vacuum calculation. With `IVAC=0`, the implemented supported case is fixed boundary (F-13).
- **Mode family is the `LFRZ` table.** Isolation of tokamak \(n=1\) from other families is the operator’s job. Inverse iteration targets a discrete eigenpair near `AL0`; it does not by itself identify the globally most unstable mode.
- **`MODELK=0` on QAS3 selects the noninteracting anisotropic fast-particle stability model with reduced kinetic energy; it is not the Kruskal–Oberman model.**[^2] TERPSICHORE remains a global linear ideal-MHD stability framework,[^1] but the selector alone does not establish a pure ideal-MHD limit without identifying the associated anisotropy/fast-particle inputs. The bundled deck therefore does not establish an isolated ideal-MHD \(n=1\) external kink on a conformal wall: it uses `IVAC=16`, `NOWALL=+1` (prescribed Drozdov conducting wall), `NSTA=3`, a broad selected mode table, and `AL0=-6e-5`.
- **Axis iota in converters is forced 0** (`srcs/vmecv92terps.f:151`, `srcs/vmec2terps.f:114`). `CURTOR` is never ingested; net current is reconstructed from Boozer \(B_\theta,B_\zeta\) when `LCURRF≠2`.

---

## Historical suggested fix order (completed for confirmed defects)

1. **F-32, F-37, F-15, F-31, F-07** — nonzero failure status, failure propagation inside `mtaskb`, no publication after nonconvergence plus a separately computed normalized residual, corrected NI arithmetic, and replayable initialization.
2. **F-19, F-35, F-05, F-36** — a fail-fast, label-based scientific oracle with field-specific tolerances and clean temporary artifacts.
3. **F-01, F-03, F-02, F-04, F-16** — one Linux-buildable converter; provenance-bound round-trip of the shipped wout into the solver input; exercise it in the test.
4. **F-26, F-33, F-22, F-23, F-12, F-13** — wall/mode indexing, input validation, table bounds, and supported vacuum semantics.
5. **F-10, F-09, F-24, F-08** — lifetime, allocation ownership, typed factorization scratch, and singular-factorization handling.
6. **F-06, F-11, F-17, F-28, F-29** — remaining build/documentation and latent-path defects. Historical follow-up resolved F-20 and F-21; the exact F-25 geometric allegation was dismissed, while its non-9 physics path remains unvalidated; F-34 remains uncertain even though its publication hazard is closed.
7. **F-38, F-39, F-40, F-41** — added 2026-09-03 and outside the original ordering: the embedding contract (`libterpsichore.a`, `TPRALLOC`/`TPRDEALLOC`, the result globals and their sentinel, host-owned units, the optional deck dimension record), output determinism (nothing serialised that the solver did not compute), the undefined wall arrays read on the `NOWALL=0` path, and fail-closed standalone output writeback. They are covered by `tests/embedding/run_embedding_regressions.sh`, `tests/determinism/run_determinism_regressions.sh`, `tests/coverage/run_coverage_regressions.sh`, and `tests/runner_outputs/run_output_close_regressions.sh`; the coverage suite also carries the fixed-boundary determinism case that pins the `IVAC=0` half of F-39.

**Current defensible ceiling:** this checkout and its bundled QAS3 fixture support only a software-regression statement about selected formatted outputs from one frozen finite discretization. They do not certify a lowest eigenvalue, physical growth rate, isolated \(n=1\) mode, external kink, conformal wall, hybrid/RWM behavior, disruption avoidance, or experimental performance. A per-deck scientific claim additionally needs provenance-bound equilibrium/input/build identity, successful conversion and solver execution, deterministic initialization, documented model and wall scope, shift/inertia coverage, a normalized generalized eigen-residual, mode-family identity, and radial/angular/wall/model sensitivity or convergence evidence. The non-9 magnetic-construction parallel-current path (`LCURRF != 9`) has no independent same-normalization oracle here, and the residual gate is not full physical certification.

---

## Phase-3 commands (tag-1.2 reproductions)

**These reproduce the tag-1.2 before-state, not the current worktree.** Every
file, line number and expected exit status below is tag 1.2's; the defects they
demonstrate are fixed here, so run them against a tag-1.2 checkout — the
`git archive 04dcf9af` scratch materialization used in the second block — and
not against this tree, where the cited lines have moved and the probes no
longer fail. `gfortran` and `rg` must be on `PATH`; scratch binaries go in
`/tmp`. Do not use `Makefile_vmecv92terps` `LDFLAGS` on Linux (F-02).

```bash
REPO=$(git rev-parse --show-toplevel)   # run from inside the checkout
T=$(mktemp -d)
git -C "$REPO" archive 04dcf9af | tar -x -C "$T"   # 04dcf9af is tag 1.2
cd "$T"

# F-02 — Darwin Accelerate flags fail on Linux
gfortran -fdefault-real-8 -O0 -o /tmp/v92.x \
  srcs/vmecv92terps.f -Wl,-framework -Wl,accelerate
# expect: ld error, exit 1

# F-01 — shipped QAS3 wout is not this reader's layout
gfortran -fdefault-real-8 -O0 -g -fbounds-check -o /tmp/v92.x srcs/vmecv92terps.f
cp QAS3_fx_benchmark/wout_QAS3_fx_cur75_bench.txt /tmp/fort.8
rm -f /tmp/fort.18
(cd /tmp && ./v92.x)
# expect: runtime error at srcs/vmecv92terps.f:70, no /tmp/fort.18

# F-04 — vmec2terps runs; header NTOR0=1 vs shipped 94
gfortran -fdefault-real-8 -O0 -o /tmp/v2.x srcs/vmec2terps.f
cp QAS3_fx_benchmark/wout_QAS3_fx_cur75_bench.txt /tmp/fort.8
rm -f /tmp/fort.18
(cd /tmp && ./v2.x)
# /tmp/fort.18 field 9 is 1; QAS3_fx_benchmark/fort.18 field 9 is 94

# F-07
rg -n random_seed srcs || echo 'NO_RANDOM_SEED'

# F-31 — the second guard incorrectly reuses abs(hdsq)
sed -n '1062,1073p' srcs/tprgl2_block_ap.f

# F-32 — enumerate live bare STOP statements (case-insensitive; excludes
# column-1 comment lines). materp_ap.f:277 and vmec2terps.f:156 are normal
# completion; every other hit is a failure path that exits 0.
rg -n -i '^[[:space:]]+(if[[:space:]]*\(.*\)[[:space:]]*)?stop[[:space:]]*$' \
  srcs/tprgl0_block_ap.f srcs/materp_ap.f srcs/vmec2terps.f

# F-33 — NSTA is read, then used as a divisor before a positive guard
sed -n '1382,1452p' srcs/tprgl0_block_ap.f

# F-34 — component-magnitude convergence criterion and fall-through
sed -n '653,667p;2298,2318p' srcs/pamera_block_24.f

# F-35/F-36 — unchecked stages and persistent comparison artifacts
nl -ba tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh | sed -n '17,38p'

# F-06
(cd srcs && make -n newcase)
# recipes include: rm tpr_modules_ap.o tprgl0_block_ap.o blas3r90.o
# live `make newcase` prints "Error 1" and exits 2 on missing blas3r90.o;
# skip the live rm here so this repro does not delete untracked .o files
```

Executed probes (2026-09-02). These build and run in a scratch materialization of tag 1.2 so the git tree is untouched; each solver run takes about 10 s.

```bash
REPO=$(git rev-parse --show-toplevel)   # run from inside the checkout
T=$(mktemp -d)
git -C "$REPO" archive 04dcf9af | tar -x -C "$T"
(cd "$T/srcs" && make)                       # expect: exit 0
cd "$T/tests/QAS3_fx_cur_bench_n1"
D=../../QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data
cp ../../QAS3_fx_benchmark/fort.18 .

# baseline — exit 0; window diff exits 1 on the six timing lines only (F-05)
rm -f tpr16_dat_pvi tpr16_dat_wall
../../srcs/tpr_ap.x < "$D" > base.out; echo "BASE_EXIT=$?"
sed -n '365,367p;941,981p' base.out > w_out
sed -n '365,367p;941,981p' QAS3_fx_cur_bench_n1.out_reference > w_ref
diff -b w_out w_ref; echo "WINDOW_EXIT=$?"

# F-19 — the compared windows are blind to the convergence block
sed '356s/=    0/=    1/' QAS3_fx_cur_bench_n1.out_reference > mutated_ref.out
sed -n '365,367p;941,981p' mutated_ref.out > w_mut
diff -b w_mut w_ref > /dev/null; echo "WINDOW_EXIT=$?"        # expect 0
diff -b mutated_ref.out QAS3_fx_cur_bench_n1.out_reference > /dev/null
echo "FULL_EXIT=$?"                                             # expect 1

# F-33 — NSTA=0 dies with SIGFPE (exit 136)
sed '57s/NSTA =      3/NSTA =      0/' "$D" > nsta0.data
rm -f tpr16_dat_pvi tpr16_dat_wall
../../srcs/tpr_ap.x < nsta0.data > nsta0.out 2> nsta0.err; echo "NSTA0_EXIT=$?"

# F-32 — QVAC=0.5 is rejected by a bare STOP with no message and exit 0
sed '47s/1.6001e+00     +1/0.5000e+00     +1/' "$D" > qvac.data
rm -f tpr16_dat_pvi tpr16_dat_wall
../../srcs/tpr_ap.x < qvac.data > qvac.out; echo "QVAC_EXIT=$?"; wc -l qvac.out

# F-37 / F-32 — AWALL=0.5: VACMET flags an intersection, BOPHYS still runs, exit 0
sed '50s/6.5000e+00  1.5000e+00/0.5000e+00  1.5000e+00/' "$D" > awall.data
rm -f tpr16_dat_pvi tpr16_dat_wall
../../srcs/tpr_ap.x < awall.data > awall.out; echo "AWALL_EXIT=$?"
grep -n 'PSEUDO-SURFACES INTERSECT\|BOPHYS, RECONSTRUCTED' awall.out
```

---

## Discovery map (historical tag-1.2 classification)

Five mutually exclusive Crucible lenses plus one independent auditor (2026-08-29). Parent IDs before merge: `F-REQ-*`, `F-BEH-*`, `F-TST-*`, `F-RT-*`, `F-NUM-*` (69). The 2026-08-30 correction was a separate independent audit with its own lens labels (`NUM-*`, `ERR-*`, `RD-*`, `TV-*`, `RB-*`); the six it added are marked “Prior”. Stable IDs in this file are the post-audit set.

The dispositions in this map are the historical pre-fix assignments. Current
resolution and uncertainty are recorded at the top of this file.

<details>
<summary>Parent-ID → F-xx</summary>

| Parent | Became |
| --- | --- |
| F-BEH-02 + Phase-3 parse | F-01 |
| F-REQ-01 | F-02 |
| F-BEH-01, F-RT-09, F-NUM-09 geometry | F-03 |
| F-BEH-03 | F-04 |
| F-TST-01, F-TST-02, F-REQ-02 | F-05 |
| F-REQ-04, F-REQ-07 | F-06 |
| F-NUM-01, F-RT-08 | F-07 |
| F-BEH-11 PHIP1 | F-08 |
| F-RT-01, F-BEH-11 STAT | F-09 |
| F-RT-07 | F-10 |
| F-BEH-09 AIOTAX | F-11 |
| F-BEH-09 QVAC | F-12 |
| F-NUM-05 | F-13 |
| F-NUM-02 | F-14 (dismissed) |
| F-NUM-04 | F-15 |
| F-TST-06, F-REQ-05 | F-16 |
| F-REQ-11 + NOTICE identity | F-17 |
| F-RT-12, F-BEH-13 | F-18 (dismissed; its compute-after-failure paragraph re-filed as F-37) |
| F-TST-03 | F-19 |
| F-REQ-03, F-TST-07 | F-20 (uncertain) |
| F-BEH-05, F-RT-02 | F-21 (uncertain) |
| F-BEH-07, F-RT-04 | F-22 |
| F-BEH-12, F-RT-05 | F-23 |
| F-RT-06 | F-24 |
| F-NUM-12 | F-25 (uncertain) |
| F-BEH-10 NOWALL=-1 | F-26 |
| F-TST-04, F-TST-10 | F-27, merged into F-19 after final audit |
| F-NUM-14, F-RT-11 | F-28 |
| F-BEH-04 iasym | F-29 |
| F-NUM-15 | F-30 (dismissed) |
| Prior `NUM-001` | F-31 |
| Prior `ERR-001` | F-32 |
| Prior `RD-002` | F-33 |
| Prior `NUM-002` | F-34 (uncertain) |
| Prior `TV-003` | F-35 |
| Prior `RB-004` | F-36 |
| Pre-correction F-18 paragraph (F-RT-12 family), re-filed 2026-09-02 | F-37 |

</details>

---

## References

[^1]: Anderson, D.V., Cooper, W.A., Gruber, R., Merazzi, S., Schwenn, U. (1990). “TERPSICHORE: A Three-Dimensional Ideal Magnetohydrodynamic Stability Program.” In: *Scientific Computing on Supercomputers II*. Springer. https://doi.org/10.1007/978-1-4613-0659-7_8

[^2]: Princeton University, STELLOPT TERPSICHORE documentation: ideal-MHD sign convention and parameter semantics for `NPROCS`, `MODELK`, `NITMAX`/`AL0`, `NOWALL`, and unimplemented `IGREEN`. https://princetonuniversity.github.io/STELLOPT/TERPSICHORE.html

- SPC public repository: https://gitlab.epfl.ch/spc/public/terpsichore
- EPFL code description: https://www.epfl.ch/research/domains/swiss-plasma-center/research/theory/codes/research_theory_codes_terpsichore/
- Contact listed in `README.md`: Jonathan Graves, SPC-EPFL
- This file is a local 2026-08-29 review artifact, corrected 2026-08-30 and revised 2026-09-02, of tag `1.2` at `04dcf9af`. It is not a substitute for an upstream GitLab issue.
