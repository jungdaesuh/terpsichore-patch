# TERPSICHORE 1.2 bug list

_Local review artifact of published tag 1.2. Not an SPC-EPFL document. Whole-tree Crucible audit, 2026-08-29; source/physics correction, 2026-08-30._

---

## Snapshot and verdict

| Field | Value |
| --- | --- |
| Tree | `/path/to/terpsichore` |
| Audited source SHA | `04dcf9af3ceea7ef36198508f2beb5fafd9cef20` |
| Tag | `1.2` (`origin/master`) |
| Catalog introduced at | `3d44274a38e8eec7bf3b4eb2c103de901a5100bb` (adds only `BUGS.md`; audited source/tests remain byte-identical to tag 1.2) |
| Upstream | [gitlab.epfl.ch/spc/public/terpsichore](https://gitlab.epfl.ch/spc/public/terpsichore) |
| Review date | 2026-08-29 |
| Correction date | 2026-08-30 |
| Review type | Whole-tree file-set audit (not a PR delta) |
| Verdict | **FAIL_ITERATE** |
| Discovery | 69 candidates from 5 lenses, then independent audit |
| Scoring | 28 confirmed, 4 uncertain, 16 dismissed |
| Execution evidence | Original audit ran the native build, official QAS3 harness, converter/link probes, and focused failure probes. The 2026-08-30 correction rechecked source/static claims and official model documentation; it did not rerun the full solver |

> **What failed the review:** the core energy-principle solver is a real 3-D ideal-MHD code. The advertised VMEC conversion path and the QAS3 test contract do not match the shipped files. Quoted eigenvalues remain fail-open when inverse iteration does not converge, are not gated by a normalized generalized eigen-residual, and can be emitted after validation failures that still return process success.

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
    class v92,fail1,fail2,fail3,fail4 bad
    class f18,tpr ok
    class v2,test,wout mid
```

---

## How to read this list

Stable IDs `F-01` … `F-36` are the Crucible IDs. They do not move if line numbers later shift. `F-34` remains uncertain; `F-14`, `F-18`, and `F-27` are retained as dismissed or merged dispositions rather than renumbered.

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

**QAS3 column:** whether the bundled `QAS3_fx_cur_bench_n1` deck / wout **hits** the bug, **hides** it (sizes/flags avoid the path), or is **n/a**.

Phase-3 commands lived under `/tmp/terpsichore-crucible-verify/` and did not modify this git tree.

---

## Index of confirmed bugs

| ID | Sev | QAS3 | One-line claim |
| --- | --- | --- | --- |
| [F-01](#f-01-vmecv92terps-cannot-parse-the-shipped-qas3-wout) | critical | hits | `vmecv92terps` aborts on shipped wout (`it1` vs real `1.000`) |
| [F-03](#f-03-mnptf-typo-and-skipped-rz-copy-when-mpntmpntf) | critical | latent (F-01 aborts first) | `MNPTF` typo; `XRC/XZC` not copied when `mpnt==mpntf` |
| [F-15](#f-15-nitmax-exhaustion-still-prints-rayleigh-λ) | critical | hides (6/1500 iters) | Truncated inverse iteration still published as an eigenpair |
| [F-19](#f-19-oracle-is-hard-coded-line-windows-and-omits-load-bearing-fields) | critical | hits | Fixed line windows omit convergence, inertia count, wall, and most mode output |
| [F-26](#f-26-nowall-1-lmnb1-may-be-uninitialized) | critical | hides (`NOWALL=+1`) | Helical-axis wall index unset if no matching mode |
| [F-31](#f-31-hdsqni-guard-tests-hdsq) | critical | latent | NI Mercier denominator is clamped using the wrong variable |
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
| [F-33](#f-33-nsta0-reaches-mod-before-validation) | major | latent | External `NSTA=0` causes integer division by zero |
| [F-35](#f-35-test-script-masks-intermediate-command-failures) | major | latent | Only the final `diff` reliably controls script status |
| [F-04](#f-04-two-fort18-writers-neither-reproduces-the-shipped-file) | minor | hits | Writer/header mismatch breaks provenance; QAS3 `NTOR0` is unused |
| [F-06](#f-06-make-newcase-removes-the-wrong-object-name) | minor | n/a | `rm blas3r90.o`; real object is `blas3rf90.o` |
| [F-08](#f-08-phip1-use-after-free-on-the-qas3-wall-path) | minor | hits | Dead `phsign` reads deallocated `PHIP1` |
| [F-11](#f-11-printed-aiotax-is-1qonax-not-reconstructed-iota) | minor | hits | Deck echo; operators can treat 1.538 as equilibrium iota |
| [F-17](#f-17-notice-misidentifies-the-product-and-breaks-the-tags-link) | minor | n/a | “Fixed-boundary equilibrium code”; `README_tags.md` missing |
| [F-28](#f-28-nev1-check-allocates-a-dense-amatnana) | minor | hides (`NEV=1`) | ~7.05 GiB local array; `RS()` commented |
| [F-29](#f-29-iasym-is-read-and-never-consumed) | minor | hides (`iasym=0`) | `LASYM=T` wout desynchronizes |
| [F-36](#f-36-test-runner-leaves-untracked-titi-artifacts) | minor | hits | Normal modern-runtime test leaves two generated files untracked |

---

## Confirmed bugs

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

#### F-04 two fort.18 writers; neither reproduces the shipped file

- **Severity:** minor (provenance/reproducibility)
- **Locations:** `srcs/vmec2terps.f:67-87`, `srcs/vmecv92terps.f:74-107`, `srcs/tprgl0_block_ap.f:419-421`, `QAS3_fx_benchmark/fort.18:1`
- **QAS3:** hits
- **Trigger:** Convert the shipped wout with either program; compare line 1 to shipped `fort.18`
- **Impact:** The frozen equilibrium is not a reproducible output of the in-tree writers as they stand. A general `MPNT`/`MPNTF` mismatch can change the number of records consumed, but the QAS3-only `NTOR0` difference is read and unused.

`EQINVM` always interprets field 5 as `MPNT` (loop count) in format 40: `VOLI, GAM, ENM1, alpha, MPNT, NRHO, MPOL, NTOR, NTOR0, MN0, NIT, IFSQ, KPRES`.

| Writer | Field 5 | NTOR0 (field 9) |
| --- | --- | --- |
| `vmec2terps` (format label 840) | `mpnt` | hardcoded `1` |
| `vmecv92terps` (format label 840) | `mpntf` | raw `mpnt` |
| shipped `fort.18` | `94` | `94` |

Phase-3 `vmec2terps` on the QAS3 wout: exit 0, 12286 lines, header `NTOR0=1`. `header_match_shipped` = false.

`NTOR0` is read in `EQINVM` and then unused, so this particular field may not change λ — it still falsifies “this `fort.18` came from that wout via that converter.”

- **Fix:** Establish one SSOT writer. Round-trip the shipped wout and compare every integer/header field consumed by `EQINVM`; separately verify record count and geometry rather than treating the unused QAS3 `NTOR0` difference as a solver-output defect.

---

#### F-16 bench never runs the converters

- **Severity:** major
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:22-23`; `srcs/tpr_modules_ap.f:45` (`iunit_eq=18`; no `OPEN` of unit 18 under `srcs/`)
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
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:33-36`; `srcs/tprgl0_block_ap.f:1970-2016`; `srcs/pamera_block_24.f:2588-2616`
- **Trigger:** Change `IVAC`, `NI`, `XPLO`, PARVEC occupancy, convergence state, inertia count, or any omitted scientific field while the selected windows remain unchanged
- **Impact:** The official harness can false-FAIL unchanged physics because positions move, or false-PASS a scientifically invalid run because convergence, inertia count, Mercier diagnostics, wall geometry, and most eigenfunction amplitudes are not observed.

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

A discriminating mutation changed a non-converged-component count in the omitted 337–358 block from zero to one. The harness still returned success while a full-output comparison failed. This proves a current false-pass oracle, not only fragility under hypothetical line drift.

- **Fix:** Parse labels, not line numbers. Gate a normalized generalized eigen-residual, iteration/convergence status, the intended inertia-count condition, λ/growth with field-specific tolerances, and dominant `(m,n)` identity. Exclude timings. Shell status handling is F-35.

---

#### F-35 test script masks intermediate command failures

- **Severity:** major
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:17-38`
- **QAS3:** latent when an intermediate command fails and stale output survives
- **Trigger:** Failed `cd`, `make clean`, `make`, `cp`, solver, `ldd`, or `sed` followed by a final `diff` that can still consume stale or partial files
- **Impact:** The script has no fail-fast mode and does not check required command statuses. In both branches, only the final `diff` reliably determines the script exit status, so an earlier build/run failure can be replaced by a secondary comparison result or, with stale matching artifacts, success.

This is distinct from F-19: F-19 is an unsound scientific oracle even when every command succeeds; F-35 is shell failure-routing and stale-artifact dependence.

- **Fix:** Make every required stage fail the script immediately and remove stale outputs before the build/run. POSIX `sh` can use `set -eu` plus explicit pipeline handling; if `pipefail` is required, select and declare a shell that supports it.

---

#### F-36 test runner leaves untracked titi artifacts

- **Severity:** minor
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
    accDescr: PAMERA can print a Rayleigh quotient after NITMAX exhaustion, using a component-magnitude change test with no normalized generalized eigen-residual gate. Validation failures elsewhere can also return process success.

    start["INITX0 random_number F-07"]
    shift["SHIFT about AL0 targets a nearby discrete mode"]
    iter["inverse iteration"]
    cap["IK = NITMAX F-15"]
    resid["no normalized residual gate F-34"]
    out["OUTEIG prints ALAM"]

    start --> shift --> iter
    iter --> cap
    cap --> resid --> out
    cap -.->|"fall through"| out

    classDef bad fill:#fecaca,stroke:#b91c1c,color:#7f1d1d
    class cap,resid,out bad
```

---

#### F-07 unseeded `random_number` start vector

- **Severity:** major
- **Locations:** `srcs/pamera_block_24.f:538-546`, `:847-861`; no `random_seed` anywhere in `srcs/*.f`
- **QAS3:** hits (`NITMAX=1500`)
- **Trigger:** Every PAMERA eigenrun with `NITMAX>1`
- **Impact:** Start vector is processor/runtime RNG state and is not deck-controlled or receipt-replayable. Reproducibility is therefore unspecified across implementations and runs. Actual variation in λ or mode identity requires repeated-run evidence; it is not established by static source inspection.

`INITX0` writes `X` and `Y` via `random_number`; this is initialized memory, not garbage (F-RT-08). The defect is the missing reproducibility contract, not proof that every pair of executions differs.

- **Fix:** Seed from the deck or `RANDOM_SEED` with a documented integer and receipt the seed. Treat any `NITMAX`-capped run as nonconverged independently of the seed.

---

#### F-15 NITMAX exhaustion still prints Rayleigh λ

- **Severity:** critical
- **Locations:** `srcs/pamera_block_24.f:577-667`, `:2298-2318`, `:2596-2611`
- **QAS3:** hides (reference converged in 6 of 1500)
- **Trigger:** `NXCOMP+NYCOMP /= 0` after `IK=NITMAX` (tight `EPSPAM`, bad `AL0`, degenerate subspace)
- **Impact:** The stopping test is not a generalized-eigenproblem residual. After normalizing `X,Y`, the code counts components for which `abs(abs(old)-abs(new)) > EPSPAM`. If either count remains nonzero after `NITMAX`, execution still reaches `EIGEN` and `OUTEIG`, printing `ALAM`, `ALNORM`, and `NIT=NITMAX` for a nonconverged iterate.

- **Fix:** Treat `NIT=NITMAX` with `NXCOMP+NYCOMP /= 0` as a nonzero failure before eigenvalue/artifact publication. Never call these component-change counts residuals. A separately computed normalized generalized residual is required by F-34.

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

`RESTOR` restores stability matrices, not that geometry. `AL0` is then updated and the loop continues.

PAMERA `TMP*` arrays are never deallocated (leak per call; not the same class of bug).

- **Fix:** Move the equilibrium `deallocate` after `end do`. If `NEV>1` must rebuild geometry, do not free it per eigenpair.

---

#### F-09 ALLOCATE STAT never tested

- **Severity:** major
- **Locations:** `srcs/tprgl0_block_ap.f:50-55, 62-69, 96-103, 125-126, 177-201`; `srcs/vmecv92terps.f:95-103`
- **Trigger:** `ALLOCATE` failure (tight RAM, huge `NJ*NK*LMNS*NVI`)
- **Impact:** With `STAT=`, Fortran leaves the object unallocated and continues. Next use is undefined. Without `STAT`, gfortran would abort. `STAT` turns a fatal into fail-open.

`TPRALLOC_B` TCOS/TSIN, `TPRALLOC_S` nsw/wvac/XI, `EQINVM` MX/ML/FRV have **no** `STAT` (hard abort). Mix of policies.

`TPRALLOC_B/A/S` lack `implicit none`; `ierr*` are implicit `INTEGER` only because the names start with I.

- **Fix:** Check every `STAT=` immediately and terminate nonzero with the exact allocation name/status. Prefer one allocation-owner routine. Add `implicit none` in the allocators.

---

#### F-22 STABIN reads LFRZ M=0:55 past MMAXDF/2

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

- **Severity:** major
- **Locations:** `srcs/tprgl1_block_ap.f:607`; `srcs/blas3rf90.f:107-129`, `:414`; `srcs/Makefile:38` `-Wno-argument-mismatch`
- **QAS3:** hits (once per radial surface in `LAMNEW`)
- **Trigger:** Every lambda solve (`MODE=0`)
- **Impact:** `AL` is `REAL`, while `XMINV`/`SGEFA` declare the scratch pivot array `INTEGER`; the implicit interface therefore permits nonconforming argument association that the build suppresses with `-Wno-argument-mismatch`. The source does not establish a particular endian-dependent failure, so none is claimed. Independently and conclusively, `SGEFA` can set `INFO/=0` for a zero pivot, but `XMINV` ignores it and calls `SGESL`, which can divide by `A(K,K)`. `EPSMNV` is declared but unused.

```fortran
      call XMINV(AL(1,1),LMNL,LMNL,AL(1,LMNL+2),DET,EPSMNV,1,MODE)
```

In-tree BLAS is always linked (`LIBRARY` system BLAS commented out). That is self-contained, not a defect; the nonconforming scratch interface and ignored `INFO` are.

- **Fix:** Use a typed `integer :: ipvt(LMNL)` work array and a conforming explicit interface. If `INFO /= 0`, terminate nonzero before `SGESL`; do not publish a solve after a zero pivot. Remove the warning suppression only after the interface is conforming.

---

#### F-31 hdsqni guard tests hdsq

- **Severity:** critical
- **Prior audit ID:** `NUM-001`
- **Locations:** `srcs/tprgl2_block_ap.f:1062-1073`
- **QAS3:** latent — the Mercier path runs, but this review did not establish that the QAS3 denominators straddle `tiny`
- **Trigger:** Independently accumulated `hdsq` and `hdsqni` lie on different sides of `tiny`
- **Impact:** The `hdsqni` clamp is predicated on `abs(hdsq)`, not `abs(hdsqni)`. It can replace a valid NI denominator with `tiny`, or leave a near-zero/zero NI denominator unchanged before `1./hdsqni`. The resulting NI Mercier terms can be silently corrupted or become non-finite.

```fortran
         hdsq  =merge(hdsq  ,tiny,abs(hdsq)>=tiny)
         hdsqni=merge(hdsqni,tiny,abs(hdsq)>=tiny)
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
- **Impact:** Bare Fortran `STOP` returned process status 0 in the IVAC/QVAC rejection probe. Shell automation can therefore classify a rejected or internally failed run as successful. The final bare `STOP` at normal program completion is not the defect; failure paths sharing the same success status are.

- **Fix:** Give every validation/internal failure a nonzero termination status (`ERROR STOP` or an explicit nonzero process-status mechanism supported by the chosen Fortran baseline). Preserve zero only for normal completion and test the shell-visible status for representative failures.

---

#### F-33 NSTA=0 reaches MOD before validation

- **Severity:** major
- **Prior audit ID:** `RD-002`
- **Locations:** `srcs/tprgl0_block_ap.f:1385, 1447-1451`
- **QAS3:** hides (`NSTA=3`)
- **Trigger:** External stability input sets `NSTA=0`
- **Impact:** `mod(nper,nsta)` executes before any positive-value check, causing integer division by zero. The focused probe exited 136 (`SIGFPE`) instead of reporting an invalid deck.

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

#### F-26 NOWALL=-1 lmnb1 may be uninitialized

- **Severity:** critical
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

- **Fix:** Initialize `lmnb1` invalid, search the intended full mode table, and terminate nonzero before indexing if the required anchor is absent.

---

### Build and docs

#### F-06 `make newcase` removes the wrong object name

- **Severity:** minor
- **Locations:** `srcs/Makefile:123-125` vs `:67-77`, `:102-103`, `:117-118`
- **Trigger:** `cd srcs && make newcase`
- **Impact:** `rm: cannot remove 'blas3r90.o': No such file or directory` then Make error. Default `make tpr_ap.x` works via suffix rules on the real names.

Stale explicit rules also name `tprgl3.module_ap.f` / `blas3r90.f`. Those rules are not executed by default `make`; they poison `newcase`.

- **Fix:** `rm -f … blas3rf90.o`; align explicit rules with `tprgl3_block_ap.f` / `blas3rf90.f`.

---

#### F-17 NOTICE misidentifies the product and breaks the tags link

- **Severity:** minor
- **Locations:** `NOTICE.md:3,7`
- **Impact:** `NOTICE.md` calls TERPSICHORE “an open source **fixed-boundary equilibrium** code.” It is a 3-D ideal-MHD **stability** solver[^1]. `NOTICE` points at `README_tags.md`; the committed file is `README_tags` (no `.md`).

- **Fix:** “3-D ideal-MHD stability code.” Point at `README_tags`.

---

## Uncertain (not confirmed)

These stay on the list so they are not silently dropped. Do not quote them as proven bugs.

### F-34 sign-insensitive convergence with no generalized eigen-residual

- **Score:** 88
- **Prior audit ID:** `NUM-002`
- **Locations:** `srcs/pamera_block_24.f:653-667, 2298-2319`; `CONTROL` residual path at `:2367-2437` is called only when `NITMAX==1` (`:673-681`)
- **Claim:** The eigenvalue path accepts convergence solely when `NXCOMP==NYCOMP==0`. Those counts compare `abs(abs(old)-abs(new))`, so independent component sign flips can satisfy the test. The eigenvalue path does not compute or gate a normalized generalized residual such as
  \[
  \frac{\lVert Ax-\lambda Bx\rVert}
       {\lVert A\rVert\lVert x\rVert+|\lambda|\lVert B\rVert\lVert x\rVert}.
  \]
- **QAS3:** reaches the component-change test; the archived output reports zero counts, but no independent residual
- **Why uncertain:** A small generalized-pencil counterexample proves the criterion unsound in general. This review did not establish a reachable independent-sign-flip counterexample for PAMERA's structured matrix representation, so the missing residual remains an unresolved potential major numerical defect rather than a confirmed wrong QAS3 eigenpair.
- **Probe:** Reconstruct the production generalized pencil, compute the normalized residual independently for every accepted iteration result, and search repeated seeds/near-degenerate mode families for zero component counts with a non-small residual. If reachable, replace acceptance with a sign-consistent vector metric plus the residual gate.

---

### F-21 LMNB vs LMNV unenforced heap / assumed-size OOB

- **Score:** 88
- **Locations:** `srcs/tprgl0_block_ap.f:42-43, 96-97, 543-557, 681-687, 926-934`; `srcs/tprgl1_block_ap.f:58-60, 135-144, 271-287`
- **Claim:** Boozer `LMNB` (count of 1s in the LFRZ table) sizes `TCOS/TSIN/FR/FZ/FVJAC`. Mapping loops `L=1,LMNV` with `LMNV=MPNT` from `fort.18`. `ML/NL` are `LMNB-1`, indexed by `L=1,LMNV` ⇒ invariant **`LMNB >= LMNV+1`** for `ML`. Assumed-size `tcos(njk,*)` and dummy `fr(lmnv,*)` are **not** covered by `-fbounds-check` when `lmnv` exceeds the actual allocation. Old `MLMNV`/`MLMNB` STOPs are commented out.
- **QAS3:** hides (`LMNB=305`, `LMNV=94`)
- **Why uncertain:** Complete static call-path, **not executed** on a sparse Boozer table in this review. Auditor left it unresolved rather than confirmed.

`LMNB=0` (all-zero table) is `ALLOCATE ML(-1)` / `AL(-1,*)`. Missing `(0,0)` leaves `lmnb0=0` and `FR(0,NI)`. Related, also unexecuted on QAS3 (table includes `(0,0)`).

- **Probe:** Deck with `MM=0`, `NMIN=NMAX=0` against QAS3 `fort.18` (`MPNT=94`) under `-fcheck=all`.

---

### F-25 BOPHYS FPARJP “NOT QUITE RIGHT”

- **Score:** 82
- **Locations:** `srcs/tprgl2_block_ap.f:862-864`; used as NI current in `merce` and as `A5=PARJP` when `MODELK=0` (`srcs/tprgl5_block_ap.f:664-675`)
- **Claim:** Live assignment, outside the `LCURRF==9` branch:

```fortran
           FPARJP(LMNB0,I) = curfac * FPARK(LMNB0,I)       !NOT QUITE RIGHT FOR GEOMETRIC CONSTRUCTION
```

QAS3 uses `LCURRF=1`, so this path is live. `LCURRF==9` later overwrites `PARJP`.
- **Why uncertain:** Author comment flags a physics defect. This review had no independent parallel-current oracle, so it is not confirmed as a wrong number.

---

### F-20 CONTRIBUTING cites pipelines that are not in the published tree

- **Score:** 70
- **Locations:** `CONTRIBUTING.md:34`; no CI configuration in the reviewed tag
- **Claim:** “It will be tested on gitlab.epfl.ch as well (see pipelines).” The published tree has no `.gitlab-ci.yml`, `.github/`, Jenkinsfile, or Travis file, so a clone cannot inspect or reproduce that gate.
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
| F-14 unconditional `NEGEIG==0` failure | Shifted inverse iteration is documented to seek the discrete eigenvalue closest to `AL0`; it need not return the ordered minimum.[^2] For a lowest-eigenvalue claim, `NEGEIG`, shift coverage, mode identity, and resolution scans become acceptance evidence, not a universal code-error condition |
| F-18 `STATUS='NEW'` wall files | Intentional no-overwrite behavior; the official runner removes both files before solving. A dirty-cwd rerun fails closed rather than silently overwriting evidence |
| F-27 omitted physics fields | Merged into F-19. Limited observation and the fixed-line false-pass mechanism are one test-oracle defect, not two independent findings |

---

## Method limits that are not bugs

TERPSICHORE can still be the wrong instrument even when every `F-*` is fixed.

- **Not an equilibrium code.** VMEC/DESC/etc. must already have a 3-D \(wout\). 3-D coils (e.g. RMP coils) enter only as that equilibrium, not as a TERPSICHORE namelist.
- **One targeted discrete eigenpair near `AL0`, not the ordered MHD spectrum.** Official documentation says `NITMAX` converges the eigenvalue closest to `AL0`; EISPACK `RS()` is dead (F-28). A lowest-eigenvalue claim additionally requires a justified shift interval, inertia evidence (`NEGEIG`), mode identity, and resolution/shift scans.[^2]
- **For `IVAC>0`, the vacuum region is a pressureless pseudoplasma terminated at a prescribed conducting wall.** It is not a Green-function exterior or coil-vacuum calculation. With `IVAC=0`, the implemented supported case is fixed boundary (F-13).
- **Mode family is the `LFRZ` table.** Isolation of tokamak \(n=1\) from other families is the operator’s job. Inverse iteration targets a discrete eigenpair near `AL0`; it does not by itself identify the globally most unstable mode.
- **`MODELK=0` on QAS3 selects the noninteracting anisotropic fast-particle stability model with reduced kinetic energy; it is not the Kruskal–Oberman model.**[^2] TERPSICHORE remains a global linear ideal-MHD stability framework,[^1] but the selector alone does not establish a pure ideal-MHD limit without identifying the associated anisotropy/fast-particle inputs. The bundled deck therefore does not establish an isolated ideal-MHD \(n=1\) external kink on a conformal wall: it uses `IVAC=16`, `NOWALL=+1` (prescribed Drozdov conducting wall), `NSTA=3`, a broad selected mode table, and `AL0=-6e-5`.
- **Axis iota in converters is forced 0** (`srcs/vmecv92terps.f:151`, `srcs/vmec2terps.f:114`). `CURTOR` is never ingested; net current is reconstructed from Boozer \(B_\theta,B_\zeta\) when `LCURRF≠2`.

---

## Suggested fix order

1. **F-32, F-15, F-31, F-34, F-07** — nonzero failure status, no publication after nonconvergence, corrected NI arithmetic, a true normalized residual, and replayable initialization.
2. **F-19, F-35, F-05, F-36** — a fail-fast, label-based scientific oracle with field-specific tolerances and clean temporary artifacts.
3. **F-01, F-03, F-02, F-04, F-16** — one Linux-buildable converter; provenance-bound round-trip of the shipped wout into the solver input; exercise it in the test.
4. **F-26, F-33, F-22, F-23, F-12, F-13** — wall/mode indexing, input validation, table bounds, and supported vacuum semantics.
5. **F-10, F-09, F-24, F-08** — lifetime, allocation ownership, typed factorization scratch, and singular-factorization handling.
6. **F-06, F-11, F-17, F-28, F-29** — remaining build/documentation and latent-path defects; resolve uncertain F-20/F-21/F-25 with their listed probes.

**Current defensible ceiling:** this checkout and its bundled QAS3 fixture support only a software-regression statement about selected formatted outputs from one frozen finite discretization. They do not certify a lowest eigenvalue, physical growth rate, isolated \(n=1\) mode, external kink, conformal wall, hybrid/RWM behavior, disruption avoidance, or experimental performance. A per-deck scientific claim additionally needs provenance-bound equilibrium/input/build identity, successful conversion and solver execution, deterministic initialization, documented model and wall scope, shift/inertia coverage, a normalized generalized eigen-residual, mode-family identity, and radial/angular/wall/model sensitivity or convergence evidence.

---

## Phase-3 commands (repro)

Run from the **git root** of this clone (`gfortran` and `rg` on `PATH`). Scratch binaries go in `/tmp`. Do not use `Makefile_vmecv92terps` `LDFLAGS` on Linux (F-02).

```bash
REPO=/path/to/terpsichore
cd "$REPO"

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

# F-32 — enumerate shell-success bare STOP failure sites
rg -n '^[[:space:]]*stop([[:space:]]|$)|[[:space:]]stop[[:space:]]*$' \
  srcs/tprgl0_block_ap.f srcs/materp_ap.f srcs/vmec2terps.f

# F-33 — NSTA is read, then used as a divisor before a positive guard
sed -n '1382,1452p' srcs/tprgl0_block_ap.f

# F-34 — component-magnitude convergence criterion and fall-through
sed -n '653,667p;2298,2319p' srcs/pamera_block_24.f

# F-35/F-36 — unchecked stages and persistent comparison artifacts
nl -ba tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh | sed -n '17,38p'

# F-06
(cd srcs && make -n newcase)
# recipes include: rm tpr_modules_ap.o tprgl0_block_ap.o blas3r90.o
# live `make newcase` exits 1 on missing blas3r90.o; skip the live rm here
# so this repro does not delete untracked .o files
```

---

## Discovery map

Five mutually exclusive Crucible lenses plus one independent auditor. Parent IDs before merge: `F-REQ-*`, `F-BEH-*`, `F-TST-*`, `F-RT-*`, `F-NUM-*` (69). Stable IDs in this file are the post-audit set.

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
| F-NUM-02 | F-14 |
| F-NUM-04 | F-15 |
| F-TST-06, F-REQ-05 | F-16 |
| F-REQ-11 + NOTICE identity | F-17 |
| F-RT-12, F-BEH-13 | F-18 |
| F-TST-03 | F-19 |
| F-REQ-03, F-TST-07 | F-20 |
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

</details>

---

## References

[^1]: Anderson, D.V., Cooper, W.A., Gruber, R., Merazzi, S., Schwenn, U. (1990). “TERPSICHORE: A Three-Dimensional Ideal Magnetohydrodynamic Stability Program.” In: *Scientific Computing on Supercomputers II*. Springer. https://doi.org/10.1007/978-1-4613-0659-7_8

[^2]: Princeton University, STELLOPT TERPSICHORE documentation: ideal-MHD sign convention and parameter semantics for `NPROCS`, `MODELK`, `NITMAX`/`AL0`, `NOWALL`, and unimplemented `IGREEN`. https://princetonuniversity.github.io/STELLOPT/TERPSICHORE.html

- SPC public repository: https://gitlab.epfl.ch/spc/public/terpsichore
- EPFL code description: https://www.epfl.ch/research/domains/swiss-plasma-center/research/theory/codes/research_theory_codes_terpsichore/
- Contact listed in `README.md`: Jonathan Graves, SPC-EPFL
- This file is a local 2026-08-29 review artifact, corrected 2026-08-30, of tag `1.2` at `04dcf9af`. It is not a substitute for an upstream GitLab issue.
