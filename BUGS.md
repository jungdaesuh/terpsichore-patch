# TERPSICHORE 1.2 bug list

_Local review artifact of published tag 1.2. Not an SPC-EPFL document. Whole-tree Crucible audit, 2026-08-29._

---

## Snapshot and verdict

| Field | Value |
| --- | --- |
| Tree | `/path/to/terpsichore` |
| Git SHA | `04dcf9af3ceea7ef36198508f2beb5fafd9cef20` |
| Tag | `1.2` (`origin/master`) |
| Upstream | [gitlab.epfl.ch/spc/public/terpsichore](https://gitlab.epfl.ch/spc/public/terpsichore) |
| Review date | 2026-08-29 |
| Review type | Whole-tree file-set audit (not a PR delta) |
| Verdict | **FAIL_ITERATE** |
| Discovery | 69 candidates from 5 lenses, then independent audit |
| Scoring | 27 confirmed, 2 uncertain, 13 dismissed |
| Full solver rebuild | Not re-run in this review; converters and link flags were executed |

> **What failed the review:** the core energy-principle solver is a real 3-D ideal-MHD code. The advertised VMEC conversion path and the QAS3 test contract do not match the shipped files. Quoted eigenvalues are fail-open (unseeded start, `NEGEIG` and `NITMAX` never STOP).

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

Stable IDs `F-01` … `F-30` are the Crucible IDs. They do not move if line numbers later shift.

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
| [F-05](#f-05-qas3-oracle-includes-cpu-timings) | critical | hits | Modern test path diffs Timing; README says only CPU time may differ |
| [F-02](#f-02-converter-makefile-uses-macos-accelerate-on-linux) | major | n/a | `Makefile_vmecv92terps` Darwin `LDFLAGS`; Linux link fails |
| [F-04](#f-04-two-fort18-writers-neither-reproduces-the-shipped-file) | major | hits | `vmec2terps` header `NTOR0=1` vs shipped `94` |
| [F-07](#f-07-unseeded-random_number-start-vector) | major | hits | No `random_seed`; every `NITMAX>1` run is non-reproducible |
| [F-08](#f-08-phip1-use-after-free-on-the-qas3-wall-path) | major | hits | `deallocate(PHIP1)` then read; QAS3 `IVAC=16`, `NOWALL=+1` |
| [F-09](#f-09-allocate-stat-never-tested) | major | latent | Failed `ALLOCATE` is fail-open |
| [F-10](#f-10-nev1-use-after-free-inside-the-eigenloop) | major | hides (`NEV=1`) | Module arrays freed inside `do IEF=1,NEV` |
| [F-12](#f-12-qvac-stop-fires-for-ivac0) | major | hides (`QVAC=1.6`) | Fortran `.or. qvac.le.1.0` aborts unused vacuum zeros |
| [F-13](#f-13-igreen-is-not-a-green-function-vacuum) | major | hides (`IGREEN=0`) | `IGREEN` only skips PVI conducting BC |
| [F-14](#f-14-negeig-printed-never-fail-closed) | major | hides (`NEGEIG=0`) | Quoted λ is lock-on-nearest-`AL0`, not certified min(λ) |
| [F-15](#f-15-nitmax-exhaustion-still-prints-rayleigh-λ) | major | hides (6/1500 iters) | Truncated inverse iteration still quoted as eigenvalue |
| [F-16](#f-16-bench-never-runs-the-converters) | major | hits | Test copies frozen `fort.18`; converter bugs cannot fail it |
| [F-19](#f-19-oracle-is-hard-coded-line-windows) | major | hits | `sed` lines 365–367 and 941–981, not keywords |
| [F-22](#f-22-stabin-reads-lfrz-m055-past-mmaxdf2) | major | hides (`MMAXDF=230`) | Default `MMAXDF=80` → last index 40; read uses 0:55 |
| [F-23](#f-23-lssllssd-checks-run-after-the-out-of-range-stores) | major | hides | `STOP` after `msx`/`TSS` already indexed |
| [F-24](#f-24-xminv-realinteger-ipvt-pun-sgefa-info-ignored) | major | hits | Every lambda solve; `INFO` unused |
| [F-26](#f-26-nowall-1-lmnb1-may-be-uninitialized) | major | hides (`NOWALL=+1`) | Helical-axis wall index unset if no matching mode |
| [F-06](#f-06-make-newcase-removes-the-wrong-object-name) | minor | n/a | `rm blas3r90.o`; real object is `blas3rf90.o` |
| [F-11](#f-11-printed-aiotax-is-1qonax-not-reconstructed-iota) | minor | hits | Deck echo; operators can treat 1.538 as equilibrium iota |
| [F-17](#f-17-notice-misidentifies-the-product-and-breaks-the-tags-link) | minor | n/a | “Fixed-boundary equilibrium code”; `README_tags.md` missing |
| [F-18](#f-18-wall-files-opened-statusnew) | minor | hits unless `rm -f` | Second run in a dirty cwd dies on `OPEN` |
| [F-20](#f-20-contributing-cites-pipelines-that-are-not-in-the-tree) | minor | n/a | No `.gitlab-ci.yml` |
| [F-27](#f-27-oracle-does-not-observe-load-bearing-physics-fields) | minor | hits | `NEGEIG`, Mercier, wall, converter, most PARVEC amps uncompared |
| [F-28](#f-28-nev1-check-allocates-a-dense-amatnana) | minor | hides (`NEV=1`) | ~7.5 GiB automatic array; `RS()` commented |
| [F-29](#f-29-iasym-is-read-and-never-consumed) | minor | hides (`iasym=0`) | `LASYM=T` wout desynchronizes |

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

Sibling `vmec2terps.f:66` reads the same record as all reals (`pt1, pt2, pt3, pt1`) and succeeds.

- **Fix:** Match `vmec2terps` header types to the VMEC 8.52 ASCII layout, or document and ship the exact ANIMEC wout dialect this reader expects. Add a round-trip test on `wout_QAS3_fx_cur75_bench.txt`.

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

- **Severity:** major
- **Locations:** `srcs/vmec2terps.f:67-87`, `srcs/vmecv92terps.f:74-107`, `srcs/tprgl0_block_ap.f:419-421`, `QAS3_fx_benchmark/fort.18:1`
- **QAS3:** hits
- **Trigger:** Convert the shipped wout with either program; compare line 1 to shipped `fort.18`
- **Impact:** Solver mode-count / `NTOR0` depends on which converter was used. The frozen equilibrium is not an output of the in-tree writers as they stand.

`EQINVM` always interprets field 5 as `MPNT` (loop count) in format 40: `VOLI, GAM, ENM1, alpha, MPNT, NRHO, MPOL, NTOR, NTOR0, MN0, NIT, IFSQ, KPRES`.

| Writer | Field 5 | NTOR0 (field 9) |
| --- | --- | --- |
| `vmec2terps` 840 | `mpnt` | hardcoded `1` |
| `vmecv92terps` 840 | `mpntf` | raw `mpnt` |
| shipped `fort.18` | `94` | `94` |

Phase-3 `vmec2terps` on the QAS3 wout: exit 0, 12286 lines, header `NTOR0=1`. `header_match_shipped` = false.

`NTOR0` is read in `EQINVM` and then unused, so this particular field may not change λ — it still falsifies “this `fort.18` came from that wout via that converter.”

- **Fix:** One SSOT writer. Round-trip test: converter(wout) byte-compares to shipped `fort.18` on the integers that `EQINVM` consumes.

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

- **Fix:** `STOP` if `iasym /= 0` until stellarator-asymmetric records are parsed. Keep the `ns`/`mpnt` caps loud.

---

### Tests and operator contract

#### F-05 QAS3 oracle includes CPU timings

- **Severity:** critical
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:26-38`; `README.md:14`; `QAS3_fx_cur_bench_n1.out_reference:976-981`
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

- **Fix:** Drop `^ Timing` / `Total running time` from the compared set. Prefer keyword match of WP/WK/λ/growth/`NEGEIG` (see F-19, F-27).

---

#### F-19 oracle is hard-coded line windows

- **Severity:** major
- **Locations:** `tests/QAS3_fx_cur_bench_n1/run_QAS3_fx_cur_bench_n1.sh:33-36`; `srcs/tprgl0_block_ap.f:1970-2016`; `srcs/pamera_block_24.f:2588-2616`
- **Trigger:** Change `IVAC`, `NI`, `XPLO`, or PARVEC occupancy so stdout length changes; or a compiler that treats formatted `1` as a form-feed
- **Impact:** Window can false-FAIL a correct λ (compare Mercier or timings to WP/WK) or, if a shift lands on still-matching text, false-PASS.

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

Each extra PARVEC block is 3 lines (`LEFCPL=1` and amplitude > `XPLO`). Mercier is `NI+IVAC` rows at 370–454, **after** 365–367 and **before** 941. Large-`LMNB` `***` banner is **not** live (`tprgl0_block_ap.f:926-929` commented).

The script has no `set -e`. `make` / `tpr_ap.x` failures are not checked. Final command in each branch is `diff`, so a mismatch **does** fail the process; compile/run failures need not.

- **Fix:** Regex/keyword oracle. Check `make` and solver exit. `set -euo pipefail` or equivalent.

---

#### F-27 oracle does not observe load-bearing physics fields

- **Severity:** minor (validation), major as a *certificate* overclaim
- **Locations:** same script; `out_reference:337-358`, `:370-454`, `:200-202`; `srcs/pamera_block_24.f:2602-2606`
- **Impact:** False-PASS of interchange diagnostics, inertia count, vacuum-wall geometry, and most of the eigenfunction. The test proves “these 38 physics lines still print,” not “QAS3 n=1 spectrum is unchanged.”

Uncompared in the live window:

- `NUMBER OF NEGATIVE EIGENVALUES` / X-Y pivots / `NON CONVERGED` / `ITERATIONS DONE` (346–358)
- `EIGENVALUE FROM NORMALIZATION` (341) — nearby WP/WK λ happens to match in this golden
- Mercier / `DELTAW` table (370–454); live vs ref already differs in 4th digits on this host
- Wall midplane (200–202)
- PARVEC amplitudes except the last row; occupancy is a 1e-6 bitmask

Comment “output different at 1e-12” is **not** a numeric tolerance. λ uses `1pe16.8` and must match the golden string. `f6_QAS3_fx_cur75_bench_n1_m2n1:365` is `-4.87061837E-05` vs reference `-4.87061836E-05`.

- **Fix:** Gate λ (with a documented ULP/scale tolerance), growth rate, `NEGEIG==0`, iteration cap, and dominant `(m,n)` identity. Ignore timings and 4th-digit Mercier unless that is the claim.

---

### Eigenvalue quoting (fail-open)

```mermaid
flowchart TD
    accTitle: Quoted lambda fail-open paths
    accDescr: PAMERA can print a Rayleigh quotient after an unseeded start, a wrong-side AL0, leftover negative pivots, or NITMAX exhaustion, without STOP.

    start["INITX0 random_number F-07"]
    shift["SHIFT about AL0"]
    iter["inverse iteration"]
    neg["COUNT NEGEIG F-14"]
    cap["IK = NITMAX F-15"]
    out["OUTEIG prints ALAM"]

    start --> shift --> iter
    iter --> neg
    iter --> cap
    neg --> out
    cap --> out
    neg -.->|"printed, no STOP"| out
    cap -.->|"fall through"| out

    classDef bad fill:#fecaca,stroke:#b91c1c,color:#7f1d1d
    class start,neg,cap,out bad
```

---

#### F-07 unseeded `random_number` start vector

- **Severity:** major
- **Locations:** `srcs/pamera_block_24.f:538-546`, `:847-861`; no `random_seed` anywhere in `srcs/*.f`
- **QAS3:** hits (`NITMAX=1500`)
- **Trigger:** Every PAMERA eigenrun with `NITMAX>1`
- **Impact:** Start vector is processor/runtime RNG state. Isolated min λ can jitter at ~1e-12. Near-degenerate families (stellarator \(n \equiv \pm 1\)) or `NITMAX`-capped mixes can change quoted λ and which `(m,n)` exceed `XPLO`.

`INITX0` writes `X` and `Y` via `random_number`; this is initialized memory, not garbage (F-RT-08). It is not reproducible.

- **Fix:** Seed from the deck or `RANDOM_SEED` put with a documented integer. Receipt the seed. Never quote `NITMAX`-capped draws.

---

#### F-14 NEGEIG printed, never fail-closed

- **Severity:** major
- **Locations:** `srcs/pamera_block_24.f:213-218`, `:573-575`, `:1830-1858`, `:2588-2606`
- **QAS3:** hides (`NEGEIG=0` in the reference)
- **Trigger:** `AL0` above at least one eigenvalue of \(A x = \lambda B x\)
- **Impact:** Inverse iteration still runs. Rayleigh/`ALNORM` still printed. Reported λ is the pair the iterator locked onto (nearest `AL0` given the random start), not \(\min(\lambda)\). False stable if a more-negative mode sits below `AL0`.

`COUNT` increments `KPNEG` when `PIVOT(I) < 0`. The Sylvester count is written to units 6 and 16 only.

`NEV>1` walks `AL0 = 0.95*max(AL0,ALAM)` **toward zero** (`mtasks_ap.f:248`). The `1.0001*W(IEF)` spectrum shift is commented out. Deepen-`AL0` is operator-only.

- **Fix:** If the claim is “lowest ideal-MHD eigenvalue,” `STOP` (or hard fail the test) when `NEGEIG /= 0`. Document that otherwise the number is “mode nearest `AL0`.”

---

#### F-15 NITMAX exhaustion still prints Rayleigh λ

- **Severity:** major
- **Locations:** `srcs/pamera_block_24.f:577-667`, `:2298-2318`, `:2596-2611`
- **QAS3:** hides (reference converged in 6 of 1500)
- **Trigger:** `NXCOMP+NYCOMP /= 0` after `IK=NITMAX` (tight `EPSPAM`, bad `AL0`, degenerate subspace)
- **Impact:** Quoted λ and mode labels are a truncated mix. `OUTEIG` still prints `ALAM`/`ALNORM` and `NIT=NITMAX`. No `STOP`.

- **Fix:** `STOP` unless both complementary residual counts are zero. Never put a capped run in a golden.

---

#### F-11 printed AIOTAX is 1/QONAX, not reconstructed iota

- **Severity:** minor
- **Locations:** `srcs/tprgl0_block_ap.f:514-528`, `:777-801`, `:843`
- **QAS3:** hits (`QONAX=0.6500` → printed `AIOTAX=1.5385` at `out_reference:46`; first interior `IOTA` in the same file is `6.73E-01` at line 57). Axis row of that table is `0.00E+00` because the converters force `aiota(1)=0`.
- **Trigger:** Any `INSOL=0` run
- **Impact:** Banner looks like an equilibrium check. It is a deck echo. `QONAX=0` is unguarded (`AIOTAX=1/QONAX`).

For `INSOL=0`, `AIOTA(J)=FPP/FTP` from `PHIP1/AIOTAH`. Solov’ev-only use of `AIOTAX` is `PSIB`.

- **Fix:** Label the print `1/QONAX`. Compare reconstructed \(q\) to wout `1/iotas`. Guard `QONAX==0`.

---

### Memory, bounds, and lifetime

#### F-08 PHIP1 use-after-free on the QAS3 wall path

- **Severity:** major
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

- **Fix:** `if (ierr /= 0) stop 'ALLOCATE failed: …'` at every `STAT=`. Prefer one wrapper. `implicit none` in the allocators.

---

#### F-22 STABIN reads LFRZ M=0:55 past MMAXDF/2

- **Severity:** major
- **Locations:** `srcs/tprgl0_block_ap.f:360` (default `MMAXDF=80`), `:471` `allocate lfrz(0:MMAXDF/2,-NMAXDF:NMAXDF)`, `:477` Boozer read `M=0:36`, `:1408` STABIN `M=0:55`; `PARVEC` dummy `lfrz(0:55,-nmaxdf:nmaxdf)` at `:1884`
- **QAS3:** hides (`MMAXDF=230` → last index 115)
- **Trigger:** Deck omits/lowers `MMAXDF` so `MMAXDF/2 < 55` (default 80 → 0:40). STABIN still reads 56 columns.
- **Impact:** Heap write past the `lfrz` object. Sequence-association of 2-D `lfrz` with dummy lda 37 or 56 vs `MMAXDF/2+1` maps the wrong `(m,n)` in `vforce`/`BOPHYS`/`PARVEC`.

Commented PARVEC declaration shows the matching shape was known and reverted.

- **Fix:** Allocate `0:max(55,MMAXDF/2)` (and the Boozer 0:36 consistently), or read only `M=0,MMAXDF/2` and `STOP` if the table is wider. Make PARVEC dummy match the allocation.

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

#### F-24 XMINV REAL/INTEGER IPVT pun; SGEFA INFO ignored

- **Severity:** major
- **Locations:** `srcs/tprgl1_block_ap.f:607`; `srcs/blas3rf90.f:107-129`, `:414`; `srcs/Makefile:38` `-Wno-argument-mismatch`
- **QAS3:** hits (once per radial surface in `LAMNEW`)
- **Trigger:** Every lambda solve (`MODE=0`)
- **Impact:** `AL` is `REAL`; `XMINV`/`SGEFA` `SCR` is `INTEGER`. `-fdefault-real-8` makes `REAL` 8 bytes vs `INTEGER` 4. Works on little-endian if the column was zeroed; it is an ABI lie the compiler is told not to warn about. If `SGEFA` sets `INFO/=0` (zero pivot), `SGESL` still divides by `A(K,K)`. `EPSMNV` is declared, never set, unused in the `XMINV` body.

```fortran
      call XMINV(AL(1,1),LMNL,LMNL,AL(1,LMNL+2),DET,EPSMNV,1,MODE)
```

In-tree BLAS is always linked (`LIBRARY` system BLAS commented out). That is self-contained, not a defect; the pun and ignored `INFO` are.

- **Fix:** Typed `integer :: ipvt(LMNL)`. `if (INFO /= 0) stop`. Drop `-Wno-argument-mismatch` or replace with a build that is warning-clean.

---

#### F-28 NEV<1 CHECK allocates a dense AMAT(NA,NA)

- **Severity:** minor
- **Locations:** `srcs/mtasks_ap.f:56-61, 160-165`; `srcs/pamera_block_24.f:2657`; `srcs/materp_ap.f:80-84`
- **QAS3:** hides (`NEV=1`)
- **Trigger:** `NEV=0` (or negative) on the STABIN line
- **Impact:** QAS3: `LMNS=191` so `MD=MDY=191`; `NIM=64`, `IVAC=16` so `ND=80`. Then `NA=(MD+MDY)*ND+MD=30751`. `AMAT(NA,NA)` at 8-byte real is `30751² × 8 = 7 564 992 008` bytes ≈ **7.05 GiB**. `RS()` (EISPACK) is commented (`pamera_block_24.f:2660`); `W` is never filled then printed as “EIGENVALUES.” Uninitialized dump plus a huge automatic array (gfortran typically heap-allocates it unless `-fstack-arrays`). `materp_ap.f:80-84` already warned `NA*NA` vs `15*NJK*(NI+1)`.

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

No error message (F-BEH-15 family).

- **Fix:** `if (ivac.ne.0 .and. (pvac.le.1.0 .or. qvac.le.1.0)) stop 'PVAC/QVAC must be > 1 when IVAC>0'`

---

#### F-13 IGREEN is not a Green-function vacuum

- **Severity:** major
- **Locations:** `srcs/tprgl5_block_ap.f:409-424`, `:1025-1032`; `srcs/tprgl0_block_ap.f:241` (`GREEN'S FUNCTIOM VACUUM (not fully implemented)`), `:1415-1421`
- **QAS3:** hides (`IGREEN=0`, `IVAC=16`)
- **Trigger:** `IVAC=0` and `IGREEN/=0`
- **Impact:** The only executable uses of `igreen` skip the PVI conducting-wall BC (`ξ` not forced to 0 at the plasma-vacuum interface) and add no vacuum δW. Typically too unstable (false external kink). A deck that believes `IGREEN` enables Green vacuum is wrong.

`IVAC>0` is a pressureless pseudoplasma to a `NOWALL` conducting wall (Drozdov / scaled-PVI / extrapolated), not VMEC free-boundary + `MGRID`. Converter reads `mgrid_file` and discards it. That method contract is documented in `materp_ap.f:86-108` and is **not** F-13; F-13 is the stubbed `IGREEN` switch.

`GATVAC` is commented in `MTASKB` and is not in the Makefile. `NOWALL=-2` is mutated to `-1` inside `PLAVAC` before `VACMET`.

- **Fix:** `STOP` if `IGREEN/=0` until implemented, or implement the Green vacuum. Do not silently skip the wall BC.

---

#### F-26 NOWALL=-1 lmnb1 may be uninitialized

- **Severity:** major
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

- **Fix:** Initialize `lmnb1` invalid; `STOP` if no matching mode.

---

#### F-18 wall files opened STATUS='new'

- **Severity:** minor
- **Locations:** `srcs/tprgl0_block_ap.f:1003`; `srcs/tprgl3_block_ap.f:68,368`
- **QAS3:** hits unless the test `rm -f tpr16_dat_pvi tpr16_dat_wall` ran
- **Trigger:** Second `tpr_ap.x` in the same cwd
- **Impact:** Fortran `OPEN` error. Missing `fort.18` is a raw I/O abort, not `lrun_error`. Solver deck/log units 5/16/17/18/22/23 are preconnected (`fort.N`), never `OPEN`ed.

- **Fix:** `STATUS='replace'`, or keep the test `rm -f` and document it as required.

`VACMET`/`PLAVAC` can set `lrun_error` and return; `mtaskb` still calls `BOPHYS` before `MATERP` `STOP`s. Bad vacuum still rebuilds Boozer physics. Related fail-closed gap; same family as F-09/F-15.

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

#### F-20 CONTRIBUTING cites pipelines that are not in the tree

- **Severity:** minor
- **Locations:** `CONTRIBUTING.md:34`
- **Trigger:** Clone tag 1.2; look for CI
- **Impact:** “It will be tested on gitlab.epfl.ch as well (see pipelines).” No `.gitlab-ci.yml`, `.github/`, Jenkinsfile, or Travis file in the published tree. Local testing is the only reviewable gate, and that gate is F-05.

`CONTRIBUTING.md:18` “As per the license, we kindly ask that you do not fork” is **project policy**, not an Apache-2.0 prohibition. Not filed as a code bug.

- **Fix:** Ship CI in the artifact, or drop the sentence.

---

## Uncertain (not confirmed)

These stay on the list so they are not silently dropped. Do not quote them as proven bugs.

### F-21 LMNB vs LMNV unenforced heap / assumed-size OOB

- **Score:** 88
- **Locations:** `tprgl0_block_ap.f:42-43, 96-97, 543-557, 681-687, 926-934`; `tprgl1_block_ap.f:58-60, 135-144, 271-287`
- **Claim:** Boozer `LMNB` (count of 1s in the LFRZ table) sizes `TCOS/TSIN/FR/FZ/FVJAC`. Mapping loops `L=1,LMNV` with `LMNV=MPNT` from `fort.18`. `ML/NL` are `LMNB-1`, indexed by `L=1,LMNV` ⇒ invariant **`LMNB >= LMNV+1`** for `ML`. Assumed-size `tcos(njk,*)` and dummy `fr(lmnv,*)` are **not** covered by `-fbounds-check` when `lmnv` exceeds the actual allocation. Old `MLMNV`/`MLMNB` STOPs are commented out.
- **QAS3:** hides (`LMNB=305`, `LMNV=94`)
- **Why uncertain:** Complete static call-path, **not executed** on a sparse Boozer table in this review. Auditor left it unresolved rather than confirmed.

`LMNB=0` (all-zero table) is `ALLOCATE ML(-1)` / `AL(-1,*)`. Missing `(0,0)` leaves `lmnb0=0` and `FR(0,NI)`. Related, also unexecuted on QAS3 (table includes `(0,0)`).

- **Probe:** Deck with `MM=0`, `NMIN=NMAX=0` against QAS3 `fort.18` (`MPNT=94`) under `-fcheck=all`.

---

### F-25 BOPHYS FPARJP “NOT QUITE RIGHT”

- **Score:** 82
- **Locations:** `srcs/tprgl2_block_ap.f:862-864`; used as NI current in `merce` and as `A5=PARJP` when `MODELK=0` (`tprgl5_block_ap.f:664-675`)
- **Claim:** Live assignment, outside the `LCURRF==9` branch:

```fortran
           FPARJP(LMNB0,I) = curfac * FPARK(LMNB0,I)       !NOT QUITE RIGHT FOR GEOMETRIC CONSTRUCTION
```

QAS3 uses `LCURRF=1`, so this path is live. `LCURRF==9` later overwrites `PARJP`.
- **Why uncertain:** Author comment flags a physics defect. This review had no independent parallel-current oracle, so it is not confirmed as a wrong number.

---

## Dismissed (with reason)

| Source | Why it is not a code finding |
| --- | --- |
| F-30 FILTER always negates \(A,B,\ldots\) | Intended VMEC negative-Jacobian contract (`tprgl0_block_ap.f:2035-2108`). QAS3 is VMEC. No BJAC-sign check is a limitation if someone feeds a positive-Jacobian equilibrium — advisory only |
| Vacuum `BJAC` at `ni+i` (old F-RT-15) | `NvI`-sized metric arrays match `IVAC`; not an off-by-one |
| Dirty `titi_out*`, `srcs/vmecv92terps.x` | Local worktree vs tag 1.2. `.gitignore` gap is advisory (`titi_*` unignored) |
| `-O3` plus `-fbounds-check` | Quality/perf; no demonstrated wrong answer |
| “As per the license, do not fork” | Policy vs Apache-2.0; CLA is separate and real |
| No n-family isolation in `LFRZ` | Operator table; QAS3 lights both \(n \equiv 1\) and \(n \equiv 2\). Not a silent code error |
| Boozer `LMNB ≫` VMEC `LMNV` | Mapping truncation, method limitation |
| `IVAC` is not VMEC+MGRID free-boundary | Documented `NOWALL` models in `materp_ap.f:86-108` |
| Mercier `hdsqni` underflow | Hypothetical; QAS3 Mercier all-positive |
| Missing `implicit none` in `TPRALLOC_*` | Style except as the cause of F-03 |
| In-tree BLAS instead of `-lblas` | Self-contained |
| Unused `f6_*` goldens / `QAS3_fx_benchmark/run_terp.sh` | Duplicate harness; README points at `tests/` |
| “README claims conformal n=1 kink” | README does not claim a conformal wall |
| No OpenMP | Serial; `nprocs` is a deck integer. Not a bug |

---

## Method limits that are not bugs

TERPSICHORE can still be the wrong instrument even when every `F-*` is fixed.

- **Not an equilibrium code.** VMEC/DESC/etc. must already have a 3-D \(wout\). 3-D coils (e.g. RMP coils) enter only as that equilibrium, not as a TERPSICHORE namelist.
- **One eigenpair near `AL0`, not the ordered MHD spectrum.** EISPACK `RS()` is dead (F-28).
- **Vacuum is a conducting-wall pseudoplasma**, not Green-function exterior (F-13) and not coil vacuum.
- **Mode family is the `LFRZ` table.** Isolation of tokamak \(n=1\) vs interchange is the operator’s job. Inverse iteration will report whichever mode is most unstable near `AL0` on that mesh.
- **`MODELK=0` on QAS3** is the non-interacting energetic-particle / reduced kinetic-energy branch, not Kruskal–Oberman ideal MHD. Calling the bundled bench “the ideal-MHD n=1 external kink on a conformal wall” overstates the deck (`IVAC=16`, `NOWALL=+1` distant Drozdov wall, `NSTA=3`, `AL0=-6e-5`).
- **Axis iota in converters is forced 0** (`vmecv92terps.f:151`, `vmec2terps.f:114`). `CURTOR` is never ingested; net current is reconstructed from Boozer \(B_\theta,B_\zeta\) when `LCURRF≠2`.

---

## Suggested fix order

1. **F-01, F-03, F-02, F-04, F-16** — one Linux-buildable converter; round-trip shipped wout to shipped `fort.18`; put that in the test.
2. **F-05, F-19, F-27** — keyword oracle: λ, growth, `NEGEIG==0`, dominant `(m,n)`; drop Timing; fail the script on `make`/`tpr_ap.x` errors.
3. **F-07, F-14, F-15** — seed PAMERA; `STOP` on `NEGEIG/=0` and on `NITMAX` non-convergence when quoting λ.
4. **F-08, F-10, F-09, F-24** — lifetime and `STAT`/`INFO` fail-closed.
5. **F-12, F-13, F-22, F-23, F-26** — vacuum/table bounds.
6. **F-06, F-11, F-17, F-18, F-20, F-28, F-29** — docs/build/footguns.

Do not quote a TERPSICHORE number from this checkout as a certified hybrid/tokamak kink until (1)–(3) exist for that deck.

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
# expect: runtime error at vmecv92terps.f:70, no /tmp/fort.18

# F-04 — vmec2terps runs; header NTOR0=1 vs shipped 94
gfortran -fdefault-real-8 -O0 -o /tmp/v2.x srcs/vmec2terps.f
cp QAS3_fx_benchmark/wout_QAS3_fx_cur75_bench.txt /tmp/fort.8
rm -f /tmp/fort.18
(cd /tmp && ./v2.x)
# /tmp/fort.18 field 9 is 1; QAS3_fx_benchmark/fort.18 field 9 is 94

# F-07
rg -n random_seed srcs || echo 'NO_RANDOM_SEED'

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
| F-TST-04, F-TST-10 | F-27 |
| F-NUM-14, F-RT-11 | F-28 |
| F-BEH-04 iasym | F-29 |
| F-NUM-15 | F-30 (dismissed) |

</details>

---

## References

[^1]: Anderson, D.V., Cooper, W.A., Gruber, R., Merazzi, S., Schwenn, U. (1990). “TERPSICHORE: A Three-Dimensional Ideal Magnetohydrodynamic Stability Program.” In: *Scientific Computing on Supercomputers II*. Springer. https://doi.org/10.1007/978-1-4613-0659-7_8

- SPC public repository: https://gitlab.epfl.ch/spc/public/terpsichore
- Contact listed in `README.md`: Jonathan Graves, SPC-EPFL
- This file is a local 2026-08-29 review artifact of tag `1.2` at `04dcf9af`. It is not a substitute for an upstream GitLab issue.
