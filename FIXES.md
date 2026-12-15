# TERPSICHORE fixes by priority

Deciding whether to rerun a calculation? Start with **1 and 2**. [Jump to performance and memory](#performance-and-memory).

## What can change the numbers

### 1. Missing kinetic energy terms

- **Problem** — Version 1.2 swapped sine and cosine in two kinetic energy terms.
- **Impact** — With stellarator symmetry, both terms could vanish and change the stability result for `MODELK` 2 or 3.
- **Fix** — The solver uses cosine for `A10` and sine for `A11`. Models 0 and 1 are unaffected. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/c73eff110e11e70561008e36dd7dad980b3641fa#diff-3de14495a972d73e90e4e8fa3a6109fcf3012595eb760a0e5f2b9f9fab3429d6R1527)

<details>
<summary>Show diff excerpt</summary>

`c73eff1 · srcs/tprgl5_block_ap.f`

```diff
-              cnb(4,lr) = cnb(4,lr) + a10(jk)*tss(lr,jk)
+              cnb(4,lr) = cnb(4,lr) + a10(jk)*tsc(lr,jk)
-              cnb(6,lr) = cnb(6,lr) + a11(jk)*tsc(lr,jk)
+              cnb(6,lr) = cnb(6,lr) + a11(jk)*tss(lr,jk)
```

</details>

### 2. Lost details of the plasma shape

- **Problem** — Version 1.2 used the calculation’s mode limits to filter the plasma shape in the input file.
- **Impact** — A narrow range could silently change the shape being analyzed and the predicted stability.
- **Fix** — The solver now reads every shape component, even those outside the requested range. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/70af70d28955685d46d27749814b0978361b7e46#diff-85abe11d27e5330d7dcfadc64dda501dca77bea229199ccd574d09e29156808aR1433)

<details>
<summary>Show diff excerpt</summary>

`70af70d · srcs/tprgl0_block_ap.f`

```diff
-          do M = 0,MM
-            do N = NMIN,NMAX
+          do L = 1,LMNV
+            M = MX(L)
+            N = NX(L) / NPER
+            FRV(L,J-1) = RF(M,N,J)
```

</details>

## Run failures and incomplete results

### 3. Unfinished calculations

- **Problem** — Version 1.2 printed the last estimate even when the solver ran out of iterations.
- **Impact** — A preliminary estimate could look like a final stability result.
- **Fix** — The solver withholds the result until it converges and passes a separate check against the equations. [Iteration limit](https://github.com/jungdaesuh/terpsichore-patch/commit/61ba139768bb4905f2947bff13c1dc08a9efe39e#diff-0b6ece3342440e86c7c99d6405ed9cc7fa50dd687a20a842574b809008bf0eafR672) · [Equation check](https://github.com/jungdaesuh/terpsichore-patch/commit/a5a6fe4c5e2ddd50a64a785b989e9e8b54fc4dc5#diff-0b6ece3342440e86c7c99d6405ed9cc7fa50dd687a20a842574b809008bf0eafR3060)

<details>
<summary>Show diff excerpt</summary>

`61ba139 and a5a6fe4 · srcs/pamera_block_24.f`

```diff
+      if (NITMAX .gt. 1 .and. .not. ITER_CONVERGED) then
+        write (6,*) ' PAMERA: INVERSE ITERATION DID NOT CONVERGE'
  …
+      RESIDUAL_OK = LOGREL .le. 0.5*LOG(EPSPAM)
```

</details>

### 4. Incomplete restart files

- **Problem** — Version 1.2 could report success even when the disk filled up during the final write.
- **Impact** — A later run could fail to restart from the incomplete `fort.23` file.
- **Fix** — The standalone solver reads back the expected records and reports missing data. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/70af70d28955685d46d27749814b0978361b7e46#diff-669d49062ed840928341839c75d3f8a9d54226a0b124ea85e80fbb77637ac9ecR220)

<details>
<summary>Show diff excerpt</summary>

`70af70d · srcs/tpr_modules_ap.f`

```diff
+        do record=1,output_record_count
+          read(check_unit,iostat=io_status)
+     &      payload(1:output_record_lengths(record))
+          if (io_status.ne.0) exit
```

</details>

### 5. Valid tokamak walls rejected

- **Problem** — Version 1.2 assumed the magnetic axis had a helical component. An early fix rejected cases without one.
- **Impact** — That rejection blocked valid axisymmetric tokamak runs using `NOWALL=-1`.
- **Fix** — The solver skips only the helical correction when that component is absent. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/fcd15e254b9984bc9b1c4fa968eb29fe0d3be020#diff-22c86c8342d7cbe79c0a4a234740d63f6df1bef9861cc2bd0e6f43cbff5568a9R211)

<details>
<summary>Show diff excerpt</summary>

`fcd15e2 · srcs/tprgl3_block_ap.f`

```diff
-       if (lmnb1.eq.0) then
+       if (lmnb1 .gt. 0) then
+         torwal = 0.5 * (rmxwal+rinwal-rmxpvi-rinpvi) * awall ** wct
```

</details>

## Batch runs and reporting in PR #1

### 6. Empty mode lists

- **Problem** — Version 1.2 reset the mode count too late. Once batch runs were added, the previous count could carry over.
- **Impact** — An empty list of wave patterns could pass validation.
- **Fix** — The solver counts only the current case’s modes and rejects an empty list. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-85abe11d27e5330d7dcfadc64dda501dca77bea229199ccd574d09e29156808aR2605)

<details>
<summary>Show diff excerpt</summary>

`cad77ee · srcs/tprgl0_block_ap.f`

```diff
-            LMNS = LMNS + 1
+      LMNS = count(LFRZ(0:MMS,NSMIN:NSMAX) .ne. 0)
```

</details>

### 7. One failure stopped the whole batch

- **Problem** — Version 1.2 missed cases where the lambda equations had no unique solution. A later fix stopped the program.
- **Impact** — That failure or a memory shortage during this step could cancel the rest of the batch.
- **Fix** — The solver flags the failed case, returns no result and lets the calling program continue. [Failed solve](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-56cf4ba4315c03da87ef4ceab9d46a14366f7065ef3f242cbbe5883c48a54d21R561) · [Workspace](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-56cf4ba4315c03da87ef4ceab9d46a14366f7065ef3f242cbbe5883c48a54d21R452)

<details>
<summary>Show diff excerpt</summary>

`cad77ee · srcs/tprgl1_block_ap.f`

```diff
-            error stop 'LAMNEW: singular linear system'
+            solve_status = lam_singular
+            return
```

</details>

### 8. Crashes with wider mode ranges

- **Problem** — A diagnostic in version 1.2 read past its table when a toroidal mode fell outside −30 to +30.
- **Impact** — Requesting mode −31 or +31 could crash an otherwise valid run.
- **Fix** — The solver initializes the full range to zero because `fort.18` supplies no lambda values. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-85abe11d27e5330d7dcfadc64dda501dca77bea229199ccd574d09e29156808aR1339)

<details>
<summary>Show diff excerpt</summary>

`cad77ee · srcs/tprgl0_block_ap.f`

```diff
-                  FVLI(L,J-1) = FLI(M,N,J)
+      FVLI = 0.
```

</details>

### 9. Misleading error limits

- **Problem** — A later patch allowed a custom error limit but labeled it as the default.
- **Impact** — Readers could mistake a result accepted under a looser limit for one that met the standard.
- **Fix** — The report shows the custom limit, default and error at full precision. The standard benchmark checks the default. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-0b6ece3342440e86c7c99d6405ed9cc7fa50dd687a20a842574b809008bf0eafR1666)

<details>
<summary>Show diff excerpt</summary>

`cad77ee · srcs/pamera_block_24.f`

```diff
+ 100  format (' PUBLICATION GATE TERPS_RELGATE = ',1pe25.16e3,
+     &        ' NOMINAL SQRT(EPSPAM) = ',1pe25.16e3)
```

</details>

**Verification for PR #1** — All 15 test scripts passed. The reported QAS3 benchmark results stayed the same. After each of 28 forced failures, the next valid run reproduced all four values from the start of that test sequence.

## Performance and memory

The first three improvements are built in. The last two are optional. Actual speed and memory savings depend on the input, hardware and build.

### A. Smaller tables for plasma geometry

- **Problem** — The solver stored sine and cosine values for every grid point and wave pattern.
- **Impact** — Finer grids and more patterns multiplied the memory needed for these tables.
- **Fix** — The solver stores values for each angle separately and combines them as needed. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/a253ae0e9fbd8f71ba2611e87dfba61426f39546#diff-9dcb1e994e427f227f564cf34495ecd13c86bd8e5a7b1f137c195760310d969eR93)

<details>
<summary>Show diff excerpt</summary>

`a253ae0 · srcs/tpr_fourier.f`

```diff
+      allocate(cm(nj,mu),sm(nj,mu))
+      allocate(cn(nk,nu),sn(nk,nu))
```

</details>

### B. Lower peak memory use

- **Problem** — The solver reserved large arrays for several stages at once.
- **Impact** — A run could exhaust memory even if each stage fit on its own.
- **Fix** — The solver frees large arrays from one stage before reserving space for the next. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/a253ae0e9fbd8f71ba2611e87dfba61426f39546#diff-85abe11d27e5330d7dcfadc64dda501dca77bea229199ccd574d09e29156808aR2098)

<details>
<summary>Show diff excerpt</summary>

`a253ae0 · srcs/tprgl0_block_ap.f`

```diff
+      if (allocated(vbsq)) deallocate (vbsq)
  …
+      allocate (BSQ(NJK,0:NI),stat=ierr_b)
```

</details>

### C. Less repeated Fourier work

- **Problem** — The solver calculated each wave pattern separately, even when patterns shared a spatial frequency.
- **Impact** — It repeated expensive sine and cosine calculations.
- **Fix** — The solver groups patterns by frequency and reuses the shared values. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/a253ae0e9fbd8f71ba2611e87dfba61426f39546#diff-9dcb1e994e427f227f564cf34495ecd13c86bd8e5a7b1f137c195760310d969eR389)

<details>
<summary>Show diff excerpt</summary>

`a253ae0 · srcs/tpr_fourier.f`

```diff
+      call tpr_unique_int(lmnb,mb,.true.,muv,mmap,mu)
+      call tpr_unique_int(lmnb,nb,.true.,nuv,nmap,nu)
```

</details>

### D. Matrix calculations on multiple cores

- **Problem** — The solver built the stability matrix one radial layer at a time.
- **Impact** — Extra processor cores couldn’t speed up this step.
- **Fix** — Building with `USE_OPENMP=1` lets multiple cores work on different layers at once. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/a253ae0e9fbd8f71ba2611e87dfba61426f39546#diff-3de14495a972d73e90e4e8fa3a6109fcf3012595eb760a0e5f2b9f9fab3429d6R147)

<details>
<summary>Show diff excerpt</summary>

`a253ae0 · srcs/tprgl5_block_ap.f`

```diff
+!$omp do schedule(static)
+      do i = 1,niv
```

</details>

### E. Optimized math libraries

- **Problem** — The solver relied on its own routines for matrix operations.
- **Impact** — Users couldn’t choose a math library tuned for their processor.
- **Fix** — Building with `USE_BLAS=1` selects external BLAS and LAPACK math routines, using OpenBLAS by default. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/a253ae0e9fbd8f71ba2611e87dfba61426f39546#diff-9623fd69bd7dfaf1914b60e6dc14ed469f3bea0486ce25f290b54d78f452e996R69)

<details>
<summary>Show diff excerpt</summary>

`a253ae0 · srcs/Makefile`

```diff
+ifeq ($(USE_BLAS),1)
+  LINALG_SRC = tpr_linalg_blas.f
  …
+  LIBRARY += $(BLAS_LIBS)
```

</details>

[PR #1](https://github.com/jungdaesuh/terpsichore-patch/pull/1) · [Full bug catalog](https://github.com/jungdaesuh/terpsichore-patch/blob/c9e993b5ef0b44d3b44a17135d90a7b124b1d7f4/BUGS.md)
