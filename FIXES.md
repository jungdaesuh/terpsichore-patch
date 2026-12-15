# TERPSICHORE fixes by priority

Start with **1–2** if you are deciding whether to rerun an old calculation. The remaining fixes cover failed runs, incomplete files and misleading reports. Expand a diff to see the code or follow its link to GitHub.

## Can change the numerical answer

**1. Missing kinetic-energy terms** — For stellarator-symmetric plasmas, two energy terms could disappear. Restoring them can change the stability result for `MODELK` 2 and 3. This fix leaves models 0 and 1 unchanged. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/c73eff110e11e70561008e36dd7dad980b3641fa#diff-3de14495a972d73e90e4e8fa3a6109fcf3012595eb760a0e5f2b9f9fab3429d6R1527)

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

**2. Lost details of the plasma shape** — The reader now keeps every shape component in the equilibrium file, even when the calculation requests a narrower range. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/70af70d28955685d46d27749814b0978361b7e46#diff-85abe11d27e5330d7dcfadc64dda501dca77bea229199ccd574d09e29156808aR1433)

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

## Can change whether a run succeeds

**3. Unfinished calculations** — The solver withholds a result if it runs out of iterations or if the answer fails a separate check against the equations. [Iteration limit](https://github.com/jungdaesuh/terpsichore-patch/commit/61ba139768bb4905f2947bff13c1dc08a9efe39e#diff-0b6ece3342440e86c7c99d6405ed9cc7fa50dd687a20a842574b809008bf0eafR672) · [Equation check](https://github.com/jungdaesuh/terpsichore-patch/commit/a5a6fe4c5e2ddd50a64a785b989e9e8b54fc4dc5#diff-0b6ece3342440e86c7c99d6405ed9cc7fa50dd687a20a842574b809008bf0eafR3060)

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

**4. Incomplete output files** — A run could report success after writing only part of `fort.23`. The standalone solver now reads back the expected records to catch missing data. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/70af70d28955685d46d27749814b0978361b7e46#diff-669d49062ed840928341839c75d3f8a9d54226a0b124ea85e80fbb77637ac9ecR220)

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

**5. Valid wall shapes rejected** — For an axisymmetric plasma, the wall calculation now skips a helical correction that does not apply. Previously, a missing shape component could stop the run. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/fcd15e254b9984bc9b1c4fa968eb29fe0d3be020#diff-22c86c8342d7cbe79c0a4a234740d63f6df1bef9861cc2bd0e6f43cbff5568a9R211)

<details>
<summary>Show diff excerpt</summary>

`fcd15e2 · srcs/tprgl3_block_ap.f`

```diff
-       if (lmnb1.eq.0) then
+       if (lmnb1 .gt. 0) then
+         torwal = 0.5 * (rmxwal+rinwal-rmxpvi-rinpvi) * awall ** wct
```

</details>

## Batch recovery and reporting in PR #1

**6. An empty list passed validation** — The solver counts the wave patterns in each new case from scratch. A previous run can no longer make an empty list look valid. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-85abe11d27e5330d7dcfadc64dda501dca77bea229199ccd574d09e29156808aR2605)

<details>
<summary>Show diff excerpt</summary>

`cad77ee · srcs/tprgl0_block_ap.f`

```diff
-            LMNS = LMNS + 1
+      LMNS = count(LFRZ(0:MMS,NSMIN:NSMAX) .ne. 0)
```

</details>

**7. One failed case stopping a batch** — If the lambda equations have no unique solution or the solver cannot reserve memory for them, the host can skip that case and continue. The failed case returns no result. [Failed solve](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-56cf4ba4315c03da87ef4ceab9d46a14366f7065ef3f242cbbe5883c48a54d21R561) · [Workspace](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-56cf4ba4315c03da87ef4ceab9d46a14366f7065ef3f242cbbe5883c48a54d21R452)

<details>
<summary>Show diff excerpt</summary>

`cad77ee · srcs/tprgl1_block_ap.f`

```diff
-            error stop 'LAMNEW: singular linear system'
+            solve_status = lam_singular
+            return
```

</details>

**8. Crash with a wider range of modes** — A diagnostic could read past the input table. The solver now handles requests for toroidal modes −31 and +31 even though the input table ends at ±30. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-85abe11d27e5330d7dcfadc64dda501dca77bea229199ccd574d09e29156808aR1339)

<details>
<summary>Show diff excerpt</summary>

`cad77ee · srcs/tprgl0_block_ap.f`

```diff
-                  FVLI(L,J-1) = FLI(M,N,J)
+      FVLI = 0.
```

</details>

**9. Misleading error limits** — When a custom limit is active, the report shows both limits and the error at full precision. The standard benchmark independently checks its default limits. [Diff](https://github.com/jungdaesuh/terpsichore-patch/commit/cad77eeeeec2e28d271956edce311fdc7fcdc504#diff-0b6ece3342440e86c7c99d6405ed9cc7fa50dd687a20a842574b809008bf0eafR1666)

<details>
<summary>Show diff excerpt</summary>

`cad77ee · srcs/pamera_block_24.f`

```diff
+ 100  format (' PUBLICATION GATE TERPS_RELGATE = ',1pe25.16e3,
+     &        ' NOMINAL SQRT(EPSPAM) = ',1pe25.16e3)
```

</details>

**Verification for PR #1** — The standard QAS3 benchmark gave the same numerical results before and after the patch. All 15 test scripts passed. After each of 28 forced failures, the next valid run reproduced all four baseline outputs.

[PR #1](https://github.com/jungdaesuh/terpsichore-patch/pull/1) · [Full bug catalog](https://github.com/jungdaesuh/terpsichore-patch/blob/c9e993b5ef0b44d3b44a17135d90a7b124b1d7f4/BUGS.md)
