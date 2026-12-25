# REPORT — COPPERSMITH-SEMAEV-AP-20261222

- **Study ID:** `COPPERSMITH-SEMAEV-AP-20261222`
- **Lead:** `LEAD-ICP-coppersmith-smallroot-semaev`
- **Branch:** `research/prime-coppersmith-semaev-ap-20261222`
- **Falsifier verdict:** **REFUTED (falsified)** — `coppersmith_hg_s3` fails to beat either `s3_direct_lookup` or `cyclefree_pollard_rho` in cold `ops30` or wall-clock `ns/solve` at `p = 20` bits across both blind streams `[pcc:unverified]`.
- **Verification:** `192/192` (`100%`) blind ECDLP solves satisfy `[x]G == Q` across Stream A and Stream A' `[pcc:unverified]`; `0` false roots across all planted controls and $\beta$-sweep trials `[pcc:unverified]`.
- **Formal proof:** Core Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies) in `lean/HowgraveGraham.lean` formalizes 9 theorems with `0 sorry` and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`) `[pcc:unverified]`.

## 1. Question and Theoretical Bound

This study tests **Howgrave-Graham / Coppersmith univariate small-root lattice reduction** on the third Semaev summation polynomial over a lattice-describable $x$-coordinate arithmetic progression (AP):

$$S_3(x_1, x_2, x_0 + t \cdot d) \equiv 0 \pmod p, \qquad |t| < X = \lfloor p^\beta \rfloor.$$

For fixed $x_1, x_2 \in \mathbb{F}_p$ ($x_1 \neq x_2$) and step $d \in \mathbb{F}_p^\times$, substituting $x_3 = x_0 + t \cdot d$ into $S_3$ yields a univariate quadratic polynomial ($d_f = 2$) modulo $p$. The Howgrave-Graham shift lattice with shift order $m \ge 1$ and extra $t$-shifts $t_{\mathrm{shift}} \ge 0$ has dimension $n = 2m + t_{\mathrm{shift}}$ and asymptotic Coppersmith bound $\beta < 1/d_f = 1/2$, which matches rather than beats the birthday $S_3$ factor-base exponent. At finite $(m, t_{\mathrm{shift}})$, the determinant bound gives:

- $(m=1, t_{\mathrm{shift}}=1, n=3)$: $\beta_{\max} = 1/3 \approx 0.3333$.
- $(m=2, t_{\mathrm{shift}}=1, n=5)$: $\beta_{\max} = 2/5 = 0.4000$.
- $(m=3, t_{\mathrm{shift}}=2, n=8)$: $\beta_{\max} = 3/7 \approx 0.4286$.

## 2. Planted Small-Root Control ($\beta = 0.25$)

With $(m=2, t_{\mathrm{shift}}=1, n=5)$ on planted valid $S_3(x_1, x_2, x_0 + t_0 d) \equiv 0 \pmod p$ instances satisfying $|t_0| < \lfloor p^{0.25} \rfloor$, the solver recovers the exact planted root in every trial `[pcc:unverified]`:

| `bits` | `p` | `X` | Recovered | HG norm pass | False roots | Mean wall (`ns`) | Mean LLL ops |
|---|---|---|---|---|---|---|---|
| 16 | 65521 | 15 | 64/64 (`100%`) `[pcc:unverified]` | 64/64 (`100%`) `[pcc:unverified]` | 0 `[pcc:unverified]` | 35,840 `[pcc:unverified]` | 2,537 `[pcc:unverified]` |
| 18 | 262139 | 22 | 64/64 (`100%`) `[pcc:unverified]` | 64/64 (`100%`) `[pcc:unverified]` | 0 `[pcc:unverified]` | 37,640 `[pcc:unverified]` | 2,701 `[pcc:unverified]` |
| 20 | 1048573 | 31 | 64/64 (`100%`) `[pcc:unverified]` | 64/64 (`100%`) `[pcc:unverified]` | 0 `[pcc:unverified]` | 40,280 `[pcc:unverified]` | 3,039 `[pcc:unverified]` |

This confirms P1 (`>= 98%` recovery with zero false roots) `[pcc:unverified]`.

## 3. Root Recovery Rate vs. $\beta$ (Finite-Dimension Cliff)

Across `48` planted trials per `(bits, m, t_shift, beta)` cell `[pcc:unverified]`, exact root recovery drops sharply once $\beta$ crosses the finite-lattice determinant bound ($\beta_{\max} = 1/3$ for $n=3$, $\beta_{\max} = 2/5$ for $n=5$):

| `m, t` (`dim`) | $\beta$ | 16-bit rec (HG ok) | 18-bit rec (HG ok) | 20-bit rec (HG ok) |
|---|---|---|---|---|
| 1, 1 (`3`) | 0.25 | 48/48 (48) `[pcc:unverified]` | 48/48 (48) `[pcc:unverified]` | 48/48 (48) `[pcc:unverified]` |
| 1, 1 (`3`) | 0.35 | 38/48 (7) `[pcc:unverified]` | 41/48 (8) `[pcc:unverified]` | 42/48 (7) `[pcc:unverified]` |
| 1, 1 (`3`) | 0.40 | 25/48 (2) `[pcc:unverified]` | 30/48 (0) `[pcc:unverified]` | 28/48 (1) `[pcc:unverified]` |
| 1, 1 (`3`) | 0.45 | 10/48 (0) `[pcc:unverified]` | 13/48 (0) `[pcc:unverified]` | 12/48 (1) `[pcc:unverified]` |
| 1, 1 (`3`) | 0.50 | 8/48 (0) `[pcc:unverified]` | 6/48 (0) `[pcc:unverified]` | 6/48 (0) `[pcc:unverified]` |
| 2, 1 (`5`) | 0.25 | 48/48 (48) `[pcc:unverified]` | 48/48 (48) `[pcc:unverified]` | 48/48 (48) `[pcc:unverified]` |
| 2, 1 (`5`) | 0.35 | 48/48 (48) `[pcc:unverified]` | 48/48 (48) `[pcc:unverified]` | 48/48 (48) `[pcc:unverified]` |
| 2, 1 (`5`) | 0.40 | 48/48 (3) `[pcc:unverified]` | 46/48 (5) `[pcc:unverified]` | 48/48 (5) `[pcc:unverified]` |
| 2, 1 (`5`) | 0.45 | 36/48 (0) `[pcc:unverified]` | 37/48 (0) `[pcc:unverified]` | 26/48 (0) `[pcc:unverified]` |
| 2, 1 (`5`) | 0.50 | 12/48 (0) `[pcc:unverified]` | 18/48 (0) `[pcc:unverified]` | 12/48 (0) `[pcc:unverified]` |

This confirms P2: at $\beta = 0.50$, recovery collapses to `12.5%–16.7%` for $n=3$ and `25.0%–37.5%` for $n=5$, with `0/48` Howgrave-Graham norm passes `[pcc:unverified]`.

## 4. End-to-End Blind ECDLP Comparison (Stream A and Stream A')

All three arms solved `16` blind targets per stream per prime size (`ap_beta = 0.35`, `m = 2, t_shift = 1`), with `192/192` (`100%`) passing `[x]G == Q` `[pcc:unverified]`. Cold metrics include BSGS + AP factor-base setup for the two $S_3$ arms.

| Stream | `bits` | Arm | Mean cold `ops30` | Mean online `ops30` | Mean cold wall (`ns`) | Mean steps |
|---|---|---|---|---|---|---|
| A | 16 | `coppersmith_hg_s3` | 1,369,375 `[pcc:unverified]` | 1,138,592 `[pcc:unverified]` | 12,843,822 `[pcc:unverified]` | 401.3 `[pcc:unverified]` |
| A | 16 | `s3_direct_lookup` | 873,427 `[pcc:unverified]` | 642,644 `[pcc:unverified]` | 1,873,398 `[pcc:unverified]` | 817.1 `[pcc:unverified]` |
| A | 16 | `cyclefree_pollard_rho` | 27,242 `[pcc:unverified]` | 27,242 `[pcc:unverified]` | 65,092 `[pcc:unverified]` | 744.9 `[pcc:unverified]` |
| A | 18 | `coppersmith_hg_s3` | 4,709,176 `[pcc:unverified]` | 4,030,617 `[pcc:unverified]` | 44,131,408 `[pcc:unverified]` | 1,228.4 `[pcc:unverified]` |
| A | 18 | `s3_direct_lookup` | 2,314,282 `[pcc:unverified]` | 1,635,723 `[pcc:unverified]` | 5,588,564 `[pcc:unverified]` | 1,835.9 `[pcc:unverified]` |
| A | 18 | `cyclefree_pollard_rho` | 47,721 `[pcc:unverified]` | 47,721 `[pcc:unverified]` | 123,960 `[pcc:unverified]` | 1,341.9 `[pcc:unverified]` |
| A | 20 | `coppersmith_hg_s3` | 7,052,696 `[pcc:unverified]` | 4,996,596 `[pcc:unverified]` | 54,976,387 `[pcc:unverified]` | 1,376.1 `[pcc:unverified]` |
| A | 20 | `s3_direct_lookup` | 6,985,568 `[pcc:unverified]` | 4,929,468 `[pcc:unverified]` | 17,926,072 `[pcc:unverified]` | 4,961.6 `[pcc:unverified]` |
| A | 20 | `cyclefree_pollard_rho` | 101,385 `[pcc:unverified]` | 101,385 `[pcc:unverified]` | 275,165 `[pcc:unverified]` | 2,930.7 `[pcc:unverified]` |
| A' | 16 | `coppersmith_hg_s3` | 705,779 `[pcc:unverified]` | 466,109 `[pcc:unverified]` | 5,360,028 `[pcc:unverified]` | 163.4 `[pcc:unverified]` |
| A' | 16 | `s3_direct_lookup` | 748,517 `[pcc:unverified]` | 508,847 `[pcc:unverified]` | 1,547,255 `[pcc:unverified]` | 646.3 `[pcc:unverified]` |
| A' | 16 | `cyclefree_pollard_rho` | 26,131 `[pcc:unverified]` | 26,131 `[pcc:unverified]` | 60,000 `[pcc:unverified]` | 712.3 `[pcc:unverified]` |
| A' | 18 | `coppersmith_hg_s3` | 3,508,049 `[pcc:unverified]` | 2,869,744 `[pcc:unverified]` | 29,873,514 `[pcc:unverified]` | 873.7 `[pcc:unverified]` |
| A' | 18 | `s3_direct_lookup` | 2,076,491 `[pcc:unverified]` | 1,438,186 `[pcc:unverified]` | 4,711,757 `[pcc:unverified]` | 1,613.9 `[pcc:unverified]` |
| A' | 18 | `cyclefree_pollard_rho` | 42,828 `[pcc:unverified]` | 42,828 `[pcc:unverified]` | 104,195 `[pcc:unverified]` | 1,196.9 `[pcc:unverified]` |
| A' | 20 | `coppersmith_hg_s3` | 10,430,612 `[pcc:unverified]` | 8,171,314 `[pcc:unverified]` | 85,497,181 `[pcc:unverified]` | 2,249.1 `[pcc:unverified]` |
| A' | 20 | `s3_direct_lookup` | 9,554,695 `[pcc:unverified]` | 7,295,397 `[pcc:unverified]` | 22,824,085 `[pcc:unverified]` | 7,346.6 `[pcc:unverified]` |
| A' | 20 | `cyclefree_pollard_rho` | 89,135 `[pcc:unverified]` | 89,135 `[pcc:unverified]` | 240,164 `[pcc:unverified]` | 2,561.9 `[pcc:unverified]` |

At `p = 20` bits (the frozen falsifier target):
- **Stream A:** `coppersmith_hg_s3` is `1.01×` slower than `s3_direct_lookup` in cold `ops30` (`3.07×` slower in cold wall) and **`69.56×` slower than `cyclefree_pollard_rho` in cold `ops30` (`199.79×` slower in cold wall)** `[pcc:unverified]`.
- **Stream A':** `coppersmith_hg_s3` is `1.09×` slower than `s3_direct_lookup` in cold `ops30` (`3.75×` slower in cold wall) and **`117.02×` slower than `cyclefree_pollard_rho` in cold `ops30` (`355.99×` slower in cold wall)** `[pcc:unverified]`.

Note on step count: `coppersmith_hg_s3` uses fewer outer steps than `s3_direct_lookup` because $S_3(x_1, x_2, x_3) = 0$ simultaneously checks both $R - P_1$ and $R + P_1$ (sign invariance), doubling the hit rate per trial. Even with that $2\times$ bonus, each `5×5` Howgrave-Graham LLL call dominates a direct EC subtraction and hash lookup, confirming P3 and P4 `[pcc:unverified]`.

## 5. Formal Verification (Core Lean 4)

`lean/HowgraveGraham.lean` (built cleanly with `leanprover/lean4:v4.34.1`, zero `[[require]]`, `0 sorry`) formalizes 9 theorems over `ℤ` `[pcc:unverified]`:
`howgrave_graham_int`, `howgrave_graham_pow`, `evalPoly_natAbs_le_weightedL1`, `howgrave_graham_poly`, `coppersmith_shift_div`, `coppersmith_overshift_div`, `dvd_linear_comb`, `small_root_sound`, and `weightedL1_mono`.
All `#print axioms` checks depend solely on standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`).

## 6. Prediction Scorecard & Limitations

- **P1 (Planted $\beta = 0.25$ control):** Consistent (`64/64` across all three bit sizes, `0` false roots) `[pcc:unverified]`.
- **P2 (Finite-dimension recovery cliff):** Consistent (drops to `6–8/48` for `n=3` and `12–18/48` for `n=5` at $\beta = 0.50$) `[pcc:unverified]`.
- **P3 (Per-call overhead):** Consistent (`~33–40 us` per `5×5` HG LLL call vs `~2 us` direct lookup) `[pcc:unverified]`.
- **P4 (Falsifier outcome):** Consistent — **REFUTED** on both cold `ops30` and cold wall at `p = 20` bits in both streams `[pcc:unverified]`.
- **P5 (`100%` `[x]G == Q`):** Consistent (`192/192` blind solves verified) `[pcc:unverified]`.

**Limitations:** Single-host measurement (`wrx90`), toy prime sizes ($p \in \{16, 18, 20\}$ bits), `f64`-GSO hint in LLL (exact `BigInt` basis updates, HG norm check, and root verification). Raw measurement file: `results/measurements.json`. Zero `PCC-*` IDs minted.
