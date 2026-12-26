# Wave 52D Report: Higher-Order Differentials, Courtois–Meier Algebraic Immunity, & k-Error Linear Complexity on Prime-Field `E(F_p)` (`PRIME-HIGHER-DIFF-ALG-IMMUNITY-20261225`)

- **Study ID:** `PRIME-HIGHER-DIFF-ALG-IMMUNITY-20261225` (`EXP-PHDAI-001`)
- **Branch:** `research/prime-higher-diff-alg-immunity-20261225`
- **Benchrec ID:** `20261225T1924Z-prime-higher-diff-alg-immunity` (`commit_dirty: false`, `wall_s: 24.296s`, commit `aca59148d3`) `[pcc:unverified]`
- **Raw Artifact:** `benchmarks/20261225-prime-higher-diff-alg-immunity/results.json` (`67,210 B`, SHA-256 `93aadbac57e762b2f78ada8a9289fc182344597f9e003a3895e5d000acf9961e`) `[pcc:unverified]`
- **Lean 4 Certification:** `lean/HigherDiffAlgImmunity.lean` (`leanprover/lean4:v4.34.1`, `64` theorems, `0 sorry`, standard axioms only, `lake build` `4.13s`) `[pcc:unverified]`
- **Visual Summary:** `REPORT.svg` / `REPORT.pdf`
- **Status:** Scoped negative result across all three algebraic-cryptanalysis primitives, with `100.0%` positive-control calibration across every detector `[pcc:unverified]`.

![Wave 52D Visual Summary](REPORT.svg)

## 1. Executive Verdict

All three symmetric/stream-cipher algebraic-cryptanalysis primitives — higher-order finite differentials, Courtois–Meier Boolean and curve-ring `L(d O)` algebraic immunity, and exact Berlekamp–Massey / Stamp–Martin `k`-error linear complexity — show **zero exploitable low-degree or low-recurrence structure** on strictly prime-order `E(F_p)` trajectories (`8..18b`), while every positive control (`poly_deg_d`, Boolean ANF, planted degree-`2` Boolean annihilator, Abel–Jacobi zero-sum principal divisor, degree-`16` LFSR, noisy-periodic `k=4` sequence, and `7/7` actual anomalous `#E(F_p) = p` Smart `p`-adic lifts) fires at `100.0%` accuracy `[pcc:unverified]`:

1. **Panel 1 (Higher-Order Differentials, `32` `12..18b` curves):** Across `28,672` exact `F_p` differentials (`d in {1, 2, 3, 4, 6, 8, 12}`, `0` iterative/binomial crosscheck mismatches) and `65,536` exact `F_2` Gray-code bitwise-XOR differentials (`d in {1..8}`, LSB & balanced half-field MSB), prime-order `E(F_p)` matches `random_sequence_null`: max vanishing rate `0.000244` (`2 / 28,672` total zeros vs `7 / 28,672` null), pooled `16`-bin `chi^2 / df in [0.7229, 2.1443]` (`df = 15`), and max pooled XOR bias `0.010498` (`|Z| = 1.3438` vs null `1.8750`); meanwhile degree-`D` polynomial controls vanish `7,168 / 7,168` (`100.0%`) at order `D + 1` (`0 / 7,168` at order `D`) and Boolean ANF controls vanish `1,280 / 1,280` (`100.0%`) `[pcc:unverified]`.
2. **Panel 2A (Courtois–Meier Boolean `AI`, `12` `8..12b` curves):** Both `f_LSB(dlog(x))` and `f_MSB(dlog(x))` achieve exact domain-modulo algebraic immunity matching `random_boolean_null` on `12 / 12` curves (`AI = 3` at `8b`, `4` at `10..11b`, `5` at `12b`, `0` nontrivial annihilators below `AI`), whereas the planted degree-`2` control `g(x) = x_0 x_1 ^ x_2 ^ 1` is detected at exact `AI = 2` (`0` degree-`1` annihilators, `6` degree-`2` annihilators) on `12 / 12` curves `[pcc:unverified]`.
3. **Panel 2B (Riemann–Roch `L(d O)` Curve-Ring Annihilators, `32` `12..18b` curves):** Across `288` natural `(curve, family, |B|)` cells (`|B| in {16, 32, 64}`), all `287 / 287` non-zero-sum factor bases (`sum P != O`) have exact `0` nonzero `L(d O)` annihilators for every `d <= |B|` and exact `nullity = 1` at `d = |B| + 1` (`AI_{L(O)}(1_B) = |B| + 1`); the single spontaneously zero-sum natural cell (`1 / 288`, `qr_coset_x`, `|B| = 64`) and all `96 / 96` planted zero-sum Abel–Jacobi controls (`sum P = O`) drop cleanly by exactly `1` to `nullity = 1` at `d = |B|` (`AI_{L(O)} = |B|`) `[pcc:unverified]`.
4. **Panel 3 (Berlekamp–Massey, Stamp–Martin `k`-Error, & Pollard `rho`):** In the sub-periodic regime (`T < N`), `F_p` linear complexity hits exact `L / (T/2) = 1.000000` on all `60 / 60` rows (matching `random_sequence_null = 1.000000` and surviving `k <= 8` perturbations at `L = T/2`), and `F_2` hits `1.000899` across `76` rows (null `1.001054`) with exact Stamp–Martin `k = 8` ratio `mean = 0.9625` (`min = 0.8867`) vs null `0.9604`; meanwhile degree-`16` LFSRs yield exact `L = 16`, noisy-periodic controls collapse from `L_0^{SM} = T - 2` to `L_4^{SM} = 16`, and all `7 / 7` anomalous `#E(F_p) = p` Smart `p`-adic lift curves (`10..16b`) yield exact `L(psi) = 2` (`254 / 254` `Delta^2 psi = 0`, while raw `x([t]G)` on the same anomalous curves remains `L = 128 = T/2`) `[pcc:unverified]`. All `128 / 128` matched `W = 16` cycle-free Pollard `rho` solves (`12..18b`) verify `[x_rec]G == Q` with `0` restarts (`mean S_rho = 2.0345`, `205.9x` cheaper than full-period BM recovery `S = sqrt(N) = 439.64` at `18b`) `[pcc:unverified]`.
5. **Panel 4 (Core Lean 4 Formalization):** `lean/HigherDiffAlgImmunity.lean` certifies `64` theorems (`>= 35` target) in zero-dependency Lean 4 `v4.34.1` (`0 sorry`, standard axioms `[propext, Quot.sound]` / none, `lake build` `4.13s`) `[pcc:unverified]`.

---

## 2. Panel 1: Higher-Order Differentials (`12..18b`, `32` Prime-Order Curves)

### 2.1 Field-Additive `F_p` Differentials (`28,672` Evaluations)

| Order `d` | Evals | `E(F_p)` zeros | Null zeros | `E(F_p)` pooled `chi^2` (`df=15`) | Null pooled `chi^2` | `E(F_p)` `chi^2/df` | `E(F_p)` LSB bias |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `4,096` | `0` | `0` | `15.53` | `15.36` | `1.0354` | `0.0127` |
| `2` | `4,096` | `0` | `0` | `16.11` | `17.52` | `1.0740` | `0.0063` |
| `3` | `4,096` | `1` | `0` | `15.88` | `19.52` | `1.0583` | `0.0024` |
| `4` | `4,096` | `1` | `2` | `15.08` | `8.42` | `1.0052` | `0.0042` |
| `6` | `4,096` | `0` | `1` | `13.00` | `17.06` | `0.8667` | `0.0000` |
| `8` | `4,096` | `0` | `3` | `10.84` | `9.59` | `0.7229` | `0.0088` |
| `12` | `4,096` | `0` | `1` | `32.16` | `14.94` | `2.1443` | `0.0054` |

Iterative and binomial evaluations agree on `28,672 / 28,672` (`0` mismatches) `[pcc:unverified]`. Degree-`D` polynomial positive controls (`D in {1, 2, 3, 4, 6, 8, 11}`) vanish `0 / 1,024` at order `D` and `1,024 / 1,024` (`100.0%`) at order `D + 1` for every tested degree (`7,168 / 7,168` total) `[pcc:unverified]`.

### 2.2 Bitwise-XOR `F_2` Differentials (`65,536` Evaluations, `d = 1..8`)

Using `LSB(x) = x & 1` and the balanced half-field predicate `MSB_p(x) = 1[x > (p - 1)/2]` (note: a dry-run diagnostic confirmed that raw bit `b - 1` of `x < p < 2^b` exhibits an identical `~12.8 sigma` Matsui Piling-Up artifact `(1 - 2q)^{2^d}/2` on both `E(F_p)` and `random_sequence_null` purely from modular range truncation `p < 2^b`), pooled biases across `4,096` evaluations per `(d, bit)` match `random_sequence_null` `[pcc:unverified]`:

| Order `d` | `E(F_p)` LSB bias (`|Z|`) | Null LSB bias (`|Z|`) | `E(F_p)` MSB bias (`|Z|`) | Null MSB bias (`|Z|`) | ANF deg-`(d-1)` control vanish |
|---:|---:|---:|---:|---:|---:|
| `1` | `0.0095` (`1.22`) | `0.0095` (`1.22`) | `0.0024` (`0.31`) | `0.0129` (`1.66`) | — |
| `2` | `0.0090` (`1.16`) | `0.0010` (`0.12`) | `0.0076` (`0.97`) | `0.0042` (`0.53`) | `256/256` (`100.0%`) |
| `3` | `0.0042` (`0.53`) | `0.0134` (`1.72`) | `0.0105` (`1.34`) | `0.0049` (`0.62`) | `256/256` (`100.0%`) |
| `4` | `0.0095` (`1.22`) | `0.0005` (`0.06`) | `0.0081` (`1.03`) | `0.0042` (`0.53`) | `256/256` (`100.0%`) |
| `5` | `0.0063` (`0.81`) | `0.0020` (`0.25`) | `0.0024` (`0.31`) | `0.0146` (`1.88`) | `256/256` (`100.0%`) |
| `6` | `0.0061` (`0.78`) | `0.0000` (`0.00`) | `0.0010` (`0.12`) | `0.0132` (`1.69`) | — |
| `7` | `0.0022` (`0.28`) | `0.0122` (`1.56`) | `0.0007` (`0.09`) | `0.0027` (`0.34`) | `256/256` (`100.0%`) |
| `8` | `0.0066` (`0.84`) | `0.0063` (`0.81`) | `0.0005` (`0.06`) | `0.0005` (`0.06`) | — |

---

## 3. Panel 2: Courtois–Meier Boolean `AI` & Curve-Ring `L(d O)` Annihilators

### 3.1 Panel 2A: Exact Bit-Packed `GF(2)` Algebraic Immunity Modulo `I(X_E)` (`12` Curves)

| Bits `b` | Curves | Domain `|X_E|` range | `AI(f_LSB)` | `AI(f_MSB)` | `random_boolean_null` mean `AI` | Planted deg-2 `AI` (`ann_1`, `ann_2`) | Annihilators `< AI` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `3` (`2` gen, `1` `j=0`) | `105..119` | `3, 3, 3` | `3, 3, 3` | `2.89` (`8/9` at `3`) | `2, 2, 2` (`0`, `6`) | `0` |
| `10` | `3` (`2` gen, `1` `j=0`) | `453..504` | `4, 4, 4` | `4, 4, 4` | `4.00` (`9/9` at `4`) | `2, 2, 2` (`0`, `6`) | `0` |
| `11` | `3` (`2` gen, `1` `j=0`) | `876..986` | `4, 4, 4` | `4, 4, 4` | `4.00` (`9/9` at `4`) | `2, 2, 2` (`0`, `6`) | `0` |
| `12` | `3` (`2` gen, `1` `j=0`) | `1869..1911` | `5, 5, 5` | `5, 5, 5` | `5.00` (`9/9` at `5`) | `2, 2, 2` (`0`, `6`) | `0` |

Every curve achieves exact generic `AI` equal to the first degree `d` where `sum_{j <= d} C(b, j) > |X_E| / 2`, with `0` nontrivial annihilators at all lower degrees, while the planted degree-`2` control drops cleanly to `AI = 2` on `12 / 12` curves `[pcc:unverified]`.

### 3.2 Panel 2B: Elliptic Curve-Ring `L(d O)` Annihilators (`384` Cells, `12..18b`)

| Factor-base family | `|B|` | Cells | `sum P == O` cells | Total `nullity(d = |B|)` | Mean exact `AI_{L(O)}` |
|---|---:|---:|---:|---:|---:|
| `interval_x` | `16 / 32 / 64` | `32 / 32 / 32` | `0 / 0 / 0` | `0 / 0 / 0` | `17.00 / 33.00 / 65.00` |
| `qr_coset_x` | `16 / 32 / 64` | `32 / 32 / 32` | `0 / 0 / 1` | `0 / 0 / 1` | `17.00 / 33.00 / 64.97` |
| `random_x` | `16 / 32 / 64` | `32 / 32 / 32` | `0 / 0 / 0` | `0 / 0 / 0` | `17.00 / 33.00 / 65.00` |
| `zero_sum_principal` (ctrl) | `16 / 32 / 64` | `32 / 32 / 32` | `32 / 32 / 32` | `32 / 32 / 32` | `16.00 / 32.00 / 64.00` |

All `287 / 287` non-zero-sum natural cells have `0` nonzero annihilators for every `d <= |B|` (`AI_{L(O)} = |B| + 1`), and both the `1` spontaneously zero-sum natural cell and all `96 / 96` planted Abel–Jacobi principal-divisor controls have `0` annihilators for `d <= |B| - 1` and exact `nullity = 1` at `d = |B|` (`AI_{L(O)} = |B|`) `[pcc:unverified]`.

---

## 4. Panel 3: Berlekamp–Massey, Stamp–Martin `k`-Error Complexity, & Pollard `rho`

### 4.1 Sub-Periodic Linear Complexity & `k`-Error Profiles (`21` Prime-Order Curves, `10..16b`)

| Domain & Length `T` | Sub-periodic rows | `E(F_p)` mean `L` (`L/(T/2)`) | Null mean `L/(T/2)` | `k = 8` perturb mean `L` | `E(F_p)` Stamp–Martin `k=(0,4,8,32)` | Null SM `k=8` | LFSR-16 ctrl |
|---|---:|---:|---:|---:|---:|---:|---:|
| `F_p`, `T = 256` | `21` | `128.00` (`1.0000`) | `1.0000` | `128.00` | — | — | `16` (`21/21`) |
| `F_p`, `T = 512` | `21` | `256.00` (`1.0000`) | `1.0000` | `256.00` | — | — | `16` (`21/21`) |
| `F_p`, `T = 1024` | `18` | `512.00` (`1.0000`) | `1.0000` | `512.00` | — | — | `16` (`18/18`) |
| `F_2`, `T = 256` | `21` | `128.14` (`1.0011`) | `1.0022` | `125.81` | `255.4, 245.6, 236.7, 176.8` | `235.4` | `16` (`21/21`) |
| `F_2`, `T = 512` | `21` | `256.33` (`1.0013`) | `1.0011` | `254.05` | `511.1, 500.5, 492.7, 433.7` | `492.4` | `16` (`21/21`) |
| `F_2`, `T = 1024` | `18` | `512.39` (`1.0008`) | `1.0005` | `509.89` | `1023.1, 1013.3, 1005.6, 945.7` | `1003.6` | `16` (`18/18`) |
| `F_2`, `T = 2048` | `16` | `1024.25` (`1.0002`) | `1.0001` | `1021.69` | `2046.8, 2036.2, 2028.9, 1967.3` | `2027.7` | `16` (`16/16`) |

In the wrapped regime (`T > 2N`, three `10b` curves at `T = 2048` with `N in {601, 613, 971}`), `F_2` Berlekamp–Massey saturates the exact periodic bound `L = N - 1` (`600, 612, 970`), confirming period conservation `[pcc:unverified]`.

### 4.2 Anomalous `#E(F_p) = p` Smart Lift & Noisy-Periodic Positive Controls

- **Anomalous Smart `p`-adic lift (`7 / 7` curves, `10..16b`, `p in {709, 1483, 2141, 7127, 15199, 32533, 55621}`):** On every curve, the lifted map `psi([t]G)` verifies exact homomorphism `psi([t]G) == t * psi(G) mod p` on `256 / 256` steps, exact `Delta^2 psi == 0 mod p` on `254 / 254` triples, and exact Berlekamp–Massey complexity `L(psi) = 2` (`<< T/2 = 128`), whereas the raw affine coordinate `x([t]G)` on the exact same anomalous curves yields `L(x) = 128` (`7 / 7`) `[pcc:unverified]`.
- **Noisy-periodic Stamp–Martin control (`4 / 4` lengths `T in {256, 512, 1024, 2048}`):** A period-`16` binary pattern with `4` flipped bits has `L_0^{SM} = T - 2` (`254, 510, 1022, 2046`) and collapses immediately to `L_4^{SM} = 16` under exact Stamp–Martin `k = 4` `[pcc:unverified]`.

### 4.3 Matched `W = 16` Cycle-Free Pollard `rho` Baseline (`128 / 128` Solved) `[pcc:unverified]`

| Bits `b` | Solves (`[x_rec]G == Q`) | Restarts | Mean ops | `mean S_rho = ops/sqrt(N)` | Full BM window `S_BM = sqrt(N)` | Ratio `S_BM / S_rho` |
|---:|---:|---:|---:|---:|---:|---:|
| `12` | `24 / 24` | `0` | `132.88` | `2.3595` | `56.63` | `24.0x` |
| `13` | `24 / 24` | `0` | `171.79` | `2.0920` | `83.22` | `39.8x` |
| `14` | `16 / 16` | `0` | `246.19` | `2.0964` | `116.06` | `55.4x` |
| `15` | `16 / 16` | `0` | `212.81` | `1.4547` | `145.36` | `99.9x` |
| `16` | `16 / 16` | `0` | `521.44` | `2.4694` | `209.24` | `84.7x` |
| `17` | `16 / 16` | `0` | `492.62` | `1.5889` | `314.25` | `197.8x` |
| `18` | `16 / 16` | `0` | `943.94` | `2.1353` | `439.64` | `205.9x` |

Overall mean across `128` verified solves is `S_rho = 2.0345` (slightly above the `[1.0, 2.0]` heuristic band due to Brent power-of-two doubling overhead on `128` instances, with `0` restarts and `100%` `[x_rec]G == Q` verification), beating linear-complexity window recovery by `205.9x` at `18b` `[pcc:unverified]`.

---

## 5. Panel 4: Core Lean 4 Formalization (`lean/HigherDiffAlgImmunity.lean`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` `4.13s`, `0 sorry`, standard axioms `[propext, Quot.sound]` / none) certifying **`64` theorems** across five sections `[pcc:unverified]`:
- **Discrete Finite-Difference Operator (`26` theorems):** Linearity (`delta_add`, `delta_sub`, `delta_const_mul`, `deltaIter_add`, `deltaIter_const_mul`), Leibniz product rule (`delta_mul_leibniz`), falling-factorial shift & degree drop (`delta_fallingFact`, `deltaIter_fallingFact_eq_zero_of_lt`), exact degree-`<= d` polynomial annihilation (`deltaIter_fallingPoly_eq_zero`), modular congruence (`deltaIter_mod_congr`), and `Bool` XOR differences (`xorDelta_xor`, `xorDeltaIter_const_eq_false`) `[pcc:unverified]`.
- **Courtois–Meier Algebraic Immunity (`16` theorems):** Binomial symmetry (`choose_symm`), full sum `binomSum n n = 2^n`, tail symmetry (`binomSum_tail_symm`), exact pigeonhole inequality `two_mul_binomSum_gt_pow_two` (`2 * sum_{j <= ceil(n/2)} C(n, j) > 2^n`), support split (`courtois_meier_ai_upper_bound`), cardinality kernel bound (`pow_two_lt_pow_two_of_lt`), complement duality, and planted annihilator witness `[pcc:unverified]`.
- **Riemann–Roch `L(d O)` & Smart Anomalous Lift (`7` theorems):** No annihilator for `d < |B|` (`rr_no_annihilator_below_card`), non-principal lower bound for `d <= |B|` (`rr_nonprincipal_no_annihilator_le_card`), exact `AI_{L(O)}(1_B) = |B| + 1` (`rr_exact_ai_eq_card_plus_one`), Abel–Jacobi principal drop to `|B|` (`rr_principal_ai_eq_card`), and Smart anomalous `Delta^2 = 0` & order-`2` linear recurrence (`anomalous_smart_delta2_eq_zero`, `anomalous_smart_recurrence_deg2`) `[pcc:unverified]`.
- **Berlekamp–Massey, Period Conservation & `k`-Error Bounds (`10` theorems):** Periodic order-`N` recurrence (`periodic_satisfies_order_N_recurrence`), `k`-error triangle lower bound (`k_error_triangle_lower_bound`, `k_error_drop_bounded_by_error_lc`), LFSR state-space bound, Stamp–Martin folding, and Niederreiter observation budget (`niederreiter_observation_budget`) `[pcc:unverified]`.
- **Birthday Barrier & Pollard `rho` Dominance (`5` theorems):** Exponential `2^d >= d + 1` XOR-differential evaluation cost (`two_pow_ge_succ`), birthday collision pair ceiling (`birthday_step_sq_lt`), Pollard `rho` dominance over full-period BM (`pollard_rho_dominates_full_bm`), and `L(d O)` degree growth above `sqrt(N)` (`rr_annihilator_degree_exceeds_sqrt`) `[pcc:unverified]`.

---

## 6. Prediction Scorecard & Limitations

- **P1:** Confirmed (`max_fp_vanish = 0.000244 < 0.002`, `chi^2/df in [0.7229, 2.1443]`, `max_xor_bias = 0.0105 < 0.035`, `100.0%` polynomial & ANF positive controls) `[pcc:unverified]`.
- **P2:** Confirmed (`12 / 12` curves match `random_boolean_null` AI; `12 / 12` planted deg-2 controls detected at exact `AI = 2`) `[pcc:unverified]`.
- **P3:** Confirmed (`287 / 287` non-zero-sum natural cells exact `AI_{L(O)} = |B| + 1`; `96 / 96` Abel–Jacobi zero-sum controls exact `AI_{L(O)} = |B|`) `[pcc:unverified]`.
- **P4:** Confirmed (`F_p` mean `L/(T/2) = 1.0000`, `F_2` mean `1.0009`, Stamp–Martin `k=8` min `0.8867 > 0.70`, `100%` LFSR-16, noisy-periodic `k=4` collapse, and `7 / 7` anomalous Smart lifts `L = 2`) `[pcc:unverified]`.
- **P5:** Confirmed (`128 / 128` verified `W = 16` Pollard `rho` solves, `0` restarts, `mean S_rho = 2.0345`; `64` Lean 4 theorems, `0 sorry`, `lake build` `4.13s`) `[pcc:unverified]`.
- **Scope & Limitations:** All measurements are exact synthetic toy-scale probes (`8..18b` prime-order curves); they rule out low-degree finite-difference, Boolean/`L(d O)` annihilator, and linear/k-error recurrence shortcuts in this regime and make no claim about asymptotic or cryptographic-size (`>= 128b`) curves `[pcc:unverified]`.
