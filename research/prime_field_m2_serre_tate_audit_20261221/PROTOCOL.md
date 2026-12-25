# Protocol: Serre–Tate Splitting Audit and Local `p`-adic Lift Invariants Modulo `p^4` (`M2-SERRE-TATE-SPLIT-AUDIT-20261221`)

- **Study ID:** `M2-SERRE-TATE-SPLIT-AUDIT-20261221`
- **Branch:** `research/prime-m2-serre-tate-audit-20261221`
- **Origin:** Mythos 5.1 Lead 2 (`M2-SERRE-TATE-SPLIT-AUDIT`: unified closure of local `p`-adic lift lanes modulo `p^4` — Hensel / Teichmüller canonical torsion projection, formal-group logarithm, local Mazur–Tate–Teitelbaum quadratic discrepancy, and lifted division-polynomial EDS carry — across ordinary, supersingular `a_p = 0`, trace-2 `a_p = 2`, and anomalous `a_p = 1` strata).
- **Standing:** Public synthetic toy curves only (`p in {101, 257, 1009}`, exact `u128`/`i128` arithmetic over `Z / p^4 Z` since `1009^4 = 1,036,488,979,441 << 2^63`). Every empirical number, count, and correlation carries `[pcc:unverified]`. No `PCC-*` claim identifier is minted.

## 1. Research question

Given an ECDLP challenge `(G, Q = [k]G)` on a short Weierstrass curve `E : y^2 = x^3 + A_0 x + B_0` over `F_p`, local `p`-adic lift proposals lift `E` to `E_lift : Y^2 Z = X^3 + A X Z^2 + B Z^3` over `Z / p^4 Z` (`A == A_0, B == B_0 mod p`), lift `G` and `Q` from `F_p` to `tilde{G}, tilde{Q} in E_lift(Z / p^4 Z)`, and evaluate local `p`-adic invariants (formal-group logarithms, Hensel / Teichmüller torsion projections, local Mazur–Tate–Teitelbaum height discrepancies, or `p`-adic carries of lifted elliptic division polynomials `psi_r`).

Mythos 5.1 Lead 2 asserts a unified Serre–Tate splitting closure:
1. Whenever `gcd(#E(F_p), p) = 1`, the local group extension `0 -> E_1(Z / p^4 Z) -> E_lift(Z / p^4 Z) -> E(F_p) -> 0` has formal kernel `E_1(Z / p^4 Z) ~ (p Z / p^4 Z, +) ~ Z / p^3 Z` of order `p^3` coprime to `r = #E(F_p)` and therefore **splits canonically and uniquely** as `E_lift(Z / p^4 Z) = E_1(Z / p^4 Z) (+) C_r` on **every** `Z / p^4 Z` curve lift `E_lift` (regardless of Serre–Tate `q`-parameter or CM canonicity).
2. In particular, **supersingular curves (`a_p = 0`, `#E(F_p) = p + 1`) are the wrong exception**: even though their formal group has height `2` (Cartier defect / no Lubin–Tate height-1 Serre–Tate `q`-parameter), `gcd(p + 1, p) = 1` still holds, so the `Z / p^4 Z` point-group extension splits identically to ordinary non-anomalous curves (`a_p not in {0, 1} mod p`) and trace-2 curves (`a_p = 2`, `#E(F_p) = p - 1`), leaving **`0.000` bits** of `k`-information beyond `Q` mod `p`.
3. Only the **anomalous stratum (`a_p = 1`, `#E(F_p) = p`, `p | #E`)** fails coprimality (`gcd(p, p^3) = p != 1`), yielding a non-split cyclic `Z / p^4 Z` extension on non-canonical curve lifts where Smart's formal-group logarithm recovers `k mod p` in `O(log p)` ring operations.

## 2. Four trace strata, curve selection, and `Z / p^4 Z` lift pairs

### 2.1 Deterministic 15-curve panel across `p in {101, 257, 1009}`

For each prime `p in {101, 257, 1009}`, we scan `(A_0, B_0) in [1, p)^2` (`4 A_0^3 + 27 B_0^2 != 0 mod p`) in lexicographic order to construct `5` cyclic curves (`E(F_p) ~ Z / r Z`, generator `G` of full order `r = #E(F_p)` chosen as the point with smallest `x_G in [0, p)` and `0 <= y_G <= (p - 1)/2` satisfying `ord(G) = r`):

1. **Stratum 1 — Ordinary non-anomalous (`ordinary`, `2` curves/prime = `6` curves):** `a_p = p + 1 - r not in {0, 1} (mod p)`, prime order `r = #E(F_p) != p`, distinct `j(E) not in {0, 1728}` (`gcd(r, p) = 1`).
2. **Stratum 2 — Supersingular (`supersingular`, `1` curve/prime = `3` curves):** `a_p = 0`, `#E(F_p) = r = p + 1` (`gcd(p + 1, p) = 1`), cyclic `E(F_p) ~ Z / (p + 1) Z` (Note: at `p == 2 mod 3`, `A_0 = 0` curves have `j = 0`; our scan allows `A_0 in [0, p), B_0 in [1, p)` for Strata 2–4 so supersingular curves exist uniformly across `p == 2 mod 3` and `p == 1 mod 3`).
3. **Stratum 3 — Trace-2 (`trace2`, `1` curve/prime = `3` curves):** `a_p = 2`, `#E(F_p) = r = p - 1` (`gcd(p - 1, p) = 1`), cyclic `E(F_p) ~ Z / (p - 1) Z`.
4. **Stratum 4 — Anomalous (`anomalous`, `1` curve/prime = `3` curves, positive control):** `a_p = 1`, `#E(F_p) = r = p` (`p | #E`), subject to Smart's standard non-canonical lift precondition (`[p] tilde{G} != O mod p^2` on both `E_lift_0` and `E_lift_1`; any `1/p` canonical-mod-`p^2` skip is counted explicitly in `anomalous_canonical_skips`).

### 2.2 Two distinct `Z / p^4 Z` curve lifts and `200` targets per cell

For every curve `E / F_p` (`15` curves), we construct two Weierstrass lifts over `Z / p^4 Z`:
- **`E_lift_0` (minimal lift):** `A = A_0`, `B = B_0` in `[0, p) subset Z / p^4 Z`.
- **`E_lift_1` (perturbed lift):** `A = (A_0 + p) mod p^4`, `B = (B_0 + 2 p) mod p^4`, perturbing the `p`-adic `j`-invariant mod `p^2` and testing invariance to non-canonical Serre–Tate `q`-parameters.

For each of the `15 x 2 = 30` `(curve, curve_lift)` cells, we draw `N_targets = 200` scalars `k_i in {1, ..., r - 1}` (`Q_i = [k_i] G != O` in `E(F_p)`) and independent formal-kernel shifts `m_{G,i}, m_{Q,i} in [0, p^3)` from a deterministic `SplitMix64` stream (`SEEDS.json`). Each affine mod-`p` point `P = (x_0, y_0) in E(F_p)` is lifted to `E_lift(Z / p^4 Z)` purely from `(x_0, y_0)` and shift `m in [0, p^3)` (never using `k_i`):
- If `y_0 != 0 (mod p)`: set `X = (x_0 + p * m) mod p^4` and Newton–Hensel lift `Y == y_0 (mod p)` so `Y^2 == X^3 + A X + B (mod p^4)`.
- If `y_0 == 0 (mod p)` (`2`-torsion on even-order Strata 2 and 3, where `3 x_0^2 + A_0 != 0 mod p` by nonsingularity): set `Y = (p * m) mod p^4` and Newton–Hensel lift `X == x_0 (mod p)` so `X^3 + A X + B == Y^2 (mod p^4)`.

On every target `Q_i`, we evaluate **both** the arbitrary seeded lift `tilde{Q}_i^{(arb)}` (`m = m_{Q,i}`) and the deterministic minimal coordinate-only lift `tilde{Q}_i^{(min)}` (`m = 0`), paired with `tilde{G}_i^{(arb)}` (`m = m_{G,i}`) and `tilde{G}^{(min)}` (`m = 0`) (`30 x 200 = 6,000` target trials, `12,000` target point lifts).

## 3. Complete Bosma–Lenstra projective arithmetic and four `p`-adic instruments

### 3.1 Complete zero-division addition over `Z / p^4 Z`

Projective points `[X : Y : Z] in P^2(Z / p^4 Z)` (`gcd(X, Y, Z, p) = 1`) on `Y^2 Z = X^3 + A X Z^2 + B Z^3` are added using Bosma–Lenstra's complete two-law bidegree-`(2, 2)` homogeneous polynomial system:
- **Law `L_1` (divisor `D_1 = E cap {Y = 0}`, Renes–Costello–Batina / Bosma–Lenstra):** primitive modulo `p` whenever `bar{P}_1 - bar{P}_2 not in E(F_p)[2] \ {O}` (covering `[0 : 1 : 0]`, all formal-kernel points `[p u : 1 : p^3 w]`, and every doubling `P + P` including `2`-torsion and `4`-torsion).
- **Law `L_2` (divisor `D_2 = E cap {Z = 0} = {O}`, Bosma–Lenstra chord law):** primitive modulo `p` whenever `bar{P}_1 != bar{P}_2`. Because `E cap {Y = 0, Z = 0} = empty` identically (`1 != 0`), at least one of `L_1(P_1, P_2)` or `L_2(P_1, P_2)` is primitive mod `p` on `100%` of pairs in `E_lift(Z / p^4 Z)^2` with zero divisions by non-units.

### 3.2 Four local `p`-adic instruments `(I1)`–`(I4)`

1. **`(I1)` Formal-group projection `psi_formal(tilde{P}) in p Z / p^4 Z`:**
   Compute `R = [r] tilde{P} = [X_R : Y_R : Z_R] in E_1(Z / p^4 Z)` (`Y_R in (Z / p^4 Z)^*`, `p | X_R`, `p^3 | Z_R`), local parameter `t(R) = (-X_R * Y_R^{-1}) mod p^4 in p Z / p^4 Z`, and formal logarithm `log_formal(t) = t + (2 A / 5) t^5 == t (mod p^4)` (exact homomorphism `E_1(Z / p^4 Z) -> (p Z / p^4 Z, +)` because the invariant differential `dx / (2 y) = (1 + 2 A t^4 + O(t^6)) dt` has zero `t^2, t^3, t^4` integral terms on short Weierstrass curves and `t^5 == 0 mod p^5`).
   - Smart anomalous ratio estimator: when `v_p(psi_formal(tilde{G})) = 1`, `k_est = ((psi_formal(tilde{Q}) / p) * ((psi_formal(tilde{G}) / p)^{-1} mod p)) mod p`.

2. **`(I2)` Canonical Teichmüller / Hensel `r`-torsion lift `hat{P} in E_lift(Z / p^4 Z)[r]`:**
   When `gcd(r, p) = 1`, let `u * r + v * p^3 = 1` over `Z` (Bézout) and define the unique CRT torsion projector `e = (1 - u * r) mod (r * p^3) = ((v mod r) * p^3) mod (r * p^3)` (satisfying `e == 1 mod r` and `e == 0 mod p^3`, identically congruent mod `r p^3` to Euler's power `(p^3)^{phi(r)}` and to `1 - r^{phi(p^3)}` — note `[r^{p^3}]` itself would be `0 mod r` and `1 mod p^3`, the complementary formal-kernel projector `1 - e`). Compute `hat{P} = [e] tilde{P}` in `O(log p)` `Z / p^4 Z` group operations purely from `tilde{P}`, and test projective equality `hat{Q} == [k] hat{G}` in `P^2(Z / p^4 Z)` (`X_1 Z_2 == X_2 Z_1`, `Y_1 Z_2 == Y_2 Z_1`, `X_1 Y_2 == X_2 Y_1 mod p^4`) for both `tilde{Q}^{(min)}` and `tilde{Q}^{(arb)}`.

3. **`(I3)` Local Mazur–Tate–Teitelbaum (MTT) quadratic formal discrepancy:**
   Define the quadratic local `p`-adic sigma-log formal functional `delta(tilde{P}) = (psi_formal(tilde{P}))^2 mod p^4 in p^2 Z / p^4 Z` (scaling as `delta([k] tilde{G}) == k^2 delta(tilde{G}) mod p^4` along true lifted multiples). Measure:
   - On canonical lifts `hat{Q}` (`gcd(r, p) = 1`): whether `delta(hat{Q}) - k^2 delta(hat{G}) == 0 (mod p^4)` and `delta(hat{Q}) == 0 (mod p^4)` identically;
   - On coordinate-only lifts `tilde{Q}^{(min)}`: whether `delta(tilde{Q}^{(min)})` matches its `k`-free coordinate-only predictor `(r * log_formal(tilde{Q}^{(min)} - hat{Q}))^2 mod p^4` with `0` residual on `100%` of prime-to-`p` targets (proving `delta(tilde{Q}^{(min)}) - k^2 delta(tilde{G}^{(min)})` contains zero information about `k` beyond `Q` mod `p` and `k^2 delta(tilde{G}^{(min)})`), versus the anomalous stratum (`r = p`) where `delta(tilde{Q}) - k^2 delta(tilde{G}) == 0 (mod p^3)` holds for **every** arbitrary lift `tilde{Q}^{(arb)}` (`100%` leak of `k^2 mod p`).

4. **`(I4)` Lifted division-polynomial `p`-adic valuation `v_p(psi_r(tilde{Q}))` (EDS carry):**
   Evaluate `psi_r(tilde{Q}) mod p^4` via the division-free normalized recurrence `f_n` (`psi_n = f_n` for odd `n`, `psi_n = 2 Y f_n` for even `n`, `U = 4(X^3 + A X + B)`), and record `v_p(psi_r(tilde{Q})) in {0, 1, 2, 3, 4}` (`v_p(0 mod p^4) = 4`). Verify:
   - Exact valuation identity `v_p(psi_r(tilde{Q})) == v_p(psi_formal(tilde{Q}))` across `100%` of targets;
   - `psi_r(hat{Q}) == 0 (mod p^4)` (`v_p = 4`) across `100%` of prime-to-`p` targets;
   - `v_p(psi_p(tilde{Q})) == 1` across `100%` of anomalous targets (`1 <= k <= p - 1`), and `0` `k`-distinguishing power of `v_p(psi_r(tilde{Q}^{(min)}))` beyond coordinate-only `Q` on prime-to-`p` strata.

## 4. Controls, Otto harness, and Lean 4 formalization

- **Positive control (Stratum 4, Anomalous `#E = p`):** `[p] tilde{G} != O (mod p^2)` and `(I1)` Smart ratio recovers `k mod p` on `200 / 200` (`100%`) of targets across all `3` primes, both curve lifts `E_lift_0, E_lift_1`, and both point lifts `tilde{Q}^{(min)}, tilde{Q}^{(arb)}` `[pcc:unverified]`.
- **Negative / permutation control:** Pearson correlation `|rho|` between coordinate-only invariants `(psi_formal(tilde{Q}^{(min)}), delta(tilde{Q}^{(min)}), v_p(psi_r(tilde{Q}^{(min)})))` and `k` on prime-to-`p` strata compared against shuffled-`k` permutation baseline `[pcc:unverified]`.
- **Perturbed Serre–Tate A/B control (`E_lift_0` vs `E_lift_1` and `tilde{Q}^{(min)}` vs `tilde{Q}^{(arb)}`):** checks `0` mismatches regardless of curve lift or `p^3` formal-kernel point perturbation `[pcc:unverified]`.
- **Otto harness (`otto_lab/`):** preregister question, two multi-seed hypotheses (`H1`: prime-to-`p` strata collapse `k mod p` recovery by `>= 95%` relative to the `100%` anomalous positive control with disjoint-seed A/A control; `H2`: Mythos M2 test refuting any `>= 30%` correlation excess of coordinate-only `Z / p^4 Z` formal invariants with `k` on supersingular/prime-to-`p` curves over shuffled-label null), and Lean 4 formal objective; run `otto run`, `otto judge`, `otto replay`, `otto verify`, and verify `otto audit` passes.
- **Core Lean 4 (`lean/SerreTateSplit.lean`, `leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`, standard axioms only):** over an abstract additive abelian group decomposition `E_lift = K_p x C_r` with `p^3 * K_p = 0`, `r * C_r = 0`, and Bézout identity `u * r + v * p^3 = 1`, formalize the obligation `[pcc:unverified]`:
  1. Multiplying by `e = 1 - u * r = v * p^3` projects `(k_part, c_part)` purely onto `(0, c_part)` (idempotent, invariant to `k_part in K_p`, and commuting with `[k]` so `e * tilde{Q} = k * (e * tilde{G})`) `[pcc:unverified]`.
  2. Every group homomorphism from `C_r` into any `p^m`-torsion abelian group `H` vanishes identically on `C_r` (so every homomorphic `p`-adic functional on `K_p x C_r` factors purely through `K_p`) `[pcc:unverified]`.
