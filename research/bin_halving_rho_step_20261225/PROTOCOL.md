# Protocol: BIN-HALVING-RHO-STEP-20261225

Date: 2026-12-25
Branch: `research/bin-halving-rho-step-20261225`
Directory: `research/bin_halving_rho_step_20261225/`
Atlas Lead: `LEAD-RHO-cheaper-step-primitives` (`KR-RHO-6654ba`, Zhang–Wang binary point-halving Pollard rho step)
Complements: PR `#3403` (`research/prime_field_chk_tagtrace_w1024_20261222/`, which closed the prime-field Cheon–Hong–Kim tag-tracing and macro-jump arm of `LEAD-RHO-cheaper-step-primitives`, leaving binary point-halving rho steps as the sole remaining open item).
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Question

`LEAD-RHO-cheaper-step-primitives` (`KR-RHO-6654ba`) asks whether replacing a fraction `p_H` of addition-based Pollard rho iterations on ordinary binary elliptic curves `E / F_{2^n} : y^2 + xy = x^3 + a x^2 + b` (`n` odd, cofactor `h = 2`, `Tr(a) = 1`) with **Zhang–Wang binary point-halving steps** (`P -> [2^{-1}] P` in `lambda`-coordinates) achieves a net wall-time reduction per useful collision step (`net_ns_per_useful_step < 0.95` vs matched Montgomery-batched affine binary addition `affine_batched_add_rho`) once both native `sect113r1` (`n = 113`) step throughput (`ns/step`) and end-to-end DP-replayed collision step counts (`E[steps] / sqrt(r)`, including fruitless-cycle overhead) are accounted for, while preserving the generic `Omega(sqrt(r))` birthday exponent.

Specifically, we measure and formally certify three questions:
1. **Q1 (Panel 1 — `sect113r1` Native Step Throughput):** On `sect113r1` (`n = 113`, `f(z) = z^{113} + z^9 + 1`, `Tr(a) = 1`, `r = 0x0100000000000000d9ccec8a39e56f`), using exact zero-dependency `u128` (`[u64; 2]`) carry-less / word-sliced `F_{2^{113}}` arithmetic, what are the paired interleaved `ns/step` and `F_{2^{113}}` mul-equivalents across batch widths `W in {1, 16, 64}` for:
   - `affine_batched_add_rho` (`p_H = 0.00`, Montgomery-batched affine `(x, y)` addition baseline),
   - `zw_mixed_p25`, `zw_mixed_p50`, `zw_mixed_p75` (`p_H in {0.25, 0.50, 0.75}`, Zhang–Wang lazy-state `(x, y) <-> (x, lambda)` batched halving-plus-addition walk),
   - `ld_projective_add_rho` (Lopez–Dahab projective mixed addition, `0` inversions, `9M` for general `a`), and
   - `halving_only_degenerate_ctrl` (`p_H = 1.00`, pure `lambda`-coordinate halving ceiling: `1` field mul + half-trace `H` + linear `sqrt`, `0` inversions),
   with A/A self-comparison noise controls at every `W`?
2. **Q2 (Panel 2 — Toy-to-Medium DP-Replayed End-to-End ECDLP & Net `ns / useful_step` Discriminator):** Across `4` ordinary cofactor-2 binary curves (`n in {23, 29, 37, 43}`, `256` fresh uniform targets per `(n, p_H)` = `4,096` verified `[x]P == Q` solves, plus `256` pure-halving negative-control walks), how does `p_H in {0.0, 0.25, 0.50, 0.75}` affect `E[steps] / sqrt(r)`, fruitless-cycle abort rate, and OLS log-log scaling exponent `beta` under negation-map quotient `E / {±1}` and DP replay? Combining Panel 1 `ns/step` (`sect113r1`) and Panel 2 step-count inflation `rho_steps(p_H) = E[steps(p_H)] / E[steps(0.0)]`, does `net_ratio(p_H, W) = rho_ns(p_H, W) * rho_steps(p_H)` cross `< 0.95` (opening a constant-factor binary step-primitive engineering lead) or remain `>= 1.00` (closing binary point-halving rho steps as `closed_obstructed (cost_model)`)?
3. **Q3 (Panel 3 — Core Zero-Dependency Lean 4 Formalization):** Does zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only) formally prove the exact binary doubling-to-halving algebraic identity, the odd-`n` half-trace identity `H(u)^2 + H(u) = u + Tr(u)` and uniqueness of the subgroup halving root, bijectivity and `0`-collision property of pure halving (`p_H = 1.0`), and the `Omega(sqrt(r))` birthday floor for mixed halving-addition walks?

## 2. Exact Binary Point-Halving Mathematics & Lazy-State Batched Walk

On an ordinary binary elliptic curve `E / F_{2^n} : y^2 + xy = x^3 + a x^2 + b` (`n` odd, `Tr(a) = 1`, cofactor `h = 2`, prime subgroup `G = 2E(F_{2^n})` of odd order `r`):
- Every non-identity point `P = (x_P, y_P) in G` has `x_P != 0` and `Tr(x_P) = Tr(a) = 1`, and is uniquely represented in `lambda`-coordinates as `(x_P, lambda_P)` with `lambda_P = x_P + y_P / x_P` (`y_P = x_P * (x_P + lambda_P)`).
- Negation satisfies `-P = (x_P, x_P + y_P) = (x_P, lambda_P + 1)`, and halving commutes with negation: `[2^{-1}](-P) = -([2^{-1}]P)`.
- **Exact Doubling-to-Halving Identity:** For `Q = [2]P = (x_Q, lambda_Q)`:
  - `x_Q = lambda_P^2 + lambda_P + a`,
  - `lambda_Q = x_Q + x_P^2 / x_Q + lambda_P + 1`, hence `x_P^2 = x_Q * (x_Q + lambda_Q + lambda_P + 1)`.
- **Point Halving (`half(x_Q, lambda_Q) -> (x_P, lambda_P)`, `1` field mul, `0` inversions):**
  1. Compute `u = H(x_Q + a)` via precomputed `F_2`-linear byte/nibble half-trace table (`H(v) = sum_{i=0}^{(n-1)/2} v^{2^{2i}}`, satisfying `H(v)^2 + H(v) = v + Tr(v) = v` since `Tr(x_Q + a) = 1 + 1 = 0`).
  2. Compute `t = x_Q * (x_Q + lambda_Q + u + 1)` (`1` single `F_{2^n}` multiplication).
  3. Check `Tr(t)` (`1` bitmask parity — literally `t & 1` on `sect113r1`!): if `Tr(t) == 0`, flip `u <- u + 1` and `t <- t + x_Q` (guaranteeing the unique subgroup root `Tr(t) = Tr(x_P^2) = Tr(a) = 1` and excluding the 2-torsion coset `P + T` where `T = (0, sqrt(b))`).
  4. Recover `x_P = sqrt(t)` via exact linear deinterleave + `sqrt(z)` reduction (`0` inversions, `0` general field multiplications) and `lambda_P = u`.
- **Optimal Lazy-State `(x, y) <-> (x, lambda)` Batched Step Walk:**
  To avoid paying `2` inversions per affine `lambda`-addition, each lane holds a 1-bit representation tag (`AffineXY` vs `Lambda`):
  - **Partition:** `K = 1024` buckets via stateless `h(x) = splitmix64(x) & 1023` (depends only on `x`, invariant under negation!). Buckets `h < round(p_H * 1024)` perform **HALVE**; remaining buckets perform **ADD `R_h`** (canonicalizing `P -> P_canon = (x, min(y, x ^ y))` before adding `R_h`).
  - **Single-batch inversion invariant:** Every step requires at most `1` inversion per lane:
    - `Lambda` lane choosing HALVE (`prob p_H^2`): **`0` inversions**, `1M + H + sqrt`!
    - `AffineXY` lane choosing HALVE (`prob (1 - p_H) * p_H`): `1` batched inversion (`1 / x`) to form `lambda = x + y/x` (`1M`), then halving (`1M + H + sqrt`).
    - `Lambda` lane choosing ADD (`prob p_H * (1 - p_H)`): recover `y = x * (x + lambda)` (`1M`, `0` inv), canonicalize sign, then `1` batched inversion (`1 / (x + x_R)`) + `2M`.
    - `AffineXY` lane choosing ADD (`prob (1 - p_H)^2`): canonicalize sign, then `1` batched inversion (`1 / (x + x_R)`) + `2M`.
  - Thus expected inversions per step drop from `1.0` (`p_H = 0`) to `1 - p_H^2` (`0.9375, 0.75, 0.4375, 0.0` at `p_H = 0.25, 0.50, 0.75, 1.00`), and all active inversions across `W` lanes fit into **one single Montgomery batch inversion** using exact 9-multiplication Itoh–Tsujii inversion on `F_{2^{113}}`!

## 3. Panel 1 — `sect113r1` (`n = 113`) Native Step Throughput

- **Correctness certification:** Verify `100.0%` exact `[2](half(P)) == P` AND `half(P) == [(r + 1) / 2]P` across `10,000` random subgroup points on `sect113r1`, plus `100.0%` exact state-by-state agreement between the lazy-state `(x, y) <-> (x, lambda)` mixed stepper and a canonical affine `(x, y)` reference stepper across `10,000` mixed steps (`p_H = 0.50`).
- **Primitive micro-benchmark (`200,000` iterations, anti-DCE sink):** Measure `ns/op` for `F_{2^{113}}` `mul`, `sqr`, `inv` (Itoh–Tsujii 9M), `half_trace`, `sqrt`, and `trace` so every walk arm is reported in both wall `ns/step` and empirical + algebraic `F_{2^{113}}` mul-equivalents.
- **Paired interleaved A/B + A/A benchmark:** Across `W in {1, 16, 64}`, run `16` interleaved rounds (`4,096` lane-steps per arm per round, randomized round permutation or cyclic shift across rounds to cancel host drift) over all `6` arms (`affine_batched_add_rho`, `zw_mixed_p25`, `zw_mixed_p50`, `zw_mixed_p75`, `ld_projective_add_rho`, `halving_only_degenerate_ctrl`), plus an explicit **A/A control** (`affine_batched_add_rho` copy A vs copy B) at each `W` reporting A/A ratio and IQR noise floor. Note that `ld_projective_add_rho` measures pure `0`-inversion Lopez–Dahab mixed addition (`9M + 5S`, with a stateless hash of `X` for step indexing as an arithmetic-cost reference, since real DP rho requires affine `x = X / Z`).

## 4. Panel 2 — Toy-to-Medium DP-Replayed End-to-End ECDLP (`n in {23, 29, 37, 43}`)

- **Frozen ordinary cofactor-2 binary curve ladder (`4` rungs, `Tr(a) = 1`, prime order `r`, `j != 0, 1`):**
  - `n = 23`: `f(z) = z^{23} + z^5 + 1`, `r = 4,192,493` (`22b`), `d = 4` (`L_DP = 16`, cap `256`, `W = 4`).
  - `n = 29`: `f(z) = z^{29} + z^2 + 1`, `r = 268,416,767` (`28b`), `d = 6` (`L_DP = 64`, cap `1,024`, `W = 8`).
  - `n = 37`: `f(z) = z^{37} + z^6 + z^4 + z + 1`, `r = 68,719,698,001` (`37b`), `d = 8` (`L_DP = 256`, cap `4,096`, `W = 16`).
  - `n = 43`: `f(z) = z^{43} + z^6 + z^4 + z^3 + 1`, `r = 4,398,046,219,613` (`42b`), `d = 9` (`L_DP = 512`, cap `8,192`, `W = 32`).
- **End-to-end DP-replayed solve protocol (`4,096` total verified solves):**
  - For each `(n, p_H)` with `p_H in {0.0, 0.25, 0.50, 0.75}`, solve `256` independent uniform random targets `Q = [x]P` (`x in [1, r - 1]`) under the negation-map quotient `E / {±1}`.
  - Every distinguished point stores `(x_dp, start_a, start_b, start_len, end_a, end_b, end_y_canon)`. Upon any DP collision between two distinct walks, **independently replay BOTH chains** from their recorded starting points `(start_a, start_b)` using the stateless walk function, verify exact DP endpoint match, solve `(end_a1 ± end_a2) + (end_b1 ± end_b2) x ≡ 0 (mod r)` (skipping Robin Hood / trivial same-log collisions and continuing), and independently verify `[x_rec]P == Q`!
  - Count every step faithfully (including steps wasted on capped fruitless cycles and trivial collisions); report mean `E[steps] / sqrt(r)`, standard error, fruitless-cycle abort rate, DP replay exactness rate (`100.0%` required), and OLS log-log scaling exponent `beta` of `log2(E[steps])` vs `log2(r)` across `n in {23, 29, 37, 43}` for each `p_H`.
- **Negative control (`halving_only_degenerate_ctrl`, `p_H = 1.00`):** Across all `4` curves, run `64` distinct starting points for `{8192, 16384, 32768, 65536}` pure-halving steps each, asserting **`0` non-trivial collisions** and **`0` solves** (empirical counterpart to Lean 4 bijectivity).

## 5. Pre-registered Discriminator & Falsifier

1. **Net `ns / useful_step` discriminator (`LEAD-RHO-cheaper-step-primitives`):**
   Using the `n = 43` asymptotic step-count ratio `rho_steps(p_H) = E[steps(p_H)] / E[steps(0.0)]` (cross-checked against the 4-rung geometric mean) and `sect113r1` `ns/step` ratio `rho_ns(p_H, W) = ns(p_H, W) / ns(affine_batched_add, W)`:
   `net_ratio(p_H, W) = rho_ns(p_H, W) * rho_steps(p_H)`.
   - **Production batched verdict (`W = 64`, primary rho regime):**
     - `min_{p_H in {0.25, 0.50, 0.75}} net_ratio(p_H, W = 64) < 0.95` -> **`OPEN_BINARY_STEP_PRIMITIVE_LEAD`** (constant-factor binary step-primitive engineering win; `0` change to `Omega(sqrt(r))` exponent).
     - `min_{p_H in {0.25, 0.50, 0.75}} net_ratio(p_H, W = 64) >= 1.00` -> **`CLOSED_OBSTRUCTED_COST_MODEL`** (binary point-halving rho steps fail to beat batched affine binary addition).
     - `0.95 <= min net_ratio(p_H, W = 64) < 1.00` -> **`MARGINAL_INCONCLUSIVE`** (below 5% discrimination gate).
   - Unbatched (`W = 1`) and medium-batch (`W = 16`) `net_ratio(p_H, W)` are reported in full to expose the exact inversion-amortization crossover!
2. **Pre-registered Falsifier (`FALSIFIER-EXPONENT-OR-CONTROL-BREACH`):**
   Triggers (`falsifier_triggered = true`) if ANY of:
   - Any of the `10,000` `sect113r1` halving checks or `10,000` mixed-walk parity checks fails;
   - Any of the `4,096` Panel 2 ECDLP solves fails DP replay or `[x]P == Q`;
   - Pure halving (`p_H = 1.00`) produces `> 0` non-trivial collisions;
   - Any Panel 2 OLS scaling exponent `beta` falls outside `[0.46, 0.54]` (sub-`sqrt(r)` exponent claim);
   - Any Panel 1 A/A control deviates from `1.00` by `> 10%` (`|ratio_AA - 1.0| > 0.10`).

## 6. Core Zero-Dependency Lean 4 Formalization (`lean/BinHalvingRhoStep.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only) proving:
1. Exact characteristic-2 field & binary doubling-to-halving algebraic identities (`lam(-P) = lam(P) + 1`, `x(2P) = lam^2 + lam + a`, `x^2 = x(2P) * (x(2P) + lam + lam(2P) + 1)`, branch shift by `x(2P)`, and halving-negation commutation).
2. Exact odd-`n` Frobenius / trace / half-trace identities (`H(u)^2 + H(u) = u + Tr(u)`, Artin–Schreier root existence and uniqueness up to `+ 1`, and unique `Tr(t) = 1` subgroup root selection when `Tr(x_Q) = 1`).
3. Exact bijectivity of `[2^{-1}]` on odd-order `Z / r Z`, strictly `0` distinct-pair collisions and `0`-tail orbits for pure halving (`p_H = 1.0`), and the `Omega(sqrt(r))` birthday lower bound (plain and negation quotient) proving step primitives only scale the constant factor.
