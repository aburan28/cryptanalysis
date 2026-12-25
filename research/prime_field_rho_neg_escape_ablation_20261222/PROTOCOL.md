# Protocol: Prime-Field Pollard Rho Negation-Map Cycle-Escape Ablation (`RHO-NEG-ESCAPE-ABLATION-20261222`)

- **Study ID:** `RHO-NEG-ESCAPE-ABLATION-20261222`
- **Branch:** `research/prime-rho-neg-escape-ablation-20261222`
- **Standing:** Public synthetic generic ordinary prime-order curves (`j != 0, 1728`, `20, 22, 24` bits). Every empirical count, ratio, exponent, or finding carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.
- **Context:** Earlier PRs hit negation-map 2-cycle traps (`#3228`) and DP-first `best_of_2` cycle traps (`#3351`). This study isolates and ablates four cycle-free Pollard rho variants with exact `[x]G == Q` verification on every solve.

## 1. Research Question

On generic ordinary `j != 0, 1728` prime-order elliptic curves over prime fields `F_p` (`20, 22, 24` bits, `W = 16` parallel DP walkers), how do three negation-map cycle-escape strategies compare to a plain non-negated `r = 16` adding walk and to each other in:
1. Total group steps normalized by `sqrt(n)` (`steps / sqrt(n)`),
2. Fruitless-cycle restarts (`restarts`) and escape events (`escapes`),
3. Extrapolated 30-bit operation count (`ops30 = mean_steps * sqrt(2^30 / n)`),
4. Wall-clock solve latency (`ns/solve`) with 95% bootstrap CIs?

## 2. Experimental Matrix

- **Curves:** One deterministically generated generic ordinary prime-order curve `E: y^2 = x^3 + a x + b (mod p)` per bit size `bits in {20, 22, 24}`:
  - `n = #E(F_p)` is prime (`2^(bits-1) < n < 2^bits`),
  - `n != p` (non-anomalous),
  - `4 a^3 + 27 b^2 != 0 (mod p)` (nonsingular),
  - `j(E) = 1728 * 4 a^3 / (4 a^3 + 27 b^2) not in {0, 1728}` (ordinary generic).
- **Streams:** Blind `Stream A` and independent `Stream A'`, each with `n_solves = 200` random nonzero secret scalars `x in [1, n - 1]` per `(bits, arm)` cell (`400` pooled solves per `(bits, arm)` cell; `4,800` total solves across all 4 arms × 3 bit sizes × 2 streams).
- **Parallelism & Distinguished Points:** `W = 16` parallel walkers per solve, advancing synchronously in rounds using affine Montgomery batch inversion (`1` inversion per round across active walkers). Distinguishing mask bits:
  - `20` bits: `d_bits = 4` (expected `16` steps/DP),
  - `22` bits: `d_bits = 5` (expected `32` steps/DP),
  - `24` bits: `d_bits = 6` (expected `64` steps/DP).
- **Fruitless-cycle guard:** If a single walker exceeds `20 * 2^d_bits` consecutive steps without hitting a distinguished point, it performs a deterministic restart (new `(a, b)` offset) and increments `restarts`. Hard solve cap: `100 * ceil(sqrt(n))` total steps (any hit counts as a hang).

## 3. Arms (4 Cycle-Free Rho Variants)

All arms use the same underlying `F_p` arithmetic, curve tables, `W = 16` batch-inversion engine, DP table, and exact `[x]G == Q` verifier.

1. **`rho_plain_no_neg`** (baseline): `r = 16` adding walk (`j = x mod 16`, `R_{i+1} = R_i + T_j`), **no** negation map.
2. **`rho_neg_doubling_escape`**: negation-map canonicalization (`y > p/2 => (R, a, b) -> (-R, -a, -b)`), `r = 16` adding walk (`j = x mod 16`), with **stateless doubling escape** whenever a step would hit `P -> -P` (i.e. `R + T_j = -R` or `O`) or produce a 2-cycle (`x(next) == x(prev)`): replace that transition with `R <- 2R, a <- 2a, b <- 2b` (canonicalized).
3. **`rho_neg_tag_perturb`**: negation-map canonicalization, `r = 16` adding walk with stateless `x`-coordinate-derived tag branch selection (`j = mix64(x) mod 16`). On a 2-cycle (`P -> -P` or `x(next) == x(prev)` or `O`), apply a stateless `x`-derived secondary branch perturbation `j2 = (j + 1 + (mix64(x ^ TAG2) mod 15)) mod 16` (falling back to doubling only if `T_{j2}` also hits `O` or a 2-cycle).
4. **`rho_neg_r32_doubling`**: same negation-map canonicalization and stateless doubling escape as `rho_neg_doubling_escape`, with a larger step table **`r = 32`** (`j = x mod 32`).

## 4. Verification & Controls

- **100% exact verification:** Every solve verifies `[x_recovered]G == Q` over `E(F_p)` AND matches the planted secret `x_secret` (blind to the solver).
- **0 hangs:** Hard cap `100 * ceil(sqrt(n))` total steps must never trigger (`hangs == 0`).
- **A/A independence:** `Stream A` and `Stream A'` use disjoint deterministic PRNG seeds from `SEEDS.json`.
- **Bootstrap CIs:** 95% confidence intervals computed via `2,000` nonparametric bootstrap resamples of paired solve ratios (deterministic seed from `SEEDS.json`).

## 5. Frozen Falsifier

The negation-map ablation falsifies the claimed speedup if **any** negation-map variant:
- fails to clear **`< 0.78x` pooled `steps`** vs `rho_plain_no_neg` at `22–24` bits, **OR**
- (for an alternative escape variant vs `rho_neg_doubling_escape`) fails to clear **`< 0.96x` pooled wall-clock `ns/solve`** at `22–24` bits with upper 95% CI **`< 0.99`**,
- while maintaining **`0` hangs** and **`100%` `[x]G == Q`**.

(Every variant is reported with both ratio vs `rho_plain_no_neg` and ratio vs `rho_neg_doubling_escape`, plus 95% bootstrap CIs.)

## 6. Lean 4 Obligation

`lean/RhoNegEscape.lean` (core Lean 4, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. Negation-orbit equivalence: away from 2-torsion (`P != -P`), `{P, -P}` has size exactly 2 (distinct involution orbit).
2. `1/sqrt(2)` birthday speedup: collapsing the state space from `N` to `N/2` implies the squared step count halves (`2 * s_neg^2 = s_plain^2`), and exact integer bounds certifying the `1/sqrt(2) < 0.71` factor.
3. 2-cycle escape termination: a stateless doubling escape strictly breaks any 2-cycle trap `P -> -P` in finite state transitions (bounded fruitless-cycle escape lemma).
