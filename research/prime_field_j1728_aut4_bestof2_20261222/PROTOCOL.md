# Protocol: `J1728-AUT4-BESTOF2-20261222`

**Status:** FROZEN (Commit 1). Do not edit after Commit 1.
**Companions:** `j = 0` GLV-6 series (PR `#3171`, PR `#3358`, PR `#3362`, PR `#3364`).
**Scope:** Constant-factor Pollard-rho engineering on synthetic toy prime-field `j = 1728` curves (`y^2 = x^3 + ax`, `p ≡ 1 mod 4`, cofactor `h = 2`, prime subgroup order `n`). Asymptotic complexity remains `O(sqrt(n))` (`0.50` exponent). Zero `PCC-*` IDs are minted; all empirical figures carry `[pcc:unverified]`.

## 1. Research Question

On `j = 0` curves (`p ≡ 1 mod 3`, 6-element automorphism group `μ_6`), the companion series established that `glv6_only` reaches `0.5732 * sqrt(n)` steps (`0.4837x` plain rho) and `glv6_bestof2_fused_1mul` stacks cleanly (`0.9149x` steps, `0.5157 * sqrt(n)` at 26b; `k = 3` reaches `0.4558 * sqrt(n)`) `[pcc:unverified]`.

On `j = 1728` curves (`y^2 = x^3 + ax`, `p ≡ 1 mod 4`, 4-element automorphism group `μ_4 = {±1, ±i}` acting as `(x, y) -> (-x, ±i y)` with `i^2 ≡ -1 mod p`), **abscissa canonicalization is literally `cx = min(x, p - x)` — ZERO field multiplications!** Unlike `j = 0` (which requires 1 field multiplication for `omega * x`), `best_of_k` candidate scoring on `j = 1728` requires **zero field multiplications per candidate**, and only the winning candidate requires at most 1 multiplication (`i * y mod p`, average `0.5` mul/step) to determine the `±lambda` multiplier for exact scalar tracking.

Does `aut4_bestof2_canon` or `aut4_bestof3_canon` beat `aut4_only` in **both** steps and wall-clock `ns/solve` on synthetic `u64` toy curves at `{22, 24}` bits?

## 2. Frozen Curves (`j = 1728`, `y^2 = x^3 + ax`, `p ≡ 1 mod 4`, `#E = 2n`, prime `n`)

| Bits | `p` | `a` | `h` | `n` | `G = (x, y)` | `i` (`i^2 ≡ -1 mod p`) | `lambda` (`lambda^2 ≡ -1 mod n`, `psi(G)=[lambda]G`) |
| ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 20 | 1572997 | 6 | 2 | 786613 | `(1197623, 680031)` | 317370 | 492499 |
| 22 | 6291653 | 3 | 2 | 3145589 | `(4718740, 3932284)` | 1559685 | 743251 |
| 24 | 25165913 | 3 | 2 | 12577949 | `(18874435, 3145740)` | 6527660 | 10646165 |

Every curve satisfies:
- `p` prime, `p ≡ 1 (mod 4)`,
- `n` prime, `#E(F_p) = 2n`,
- `G` has exact prime order `n` (`[n]G = O`, `G != O`),
- `psi(x, y) = (-x mod p, i * y mod p)` satisfies `psi(G) = [lambda]G`.

## 3. Four Arms (all `W = 16` Montgomery-batched walks, `R = 32` step table, `dp_bits = 5`)

1. `rho_plain_no_aut`: Baseline `W = 16` affine `r`-adding DP rho with **no** automorphism reduction (`P` stored directly, `(a, b)` updated directly), non-backtracking guard, and stateless cycle escape.
2. `aut4_only`: `W = 16` affine `r`-adding DP rho with 4-way `μ_4` orbit canonicalization: `cx = min(x, p - x)` (0 muls); if `x <= p - x` then `m = ±1` based on `y <= p - y` (0 muls), else `y' = i * y mod p` (1 mul) and `m = ±lambda` based on `y' <= p - y'`. Stateless cycle escape.
3. `aut4_bestof2_canon`: `best_of_2` evaluating `{P + S_0, P - S_0}` via shared `inv_dx` and pre-negated `s.neg_y`, **0-mul** canonical abscissa scoring `mix_x(min(x_±, p - x_±))`, non-DP-first + non-backtracking winner selection, and winner-only `μ_4` `y`-sign canonicalization (`0.5` mul/step expected).
4. `aut4_bestof3_canon`: `best_of_3` evaluating `{P + S_0, P - S_0, P + S_1}` (`S_1 = steps_table[(s_idx + 1) & (R - 1)]`) with both `dx_0 = S_0.x - P.x` and `dx_1 = S_1.x - P.x` fused into a **single** Montgomery batch inversion (`1` inv per `W`-lane batch), **0-mul** canonical abscissa scoring on all 3 candidates, non-DP-first + non-backtracking winner selection, and winner-only `μ_4` `y`-sign canonicalization.

## 4. Walk Parameters & Accounting

- Batch width: `W = 16` concurrent walks with fused Montgomery batch inversion (`1` inv per batch of active lanes).
- Step table size: `R = 32` precomputed random linear combinations `S_j = [alpha_j]G + [beta_j]Q` with precomputed `neg_y = p - y`.
- Distinguished point rule: `(mix_x(x) & ((1 << 5) - 1)) == 0` (`dp_bits = 5`, expected segment length `32` steps).
- Short-cycle safeguard (safe stateless cycle escape): `max_steps_per_walk = 20 * 32 = 640`. Exceeding it forces a fresh random respawn and increments `restarts`. Self-collisions `(a_1, b_1) == (a_2, b_2) mod n` also increment `restarts`.
- Charged field operations (`F_p`):
  - `muls`, `sqrs`, `invs` counted exactly inside every step, canonicalization, and batch inversion.
  - `FPM = muls + sqrs`, `ops10 = FPM + 10 * invs`, `ops30 = FPM + 30 * invs`.
  - `steps/sqrt(n)` = total steps divided by `sqrt(n)`.
  - Wall-clock `ns/solve` = monotonic `Instant::now()` elapsed nanoseconds divided by `n_solves` (measured end-to-end across the full `solve_instance`). Pure walk-loop `walk_ns` is also recorded diagnostically.
- Exactness gate: every single recovered scalar `x_hat` is verified with `[x_hat]G == Q` (`100%` required).

## 5. Evaluation Protocol & Pre-Registered Falsifier

- Streams: blind Stream A (`n = 200` solves per `(bits, arm)` cell) and independent Stream A' (`n = 200` solves per `(bits, arm)` cell), totaling `2 * 3 * 4 * 200 = 4,800` blind solves.
- Within each stream and bit size, all 4 arms solve the **exact same** 200 secret targets `Q_i = [x_i]G` (`1 <= x_i < n`).
- Bootstrap: `10,000` paired resamples for `95%` confidence intervals on ratios.
- **Explicit Numeric Falsifier (PASS / ACCEPT criterion on pooled `{22, 24}`-bit solves, Stream A + A' combined, `n = 800` paired solves/arm):**
  `aut4_bestof2_canon` OR `aut4_bestof3_canon` passes iff ALL of the following hold for that arm:
  1. `steps(arm) / steps(aut4_only) < 0.94` with upper 95% CI `< 1.00`,
  2. `ns_per_solve(arm) / ns_per_solve(aut4_only) < 0.97` with upper 95% CI `< 1.00`,
  3. Near-zero restarts: mean `restarts < 1.0` per solve on every `(bits, arm)` cell,
  4. Exact recovery: `4,800 / 4,800` (`100.0%`) `[x_hat]G == Q`.
- **No-claim boundary:** Constant-factor only on toy `20..24`-bit prime-order subgroups of `j = 1728` curves; zero asymptotic exponent claim, zero production-curve claim.
