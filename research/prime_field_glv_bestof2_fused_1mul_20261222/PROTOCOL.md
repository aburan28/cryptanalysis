# Protocol: `GLV-BESTOF2-FUSED-1MUL-20261222`

**Status:** FROZEN (Commit 1). Do not edit after Commit 1.
**Predecessors:** PR `#3358` (`GLV-BESTOF2-STACK-20261222`), PR `#3362` (`GLV-BESTOF2-LOWCOST-20261222`).
**Scope:** Constant-factor Pollard-rho engineering on synthetic toy prime-field `j = 0` curves (`y^2 = x^3 + b`, `p ≡ 1 mod 3`, prime order `n`). Asymptotic complexity remains `O(sqrt(n))` (`0.50` exponent). Zero `PCC-*` IDs are minted; all empirical figures carry `[pcc:unverified]`.

## 1. Research Question

PR `#3358` and PR `#3362` established two exact complementary facts on `j = 0` prime-order curves (`W = 16`, `22–24` bits, `0.0000–0.0350` restarts) `[pcc:unverified]`:
1. **Canonical-orbit scoring (`mix_x(cx_±)`)** in `glv6_bestof2_full` preserves the full `0.9157x` `[0.8766, 0.9570]` step reduction on top of `glv6_only` (reaching `0.5567 * sqrt(n)` steps at 24b) `[pcc:unverified]`.
2. **The 1-mul `omega^2 * x = -(x + omega * x) mod p` identity** plus fused Montgomery batching cut `ops30` by `14.1%` vs `full` (`1.0906x` vs `1.2692x` of `glv6_only`), but PR `#3362` scored raw uncanonicalized `x_±` and lost the `~8.4%` step win `[pcc:unverified]`.

Does combining **exact canonical-orbit scoring (`mix_x(cx_±)`)** with the **1-mul `omega^2 * x = -(x + omega * x) mod p` identity**, winner reuse, and fused Montgomery batching (`glv6_bestof2_fused_1mul`) retain the full step win AND break `< 0.97x` wall-clock `ns/solve` vs `glv6_only` at the top two bit-lengths (`{24, 26}` bits)? As a secondary exploratory check, does extending to `best_of_3` (`glv6_bestof2_fused_1mul_k3`) push steps below `0.52 * sqrt(n)` or hurt wall-clock?

## 2. Frozen Curves (`j = 0`, `y^2 = x^3 + b`, `p ≡ 1 mod 3`, prime `n`)

| Bits | `p` | `b` | `n` | `G = (x, y)` | `omega` (`omega^2+omega+1 ≡ 0 mod p`) | `lambda` (`lambda^2+lambda+1 ≡ 0 mod n`, `psi(G)=[lambda]G`) |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 20 | 786547 | 3 | 787519 | `(1, 786545)` | 400157 | 665302 |
| 22 | 3145903 | 3 | 3144469 | `(1, 2)` | 545872 | 2615634 |
| 24 | 12583003 | 2 | 12586051 | `(2, 9597535)` | 2894873 | 2943210 |
| 26 | 50331793 | 17 | 50331571 | `(1, 22673031)` | 11736506 | 35983601 |

## 3. Four Arms (all `W = 16` Montgomery-batched walks, `R = 32` step table, `dp_bits = 5`)

1. `glv6_only`: Baseline `W = 16` affine `r`-adding DP rho with 6-way `±[1, omega, omega^2]` GLV orbit canonicalization using the **1-mul identity** `omega^2 * x = -(x + omega * x) mod p`, pre-negated step-table `y` omitted (not needed), and stateless cycle escape.
2. `glv6_bestof2_full`: Reference arm from PR `#3358` / PR `#3362` — dual GLV-6 canonicalization with **2-mul canonicalization** on both candidate branches (`x_+`, `x_-`), non-DP-first `mix_x(cx_±)` selection, and non-backtracking + stateless doubling escape.
3. `glv6_bestof2_fused_1mul`: **New arm** — computes `x_+`, `x_-` via shared `inv_dx` and pre-negated `s.neg_y`, applies exact **1-mul GLV-6 canonicalization** `cx_± = min(x_±, omega * x_±, -(x_± + omega * x_±))` (1 mul/candidate), selects the non-backtracking winner with minimum `mix_x(cx_±)`, and **reuses** the already-computed `(cx, xi)` for the winner (zero extra canonicalization muls) with fused Montgomery batch inversion across `W = 16` lanes.
4. `glv6_bestof2_fused_1mul_k3`: Secondary check — `best_of_3` evaluating `{P + S_0, P - S_0, P + S_1}` (`S_1 = steps_table[(s_idx + 1) & (R - 1)]`) with both `dx_0 = S_0.x - P.x` and `dx_1 = S_1.x - P.x` fused into a **single** Montgomery batch inversion (`1` inv per `W`-lane batch), exact 1-mul canonical-orbit scoring on all 3 candidates, and winner reuse.

## 4. Walk Parameters & Accounting

- Batch width: `W = 16` concurrent walks with fused Montgomery batch inversion (`1` inv per batch of active lanes).
- Step table size: `R = 32` precomputed random linear combinations `S_j = [alpha_j]G + [beta_j]Q` with precomputed `neg_y = p - y`.
- Distinguished point rule: `(mix_x(x) & ((1 << 5) - 1)) == 0` (`dp_bits = 5`, expected segment length `32` steps).
- Short-cycle safeguard: `max_steps_per_walk = 20 * 32 = 640`. Exceeding it forces a fresh random respawn and increments `restarts`. Self-collisions `(a_1, b_1) == (a_2, b_2) mod n` also increment `restarts`.
- Charged field operations (`F_p`):
  - `muls`, `sqrs`, `invs` counted exactly inside every step, canonicalization, and batch inversion.
  - `FPM = muls + sqrs`, `ops10 = FPM + 10 * invs`, `ops30 = FPM + 30 * invs`.
  - `steps/sqrt(n)` = total steps divided by `sqrt(n)`.
  - Wall-clock `ns/solve` = monotonic `Instant::now()` elapsed nanoseconds divided by `n_solves` (measured end-to-end across the full `solve_instance`, matching PR `#3362`). Pure walk-loop `walk_ns` is also recorded as a diagnostic field.
- Exactness gate: every single recovered scalar `x_hat` is verified with `[x_hat]G == Q` (`100%` required).

## 5. Evaluation Protocol & Pre-Registered Falsifier

- Streams: blind Stream A (`n = 200` solves per `(bits, arm)` cell) and independent Stream A' (`n = 200` solves per `(bits, arm)` cell), totaling `2 * 4 * 4 * 200 = 6,400` blind solves.
- Within each stream and bit size, all 4 arms solve the **exact same** 200 secret targets `Q_i = [x_i]G` (`1 <= x_i < n`).
- Bootstrap: `10,000` paired resamples for `95%` confidence intervals on ratios.
- **Explicit Numeric Falsifier (PASS / ACCEPT criterion on pooled `{24, 26}`-bit solves, Stream A + A' combined, `n = 800` paired solves/arm):**
  `glv6_bestof2_fused_1mul` passes iff ALL of the following hold:
  1. `steps(fused_1mul) / steps(glv6_only) < 0.94` with upper 95% CI `< 0.98`,
  2. `ns_per_solve(fused_1mul) / ns_per_solve(glv6_only) < 0.97` with upper 95% CI `< 1.00`,
  3. Near-zero restarts: mean `restarts < 1.0` per solve on every `(bits, arm)` cell,
  4. Exact recovery: `6,400 / 6,400` (`100.0%`) `[x_hat]G == Q`.
- **No-claim boundary:** Constant-factor only on toy `20..26`-bit prime-order `j = 0` curves; zero asymptotic exponent claim, zero production-curve claim.
