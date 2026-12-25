# Protocol: `GLV-BESTOF2-LOWCOST-20261222`

**Status:** FROZEN (Commit 1). Do not edit after Commit 1.
**Predecessor:** PR `#3358` (`GLV-BESTOF2-STACK-20261222`).
**Scope:** Constant-factor Pollard-rho engineering on synthetic toy prime-field `j = 0` curves (`y^2 = x^3 + b`, `p ≡ 1 mod 3`, prime order `n`). Asymptotic complexity remains `O(sqrt(n))` (`0.50` exponent). Zero `PCC-*` IDs are minted; all empirical figures carry `[pcc:unverified]`.

## 1. Research Question

PR `#3358` (`GLV-BESTOF2-STACK-20261222`) demonstrated that `j = 0` 6-way GLV orbit canonicalization and non-DP-first `best_of_2_shared_pm` lookahead stack nearly multiplicatively in steps (`glv6_bestof2 / glv6_only = 0.9175x`, 95% CI `[0.8796, 0.9572]`, `stack_ratio = 0.9667`, `0.0000` restarts at `20–22` bits) `[pcc:unverified]`. However, wall-clock was flat (`0.9942x`, 95% CI `[0.9733, 1.0149]`) `[pcc:unverified]` because exact dual GLV canonicalization evaluated `omega * x` and `omega^2 * x` on both candidate branches (`+4` extra muls/step for canonicalization alone).

Can **low-cost `best_of_2` canonicalization** — selecting the branch on raw `x`-coordinates and canonicalizing only the winner, and further eliminating one mul per GLV-6 canonicalization via the exact algebraic identity `omega^2 * x = -(x + omega * x) mod p` with fused Montgomery batching — break `< 0.96x` wall-clock `ns/solve` relative to `glv6_only` at `22–24` bits?

## 2. Frozen Curves (`j = 0`, `y^2 = x^3 + b`, `p ≡ 1 mod 3`, prime `n`)

| Bits | `p` | `b` | `n` | `G = (x, y)` | `omega` (`omega^2+omega+1 ≡ 0 mod p`) | `lambda` (`lambda^2+lambda+1 ≡ 0 mod n`, `psi(G)=[lambda]G`) |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 20 | 786547 | 3 | 787519 | `(1, 786545)` | 400157 | 665302 |
| 22 | 3145903 | 3 | 3144469 | `(1, 2)` | 545872 | 2615634 |
| 24 | 12583003 | 2 | 12586051 | `(2, 9597535)` | 2894873 | 2943210 |

## 3. Four Arms (all `W = 16` Montgomery-batched walks, `R = 32` step table, `dp_bits = 5`)

1. `glv6_only`: Baseline `W = 16` affine `r`-adding DP rho with 6-way `±[1, omega, omega^2]` GLV orbit canonicalization and stateless cycle escape.
2. `glv6_bestof2_full`: Exact dual GLV-6 canonicalization from PR `#3358`, computing `x_+` and `x_-` via shared inversion, GLV-canonicalizing **both** candidate `x`-coordinates (`2` muls each), non-DP-first hash-min selection on canonical `x`, and non-backtracking + stateless doubling escape.
3. `glv6_bestof2_cheap_x`: Low-cost `x`-coordinate-only branch selector that scores raw `x_+` and `x_-` via `mix_x(x_+) <= mix_x(x_-)` with **zero** `omega * x` muls on the losing branch, canonicalizes only the chosen winner (falling back to the other candidate only if the winner backtracks, or stateless doubling if both backtrack), keeping shared Montgomery batch inversion across active lanes.
4. `glv6_bestof2_shared_batch`: Low-cost `best_of_2` combining the cheap-`x` single-winner selector, the **1-mul GLV-6 identity** `omega^2 * x = -(x + omega * x) mod p` (saving `1` mul per canonicalization), pre-negated step-table `y` coordinates (`neg_y = p - y`), and fused Montgomery batch inversion across `W = 16` walkers (fast-path single pass when `dx != 0`).

## 4. Walk Parameters & Accounting

- Batch width: `W = 16` concurrent walks with shared Montgomery batch inversion (`1` inv per batch of active lanes).
- Step table size: `R = 32` precomputed random linear combinations `S_j = [alpha_j]G + [beta_j]Q`.
- Distinguished point rule: `(mix_x(x) & ((1 << 5) - 1)) == 0` (`dp_bits = 5`, expected segment length `32` steps).
- Short-cycle safeguard: `max_steps_per_walk = 20 * 32 = 640`. Exceeding it forces a fresh random respawn and increments `restarts`. Self-collisions `(a_1, b_1) == (a_2, b_2) mod n` also increment `restarts`.
- Charged field operations (`F_p`):
  - `muls`, `sqrs`, `invs` counted exactly inside every step, canonicalization, and batch inversion.
  - `FPM = muls + sqrs`.
  - `ops10 = FPM + 10 * invs`.
  - `ops30 = FPM + 30 * invs`.
  - `steps/sqrt(n)` = total steps divided by `sqrt(n)`.
  - Wall-clock `ns/solve` = monotonic `Instant::now()` elapsed nanoseconds divided by `n_solves`.
- Exactness gate: every single recovered scalar `x_hat` is verified with `[x_hat]G == Q` (`100%` required).

## 5. Evaluation Protocol & Pre-Registered Falsifier

- Streams: blind Stream A (`n = 200` solves per `(bits, arm)` cell) and independent Stream A' (`n = 200` solves per `(bits, arm)` cell), totaling `2 * 3 * 4 * 200 = 4,800` blind solves.
- Within each stream and bit size, all 4 arms solve the **exact same** 200 secret targets `Q_i = [x_i]G` (`1 <= x_i < n`).
- Bootstrap: `10,000` paired resamples for `95%` confidence intervals on ratios.
- **Explicit Numeric Falsifier (PASS / ACCEPT criterion):**
  Low-cost `best_of_2` succeeds iff **either** `glv6_bestof2_cheap_x` **or** `glv6_bestof2_shared_batch` satisfies ALL of the following on pooled `{22, 24}`-bit solves (Stream A + A' combined, `n = 800` paired solves per arm):
  1. `ns_per_solve(arm) / ns_per_solve(glv6_only) < 0.96` with upper 95% CI `< 0.99`,
  2. Near-zero restarts: mean `restarts < 1.0` per solve on every `(bits, arm)` cell,
  3. Exact recovery: `4,800 / 4,800` (`100.0%`) `[x_hat]G == Q`.
- **Crossover model:** Per-step mul-budget crossover inequality `step_ratio * (1 + overhead) < 1` formalized in Lean 4 (`lean/GlvBestOf2Lowcost.lean`).
- **No-claim boundary:** Constant-factor only on toy `20..24`-bit prime-order `j = 0` curves; zero asymptotic exponent claim, zero production-curve claim.
