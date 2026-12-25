# Protocol: `GLV-BESTOF2-STACK-20261222`

**Status:** FROZEN (Commit 1). Do not edit after Commit 1.
**Scope:** Constant-factor Pollard-rho engineering on synthetic toy prime-field `j = 0` curves (`y^2 = x^3 + b`, `p ≡ 1 mod 3`, prime order `n`). Asymptotic complexity remains `O(sqrt(n))` (`0.50` exponent). Zero `PCC-*` IDs are minted; all empirical figures carry `[pcc:unverified]`.

## 1. Research Question

Do the two previously observed constant-factor Pollard-rho reductions —
1. `j = 0` 6-way GLV automorphism orbit canonicalization (`±[1, ω, ω^2]`, stateless cycle escape), and
2. `best_of_2_shared_pm` shared-inversion `(P + S_j, P - S_j)` in-degree lookahead (hash-min selector **without** DP-first bias, plus non-backtracking stateless cycle escape) —

stack **multiplicatively** without hitting the short-cycle restart trap observed for DP-first `best_of_2_shared_pm`?

## 2. Frozen Curves (`j = 0`, `y^2 = x^3 + b`, `p ≡ 1 mod 3`, prime `n`)

| Bits | `p` | `b` | `n` | `G = (x, y)` | `ω` (`ω^2+ω+1 ≡ 0 mod p`) | `λ` (`λ^2+λ+1 ≡ 0 mod n`, `ψ(G)=[λ]G`) |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 16 | 49279 | 3 | 49033 | `(1, 2)` | 43494 | 9207 |
| 18 | 196771 | 2 | 197569 | `(3, 185102)` | 51599 | 111518 |
| 20 | 786547 | 3 | 787519 | `(1, 786545)` | 400157 | 665302 |
| 22 | 3145903 | 3 | 3144469 | `(1, 2)` | 545872 | 2615634 |

## 3. Five Arms (all `W = 16` Montgomery-batched walks, `R = 32` step table, `dp_bits = 5`)

1. `rho_plain_no_aut`: `W = 16` affine `r`-adding DP rho, no negation, no GLV, no `best_of_2`.
2. `rho_neg_only`: `W = 16` affine `r`-adding DP rho with negation canonicalization (`min(y, p - y)`) and stateless cycle escape (`prev_x` / `cur_x` doubling escape).
3. `rho_glv6_only`: `W = 16` affine `r`-adding DP rho with 6-way `±[1, ω, ω^2]` GLV orbit canonicalization (`min` over `{ω^i x}` and `{y, p-y}`, charging `+2` `F_p` muls per canonicalization) and stateless cycle escape.
4. `rho_bestof2_no_aut`: `W = 16` shared-inversion `(P + S_j, P - S_j)` DP rho with **non-DP-first** hash-min lookahead selector (`min(mix(P_+), mix(P_-))`, independent of DP bit) and `prev_x`/`cur_x` non-backtracking + stateless doubling escape.
5. `rho_glv6_bestof2`: `W = 16` 6-way GLV orbit canonicalization **stacked** with `best_of_2_shared_pm` non-DP-first hash-min selector (evaluated on canonical orbit coordinates) and non-backtracking + stateless doubling escape.

## 4. Walk Parameters & Accounting

- Batch width: `W = 16` concurrent walks with shared Montgomery batch inversion (`1` inv per `W` active lanes).
- Step table size: `R = 32` precomputed random linear combinations `S_j = [α_j]G + [β_j]Q`.
- Distinguished point rule: `(hash_x & ((1 << 5) - 1)) == 0` (`dp_bits = 5`, expected segment length `32` steps).
- Short-cycle safeguard: `max_steps_per_walk = 20 * 32 = 640`. Exceeding it forces a fresh random respawn and increments `restarts`. Self-collisions `(a_1, b_1) == (a_2, b_2) mod n` also increment `restarts`.
- Charged field operations (`F_p`):
  - `muls`, `sqrs`, `invs` counted exactly inside every step and batch inversion.
  - `FPM = muls + sqrs`.
  - `ops10 = FPM + 10 * invs`.
  - `ops30 = FPM + 30 * invs`.
  - `steps/sqrt(n)` = total steps divided by `sqrt(n)`.
  - Wall-clock `ns/solve` = monotonic `Instant::now()` elapsed nanoseconds divided by `n_solves`.
- Exactness gate: every single recovered scalar `x_hat` is checked with `[x_hat]G == Q` (`100%` required).

## 5. Evaluation Protocol & Pre-Registered Falsifier

- Streams: blind Stream A (`n = 200` solves per `(bits, arm)` cell) and independent Stream A' (`n = 200` solves per `(bits, arm)` cell), totaling `2 * 4 * 5 * 200 = 8,000` blind solves.
- Within each stream and bit size, all 5 arms solve the **exact same** 200 secret targets `Q_i = [x_i]G` (`1 <= x_i < n`).
- Bootstrap: `10,000` paired resamples for `95%` confidence intervals on ratios.
- **Explicit Numeric Falsifier (PASS / ACCEPT criterion):**
  `rho_glv6_bestof2` is **confirmed** to stack cleanly with `rho_glv6_only` iff ALL of the following hold on pooled `{20, 22}`-bit solves (Stream A + A' combined, `n = 800` paired solves per arm):
  1. `steps(rho_glv6_bestof2) / steps(rho_glv6_only) < 0.95` with upper 95% CI `< 0.98`,
  2. `ns_per_solve(rho_glv6_bestof2) / ns_per_solve(rho_glv6_only) < 0.95` with upper 95% CI `< 0.98`,
  3. Zero cycle stalls (all `8,000 / 8,000` solves terminate with mean `restarts < 1.0` per solve for `rho_glv6_bestof2`),
  4. `100.0%` exact `[x_hat]G == Q` verification (`8,000 / 8,000`).
- **Stacking interaction ratio:**
  `stack_ratio = (glv6_bestof2 / plain) / ((glv6_only / plain) * (bestof2_no_aut / plain))`.
  Values near `1.0` indicate clean multiplicative stacking.
- **No-claim boundary:** Constant-factor only on toy `16..22`-bit prime-order `j = 0` curves; zero asymptotic exponent claim, zero production-curve claim.
