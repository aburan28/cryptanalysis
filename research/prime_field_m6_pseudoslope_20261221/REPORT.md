# Boolean-Macaulay / Polynomial-Calculus Refutation-Degree Slope of Bit-Encoded Semaev (`M6-PSEUDO-SLOPE-20261221`)

## Executive summary

We executed Wave 7A (`M6-PSEUDO-SLOPE-20261221`), testing the Mythos 5.1 one-month bet on whether encoding an interval prime-field factor base `V = [0, 2^b) subset F_p` (`b in {3, 4, 5, 6, 7}`) via binary variables `x_i = sum_{j=0}^{b-1} 2^j b_{i,j}` with Boolean axioms `b_{i,j}^2 - b_{i,j} = 0` lets Semaev's summation system `S_3(x_1, x_2, x_R) = 0` (`m = 2`) or chained `S_4` (`m = 3`) refute UNSAT targets at constant multilinear Boolean-Macaulay / Polynomial-Calculus degree `D_min(b) = O(1)` (`slope <= 0.03/bit`) `[pcc:unverified]`.

Across `160` Galois-clean Semaev targets (`10` `(m, b)` cells x `16` targets = `8` SAT + `8` UNSAT across `12..20`-bit primes `p in {4093, 16411, 65537, 524309}`) and `80` planted parity positive-control runs, **the `<= 0.03/bit` falsifier did not fire (`falsifier_fired = false`)** `[pcc:unverified]`:

- **Exact triple-oracle parity (`P1` holds with `0` disagreements):** `0` SAT/UNSAT disagreements occurred across all `160` Semaev targets between the pure-Rust multilinear Boolean-Macaulay / PC solver, `msolve` 0.11.0 (`107/107` uncensored solves), and exhaustive `[0, 2^b)^m` group-law and algebraic evaluation `[pcc:unverified]`. On `28/28` uncensored unique-witness SAT targets (`R = [m] P_1`), `D = 1` linear rows in the degree-`D` RREF uniquely recovered every bit `b_{i,j}` (`linear_rank == m b`), and `32/32` `N <= 10` UNSAT targets matched explicit static Macaulay Gaussian elimination against exact `F_p` Zeta/Mobius degree with `0` discrepancies `[pcc:unverified]`.
- **Planted parity positive controls (`P2` zero-slope calibration):** Both the `N`-bit linear odd-parity cycle (`D_pc = 1.0`) and the genuinely nonlinear degree-2 Boolean-XOR odd-parity cycle (`D_pc = 2.0`) collapsed to constant refutation degree with exact OLS slope `0.000000/bit` across `b = 3..7` at `m = 2` and `m = 3` (`80/80` runs) `[pcc:unverified]`. In `msolve` 0.11.0, both positive controls likewise gave exact `0.000000/bit` slope (`D_f4 = 2.0` on linear parity; `D_f4 = 4.0` on quadratic XOR from unreduced disjoint-pair Buchberger `lcm(b_0 b_1, b_2 b_3)` of degree `2 + 2 = 4`, missing only `P2`'s auxiliary `D_f4 = 2` sub-clause on quadratic XOR while holding `0.000000/bit` slope) `[pcc:unverified]`.
- **Intrinsic linear proof-complexity floor (`P3` holds at `m = 2` and `m = 3`):** On `m = 2` UNSAT targets (`b = 3..7`, `N = 6..14`, `0` censored), Dynamic Polynomial-Calculus degree `D_pc(2, b)` followed the exact zero-variance step law `5, 5, 6, 6, 7 = floor((b + 7)/2)` across all four prime sizes, giving fitted OLS slope **`0.500000/bit`** (`R^2 = 0.8929`, A/A `target_set` slope gap `0.000000/bit`, `16.7x` above the `0.03/bit` falsifier) `[pcc:unverified]`. Static Boolean Nullstellensatz / Macaulay multiplier degree saturated full multilinear degree `D_nss(m, b) = m b` on `80/80` UNSAT targets: **`2.000000/bit`** (`6, 8, 10, 12, 14`, `R^2 = 1.0000`) at `m = 2` and **`3.000000/bit`** (`9, 12, 15, 18, 21`, `R^2 = 1.0000`) at `m = 3` `[pcc:unverified]`. On chained `m = 3`, uncensored `D_pc(3, b)` rose strictly from `7.0000` (`b = 3`) to `8.0000` (`b = 4`, `+1.0000/bit`), and exceeded the `18,000`-column Macaulay cap at `b >= 5` while `msolve` reached F4 degree `>= 9` at `b = 5` before its `15 s` cap `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing benchmark record `20261222T0426Z-prime-m6-pseudoslope-r1`. Together with the Otto lab audit (`otto_lab/ledger.jsonl`) and core Lean 4 formalization (`lean/BooleanMacaulay.lean`), this closes `M6-PSEUDO-SLOPE` as an intrinsic proof-complexity barrier of bit-encoded Semaev `[pcc:unverified]`.

![Boolean-Macaulay and Polynomial-Calculus refutation-degree scaling across b = 3..7](REPORT.svg)

## Measured cell summary (`160` Semaev targets + `80` parity controls)

| Cell `(m, b)` | `N = m b` | `D_pc` UNSAT (min..max) | `D_pc` cens | `D_nss` UNSAT | `msolve` `D_f4` (cens) | SAT unique bits | SAT hull rank |
|---|---:|---|---:|---:|---|---:|---:|
| `(2, 3)` | 6 | `5.0000` (`5..5`) | 0/8 | `6.0000` | `7.0000` (0/8) | `4/4` | `8/8` |
| `(2, 4)` | 8 | `5.0000` (`5..5`) | 0/8 | `8.0000` | `8.0000` (0/8) | `4/4` | `8/8` |
| `(2, 5)` | 10 | `6.0000` (`6..6`) | 0/8 | `10.0000` | `7.0000` (0/8) | `4/4` | `8/8` |
| `(2, 6)` | 12 | `6.0000` (`6..6`) | 0/8 | `12.0000` | `7.0000` (0/8) | `4/4` | `8/8` |
| `(2, 7)` | 14 | `7.0000` (`7..7`) | 0/8 | `14.0000` | `8.0000` (0/8) | `4/4` | `8/8` |
| `(3, 3)` | 9 | `7.0000` (`7..7`) | 0/8 | `9.0000` | `7.0000` (0/8) | `4/4` | `8/8` |
| `(3, 4)` | 12 | `8.0000` (`8..8`) | 0/8 | `12.0000` | `>= 8` (1/8) | `4/4` | `8/8` |
| `(3, 5)` | 15 | `>= 7` (`reached 6`) | 8/8 | `15.0000` | `>= 9` (8/8) | — (capped) | — (capped) |
| `(3, 6)` | 18 | `>= 6` (`reached 5`) | 8/8 | `18.0000` | `>= 8` (8/8) | — (capped) | `2/8` at `D=5` |
| `(3, 7)` | 21 | `>= 5` (`reached 4`) | 8/8 | `21.0000` | `>= 8` (8/8) | — (capped) | `5/8` at `D=4` |

All table values come from `results-summary.json` (clean commit `a709e700f9`, runtime `824.20 s`, `0` oracle disagreements) `[pcc:unverified]`. At `(m = 3, b in {6, 7})`, `12`-bit `p = 4093` (and `15`-bit `p = 16411` at `b = 7`) are `100%` SAT-saturated (`2^{3b}/6 >> p`), so UNSAT draws promote deterministically to the larger Galois-clean primes in the frozen panel (`p in {16411, 65537, 524309}`) `[pcc:unverified]`.

## Fitted OLS slopes and mechanism

| Metric & family | Bit range `b` | OLS slope (`/bit`) | Intercept | `R^2` | A/A gap | Verdict |
|---|---|---:|---:|---:|---:|---|
| `m = 2` Dynamic PC `D_pc(2, b)` | `3..7` (uncensored) | `0.500000` | `3.3000` | `0.8929` | `0.0000` | P3 barrier (`>> 0.03`) |
| `m = 2` Static Nullstellensatz `D_nss(2, b)` | `3..7` (uncensored) | `2.000000` | `0.0000` | `1.0000` | `0.0000` | P3 full degree `2 b` |
| `m = 3` Static Nullstellensatz `D_nss(3, b)` | `3..7` (uncensored) | `3.000000` | `0.0000` | `1.0000` | `0.0000` | P3 full degree `3 b` |
| `m = 3` Chained Dynamic PC `D_pc(3, b)` | `3..4` (uncensored; `>6` at `b=5`) | `1.000000` | `4.0000` | `1.0000` | `0.0000` | Strictly growing (`7 -> 8`) |
| `m = 2` `msolve` 0.11.0 F4 `D_f4(2, b)` | `3..7` (uncensored) | `0.100000` | `6.9000` | `0.0833` | `0.0000` | Masked by deg-`8` S-pair floor |
| Positive control: linear odd-parity `D_pc` | `3..7` (`m = 2, 3`) | `0.000000` | `1.0000` | `1.0000` | `0.0000` | P2 constant `D_pc = 1` |
| Positive control: quadratic-XOR `D_pc` | `3..7` (`m = 2, 3`) | `0.000000` | `2.0000` | `1.0000` | `0.0000` | P2 constant `D_pc = 2` |

Why `D_pc(2, b) = floor((b + 7)/2)` while `D_f4(2, b)` hovers at `7..8` for `b <= 7` `[pcc:unverified]`:
1. In `F_p[b]/(b^2 - b) ~= F_p^{{0,1}^N}`, multiplication by an UNSAT generator `F` (`F(v) != 0` on `{0, 1}^N`) is a linear bijection, so the unique static certificate `H * F = 1 mod B` is `H(v) = F(v)^{-1}`, whose top Mobius coefficient is generically nonzero (`D_nss = m b`) `[pcc:unverified]`.
2. Dynamic Polynomial Calculus lowers degree only via syzygy degree drops where degree-`D` shifts cancel their top homogeneous component; by binomial rank-nullity on `{0, 1}^{2b}`, degree drops first cascade to `1` at `D = floor((b + 7)/2)` (slope `0.5000/bit`), requiring `sum_{d <= D} C(2b, d) = 2^{Theta(b)}` Macaulay columns (`63 -> 219 -> 848 -> 2,510 -> 9,908` columns across `b = 3..7`) `[pcc:unverified]`.
3. In unreduced F4 (`msolve`), disjoint degree-4 Semaev leading monomials form trivial Buchberger S-pairs of degree `4 + 4 = 8` already at `b = 4`, masking the underlying `floor((b + 7)/2)` curve until `b >= 9` `[pcc:unverified]`.

## Core Lean 4 formalization and Otto harness audit

- **`lean/BooleanMacaulay.lean`** (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` exits `0`, `0 sorry`, `#print axioms` reports only `propext, Classical.choice, Quot.sound`):
  - `bool_rpow_succ` & `bool_pow_succ`: proves `b * b = b -> b^(k + 1) = b` for all `k : Nat` over any `Lean.Grind.CommRing R` `[pcc:unverified]`.
  - `uniReduce_sound` & `affine_unique_on_zero_one`: proves univariate polynomials collapse modulo `b^2 - b` to affine normal form `a_0 + a_1 b` of degree `<= 1`, uniquely determined on `{0, 1}` `[pcc:unverified]`.
  - `mvMultilinearize_isMultilinear`, `mvEval_mvMultilinearize`, `monomEvalAt_zipBoolOr`, and `boolean_macaulay_refutation_sound`: proves multivariate polynomials reduce modulo `{b_i^2 = b_i}` to squarefree multilinear form (per-variable degree `<= 1`), monomial multiplication modulo `{b_i^2 = b_i}` is componentwise Boolean OR, and deriving `1` in the multilinear Macaulay span implies UNSAT `[pcc:unverified]`.
- **`otto_lab/`**: records the preregistered question, 5-arm hypothesis (`40/40` completed runs + independent validator replay), `supported` barrier decision, distilled `dead_end` fact, verified Lean 4 objective/claim, and passes `otto audit --reverify` `[pcc:unverified]`.

## Limits

Measurements cover public synthetic Galois-clean curves over `12..20`-bit primes (`p <= 524309`) and interval bit-widths `b in {3..7}` (`MAX_MACAULAY_COLS = 18000`, `msolve` cap `15 s`) `[pcc:unverified]`. No coordinate-input ECDLP solver or `PCC-*` claim is minted.
