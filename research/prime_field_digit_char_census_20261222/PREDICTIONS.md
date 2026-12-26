# Predictions: DIGIT-CHAR-CENSUS-20261222

Frozen prior to implementation and measurement. All numeric expectations are pre-registered hypotheses (`[pcc:unverified]`).

## P1: Null Verdict on Prime-Order Curve Transitions
Across all `888` primary `(prime, family, base, param, transition)` cells on `p in {4099, 16411, 65537, 262147}`, no digit-character statistic will replicate across `>= 2` primes `p >= 16411` with both `|z| >= 4.0` (Bonferroni-corrected) and `pgl2_stability >= 0.50`. Empirical `lambda_0` values should scale as `O(N^{-1/2})` `[pcc:unverified]`.

## P2: Planted `PGL_2`-Invariant Positive Control Fires Strongly
On `planted_pgl2_inv` (exact equality retention probability `0.75`), `popcount_parity` and `digit_sum_mod_m` characters will achieve `lambda_0 >= 0.40`, `z >= 20.0`, and `pgl2_stability >= 0.80` across all `4` primes `[pcc:unverified]`.

## P3: Planted Coordinate-Fragile Control Collapses Under `PGL_2`
On `planted_fragile` (`v = u XOR 2`), `low_digit_char` (base `2`, LSB) will achieve high unperturbed bias (`lambda_0 >= 0.80`, `z >= 20.0`) because flipping bit `1` preserves bit `0`, yet its `pgl2_stability` across `16` random Möbius transforms will drop well below `0.50` (near noise floor) `[pcc:unverified]`.

## P4: A/A Replicate Agreement with Null
On the disjoint prime-order curve set `E_p'`, zero digit-character statistics will pass the pre-registered falsifier, and the distribution of `|z|` scores will match the primary curves' noise distribution (median `|z|` near `0.67`) `[pcc:unverified]`.

## P5: Lean 4 Algebraic Obstruction
Core Lean 4 (`leanprover/lean4:v4.34.1`, zero external deps, `0 sorry`, standard axioms only) will prove:
1. Base-`2` digit sum `s_2` and parity `s_2 mod 2` are not invariant under affine shift `x -> x + 1` in `PGL_2`.
2. Any balanced `{-1, +1}` character on a finite list has sum `0`, and orthogonal balanced characters have inner product `0`.
