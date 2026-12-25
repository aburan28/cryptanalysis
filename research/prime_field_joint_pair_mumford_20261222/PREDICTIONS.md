# Predictions: JOINT-PAIR-MUMFORD-PROJECTION-20261222

Date: 2026-12-22
Status: **FROZEN** prior to Commit 2 implementation and Commit 3 measurement.

## P1 — Compound Falsifier Verdict (`F1 || F2` NOT Triggered)
- **Prediction:** `falsifier_triggered == false` across all four ordinary prime-field rungs (`c16, c18, c19, c20`) and both streams (`Stream A`, `Stream A'`). Neither non-isogenous joint-pair Mumford Cantor transport (`F1`) nor `(2,2)` self/twist-glued joint-pair Mumford projection (`F2`) breaks the prime-field ECDLP barrier.

## P2 — Non-Isogenous Joint-Pair Mumford Scrambling (`0` Homomorphism, `< 3.0 sigma`, `~0` Bits MI)
- **Prediction:** Because Cantor composition and reduction on `C : y^2 = f_5(x)` compute remainders modulo `v(x)^2 - f_5(x)` where `deg(f_5 - f_3) = 5`, while `E : y^2 = f_3(x)` adds points modulo cubic secants:
  - `0 / 4,096` tested pairs satisfy `CantorAdd(D(P_1, R_1), D(P_2, R_2)) == D(P_1 +_E P_2, R_1 +_E R_2)`,
  - `0` Cantor-smooth factor-base relations on `Jac(C_{G,Q})(F_p)` or `Jac(C_{aux})(F_p)` survive as valid linear relations on `E(F_p)[r]` discrete logarithms,
  - Standardized correlation `|z|` between `x = log_G(Q)` and Cantor-transported Mumford invariants (`u_1([2]D), u_0([2]D)`) remains **`<= 3.0 sigma`** on every `(curve, stream)` cell, and excess mutual information over a matched permutation null remains within sampling noise (`|MI_excess| < 0.03` bits).

## P3 — Planted Homomorphic Genus-2 Cantor Control (`100%` Positive Verification)
- **Prediction:** When `[x] D_0 = D_{target}` is a genuine homomorphic genus-2 DLP on `Jac(C_{ctrl} / F_q)` (`q in {251, 509, 1021}`, prime `#Jac in {60727, 242059, 1041983}`), the exact same degree-5 Cantor arithmetic and `SparseEchelon` relation solver achieve **`24 / 24` (`100.0%`)** verified blind recoveries `[x]_{Cantor} D_0 == D_{target}`.

## P4 — Diagonal vs Asymmetric Projected Smoothness (`~ 1.0x` Null Ratio, `< 2.0x`)
- **Prediction:** Across `65,536` diagnostic pairs per prime (`32,768`/stream) on `C_{self}` (`E x E`) and `C_{twist}` (`E x E^d`) with `|X(B_C)| = 2 * fb_k`:
  - Diagonal self-glued pairs `([a]G, [a]Q)`, asymmetric self-glued pairs `([a_1]G + [b_1]Q, [a_2]G + [b_2]Q)`, and twist-glued pairs `([a]G + [b]Q, S_2)` all split with probability matching the uniform random degree-2 `F_p[X]` baseline `p_{rand\_deg2} = binom(2*fb_k + 1, 2) / p^2 ~ 2 * fb_k^2 / p^2`, yielding smoothness boost ratio **`~ 0.80x–1.25x` (strictly `< 2.0x`)** at all four primes.

## P5 — Cold Blind DLP Cost & Scaling (`16..20` Bits)
- **Prediction:**
  - `128 / 128` (`100.0%`) blind `E(F_p)` solves return `x` satisfying `[x]G == Q`.
  - Under `fb_k ~ 0.40 * sqrt(r)`, `self_glued_g2` (harvesting `2` `E`-relations per smooth divisor via dual `\phi_{1,*}, \phi_{2,*}` pushforwards) is `~ 1.4x–2.2x` cheaper than `twist_glued_g2` (`1` `E`-relation per hit), yet both scale with `ops30` local slope `18 -> 20` bits **`> 0.75`** (`>> 0.50`) and remain **`> 400x` slower than `cyclefree_pollard_rho`** in cold `ops30` and wall time across `18–20` bits (`c18, c19, c20`).
