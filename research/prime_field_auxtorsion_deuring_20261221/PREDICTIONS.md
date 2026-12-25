# Pre-Registered Predictions (`AUXTORSION-AND-DEURING-20261221`)

Frozen before any measurement on branch `research/prime-auxtorsion-deuring-20261221` `[pcc:unverified]`.

- **P1 (Part A — `100%` quotient-ring `gcd` root-set bijection & controls):** Across all `18` `(prime_tier, p_kind, B)` auxiliary-curve cells (`3` tiers in `[2^{16}, 2^{22}]` x `{p_no, p_mu}` x `B in {17, 33, 65}`) and `m in {3, 4}`, `gcd(Z_B(X) mod h(X), h(X))` achieves `0` root mismatches against brute-force `V_{tors}` membership (`100%` exact bijection), `100%` planted-relation recovery, and `0` false torsion hits on the `wrong_aux_curve` (`E_{bad}`) negative control `[pcc:unverified]`.
- **P2 (Part A — Null relation-yield parity vs random symmetric `|V_x|`):** On the primary non-Kummer `p_no` panel (`B does not divide p_no - 1`), the aggregate relation yield (`zero-count ratio`) of `V_{tors}` sits within `[-15%, +15%]` of a cardinality-matched uniform random `x`-set `V_{rand}` (strictly below the `+20%` falsifier threshold) `[pcc:unverified]`.
- **P3 (Part A — Charged `F_p` multiplication overhead & `msolve 0.11.0` F4 wall invariance):**
  - Per `h(X)` batch filter (`deg_X h = 2^{m-1} in {4, 8}`), the `E_{aux}` projective `x`-only `[B]`-ladder (`~6-8` ring muls/bit) costs `>= 3.5x` more charged `F_p` multiplications than `\mu_B` `X^B - c` binary squaring (`~1.0-1.5` ring muls/bit on matched `p_mu`) `[pcc:unverified]`.
  - In `msolve 0.11.0` (`-g 2 -v 2 -t 1`) on `S_3` and `S_4` across `|V_x| in {8, 16, 32}`, the split auxiliary-torsion kernel polynomial `Z_B^{ker}(x_i) = 0` matches flat split `L_V(x_i) = 0` in solving degree `D_wall` (`|Delta D_wall| <= 1`) and `log(max_cols)` slope within `+-5%` (never `> 15%` lower, while unfactored `[B]`-ladder equations have strictly higher degree/columns) `[pcc:unverified]`.
- **P4 (Part B — Deuring Frobenius eigenvalue collapse & coverage parity):** Across all `8` ordinary `14..20`-bit curve cells (`h = 1` prime-order with split `{5, 7, 11}` and `h = 3` cofactor-`3` with split `{3, 5, 7, 11}`), `100%` of principal small-prime ideal products `(alpha) = (a + b pi)` act on `E(F_p)[r]` as exact scalar multiplication `[a + b mod r]` (`0` mismatches), and `k`-step subset-sum coverage of `<G>` sits within `[-10%, +10%]` of a cardinality-matched uniform random scalar subset (strictly below `+20%`) `[pcc:unverified]`.
- **P5 (Blind coordinate-only DLP vs Pollard rho):** Both the Part A `F_p[X]/(h(X))` `[B]`-ladder index-calculus solver and the Part B Deuring smooth-endomorphism birthday solver recover `100%` of blind target scalars `d` from `(E, G, Q)` alone, while requiring strictly more charged operations (`> 1.0x`) than matched same-target negation-map Pollard rho `[pcc:unverified]`.

## Pre-Registered Falsifier

The falsifier fires (reopening the corresponding lead) if:
1. Auxiliary-curve torsion `Z_B(x)` achieves `>= +20%` excess relation yield over cardinality-matched random symmetric `|V_x|` `[pcc:unverified]`, OR
2. Auxiliary-curve torsion achieves `> 15%` lower `msolve 0.11.0` F4 `log(max_cols)` growth slope across `|V_x| = 8..32` than flat split `L_V(x)` on `S_3` or `S_4` `[pcc:unverified]`, OR
3. Deuring small-prime isogeny/endomorphism compositions exceed cardinality-matched generic scalar-subset coverage by `>= +20%` or beat matched negation-map Pollard rho `[pcc:unverified]`.
