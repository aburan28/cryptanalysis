# Protocol: Half-GCD Farey Rational Factor Bases and No-Wrap Integer Semaev `S_3` (`FAREY-NOWRAP-INTEGER-SEMAEV-20261221`)

- **Study ID:** `FAREY-NOWRAP-INTEGER-SEMAEV-20261221`
- **Branch:** `research/prime-farey-nowrap-semaev-20261221`
- **Standing:** Public synthetic small-coefficient prime-order curves over `p in {100003, 262147, 1048583, 4194319}` (`17..22` bits) `[pcc:unverified]`. Every empirical count, smoothness ratio, and operation metric carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question

Over `F_p`, Semaev's third summation polynomial `S_3(x_1, x_2, x_3) == 0 (mod p)` normally wraps around `p`, destroying Archimedean ordering and real root-finding. On small-coefficient Weierstrass curves `E: y^2 = x^3 + A x + B` (`|A| in {0, 3}`, small `|B|`, modelling curves such as `y^2 = x^3 + 7`), consider:

1. **Farey rational factor base:**
   `V_H = { P in E(F_p) \ {O} : x(P) == u / v (mod p), gcd(|u|, v) = 1, 1 <= v <= H, |u| <= H }`
   (projective factor base `V_H / {+-1}` of size `N_FB ~ (12 / pi^2) H^2`).
2. **Half-GCD Farey target filter:**
   Walk targets `R_t = [a_t]G + [b_t]Q` whose abscissa `x(R_t)` reconstructs via `O(log p)` Euclidean Half-GCD (with early abort once `|t_i| > M`) to `x(R_t) == u_R / v_R (mod p)` with `gcd(|u_R|, v_R) = 1`, `1 <= v_R <= M`, `|u_R| <= M` inside the Wang-Guy-Davenport uniqueness domain `2 M^2 < p`.

Clearing denominators in `S_3(u_1/v_1, u_2/v_2, u_R/v_R)` yields the homogeneous bi-quadratic integer polynomial:

`F_Z(u_1, v_1, u_2, v_2, u_R, v_R) = v_1^2 v_2^2 v_R^2 S_3(u_1/v_1, u_2/v_2, u_R/v_R) = alpha u_2^2 + beta u_2 v_2 + gamma v_2^2`

where:

- `alpha = (u_1 v_R - v_1 u_R)^2`,
- `beta = -2 ((u_1 u_R + A v_1 v_R)(u_1 v_R + v_1 u_R) + 2 B v_1^2 v_R^2)`,
- `gamma = (u_1 u_R - A v_1 v_R)^2 - 4 B v_1 v_R (u_1 v_R + v_1 u_R)`.

We test two decisive questions across `p in {100003, 262147, 1048583, 4194319}`:

1. **No-wrap identity & Archimedean smoothness ratio (`kappa`):** Does `F_Z == 0` hold identically over `Z` (`k = 0`) inside `C(A, B) H^4 M^2 < p`, what fraction of walk targets pass the Half-GCD Farey filter `max(|u_R|, v_R) <= M`, and does conditioning on `max(|u_R|, v_R) <= M` produce any Archimedean smoothness amplification `kappa = P(R in V_H + V_H | Farey M) / P(R in V_H + V_H) > 1.0`, or is `kappa = 1.0 +- noise`?
2. **Total charged operations per independent relation:** How does the Farey Half-GCD + integer `F_Z` solver compare in counted arithmetic operations per independent relation (and per blind discrete-log recovery `[x_secret]G = Q`) against unfiltered `O(N_FB)`-memory MITM (`R_t - P_1 in V_H`), unfiltered pair-table MITM (`V_H + V_H`), and plain 32-partition negation Pollard rho?

## 2. Pre-derived analytical bounds (before any measurement)

1. **Exact integer box constant `C(A, B)`:**
   Expanding `F_Z` symmetrically and applying the triangle inequality for `|u_1|, v_1, |u_2|, v_2 <= H` and `|u_R|, v_R <= M` (`H, M >= 1`) gives:
   `|F_Z| <= (9 + 6|A| + A^2 + 12|B|) H^4 M^2 = ((|A| + 3)^2 + 12|B|) H^4 M^2 := C(A, B) H^4 M^2`.
   Whenever `C(A, B) H^4 M^2 < p`, `p | F_Z` over `Z` forces `F_Z = 0` (`k = 0`, zero mod-`p` wrap-around).
2. **Homogenized Weierstrass discriminant identity & twist obstruction:**
   In `Z[A, B, u_1, v_1, u_R, v_R]`, the binary quadratic `alpha u_2^2 + beta u_2 v_2 + gamma v_2^2 = 0` has quarter-discriminant:
   `(beta / 2)^2 - alpha * gamma = 4 v_1 v_R W(u_1, v_1) W(u_R, v_R)`, where `W(u, v) = u^3 + A u v^2 + B v^3`.
   Hence `F_Z = 0` over `Z` reduces for each `(u_1, v_1) in V_H / {+-1}` to a single integer square test `4 v_1 v_R W(u_1, v_1) W(u_R, v_R) = s^2` in `i128`, forcing `v_1 W(u_1, v_1)` and `v_R W(u_R, v_R)` to share the same squarefree part `d` (collinear global `Q`-rational points on one quadratic twist `d Y^2 = X^3 + A X + B`).
3. **No-wrap starvation vs wrap-explosion dilemma:**
   - Inside `C(A, B) H^4 M^2 < p`, if `kappa ~ 1`, the expected number of decomposing targets across the entire curve `E(F_p)` is `~ (12 / pi^2) M^2 * (N_FB^2 / p) ~ 7.2 H^4 M^2 / p < 7.2 / C(A, B) < 1`, starving linear algebra of rank while forcing `> (p / Phi_2(M)) * (p / |V_H + V_H|)` walk trials per relation (`Omega(C(A, B) p) >> sqrt(p)`).
   - Enlarging `(H, M)` to reach full factor-base rank (`H^4 M^2 >> p`, while keeping `2 M^2 < p` so Half-GCD remains a bijection) introduces inhomogeneous wrap branches `alpha u_2^2 + beta u_2 v_2 + gamma v_2^2 = k p` for `k in [ceil(F_min / p), floor(F_max / p)]`, losing degree-2 homogeneity for `k != 0` while still paying the `p / Phi_2(M)` Half-GCD walk-rejection multiplier whenever `kappa ~ 1`.

## 3. Experimental arms and uniform operation-count model

All arms run on the frozen `8`-curve prime-order panel in `SEEDS.json` (`2` curves per prime across `p in {100003, 262147, 1048583, 4194319}`) and charge one deterministic integer `OpCounter`:

- `1` `F_p` multiplication or squaring = `1` op;
- `1` Euclidean quotient-remainder step (in `Fp::inv` or Half-GCD) = `2` ops (`1` div + `1` mul);
- `1` `i128` multiplication in `F_Z` / discriminant evaluation = `1` op;
- `1` integer `isqrt` square test = `2` ops (`1` op if rejected by 64-bit quadratic-residue bitmask);
- `1` hash/bitmap table lookup = `1` op.

All walk arms share the identical 32-partition pseudo-random walk `R_{t+1} = R_t + S_j` (`S_j = [c_j]G + [d_j]Q`) and identical `ec_add`:

1. **Arm NW (`strict-nowrap-box`):**
   - Exhaustively enumerates all pairs in `V_H x V_H` across every strict sub-box `(H, M_max(H))` with `C(A, B) H^4 M^2 < p` and the balanced box `(H_nw, M_nw)`, checking `F_Z == 0` in `i128` and exact integer discriminant root recovery (**P1**), plus runs a `100,000`-step Half-GCD + `k = 0` integer-discriminant walk collector per `(curve, seed)` (**P3**).
2. **Arm KAPPA (`exact-and-walk-smoothness`):**
   - Computes exact population `P_exact(R in V_H + V_H)` over all `R in E(F_p) \ {O}` and exact conditional `P_exact(R in V_H + V_H | max(|u_R|, v_R) <= M)` at `M_low` and `M_mid` (`2 M^2 < p`), alongside walk-sampled `kappa_walk` via Half-GCD over `walk_samples` steps per `(curve, seed)` (**P2, P3**).
3. **Arm FW (`scaled-farey-integer-collector` at `(H, M_low)`):**
   - End-to-end blind discrete-log collector (`Q = [x_secret]G`, `x_secret` unknown to collector): filters walk steps by early-abort Half-GCD (`max(|u_R|, v_R) <= M_low`), solves `F_Z = k * p` over `k in [ceil(F_min / p), floor(F_max / p)]` in `i128` (and records an idealized `k = 0`-cost lower-bound counter alongside actual `F_Z = k * p` ops), accumulates `N_FB + 4` relations, reduces modulo prime group order `n` via Gaussian elimination to verify independent rank and recover `x_secret` (**P4**) `[pcc:unverified]`.
4. **Baselines (`unfiltered-mitm-scan`, `unfiltered-mitm-table`, `pollard-rho`):**
   - `unfiltered-mitm-scan`: same walk, no Farey filter, `O(N_FB)`-memory Montgomery batch-inverted scan `x(R_t - P_1) in V_H` per walk step until full-rank blind `x_secret` recovery.
   - `unfiltered-mitm-table`: precomputes pair table `V_H + V_H` once (`O(N_FB^2)` ops charged to setup), then `O(1)` lookup per walk step until full-rank blind `x_secret` recovery.
   - `pollard-rho`: 32-partition negation-map walk recovering the exact same blind `x_secret` with `O(1)` memory.

## 4. Controls

- **Positive control (blind DLP & group-law replay):** Every relation emitted by `Arm NW`, `Arm FW`, and `MITM` is re-verified as `[a_t]G + [b_t]Q == eps_1 P_{i_1} + eps_2 P_{i_2}` on `E(F_p)` (`0` invalid relations allowed), and `100%` of full-rank runs must recover the exact planted `x_secret` (`[x_recovered]G == Q`) `[pcc:unverified]`.
- **Half-GCD bijection cross-check:** Unit tests verify on `100%` of `x in F_p` (for `p = 10007` and `p = 100003`) that early-abort Half-GCD matches exhaustive Farey enumeration `(u, v)` whenever `2 M^2 < p` with `0` mismatches `[pcc:unverified]`.
- **Negative / A/A control:** Disjoint seed sets (`walk_seeds_primary = [1, 2]` vs `walk_seeds_aa = [101, 102]`) registered in both the native runner and the Otto lab (`otto_lab/`).

## 5. Decision rule and Lean 4 + Otto obligations

- **Closure (obstruction confirmed):** **P1-P4** hold (`0` wrap exceptions in `C(A, B) H^4 M^2 < p`, `kappa in [0.80, 1.25]` across all `4` primes, Farey collector strictly dominated in charged ops per independent relation by unfiltered MITM and Pollard rho), `otto audit` passes, and `lean/FareyNoWrap.lean` compiles under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only `[pcc:unverified]`.
- **Open lead (falsifier fired):** `kappa >= 2.0` across `>= 2` primes OR Farey no-wrap/integer collector beats unfiltered MITM or Pollard rho in charged ops per independent relation (or per blind DLP solve) with controls passing; flag immediately as a **GENUINE ARCHIMEDEAN SUB-RHO BREAKTHROUGH** `[pcc:unverified]`.
