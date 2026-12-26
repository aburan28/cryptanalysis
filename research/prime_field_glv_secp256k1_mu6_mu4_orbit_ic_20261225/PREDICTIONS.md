# PREDICTIONS — PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225

Preregistered quantitative predictions frozen in Commit 1 prior to code execution. Every empirical target carries `[pcc:unverified]`.

## P1 — Panel 1: Exact `mu_6`/`mu_4` Automorphism Algebra & Orbit-Quotient Pollard Rho (`12b..20b`)
- **Algebraic exactness:** `100%` exact `phi(x, y) = (beta*x, y) = [lambda]P` (`mu_6`, `20/20` `j = 0` curves, `1,280/1,280` points), `100%` exact `psi(x, y) = (-x, i*y) = [lambda]P` (`mu_4`, `20/20` `j = 1728` curves, `1,280/1,280` points), `100%` exact `6`-fold / `4`-fold / `2`-fold orbit partition, and `100%` `u = x^3` / `v = x^2` orbit invariance `[pcc:unverified]`.
- **Orbit-quotient `W = 16` Pollard rho:** `100%` verified `[k_rec]G == Q` across all `2,880` live solves (`960` per family); empirical constant-factor speedups for `j = 0` `mu_6`-rho in `[2.0x, 2.9x]` over raw rho (`~sqrt(6) = 2.449x`) and `[1.45x, 2.05x]` over `mu_2`-rho (`~sqrt(3) = 1.732x`); for `j = 1728` `mu_4`-rho in `[1.65x, 2.35x]` over raw rho (`~sqrt(4) = 2.000x`) and `[1.20x, 1.65x]` over `mu_2`-rho (`~sqrt(2) = 1.414x`); OLS ops scaling exponents `alpha_rho` in `[0.45, 0.55]` for all three families (`O(1)` constant-factor shift only, saving `< 1.3` bits vs raw and `< 0.80` bits vs negation-rho) `[pcc:unverified]`.
- **Confidence:** `0.97` `[pcc:unverified]`.

## P2 — Panel 2: Exact `2D` GLV Gauss Lattice Decomposition & Short-Box `O(N^{1/4})` vs Cold Uniform `k`
- **Gauss decomposition exactness:** `100%` verified `k == k_1 + k_2 * lambda mod N` with `max(|k_1|, |k_2|) <= sqrt(N)` across all decomposed uniform scalars on `j = 0` and `j = 1728` curves, with mean `max(|k_1|, |k_2|) / sqrt(N)` in `[0.45, 0.90]` confirming full `Theta(sqrt(N)) x Theta(sqrt(N))` box fill `[pcc:unverified]`.
- **Planted short-box positive control (`|k_1|, |k_2| <= ceil(N^{1/4})`):** `100%` verified `[k_rec]G == Q` recovery; 2D-BSGS OLS ops scaling slope in `[0.21, 0.29]` (`~0.25`), beating matched cold `mu_6`-rho by `>= 20x` at `28b..32b` (projected `20x..150x` across `24b..32b`) `[pcc:unverified]`.
- **Cold uniform `k` 2D-BSGS (`12b..20b`):** `100%` verified recovery with OLS ops scaling slope in `[0.45, 0.55]` (`~0.50`), paying `Theta(sqrt(N))` RAM and strictly more group ops than `O(1)`-RAM `mu_6`-rho `[pcc:unverified]`.
- **Confidence:** `0.97` `[pcc:unverified]`.

## P3 — Panel 3A: Semaev `S_3` Invariant Descent (`u = x^3`, `v = x^2`) & Degree Inflation
- **Diagonal covariance:** `100%` exact `S_3(beta x_1, beta x_2, beta x_3) == beta * S_3(x_1, x_2, x_3) mod p` on all `j = 0` triples (`10,000/10,000`) and `100%` exact `S_3(-x_1, -x_2, -x_3) == S_3(x_1, x_2, x_3) mod p` on all `j = 1728` triples (`10,000/10,000`) `[pcc:unverified]`.
- **Independent orbit non-invariance & degree inflation:** `> 99%` of random triples violate invariance under `(beta x_1, x_2, x_3)` (`j = 0`) and `(-x_1, x_2, x_3)` (`j = 1728`); exact `mu_3^2`-norm resultant in `u = x_3^3` has univariate degree `6` (total `u`-degree `12`, total `x`-degree `36`, a `3x` inflation over `deg_{x_3}(S_3) = 2`); exact `mu_2^2`-norm resultant in `v = x_3^2` has univariate degree `4` (total `v`-degree `8`, total `x`-degree `16`, a `2x` inflation over `deg_{x_3}(S_3) = 2`) `[pcc:unverified]`.
- **Confidence:** `0.99` `[pcc:unverified]`.

## P4 — Panel 3B: Live Orbit-Quotient `S_3` Index Calculus vs Matched Orbit Pollard Rho (`12b..18b`)
- **End-to-end verification:** `100%` verified `[k_rec]G == Q` recovery across all `192` targets and `100%` exact `S_3 == 0 mod p` across every collected IC relation `[pcc:unverified]`.
- **Constant-factor orbit compression of IC:** `mu_6`-quotiented IC (`|B_orb| = |B|/3`) achieves `[2.2x, 3.8x]` (`~3.0x`) total-ops compression over unquotiented `mu_2`-IC on `j = 0`, and `mu_4`-quotiented IC (`|B_orb| = |B|/2`) achieves `[1.5x, 2.6x]` (`~2.0x`) total-ops compression over `mu_2`-IC on `j = 1728` `[pcc:unverified]`.
- **Strict defeat against matched orbit Pollard rho:** `mu_6`-IC (`alpha_ic_orb` in `[0.62, 0.78]`, theoretical `2/3 = 0.667`) and `mu_4`-IC (`alpha_ic_orb` in `[0.62, 0.78]`) lose strictly to matched `mu_6`-rho / `mu_4`-rho (`alpha_rho_orb ~ 0.50`) on `100%` (`48/48`) of curves across `12b..18b`, with the gap widening monotonically with bit-length and reaching `>= 42` bits (`127.21b` vs `>= 170b`) at `secp256k1` `256b` `[pcc:unverified]`.
- **Confidence:** `0.98` `[pcc:unverified]`.

## P5 — Core Lean 4 `v4.34.1` Formalization
- Pure core Lean 4 (`v4.34.1`, zero external deps) builds in `< 15 s` with `>= 80` constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms only `[pcc:unverified]`.
- **Confidence:** `0.99` `[pcc:unverified]`.
