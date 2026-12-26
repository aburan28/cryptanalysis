# Preregistered Predictions: `PRIME-HASH-TO-CURVE-ICART-SSWU-ELLIGATOR-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Exact `Icart`, `SSWU`, & `Elligator 2` Maps, Single-Map Non-Uniformity, & Two-Map Sum Uniformity

- **P1.1 (100.0% exact on-curve membership):** Every evaluated point across all `12` exhaustive `10..14b` curves and all `180,000` sampled points on `9` `16..20b` curves satisfies the exact curve equation (`0` off-curve points) [pcc:unverified].
- **P1.2 (Single-map non-uniformity positive control `>> 50 sigma`):** On all `12/12` exhaustive `10..14b` curves:
  - `Icart` covers `rho_icart in [0.58, 0.67]` (`~ 5/8 = 62.5%`) with preimage counts in `{0, 1, 2, 3, 4}`, `TVD in [0.33, 0.42]`, and `M = 16 * #E` sampled `Z_chi2 > 50 sigma` [pcc:unverified].
  - `SSWU` covers `rho_sswu in [0.33, 0.43]` (`~ 3/8 = 37.5%`) with preimage counts predominantly in `{0, 2, 4}`, `TVD in [0.55, 0.68]`, and `M = 16 * #E` sampled `Z_chi2 > 50 sigma` [pcc:unverified].
  - `Elligator 2` covers `rho_ell2 in [0.46, 0.54]` (`~ 1/2 = 50.0%`) with preimage counts in `{0, 1, 2}`, `TVD in [0.46, 0.54]`, and `M = 16 * #E` sampled `Z_chi2 > 50 sigma` [pcc:unverified].
- **P1.3 (RFC 9380 two-map sum `f(u_1) + f(u_2)` indifferentiability control):** On all `9/9` exhaustive convolution curves (`10..12b`), `Im(f) + Im(f) == E(F_p)` (`100.0%` exact full-group coverage), `TVD(D_{f+f}, U)` collapses by `>= 15x` to `O(1/sqrt(p))` (`< 0.03`), and matched `M = 16 * #E` sampled `|Z_chi2| < 4.0` [pcc:unverified].

## Panel 2 — Preimage Inversion, Scalar-Leakage Audit, `B_u` Relation Parity, & `S_3 o f` Degree Inflation

- **P2.1 (100.0% exact preimage round-trip & completeness):** Across all `96,000` sampled `12..18b` curve points (`32,000` per map), `100.0%` of inverted preimages satisfy `f(u) == Q`, and exhaustive preimage cross-check on all `12` Panel 1 curves finds `0` missed or spurious preimages [pcc:unverified].
- **P2.2 (Zero scalar-bit leakage vs `>> 50 sigma` planted detector control):** Across all `72` `(map, observable, scalar_property)` cells (`6` observables x `4` scalar properties x `3` maps, `32,000` scalars/map), empirical mutual information stays `< 0.002` bits (`mean MI < 0.0005` bits), binary ROC-AUC lies in `[0.49, 0.51]`, and pooled `mean |Z| < 1.5` (with Bonferroni-adjusted `p > 0.05` across all `72` tests), whereas the planted noisy-`LSB(k)` control fires at `> 50 sigma` (`AUC ~ 0.90`, `MI > 0.50` bits) [pcc:unverified].
- **P2.3 (Exact `1.00x` `u`-space factor-base `B_u` relation parity):** Across all `16` short-Weierstrass curves (`B_icart`, `B_sswu` vs `B_x`) and `16` Elligator 2 curves (`B_ell2` vs `B_x` in `G_N`) with `T = 500` targets/curve (`8,000` targets/map) and matched `|B| = floor(sqrt(N))`, pooled `m = 2` relation ratios `hits(B_u) / hits(B_x)` lie in `[0.95, 1.05]` with `|Z| < 2.0` (`0` enrichment), and `100.0%` of hits satisfy `S_3(x_1, x_2, x_Q) == 0 mod p` [pcc:unverified].
- **P2.4 (Strict pullback polynomial degree inflation):** Exact polynomial construction over `F_p` confirms standard `S_3` has bidegree `(2, 2)` (total `4`), whereas Elligator 2 inflates to `(4, 4)` (total `8` same-branch, `6` mixed), SSWU inflates to `(8, 8)` (total `16` all branches), and Icart inflates to `deg_{u_1} = 16` under single-variable Sylvester elimination (auxiliary `(4, 4)` + deg-`8` cube-root equations; full resultant `(48, 48)` total `96`), with `100.0%` exact zero evaluation on true relation witnesses [pcc:unverified].

## Panel 3 — Subgroup Non-Closure of `Im(f)` & Live Cold `W = 16` Pollard Rho

- **P3.1 (Zero additive closure of `Im(f)`):** Across `160,000` random `(P, Q) in Im(f) x Im(f)` pairs per map (`12..18b`), `Pr[P + Q in Im(f) | P, Q in Im(f)]` matches unconditional `rho_f = |Im(f)| / #G` within `|Z| < 2.0` for all three maps (`Icart`, `SSWU`, `Elligator 2`) [pcc:unverified].
- **P3.2 (Live `W = 16` Pollard rho — `64/64` verified solves per arm, strictly slower filtered walks):** Across all `5` arms (`std_sw`, `icart_filt`, `sswu_filt`, `std_ell2`, `ell2_filt`, `320/320` verified `[k_rec]G == Q` solves on `12..20b`), `Im(f)`-filtered walks strictly increase EC group operations by `~ 1 / sqrt(rho_f)` (`~ 1.26x` Icart, `~ 1.41x` Elligator 2, `~ 1.63x` SSWU) and increase total field-work / GAE by `> 1.6x..4.0x`, while all arms remain locked at cold `Omega(sqrt(N))` with OLS scaling exponent `alpha_rho in [0.44, 0.56]` [pcc:unverified].

## Core Lean 4 Formalization

- **P4.1 (Zero-dep Lean 4 formalization):** `lean/HashToCurveIcartSswuElligator.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 65` proved theorems, `0 sorry`, no custom `axiom`, and no `native_decide` [pcc:unverified].
