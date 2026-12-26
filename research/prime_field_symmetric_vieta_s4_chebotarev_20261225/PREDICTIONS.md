# Preregistered Predictions: `PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225`

Frozen at Commit 1 prior to Rust/Lean implementation and measurement. All quantitative forecasts are tagged `[pcc:unverified]`.

- **P1 (Exact `S_4^{sym}` Algebraic Compression & Positive Controls — Confidence `0.99` `[pcc:unverified]`):**
  - `S_4^{sym}(e_1, e_2, e_3, x_4)` matches the direct `4x4` Sylvester resultant `Res_u(S_3(x_1, x_2, u), S_3(x_3, x_4, u))` identically on `24,000/24,000` (`100.0%`) random triples across `32` curves, achieves `24,000/24,000` (`100.0%`) exact `S_4` permutation invariance across all `24` permutations, and vanishes identically on `24,000/24,000` (`100.0%`) genuine EC 4-tuples `P_1 + P_2 + P_3 = Q` `[pcc:unverified]`.
  - Exact symbolic compression reduces `S_4` from total degree `12` (`540` monomials) in `(x_1, x_2, x_3, x_4)` to total degree `4` (`51` monomials) in `(E_1, E_2, E_3, E_4)` and an irreducible monic quartic (`deg_{e_3} = 4`) in `e_3` `[pcc:unverified]`.
  - Archimedean Cauchy box containment holds for `24,000/24,000` (`100.0%`) triples with `B^3 < p` (`0` wrap-arounds), and `120,000` random cubics in `F_p[t]` match Chebotarev `(1/6, 1/2, 1/3)` with `max |Z| < 2.0` `[pcc:unverified]`.

- **P2 (Vieta Box Mod-`p` Wrap-Around Collapse — Confidence `0.98` `[pcc:unverified]`):**
  - Across `32` cold prime-order curves (`12b..20b`), `Pr[e_3 >= p]` transitions sharply from `0.000` for `alpha in {0.20, 0.25, 0.30}` (`B^3 < p`) to `> 0.50` at `alpha = 0.40` and `> 0.85` at `alpha = 0.45`, while the 16-bin uniformity chi-square of `e_3 mod p` collapses toward uniform `F_p` as `B^3 / p` grows well above `1` `[pcc:unverified]`.

- **P3 (Direct `S_4^{sym}(e_1, e_2, e_3, x_Q) = 0` Vieta-Space Null — Confidence `0.97` `[pcc:unverified]`):**
  - Across `128,000` `(e_1, e_2)` queries (`64,000` uniform + `64,000` small Cauchy box `[0, 3B) x [0, 3B^2)` at `B = floor(p^{0.25})`), solved `e_3 mod p` roots average `~1.00` root/query and remain uniform across `[0, p)` with `|Z| < 2.5` in BOTH uniform and small-box regimes (`x_Q ~ p` destroys box localization modulo `p`) `[pcc:unverified]`.
  - Vieta cubic splitting rates `(1,1,1)`, `(2,1)`, `(3)` match exact Chebotarev `(1/6, 1/2, 1/3)` (with exact Hasse `(N/p)^2 / 6` correction) with `max |Z| < 2.5`, ZERO splitting enrichment from `S_4^{sym} = 0`; `100.0%` of non-2-torsion completely-split triples lift automatically to `E(F_p)` `[pcc:unverified]`.
  - All-3-roots-in-interval hit rates at `B_hit = floor(0.25 * p)` and `floor(0.15 * p)` match random `(B_hit / p)^3 / 6` with `|Z| < 2.5` (ZERO Vieta-box smoothness shortcut) `[pcc:unverified]`.

- **P4 (End-to-End ECDLP Solvers & Exact `m = 3` Free-Oracle AM-GM Ceiling — Confidence `0.98` `[pcc:unverified]`):**
  - All `24/24` cold curves (`12b..18b`) achieve `100.0%` verified `[k_rec]G == Q` across `rho_neg_w16`, `vieta_s4_sym_ic`, and `s3_m2_ic` `[pcc:unverified]`.
  - `rho_neg_w16` exhibits OLS step exponent `alpha in [0.44, 0.56]` and beats `vieta_s4_sym_ic` in total `fmul` on `24/24` (`100%`) curves by `>= 20x` at `12b` growing to `>= 100x` at `18b` `[pcc:unverified]`.
  - Live `vieta_s4_sym_ic` measured target trials per relation match `6 N / B^3` within `[0.75, 1.35]`, while `idealized_free_s4_oracle_lb` (`6 sqrt(2 N) = 8.485 sqrt(N)`) exceeds `1.253 sqrt(N)` standard rho by `>= 6.77x` and live `rho_neg_w16` steps by `>= 7.5x` on `24/24` curves `[pcc:unverified]`.
  - `s3_m2_ic` exhibits OLS cost exponent `alpha in [0.60, 0.74]` (`Omega(p^{2/3})`), strictly slower asymptotically than `rho_neg_w16` `[pcc:unverified]`.

- **P5 (Zero-Dep Core Lean 4 Formalization — Confidence `0.99` `[pcc:unverified]`):**
  - `lean/SymmetricVietaS4.lean` builds cleanly under Lean 4 `v4.34.1` in `< 15 s` with `>= 80` constructive `0-sorry` theorems and standard axioms only, formally certifying Vieta expansion, `S_3`/`S_4` symmetry, Archimedean Cauchy box bounds, wrap-around breakdown, Chebotarev `1+3+2=6`, and the exact `(3 B^4 + 6 p)^2 >= 72 p B^4 > 64 p B^4` free-oracle `m = 3` AM-GM ceiling `[pcc:unverified]`.
