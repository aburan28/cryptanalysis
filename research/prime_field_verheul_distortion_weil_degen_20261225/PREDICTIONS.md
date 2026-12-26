# Preregistered Predictions: `PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225` (`EXP-PWPD-001`)

All predictions below are frozen in Commit 1 prior to Rust implementation, Lean formalization, and benchmark execution. Every empirical target carries `[pcc:unverified]`.

## P1 — Panel 1: Supersingular `k = 2` Distortion-Map Weil/Tate & Sub-Rho MOV Control A
- **P1.1 (Alternation & Distortion):** Across `16` supersingular `k = 2` curves (`12b..20b`, `1,600` points), `1,600/1,600` (`100.0%`) satisfy `e_N(P, P) == 1`, `e_N(P, [k]P) == 1`, and Frobenius anti-commutation `pi(psi(P)) == -psi(P)`; `16/16` curves achieve exact order-`N` non-degenerate `e_N(G, psi(G)) != 1` and `t_N(G, psi(G)) != 1`; `1,600/1,600` satisfy exact bilinearity `e_N(G, psi([k]G)) == e_N(G, psi(G))^k` `[pcc:unverified]`.
- **P1.2 (Live Sub-Rho `T_2(F_p)` IC Recovery):** `64/64` (`16/16` curves $\times$ `4` targets) verified ECDLP recoveries via live Weil-distortion transfer into `T_2(F_p)` `Z[i]` index calculus with OLS ops slope `< 0.35 << 0.50`, strictly beating matched `W = 16` Pollard $\rho$ (`64/64` verified, OLS slope in `[0.42, 0.58]`) at `20b` `[pcc:unverified]`.

## P2 — Panel 2: Ordinary `k = 3` Type-3 Pairing & Verheul Self-Pairing Collapse Control B
- **P2.1 (Type-3 Non-Degeneracy):** Across `12` ordinary `k = 3` curves (`6` prime-order MNT + `6` `j = 0` GLV, `1,200` targets), `12/12` have `t != 0`, `N | (p^2 + p + 1)`, `pi(G_2) == [p]G_2 != G_2`, exact order-`N` `e_N(G_1, G_2) != 1`, and `1,200/1,200` exact bilinearity `e_N([k]G_1, G_2) == e_N(G_1, G_2)^k` `[pcc:unverified]`.
- **P2.2 (Verheul's Theorem Live):** On the exact same `12` ordinary `k = 3` curves (including all `6` `j = 0` curves with nontrivial GLV `phi(x, y) = (beta*x, y)`), `1,200/1,200` (`100.0%`) satisfy `pi(phi(G_1)) == phi(pi(G_1)) == phi(G_1)` and `e_N(G_1, phi(G_1)) == 1` identically `[pcc:unverified]`.

## P3 — Panel 3: Cold Prime-Order Ordinary `E(F_p)` Double Pairing Obstruction (`28` Curves `12b..18b`)
- **P3.1 (Panel 3A — `k = 2` Impossibility & Exponential `k = ord_N(p)`):** `28/28` curves have `t != 0`, `0/28` have `k = 2` (`gcd(N, p+1) == 1`), `0/28` have `k = 3` (`gcd(N, p^2+p+1) == 1`), OLS slope of `log2(k)` vs `log2(N)` lies in `[0.80, 1.20]` (`~ 1.0`), and median `k / N` lies in `[0.25, 0.75]` (`~ 0.50`) `[pcc:unverified]`.
- **P3.2 (Panel 3B — Verheul Collapse & Miller Intermediate Leakage):** Across `28,000` cold points, `28,000/28,000` (`100.0%`) satisfy exact Frobenius commutation `pi(phi(P)) == phi(pi(P))` and exact Weil self-pairing collapse `e_N(G, [k]G) == 1` & `e_N(G, phi(G)) == 1`; unreduced Miller intermediate values yield ROC-AUC in `[0.47, 0.53]` and Miller–Madow `MI_bc <= 0.010` bits `[pcc:unverified]`.
- **P3.3 (Panel 3C — Non-Existence of `F_{p^2}` Distortion Maps):** `0/28` cold ordinary curves admit an `F_{p^2}` distortion map (`28/28` have all Weierstrass automorphisms `F_p`-rational and `E(F_{p^2})[N] == E(F_p)[N]`), contrasting `16/16` supersingular `k = 2` curves `[pcc:unverified]`.

## P4 — Panel 4: Live End-to-End Benchmarks & `secp256k1`
- `supersingular_k2_distortion_weil_subrho`: `64/64` verified (`16/16` curves), OLS `< 0.35` `[pcc:unverified]`.
- `ordinary_k3_type3_weil_pairing_verify`: `12/12` verified Type-3 vs `12/12` Verheul collapse `[pcc:unverified]`.
- `cold_ec_pollard_rho_w16_neg`: `112/112` verified across `28` cold curves (`12b..18b`), OLS slope in `[0.42, 0.58]`, `O(1)` RAM `[pcc:unverified]`.
- `cold_ec_weil_self_pairing_probe`: `0/28` cold solves (`100.0%` degenerate `== 1`) `[pcc:unverified]`.
- `cold_ec_distortion_search_probe`: `0/28` cold solves (`0/28` distortion maps) `[pcc:unverified]`.
- Live `secp256k1` 256-bit verification: `t != 0`, `k != 1..1000`, exact `[lambda]G == (beta*Gx, Gy)` `[pcc:unverified]`.

## P5 — Panel 5: Core Lean 4 Formalization
- `lean/VerheulDistortionWeilDegenEcWall.lean` compiles cleanly in `< 15 s` under `leanprover/lean4:v4.34.1` with `>= 120` public constructive theorems, `0 sorry`, zero custom axioms (`[propext, Quot.sound]` only), and zero `native_decide` `[pcc:unverified]`.

## Falsification Criteria
Any of the following would falsify the obstruction hypothesis:
1. Any cold ordinary prime-order curve (`p >= 17`) achieving `k = 2` or admitting an `F_{p^2}` distortion map with `e_N(G, psi(G)) != 1`.
2. Any ordinary curve endomorphism `phi` escaping `G_1 = E(F_p)[N]` (`e_N(G, phi(G)) != 1`).
3. Unreduced Miller intermediates leaking cold scalar bits above chance (`|AUC - 0.50| > 0.03` or `MI_bc > 0.02` bits across `28,000` points).
4. Any recovered discrete log failing `[k_rec]G == Q`.
