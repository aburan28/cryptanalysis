# PREDICTIONS — PRIME-QUATERNION-DEURING-DISTORTION-VS-ORDINARY-FP-20261225

Preregistered quantitative predictions frozen in Commit 1 prior to code implementation and measurement. Every empirical target carries `[pcc:unverified]`.

## P1 — Panel 1: Supersingular `E_0` Quaternion Subring & Distortion Self-Pairing MOV Collapse (`12b..20b`)
- **Quaternion algebra exactness:** `100%` (`2,560/2,560`) exact `iota^2(P) == -P`, `pi^2(P) == [-p]P`, strict anti-commutativity `(iota o pi)(P) == -(pi o iota)(P)` (with `100%` `(iota o pi)(P) != (pi o iota)(P)`), and exact Euler 4-square norm action `(alpha_bar o alpha)(P) == [a^2 + b^2 + p(c^2 + d^2)]P` on `E_0(F_{p^2})`, plus `100%` (`640/640`) non-vacuous `pi^2(P) == [-p]P != P` on `E_0(F_{p^3}) \ E_0(F_p)` `[pcc:unverified]`.
- **Distortion self-pairing & live `Z[i]` MOV collapse:** `100%` (`1,280/1,280`) non-degenerate `e_N(P, iota(P)) != 1` (primitive `N`-th root of unity, exact bilinearity) and `100%` (`80/80`) verified `[k_rec]G == Q` live `Z[i]` MOV index-calculus solves achieving OLS exponent `alpha_mov < 0.35 << 0.50` (beating matched `E_0` `W = 16` `<-1>`-rho `alpha_ss_rho in [0.45, 0.55]` decisively at `18b..20b`) `[pcc:unverified]`.
- **Confidence:** `0.98` `[pcc:unverified]`.

## P2 — Panel 2: KLPT-Style Rank-`4` Quaternary Norm Solver via Cornacchia (`12b..24b`)
- **Quaternary smooth-norm solvability:** `100%` (`112/112`) smooth-target solvability across `28` supersingular primes `p == 3 mod 4` (`12b..24b`) in `<= 50` `(c, d)` trials per equation (mean `<= 15` trials, `O(polylog(p))`), with `100%` exact `a^2 + b^2 + p(c^2 + d^2) == M` and `100%` (`896/896`) live `E_0(F_{p^2})` endomorphism degree verification `(alpha_bar o alpha)(P) == [M]P` `[pcc:unverified]`.
- **Confidence:** `0.99` `[pcc:unverified]`.

## P3 — Panel 3A: Cold Ordinary Rank-`2` Endomorphism Degree Wall (`12b..20b`, `40` Curves)
- **Discriminant scaling:** Across `40` unfiltered cold ordinary prime-order `E(F_p)` curves (`12b..20b`), `|D_E| = 4 p - t_E^2` satisfies `OLS log_2 |D_E|` vs `log_2 p` slope in `[0.95, 1.05]` (`~1.00`), mean `|D_E|/p` in `[2.4, 3.6]` (matching exact Sato–Tate expectation `E[4 sin^2 theta] = 3.0`, with standard `P-256` / `secp256k1` reference curves having `|D_E|/p > 3.98` and low-trace subset `|D_E|/p > 3.5`) `[pcc:unverified]`.
- **Exact minimum degree wall:** Exhaustive search over `4 M = u^2 + |D_E| v^2` (`v != 0`) finds exact `0` non-scalar endomorphisms of degree `< |D_E| / 4` across `40/40` curves (`100%` exact lower bound), and `< 5%` hit rate on smooth power-of-two targets `M = 2^e in [128 p, 512 p]` in rank-`2` `Z[pi]` vs `100%` Cornacchia hit rate in rank-`4` `B_{p, infinity}` `[pcc:unverified]`.
- **Confidence:** `0.99` `[pcc:unverified]`.

## P4 — Panel 3B & 3C: Self-Pairing Annihilation & Live 4-Arm ECDLP Benchmarks (`12b..20b`)
- **Zero distortion & pairing collapse:** `100%` (`2,560/2,560`) exact `Frob_p(P) == P`, `0/40` non-trivial `F_p`-rational distortion maps, and `100%` (`1,280/1,280`) exact Weil self-pairing annihilation `e_N(P, [lambda]P) == 1` on ordinary `E(F_p)` using the same pairing engine verified `100%` non-degenerate on `E_0` `[pcc:unverified]`.
- **Live 4-arm ECDLP separation:** `100%` verified `[k_rec]G == Q` across all `360` solves (`80` `E_0` MOV, `80` `E_0` rho, `160` ordinary `W = 16` `<-1>`-rho, `40` ordinary `m = 2` `S_3` IC) and `100%` `S_3 == 0` on all IC relations; supersingular `E_0` `Z[i]` MOV (`alpha_mov < 0.35`) beats `E_0` rho (`alpha ~ 0.50`), whereas cold ordinary `m = 2` `S_3` IC (`alpha_ord_ic >= 0.65`) loses on `100%` (`20/20`) of tested curves to cold ordinary `W = 16` `<-1>`-rho (`alpha_ord_rho in [0.45, 0.55]`, `O(1)` RAM) `[pcc:unverified]`.
- **Confidence:** `0.98` `[pcc:unverified]`.

## P5 — Panel 4: Pure Core Lean 4 `v4.34.1` Formalization
- Zero-dep core Lean 4 (`v4.34.1`) builds in `< 15 s` with `>= 80` constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms only `[pcc:unverified]`.
- **Confidence:** `0.99` `[pcc:unverified]`.
