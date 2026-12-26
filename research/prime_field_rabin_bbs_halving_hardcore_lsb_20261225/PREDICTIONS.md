# Preregistered Predictions (`EXP-PRAB-001`)

Frozen prior to native compilation or execution on 2026-12-26 for `PRIME-RABIN-BBS-POINT-HALVING-HARDCORE-LSB-REDUCTION-EC-20261225` [pcc:unverified].

- **P1 (Panel 1 — Rabin Factoring & BBS Trapdoor Reversal Positive Control A):**
  - `24/24` (`100.0%`) Blum moduli (`24b..56b`) factor via the blind square-root oracle (`384/384` trials verified) with mean query count in `[1.6, 2.5]` and OLS slope of `log2(queries)` vs `log2(M)` in `[-0.08, 0.08]` (`<< 0.50`) [pcc:unverified].
  - `24/24` (`100.0%`) Blum moduli recover all `10` BBS backwards states exactly (`240/240` steps verified) [pcc:unverified].
  - Confidence: `0.99` [pcc:unverified].

- **P2 (Panel 2A — Prime-Order Exact & `N`-Free Quartic Algebraic Halving):**
  - `24,000/24,000` (`100.0%`) prime-order curve points satisfy `[2]([(N+1)/2]Q) == Q` [pcc:unverified].
  - `2,400/2,400` (`100.0%`) prime-order curve points yield `deg(gcd(f_Q, x^p - x)) == 1` and recover `x([(N+1)/2]Q)` without using `N`, whereas `400/400` (`100.0%`) doubled points on the `8` full-`2`-torsion control curves yield `deg == 4` [pcc:unverified].
  - Confidence: `0.99` [pcc:unverified].

- **P3 (Panel 2B — Exact & Noisy `LSB(k)`-Oracle Halving Reduction Positive Control B):**
  - Exact `100%` `LSB(k)` oracle recovers `96/96` (`100.0%`) targets across `12b..22b` with `[k_rec]G == Q` in exact `ceil(log2 N)` halvings (`OLS` slope of `log2(halvings)` vs `log2(N)` in `[0.03, 0.12] << 0.50`, beating matched `W = 16` Pollard rho by `> 100x` at `22b`) [pcc:unverified].
  - Noisy `80%` `LSB(k)` oracle amplified by `T = 75` randomized even shifts `Q_j + [2r]G` recovers `96/96` (`100.0%`) targets with `[k_rec]G == Q` and `OLS` slope `<= 0.15 << 0.50` [pcc:unverified].
  - Confidence: `0.98` [pcc:unverified].

- **P4 (Panel 3 — Cold Prime-Order `E(F_p)` Hardcore-Bit & Halving-Orbit Wall):**
  - All `28,000/28,000` cold targets (`28` curves, `12b..18b`) exhibit `100.0%` exact `8`-step halving-orbit reversibility (`224,000/224,000` checks) and `100.0%` unique quartic root rigidity (`28,000/28,000` `deg == 1`) [pcc:unverified].
  - All `4` coordinate predictors (`x mod 2`, `y mod 2`, Legendre `(x/p)`, `x([(N+1)/2]Q) mod 2`) plus cubic cofactor discriminant parity `Delta(c_Q) mod 2` sit at chance: global `AUC ∈ [0.49, 0.51]`, mean `MI_bc <= 0.002` bits, `0/28` curves leaking above `|Z| > 4.0` [pcc:unverified].
  - Plugging cold coordinate or discriminant predictors into the Panel 2B halving reduction recovers `0/28` cold curves (`0/112` targets) [pcc:unverified].
  - Confidence: `0.98` [pcc:unverified].

- **P5 (Panel 4 — Live Benchmarks & Panel 5 — Lean 4 Formalization):**
  - `cold_ec_pollard_rho_w16_neg` verifies `112/112` (`100.0%`) cold targets (`12b..18b`) in `O(1)` RAM with `OLS` slope in `[0.44, 0.56]`, contrasting sharply with Rabin (`OLS ~ 0.00`) and `LSB`-oracle halving (`OLS ~ 0.09 << 0.50`) while cold halving probes achieve `0/28` solves [pcc:unverified].
  - Zero-dep Core Lean 4 (`v4.34.1`) builds in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, and standard axioms `[propext, Quot.sound]` only [pcc:unverified].
  - Confidence: `0.99` [pcc:unverified].
