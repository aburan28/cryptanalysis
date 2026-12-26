# Preregistered Predictions: `PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Live Zero-Dep `F_p^*` `L_p[1/2]` Index Calculus vs `F_p^*` Pollard Rho (`18..34b`)

- **P1.1 (100% Verified Live `F_p^*` Solves):** Across all `9` safe primes (`18..34b`, `4` targets per prime = `36` targets per solver), `fpstar_ic_direct`, `fpstar_ic_ratrec`, and `fpstar_rho_w16` achieve `36/36` (`100.0%`) exact `g^{k_rec} == h mod p` verification [pcc:unverified].
- **P1.2 (Subexponential Downward Bending Slope):** Fitted OLS scaling slope `d log_2(ops) / d log_2(q)` over `18..34b` satisfies `slope in [0.22, 0.36]` (`<< 0.50`) for `fpstar_ic_ratrec` and `slope <= 0.38` (`<< 0.50`) for `fpstar_ic_direct`, with downward curvature (second-half `26..34b` slope strictly lower than `0.50`), whereas matched `fpstar_rho_w16` tracks `slope in [0.44, 0.56]` [pcc:unverified].
- **P1.3 (Decisive Live Sub-Rho Victory at `30..34b`):** By `30..34b`, live `F_p^*` `L_p[1/2]` index calculus beats matched `fpstar_rho_w16` by **`>= 5x`** (`fpstar_ic_direct` `~ 5x..12x` and `fpstar_ic_ratrec` `~ 10x..35x` in `ops`, and decisively faster in real wall-clock time as well) [pcc:unverified].

## Panel 2 — Dickman `rho(u)` Smoothness vs Coordinate-Factoring Mirage vs True `E(F_p)` Group Smoothness (`16..28b`)

- **P2.1 (`F_p^*` Constant Dickman `rho(u)` + 100% Homomorphism):** Across `16..28b` (`50,000` samples per prime), `F_p^*` `B = p^{1/u}`-smoothness converges tightly to constant `rho(2) = 0.3069`, `rho(3) = 0.0486`, `rho(4) = 0.00491` (`|OLS slope| <= 0.03` in `log_2 p`), with `140,000/140,000` (`100.0%`) exact multiplicative homomorphism `(g^a mod p)(g^b mod p) == g^{a+b} mod p` and `100.0%` smooth-factorization lift validity [pcc:unverified].
- **P2.2 (`E(F_p)` Coordinate-Factoring Mirage):** `x([k]G)` integer `B = p^{1/u}`-smoothness matches `F_p^*` Dickman density at **`ratio in [0.92, 1.08]`** (`max |Z| < 2.5` across all `21` `(b, u)` cells, `|OLS slope| <= 0.03`), YET across **`140,000` triples `(P, Q, P+Q)`**, multiplicative consistency `x(P + Q) == x(P)*x(Q) mod p` and additive consistency `x(P + Q) == x(P)+x(Q) mod p` stay at **`<= 0.01%`** (`~ 1/p` random coincidences only), and prime-divisor inheritance `Pr(ell | x(P+Q) | ell | gcd(x(P), x(Q)))` matches `1/ell` (`|Z| < 2.5`) — producing ZERO group relations [pcc:unverified].
- **P2.3 (Exponential Decay of True `E(F_p)` `m = 2` Group Smoothness):**
  - Existential `m = 2` group smoothness `Pr(P in FB_EC(B) + FB_EC(B))` decays exponentially in `log_2 p` for sub-rho bounds `u = 3` (`OLS slope in [-0.38, -0.28]`, theory `-1/3`) and `u = 4` (`OLS slope in [-0.56, -0.44]`, theory `-1/2`), falling `> 30x` below `rho(3)` and `> 100x` below `rho(4)` by `28b` (and collapsing steeply with `slope <= -0.60` at matched `L_p[1/2]` factor-base size) [pcc:unverified].
  - Random-pair `m = 2` split smoothness `(|FB_EC(B)|/N)^2 / 2` decays exponentially across all three `u in {2, 3, 4}` with OLS slopes matching `-(2 - 2/u)` (`-1.00, -1.333, -1.500`) within `+/- 0.05` [pcc:unverified].

## Panel 3 — Unified 4-Way Crossover Benchmark (`14..34b`)

- **P3.1 (Clean 3-Tier Complexity Hierarchy on One Chart):** Across `14..34b` (`100.0%` verified solves across all four live arms):
  - `F_p^*` `L_p[1/2]` IC bends downward (`slope <= 0.36`, crushing `F_p^*` rho above `~ 22..24b`).
  - `F_p^*` `W = 16` Pollard rho and `E(F_p)` `W = 16` Pollard rho both track `slope in [0.44, 0.56]` (`~ 0.50`).
  - `E(F_p)` `m = 2` table IC (`14..30b`+) tracks `slope in [0.62, 0.74]` (`~ 0.667`), diverging strictly above `E(F_p)` Pollard rho on every bit size `>= 16b` and losing by **`>= 25x`** at `30b` [pcc:unverified].

## Panel 4 — Zero-Dep Core Lean 4 Formalization

- **P4.1 (Formal Certification):** `lean/DickmanSmoothnessFpstarVsEcLift.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 65`** constructive proved theorems, `0 sorry`, `0` custom axioms, and no `native_decide` [pcc:unverified].
