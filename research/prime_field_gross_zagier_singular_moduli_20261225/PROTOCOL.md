# Protocol: PRIME-GROSS-ZAGIER-SINGULAR-MODULI-EICHLER-DEURING-EC-20261225 (`EXP-PGZM-001`)

## 1. Research Question

The **Gross–Zagier Theorem (1985)** establishes that differences of CM singular moduli `|j(D_1) - j(D_2)|` factor exclusively into tiny smooth primes `p <= |D_1 D_2| / 4` at which both CM curves collide onto a weak **supersingular `j`-invariant** (`#E(F_p) = p + 1`, embedding degree `k = 2`, broken in subexponential time by MOV transfer), while the **Eichler–Deuring Mass Formula** governs the exact weighted count `sum_{E ss} 1/|Aut(E)| = (p - 1)/24` [pcc:unverified].

This preregistered 5-panel experiment asks whether singular-modulus `j`-collision, `j`-invariant modular proximity to supersingular, anomalous, or small-class-number Heegner curves, or Eichler–Deuring supersingular mass structure leaks **any** algorithmic or statistical weakness into cold prime-order `E(F_p)` ECDLP [pcc:unverified].

## 2. Frozen Inputs & Determinism

- All parameters and seeds are frozen in [SEEDS.json](SEEDS.json) prior to implementation (`master_seed = 2026122598`, `splitmix64`) [pcc:unverified].
- Zero-dependency Rust (`#![forbid(unsafe_code)]`, empty `[dependencies]` in `native/Cargo.toml`) executes Panels 1–4 deterministically in `< 5 s` wall time (`< 20 s` hard cap) [pcc:unverified].
- Zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) executes Panel 5 in `< 15 s` [pcc:unverified].
- Every empirical claim, bound, ratio, and exponent is tagged `[pcc:unverified]`; zero `PCC-*` IDs are minted.

## 3. Five-Panel Experimental Design

### Panel 1 — Exact Gross–Zagier Factorization Across All `36` Pairs of `h = 1` Heegner Singular Moduli (Positive Control A)

- Enumerate all `9` class-number-`1` Heegner discriminants `D in {-3, -4, -7, -8, -11, -19, -43, -67, -163}` and their exact integer singular moduli:
  `j(D) in {0, 1728, -3375, 8000, -32768, -884736, -884736000, -147197952000, -262537412640768000}` (`36` unordered pairs) [pcc:unverified].
- Factor every `|j(D_1) - j(D_2)|` completely into prime powers in `i128`:
  1. Verify `36/36` (`100.0%`) satisfy the exact Gross–Zagier smooth-prime bound `max_prime(|j(D_1) - j(D_2)|) <= |D_1 D_2| / 4` [pcc:unverified].
  2. Verify exact product reconstruction `prod p_i^{e_i} == |j(D_1) - j(D_2)|` for `36/36` pairs [pcc:unverified].
  3. For every odd prime `p >= 5` dividing any coprime pair `|j(D_1) - j(D_2)|` (`gcd(D_1, D_2) == 1`): verify `100.0%` satisfy Legendre/Kronecker non-splitting `(D_1 / p) != +1` and `(D_2 / p) != +1`, AND construct the reduced elliptic curve `E(j(D_1) mod p) / F_p` and compute its exact point count `#E(F_p)` to verify `100.0%` are **supersingular** (`#E(F_p) == p + 1`, Frobenius trace `t == 0`) [pcc:unverified].

### Panel 2 — Live Eichler–Deuring Mass Formula & Gross–Zagier Supersingular `k = 2` MOV Break (Positive Control B)

- **Panel 2A (Exact Eichler–Deuring Mass Formula across `16` primes `p in [101, 1009]`):**
  - Across `16` primes spanning all `4` residue classes mod `12` (`1, 5, 7, 11 mod 12`), build the Deuring–Igusa Hasse polynomial `H_p(lambda) = sum_{i=0}^{(p-1)/2} C((p-1)/2, i)^2 lambda^i mod p`, factor `H_p` completely over `F_{p^2}` via Cantor–Zassenhaus, map every root `lambda -> j(lambda) = 256 (lambda^2 - lambda + 1)^3 / (lambda^2 (lambda - 1)^2) in F_{p^2}`, deduplicate distinct supersingular `j`-invariants in `F_{p^2}` (partitioned into `F_p`-rational and `F_{p^2} \ F_p` conjugate pairs), cross-check every `F_p`-rational `j` by exact point count `#E_j(F_p) == p + 1`, and verify `16/16` (`100.0%`) exact cleared-denominator Eichler–Deuring mass identity:
    `12 * s_gen + 6 * s_1728 + 4 * s_0 == p - 1` (equivalently `sum_{j ss in F_{p^2}} 1/|Aut(E_j)| == (p - 1)/24`) [pcc:unverified].
- **Panel 2B (Live `k = 2` Sub-Rho MOV Break on `16` Supersingular Curves `12b..20b`):**
  - Construct `16` supersingular curves across `5` rungs (`12b: 4, 14b: 3, 16b: 3, 18b: 3, 20b: 3`) using Gross–Zagier singular moduli `j = 1728` (`y^2 = x^3 + x`, `p = 4*ell - 1 == 3 mod 4`) and `j = 0` (`y^2 = x^3 + 1`, `p = 12*ell - 1 == 11 mod 12`) with prime subgroup order `ell`.
  - Compute the live modified Tate pairing via Miller's algorithm with distortion map `phi` (`(-x, i*y)` for `j=1728`, `(omega*x, y)` for `j=0`) into `mu_ell subset T_2(F_p) subset F_{p^2}^*`, then solve the resulting `T_2(F_p)` discrete logarithm via live `Z[i]` 2D-Gauss-reduced Gaussian-prime index calculus.
  - Compare live ops and OLS scaling exponent (`log_2(ops)` vs `log_2(ell)`) against matched `W = 16` Pollard rho on the exact same `16` `(E, G, Q)` instances, verifying `16/16` exact `[k_rec]G == Q` recovery for both solvers and strictly sub-rho `OLS_mov < 0.32 << 0.50` [pcc:unverified].

### Panel 3 — Core Prime-Field Cold `E(F_p)` Zero-Supersingular & `j`-Proximity Independence Wall (`28` Cold Prime-Order Curves `12b..18b`)

- Generate `28` deterministic cold prime-order elliptic curves (`7` per rung across `12b, 14b, 16b, 18b`) by seeded random sampling of `(a, b)` with zero `j`-invariant filtering, requiring prime group order `N = #E(F_p)` (`N != p`).
- **Panel 3A (Zero Supersingular / Anomalous / Small-Heegner Overlap):**
  - Verify `0/28` are supersingular (`t == 0`), `0/28` are anomalous (`t == 1`), `0/28` match any `h = 1` Heegner `j`-invariant mod `p`, and `0/28` are roots of any of the `18` fundamental `h = 2` Hilbert class polynomials `H_D(j) mod p` (`D in {-15, -20, -24, -35, -40, -51, -52, -88, -91, -115, -123, -148, -187, -232, -235, -267, -403, -427}`) [pcc:unverified].
- **Panel 3B (Zero `j`-Proximity Correlation with ECDLP Hardness or `k` — `28` Curves, `28,000` Targets):**
  - Compute exact normalized modular `j`-distance `d_{j,Heeg}` to all `9` `h = 1` Heegner moduli AND exact normalized modular `j`-distance `d_{j,ss}` to the nearest `F_p`-rational supersingular `j`-invariant (enumerated via modular-isogeny BFS certified against the exact Delfs–Galbraith class-number formula).
  - Measure normalized Pollard-rho hardness `S_rho = mean_steps / sqrt(pi * N / 2)` across `4` targets/curve (`112` solves). Compute Pearson `r(d_{j,Heeg}, S_rho)`, `r(d_{j,ss}, S_rho)`, and Welch's two-sample `Z` between closest-half and farthest-half curves (`|Welch Z| < 2.0`) [pcc:unverified].
  - Across `1,000` targets/curve (`28,000` total `(k, Q = [k]G)` pairs), test `j`-proximity scalar-leakage features against `k mod 2`, computing ROC `AUC` and Miller–Madow bias-corrected mutual information `MI_bc` (`8`-bin quantile discretization) on all `28` curves [pcc:unverified].

### Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves + `16` Supersingular Controls)

- Benchmark four live routines on the frozen inputs:
  1. `gross_zagier_ss_k2_mov_subrho` (`16/16` verified, strictly sub-rho `OLS < 0.32 << 0.50`) [pcc:unverified].
  2. `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `OLS ~ 0.50`, `O(1)` RAM `< 2 KiB`) [pcc:unverified].
  3. `cold_ec_heegner_j_collision_probe` (`0/28` cold hits across `h=1, h=2`, supersingular, anomalous) [pcc:unverified].
  4. `cold_ec_j_proximity_predictor_probe` (`0/28` cold curves exhibiting above-chance `j`-proximity solves/leakage) [pcc:unverified].

### Panel 5 — Zero-Dependency Core Lean 4 Formalization (`>= 120` Constructive Theorems)

- Formalize in `lean/GrossZagierSingularModuliEcWall.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`):
  - Exact cube identities (`9`) and exact Gross–Zagier prime-power factorizations (`36`) + smooth-prime bound certificates `4 * max_prime <= |D_1 D_2|` (`36`) for all `36` `h = 1` pairs including `|j(-163) - j(-67)|` [pcc:unverified].
  - Unconditional Prime-Order Zero-Supersingular Theorem: for every odd prime `p >= 5`, `p + 1` is even and `> 2`, hence composite (`¬ Prime (p + 1)`) [pcc:unverified].
  - Exact Weierstrass `j`-invariant scaling invariance under `(a, b) -> (u^4 a, u^6 b)` and quadratic twists `(d^2 a, d^3 b)` over arbitrary `Int` [pcc:unverified].
  - Cleared-denominator Eichler–Deuring mass identity `12*s_gen + 6*s_1728 + 4*s_0 = p - 1` + mod-12 residue parity + concrete certificates for all `16` Panel 2A primes [pcc:unverified].
  - Generic `Omega(sqrt(N))` square-root wall and concrete `secp256k1` (`j = 0`, `p = 1 mod 3`, ordinary and non-supersingular) + `NIST P-256` certifications [pcc:unverified].

## 4. Invalidation & Stopping Rules

- Any failure in exact prime-power reconstruction, Deuring mass identity, Miller Tate bilinearity, `[k_rec]G == Q` verification, Delfs–Galbraith `F_p`-supersingular completeness, or Lean 4 axiom/sorry checks invalidates the run and halts promotion.
- Any timeout (`> 15 s` unit tests or `> 20 s` benchrec wall time) is treated as censored/invalid and fixed before commit.
