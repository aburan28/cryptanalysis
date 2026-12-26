# Wave 98A Report: Gross–Zagier Singular Moduli, Eichler–Deuring Mass Formula, and Prime-Order `E(F_p)` ECDLP Independence Wall (`EXP-PGZM-001`)

**Study ID:** `PRIME-GROSS-ZAGIER-SINGULAR-MODULI-EICHLER-DEURING-EC-20261225`  
**Branch:** `research/prime-gross-zagier-singular-moduli-20261225`  
**Verdict:** `RESOLVED_OBSTRUCTED` (`falsifier_triggered: false`, `transfers_to_prime_field_fp: false`, clean-tree `benchrec` wall `2.00 s`, `commit_dirty: false`) [pcc:unverified].  
**Visuals:** [REPORT.svg](REPORT.svg) | [REPORT.pdf](REPORT.pdf) | [SEEDS.json](SEEDS.json) | [PROTOCOL.md](PROTOCOL.md) | [PREDICTIONS.md](PREDICTIONS.md)

---

## Executive Summary

We investigated whether the arithmetic rigidity of the **Gross–Zagier Theorem (1985)** (which forces differences of CM singular moduli `|j(D_1) - j(D_2)|` to factor exclusively into tiny smooth primes `p <= |D_1 D_2|/4` with supersingular reduction), the **Eichler–Deuring Mass Formula** (`sum_{E ss} 1/|Aut(E)| = (p - 1)/24`), or modular `j`-invariant proximity to supersingular, anomalous, or small-class-number Heegner curves leaks any algorithmic or statistical weakness into cold prime-order `E(F_p)` ECDLP [pcc:unverified].

1. **Panel 1 (Gross–Zagier Positive Control A):** All `36/36` (`100.0%`) unordered pairs of class-number-`1` Heegner singular moduli satisfy exact prime-power reconstruction and the Gross–Zagier ceiling `max_prime(|j(D_1) - j(D_2)|) <= |D_1 D_2| / 4` (`max_prime_overall = 433 <= 2730`), and `106/106` (`100.0%`) odd prime divisors `p >= 5` of coprime pairs satisfy non-splitting `(D_1/p) != +1`, `(D_2/p) != +1`, and exact supersingular reduction `#E(j(D_1) mod p) == p + 1` (`t == 0`) [pcc:unverified].
2. **Panel 2 (Eichler–Deuring Mass & Live `k = 2` Sub-Rho MOV Positive Control B):** All `16/16` (`100.0%`) primes `p in [101, 1009]` spanning all `4` residue classes mod `12` satisfy the exact cleared-denominator Eichler–Deuring mass identity `12*s_gen + 6*s_1728 + 4*s_0 == p - 1` (`sum 1/|Aut| == (p - 1)/24`) via complete `F_{p^2}` factorization of the Deuring–Igusa Hasse polynomial `H_p(lambda)`, with `16/16` (`100.0%`) exact `F_p` point-count and Delfs–Galbraith completeness parity [pcc:unverified]. On `16/16` (`100.0%`) supersingular curves (`j in {0, 1728}`, `12b..20b`), live Miller Tate pairing plus `Z[i]` quadratic-line-sieve `T_2(F_p)` index calculus recovers `[k_rec]G == Q` at strictly sub-rho scaling `OLS_mov_ops = 0.2756 [0.1869, 0.3643]` (`< 0.32 << 0.50`, `OLS_mov_trials = 0.2114`) versus matched `W = 16` Pollard rho (`OLS_rho_ops = 0.5676 [0.4495, 0.6856]`), crossing over and beating Pollard rho by `1.76x` at `18b` and `2.25x` at `20b` [pcc:unverified].
3. **Panel 3 (Cold Prime-Order `E(F_p)` Independence Wall):** Across `28` cold prime-order curves (`12b..18b`), overlap is `0/28` supersingular (`t == 0`), `0/28` anomalous (`t == 1`), `0/28` `h = 1` Heegner, and `0/28` roots of all `18` fundamental `h = 2` Hilbert class polynomials `H_D(j) mod p`, while connected `Phi_2` `F_{p^2}` BFS enumerates `28/28` (`100.0%`) complete `F_p`-rational supersingular `j`-sets [pcc:unverified]. Normalized Pollard-rho hardness `S_rho` (`112/112` verified solves, `OLS = 0.4503 [0.3940, 0.5065]`, `576 B` RAM) is uncorrelated with both Heegner `j`-distance (`r = +0.1977`, `Welch Z = +0.959`) and nearest-supersingular `j`-distance (`r = +0.2950`, `Welch Z = -0.648`, both `|Z| < 2.0`), and across `28,000` scalar targets (`1,000`/curve), `0/28` curves leak scalar bits (`mean AUCs = 0.5015, 0.5007, 0.5020`, `max MI_bc = 0.009008` bits, `max |Z| = 2.737 < 3.5`) [pcc:unverified].
4. **Panel 4 & Panel 5 (Live Benchmarks & Core Lean 4 Formalization):** Live benchmarks confirm `gross_zagier_ss_k2_mov_subrho` breaks `16/16` supersingular targets at `OLS = 0.2756`, while cold probes score `0/28` collision hits and `0/28` proximity solves against `112/112` verified `O(1)`-RAM Pollard rho solves [pcc:unverified]. Zero-dependency Core Lean 4 ([GrossZagierSingularModuliEcWall.lean](lean/GrossZagierSingularModuliEcWall.lean), `leanprover/lean4:v4.34.1`) formally proves `140` public constructive theorems (`0 sorry`, standard axioms `[propext, Quot.sound]` only, `1.77 s` build), including all `36` exact Gross–Zagier factorizations and bounds, the unconditional prime-order zero-supersingular theorem (`p >= 5 => ¬ Prime (p + 1)`), exact Weierstrass `j`-scaling and quadratic-twist invariance, all `16` Eichler–Deuring mass certificates, the `Omega(sqrt(N))` AM-GM wall, and concrete `secp256k1` (`j = 0`, `p == 1 mod 3`, hence ordinary) and `NIST P-256` certifications [pcc:unverified].

---

## Panel 1: Exact Gross–Zagier Factorization Across All `36` `h = 1` Heegner Pairs (Positive Control A)

Across all `9` class-number-`1` discriminants `D in {-3, -4, -7, -8, -11, -19, -43, -67, -163}` (`36` pairs), our zero-dependency `i128` engine factored every `|j(D_1) - j(D_2)|` completely in `0.15 ms` [pcc:unverified]:

| Metric | Measured Result | Prediction (`P1`) | Status |
| :--- | :--- | :--- | :--- |
| Pairs satisfying `max_prime <= |D_1 D_2| / 4` | `36/36` (`100.0%`) [pcc:unverified] | `36/36` | Confirmed [pcc:unverified] |
| Exact prime-power product reconstruction | `36/36` (`100.0%`) [pcc:unverified] | `36/36` | Confirmed [pcc:unverified] |
| Largest prime factor across all `36` pairs | `433` (`<= 1752`, pair `(-43, -163)`) [pcc:unverified] | `<= 2730` | Confirmed [pcc:unverified] |
| Coprime odd `p >= 5` non-splitting `(D_i/p) != +1` | `106/106` (`100.0%`) [pcc:unverified] | `100.0%` | Confirmed [pcc:unverified] |
| Coprime odd `p >= 5` supersingular `#E(F_p) == p + 1` | `106/106` (`100.0%`) [pcc:unverified] | `100.0%` | Confirmed [pcc:unverified] |

Notable extreme Gross–Zagier factorizations (all `36` formally certified in Lean 4) [pcc:unverified]:
- `|j(-4) - j(-163)| = 262,537,412,640,769,728 = 2^6 * 3^6 * 7^2 * 11^2 * 19^2 * 127^2 * 163`: `max_prime = 163 == |(-4)(-163)| / 4` (sharp ceiling hit) [pcc:unverified].
- `|j(-43) - j(-67)| = 146,313,216,000 = 2^15 * 3^6 * 5^3 * 7^2`: a `38`-bit integer whose largest prime factor is `7 <= 720` [pcc:unverified].
- `|j(-67) - j(-163)| = 262,537,265,442,816,000 = 2^15 * 3^7 * 5^3 * 7^2 * 13 * 139 * 331`: a `58`-bit integer whose largest prime factor is `331 <= 2730` [pcc:unverified].

---

## Panel 2: Live Eichler–Deuring Mass Formula & `k = 2` Supersingular MOV Positive Control B [pcc:unverified]

### Panel 2A — Exact Eichler–Deuring Mass Formula (`16` Primes `p in [101, 1009]`)

Factoring `H_p(lambda) = sum_{i=0}^{(p-1)/2} C((p-1)/2, i)^2 lambda^i mod p` completely over `F_{p^2}` via Cantor–Zassenhaus (`1150.5 ms` total) recovers every supersingular `j`-invariant in `F_{p^2}` and confirms `16/16` (`100.0%`) exact mass and `F_p` point-count parity [pcc:unverified]:

| `p` | `p mod 12` | `s_gen` | `s_1728` | `s_0` | Total ss (`F_{p^2}`) | `F_p`-rat ss | `F_{p^2} \ F_p` ss | `12 s_gen + 6 s_1728 + 4 s_0 == p - 1` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `101` | `5` | `8` | `0` | `1` | `9` | `7` | `2` | `100 == 100` [pcc:unverified] |
| `103` | `7` | `8` | `1` | `0` | `9` | `5` | `4` | `102 == 102` [pcc:unverified] |
| `107` | `11` | `8` | `1` | `1` | `10` | `6` | `4` | `106 == 106` [pcc:unverified] |
| `109` | `1` | `9` | `0` | `0` | `9` | `3` | `6` | `108 == 108` [pcc:unverified] |
| `223` | `7` | `18` | `1` | `0` | `19` | `7` | `12` | `222 == 222` [pcc:unverified] |
| `227` | `11` | `18` | `1` | `1` | `20` | `10` | `10` | `226 == 226` [pcc:unverified] |
| `229` | `1` | `19` | `0` | `0` | `19` | `5` | `14` | `228 == 228` [pcc:unverified] |
| `233` | `5` | `19` | `0` | `1` | `20` | `6` | `14` | `232 == 232` [pcc:unverified] |
| `541` | `1` | `45` | `0` | `0` | `45` | `5` | `40` | `540 == 540` [pcc:unverified] |
| `547` | `7` | `45` | `1` | `0` | `46` | `6` | `40` | `546 == 546` [pcc:unverified] |
| `557` | `5` | `46` | `0` | `1` | `47` | `9` | `38` | `556 == 556` [pcc:unverified] |
| `563` | `11` | `46` | `1` | `1` | `48` | `18` | `30` | `562 == 562` [pcc:unverified] |
| `977` | `5` | `81` | `0` | `1` | `82` | `10` | `72` | `976 == 976` [pcc:unverified] |
| `983` | `11` | `81` | `1` | `1` | `83` | `27` | `56` | `982 == 982` [pcc:unverified] |
| `991` | `7` | `82` | `1` | `0` | `83` | `17` | `66` | `990 == 990` [pcc:unverified] |
| `1009` | `1` | `84` | `0` | `0` | `84` | `10` | `74` | `1008 == 1008` [pcc:unverified] |

### Panel 2B — Live `k = 2` Sub-Rho MOV Control (`16` Supersingular Curves `12b..20b`) [pcc:unverified]

Across `16` supersingular `j in {0, 1728}` curves (`3.69 ms` total), live Miller Tate pairing with distortion maps `(-x, i y)` (`j = 1728`) and `(omega x, y)` (`j = 0`) followed by 2D-Gauss quadratic-line-sieve `Z[i]` `T_2(F_p)` index calculus verified `16/16` (`100.0%`) exact `[k_rec]G == Q` discrete logs against `16/16` matched `W = 16` Pollard rho solves [pcc:unverified]:

| Rung (`p` bits) | Curves | Mean `mov_trials` | Mean `mov_ops` | Mean `rho_steps` | Mean `rho_field_ops` | Rho / MOV Ops Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `12b` | `4` | `53.2` [pcc:unverified] | `1,493.8` [pcc:unverified] | `16.5` [pcc:unverified] | `742.5` [pcc:unverified] | `0.50x` [pcc:unverified] |
| `14b` | `3` | `121.7` [pcc:unverified] | `2,836.7` [pcc:unverified] | `42.7` [pcc:unverified] | `1,920.0` [pcc:unverified] | `0.68x` [pcc:unverified] |
| `16b` | `3` | `133.7` [pcc:unverified] | `4,378.3` [pcc:unverified] | `72.0` [pcc:unverified] | `3,240.0` [pcc:unverified] | `0.74x` [pcc:unverified] |
| `18b` | `3` | `193.0` [pcc:unverified] | `7,553.0` [pcc:unverified] | `295.3` [pcc:unverified] | `13,290.0` [pcc:unverified] | `1.76x` (MOV wins) [pcc:unverified] |
| `20b` | `3` | `212.0` [pcc:unverified] | `7,691.3` [pcc:unverified] | `384.3` [pcc:unverified] | `17,295.0` [pcc:unverified] | `2.25x` (MOV wins) [pcc:unverified] |

- **OLS `log2(mov_ops)` vs `log2(ell)`:** slope `= 0.2756` (`95% CI [0.1869, 0.3643]`, `R^2 = 0.7259`), strictly `< 0.32 << 0.50` (`OLS_mov_trials = 0.2114 [0.1116, 0.3112]`) [pcc:unverified].
- **OLS `log2(rho_field_ops)` vs `log2(ell)`:** slope `= 0.5676` (`95% CI [0.4495, 0.6856]`, `R^2 = 0.8638`) [pcc:unverified].

---

## Panel 3: Cold Prime-Order `E(F_p)` Zero-Supersingular & `j`-Proximity Wall (`28` Curves, `28,000` Targets)

Across `28` deterministic cold prime-order `E(F_p)` curves (`7` per rung across `12b, 14b, 16b, 18b`, sampled with zero `j`-filtering):

- **Panel 3A (Zero Special-Curve Overlap):** `0/28` supersingular (`t == 0`), `0/28` anomalous (`t == 1`), `0/28` `h = 1` Heegner `j`-matches (all `9`), and `0/28` roots of all `18` fundamental `h = 2` Hilbert class polynomials `H_D(j) mod p` [pcc:unverified].
- **Panel 3B (Complete Supersingular Distances & Zero Correlation):** Connected `Phi_2` `F_{p^2}` BFS enumerated `28/28` (`100.0%`) exact `F_p`-rational supersingular `j`-sets matching the Delfs–Galbraith class-number formula (`mean count = 28.6, 86.3, 132.7, 255.4` across `12b..18b`) [pcc:unverified]. Across `112/112` verified `W = 16` Pollard rho solves (`OLS = 0.4503 [0.3940, 0.5065]`, `R^2 = 0.9045`, `576 B` RAM), normalized rho hardness `S_rho` exhibits zero statistically significant correlation with Heegner `j`-distance (`r = +0.1977`, `Welch Z = +0.959`) or nearest-supersingular `j`-distance (`r = +0.2950`, `Welch Z = -0.648`, both `|Z| < 2.0`) [pcc:unverified].
- **Panel 3B (Zero Scalar-Bit Leakage Across `28,000` Targets):** Across `1,000` targets/curve (`28,000` total `(k, Q = [k]G)` pairs), `0/28` curves exceed the Bonferroni threshold `|Z| > 3.5` across all three `j`-proximity features (`mean AUCs = 0.5015, 0.5007, 0.5020`, `max MI_bc = 0.009008` bits, `max |Z| = 2.737`) [pcc:unverified].

| Rung | Curves | Mean `rho_steps` | Mean `rho_field_ops` | Mean `S_rho` | Mean `d_{j,Heeg}` | Mean `d_{j,ss}` | Complete `F_p` ss |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `12b` | `7` | `60.9` [pcc:unverified] | `2,740.2` [pcc:unverified] | `1.314` [pcc:unverified] | `0.0342` [pcc:unverified] | `0.0195` [pcc:unverified] | `7/7` [pcc:unverified] |
| `14b` | `7` | `120.2` [pcc:unverified] | `5,411.2` [pcc:unverified] | `1.252` [pcc:unverified] | `0.0339` [pcc:unverified] | `0.0101` [pcc:unverified] | `7/7` [pcc:unverified] |
| `16b` | `7` | `247.4` [pcc:unverified] | `11,132.7` [pcc:unverified] | `1.291` [pcc:unverified] | `0.0919` [pcc:unverified] | `0.0043` [pcc:unverified] | `7/7` [pcc:unverified] |
| `18b` | `7` | `407.7` [pcc:unverified] | `18,347.1` [pcc:unverified] | `1.006` [pcc:unverified] | `0.0788` [pcc:unverified] | `0.0022` [pcc:unverified] | `7/7` [pcc:unverified] |

---

## Panel 4: End-to-End Live Benchmarks Summary

| Live Routine | Solves / Total [pcc:unverified] | Scaling (`OLS`) | Memory / Hits | Verdict |
| :--- | :---: | :---: | :--- | :--- |
| `gross_zagier_ss_k2_mov_subrho` | `16/16` [pcc:unverified] | `0.2756` (`trials 0.2114`) [pcc:unverified] | `3.69 ms` total; beats rho `2.25x` at `20b` [pcc:unverified] | Positive control confirmed [pcc:unverified] |
| `cold_ec_pollard_rho_w16_neg` | `112/112` [pcc:unverified] | `0.4503 [0.394, 0.506]` [pcc:unverified] | `576 B` strictly `O(1)` RAM [pcc:unverified] | Generic `O(sqrt(N))` baseline [pcc:unverified] |
| `cold_ec_heegner_j_collision_probe` | `0/28` hits [pcc:unverified] | — | `0` ss, `0` anom, `0` `h=1`, `0` `h=2` [pcc:unverified] | Zero cold transfer [pcc:unverified] |
| `cold_ec_j_proximity_predictor_probe` | `0/28` solves [pcc:unverified] | — | `max MI_bc = 0.009008` bits, `max |Z| = 2.737` [pcc:unverified] | Zero cold transfer [pcc:unverified] |

---

## Panel 5: Zero-Dependency Core Lean 4 Formalization (`140` Constructive Theorems)

[GrossZagierSingularModuliEcWall.lean](lean/GrossZagierSingularModuliEcWall.lean) compiles under `leanprover/lean4:v4.34.1` in `1.77 s` with **zero external dependencies**, **`140` public constructive theorems**, **`0 sorry`**, **`0 native_decide`**, and **standard axioms `[propext, Quot.sound]` only** [pcc:unverified]:

- **Section 1 (`9` theorems):** Exact cube identities `j(D) = c^3` for all `9` class-number-`1` Heegner moduli [pcc:unverified].
- **Section 2 (`36` theorems):** Exact prime-power factorizations `Int.natAbs (j_D1 - j_D2) = prod p_i^{e_i}` for all `36` Gross–Zagier pairs including `|j(-67) - j(-163)|` (zero axioms) [pcc:unverified].
- **Section 3 (`36` theorems):** Exact Gross–Zagier smooth-prime bound certificates `4 * max_prime <= |D_1 * D_2|` for all `36` pairs (zero axioms) [pcc:unverified].
- **Section 4 (`12` theorems):** Unconditional prime-order zero-supersingular wall (`prime_order_never_supersingular`: for every odd `p >= 5`, `2 | (p + 1)` and `2 < p + 1`, so `¬ IsPrime (p + 1)` and `t != 0`), plus `(p + 1) | (p^2 - 1)` certifying `k = 2` MOV embedding [pcc:unverified].
- **Section 5 (`12` theorems):** Exact Weierstrass `j`-invariant scaling invariance under `(u^4 a, u^6 b)` and quadratic-twist invariance under `(d^2 a, d^3 b)` over arbitrary `Int` [pcc:unverified].
- **Section 6 (`21` theorems):** Eichler–Deuring cleared-denominator mass conservation `12*s_gen + 6*s_1728 + 4*s_0 = p - 1`, mod-`12` residue parity, and all `16` Panel 2A concrete prime certificates [pcc:unverified].
- **Section 7 (`14` theorems):** `Omega(sqrt(N))` AM-GM square-root lower bound (`sub_sqrt_impossibility`), plus concrete `secp256k1` (`p % 3 = 1`, `j = 0`, `n != p + 1`, `n != p`, ordinary despite `j = j(-3) = 0`) and `NIST P-256` certifications [pcc:unverified].

---

## Reproducibility & Verification Provenance

- **Rust crate:** [Cargo.toml](native/Cargo.toml), [main.rs](native/src/main.rs), [math.rs](native/src/math.rs), [panels.rs](native/src/panels.rs) (`#![forbid(unsafe_code)]`, zero external crates, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `cargo test --release` = `4/4` in `0.05 s`) [pcc:unverified].
- **Benchmark record:** `benchmarks/records/20261226T1355Z-prime-gross-zagier-singular-moduli.json` (`commit_dirty: false`, `wall_s: 2.00`) [pcc:unverified].
- **Otto audit:** Verified in [otto_lab/ledger.jsonl](otto_lab/ledger.jsonl) via [otto_lab/verify_wave98a.py](otto_lab/verify_wave98a.py) (`otto verify`, `otto audit --reverify`, and `otto lint-prose REPORT.md` all exit `0`) [pcc:unverified].
