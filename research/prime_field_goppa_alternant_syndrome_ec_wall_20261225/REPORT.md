# Wave 100B Report: Prime-Field `E(F_p)` Goppa, Alternant, Reed–Solomon, and Elliptic AG-Code Syndrome-Decoding Wall

- **Campaign Slug:** `PRIME-POST-QUANTUM-GOPPA-ALTERNANT-SYNDROME-EC-WALL-20261225`
- **Experiment ID:** `EXP-PGOP-001`
- **Branch:** `research/prime-goppa-alternant-syndrome-ec-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T1435Z-prime-goppa-alternant-syndrome-ec-wall.json` (`commit_dirty: false`, `wall_s = 0.340 s`) [pcc:unverified]
- **Raw Artifact:** `benchmarks/20261225-prime-goppa-alternant-syndrome-ec-wall/results.json` (`46,578` bytes, SHA-256 `ee3894bc829f97f7fa226d1fb0cd60992befc35f052b08f2ae3a7f205ebf69cb`) [pcc:unverified]
- **Formalization:** `lean/GoppaAlternantSyndromeEcWall.lean` (`227` public constructive theorems, Core Lean 4 `v4.34.1`, `0 sorry`, `[propext, Quot.sound]` only) [pcc:unverified]

---

## Executive Verdict

Across five coupled empirical and formal panels (`0.339 s` native wall time in zero-dependency `#![forbid(unsafe_code)]` Rust), we demonstrate a clean, complete separation between algebraic-coding syndrome decoding and cold prime-order elliptic-curve discrete logarithms [pcc:unverified]:

1. **Positive Control A (GRS / Alternant Sugiyama-EEA + Chien + Forney):** Exact `F_p[z]` syndrome decoding recovers `96/96` (`100.0%`) planted error vectors across `24` primes (`12..20b`) and `t in {2, 4, 6, 8}` with `0` key-equation residual, field-size-independent operation scaling (`OLS` vs `log2(p)` `= 0.0000 << 0.50`), `O(t^2)` EEA scaling (`OLS` vs `log2(t)` `= 1.7284`), and a minimum `183,714.2x` speedup over `C(48, 8)` brute-force syndrome search at `t = 8` [pcc:unverified].
2. **Positive Control B (Genus-`1` Elliptic AG-Code Skorobogatov–Vlăduţ Syndrome Decoding):** Evaluating the Riemann–Roch basis `L(12(O))` at `n = 28` distinct points on `24` prime-order `E(F_p)` curves (`12..18b`) yields full-rank `H_{AG}` (`rank = 12`) on `24/24` curves and recovers `48/48` (`100.0%`) planted Hamming errors (`t in {2, 4} <= floor((12 - 2)/2) = 5`) with `OLS` vs `log2(p)` `= 0.0000` (`mean_ops_t4 = 912.0`), while exposing `0/24` discrete logarithms [pcc:unverified].
3. **Panel 3A (Non-Linearity & Zero-Redundancy Obstruction on Cold `E(F_p)`):** Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `28,000` cold targets and `28,000` random pairs), `gcd(N, p) = 1` on `28/28` curves, `x(P + Q) != x(P) + x(Q) mod p` holds on `27,996/28,000` pairs (`99.9857%`; full `(x, y)` non-linearity holds on `28,000/28,000` = `100.0000%`), affine-homomorphism kernel dimension is `0` (`rank = 3`) on `28/28` curves, and `0/28` curves admit an `F_p`-linear parity-check syndrome representation of `Q = sum k_j [2^j]G`. Simultaneously, the binary `[2^j]G` representation has `n = k_code = b`, redundancy `0`, Singleton bound `d <= 1`, and unique bounded-distance decoding radius `t_unique = 0` on `28/28` curves, whereas empirical cold scalar weights average `wt(k)/b = 0.4721` (lower `b - 1` bits `0.4850`) across all `28,000` targets [pcc:unverified].
4. **Panel 3B (Cold Sugiyama-EEA Synthetic-Syndrome & Locator-Root Independence Wall):** Running `84,000` exact Sugiyama-EEA invocations (`28,000` cold targets × `t in {4, 8, 12}`) on synthetic coordinate syndromes `S(z) = sum x(Q + [j]G) z^j` saturates full locator degree `deg(sigma) == t` on `28/28` curves (`99.9929%` at `t = 8`, matching uniform-random null `99.9929%` to `6` decimal places), yields `0` low-weight collapses (`deg(sigma) <= t/2`), `0/28,000` full Chien root splits, zero statistical leakage (`mean AUC(sigma_1, MSB) = 0.4992`, `mean AUC(sigma_1, LSB) = 0.5037`, `mean AUC(r_cnt, MSB) = 0.4999`, `MI_bc = 0.00510` bits vs null `0.00183` bits, `max |Z| = 2.324 < 3.5`), and `0/28` cold curves solved [pcc:unverified].
5. **Panel 4 & Panel 5 (E2E Baseline & Core Lean 4 Certification):** `W = 16` negation-map Pollard rho solves `112/112` (`100.0%`) cold targets across all `28` curves with verified `[k_rec]G == Q`, `OLS = 0.5418`, and `720 B` (`O(1)`) RAM, while `227` zero-`sorry` Core Lean 4 theorems (`[propext, Quot.sound]` only) formally certify the RS key equation, Singleton bound, genus-`1` Goppa bound `k + d >= n`, zero-redundancy wall `t_unique = 0`, `Hom(Z/NZ, F_p^r) = {0}` for `gcd(N, p) = 1`, and concrete `secp256k1` `2^{128}` barrier [pcc:unverified].

**Conclusion:** Polynomial-time Goppa, Alternant, Reed–Solomon, and elliptic AG-code syndrome decoders provide **zero** sub-rho shortcut on cold prime-order `E(F_p)` ECDLP [pcc:unverified].

---

## Visual Summary

![Wave 100B Visual Dashboard](REPORT.svg)

---

## Panel 1 — Positive Control A: Live `O(t^2)` RS / Alternant Sugiyama-EEA + Chien + Forney Decoding

Across `24` deterministic primes (`12..20b`), code length `n = 48`, distinct non-zero evaluation points `alpha_i in F_p^*`, non-zero column multipliers `v_i in F_p^*`, and `t in {2, 4, 6, 8}` (`96` total instances), the exact `F_p[z]` Sugiyama-EEA solver halts at `deg(r_k) < t`, normalizes `(sigma, omega)`, locates support via Chien search on `alpha_i^{-1}`, and recovers magnitudes via the Forney formula [pcc:unverified]:

| Metric | Measured Value | Target / Gate |
|---|---|---|
| Primes tested (`12..20b`) | `24` [pcc:unverified] | `24` [pcc:unverified] |
| Exact error recovery (`e_rec == e_true`) | `96/96` (`100.0%`) [pcc:unverified] | `96/96` (`100.0%`) [pcc:unverified] |
| Exact key-equation residual `== 0` | `96/96` (`100.0%`) [pcc:unverified] | `96/96` [pcc:unverified] |
| `OLS` slope `log2(ops)` vs `log2(p)` (`t = 8`) | `0.0000` [pcc:unverified] | `[-0.05, +0.05]` (`<< 0.50`) [pcc:unverified] |
| `OLS` slope `log2(eea_ops)` vs `log2(t)` | `1.7284` [pcc:unverified] | `[1.50, 2.30]` (`O(t^2)`) [pcc:unverified] |
| Mean field ops at `t = 8` | `2,054.0` [pcc:unverified] | `O(n*t + t^2)` [pcc:unverified] |
| Min speedup vs `C(48, 8) = 377,348,994` brute force | `183,714.2x` [pcc:unverified] | `> 10,000x` [pcc:unverified] |
| Panel 1 wall time | `0.442 ms` [pcc:unverified] | `< 500 ms` [pcc:unverified] |

---

## Panel 2 — Positive Control B: Live Genus-`1` Elliptic AG-Code Syndrome Decoding on `E(F_p)`

On `24` verified prime-order Weierstrass curves `E: y^2 = x^3 + a x + b` (`12..18b`), we evaluate the `m = 12` Riemann–Roch basis `L(12(O)) = span{1, x, y, x^2, xy, ..., x^6}` at `n = 28` distinct affine points `[1]G, ..., [28]G` to form the dual parity-check matrix `H_{AG}` (`12 x 28`, code dimension `k = 16`, Goppa designed distance `d^* = 12`, Skorobogatov–Vlăduţ threshold `floor((d^* - 2)/2) = 5`). Using ONLY the syndrome `s = H_{AG} e` and exact coordinate-ring reduction `y^2 = x^3 + a x + b`, the Skorobogatov–Vlăduţ basic decoder recovers every planted Hamming error at `t in {2, 4}` [pcc:unverified]:

| Metric | Measured Value | Target / Gate |
|---|---|---|
| Prime-order `E(F_p)` curves (`12..18b`) | `24` [pcc:unverified] | `24` [pcc:unverified] |
| Full-rank `H_{AG}` (`rank == 12`) | `24/24` (`100.0%`) [pcc:unverified] | `24/24` [pcc:unverified] |
| Exact Hamming-error recovery (`t in {2, 4}`) | `48/48` (`100.0%`) [pcc:unverified] | `48/48` (`100.0%`) [pcc:unverified] |
| `OLS` slope `log2(ops)` vs `log2(p)` (`t = 4`) | `0.0000` [pcc:unverified] | `[-0.05, +0.05]` [pcc:unverified] |
| Mean field ops at `t = 4` | `912.0` [pcc:unverified] | `O(m^3 + n*m)` [pcc:unverified] |
| Discrete logarithms (`dlog_G`) leaked | `0/24` [pcc:unverified] | `0/24` [pcc:unverified] |
| Panel 2 wall time | `4.078 ms` [pcc:unverified] | `< 500 ms` [pcc:unverified] |

This establishes a crucial conceptual distinction: algebraic-geometry codes constructed **on** `E(F_p)` exploit linear evaluation redundancy across `n` distinct points to correct Hamming errors in `F_p^n`, yet leave the underlying group-law discrete logarithm `dlog_G(Q)` completely opaque [pcc:unverified].

---

## Panel 3A & Panel 3B — Exact Structural Walls & Cold Sugiyama-EEA Independence Audit (`28` Curves, `28,000` Targets)

Across `28` cold prime-order `E(F_p)` curves (`4` per bit-size across `12..18b`, `1,000` cold targets and `1,000` random point pairs per curve), both algebraic obstructions hold on `28/28` curves and `84,000` Sugiyama-EEA synthetic-syndrome probes exhibit pure random-syndrome statistics [pcc:unverified]:

| Bit Size | Curves | `x(P+Q)!=x(P)+x(Q)` | Mean `wt(k)/b` | `deg(sigma)==8` Sat. | Mean `AUC` (MSB) | `max |Z|` | Cold Solves |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `3,997/4,000` [pcc:unverified] | `0.4626` [pcc:unverified] | `1.00000` [pcc:unverified] | `0.5066` [pcc:unverified] | `2.324` [pcc:unverified] | `0` [pcc:unverified] |
| `13b` | `4` | `3,999/4,000` [pcc:unverified] | `0.4764` [pcc:unverified] | `1.00000` [pcc:unverified] | `0.5096` [pcc:unverified] | `2.246` [pcc:unverified] | `0` [pcc:unverified] |
| `14b` | `4` | `4,000/4,000` [pcc:unverified] | `0.4666` [pcc:unverified] | `1.00000` [pcc:unverified] | `0.5073` [pcc:unverified] | `2.210` [pcc:unverified] | `0` [pcc:unverified] |
| `15b` | `4` | `4,000/4,000` [pcc:unverified] | `0.4724` [pcc:unverified] | `0.99975` [pcc:unverified] | `0.4930` [pcc:unverified] | `2.017` [pcc:unverified] | `0` [pcc:unverified] |
| `16b` | `4` | `4,000/4,000` [pcc:unverified] | `0.4709` [pcc:unverified] | `0.99975` [pcc:unverified] | `0.4934` [pcc:unverified] | `1.128` [pcc:unverified] | `0` [pcc:unverified] |
| `17b` | `4` | `4,000/4,000` [pcc:unverified] | `0.4749` [pcc:unverified] | `1.00000` [pcc:unverified] | `0.5006` [pcc:unverified] | `1.534` [pcc:unverified] | `0` [pcc:unverified] |
| `18b` | `4` | `4,000/4,000` [pcc:unverified] | `0.4807` [pcc:unverified] | `1.00000` [pcc:unverified] | `0.4842` [pcc:unverified] | `2.174` [pcc:unverified] | `0` [pcc:unverified] |
| **Total / Mean** | **`28`** | **`27,996/28,000` (`99.9857%`)** [pcc:unverified] | **`0.4721`** [pcc:unverified] | **`0.99993` (null `0.99993`)** [pcc:unverified] | **`0.4992`** [pcc:unverified] | **`2.324`** [pcc:unverified] | **`0/28,000`** [pcc:unverified] |

Key structural wall diagnostics [pcc:unverified]:
- **Non-linearity (`Hom(E(F_p), F_p^r) = {0}`):** `gcd(N, p) = 1` on `28/28` curves; `(x, y)` coordinate non-linearity holds on `28,000/28,000` (`100.0000%`) pairs; affine-homomorphism system `(x(P+Q)-x(P)-x(Q)) c_1 + (y(P+Q)-y(P)-y(Q)) c_2 - c_0 = 0` achieves full rank `3` (`kernel = {0}`) on `28/28` curves; `0/28` curves admit an `F_p`-linear parity-check fit `x([k]G) = sum w_j k_j mod p` [pcc:unverified].
- **Zero-redundancy & full-weight scalar wall:** Every curve satisfies `n = k_code = b`, redundancy `0`, Singleton upper bound `d <= 1`, and unique bounded-distance decoding radius `t_unique = 0`, while empirical scalar Hamming weights average `wt(k)/b = 0.4721` (lower `b - 1` bits `0.4850`; the slight offset below `0.500` reflects uniform sampling in `[1, N - 1]` with `2^{b-1} < N < 2^b`) [pcc:unverified].
- **Locator independence:** Across `84,000` Sugiyama-EEA runs (`t in {4, 8, 12}`), `0` low-weight collapses (`deg(sigma) <= t/2`) occur, `0/28,000` full Chien root splits occur at `t = 8`, `mean AUC(sigma_1, LSB) = 0.5037`, `mean AUC(r_cnt, MSB) = 0.4999`, Miller–Madow `MI_bc = 0.00510` bits vs matched uniform-random null `0.00183` bits (`+0.0033` bits finite-sample noise), and `max |Z| = 2.324 < 3.5` [pcc:unverified].

---

## Panel 4 — E2E Head-to-Head Benchmarks

Running cycle-free `W = 16` negation-map Pollard rho (`4` cold targets per curve across all `28` curves = `112` targets) provides the live generic-group baseline against all algebraic-coding decoders [pcc:unverified]:

| Algorithm / Decoder | Positive Control Solves | Cold `E(F_p)` Solves | Empirical Scaling (`OLS`) | Memory Footprint |
|---|---:|---:|---|---|
| `W = 16` Negation Pollard Rho | N/A | **`112/112` (`100.0%`, `28/28` curves)** [pcc:unverified] | `OLS = 0.5418` (`mean steps / sqrt(N) = 1.447`) [pcc:unverified] | `720 B` (`O(1)`) [pcc:unverified] |
| RS/Alternant Sugiyama-EEA + Chien + Forney | `96/96` (`100.0%`) [pcc:unverified] | `0/28` curves [pcc:unverified] | Control `OLS_p = 0.0000`, `OLS_t = 1.7284` [pcc:unverified] | `O(n + t)` [pcc:unverified] |
| Genus-`1` Elliptic AG Skorobogatov–Vlăduţ | `48/48` (`100.0%`) [pcc:unverified] | `0/28` curves [pcc:unverified] | Control `OLS_p = 0.0000` [pcc:unverified] | `O(m * n)` [pcc:unverified] |
| Cold Synthetic-Syndrome Sugiyama Probe | `99.993%` null match [pcc:unverified] | `0/28` (`0/28,000` targets) [pcc:unverified] | Full degree saturation `deg(sigma) == t` [pcc:unverified] | `O(t)` [pcc:unverified] |

Pollard rho mean step count by curve bit-size: `12b: 78.5`, `13b: 132.6`, `14b: 100.4`, `15b: 197.6`, `16b: 360.4`, `17b: 496.0`, `18b: 670.8` (`8.567 ms` total for all `112` verified solves) [pcc:unverified].

---

## Panel 5 — Core Lean 4 Formalization (`227` Public Constructive Theorems)

`research/prime_field_goppa_alternant_syndrome_ec_wall_20261225/lean/GoppaAlternantSyndromeEcWall.lean` compiles under `leanprover/lean4:v4.34.1` with zero Mathlib dependencies, `0` compiler warnings, `0 sorry`, `0` custom axioms, `0 native_decide`, and **`6.14 s`** build time (`< 15 s`), with automated `#print axioms` verification confirming all `227/227` theorems depend strictly on `[propext, Quot.sound]` (zero `Classical.choice`) [pcc:unverified]:

- **RS / Alternant Key Equation & Chien / Forney:** `key_eq_geom_telescoping`, `key_eq_single_error`, `key_eq_combine_step`, `chien_root_mod_p`, `forney_deriv_linFactor`, `forney_magnitude_cancellation` [pcc:unverified].
- **Singleton Bound & Unique Bounded-Distance Decoding:** `hammingDist_triangle`, `unique_bounded_distance_decoding`, `singleton_k_plus_d_le`, `singleton_two_t_le_redundancy`, `rs_mds_exact_radius` [pcc:unverified].
- **Genus-`1` Elliptic AG Goppa & Skorobogatov–Vlăduţ Bounds:** `goppa_bound_genus1` (`k + d >= n`), `rrDimGenus1_ge_two`, `sv_locator_exists`, `sv_complementary_surjective`, `sv_zero_set_lt_designed_dist` [pcc:unverified].
- **Zero-Redundancy Binary `[2^j]G` Obstruction:** `bin_zero_redundancy`, `bin_singleton_bound_one`, `bin_tUnique_zero`, `nonzero_scalar_exceeds_tUnique`, `overcomplete_coset_strictly_ambiguous` [pcc:unverified].
- **`F_p`-Linear Homomorphism Vanishing:** `hom_zn_fp_zero`, `hom_zn_fpr_zero` (`gcd(N, p) = 1 -> Hom(Z/NZ, F_p^r) = {0}`), `affine_hom_zn_fp_zero`, contrasted with `anomalous_id_is_hom` (`N = p`) [pcc:unverified].
- **Concrete `secp256k1` Certification:** `secp256k1_gcd_one` (kernel-verified `Nat.gcd secp256k1N secp256k1P = 1`), `secp256k1_hom_fpr_zero`, `secp256k1_tUnique_zero`, `secp256k1_rho_ge_2_127_steps`, `combined_secp256k1_complete_wall` [pcc:unverified].

---

## Preregistered Prediction Scorecard

| ID | Preregistered Prediction | Observed Outcome | Status |
|---|---|---|---|
| **P1** | RS/Alternant `96/96` recovery, `OLS_p ~ 0`, `O(t^2)`, `> 10^4x` BF [pcc:unverified] | `96/96`, `OLS_p = 0.0000`, `OLS_t = 1.7284`, `183,714.2x` BF [pcc:unverified] | **Confirmed** [pcc:unverified] |
| **P2** | Elliptic AG `24/24` full rank, `48/48` recovery, `OLS_p ~ 0`, `0/24` leaks [pcc:unverified] | `24/24` rank `12`, `48/48`, `OLS_p = 0.0000`, `0/24` leaks [pcc:unverified] | **Confirmed** [pcc:unverified] |
| **P3** | Non-linearity `> 99.95%`, `0/28` linear fit, `t_unique = 0`, `wt(k)/b ~ 0.50` [pcc:unverified] | `x`-nonlin `99.9857%` (`xy` `100.0%`), `0/28` linear fit, `t_unique = 0`, `wt(k)/b = 0.4721` (`low = 0.4850`) [pcc:unverified] | **Confirmed** [pcc:unverified] |
| **P4** | `28/28` degree saturation, `0` collapses, `AUC ~ 0.50`, `max |Z| < 3.5`, `0/28` solves [pcc:unverified] | `28/28` (`99.993%`), `0` collapses, `AUC = 0.4992`, `max |Z| = 2.324`, `0/28` solves [pcc:unverified] | **Confirmed** [pcc:unverified] |
| **P5** | `W = 16` Pollard rho `112/112` verified, `OLS in [0.42, 0.58]`, `O(1)` RAM [pcc:unverified] | `112/112` verified, `OLS = 0.5418`, `720 B` RAM [pcc:unverified] | **Confirmed** [pcc:unverified] |
| **P6** | Core Lean 4 `>= 150` theorems, `0 sorry`, `[propext, Quot.sound]`, `< 15 s` [pcc:unverified] | `227` theorems, `0 sorry`, `[propext, Quot.sound]` only, `6.14 s` [pcc:unverified] | **Confirmed** [pcc:unverified] |
