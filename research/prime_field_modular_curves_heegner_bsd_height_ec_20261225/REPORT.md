# Wave 102C Report: Prime-Field `E(F_p)` Modular Curves (`X_0(M) -> E`), Heegner Points, BSD Analytic Rank, & Quadratic Canonical-Height Wall (`EXP-PBSD-001`)

- **Campaign Slug:** `PRIME-MODULAR-CURVES-HEEGNER-BSD-ANALYTIC-RANK-EC-20261225`
- **Experiment ID:** `EXP-PBSD-001`
- **Verdict:** **`CLOSED_OBSTRUCTED`** — positive controls confirm exact Modularity (`100.0%`), `O(1)` tiny-`k` rational lifting (`100.0%`), and strict BSD Mestre–Nagao rank separation (`100.0%`) on small-conductor curves over `Q`, while cold prime-field `E(F_p)` ECDLP is unconditionally blocked by both the **`Omega(p^3)` cubic conductor/genus wall** and the **quadratic canonical-height wall** `h_hat([k]P_0) = k^2 h_hat(P_0)` `[pcc:unverified]`.
- **Clean-Tree `benchrec` Record:** `20261226T1536Z-prime-modular-curves-heegner-bsd-height-ec` (`commit: 4fd23bf289`, `commit_dirty: false`, `wall_s: 0.141 s`) `[pcc:unverified]`.
- **Lean 4 Formalization:** `lean/ModularCurvesHeegnerBsdHeightEcWall.lean` — **`259` public constructive theorems**, `0 sorry`, standard axioms `[propext, Quot.sound]` only (`leanprover/lean4:v4.34.1`, zero Mathlib, `13.19 s` build), including a constructive proof of Mordell's theorem for `secp256k1`'s integral equation `∀ x y : Int, y^2 ≠ x^3 + 7` `[pcc:unverified]`.

---

## 1. Executive Summary Across All 5 Panels

| Panel | Mechanism / Test | Key Empirical Result `[pcc:unverified]` | Outcome |
| :--- | :--- | :--- | :--- |
| **1A** | Modularity Theorem on `X_0(11)` (`11a1`) | `45/45` (`100.0%`) exact `c_ell(f_{11}) == a_ell(11a1)` (`ell <= 199`, `ell != 11`); `45/45` odd `<= 211`; `200/200` Hecke; `0` Hasse–Weil errors `[pcc:unverified]` | **Control Passed** |
| **1B** | `O(1)` Tiny-`k` EEA Rational Lift (`37a1`) | `168/168` (`100.0%`) exact recoveries (`k in {2..8}`, `24` primes `12..22b`); OLS `-0.0041 << 0.50`; `6.64` ops at `22b` (`228.6x` vs Pollard rho) `[pcc:unverified]` | **Control Passed** |
| **2** | BSD Mestre–Nagao Rank Separation (`X = 500`) | `7/7` Cremona curves strictly monotonic: rank `0` (`3.38..4.82`) `<` rank `1` (`8.58..9.75`, gap `+3.75`) `<` rank `2` (`14.45`, gap `+4.71`) `[pcc:unverified]` | **Control Passed** |
| **3A** | Generic Lift Cubic Conductor & Genus Wall | `28` cold `12..18b` curves: mean `log2|Delta|/log2(p) = 2.950` (median `3.044`, `5.90x` rho), mean `log2(rad|Delta|)/log2(p) = 2.482` (`4.96x` rho), `0/28` Cremona `j`-matches `[pcc:unverified]` | **Wall Confirmed** |
| **3B** | Quadratic Canonical-Height Wall (`37a1` & Cold) | `37a1` exact `BigInt` `h(x([k]P_0))` vs `k^2`: `R^2 = 0.999393` (`k=1..20`, slope `0.05103` vs `h_hat = 0.05111`); `28,000` cold `37a1` targets: **`0/28` primes broken**, `0` non-tiny lifts, `AUC_lsb = 0.4985`, `MI_bc_lsb = 0.000065` bits; `0/28,000` cold random dlog solves `[pcc:unverified]` | **Wall Confirmed** |
| **4** | E2E Head-to-Head (`12..18b`, `112` Cold Targets) | `W = 16` negation Pollard rho: **`112/112`** (`100.0%`) verified (`OLS = 0.4213`, `896 B` walk state, `308.06` ops at `18b`) vs `0/112` lift; `X_0(M)` loses `1.38e10x` (`rad/12`) & `6.01e12x` (`|Delta|/12`) at `18b` `[pcc:unverified]` | **Rho Dominates** |
| **5** | Core Lean 4 Formalization (`v4.34.1`) | **`259`** constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, incl. `secp256k1_no_integer_points` & `canonical_height_quadratic_wall` `[pcc:unverified]` | **Formally Proved** |

---

## 2. Panel 1 — Positive Controls: Exact Modularity on `X_0(11)` & `O(1)` Tiny-`k` Rational Lifting on `37a1`

### 2.1 Panel 1A: Exact Weight-2 Cusp Form `f_{11}(q)` vs `E_{11a1}(F_ell)`
Expanding `f_{11}(q) = q * prod_{n>=1} (1 - q^n)^2 (1 - q^{11n})^2` in exact zero-dependency Rust integer arithmetic up to `q^{211}` and directly counting points on the minimal long-Weierstrass equation `11a1 : y^2 + y = x^3 - x^2 - 10x - 20` (`Delta = -11^5 = -161,051`) yields:
- **`45/45` (`100.0%`)** exact Modularity Theorem matches `c_ell(f_{11}) == a_ell(E_{11a1})` across all good primes `ell in [2, 199] \ {11}` (including `ell = 2`, where `a_2 = c_2 = -2`) `[pcc:unverified]`.
- **`45/45` (`100.0%`)** exact matches across all odd good primes `ell in [3, 211] \ {11}` `[pcc:unverified]`.
- **`200/200` (`100.0%`)** exact Hecke multiplicativity identities `c_{m*n} == c_m * c_n` for coprime `m, n` with `m*n <= 199`, and **`0`** Hasse–Weil bound (`|a_ell|^2 <= 4 * ell`) violations `[pcc:unverified]`.

### 2.2 Panel 1B: Live `O(1)` Tiny-`k` Rational Reconstruction on Rank-1 `37a1`
On Cremona `37a1 : y^2 + y = x^3 - x` (conductor `M = 37`, rank `1`, generator `P_0 = (0, 0)`, Néron–Tate canonical height `h_hat(P_0) = 0.0511114`), all multiples `[k]P_0` for `k in {2, 3, 4, 5, 6, 7, 8}` have `max(|num(x)|, |den(x)|) <= 25`, strictly below the Extended Euclidean Algorithm (EEA) uniqueness threshold `sqrt(p/2) >= 32` for every `12..22b` prime. Across all `24` prime-order primes (`12..22b`, `4` per even bit-length) and all `7` tiny scalars (`168` total instances):
- Exact EEA rational reconstruction on `x(Q) mod p`, rational `y`-lift over `Q`, and `Q`-group verification recover **`168/168` (`100.0%`)** exact discrete logarithms `[pcc:unverified]`.
- Because `eea_rational_reconstruct` terminates in `O(log v)` divisions independent of `p` whenever `v <= 25`, total operations stay flat across `12..22b`: OLS slope of `log2(ops)` vs `log2(p)` is **`-0.0041`** (`<< 0.50`), averaging **`6.64` ops** at `22b` — a **`228.6x` speedup** over expected Pollard rho (`sqrt(pi * N / 4)`) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control: Live BSD Mestre–Nagao Analytic-Rank Separation

Evaluating the exact Mestre–Nagao Euler sum `S(E, 500) = sum_{ell <= 500, ell good} (-a_ell(E) + 2) * ln(ell) / #E(F_ell)` across `7` classical Cremona curves produces `100.0%` strict monotonic separation across analytic ranks `0`, `1`, and `2` `[pcc:unverified]`:

| Cremona Label | Conductor `M` | Discriminant `Delta` | Analytic Rank | Good Primes `<= 500` | `S(E, 500)` `[pcc:unverified]` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `15a1` | `15` | `50,625` | `0` | `93` | `+3.3824` `[pcc:unverified]` |
| `11a1` | `11` | `-161,051` | `0` | `94` | `+4.3242` `[pcc:unverified]` |
| `14a1` | `14` | `-21,952` | `0` | `93` | `+4.8218` `[pcc:unverified]` |
| `37a1` | `37` | `37` | `1` | `94` | `+8.5754` `[pcc:unverified]` |
| `43a1` | `43` | `-43` | `1` | `94` | `+9.0621` `[pcc:unverified]` |
| `53a1` | `53` | `-53` | `1` | `94` | `+9.7454` `[pcc:unverified]` |
| `389a1` | `389` | `389` | `2` | `94` | `+14.4530` `[pcc:unverified]` |

The minimum rank-`1` curve (`37a1`, `+8.5754`) separates cleanly above the maximum rank-`0` curve (`14a1`, `+4.8218`) by **`+3.7536`**, and the rank-`2` curve (`389a1`, `+14.4530`) separates above the maximum rank-`1` curve (`53a1`, `+9.7454`) by **`+4.7076`** `[pcc:unverified]`. Crucially, however, `S(E, X)` and `ord_{s=1} L(E, s)` are **curve-only invariants** independent of any target point `Q = [k]G` or secret scalar `k`.

---

## 4. Panel 3 — The Two Walls That Destroy Modular-Curve & Heegner Attacks on Cold `E(F_p)`

### 4.1 Panel 3A: Generic Lift Cubic Conductor & Modular-Genus `Omega(p^3)` Blowup Wall
For `28` cold random prime-order curves `y^2 = x^3 + a x + b mod p` (`12..18b`, `4` per bit-length), any minimal centered integer lift `E_lift : y^2 = x^3 + A x + B` (`|A|, |B| <= p/2`) suffers cubic discriminant and conductor blowup:
- **Normalized bit-scaling ratios:** `mean(log2 |Delta(E_lift)| / log2 p) = 2.9500` (**median `3.0445`**, **`5.90x`** Pollard rho's `0.50` exponent!), and `mean(log2 rad(|Delta|) / log2 p) = 2.4821` (**median `2.4867`**, **`4.96x`** Pollard rho's `0.50`) `[pcc:unverified]`.
- **Per-curve OLS note (honest reporting on immutable seeds):** Raw OLS over the `6`-bit (`12..18b`) span yields `2.3458` (`R^2 = 0.587`) for `log2 |Delta|` and `1.6986` (`R^2 = 0.300`) for `log2 rad(|Delta|)` because uniform `A in [-p/2, p/2]` induces an irreducible `Var(3 log2(|A|/p)) = 9 / (ln 2)^2 = 18.73` bits^2 (`sigma = 4.33` bits) scatter across a narrow `6`-bit span (e.g., `cold_17b_1` happened to draw small `A = -658`). At `18b`, the mean modular-curve genus proxy `rad(|Delta|)/12` already reaches **`4.27e12`** (`|Delta|/12 = 1.85e15`) `[pcc:unverified]`.
- **Small-conductor avoidance:** **`0/28` (`0.0%`)** cold curves match any of the `7` small-conductor Cremona `j`-invariants mod `p` `[pcc:unverified]`.
- **Cryptographic consequence (`secp256k1`):** A generic integer lift of a `256`-bit curve produces a `3 * 256 = 768`-bit discriminant/conductor (`+640` bits worse than `2^{128}` Pollard rho); meanwhile, `secp256k1`'s own tiny equation `y^2 = x^3 + 7` over `Q` has **zero integer points** (proved constructively in Lean 4 in Section 6) and rank `0` over `Q` (trivial Mordell–Weil group `E(Q) = {O}`), so no Heegner point exists at all `[pcc:unverified]`.

### 4.2 Panel 3B: Quadratic Canonical-Height Wall — Even on Fixed Rank-1 `37a1 mod p`
Even if an attacker is gifted a fixed tiny-conductor rank-`1` modular curve (`37a1`, `M = 37`), quadratic Néron–Tate height growth `h(x([k]P_0)) = k^2 * h_hat(P_0) + O(1)` destroys rational liftability on cold uniform scalars:
- **Exact `BigInt` verification (`k = 1..20`):** Computing exact rational multiples `[k]P_0` on `37a1(Q)` (`x([14]P_0) = 18526/16641`, `x([20]P_0)` reaching `30` bits) fits `h(x([k]P_0))` vs `k^2` with **`R^2 = 0.999393`** and slope **`0.051030`** vs theoretical `h_hat(P_0) = 0.051111` (`0.16%` error; `R^2 = 0.997384` for `k = 1..14`) `[pcc:unverified]`.
- **Cold uniform target collapse on `37a1 mod p` (`28,000` targets across `28` primes `12..18b`):**
  - **`0/28` primes broken** `[pcc:unverified]`.
  - **`0/28,000` non-tiny lifts** (`min(k, N - k) > k_max(p)`) `[pcc:unverified]`.
  - Only `43/28,000` (`0.1536%`) uniform draws accidentally landed inside the tiny `O(sqrt(log p))` window `min(k, N - k) <= k_max(p)`, matching the exact vanishing density `2 * k_max(p) / N` (which drops below `2^{-248}` at `256` bits where `k_max <= 42`) `[pcc:unverified]`.
  - **Zero height-predictor leakage:** Shortest-EEA-vector height scores yield **`AUC_lsb = 0.4985`**, **`AUC_msb = 0.5007`**, **`MI_bc_lsb = 0.000065` bits**, and **`MI_bc_msb = 0.000000` bits** — indistinguishable from uniform noise `[pcc:unverified]`.
- **Cold random curves (`28,000` targets across `28` curves):** **`0/28,000` cold discrete-log solves** (`1` accidental single point `(0, 27)` on `cold_12b_4` where `B = 729 = 27^2` happened to be a square, while `G` does not lift, yielding `0` dlog relations) `[pcc:unverified]`.

---

## 5. Panel 4 — E2E Head-to-Head Benchmarks (`12..18b`, `112` Cold Targets)

Across all `28` cold prime-order curves (`4` cold targets per curve = `112` instances):
- **`W = 16` negation Pollard rho:** **`112/112` (`100.0%`)** exact verified `[k_rec]G == Q` solves, OLS `log2(ops)` vs `log2(N)` slope **`0.4213`** (`R^2 = 0.849`), **`896 B`** `O(1)` walk-state memory, **`308.06`** mean group ops at `18b` `[pcc:unverified]`.
- **Cold rational-lift solver:** **`0/112` (`0.0%`)** solves `[pcc:unverified]`.
- **`X_0(M)` modular-curve genus floor vs Pollard rho at `18b`:** `rad(|Delta|)/12` (`4.27e12`) loses to Pollard rho (`308.06` ops) by **`1.38e10x`**, and `|Delta|/12` (`1.85e15`) loses by **`6.01e12x` (`> 10^{12}x`)** `[pcc:unverified]`.

---

## 6. Panel 5 — Pure Core Lean 4 Formalization (`259` Constructive Theorems)

[ModularCurvesHeegnerBsdHeightEcWall.lean](file:///home/adamburan/work/wt-prime-modular-curves-heegner-bsd-height-ec-20261225/research/prime_field_modular_curves_heegner_bsd_height_ec_20261225/lean/ModularCurvesHeegnerBsdHeightEcWall.lean) compiles in pure Core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib, `13.19 s`, `0 sorry`, standard axioms `[propext, Quot.sound]` only — not even `Classical.choice`!) with **`259` public constructive theorems** `[pcc:unverified]`:
1. **Constructive Fermat's Little Theorem & `-1` Non-Square Mod `q ≡ 3 (mod 4)`:** Proved from scratch via constructive binomial coefficients, Freshman's Dream `(a + 1)^p ≡ a^p + 1 (mod p)`, and constructive smallest-prime-divisor recursion (`exists_prime_3_mod_4_dvd`) `[pcc:unverified]`.
2. **Mordell's Theorem for `secp256k1` (`secp256k1_no_integer_points`):** Constructively proves `∀ x y : Int, y ^ 2 ≠ x ^ 3 + 7` via `x mod 4` / `mod 8` congruence obstructions and the factorization `y^2 + 1 = (x + 2)(x^2 - 2x + 4)`, contrasted directly with `10` verified integral points on Cremona `37a1` `[pcc:unverified]`.
3. **Quadratic Canonical-Height Wall (`canonical_height_quadratic_wall`):** Proves `canonHeight (m * k) h0 = m^2 * canonHeight k h0`, the exact parallelogram law, strict cutoff obstruction `∀ k > 42, 8837700 < canonHeight k h0_37a1_scaled` at `256` bits, and exponentially vanishing liftable fraction `2 * 42 * 2^{248} < 2^{255}` `[pcc:unverified]`.
4. **Cubic Discriminant/Genus `Omega(p^3)` Wall & Curve-Only Invariance:** Proves `cubic_disc_lower_bound`, `modularGenusGapBits 256 = 640` (`768`-bit cubic lift vs `128`-bit Pollard rho), `j`-invariant twist invariance, Hasse–Weil bounds, curve-only target blindness of `a_ell(E)` / BSD rank / conductor, and concrete `secp256k1` / `P-256` / `Curve25519` cold barriers `[pcc:unverified]`.

---

## 7. Artifacts & Reproducibility

- Benchmark raw output: [results.json](file:///home/adamburan/work/wt-prime-modular-curves-heegner-bsd-height-ec-20261225/benchmarks/20261225-prime-modular-curves-heegner-bsd-height-ec/results.json) (`sha256: 11d5517950367ca44341da437139af391d378f96b0f76fb2ac0a0a3b1a78dd59`) `[pcc:unverified]`
- Visuals: [REPORT.svg](file:///home/adamburan/work/wt-prime-modular-curves-heegner-bsd-height-ec-20261225/research/prime_field_modular_curves_heegner_bsd_height_ec_20261225/REPORT.svg) & [REPORT.pdf](file:///home/adamburan/work/wt-prime-modular-curves-heegner-bsd-height-ec-20261225/research/prime_field_modular_curves_heegner_bsd_height_ec_20261225/REPORT.pdf)
- Otto verification ledger: [ledger.jsonl](file:///home/adamburan/work/wt-prime-modular-curves-heegner-bsd-height-ec-20261225/research/prime_field_modular_curves_heegner_bsd_height_ec_20261225/otto_lab/ledger.jsonl) & [check_wave102c.py](file:///home/adamburan/work/wt-prime-modular-curves-heegner-bsd-height-ec-20261225/research/prime_field_modular_curves_heegner_bsd_height_ec_20261225/otto_lab/check_wave102c.py)
