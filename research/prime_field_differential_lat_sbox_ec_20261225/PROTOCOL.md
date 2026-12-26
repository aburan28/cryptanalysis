# Protocol: Wave 91D — Symmetric-Key Differential Cryptanalysis (`DDT`), Matsui Linear (`LAT`), Boomerang Connectivity (`BCT`), & S-Box Inversion vs Prime-Order `E(F_p)` Scalar-Multiplication (`PRIME-DIFFERENTIAL-CRYPTO-BOCHNER-LAT-SBOX-EC-INVERSION-20261225`)

- **Study ID:** `PRIME-DIFFERENTIAL-CRYPTO-BOCHNER-LAT-SBOX-EC-INVERSION-20261225`
- **Experiment ID:** `EXP-PDIF-001`
- **Date Frozen:** `2026-12-25`
- **Branch:** `research/prime-differential-lat-sbox-ec-20261225`
- **Seed Manifest:** `research/prime_field_differential_lat_sbox_ec_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Question

Symmetric-key differential cryptanalysis (Biham–Shamir `DDT` and differential uniformity `DU`), linear cryptanalysis (Matsui `LAT` and additive Fourier/Walsh bias), and boomerang connectivity shatter affine, low-degree polynomial, and even-order maps in `O(1)`. Does treating the prime-order `E(F_p)` scalar-multiplication S-box `S_G(k) = x([k]G) mod p` (and point-addition differentials `Q -> Q + [a]G`, `x([k+a]G) - x([k]G) mod p`) as a symmetric-key cipher S-box expose ANY high-probability differential characteristic, Matsui linear bias, boomerang switch excess, or sub-rho distinguisher on cold prime-order `E(F_p)` `[pcc:unverified]`?

## 2. Five Experimental & Formal Panels

### 2.1 Panel 1 — Exact `DDT` / `LAT` Algebraic Positive Controls on `F_p` (`16` Primes `p in [257, 997]`)
- **Primes:** `16` fixed odd primes spanning `[257, 997]`: `[257, 293, 331, 373, 409, 449, 503, 547, 599, 643, 701, 751, 809, 859, 919, 997]`.
- **Engine:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`) computing:
  1. Exact **Differential Distribution Table (`DDT`)** and differential uniformity `DU(f) = max_{a != 0, delta} #{x in F_p : f(x + a) - f(x) == delta mod p}`.
  2. Exact **Fourier/Matsui Linear Approximation Table (`LAT`)** via Bluestein chirp-z radix-2 FFT: `max_{a in 0..p-1, b in 1..p-1} |sum_{x=0}^{p-1} exp(2*pi*i * (a*x + b*f(x)) / p)|`, verified by exact discrete Parseval conservation `sum_a |LAT(a, b)|^2 == p^2` on every `b != 0` `[pcc:unverified]`.
- **Four Canonical Algebraic Maps (evaluated across all `16` primes):**
  1. **Affine `F_p^+` (`f(x) = c*x + d mod p`, `c != 0`):** exact `DU == p` (`100.0%` probability-`1` differential), exact `max |LAT| == p`, and live `1`-query differential recovery of `(c, d)` in `O(1)` (`16/16` primes verified `[pcc:unverified]`).
  2. **Quadratic `f(x) = x^2 mod p`:** exact APN (`DU == 1` over odd prime `F_p`), exact Gauss-sum bent `max |LAT| == sqrt(p)` (and `min |LAT| == sqrt(p)`), and live `1`-query derivative recovery `x = (delta - a^2) * (2*a)^{-1} mod p` in `O(1)` (`16/16` primes, `1,600/1,600` trials verified `[pcc:unverified]`).
  3. **Cubic `f(x) = x^3 mod p`:** exact `DU == 2`, Weil cubic sum bound `max |LAT| <= 2 * sqrt(p)`, and live `1`-query derivative recovery via Tonelli–Shanks quadratic root solver in `O(log p)` (`16/16` primes, `1,600/1,600` trials verified `[pcc:unverified]`).
  4. **Nyberg Inversion `f(x) = x^{-1} mod p` (`f(0) = 0`, prime-field AES S-box analogue):** exact `DU <= 4` (`DU == 4` iff `p == 1 mod 3`, `DU == 2` iff `p == 2 mod 3`, and `DU_nonzero == 2` away from `{0, -a}`), and exact Kloosterman Weil bound `max_{a != 0, b != 0} |Kl(a, b; p)| <= 2 * sqrt(p)` (`16/16` primes verified `[pcc:unverified]`).

### 2.2 Panel 2 — Positive Control B: Active Even-Order `E(F_p)` `2`-Descent Differential-Parity Collapse (`24` Even-Order Curves `12b..20b`)
- **Ensemble:** `24` deterministically generated even-order curves (`3` each across `b in {12, 13, 14, 15, 16, 17, 18, 20}`) with exact `#E(F_p) = 2 * N` (`N` odd prime), unique rational `2`-torsion `(x_0, 0)` satisfying `x_0^3 + A*x_0 + B == 0 (mod p)`, and generator `G` of order `2 * N` with quadratic character `chi(x(G) - x_0) == -1`.
- **Audit:** Across `1,000` random non-special points `Q = [k]G` per curve (`24,000` points total), verify that:
  - Shifting `Q -> Q + G` flips `k mod 2` and flips `chi(x(Q + G) - x_0) == -chi(x(Q) - x_0)` with **probability `1.0000`**, and
  - `LSB(k) = (1 - chi(x(Q) - x_0)) / 2` recovers **`24,000/24,000` (`100.0%`)** exact `LSB(k)` in `O(1)` (`AUC = 1.0000`, `MI_bc ~ 1.000` bits `[pcc:unverified]`).

### 2.3 Panel 3 — Core Prime-Field Cold `E(F_p)` `DDT` / `LAT` / Boomerang Pseudorandomness Wall
- **3A. Exhaustive `DDT`, `LAT`, & `BCT` Spectrum on `16` Prime-Order `E(F_p)` Curves (`p in [257, 997]`):**
  - On `16` prime-order curves over the `16` Panel 1 primes `p in [257, 997]` (exact prime order `N = #E(F_p)` checked by full Legendre point count and primality test), define `S_G(k) = x([k]G) mod p` for `k in {1, ..., N - 1}`:
    - Exact `DU(S_G)` over all `a in 1..N-1` and `k in 1..N-1, k + a != 0 mod N`, full `DDT` count histogram `r = 0..6+` vs Poisson(`lambda = (N - 2)/p`) expectation (`e^{-lambda} lambda^r / r!`), and comparison to `8` matched negation-even random maps `R(N - k) = R(k)`.
    - Exact `LAT(a, b) = sum_{k=1}^{N-1} exp(2*pi*i * (a*k/N + b*S_G(k)/p))` over all `a in 0..N-1, b in 1..p-1` via Bluestein FFT, exact Parseval verification `sum_a |LAT(a, b)|^2 == N * (N - 1)`, and `max |LAT| / sqrt(N)` vs matched negation-even random-map extremal scaling `O(sqrt(log N))`.
    - Exact Boomerang / 2nd-order differential switch count `BCT_switches = sum_{a=1}^{N-1} sum_{delta=0}^{p-1} DDT(a, delta) * (DDT(a, delta) - 1)` normalized by `(N - 1) * (N - 2) * (N - 3)` vs uniform random rate `1/p`.
    - Verify `0/16` curves expose high-probability differentials (`DU <= 12`, `>> 20x` below affine `p`) or high-bias linear trails `[pcc:unverified]`.
- **3B. Large-Scale `28`-Curve Cold `E(F_p)` Differential & Matsui Bit-Linear Audit (`12b..18b`, `28,000` Differential Pairs):**
  - Across `28` cold prime-order curves (`4` per bit-size `12b..18b`, `1,000` targets `Q_i = [k_i]G` per curve = `28,000` targets):
    1. **Group-Law Simulator Check:** Verify `112,000/112,000` (`4` shifts `a in {1, 2, 3, a_rand}` per target) exact equality `x(Q_i + [a]G) - x(Q_i) == x([(k_i + a) mod N]G) - x([k_i]G) mod p` using purely `(G, Q_i, a)` without `k_i`.
    2. **Zero Differential Leakage:** Evaluate `delta_a(Q) = (x(Q + [a]G) - x(Q)) mod p` features against `LSB(k)` and `MSB(k)` across all `28,000` pairs (`AUC ~ 0.500`, `MI_bc ~ 0.000` bits, `0/28` distinguishable curves `[pcc:unverified]`).
    3. **Matsui Bit-Linear Audit (`64` Masks/Curve):** Compute `|(1/1000) sum_i (-1)^{<alpha, x(Q_i)> xor <beta, k_i>}|` across `64` nonzero `(alpha, beta)` mask pairs per curve (`1,792` masks total); verify `max |bias|` sits squarely at the `O(1/sqrt(1000))` binomial noise floor (`0/28` curves exceeding Bonferroni significance `[pcc:unverified]`).
    4. **`2`-Round Differential-Difference / Boomerang Probe `(Q, Q+G, Q+[2]G, Q+[3]G)`:** Test 2nd-order differential `dd2(Q) = (x(Q+[3]G) - x(Q+[2]G) - x(Q+G) + x(Q)) mod p` against `LSB(k)`, `MSB(k)`, and `k / N` across `28,000` targets (`0/28` curves correlated `[pcc:unverified]`).

### 2.4 Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order Curves `12b..18b` + Algebraic & Even-Order Controls)
Compare six live benchmark arms with `100%` exact solution checking:
1. `affine_fp_1query_diff_o1` (`28` `12b..18b` primes x `4` targets = `112/112` checked, `1` differential query, OLS `~ 0.00` `[pcc:unverified]`),
2. `quad_apn_derivative_o1` (`28` `12b..18b` primes x `4` targets = `112/112` checked, `1` derivative query, OLS `~ 0.00` `[pcc:unverified]`),
3. `even_order_2descent_diff_lsb_o1` (`24` even-order curves `12b..20b`, `24,000/24,000` checked `O(1)` `LSB(k)` differential recovery, OLS `~ 0.00` `[pcc:unverified]`),
4. `cold_ec_pollard_rho_w16_neg` (`28` cold prime-order curves `12b..18b` x `4` seeds = `112/112` `[k_rec]G == Q` checked, `W = 16` negation-map cycle-free walk, `O(sqrt(N))`, `O(1)` RAM `[pcc:unverified]`),
5. `cold_ec_differential_char_probe` (`0/28` cold recoveries),
6. `cold_ec_matsui_linear_probe` (`0/28` cold recoveries) `[pcc:unverified]`.

### 2.5 Panel 5 — Zero-Dependency Core Lean 4 Formalization (`lean/DifferentialCryptanalysisLatSboxEcWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 120` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`.
- Core theorem blocks:
  1. Exact `DDT` algebraic laws over `Z/pZ` (affine `1`-query slope recovery, quadratic exact APN `DU = 1` over odd prime `F_p`, cubic derivative `3ax^2 + 3a^2x + a^3`, Nyberg inversion differential quadratic).
  2. Exact **Group-Law Differential Simulator Theorem on `E(F_p)`** (`[k + a]G = Q + [a]G` identically for all `k`, multi-shift deterministic simulation from `(G, Q)`, `x`-coordinate negation symmetry, and exact `BCT_switches == sum DDT*(DDT-1)` reduction).
  3. Discrete Parseval / Plancherel conservation identity for `LAT` (`sum |LAT|^2 = N^2`) and Cauchy–Schwarz `DDT` sum-of-squares floor.
  4. Even-order `2`-torsion parity flip vs odd prime-order `2`-invertibility (`2 * ((N + 1) / 2) = 1 mod N`).
  5. Generic `Omega(sqrt(N))` square-root collision wall and `2^256` `secp256k1` arithmetic certification.

## 3. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen in Commit 1 and never modified.
- Any Parseval mismatch (`> 1e-6`), Panel 1 algebraic identity/recovery failure (`< 16/16`), Panel 2 even-order control failure (`< 24,000/24,000`), simulator mismatch (`< 112,000/112,000`), or unverified Pollard rho solve (`< 112/112`) invalidates the study.
- Every empirical number, count, ratio, exponent, and finding carries `[pcc:unverified]`. Zero `PCC-*` claims are minted.
