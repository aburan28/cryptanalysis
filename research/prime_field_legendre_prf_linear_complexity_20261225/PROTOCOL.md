# Protocol: Shifted Legendre PRF Multiplicative Equivariance & `LFSR` Berlekamp–Massey Collapse vs Elliptic-Curve Legendre Sequence Linear Complexity on Prime-Field `E(F_p)` (`PRIME-LEGENDRE-PRF-LINEAR-COMPLEXITY-VS-EC-20261225`)

- **Study ID:** `PRIME-LEGENDRE-PRF-LINEAR-COMPLEXITY-VS-EC-20261225`
- **Expspec ID:** `EXP-PQRP-001`
- **Branch:** `research/prime-legendre-prf-linear-complexity-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` constructive theorems, `0 sorry`), public synthetic primes and prime-order curves only.

## 1. Research Questions

The shifted Legendre PRF $L_k(a) = \left(\frac{a + k}{p}\right)$ obeys exact multiplicative equivariance $L_{c k}(c a) = \left(\frac{c}{p}\right) L_k(a)$, which powers Khovratovich / Beullens table-collision key recovery in sub-$\sqrt{p}$ online work ($O(p^{1/3})$ / $O(\sqrt{p/M})$ with $M$ queries), and binary `LFSR` sequences of degree $d$ collapse in $O(d^2)$ under `F_2` Berlekamp–Massey. We test rigorously why elliptic-curve Legendre sequences $s_k = \left(\frac{x([k]G)}{p}\right)$ on prime-order $E(\mathbb{F}_p)$ resist both attacks:

- **Q1 (Positive Control A — Shifted Legendre PRF Equivariance & Khovratovich / Beullens Sub-$\sqrt{p}$ Recovery):** Across `24` odd primes (`12b..20b`), does `L_k(a)` satisfy `100.0%` (`2,400/2,400`) exact multiplicative equivariance and square invariance, and does our zero-dep Khovratovich / Beullens table-collision solver achieve `24/24` (`100.0%`) exact key recovery with online scaling `OLS < 0.38`, beating naive $O(p)$ scan by `50x..1,000x+` and beating $O(\sqrt{p})$ online work when $M$ queries are available `[pcc:unverified]`?
- **Q2 (Positive Control B — `F_2` Berlekamp–Massey: `LFSR` Collapse vs Full-Period `E(F_p)` Legendre Complexity):** Does our exact zero-dep `F_2` Berlekamp–Massey engine recover `16/16` (`100.0%`) minimal `LFSR` feedback polynomials (`d in {8, 12, 16, 20}`) from `2d` bits with `100.0%` next-bit prediction (`AUC = 1.0000`), while `16/16` prime-order `E(F_p)` curves (`9b..11b`, `N in [500, 2053]`) exhibit maximal full-period Legendre linear complexity `LC(s) / N in [0.47, 0.53]` with `log_2(LC)` vs `log_2(N)` OLS slope `~ 1.00` and `0` collapses `[pcc:unverified]`?
- **Q3 (Core Cold `E(F_p)` Audit — Equivariance Failure & `L = 24` Window Zero-Leakage):** Across `28` cold prime-order `E(F_p)` curves (`12b..18b`, `14` with `p == 3 mod 4` and `14` with `p == 1 mod 4`), does multiplicative equivariance fail with **`0.0%`** agreement (`100.0%` contradiction) at `c = -1` on `p == 3 mod 4` curves and random coin-flip `~50.0%` agreement across `28,000` random `(c, Q)` pairs (`|Z| < 2.0`, `MI_bc <= 0.0002` bits), and do `28,000` cold `24`-bit Legendre windows `W_{24}(Q)` show zero secret-scalar leakage (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks):** Head-to-head across `28` cold prime-order `E(F_p)` curves (`12b..18b`) and `24` shifted Legendre PRF controls (`12b..20b`), does `pollard_rho_w16_neg` (`112/112` verified, `OLS ~ 0.50`, `O(1)` RAM) beat `ec_legendre_window_bsgs` (`28/28` verified, `OLS ~ 0.50`, `> 10x` `fmul` overhead & `Theta(sqrt N)` RAM) on `28/28` curves while `ec_mult_equivariance_probe` achieves `0/28` cold recoveries vs `24/24` for `legendre_prf_mult_table_control` (`OLS < 0.38`) `[pcc:unverified]`?
- **Q5 (Machine-Checked Formalization):** Can we prove Legendre PRF multiplicative equivariance & square invariance, elliptic negation equivariance impossibility (`chi(x([-1]P)) = chi(x(P)) != -chi(x(P))` for `p == 3 mod 4`), Khovratovich / Beullens amplification, `F_2` LFSR state-space/period/uniqueness & linear-complexity bounds, and the Window-Hash Birthday Overhead theorem in zero-dep core Lean 4 (`v4.34.1`, `>= 105` constructive theorems, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Shifted Legendre PRF Equivariance & Khovratovich / Beullens Table-Collision (`24` Primes, `12b..20b`)

### 2.1 Prime Corpus
Deterministically generated from `SEEDS.json` (`panel1_prime_gen`) across bit-lengths:
`[12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 19, 19, 20, 20]` (`24` odd primes, alternating `p == 3 mod 4` and `p == 1 mod 4`).

### 2.2 Equivariance Audit (`2,400` Triples)
For each prime (`100` triples/prime = `2,400` total):
- Sample `c in F_p^*`, `a, k in F_p`.
- Verify exact `chi_p((c*a + c*k) mod p) == chi_p(c) * chi_p((a + k) mod p)` and square invariance `chi_p((s^2*a + s^2*k) mod p) == chi_p((a + k) mod p)`.
- Cross-check binary Jacobi symbol against Euler criterion `a^{(p-1)/2} mod p` (`100%` parity in unit tests).

### 2.3 Live Khovratovich / Beullens Table-Collision Attack (`24/24` Exact Key Recoveries)
With window length `L = 24` bits (`W_L(x) = [((x + j)/p)]_{j=0}^{L-1}`):
1. **`legendre_prf_mult_table_control` (TMD / Query-Amplified Online Recovery):**
   - Build key-independent Legendre window table of size `T_table = ceil(p^{2/3})` storing `W_{24}(x) -> x` for `x = 1..T_table`.
   - Online phase (averaged across `4` deterministic secret keys per prime + primary verified recovery): sample random squares `c_i = s_i^2 mod p`, query the oracle `L_k(c_i^{-1} * j)` (`j = 0..23`) which equals `W_{24}(c_i * k)` identically by square invariance, look up in the table, verify `k_cand = x * c_i^{-1} mod p` on `32` fresh oracle queries and exact `k_cand == k_secret`.
   - Expected online probes `p / T_table = p^{1/3}` (`OLS < 0.38`, beating naive `O(p)` scan by `50x..1,000x+` and `O(sqrt(p))` on online work).
2. **`khov_balanced_no_precomp` (Zero-Precomputation Balanced Attack):**
   - Using `M = ceil(sqrt(2 * L) * p^{1/4})` contiguous oracle queries `L_k(0..M-1)`, extract `Q_ext ~ M^2 / (2 L) ~ sqrt(p)` stride-`d` shifted windows `[(d/p) * L_k(r + j*d)]_{j=0}^{L-1} == W_L(d^{-1}(k + r))` into a hash map, then scan `x = 0, 1, 2, ...` until collision -> `24/24` exact verified recoveries in `O(p^{1/4})` queries and `O(sqrt(p))` total work.
3. **`naive_scan_control` (`O(p)` Brute-Force Baseline):**
   - Sequential key scan `x = 0, 1, 2, ...` matching `W_{24}(x) == W_{24}(k)` -> `24/24` verified, `OLS ~ 1.00`.

## 3. Panel 2: Positive Control B — Exact `F_2` Berlekamp–Massey (`16` LFSRs vs `16` Full-Period `E(F_p)` Curves)

- **Exact `F_2` Berlekamp–Massey:** Bit-packed `u64` implementation verified in unit tests for exact sequence annihilation and minimality.
- **`16` `LFSR` Controls (`d in {8, 12, 16, 20}`, `4` primitive polynomials per degree):** Generate `N = 1,024` bits, run BM on first `2d` bits, verify `LC == d`, exact minimal feedback polynomial recovery, and `100.0%` next-bit prediction (`AUC = 1.0000`) on remaining `N - 2d` bits.
- **`16` Prime-Order `E(F_p)` Curves (`9b..11b`, `N in [500, 2053]`, `j not in {0, 1728}`):** Compute full-period binary Legendre sequence `s_k = (1 + (x([k]G)/p)) / 2` for `k = 1..N-1`. Run exact `F_2` BM: verify `LC(s) / N in [0.47, 0.53]` on `16/16` curves, `log_2(LC)` vs `log_2(N)` OLS slope `~ 1.00`, `0` collapses, and half-split next-bit prediction `~ 50%` (`AUC ~ 0.50`).

## 4. Panel 3: Core Cold Prime-Field `E(F_p)` Audit (`28` Cold Curves, `12b..18b`)

### 4.1 Cold Curve Corpus
Deterministically sampled from `SEEDS.json` (`panel3_curve_gen`) across bit-lengths `[12..18]` (`4` curves per bit-length = `28` curves: `2` with `p == 3 mod 4` and `2` with `p == 1 mod 4` at every bit-length), strictly prime order `N = #E(F_p)`, `j(E) not in {0, 1728}`.

### 4.2 Part 3A: Multiplicative-Equivariance Failure (`28,000` Random `(c, Q)` Pairs + `14,000` `c = -1` Checks)
- At `c = -1` on the `14` `p == 3 mod 4` curves (`1,000` nonzero-`x` points/curve = `14,000` checks): test `(x([-1]Q)/p) == (-1/p)*(x(Q)/p)`. Must yield **`0/14,000 = 0.0%`** agreement (`100.0%` contradiction via `x(-Q) = x(Q)`).
- For random `c in [2, min(N, p) - 2]` (`1,000` pairs/curve = `28,000` total across all `28` curves): test `(x([c]Q)/p) == (c/p)*(x(Q)/p)`. Measure agreement rate (`~50.0%`), pooled and per-bit-length `Z`-scores (`|Z| < 2.0`), and Miller–Madow bias-corrected mutual information `MI_bc` (`<= 0.0002` bits).

### 4.3 Part 3B: `L = 24`-Bit Legendre Window Zero-Leakage Audit (`28,000` Cold Targets)
- For `1,000` cold targets `(Q = [k]G, k)` per curve (`28,000` total), compute `W_{24}(Q) = [(x(Q + [j]G)/p)]_{j=0}^{23}`.
- Extract `hamming_weight`, `prefix_8bit`, and `transition_count` and evaluate exact ROC `AUC` and Miller–Madow `MI_bc` against `k_msb` (`k >= N/2`) and `k_lsb` (`k & 1`). Verify `AUC in [0.493, 0.507]` and `MI_bc <= 0.0002` bits across all observables.

## 5. Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + `24` PRF Controls)

Shared counted prime-field arithmetic (`fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ms`, `peak_bytes`):
1. `legendre_prf_mult_table_control`: `24/24` verified shifted Legendre PRF recoveries, online `OLS < 0.38`.
2. `pollard_rho_w16_neg`: `28` curves x `4` seeds = `112/112` verified `[k_rec]G == Q`, Teske `W = 16` + negation symmetry, `OLS ~ 0.50`, `O(1)` RAM (`< 1 KiB`).
3. `ec_legendre_window_bsgs`: `L = 16`-bit Legendre window `W_{16}(Q)` BSGS (`B = ceil(sqrt(N))`, computing `W_{16}(R_i)` with `16` EC adds + `16` Euler-criterion Legendre ops per giant step) -> `28/28` verified `[k_rec]G == Q`, `OLS ~ 0.50`, `> 10x` `fmul` overhead & `Theta(sqrt N)` RAM.
4. `ec_mult_equivariance_probe`: direct port of Khovratovich / Beullens multiplicative-equivariance stride extraction (`d >= 2`) onto `E(F_p)` -> `0/28` cold recoveries.

## 6. Panel 5: Core Lean 4 Formalization (`lean/LegendrePrfLinearComplexityEc.lean`)

Zero-dep core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 105` public constructive theorems, `0 sorry`, standard axioms only, `< 15 s` build) certifying:
1. Legendre multiplicativity, shifted PRF equivariance, square invariance, and stride-`d` extraction;
2. Elliptic negation equivariance impossibility (`chi(x([-1]P)) = chi(x(P)) != -chi(x(P))` for `p == 3 mod 4`) and palindromic symmetry;
3. Khovratovich / Beullens query amplification & TMD `p^{1/3} < p^{1/2}` tradeoffs;
4. `F_2` LFSR uniqueness, `2^d` state-space / period bound, `LC >= N/2` incompressibility, and Berlekamp–Massey Massey-jump monotonicity;
5. Window-Hash Birthday Overhead (`>= L` multiplier per giant step while preserving `Omega(sqrt N)` collisions).

## 7. Invalidating & Censoring Conditions
- Any Panel 1 equivariance discrepancy (`< 2,400/2,400`) or PRF recovery failure (`< 24/24`).
- Any Panel 2 LFSR recovery failure (`< 16/16`) or BM annihilation/minimality error.
- Any Panel 3A `c = -1` agreement on `p == 3 mod 4` (`> 0/14,000`).
- Any Panel 4 verification failure (`pollard_rho_w16_neg < 112/112` or `ec_legendre_window_bsgs < 28/28`).
- Any `sorry`, custom axiom, or `native_decide` in `lean/LegendrePrfLinearComplexityEc.lean`.
