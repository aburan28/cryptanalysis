# Protocol: Quadratic Sieve `q`-Periodic Polynomial Log-Sieving vs Prime-Field `E(F_p)` Non-Sievability & Smooth-`x` Kernel Decoupling (`PRIME-QUADRATIC-SIEVE-PERIODICITY-VS-EC-20261225`)

- **Study ID:** `PRIME-QUADRATIC-SIEVE-PERIODICITY-VS-EC-20261225`
- **Expspec ID:** `EXP-PQSV-001`
- **Branch:** `research/prime-quadratic-sieve-periodicity-vs-ec-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` theorems, `0 sorry`), public synthetic semiprimes and synthetic cold prime-order curves only.

## 1. Core Scientific Question

Why does `q`-stride polynomial log-sieving locate ALL `B`-smooth candidates of `Q(x) = (x + ceil(sqrt(M)))^2 - M` in `O(L log log B)` additive operations and turn `|B| + 1` smooth values into an exact `F_2` congruence-of-squares factorization in sub-exponential `L_M[1/2]` time, yet completely fail on cold prime-order elliptic curves `E(F_p)`—both because `q | x([k]G)` is strictly aperiodic in `k` (`P(q | x([k+q]G) | q | x([k]G)) == 1/q`, zero `q`-stride persistence) and because even `|B| + 10` exact `B`-smooth `x([k_i]G)` points yield `0` elliptic-curve group relations under `F_2` factorization kernels?

We resolve this across five pre-registered experimental and formal panels:

- **Q1 (Positive Control A — Live `QS` Factoring `24..48b`):** Does our zero-dep Rust Quadratic Sieve (`Q(x) = (x + ceil(sqrt(M)))^2 - M`, Tonelli–Shanks roots `r_1, r_2 mod q`, `q`-stride additive log-sieving, bit-packed `F_2` Gaussian elimination) factor `24/24` balanced semiprimes (`24..48b`) with OLS ops slope `< 0.30 << 0.50` vs odd trial division (`~0.50`), beating trial division by `50x..2,000x+` at `48b`, with `100.0%` exact `q`-stride divisibility persistence (`0` misses) `[pcc:unverified]`?
- **Q2 (Positive Control B — `q`-Stride Sieve Acceleration vs Per-Candidate Trial Division):** Over identical `Q(x)` intervals (`L in {1024, 4096, 16384, 65536}`, `B in {64, 128, 256, 512}`), does `q`-stride log-sieving achieve `100.0%` identical smooth-set recall with `5x..30x+` operation reduction (`O(L log log B)` vs `O(L * |B|)`) `[pcc:unverified]`?
- **Q3 (Core Cold `E(F_p)` Non-Sievability & Smooth-`x` Kernel Decoupling across `28` Curves `12..18b`):**
  - **3A:** Across `280` `(curve, q)` pairs (`28` curves `x` `10` primes `q in {3, 5, 7, 11, 13, 17, 19, 23, 29, 31}`, `1,800` consecutive points/curve -> `> 500,000` stride checks), does `P(q | x([k+q]G) | q | x([k]G))` match uniform random `1/q` (`obs/(1/q) ~ 1.00`, pooled-by-`q` `max |Z| < 2.5`) vs `1.0000` (`100.0%`) in `QS` (`> 100 sigma` separation) `[pcc:unverified]`?
  - **3B:** Across lags `d = 1..32`, do smooth-`x` and small-`x` indicators exhibit zero arithmetic-progression stride autocorrelation (`|r_d| < 0.03`, `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits) `[pcc:unverified]`?
  - **3C:** On all `28` curves, when harvesting `|B| + 10` genuine `B`-smooth `x([k_i]G)` points (`100%` exact integer factorizations) and extracting `>= 10` independent `F_2` left-kernel vectors per curve (`>= 280` exact perfect-square products `prod_{i in S} x([k_i]G) = Y^2`), do `0/28` curves (`~0%`, matching `1/N` chance) yield elliptic-curve group relations `sum_{i in S} (+- k_i) == 0 mod N` vs `100.0%` in `QS` `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks):** Head-to-head across `24` `QS` semiprimes (`24..48b`) and `28` cold prime-order `E(F_p)` curves (`12..18b`), does `qs_polynomial_sieve_control` hit `24/24` at OLS `< 0.30`, `cold_ec_pollard_rho_w16_neg` hit `112/112` (`28 x 4` seeds) at OLS `~0.50` (`O(1)` RAM) winning `28/28` cold EC curves over `ec_s3_unsievable_harvest_ic` (`28/28`, OLS `~0.80`), while `ec_qs_smooth_x_f2_probe` gets `0/28` cold recoveries `[pcc:unverified]`?
- **Q5 (Zero-Dep Core Lean 4 Formalization):** Can `lean/QuadraticSievePeriodicityVsEc.lean` machine-check `>= 105` constructive theorems (`0 sorry`, standard axioms only, `< 15 s` build) covering Polynomial Sieve `q`-Periodicity, `QS` Congruence-of-Squares Splitting, Mod-`p` Wrap-Around `q`-Periodicity Destruction, and Elliptic Smooth-`x` Kernel Decoupling `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A: Live Quadratic Sieve (`24` Balanced Semiprimes `24..48b`)

### 2.1 Corpus
Deterministically sampled from `SEEDS.json` (`panel1_semiprime_gen`) across `6` rungs (`4` balanced semiprimes per rung):
`[24, 28, 32, 36, 42, 48]` (`24` semiprimes total). Each $M = p_1 p_2$ satisfies $2^{b-1} \le M < 2^b$, $p_1 < p_2$ prime, and $p_1 / \sqrt{M} \in [0.74, 0.96]$.

### 2.2 Solvers & Persistence Verification
1. **`qs_polynomial_sieve_control`:**
   - $s = \lceil \sqrt{M} \rceil$, $Q(x) = (x + s)^2 - M$.
   - Factor base $\mathcal{B} = \{-1, 2\} \cup \{q \le B \text{ odd prime} : (M / q) = +1\}$, with $B$ scaled smoothly with bit-length (`B = [59, 89, 131, 199, 311, 461]` for `[24, 28, 32, 36, 42, 48]`).
   - Exact Tonelli–Shanks roots $r_1, r_2 \bmod q$ satisfying $(r_i + s)^2 \equiv M \pmod q$ (plus prime-power Hensel lifting for small powers $q^k \le B$).
   - Centered blockwise additive `q`-stride log-sieving outward from $x = 0$ (`sieve[r + j*q] += log2_q`), verifying `100.0%` exact `q`-stride divisibility persistence (`Q(r + j*q) % q == 0` for every stride index across all $q \in \mathcal{B}$, `0` misses).
   - Smooth candidate trial verification over $\mathcal{B}$, followed by bit-packed $\mathbb{F}_2$ Gaussian elimination once `|B| + 8` smooth relations are collected, extracting $X^2 \equiv Y^2 \pmod M$ and nontrivial factor $g = \gcd(|X - Y|, M)$.
   - Count exact `qs_ops = sieve_adds + candidate_trial_divs + gauss_word_ops`, wall time (`ms`), and exact verification `p_1 * p_2 == M && 1 < p_1 && p_1 < M`.
2. **`odd_trial_division`:**
   - Exact odd trial division $d = 3, 5, 7, \dots$ up to $\lfloor \sqrt{M} \rfloor$, recording `td_ops`, wall time (`ms`), and exact factor verification.

## 3. Panel 2 — Positive Control B: `q`-Stride Sieve vs Per-Candidate Trial Division

On a deterministic `44b` balanced semiprime $M$ (`SEEDS.json`: `panel2_semiprime_gen`), evaluate all `16` cells `(L, B)` for `L in {1024, 4096, 16384, 65536}` (`x in [-L/2, L/2)`) and `B in {64, 128, 256, 512}`:
- Compare `q_stride_log_sieve` (with Hensel-lifted prime powers $q^k \le \min(L, 4096)$ and fixed-point `x64` log-threshold slack so zero smooths are missed) against `per_candidate_trial_div` (dividing every $|Q(x)|$ by every $q \in \mathcal{B}$).
- Measure exact smooth-set recall (`100.0%` exact set equality required), total arithmetic ops (`op_reduction = trial_ops / sieve_ops`), and median wall time across `5` runs (`wall_speedup`).

## 4. Panel 3 — Core Cold `E(F_p)` Non-Sievability & Smooth-`x` Kernel Decoupling (`28` Curves `12..18b`)

### 4.1 Curve Corpus
Deterministically sampled from `SEEDS.json` (`panel3_curve_gen`): `28` cold prime-order short-Weierstrass curves $E(\mathbb{F}_p): y^2 = x^3 + A x + B_c$ (`4` per rung across `12, 13, 14, 15, 16, 17, 18` bits), each satisfying:
- $p$ prime of exact bit-length $b$,
- $N = \#E(\mathbb{F}_p)$ strictly prime (certified via Hasse-interval BSGS + Miller–Rabin + `[N]G == O`), $N \ne p$ (non-anomalous), $j(E) \notin \{0, 1728\}$.

### 4.2 Sub-Panels
- **Panel 3A (`q`-Stride Persistence on `x([k]G)`):** Over $k = 1, \dots, 1800$ on all `28` curves and all `10` primes $q \in \{3, 5, 7, 11, 13, 17, 19, 23, 29, 31\}$ (`280` `(curve, q)` pairs, `504,000` point-prime evaluations), compute conditional persistence $\hat{p}_q = P(q \mid x([k+q]G) \mid q \mid x([k]G))$, compare to uniform $1/q$ via ratio $\hat{p}_q / (1/q)$ and standardized $Z$-score (both per-`q` pooled across `28` curves and per-pair), and compute the exact `Z`-separation against `QS` (`1.0000`).
- **Panel 3B (Lag-`d` Autocorrelation, AUC & Bias-Corrected MI):** Across lags $d = 1, \dots, 32$ over $k = 1, \dots, 1800$ on all `28` curves, evaluate both $I_{\text{smooth}}(k) = \mathbf{1}[x([k]G) \text{ is } B_{\text{sm}}\text{-smooth}]$ (with $B_{\text{sm}}$ chosen per bit-length for `~20..35%` base rate) and $I_{\text{small}}(k) = \mathbf{1}[x([k]G) < B_{\text{fb}}]$ ($B_{\text{fb}} = \lfloor p / 4 \rfloor$). Measure pooled lag-$d$ Pearson autocorrelation $r_d$, lag-$d$ stride-predictor ROC-AUC, and Miller–Madow bias-corrected mutual information $\text{MI}_{\text{bc}}$ (bits), contrasted against `QS` lag-$d$ controls.
- **Panel 3C (Smooth-`x` `F_2` Kernel Non-Transfer):** On each of the `28` curves, take the first $r$ primes ($r = 12$ at `12..14b`, $r = 16$ at `15..16b`, $r = 20$ at `17..18b`), harvest `r + 10` consecutive $\mathcal{B}$-smooth abscissas $x([k_i]G) = \prod_{j=1}^r q_j^{e_{ij}}$ (`100%` exact integer factorization verified), compute the exact $\mathbb{F}_2$ left-kernel (`>= 10` independent kernel vectors per curve -> `>= 280` total), verify `100.0%` exact perfect-square integer products $\prod_{i \in S} x([k_i]G) = Y^2$, and test whether any kernel vector satisfies $\sum_{i \in S} [k_i]G = \mathcal{O}$ (unsigned) or $\sum_{i \in S} \epsilon_i [k_i]G = \mathcal{O}$ (canonical $y < p/2$ lift sign), comparing directly to `1/N` random chance and `100.0%` `QS` relation validity.

## 5. Panel 4 — End-to-End Live Benchmarks (`24` Semiprimes + `28` Cold `E(F_p)` Curves)

Four live arms under shared counted prime-field `ops30 = fmul + 30 * finv` (for EC arms) and `qs_ops` / `td_ops` (for factoring):
1. **`qs_polynomial_sieve_control`** (`24/24` semiprimes `24..48b`): live `L_M[1/2]` positive control (`OLS < 0.30`).
2. **`cold_ec_pollard_rho_w16_neg`** (`28` curves `x` `4` targets/seeds = `112/112` verified `[k_rec]G == Q`): negation-map `<-1>`-quotiented Teske $W = 16$ Pollard $\rho$ with Brent cycle detection and deterministic degenerate-collision escape (`OLS ~ 0.50`, `O(1)` RAM `< 2 KiB`).
3. **`ec_s3_unsievable_harvest_ic`** (`28/28` verified `[k_rec]G == Q` on primary cold targets): genuine unsievable `m = 2` Semaev $S_3(x_1, x_2, x_R) = 0$ index calculus over small-abscissa factor base $\mathcal{F}$ (`|F| = ceil(0.65 * N^{1/3})`), harvesting `|F| + 3` verified `S_3 == 0` relations via Montgomery-batched unsievable scan + exact mod-$N$ Gaussian elimination (`OLS ~ 0.80..0.95 >> 0.50`, losing `28/28` to `<-1>`-rho).
4. **`ec_qs_smooth_x_f2_probe`** (`28` cold curves): direct `QS` $\mathbb{F}_2$ smooth-$x$ kernel probe on mixed target combinations $R_i = [a_i]G + [b_i]Q$ (`|B| + 10` smooths -> `>= 10` exact perfect-square kernels per curve), measuring cold target recovery rate (`0/28`).

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization

- File: `lean/QuadraticSievePeriodicityVsEc.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 105` public theorems, `0 sorry`, standard axioms only, `< 15 s` build).
- Machine-checks:
  1. Polynomial Sieve `q`-Periodicity Theorem (`q | Q(r) <-> q | Q(r + j*q)` for quadratic and general degree-`d` polynomials + prime powers `q^k`),
  2. `QS` Congruence-of-Squares Splitting Theorem (`M | X^2 - Y^2` + nontriviality -> `1 < gcd(X - Y, M) < M`) and `F_2` parity-kernel soundness,
  3. Mod-`p` Wrap-Around `q`-Periodicity Destruction Theorem (`gcd(p, q) = 1` + `a + b >= p` -> `((a + b) % p) % q != ((a % q) + (b % q)) % q`),
  4. Elliptic Smooth-`x` Kernel Decoupling Theorem (`x(P) = x(-P)` + explicit prime-order `E(F_p)` counterexamples where `x(P_1)*x(P_2) = s^2` in `Z` yet `P_1 + P_2 != O` and `P_1 - P_2 != O`, plus non-homomorphism and unsievable `m = 2` IC work barrier).

## 7. Invalidating & Censoring Conditions
- Any Panel 1 semiprime factor verification failure (`p_1 * p_2 != M`) or any `q`-stride divisibility miss (`Q(r + j*q) % q != 0`) invalidates Panel 1.
- Any Panel 2 recall `< 100.0%` between `q`-stride log-sieve and per-candidate trial division invalidates Panel 2.
- Any Panel 3 smooth-`x` factorization mismatch or non-square `F_2` kernel product invalidates Panel 3.
- Any Panel 4 ECDLP recovery failing `[k_rec]G == Q` or `S_3(x_1, x_2, x_R) != 0` invalidates Panel 4.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
