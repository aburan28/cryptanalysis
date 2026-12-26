# Protocol: Coppersmith / Howgrave–Graham Univariate & Bivariate `S_3` Empty-Intersection Pinch Wall (`PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-BIVAR-S3-WALL-20261225`)

- **Study ID:** `PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-BIVAR-S3-WALL-20261225`
- **Expspec ID:** `EXP-PCOP-001`
- **Wave:** `88D`
- **Branch:** `research/prime-coppersmith-howgrave-graham-s3-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, strict `max_swaps = 20_000` LLL guard) and zero-dependency core Lean 4 (`lean/CoppersmithHowgraveGrahamEcWall.lean`, `leanprover/lean4:v4.34.1`, `>= 105` public theorems, `0 sorry`), public synthetic semiprimes and prime-order curves only.

## 1. Core Scientific Question

Coppersmith's shift-polynomial lattice method (Howgrave–Graham norm bound + `LLL` reduction + exact integer root extraction) solves univariate small-root modular equations ($|x_0| < M^{1/d}$: stereotyped $e = 3$ RSA and partial-key RSA factoring) and even planted tiny-box bivariate Semaev summation equations $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{p}$ in polynomial time (`OLS < 0.15 << 0.50`). Why does the exact same algebraic machinery completely fail to accelerate cold prime-order $E(\mathbb{F}_p)$ index calculus?

Because **Howgrave–Graham on bidegree-$(2, 2)$ `S_3` requires at most $X^4 < p$ ($\beta < 1/4$, and even more tightly $X^6 < p$, $\beta < 1/6$, under optimal bivariate Jochemsz–May shifts)**, whereas **cold existence of an $m = 2$ decomposition $Q = \pm P_1 \pm P_2$ with $x_1, x_2 < X$ requires $X^2 \ge p$ ($\beta \ge 1/2$)**—creating a provably empty intersection ($X^4 < p \le X^2$ is impossible for all $X \ge 1$) and forcing any tiny-box Coppersmith relation harvest to cost at least $\Omega(p / X) = \Omega(p^{3/4})$ (and $\Omega(p^{5/6})$ under exact $S_3$ shifts), strictly worse than $\Theta(p^{1/2})$ Pollard $\rho$ `[pcc:unverified]`.

We test this thesis across five controlled experimental and formal panels:
- **Q1 (Panel 1 — Positive Control A, Univariate Coppersmith `LLL`):** Does our zero-dep exact-`BigInt` Coppersmith `LLL` engine achieve `24/24` (`100.0%`) exact polynomial-time recovery on BOTH (A1) stereotyped $e = 3$ RSA ($|x_0| < M^{0.22} < M^{0.25} < M^{1/3}$) and (A2) partial-key RSA factoring ($f(x) = x + p_0 \bmod p$, `~60%` MSBs of $p$ known $\implies |x_0| < M^{0.20} < M^{1/4}$) across `24` balanced synthetic semiprimes (`24b..48b`) with `OLS < 0.15 << 0.50` `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B, Planted Tiny-Box Bivariate `S_3` Recovery):** Does our centered bivariate `S_3^sym(u_1, u_2, x_Q) = 0 mod p` shift lattice (`m = 2`, `w = 15`) achieve `28/28` (`100.0%`) exact Howgrave–Graham certification ($\|h_1\|_2, \|h_2\|_2 < p^2 / \sqrt{15}$), exact integer vanishing $h_1(u_1, u_2) = h_2(u_1, u_2) = 0$ over $\mathbb{Z}$, and exact resultant-based `(x_1, x_2)` recovery (zero brute force!) on `28` planted prime-order curves (`28b..40b`) at $\beta = 0.10$ (strictly inside $7/60 < 1/6 < 1/4$) `[pcc:unverified]`?
- **Q3 (Panel 3 — Cold Existence-vs-Howgrave–Graham Chasm Audit):** Across `28` cold `28b..40b` curves and `28` cold `12b..18b` curves, does the Howgrave–Graham norm ratio $R_{\text{HG}}(\beta) = \|h_1\|_2 / (p^m / \sqrt{w})$ certify `< 1.0` strictly below the bivariate ceiling ($\beta \le 0.1167 < 1/6 < 1/4$) and collapse to `0/28` certs and `0/28` recoveries for all $\beta \ge 0.15$ (including `0.25, 0.35, 0.50`)—while across `28,000` cold targets on `28` cold `12b..18b` curves, empirical tiny-box decomposition density obeys the exact $p^{2\beta - 1}$ law (`~ -0.60` slope at $\beta = 0.20$, `~ -0.67` at $\beta = 1/6$, vs `~ 0.00` constant $O(1)$ density at $\beta = 0.50$) `[pcc:unverified]`?
- **Q4 (Panel 4 — Head-to-Head 6-Arm End-to-End Benchmark):** On identical verified instances, do all three positive controls (`rsa_e3_coppersmith_control`, `rsa_partial_p_coppersmith_control`, `planted_tiny_s3_bivar_coppersmith`) solve `100%` in polynomial time (`OLS < 0.15`), while on cold prime-order `E(F_p)` (`12b..18b`), `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `OLS ~ 0.50`, `O(1)` RAM) beats BOTH `cold_s3_bivar_coppersmith_beta50_probe` (`0/28` recoveries) and `cold_s3_tinybox_harvest_ic` (`28/28` verified IC solves at $\beta = 0.20$, `OLS ~ 0.80`, losing `28/28` to `<-1>`-rho even under an idealized `1`-op tiny-box oracle) `[pcc:unverified]`?
- **Q5 (Panel 5 — Machine-Checked Lean 4 Wall):** Can we formally prove the exact Howgrave–Graham integer-root theorem, constructive finite-list Cauchy–Schwarz norm-to-evaluation bounds (univariate & bivariate), univariate Coppersmith determinant ceilings, the bivariate `S_3` Empty-Intersection Pinch ($X^4 < p \le X^2$ and $X^6 < p \le X^2$ unsatisfiable), and the Tiny-Box Harvest $\Omega(p^{3/4})$ and $\Omega(p^{5/6})$ barriers in zero-dep core Lean 4 (`v4.34.1`, `>= 105` public theorems, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Univariate Coppersmith `LLL` (`24` Balanced Semiprimes `24b..48b`)

### 2.1 Semiprime Corpus
Deterministically sampled from `SEEDS.json` (`panel1_semiprime_gen`) across bit-lengths:
`[24, 24, 26, 26, 28, 28, 30, 30, 32, 32, 34, 34, 36, 36, 38, 38, 40, 40, 42, 42, 44, 44, 48, 48]`.
Each $M = p \cdot q$ has exact bit-length $b$ with distinct primes $q < p$ and $p / \sqrt{M} \in [1.02, 1.35]$ (balanced semiprime).

### 2.2 Exact Zero-Dep `BigInt` LLL & Integer Root Extraction
- Signed arbitrary-precision `BigInt` (zero external crates, `#![forbid(unsafe_code)]`) for exact shift-polynomial rows, exact inner products, exact Howgrave–Graham norm comparison $w \cdot \|h(x X)\|_2^2 < M^{2m}$, and exact Horner verification $h(x_0) = 0$.
- Stabilized `f64`-assisted exact `BigInt` LLL (exponent-normalized Gram–Schmidt + iterative multi-pass size reduction up to `8` passes per pair + strict `max_swaps = 20_000` cap, Lovász $\delta = 0.99$).
- Scaled polynomial root extraction on $H(u) = h(u X) / \|h(x X)\|_2$ ($u \in [-1, 1]$) via Durand–Kerner complex root polishing + derivative polish + exact `BigInt` integer verification $h(x_{\text{cand}}) == 0$ (zero brute-force search).

### 2.3 Sub-Controls A1 & A2
- **A1 (`rsa_e3_coppersmith_control`):** $f(x) = (m_0 + x)^3 - C \bmod M$ ($d = 3$), unknown offset $0 < x_0 < X = \lfloor M^{0.22} \rfloor < M^{0.25} < M^{1/3}$. Shift lattice $g_{i, j}(x X) = (x X)^i f(x X)^j M^{m - j}$ with `m = 3, t = 2` (`w = 11`). Verify `R_HG < 1.0`, `h(x_0) == 0` over $\mathbb{Z}$, and `(m_0 + x_0)^3 == C mod M`. Record exact `lll_swaps`, `lll_vec_ops`, `wall_us`, plus exact comparison against naive `X`-box search and naive $\sqrt{M}/2$ trial factoring.
- **A2 (`rsa_partial_p_coppersmith_control`):** $f(x) = x + p_0 \bmod p$ ($d = 1$, `~60%` MSBs of $p$ known so $0 < x_0 = p - p_0 < X = \lfloor M^{0.20} \rfloor < M^{1/4}$). Shift lattice $M^{m - k} f(x)^k$ ($0 \le k < m$) and $x^i f(x)^m$ ($0 \le i < t$) with `m = 6, t = 6` (`w = 12`). Verify `R_HG = ||h(x X)||_2 / (p^m / sqrt(12)) < 1.0`, `h(x_0) == 0` over $\mathbb{Z}$, and `p * q == M`.

## 3. Panel 2: Positive Control B — Live Bivariate Coppersmith `S_3` Tiny-Box Recovery (`28` Curves `28b..40b`)

- Sample `28` strictly prime-order short-Weierstrass curves $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ (`4` curves each at `28, 30, 32, 34, 36, 38, 40b`; prime order verified via exact BSGS / point-order verification and Miller–Rabin).
- For each curve, plant $Q = P_1 + P_2$ with tiny distinct abscissas $0 < x_1 < x_2 < X = \lfloor p^{0.10} \rfloor$ (strictly inside BOTH $X^6 < p$ and $X^4 < p$, and below the finite-$m = 2$ Jochemsz–May ceiling $7/60 = 0.1167$).
- Compress $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{p}$ into the exact symmetric quadratic $S_3^{\text{sym}}(e_1, e_2, x_Q) = e_2^2 - 2 x_Q e_1 e_2 + x_Q^2 e_1^2 - (4 x_Q^2 + 2 A) e_2 - (2 A x_Q + 4 B) e_1 + (A^2 - 4 B x_Q) \equiv 0 \pmod{p}$ where $(e_1, e_2) = (x_1 + x_2, x_1 x_2)$, center via $u_1 = e_1 - X$, $u_2 = e_2 - \lfloor X^2 / 2 \rfloor$ ($|u_1| \le E_1 = X$, $|u_2| \le E_2 = \lceil X^2 / 2 \rceil$), and build the `m = 2` (`w = 15`) shift lattice.
- Reduce with exact `BigInt` LLL (`max_swaps = 20_000`). Verify BOTH `||h_1||_2 < p^2 / sqrt(15)` AND `||h_2||_2 < p^2 / sqrt(15)` (`R_HG < 1.0`), verify exact integer vanishing `h_1(u_1, u_2) == 0` AND `h_2(u_1, u_2) == 0` over $\mathbb{Z}$, compute the exact univariate Sylvester resultant $R(u_1) = \text{Res}_{u_2}(h_1, h_2)$ (via exact modular Sylvester determinants over large 61-bit primes + Cantor–Zassenhaus root extraction mod $q$ lifted to exact integer $u_1$, then solving $h_1(u_1, u_2) = 0$ over $\mathbb{Z}$ and Vieta $t^2 - e_1 t + e_2 = 0$), and verify exact recovery of `{x_1, x_2}` and `P_1 ± P_2 == ±Q` (`28/28` required!).

## 4. Panel 3: Cold Prime-Field `E(F_p)` Existence-vs-Howgrave–Graham Chasm Audit

### 4.1 Panel 3A — Howgrave–Graham Norm-Ratio Breakdown Across $\beta$
- Evaluate exact shortest-vector Howgrave–Graham norm ratios $R_{\text{HG}, 1}(\beta) = \|h_1\|_2 / (p^2 / \sqrt{15})$ and $R_{\text{HG}, 2}(\beta) = \|h_2\|_2 / (p^2 / \sqrt{15})$ across:
  - `28` cold prime-order `28b..40b` curves at $\beta \in \{0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.35, 0.50\}$,
  - `28` cold prime-order `12b..18b` curves (`4` curves per bit `12..18b`) at $\beta \in \{0.15, 0.20, 0.25, 0.35, 0.50\}$.
- Verify `R_HG < 1.0` certificates occur strictly below the theoretical finite-$m = 2$ ceiling (`7/60 = 0.1167 < 1/6 < 1/4`), and verify **`0/28` Howgrave–Graham certificates and `0/28` cold integer-root recoveries** at $\beta \in \{0.15, 0.20, 0.25, 0.35, 0.50\}$ (where the shortest vector collapses onto the trivial constant plateau $\|p^2\|_2 / (p^2 / \sqrt{15}) = \sqrt{15} = 3.8730$ and $\|h_2\|_2 / (p^2 / \sqrt{15}) \gg 1$).

### 4.2 Panel 3B — Cold Tiny-Box Density Collapse (`28,000` Cold Targets, `12b..18b`)
- On all `28` cold prime-order curves (`12b..18b`), sample `1,000` independent cold scalar-blind targets $Q = [k]G$ per curve (`28,000` total).
- For each $\beta \in \{1/6 \approx 0.1667,\; 0.20,\; 0.25,\; 0.50\}$, precompute the exact factor base $\mathcal{B}(\beta) = \{P \in E(\mathbb{F}_p) : x(P) < \lceil p^\beta \rceil\}$ and the exact set of all pairwise sums $\pm P_1 \pm P_2$ ($P_1, P_2 \in \mathcal{B}(\beta)$), and count exact cold decomposition hits.
- Fit OLS log-log density slope $\log_2 P_{\text{hit}}(\beta)$ vs $\log_2 p$: verify exact $p^{2\beta - 1}$ collapse (`~ -0.67` at $\beta = 1/6$, `~ -0.60` at $\beta = 0.20$, `~ -0.50` at $\beta = 0.25$, vs constant `~ 0.00` $O(1)$ existence at $\beta = 0.50$).

## 5. Panel 4: Six-Arm Head-to-Head End-to-End Benchmarks

1. `rsa_e3_coppersmith_control` (`24` balanced `24b..48b` semiprimes, `24/24` verified, `OLS < 0.15`),
2. `rsa_partial_p_coppersmith_control` (`24` balanced `24b..48b` semiprimes, `24/24` verified, `OLS < 0.15`),
3. `planted_tiny_s3_bivar_coppersmith` (`28` planted `28b..40b` curves at $\beta = 0.10$, `28/28` verified, `OLS < 0.15`),
4. `cold_ec_pollard_rho_w16_neg` (`28` cold `12b..18b` curves $\times$ `4` seeds = `112/112` verified `[k_rec]G == Q`, $W = 16$ adding walk with $\langle -1 \rangle$ negation map `y -> min(y, p - y)`, Brent cycle detection + deterministic escape, `OLS ~ 0.50`, `O(1)` RAM `< 2 KiB`),
5. `cold_s3_bivar_coppersmith_beta50_probe` (`28` cold `12b..18b` + `28` cold `28b..40b` curves at $\beta = 0.50$: `0/28` cold recoveries on both sets due to Howgrave–Graham breakdown),
6. `cold_s3_tinybox_harvest_ic` (`28` cold `12b..18b` curves at $\beta = 0.20$: live randomized-shift relation harvesting $Q_t = [a_t]G + [b_t]Q$ using an idealized `1`-op tiny-box oracle + exact $\mathbb{F}_N$ Gaussian elimination verifying `[k_rec]G == Q` on `28/28` curves, measuring exact harvest trials scaling at `OLS ~ 0.80` and losing `28/28` to `<-1>`-Pollard rho!).

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

- File: `lean/CoppersmithHowgraveGrahamEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `>= 105` public theorems, `0 sorry`, standard axioms only).
- Formalizes:
  1. Exact **Howgrave–Graham Integer-Root Theorem** over `Int` (`M_pow ∣ h_val -> h_val.natAbs < M_pow.natAbs -> M_pow != 0 -> h_val = 0`),
  2. Exact constructive **Cauchy–Schwarz Norm-to-Evaluation Bound** over finite `List Int` (both univariate `(sum c_i x^i)^2 <= w * sum (c_i X^i)^2` and bivariate monomial lists `(sum c_k x^{a_k} y^{b_k})^2 <= w * sum (c_k X^{a_k} Y^{b_k})^2`) and the composed **End-to-End Howgrave–Graham Polynomial Theorem**,
  3. **Univariate Coppersmith Positive-Control Determinant Bounds** (RSA $e = 3$ ceiling `1/3`, partial-key factoring ceiling `1/4`),
  4. **Bivariate `S_3` Symmetry, Finite-$m$ Ceiling `(4m-1)/(24m+12) < 1/6 < 1/4`, and Empty-Intersection Pinch Theorems** (`X^4 < p /\ p <= X^2 -> False` and `X^6 < p /\ p <= X^2 -> False` for all `X >= 1, p >= 2`),
  5. **Tiny-Box Harvest $\Omega(p^{3/4})$ & $\Omega(p^{5/6})$ Barriers** (`X^4 < p -> X * T >= p -> T^4 > p^3` and `X^6 < p -> X * T >= p -> T^6 > p^5`, proving strict $p^{1/4}$ and $p^{1/3}$ gaps above $\sqrt{p}$ Pollard $\rho$, plus general degree-$d$ generalization).

## 7. Invalidating & Censoring Conditions
- Any Panel 1 A1/A2 control failing exact modular/factor verification or `R_HG < 1.0` invalidates Panel 1.
- Any Panel 2 planted curve failing exact `R_HG < 1.0`, exact `h_1 == 0 /\ h_2 == 0` over $\mathbb{Z}$, or exact `{x_1, x_2}` recovery invalidates Panel 2.
- Any Panel 4 Pollard $\rho$ or IC solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom `axiom`, `native_decide`, or build failure invalidates Panel 5.
- Any LLL instance hitting `max_swaps = 20_000` is recorded explicitly and never silently dropped.
