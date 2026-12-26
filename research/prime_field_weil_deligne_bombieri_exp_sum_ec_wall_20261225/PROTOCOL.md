# Protocol: Weil–Deligne & Bombieri–Weil Exponential-Sum Cancellation Wall on Prime-Order `E(F_p)` (`PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225`)

- **Study ID:** `PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225`
- **Expspec ID:** `EXP-PWEI-001`
- **Branch:** `research/prime-weil-deligne-bombieri-exp-sum-ec-20261225`
- **Base Commit:** `fc5630fb1e`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, slope, count, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency Core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only), synthetic prime-order curves only.

## 1. Research Questions

In analytic number theory and cryptographic pseudorandomness (`EC-PRG`, Kaliski, Bombieri, Weil, Kohel–Shparlinski), additive character sums
$$S(a, b) = \sum_{P \in E(\mathbb{F}_p)\setminus\{\mathcal{O}\}} e_p\!\big(a\,x(P) + b\,y(P)\big), \qquad e_p(v) = \exp\!\left(\frac{2\pi i\,v}{p}\right),$$
obey **Bombieri–Weil square-root cancellation** $|S(a, b)| \le C\sqrt{p}$ ($C = 3$ for 1D $S_x(a)$ where $\phi = ax$ has a pole of order $2$ at $\mathcal{O}$ on genus $g = 1$; $C = 4$ for $S_y(b)$ and 2D $S_{xy}(a, b)$ where $\phi = ax + by$ has a pole of order $3$ at $\mathcal{O}$), whereas additive/linear maps on $\mathbb{F}_p^+$ exhibit coherent $O(p)$ resonance spikes $|S(c)| = p$ that recover secret multipliers directly. We test and formally prove why exponential-sum cancellation, Kloosterman / Bombieri–Weil bounds, and additive-character / phase distinguishers on $(x(Q), y(Q), x(Q+G))$ yield zero sub-rho advantage on cold prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Control A — Exact `O(p)` Coherent Fourier Resonance on `F_p^+`):** Across `24` primes (`p in [101, 2003]`), does our exact complex character-sum evaluator hit `24/24` (`100.0%`) coherent resonance peaks $|S(c)| = p$ (`|S|/sqrt(p) = sqrt(p)`), `100.0%` exact recovery of `c`, and `< 1e-9` off-peak cancellation on linear maps $f(k) = (c k + d) \bmod p$ `[pcc:unverified]`?
- **Q2 (Positive Control B — Live Exact Kloosterman Sums, Weil's `2*sqrt(p)` Bound & Parseval Energy):** Across `24` primes (`p in [101, 1009]`), do all exact Kloosterman sums $K(a, 1; p) = \sum_{x=1}^{p-1} e_p(a x + x^{-1})$ (`a in [1, p-1]`) satisfy Weil's sharp bound $|K(a, 1; p)| \le 2\sqrt{p}$ (`0` violations), vanishing imaginary part (`< 1e-10`), and the exact Parseval/Plancherel identity $\sum_{a=1}^{p-1} |K(a, 1; p)|^2 = p^2 - p - 1$ (`max_rel_err < 1e-11` on `24/24` primes) `[pcc:unverified]`?
- **Q3 (Panel 3A — Exact Exhaustive Bombieri–Weil Exponential-Sum Cancellation Wall on Prime-Order `E(F_p)`):** Across `16` prime-order curves (`p in [101, 509]`), do full-curve 1D sums $S_x(a)$ (`a in [1, p-1]`), $S_y(b)$ (`b in [1, p-1]`), 2D sums $S_{xy}(a, b)$ (`256` pairs/curve = `4,096` exact 2D sums), and half-orbit partial sums $S_{N/2}(a)$ obey Bombieri–Weil square-root cancellation (`|S_x(a)| <= 3*sqrt(p)`, `|S_y(b)| <= 4*sqrt(p)`, `|S_{xy}(a, b)| <= 4*sqrt(p)`, `|S_{N/2}(a)| = O(sqrt(p) log p)`), exact vanishing $\mathrm{Im}(S_y(b)) = 0$ (`< 1e-11` on `16/16` curves by $y(-P) = -y(P) \bmod p$), and exact $S_x$ Parseval energy $\sum_{a=1}^{p-1} |S_x(a)|^2 = (N - 1)(2p - N + 1)$ (`max_rel_err < 1e-11` on `16/16` curves) `[pcc:unverified]`?
- **Q4 (Panel 3B & Panel 4 — Cold `E(F_p)` Phase Independence & Head-to-Head ECDLP Benchmarks):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `4` curves/bit-length, `28,000` cold targets `Q = [k]G`), do all `6` additive-character / phase features on $(x(Q), y(Q), x(Q+G))$ show zero statistically significant leakage against `LSB(k)` and `MSB(k)` (`0/28` curves leaking, mean `AUC ~ 0.50`, `MI_bc ~ 0.000` bits), and how do `W = 16` negation Pollard $\rho$ (`112/112` verified cold solves, `O(1)` RAM, OLS `~ 0.50`) vs `F_p^+` coherent Fourier peak finder (`24/24` on `F_p^+`, `0/28` on cold `E(F_p)`), exhaustive Bombieri–Weil DFT scan (`Omega(p)` ops, OLS `>= 1.00`), and cold phase probes (`0/28` solves) compare `[pcc:unverified]`?
- **Q5 (Panel 5 — Machine-Checked Core Lean 4 Formalization):** Can we certify negation-involution odd-sum vanishing, exact `x`-multiplicity `2`, discrete finite-field orthogonality & Kloosterman / $S_x$ Parseval identities, coherent-vs-square-root separation, information-theoretic sample complexity $\ge p / C^2$, and concrete `secp256k1` bias/sample bounds (`>= 2^{253}` samples for `C = 2`, `+125..+126` bits worse than `2^{128}` Pollard $\rho$) in zero-dependency Core Lean 4 (`v4.34.1`, `>= 150` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only) `[pcc:unverified]`?

## 2. Panel Specifications

### 2.1 Panel 1 — Positive Control A: Exact `O(p)` Coherent Fourier Resonance on `F_p^+`
- Corpus: `24` primes in `[101, 2003]` frozen in `SEEDS.json` (`panel1_primes`).
- For each prime `p`, sample secret `c in [1, p-1]` and shift `d in [0, p-1]` deterministically from `panel1_linear_maps`, define $f(k) = (c k + d) \bmod p$.
- Compute $S(a) = \sum_{k=0}^{p-1} e_p(f(k) - a k)$ for all $a \in \{0, \dots, p-1\}$ using precomputed exact `f64` roots of unity $e_p(r) = (\cos(2\pi r/p), \sin(2\pi r/p))$.
- Verify `argmax_a |S(a)| == c` (`24/24`), peak error `||S(c)| - p| < 1e-9`, peak normalized ratio `|S(c)| / sqrt(p) == sqrt(p)`, and max off-peak `max_{a != c} |S(a)| < 1e-9`.

### 2.2 Panel 2 — Positive Control B: Live Exact Kloosterman Sums & Parseval Identity
- Corpus: `24` primes in `[101, 1009]` frozen in `SEEDS.json` (`panel2_primes`).
- For each prime `p`, evaluate $K(a, 1; p) = \sum_{x=1}^{p-1} e_p(a x + x^{-1} \bmod p)$ for all $a \in \{1, \dots, p-1\}$.
- Verify:
  1. Weil bound: $|K(a, 1; p)| \le 2\sqrt{p}$ for `100.0%` of evaluations (`0` violations).
  2. Exact Parseval identity: $\left|\sum_{a=1}^{p-1} |K(a, 1; p)|^2 - (p^2 - p - 1)\right| / (p^2 - p - 1) < 10^{-11}$ on `24/24` primes.
  3. Odd symmetry check: $\max_a |\mathrm{Im}(K(a, 1; p))| < 10^{-10}$.

### 2.3 Panel 3A — Exhaustive Bombieri–Weil Cancellation Wall on Prime-Order `E(F_p)`
- Corpus: `16` primes in `[101, 509]` frozen in `SEEDS.json` (`panel3a_primes`). For each prime `p`, deterministically sample a non-singular, non-anomalous ($N \ne p$, $j \notin \{0, 1728\}$) prime-order short-Weierstrass curve $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ with exact prime order $N = \#E(\mathbb{F}_p)$ and generator $G$.
- Enumerate all $N - 1$ affine points $P_k = [k]G$ ($k = 1, \dots, N-1$).
- Evaluate:
  1. 1D `x`-sums $S_x(a) = \sum_{P \ne \mathcal{O}} e_p(a\,x(P))$ for all $a \in [1, p-1]$: verify `100.0%` obey Bombieri–Weil $|S_x(a)| \le 3\sqrt{p}$ (also report max $|S_x(a)|/\sqrt{p}$, mean $|S_x(a)|/\sqrt{p}$, and exact Parseval error against $(N-1)(2p - N + 1)$).
  2. 1D `y`-sums $S_y(b) = \sum_{P \ne \mathcal{O}} e_p(b\,y(P))$ for all $b \in [1, p-1]$: verify `100.0%` obey $|S_y(b)| \le 4\sqrt{p}$ AND exact vanishing $\max_b |\mathrm{Im}(S_y(b))| < 10^{-11}$ on `16/16` curves by negation pairing $y(-P) = -y(P) \bmod p$.
  3. 2D `(x, y)`-sums $S_{xy}(a, b) = \sum_{P \ne \mathcal{O}} e_p(a\,x(P) + b\,y(P))$ over `256` deterministic non-trivial pairs `(a, b)` with `a != 0, b != 0` per curve (`4,096` exact 2D sums): verify `100.0%` obey Bombieri–Weil $|S_{xy}(a, b)| \le 4\sqrt{p}$ (`0` violations).
  4. Half-orbit partial sums $S_{N/2}(a) = \sum_{k=1}^{\lfloor N/2 \rfloor} e_p(a\,x([k]G))$ for all $a \in [1, p-1]$: verify Kohel–Shparlinski $O(\sqrt{p}\log p)$ square-root cancellation (report max $|S_{N/2}(a)|/\sqrt{p}$ and max $|S_{N/2}(a)|/(\sqrt{p}\ln p)$).

### 2.4 Panel 3B — Cold `E(F_p)` Consecutive-Step `(x(Q), y(Q), x(Q+G))` Phase Independence
- Corpus: `28` cold prime-order $E(\mathbb{F}_p)$ curves across `12..18b` (`4` curves per bit-length, `N != p`, $j \notin \{0, 1728\}$), sampled from `panel3b_cold_curves`.
- On each curve, sample `1,000` cold scalar-blind targets $Q = [k]G$ with $k \in [2, N-2]$ (`28,000` total targets).
- Compute `6` public additive-character / phase features from `(x(Q), y(Q), x(Q+G))`:
  1. `cos_x`: $\cos(2\pi\,x(Q)/p)$
  2. `sin_y`: $\sin(2\pi\,y(Q)/p)$
  3. `cos_x_plus_xstep`: $\cos(2\pi\,(x(Q) + x(Q+G) \bmod p)/p)$
  4. `cos_x_plus_y`: $\cos(2\pi\,(x(Q) + y(Q) \bmod p)/p)$
  5. `lin_2x_3y`: $((2 x(Q) + 3 y(Q)) \bmod p) / p$
  6. `dx_step`: $((x(Q+G) - x(Q)) \bmod p) / p$
- Evaluate exact Mann–Whitney U `AUC`, normal-approximation `Z`-score, and `8`-bin Miller–Madow bias-corrected mutual information `MI_bc` (bits) against BOTH `LSB(k)` and `MSB(k)` (`336` feature-target tests).
- Define a curve leak as any feature-target test exceeding Bonferroni-adjusted `|Z| > 3.80` (for `336` tests, $\alpha \approx 0.05$) AND record overall `max |Z|`, mean `AUC`, and mean `MI_bc`.

### 2.5 Panel 4 — E2E Head-to-Head ECDLP Benchmarks (`28` Curves, `12..18b`)
Shared field-cost metric: `ops30 = fmul + 30 * finv` (exact affine short-Weierstrass $\mathbb{F}_p$ arithmetic).
1. **`pollard_rho_w16_neg` (`W = 16` Negation Pollard $\rho$):** `4` targets/curve $\times$ `28` curves = `112` cold targets, canonical negation equivalence `min(y, p - y)`, Brent cycle detection with deterministic restarts, verifying `[k_rec]G == Q` on `112/112` targets, `O(1)` working memory (`< 2 KiB`), OLS `ops30` scaling slope vs $N$.
2. **`fp_additive_fourier_peak` (Coherent `F_p^+` Peak Finder):** `24/24` on `F_p^+` linear maps vs `0/28` cold solves on `E(F_p)` (testing top-`8` phase projections from `(x(Q), y(Q), x(Q+G))` against `[k_hat]G == Q`).
3. **`bw_dft_single_freq` & `bw_orbit_char_scan` (Bombieri–Weil DFT Scan):** Exact full-group evaluation of `S_x(1)` (`Omega(N)` ops, `0/28` solves) and exhaustive character-phase scan `Re(e_p(x(Q) - x([k]G))) == 1` over `k = 1..N-1` (`28/28` solves at `Theta(N)` cost, OLS `ops30` slope `~ 1.00 >> 0.50`).
4. **`cold_char_phase_probe`:** Single-shot Panel 3B character-phase guesser (`0/28` cold solves).

### 2.6 Panel 5 — Core Lean 4 Formalization
- `lean/WeilDeligneBombieriExpSumEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 150` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s`).

## 3. Invalidating & Censoring Conditions
- Any Panel 1 failure to recover `c` (`< 24/24`) or off-peak error `>= 1e-9` invalidates the character-sum engine.
- Any Panel 2 Weil violation (`|K| > 2*sqrt(p)`) or Parseval relative error `>= 1e-11` invalidates Panel 2.
- Any Panel 3A Bombieri–Weil violation (`|S_x| > 3*sqrt(p)` or `|S_y|, |S_{xy}| > 4*sqrt(p)`), `|Im(S_y)| >= 1e-11`, or `S_x` Parseval error `>= 1e-11` invalidates Panel 3A.
- Any Panel 4 Pollard $\rho$ solve failing `[k_rec]G == Q` (`< 112/112`) invalidates Panel 4.
- Any `sorry`, custom `axiom`, `native_decide`, or non-standard axiom in Lean 4 invalidates Panel 5.
- Any command exceeding wall timeout is recorded censored and never silently dropped.
