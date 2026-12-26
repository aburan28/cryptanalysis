# Protocol: Hard-Core Bit Equivalences for Prime-Field `E(F_p)` ECDLP — Live Noisy-Oracle `LSB(k)` Halving, Noisy `MSB(k)` Binary-Search, Goldreich–Levin Walsh–Hadamard List-Decoding, & Cold Coordinate-Only Exhaustion (`PRIME-HARDCORE-BIT-GOLDREICH-LEVIN-REDUCTION-20261225`)

- **Study ID:** `PRIME-HARDCORE-BIT-GOLDREICH-LEVIN-REDUCTION-20261225`
- **Expspec ID:** `EXP-PHGL-001`
- **Branch:** `research/prime-hardcore-bit-goldreich-levin-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release < 2 s`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 80` constructive public theorems, `0 sorry`, standard axioms only, `lake build < 15 s`), public synthetic prime-order curves only.

## 1. Core Scientific Question

Every non-trivial single-bit predicate of the prime-order elliptic-curve discrete logarithm — specifically `LSB(k) = k mod 2`, `MSB(k) = [2k >= N]`, and the universal Goldreich–Levin inner-product bit `<k, r> mod 2` — is **computationally equivalent** to solving full `E(F_p)` ECDLP. Any predictor achieving non-negligible advantage $\varepsilon > 0$ (`accuracy = 1/2 + eps`) over random guessing in time $T_{\text{pred}}$ immediately amplifies via exact group-law reductions (`LSB` odd-$N$ halving with random shift amplification, `MSB` dyadic doubling/interval-bisection reduction, or Goldreich–Levin `2^m`-point Fast Walsh–Hadamard Transform list decoding) into a full `[k_rec]G == Q` discrete-log solver running in polylogarithmic overhead $O(T_{\text{pred}} \cdot \operatorname{poly}(b, 1/\varepsilon))$ — exponentially beating the generic $\Omega(\sqrt{N})$ Pollard $\rho$ barrier. By contraposition, if cold `E(F_p)` ECDLP is hard ($\Omega(\sqrt{N})$), then NO fast coordinate-only predictor can achieve exploitable single-bit bias on `LSB(k)`, `MSB(k)`, or `<k, r> mod 2`.

We test and formally certify four rigorous pillars:

- **Q1 (Panel 1 — Live Positive Control A: Exact Noisy-Oracle `LSB(k)` Halving & Noisy `MSB(k)` Binary-Search Reductions, `24` Curves `12b..22b`):** Across `24` prime-order `E(F_p)` curves (`12b..22b`) and controlled oracle error rates $p_{\text{err}} \in \{0.0, 0.15, 0.25, 0.30\}$ ($\varepsilon \in \{0.50, 0.35, 0.25, 0.20\}$, accuracy `100%, 85%, 75%, 70%`), do BOTH `lsb_halving_reduction` (exact `[(N+1)/2]` odd-$N$ halving + wrap-free random-shift `P_j + [r]G` sequential majority voting) and `msb_binary_search_reduction` (exact `[2^j]Q - [shift]G` dyadic interval bisection + sequential majority voting) recover **`100.0%`** exact `[k_rec]G == Q` keys with polylogarithmic scaling (`alpha_red < 0.12 << 0.50 = alpha_rho`), beating matched cold `W = 16` `<-1>`-quotient Pollard $\rho$ by **`>= 5x..100x`** at `20b..22b` even at `75%` noisy oracle accuracy `[pcc:unverified]`?
- **Q2 (Panel 2 — Live Positive Control B: Live Goldreich–Levin `1989` Fast Walsh–Hadamard List Decoding from Noisy `<k, r> mod 2`, `24` Curves `12b..22b`):** Across the same `24` prime-order curves (`12b..22b`) and noisy `<k, r> mod 2` oracles with $\varepsilon \in \{0.20, 0.25, 0.35\}$ (`70%..85%` accuracy), does a genuine zero-dep `m = 8` (`2^m = 256`-point) Fast Walsh–Hadamard Transform (`FWHT`) Goldreich–Levin list decoder recover **`100.0%`** exact `[k_rec]G == Q` keys via correlation peaks with polylogarithmic `O(b * 2^m)` scaling (`alpha_GL < 0.15 << 0.50 = alpha_rho`) `[pcc:unverified]`?
- **Q3 (Panel 3 — Core Cold Prime-Field `E(F_p)` Audit: Exhaustive `12 x 3 = 36` Coordinate-Only Single-Bit Bias Audit & Live `64`-Target Reduction Plug-In Null, `32` Curves `12b..20b`, `38,400` Targets):** Across `32` cold prime-order curves (`12b..20b`, `1,200` cold targets/curve = `38,400` targets total) and `12` algebraic/statistical coordinate-only predictors evaluated against ALL THREE hard-core bits (`LSB(k)`, `MSB(k)`, `<k, r> mod 2`), do all `36` cells confirm exact null indistinguishability (`AUC in [0.49, 0.51]`, Miller–Madow bias-corrected `MI_bc <= 0.0002` bits, `max |Z|` within Bonferroni null), AND does plugging the single highest-scoring coordinate predictor for each hard-core bit directly into our live `lsb_halving_reduction`, `msb_binary_search_reduction`, and `goldreich_levin_fwht` solvers across `64` cold targets produce **`0 / 64` (`0.0%`)** recoveries vs **`64 / 64` (`100.0%`)** for a genuine $\varepsilon = 0.20$ oracle (while matched `W = 16` `<-1>`-rho solves `64 / 64` at `alpha ~ 0.50`) `[pcc:unverified]`?
- **Q4 (Core Lean 4 `v4.34.1` Formalization):** Can odd-$N$ modular halving & exact bit-by-bit `LSB` reconstruction, exact `MSB` interval-bisection & dyadic doubling recovery, exact Goldreich–Levin Walsh–Hadamard orthogonality + Parseval + list-size bound, exact Chebyshev majority-vote variance bound, and the contrapositive hard-core reduction theorem (`T_pred * C(b, eps) < T_DLP -> bias < eps`) be proved constructively in zero-dep core Lean 4 (`v4.34.1`, `>= 80` constructive public theorems, `0 sorry`, standard axioms only, `< 15 s` clean build) `[pcc:unverified]`?

## 2. Panel 1: Live Positive Control A — Exact Noisy-Oracle `LSB(k)` Halving & Noisy `MSB(k)` Binary-Search Reductions (`12b..22b`)

### 2.1 Prime-Order Curve Corpus (`24` Curves `12b..22b`)
Generated deterministically from `SEEDS.json` (`panel1_curve_gen`) at bit-sizes `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 21, 22, 22, 22, 22]`. Every short-Weierstrass curve $E: y^2 = x^3 + A x + B \pmod p$ satisfies:
- $p$ prime (`p >= 2^{b-1}`), non-singular discriminant $4A^3 + 27B^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$,
- Exact odd prime order $N = \#E(\mathbb{F}_p) \ne p$ certified by Hasse-interval BSGS + deterministic Miller–Rabin primality + generator verification $[N]G = \mathcal{O}$ with $G \ne \mathcal{O}$.

### 2.2 Sealed Noisy Oracle & Exact Reduction Solvers (`4` Targets/Curve/Noise = `384` `LSB` + `384` `MSB` + `96` Matched `W = 16` Rho)
- **Sealed Oracle Interface:** The solver receives ONLY a black-box query handle returning a single `bool` bit per EC point query `Q'`, flipped independently with probability $p_{\text{err}} \in \{0.0, 0.15, 0.25, 0.30\}$ ($\varepsilon = 0.5 - p_{\text{err}} \in \{0.50, 0.35, 0.25, 0.20\}$). The solver never reads $k$ and verifies every candidate via `[k_rec]G == Q`.
- **`lsb_halving_reduction`:**
  - Uses exact odd-$N$ halving `inv2 = (N + 1) / 2` so `2 * inv2 == 1 mod N`.
  - For bit `0`: queries the oracle on `Q` to choose the primary parity hypothesis `b_0 in {0, 1}` (falling back to `1 - b_0` if `[k_rec]G != Q`).
  - For every bit `j = 1, ..., b - 1`: the halved state $P_j = [k_j]G$ satisfies $0 \le k_j < N / 2^j \le N / 2$ identically. Sampling random shift $r_0 \in [0, \lfloor N / 2 \rfloor - \text{cap})$ and stepping $R_t = P_j + [r_0 + t]G$ by `+ G` (`1` EC add/vote) guarantees $k_j + r_0 + t < N$ with **zero modular wrap-around**, so $\operatorname{LSB}((k_j + r_0 + t) \bmod N) = \operatorname{LSB}(k_j) \oplus \operatorname{LSB}(r_0 + t)$ identically.
  - Applies exact Sequential Probability Ratio Test (SPRT) majority voting (`|#1 - #0| >= T(b, eps)`, with `T = 1` at `p_err = 0.0`, growing as $O(\log b / \varepsilon^2)$) to extract `b_j`, updates `P_{j+1} = [inv2](P_j - [b_j]G)`, and checks `[k_rec]G == Q` (retrying with bumped threshold if a rare tail event occurs, honestly charging all queries and EC ops).
- **`msb_binary_search_reduction`:**
  - Maintains exact dyadic bisection state `P_j = [2^j]Q` (`1` EC doubling/bit) and exact interval `[lo, hi)` representing `a * N <= 2^j * k < (a + 1) * N` (equivalently `Q' = [2^j]Q - [shift]G` with `shift = 0` for direct dyadic doubling, or random shifts `r_t` in the deterministic plug-in circular matched filter).
  - Applies SPRT majority voting on the noisy `MSB(k') = [2 k' >= N]` oracle at each bit `j = 0, ..., b - 1`, narrows the interval by `2x` per step, recovers the unique integer `k_rec = (a * N + 2^b - 1) / 2^b` once `2^b > N`, and verifies `[k_rec]G == Q`.
- **Matched Cold `W = 16` `<-1>`-Quotient Pollard $\rho$ Baseline (`96` Verified Solves `[pcc:unverified]`):**
  - Runs canonical negation-quotient $W = 16$ adding walk (`4` targets/curve across all `24` curves `12b..22b`) with exact step counting and `[k_rec]G == Q` verification.
  - Compares OLS log-log scaling exponents $\alpha_{\text{LSB}}, \alpha_{\text{MSB}}$ against $\alpha_{\rho} \approx 0.50$ and live speedup factors at `20b..22b` across all four noise regimes `[pcc:unverified]`.

## 3. Panel 2: Live Positive Control B — Goldreich–Levin (`1989`) Fast Walsh–Hadamard List Decoding (`12b..22b`)

Across the same `24` prime-order curves (`12b..22b`), `4` targets per curve, and `3` noisy `<k, r> mod 2` oracle accuracy levels $\varepsilon \in \{0.35, 0.25, 0.20\}$ (`85%, 75%, 70%` accuracy; `288` total solves):
- Sample `m = 8` uniformly random `b`-bit basis vectors $r_1, \dots, r_8 \in \{0, 1\}^b$ and generate all $2^m = 256$ XOR linear combinations $R(u) = \bigoplus_{t : u_t = 1} r_t$.
- For each secret bit $i \in \{0, \dots, b - 1\}$:
  - Query the sealed noisy inner-product oracle $O_{\text{GL}}(R(u) \oplus e_i)$ for all $u \in \{0, \dots, 255\}$, mapping bits $\{0, 1\} \mapsto \{+1, -1\}$.
  - Run an exact in-place zero-dep `256`-point Fast Walsh–Hadamard Transform (`FWHT`) to compute $W_i(v) = \sum_{u=0}^{255} s_i(u) (-1)^{\langle v, u \rangle}$ for all $v \in \{0, \dots, 255\}$.
- Score every signature hypothesis $v \in \{0, \dots, 255\}$ by total spectral energy $\operatorname{Score}(v) = \sum_{i=0}^{b-1} W_i(v)^2$, decode candidate key bits $k_{\text{cand}}(v)_i = \mathbf{1}[W_i(v) < 0]$, test top candidates in descending score order until `[k_cand]G == Q` verifies (recording exact candidate rank, peak SNR, total queries $b \cdot 2^m$, and OLS scaling exponent $\alpha_{\text{GL}}$ vs $\alpha_{\rho}$).

## 4. Panel 3: Core Cold Prime-Field `E(F_p)` Audit — `12 x 3 = 36` Single-Bit Bias Matrix & Live `64`-Target Reduction Plug-In Null

### 4.1 Curve Corpus (`32` Cold Prime-Order Curves `12b..20b`, `38,400` Targets)
Generated deterministically from `SEEDS.json` (`panel3_curve_gen`) at bit-sizes `[12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 18, 18, 18, 18, 19, 19, 19, 19, 20, 20, 20, 20]`.
On each curve, draw `1,200` uniformly random cold targets `k in [1, N-1]` (`38,400` targets total, exceeding `32,000+`) and a fixed non-zero `b`-bit Goldreich–Levin mask `r_curve`. Compute `Q = [k]G` and the three true hard-core bits:
1. `LSB(k) = k & 1`,
2. `MSB(k) = [2*k >= N]`,
3. `GL(k, r_curve) = popcount(k & r_curve) & 1`.

### 4.2 `12` Coordinate-Only Predictors (`36` Matrix Cells)
For every target `Q = (x, y)`, evaluate `12` purely coordinate-based predictors (zero knowledge of `k`):
1. `x_mod_2`: `x(Q) & 1`
2. `y_mod_2`: `y(Q) & 1`
3. `legendre_x`: `(x(Q) / p) == +1`
4. `legendre_x2_plus_A`: `((x(Q)^2 + A) / p) == +1`
5. `x_lt_half_p`: `2 * x(Q) < p`
6. `x_2Q_lt_half_p`: `2 * x([2]Q) < p`
7. `x_Q_plus_G_lt_half_p`: `2 * x(Q + G) < p` (`0` if `Q + G == O`)
8. `popcount_x_mod_2`: `popcount(x(Q)) & 1`
9. `popcount_y_mod_2`: `popcount(y(Q)) & 1`
10. `x_mod_3_eq_0`: `x(Q) % 3 == 0`
11. `s3_G_2G_Q_mod_2`: `S_3(x(G), x([2]G), x(Q)) mod 2` (with $S_3$ evaluated in $\mathbb{F}_p$)
12. `legendre_x_minus_xG`: `((x(Q) - x(G)) / p) == +1`

For all `12 x 3 = 36` cells, compute exact empirical accuracy `acc`, bias `|acc - 0.5|`, `2x2` correlation/binomial `Z`-score (`Z_acc` and `Z_phi`), exact tie-aware Mann–Whitney `AUC`, and Miller–Madow bias-corrected mutual information `MI_bc = max(0, MI_raw - 1 / (2 * M * ln 2))` in bits. Compare `max |Z|` against the two-sided Bonferroni `alpha = 0.05` critical value across `36` tests ($Z_{\text{Bonf}} = 3.197$).

### 4.3 Live Contrapositive Reduction Plug-In Test (`64` Cold Targets)
Select the single highest-`|Z|` coordinate predictor for each hard-core bit (`best_lsb_pred`, `best_msb_pred`, `best_gl_pred`) from the `38,400`-target audit and plug them directly into our live `lsb_halving_reduction`, `msb_binary_search_reduction` (with circular shift amplification so deterministic coordinate queries see fresh points), and `goldreich_levin_fwht` (`O(r) = P_best(Q + [r mod N]G)`) across `64` cold targets (`2` per curve across all `32` curves). On the exact same `64` targets, run genuine $\varepsilon = 0.20$ noisy oracles for all three reductions AND matched cold `W = 16` `<-1>`-quotient Pollard $\rho$.

## 5. Zero-Dependency Core Lean 4 Formalization

- File: `lean/HardcoreBitGoldreichLevin.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 80` constructive public theorems, `0 sorry`, `0` custom axioms, `0 native_decide`.

## 6. Invalidating & Censoring Conditions
- Any Panel 1 `LSB`/`MSB` or `W = 16` rho recovery failing `[k_rec]G == Q` invalidates Panel 1.
- Any Panel 2 Goldreich–Levin recovery failing `[k_rec]G == Q` invalidates Panel 2.
- Any Panel 3 `eps = 0.20` control or matched `W = 16` rho solve failing `[k_rec]G == Q`, or any coordinate predictor showing reproducible Bonferroni-significant bias that succeeds in live reduction plug-in, falsifies the null hypothesis and must be reported transparently.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates the Lean 4 formalization.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
