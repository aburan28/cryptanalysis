# Protocol: Prime-Field `E(F_p)` Geometric Secant-Line Sieving — The `O(1)`-RAM Vieta Square-Root Slope Sieve (`m = 2, 3`) & Exact Last-Coefficient Wraparound Barrier (`PRIME-VIETA-SLOPE-LINE-SIEVE-20261225`)

- **Study ID:** `PRIME-VIETA-SLOPE-LINE-SIEVE-20261225`
- **Expspec ID:** `EXP-PVSL-001`
- **Branch:** `research/prime-vieta-slope-line-sieve-20261225`
- **Base Commit:** `e02d4cd259`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`), public synthetic prime-order curves and synthetic safe primes only.

## 1. Research Questions

Every non-vertical secant line $y = m x + b$ intersecting a short-Weierstrass curve $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ ($p > 3$) in three affine points $P_1 + P_2 + P_3 = \mathcal{O}$ induces the monic cubic
$$C(x) = x^3 - m^2 x^2 + (A - 2 m b) x + (B - b^2) = (x - x_1)(x - x_2)(x - x_3) \pmod p,$$
yielding exact Vieta identities $e_1 = x_1 + x_2 + x_3 \equiv m^2 \pmod p$, $e_2 = x_1 x_2 + x_1 x_3 + x_2 x_3 \equiv A - 2 m b \pmod p$, and $e_3 = x_1 x_2 x_3 \equiv b^2 - B \pmod p$. For a small-$x$ factor base $\mathcal{B} = \{P = (x, y) \in E(\mathbb{F}_p) : 0 \le x < L\}$, inverting the first $m - 1$ Vieta bounds yields a genuine $O(1)$-RAM geometric line sieve:
- At $m = 2$ ($P_1 + P_2 + Q = \mathcal{O}$ with $b = y_Q - m x_Q$): $s = x_1 + x_2 \in [0, 2L - 2]$, $m = \pm \sqrt{s + x_Q} \bmod p$, cutting naive slope scanning by $p / (2L)$.
- At $m = 3$ ($P_1 + P_2 + P_3 = \mathcal{O}$): $s \in [1, 3L - 3]$ ($m = \pm \sqrt{s} \bmod p$) and $e_2 \in [0, 3(L - 1)^2]$ ($b = (A - e_2)/(2m) \bmod p$), cutting naive $(m, b)$ line scanning by $p^2 / (9 L^3)$.

We test rigorously whether this geometric line sieve — or direct small-$(m, b)$ box sieving — can break $\Omega(\sqrt{N})$ on prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Controls — Vieta Completeness/Compression & Live $\mathbb{F}_p^*$ 2D Line Sieving):** Does our $O(1)$-RAM Vieta slope sieve recover `100.0%` of all genuine $\mathcal{B}^2$ relations (`24` curves `10..16b`, `480` targets) and `100.0%` of all genuine $\mathcal{B}^3$ collinear triples (`12` curves `10..12b`) against exhaustive ground truth while compressing naive line scanning by $p/(2L)$ and $p^2/(9L^3)$, AND does live 2D line sieving (`a + b m`, `|a| <= A, 1 <= b <= B`, `m = floor(sqrt(p))`) in $\mathbb{F}_p^*$ (`10` safe primes `24..32b`) achieve genuine sub-rho smoothness (`L(1/2)`) with `100%` verified `g^{k_rec} == h mod p` solves beating matched Pollard $\rho$ `[pcc:unverified]`?
- **Q2 (Last-Coefficient Wraparound & Hit-Rate Conservation on Prime-Order `E(F_p)`):** Across `24` prime-order curves (`12..18b`), do the remaining uninverted Vieta coefficients—$e_2(m) = (x_Q^2 + m^2 x_Q + A - 2 m y_Q) \bmod p$ for $m = 2$ (`>= 200,000` slopes) and $e_3(m, b) = (b^2 - B) \bmod p$ for $m = 3$ (`>= 200,000` Vieta-filtered lines)—wrap completely uniformly modulo $p$ (chi-squared and KS `p > 0.05`), conserving exact hit probabilities $L^2/p$ (box) / $\approx |\mathcal{B}|^2/(2p)$ (relations, $\Omega(p/L)$ ops/rel) at $m = 2$ and $\Theta(1/p)$ ($\Omega(p)$ candidates/rel) at $m = 3$, and does direct small-$(m, b)$ box sieving yield zero enrichment over random lines (`|Z| < 2.0`) `[pcc:unverified]`?
- **Q3 (Matched Cold ECDLP Shootout, `12..18b`):** Across `16` prime-order curves (`64/64` verified `[k_rec]G == Q`), does `vieta_slope_sieve_m2_ic` ($O(1)$-RAM relation finder + sparse signed-graph linear algebra) scale at OLS `ops30` exponent $\hat{\alpha} \in [0.75, 1.15]$ and lose strictly on `16/16` curves to BOTH `mitm_hash_m2_ic` ($O(L)$-RAM hash-table `m = 2` IC) and matched $W = 16$ negation-map `pollard_rho_w16` `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):** Can we constructively prove (`>= 55` theorems, `0 sorry`, standard axioms only, zero external deps under `leanprover/lean4:v4.34.1`) the exact secant-line cubic Vieta identities, $m = 2, 3$ Vieta completeness and no-wraparound bounds, $\mathbb{F}_p^*$ 2D line-sieve identity, and exact last-coefficient conservation barriers $W_{m=2}(L) \ge 2 c N \gg \sqrt{N}$ (independent of $L$) and $W_{m=3}(L) \ge 6 c_{\text{box}} L N \gg \sqrt{N}$ `[pcc:unverified]`?

## 2. Panel 1: Positive Controls

### 2.1 Control 1A — Exact Vieta Slope-Sieve Completeness & Compression (`24` Curves, `10..16b`)
Deterministically sampled from `SEEDS.json` (`panel1a_curve_gen`) across bit-lengths:
`[10, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15, 16, 16, 16]`.
Every curve $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ has exact prime order $N = \#E(\mathbb{F}_p) > 3$, non-singular discriminant $4A^3 + 27 B^2 \not\equiv 0 \pmod p$, and generic $A, B \in [1, p-1]$ ($j \notin \{0, 1728\}$).
- **`m = 2` Completeness (`24` curves $\times$ `20` random targets $Q$ = `480` targets):**
  Set $L_2 = \lfloor 0.8 \sqrt{p} \rfloor$ so $(L_2 - 1)^2 < p$ and $2 L_2 - 2 < p$. Exhaustively compute all unordered pairs $\{P_1, P_2\} \subset \mathcal{B}$ ($P_1 \ne -P_2$, including $P_1 = P_2$) satisfying $P_1 + P_2 + Q = \mathcal{O}$. Compare exact set equality against the $O(1)$-RAM Vieta slope sieve iterating only $s \in [0, 2 L_2 - 2]$, $m = \pm \sqrt{s + x_Q} \bmod p$, $e_2(m) = (x_Q^2 + m^2 x_Q + A - 2 m y_Q) \bmod p$. Record exact recall (`100.0%` required), false positives (`0` required), and slope compression ratio $p / (2 L_2 - 1)$.
- **`m = 3` Completeness (`12` curves in `10..12b`):**
  Set $L_3 = \min(24, \lfloor 0.95 \sqrt{(p - 1)/3} \rfloor)$ so $3(L_3 - 1)^2 < p$ and $3 L_3 - 3 < p$. Exhaustively compute all unordered collinear triples $\{P_1, P_2, P_3\} \subset \mathcal{B}$ with $P_1 + P_2 + P_3 = \mathcal{O}$. Compare exact set equality against the $O(1)$-RAM Vieta line sieve iterating only $s \in [1, 3 L_3 - 3]$ ($m = \pm \sqrt{s} \bmod p$) and $e_2 \in [0, 3(L_3 - 1)^2]$ ($b = (A - e_2)/(2m) \bmod p$). Record exact recall (`100.0%` required), false positives (`0` required), and line-space compression ratio $p^2 / (9 L_3^3)$ (and exact `p^2 / tested_lines`).

### 2.2 Control 1B — Live 2D Line Sieving in $\mathbb{F}_p^*$ (`10` Safe Primes, `24..32b`)
Deterministically sampled from `SEEDS.json` (`panel1b_safe_prime_gen`) across bit-lengths:
`[24, 24, 26, 26, 28, 28, 30, 30, 32, 32]`.
Each safe prime $p = 2 q + 1$ ($q$ prime, $p > 5$) uses generator $g = 4 = 2^2$ of the prime-order-$q$ subgroup $\langle g \rangle \subset \mathbb{F}_p^*$ and random target $h = g^{k_{\text{secret}}} \bmod p$.
- **`line_sieve_2d_fp_star`:** Set $m = \lfloor \sqrt{p} \rfloor$, $r = p - m^2 \in (0, 2\sqrt{p})$, and prime factor base $\mathcal{F} = \{\ell \le F\}$. Sieve 2D lines $b = 1, \dots, B$, $|a| \le A$ using exact arithmetic-progression log-sieving for $(a + b m)$, $(b m - a)$, and $a^2 + b^2(p - m^2)$ (all $O(\sqrt{p})$ without mod-$p$ wraparound!), leveraging the exact congruence $(a + b m)(b m - a) \equiv -(a^2 + b^2(p - m^2)) \pmod p$. Solve the exact linear system over $\mathbb{F}_q$ (with $L(2) = (q+1)/2$), verify every factor-base discrete log $\ell^2 \equiv g^{2 L(\ell)} \pmod p$, descend target $h \cdot g^t \bmod p$ via Euclidean rational reconstruction $u \equiv v \cdot (h g^t) \pmod p$ ($|u|, |v| \le \sqrt{p}$), and verify $g^{k_{\text{rec}}} \equiv h \pmod p$.
- **`pollard_rho_fp_star`:** Matched $W = 16$ Teske-walk Pollard $\rho$ in $\langle g \rangle \subset \mathbb{F}_p^*$ on identical $(p, g, h)$ targets, verifying $g^{k_{\text{rec}}} \equiv h \pmod p$.
- Compare exact `ops`, wall time, and OLS log-log scaling slopes across `24..32b`.

## 3. Panel 2: Prime-Order `E(F_p)` Last-Coefficient Wraparound & Exact Hit-Rate Conservation (`24` Curves, `12..18b`)

Corpus: `24` synthetic prime-order curves from `SEEDS.json` (`panel2_curve_gen`) across bit-lengths:
`[12, 12, 12, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 18, 18, 18]`.
- **2A (`m = 2` Wraparound & Hit-Rate Conservation):** $L_2 = \lfloor 0.7 \sqrt{p} \rfloor$, `50` random targets $Q$ per curve (`1,200` targets, `>= 200,000` Vieta-filtered slopes). Measure:
  - Uniformity of $e_2(m) / p \in [0, 1)$ via `32`-bin chi-squared ($\chi^2_{31}$, exact `p`-value) and exact Kolmogorov–Smirnov $D_{\text{KS}}$ (`p`-value).
  - Box probability $\Pr[e_2(m) < L_2^2]$ vs $L_2^2 / p$ (ratio and Binomial $Z$-score).
  - Genuine $\mathcal{B}^2$ relation yield vs $\sum L_2(L_2+1)/(2p)$ (and $|\mathcal{B}|^2/(2p)$) and exact `sqrt` ops per relation ($\Omega(p / L_2)$).
- **2B (`m = 3` Wraparound & `Omega(p)` Work-Per-Relation):** $L_3 = \min(18, \lfloor 0.85 p^{1/3} \rfloor)$ (so $(L_3 - 1)^3 < p$ and $3(L_3 - 1)^2 \ll p$), full Vieta box $s \in [1, 3L_3 - 3], e_2 \in [0, 3(L_3-1)^2]$ (`>= 200,000` independent $(s, e_2)$ pairs / `>= 400,000` signed $(m, b)$ lines). Measure:
  - Uniformity of independent $e_3(s, e_2) / p \in [0, 1)$ via `32`-bin chi-squared and exact KS (`p`-values).
  - Box probability $\Pr[e_3 < L_3^3]$ vs $L_3^3 / p$ (ratio and Binomial $Z$-score).
  - Genuine $\mathcal{B}^3$ relation count vs exact theoretical expectation $\sum \binom{L_3 + 2}{3} / p$, confirming $\Theta(1/p)$ hit probability per candidate line (`Omega(p)` candidates per relation).
- **2C (Direct Small-`(m, b)` Box Sieving without Vieta Inversion):** Across all `24` curves, test `small_mb_box` ($1 \le m \le 12$, $|b| \le 120$, `69,408` lines) against matched `random_line_null` (`69,408` random $(m, b)$ lines): verify $m^2 \le 144 < p$ is strictly small while $e_2 = (A - 2mb) \bmod p$ and $e_3 = (b^2 - B) \bmod p$ wrap modulo $p$, yielding zero enrichment of small-$x$ splitting over random lines (`|Z| < 2.0`).

## 4. Panel 3: Matched Cold ECDLP Shootout (`12..18b`, `16` Curves, `64/64` Verified)

Corpus: `16` synthetic prime-order curves from `SEEDS.json` (`panel3_curve_gen`) across bit-lengths:
`[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18]`.
Shared field-cost model: `fmul` (exact $\mathbb{F}_p$ multiplications/squarings), `finv` (exact $\mathbb{F}_p$ inversions), `ops30 = fmul + 30 * finv`, `wall_ms`, and `peak_bytes`.
Three scalar-blind end-to-end solvers on identical $(E, G, Q)$ instances (`16` primary targets for all three + `16` secondary targets for `pollard_rho_w16` = **`64/64`** verified `[k_rec]G == Q`):
1. **`vieta_slope_sieve_m2_ic`:** $L = \lfloor 0.8 \sqrt{p} \rfloor$, $O(1)$-RAM Vieta slope sieve ($s \in [0, 2L-2]$, $m = \pm \sqrt{s + x(T_t)}$) on random targets $T_t = a_t G + b_t Q$ feeding an exact signed-graph DSU sparse linear solver over $\mathbb{F}_N$ until a cycle recovers $k_{\text{rec}}$.
2. **`mitm_hash_m2_ic`:** Identical $L = \lfloor 0.8 \sqrt{p} \rfloor$, identical target stream $T_t = a_t G + b_t Q$, and identical signed-graph DSU sparse linear solver, replacing the Vieta slope sieve with an $O(L)$-RAM factor-base table and Montgomery-batched affine additions $T_t \pm P_i$.
3. **`pollard_rho_w16`:** Matched $W = 16$ negation-map Montgomery-batched Pollard $\rho$ (`32` verified solves, `2` targets/curve, $O(1)$ RAM).

Fit OLS $\log_2(\text{metric}) = \hat{\alpha} \log_2(N) + \hat{\beta}$ with exact `95%` confidence intervals (`df = 14`, $t_{0.975, 14} = 2.1448$).

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization

- File: `lean/VietaSlopeLineSieve.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `lake build < 15 s`, `>= 55` theorems, `0 sorry`, standard axioms only).
- Formalizes constructively: secant-line cubic Vieta identities, negation symmetry, $m = 2$ quadratic factorization & $m = 3$ intercept inversion, $m = 2, 3$ Vieta completeness and no-wraparound bounds, $\mathbb{F}_p^*$ 2D line-sieve identity, and exact last-coefficient conservation barriers $W_{m=2}(L) \ge 2 c N \gg \sqrt{N}$ and $W_{m=3}(L) \ge 6 c_{\text{box}} L N \gg \sqrt{N}$.

## 6. Invalidating & Censoring Conditions
- Any Panel 1A false negative or false positive vs exhaustive $\mathcal{B}^2$ or $\mathcal{B}^3$ ground truth invalidates Panel 1A.
- Any Panel 1B failed discrete-log verification $g^{k_{\text{rec}}} \not\equiv h \pmod p$ invalidates Panel 1B.
- Any Panel 2 or Panel 3 relation failing $P_1 + P_2 + Q = \mathcal{O}$ / $P_1 + P_2 + P_3 = \mathcal{O}$ or any Panel 3 solve failing $[k_{\text{rec}}]G = Q$ invalidates the panel.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
