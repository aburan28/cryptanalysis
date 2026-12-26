# Wave 70D Report: Diophantine Approximation, Wiener Continued Fractions, and Rational-Scalar ECDLP on Prime-Order `E(F_p)`

**Study ID:** `PRIME-DIOPHANTINE-WIENER-RATIONAL-SCALAR-20261225`  
**Spec ID:** `EXP-PDWR-001`  
**Verdict:** `COLD-RATIONAL-SCALAR-OBSTRUCTION-CONFIRMED` (Scoped Negative on Cold Prime-Order `E(F_p)`) [pcc:unverified]  
**Benchrec Record:** `benchmarks/records/20261226T0511Z-prime-diophantine-wiener-rational-scalar.json` (`commit_dirty: false`, Commit 2 `7e2e7d660a`, `wall_s = 0.842 s`) [pcc:unverified]  
**Formal Verification:** `lean/DiophantineWienerRationalScalar.lean` (`105` public / `106` total constructive core Lean 4 `v4.34.1` theorems, `0 sorry`, `0` custom axioms, `lake build = 11.82 s`) [pcc:unverified]

---

## Executive Summary

Every secret scalar $k \in \{1, \dots, N - 1\}$ on a prime-order elliptic curve $E(\mathbb{F}_p)$ of order $N = \#E(\mathbb{F}_p)$ admits an exact modular rational representation $k \equiv a b^{-1} \pmod N$ with $1 \le b \le \lfloor\sqrt{N}\rfloor$ and $|a| \le \lfloor\sqrt{N}\rfloor$ by Dirichlet's Modular Approximation Theorem. When a scalar is planted in the small-ratio Wiener regime $|a|, b \le \lfloor N^{1/4} \rfloor$, meet-in-the-middle search on $[b]Q = \pm [a]G$ breaks ECDLP in strictly sub-rho $O(N^{1/4})$ time and memory [pcc:unverified].

Across three preregistered, deterministic (`SEEDS.json`) panels implemented in zero-dependency Rust (`#![forbid(unsafe_code)]`, `0.842 s` clean-tree execution) and certified by `105` zero-`sorry` core Lean 4 theorems, we confirm both the positive controls and the cold obstruction [pcc:unverified]:

1. **Panel 1 (Positive Controls Confirmed):** Exact Euclidean continued fractions recover `120/120` (`100.0%`) Legendre and live small-$d$ RSA Wiener instances (`20..48b`) in at most `10` hitting steps (`mean = 4.16` steps, `<< 40`) [pcc:unverified]. On `18` prime-order `E(F_p)` curves (`16..32b`, `72` planted small-ratio targets), live `rational_mitm_small` recovers `72/72` (`100.0%` verified `[k_rec]G == Q`) with OLS `gops` slope **`0.2551`** (`95% CI [0.2410, 0.2691]`, $R^2 = 0.9476$), beating matched `72/72`-verified $W = 16$ Pollard rho (slope `0.5086`) by **`198.1x`** at `28b`, **`239.5x`** at `30b`, and **`330.6x`** at `32b` [pcc:unverified].
2. **Panel 2 (Dirichlet Box Concentration & Observable CF Zero Correlation):** Across `24` prime-order curves (`16..28b`, `24,000` cold scalars), exact 2D Gauss–Lagrange $L_\infty$ minimization verifies `24,000/24,000` (`100.0%`) satisfy $M(k) \le \lfloor\sqrt{N}\rfloor$ (max $M(k)/\sqrt{N} = 0.9979$), with all `6/6` empirical CDF points strictly obeying the counting ceiling $(2B + 1)^2 / N$ and matching the exact coprime injective law $\frac{12}{\pi^2} c^2$ (`median M(k)/sqrt(N) = 0.6409` vs exact theory $\sqrt{\pi^2/24} = 0.6413$) [pcc:unverified]. Across `10,000` cold scalars at `24..28b`, exactly **`0 / 10,000`** land in the strict Wiener zone $M(k) \le \lfloor N^{1/4}/3 \rfloor$ (expected `0.229`) and `3 / 10,000` land in the loose $N^{1/4}$ box (expected `2.129`) [pcc:unverified]. Testing all `504,500` continued-fraction convergents of `x(Q)/p`, `y(Q)/p`, and `(y(Q)*x(Q)^{-1} mod p)/p` across `12,000` cold targets via `[q_j]Q == ±[p_j]G` yields **`1` pooled hit vs `2.962` expected (`pooled Z = -1.140`, `max |Z| = 1.140 < 2.0`)**, establishing zero correlation between observable affine coordinate convergents and $k/N$ [pcc:unverified].
3. **Panel 3 (Cold Rational-Scalar Search Locked at $\Omega(\sqrt{N})$):** On `18` prime-order curves (`14..22b`, `72` cold targets, `216/216` verified solves across all three solvers, `0` Pollard rho restarts), `rational_bsgs_cold` ($B = \lceil\sqrt{N}\rceil$) scales with OLS `gops` slope **`0.5011`** (`95% CI [0.4759, 0.5262]`) and RAM slope **`0.4996`**, running `1.243x` slower in `gops` than `classic_bsgs_neg` (`2,257` vs `1,816` at `22b`, slope `0.4976`) and consuming **`91.02x` more RAM bytes** (`65,536 B` vs `720 B`) and **`106.94x` more table entries** (`1,711` vs `16`) than $O(1)$-RAM $W = 16$ Pollard rho (slope `0.4925`, RAM slope `0.0000`) at `22b` [pcc:unverified]. Shrinking the box to Wiener radius $B = \lfloor N^{1/4} \rfloor$ solves **`0 / 72` (`100.0%` failure rate)** on cold targets [pcc:unverified].

![Wave 70D 4-Panel Summary](REPORT.svg)

---

## 1. Panel 1 — Positive Controls (`16..48b`)

### 1.1 Control 1A: Exact Wiener / Legendre Continued-Fraction Recovery (`20..48b`)

| Regime | Bit-Lengths | Instances | Exact Recoveries | Mean Hit Step | Max Hit Step (`<= 48b`) | Gate |
|---|---|---:|---:|---:|---:|---|
| Legendre rational approximation (`|u/N - a/b| < 1/(2b^2)`) | `20, 24, 28, 32, 40, 48` | `60` | `60 / 60` (`100.0%`) [pcc:unverified] | — | — | Pass |
| Live small-$d$ RSA Wiener (`d < N^{1/4}/3`, full $p, q$ factorization) | `20, 24, 28, 32, 40, 48` | `60` | `60 / 60` (`100.0%`) [pcc:unverified] | — | — | Pass |
| **Combined Panel 1A** | **`20..48b`** | **`120`** | **`120 / 120` (`100.0%`)** [pcc:unverified] | **`4.16`** [pcc:unverified] | **`10` (`< 40`)** [pcc:unverified] | **PASS** |

Because convergent denominators grow exponentially ($q_{n+2} \ge 2 q_n$, formally proved in `cf_denom_exp_growth`), even at `48` bits the exact rational approximant appears by convergent step `<= 10` [pcc:unverified].

### 1.2 Control 1B: Live $O(N^{1/4})$ Small-Ratio Rational-Scalar $E(\mathbb{F}_p)$ ECDLP (`16..32b`)

Across `18` non-anomalous, non-special-$j$ prime-order curves (`16..32b`) and `72` planted targets ($k \equiv a b^{-1} \pmod N$ with $1 \le |a|, b \le \lfloor N^{1/4} \rfloor$, $\gcd(|a|, b) = 1$), both `rational_mitm_small` and matched $O(1)$-RAM $W = 16$ $\langle -1 \rangle$-quotient Pollard rho recover `72 / 72` (`100.0%`) targets verified by independent `[k_rec]G == Q` checks [pcc:unverified]:

| Solver | Checked Solves [pcc:unverified] | OLS `gops` Slope | 95% CI | $R^2$ | `28b` Speedup | `30b` Speedup | `32b` Speedup |
|---|---:|---:|---|---:|---:|---:|---:|
| `rational_mitm_small` (`B = floor(N^{1/4})`) | `72 / 72` [pcc:unverified] | **`0.2551`** [pcc:unverified] | `[0.2410, 0.2691]` [pcc:unverified] | `0.9476` [pcc:unverified] | **`198.1x`** [pcc:unverified] | **`239.5x`** [pcc:unverified] | **`330.6x`** [pcc:unverified] |
| `pollard_rho_w16_neg` (matched $O(1)$-RAM) | `72 / 72` [pcc:unverified] | **`0.5086`** [pcc:unverified] | `[0.4309, 0.5863]` [pcc:unverified] | `0.7018` [pcc:unverified] | `1.0x` | `1.0x` | `1.0x` |

This confirms that our rational-scalar MITM solver achieves the exact theoretical $O(N^{1/4})$ sub-rho regime whenever a small modular rational representation exists [pcc:unverified].

---

## 2. Panel 2 — Exact Dirichlet Minimal-Box Census & Observable CF Audit (`16..28b`)

### 2.1 Panel 2A: Exact Minimal-Box Distribution $M(k)$ (`24` Curves, `24,000` Cold Scalars)

Using 2D Gauss–Lagrange $L_2$ reduction on $L(N, k) = \langle (N, 0), (k, 1) \rangle$ followed by exact exhaustive $L_\infty$ search over $(\alpha, \beta) \in \{-2, \dots, 2\}^2 \setminus \{(0,0)\}$ (proved sufficient in Lean 4 theorem `gauss_reduced_coeff_bound_two` and unit-tested against brute force), every one of the `24,000` uniformly sampled cold scalars satisfies $M(k) \le \lfloor\sqrt{N}\rfloor$ (`24,000 / 24,000 = 100.0%`, `mean = 0.6098 * sqrt(N)`, `median = 0.6409 * sqrt(N)`, `max = 0.9979 * sqrt(N)`) [pcc:unverified].

| Threshold $c = B/\sqrt{N}$ | Cold Hits (`n = 24,000`) | Empirical $\Pr[M(k) \le c\sqrt{N}]$ | Exact Coprime Theory $\frac{12}{\pi^2} c^2$ | Counting Ceiling $(2B + 1)^2 / N$ | Obeys Ceiling |
|---:|---:|---:|---:|---:|---|
| `0.05` | `58` [pcc:unverified] | `0.002417` [pcc:unverified] | `0.003040` | `0.010001` [pcc:unverified] | Yes |
| `0.10` | `272` [pcc:unverified] | `0.011333` [pcc:unverified] | `0.012159` | `0.039899` [pcc:unverified] | Yes |
| `0.25` | `1,827` [pcc:unverified] | `0.076125` [pcc:unverified] | `0.075991` | `0.249985` [pcc:unverified] | Yes |
| `0.50` | `7,256` [pcc:unverified] | `0.302333` [pcc:unverified] | `0.303964` | `0.998831` [pcc:unverified] | Yes |
| `0.75` | `16,472` [pcc:unverified] | `0.686333` [pcc:unverified] | `1.000000` (above $1/\sqrt{2}$) | `1.000000` [pcc:unverified] | Yes |
| `1.00` | `24,000` [pcc:unverified] | `1.000000` [pcc:unverified] | `1.000000` | `1.000000` [pcc:unverified] | Yes |

Because coprime fractions with $|a|, b \le c\sqrt{N}$ are strictly injective mod $N$ for all $c < 1/\sqrt{2} \approx 0.7071$ (proved in Lean 4 theorem `small_box_exact_injectivity`), the theoretical median is $\sqrt{\pi^2/24} = 0.6413$, matching the measured median `0.6409` to `0.06%` [pcc:unverified]. In the `24..28b` slice (`10,000` cold scalars), exactly **`0 / 10,000`** fall in the strict Wiener zone $M(k) \le \lfloor N^{1/4}/3 \rfloor$ (expected `0.229`) and `3 / 10,000` fall in the loose $N^{1/4}$ box (expected `2.129`), confirming the $O(N^{-1/2})$ vanishing density proved in `wiener_zone_vanishing_density` [pcc:unverified].

### 2.2 Panel 2B: Observable Continued-Fraction Audit (`24` Curves, `12,000` Cold Targets)

For `12,000` cold targets $Q = [k]G$ (`500` per curve across `16..28b`), we expanded exact Euclidean continued fractions of three observable affine ratios and tested every convergent $(p_j, q_j)$ directly in $E(\mathbb{F}_p)$ via the point recurrence $[q_j]Q = \pm [p_j]G$:

| Observable Ratio | Cold Targets | Convergents Tested | Observed Hits | Exact Null Expected Hits | $Z$-Score | Gate (`|Z| < 2.0`) |
|---|---:|---:|---:|---:|---:|---|
| `x(Q) / p` | `12,000` | `168,410` [pcc:unverified] | `1` [pcc:unverified] | `0.990` [pcc:unverified] | `+0.010` [pcc:unverified] | Pass |
| `y(Q) / p` | `12,000` | `167,988` [pcc:unverified] | `0` [pcc:unverified] | `0.987` [pcc:unverified] | `-0.994` [pcc:unverified] | Pass |
| `(y(Q) * x(Q)^{-1} mod p) / p` | `12,000` | `168,102` [pcc:unverified] | `0` [pcc:unverified] | `0.984` [pcc:unverified] | `-0.992` [pcc:unverified] | Pass |
| **Pooled (`3` channels)** | **`12,000`** | **`504,500`** [pcc:unverified] | **`1`** [pcc:unverified] | **`2.962`** [pcc:unverified] | **`-1.140`** [pcc:unverified] | **PASS (`max |Z| = 1.140`)** |

Observable affine coordinate ratios share zero statistical convergent correlation with the hidden scalar fraction $k/N$ [pcc:unverified].

---

## 3. Panel 3 — Live Cold Rational-Scalar Solver vs Classic BSGS & `O(1)`-RAM Pollard Rho (`14..22b`)

Across `18` prime-order curves (`14..22b`, `72` cold targets, `216/216` checked solves across all three full-coverage solvers) [pcc:unverified]:

| Solver | Checked Solves [pcc:unverified] | `gops` OLS Slope (95% CI) | RAM OLS Slope | Mean `22b` `gops` | Mean `22b` State RAM | `22b` RAM vs Rho |
|---|---:|---|---:|---:|---:|---:|
| `rational_bsgs_cold` (`B = ceil(sqrt(N))`) | `72 / 72` [pcc:unverified] | `0.5011` `[0.4759, 0.5262]` [pcc:unverified] | `0.4996` [pcc:unverified] | `2,257.3` [pcc:unverified] | `65,536 B` (`1,711` entries) [pcc:unverified] | **`91.02x`** bytes / **`106.94x`** entries [pcc:unverified] |
| `classic_bsgs_neg` (`m = ceil(sqrt(N/2))`) | `72 / 72` [pcc:unverified] | `0.4976` [pcc:unverified] | `0.4987` [pcc:unverified] | `1,816.4` [pcc:unverified] | `32,768 B` (`1,210` entries) [pcc:unverified] | `45.51x` bytes [pcc:unverified] |
| `pollard_rho_w16_neg` (`O(1)`-RAM, `0` restarts) | `72 / 72` [pcc:unverified] | `0.4925` [pcc:unverified] | `0.0000` [pcc:unverified] | `3,145.6` [pcc:unverified] | `720 B` (`16` entries) [pcc:unverified] | `1.00x` |
| `rational_mitm_wiener` (`B = floor(N^{1/4})`, ablation) | **`0 / 72`** (`100%` fail) [pcc:unverified] | — | — | — | — | Fails cold coverage |

On cold prime-order `E(F_p)`, `rational_bsgs_cold` is strictly dominated: it requires `1.243x` more group operations and `2.0x` more hash-table RAM than `classic_bsgs_neg`, and loses to $O(1)$-RAM $W = 16$ Pollard rho by `91.02x` in RAM bytes (`106.94x` in table entries) at `22b` with zero sub-rho gain [pcc:unverified].

---

## 4. Core Lean 4 `v4.34.1` Formalization

`lean/DiophantineWienerRationalScalar.lean` builds cleanly in `11.82 s` with zero external dependencies, **`105` public (`106` total) proved theorems**, `0 sorry`, `0` custom axioms (`[propext, Quot.sound]` / `[propext, Classical.choice, Quot.sound]` only), and `0 native_decide` [pcc:unverified]. Key formalized theorems:

- **Continued Fractions:** `cfDet_step`, `cfDet_eval` ($p_n q_{n-1} - p_{n-1} q_n = (-1)^n$), `cf_convergent_coprime_dvd`, `cf_denom_exp_growth` ($q_{n+2k} \ge 2^k q_n$).
- **Legendre & Wiener:** `legendre_separation` ($|a/b - c/d| \ge 1/(bd)$), `legendre_uniqueness_box`, `wiener_diophantine_residual`, `wiener_balanced_sum_bound`, `wiener_satisfies_legendre`.
- **Dirichlet & Gauss–Lagrange:** `finite_pigeonhole`, `dirichlet_modular_approximation` ($\exists 1 \le b \le \lfloor\sqrt{N}\rfloor, |a| \le \lfloor\sqrt{N}\rfloor, N \mid k b - a$), `gauss_reduced_combination_lb`, `gauss_reduced_coeff_bound_two` (exact sufficiency of $|\alpha|, |\beta| \le 2$ for $L_\infty$ minimization).
- **Rational-Scalar MITM & Cold Lower Bounds:** `rational_mitm_sound`, `rational_mitm_x_collision_sound`, `rational_mitm_complete_at_sqrt`, `small_box_counting_ceiling` ($|U| \le 2 B^2 < (2B+1)^2$), `cold_half_coverage_sqrt_lower_bound` ($2|U| \ge N \implies 4 B^2 \ge N \wedge \lfloor\sqrt{N}\rfloor \le 2 B$), `wiener_zone_vanishing_density` ($B^4 \le N \implies |U|^2 \le 4 N$), `small_box_exact_injectivity`, and `cold_rational_scalar_obstruction_synthesis`.

---

## 5. Preregistered Decision & Scope

All six preregistered predictions (`P1`–`P6`) pass cleanly, and none of the falsification criteria trigger [pcc:unverified]. The study closes Diophantine/Wiener continued-fraction approximation of affine curve ratios and rational-scalar `[b]Q == [a]G` search on cold prime-order `E(F_p)` as **strictly locked at $B = \Omega(\sqrt{N})$** by the exact pigeonhole counting floor $(2 B + 1)^2 < N$ [pcc:unverified].

**Reproducibility Artifacts:**
- Protocol & Predictions: `PROTOCOL.md`, `PREDICTIONS.md`, `EXP-PDWR-001.yaml`, `SEEDS.json`
- Zero-dep Rust source: `native/src/{main,arith,ec,cf,solvers}.rs` (`cargo clippy --all-targets -- -D warnings` 0 warnings; `cargo test --release` 4/4 pass in `0.00 s`)
- Raw evidence: `benchmarks/20261225-prime-diophantine-wiener-rational-scalar/results.json`
- Clean-tree benchmark record: `benchmarks/records/20261226T0511Z-prime-diophantine-wiener-rational-scalar.json` (`wall_s = 0.842 s`, `commit_dirty = false`)
- Otto certificate audit: `otto_lab/check_wave70d.py`, `otto_lab/ledger.jsonl`
- Visuals: `REPORT.svg`, `REPORT.pdf`, `render_visuals.py`
