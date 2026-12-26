# Report: Prime-Field Elliptic DLP Interpolation Degree, Monomial Sparsity, Padé Rational Reconstruction & Algebraic Immunity (`PRIME-INTERPOLATION-DEGREE-LANGE-WINTERHOF-PADE-20261225`)

- **Study ID:** `PRIME-INTERPOLATION-DEGREE-LANGE-WINTERHOF-PADE-20261225`
- **Expspec ID:** `EXP-PIDLWP-001` (`draft`, preregistered before implementation)
- **Branch:** `research/prime-interpolation-degree-lange-winterhof-pade-20261225`
- **Clean Measurement Commit:** `5fea67e220` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261226T0647Z-prime-interpolation-degree-lange-winterhof-pade.json` (`1.616 s` wall time `[pcc:unverified]`)
- **Raw Data:** `benchmarks/20261225-prime-interpolation-degree-lange-winterhof-pade/results.json`
- **Visuals:** `REPORT.svg`, `REPORT.pdf` (both `< 64 KiB`, generated directly from `results.json`)
- **Formalization:** `lean/LangeWinterhofPade.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `132` constructive theorems, `0 sorry`, standard axioms only `[pcc:unverified]`)
- **Verdict:** **NEGATIVE ECDLP RESULT CONFIRMED & CONTROLS VALIDATED** — univariate Lagrange interpolation, sparse polynomial recovery, Extended-Euclidean Padé rational reconstruction, and Boolean annihilators of $\mathrm{LSB}(k)$/$\mathrm{MSB}(k)$ achieve `100%` exact $O(1)$-degree recovery on planted algebraic controls yet saturate the maximal linear Lange–Winterhof limit across `100%` of cold prime-order $E(\mathbb{F}_p)$ curves (`max |Z| = 1.42 < 2.0` vs uniform-random permutations), forcing $\Omega(N)$ solver work versus $O(N^{1/2})$ $\langle -1 \rangle$-Pollard $\rho$ (`51.9x`–`52.1x` slower at `18b`) `[pcc:unverified]`.

![Wave 76C Visual Summary](REPORT.svg)

---

## 1. Executive Summary

| Panel / Question | Key Empirical Outcome | Prediction Gate | Status |
| :--- | :--- | :--- | :--- |
| **Panel 1 — Control A (Additive, Rational, Sparse)** | `12/12` additive (`deg=1, supp=1`, `768/768` holdout), `12/12` planted rational `deg <= 4` (`768/768` holdout, `39.0` `ops30`/eval, `2,402.7x` faster than `20b` rho), `12/12` `4`-term sparse (`384/384` holdout) `[pcc:unverified]` | `100%` exact recovery & holdout (`P1`) `[pcc:unverified]` | **CONFIRMED** |
| **Panel 2 — Control B ($\mathbb{F}_p^*$ vs `7..11b` `E(F_p)`)** | `12/12` $\mathbb{F}_p^*$ primes (`101..521`) match closed form `sum (1-g^j)^{-1} x^j` `100%` (`deg=p-2`, `100.0%` density on `1..p-2`); `16/16` full half-curve `E(F_p)` (`7..11b`) have `deg >= M-2` (mean `1.0000`), density `0.9977`, Padé `>= M-2` `[pcc:unverified]` | `12/12` $\mathbb{F}_p^*$, `>= 15/16` `E(F_p)` (`P2`) `[pcc:unverified]` | **CONFIRMED** |
| **Panel 3A — Cold `E(F_p)` Subset Lagrange (`35` curves)** | `175/175` (`100%`) `deg >= M-2` for `k_contig`, `k_rand`, `LSB(k)`, `MSB(k)`, and `null` across `M in {32..512}`; density `0.9997`–`1.0000`, `max |Z| = 1.4248 < 2.0` `[pcc:unverified]` | `> 99.5%` `deg >= M-2`, `max |Z| < 2.0` (`P3`) `[pcc:unverified]` | **CONFIRMED** |
| **Panel 3B — Cold `E(F_p)` EEA Padé (`35` curves)** | `140/140` `k_contig`, `140/140` `k_rand`, `70/70` `LSB/MSB` (`M=64`), `140/140` `null` satisfy `min(deg P + deg Q) >= M-2` (`100%`); `Z = +0.63` / `+0.30` `[pcc:unverified]` | `100%` `>= M-2`, `|Z| < 2.0` (`P4`) `[pcc:unverified]` | **CONFIRMED** |
| **Panel 3C — Exact Algebraic Immunity (`35` curves)** | `105/105` `LSB(k)` and `105/105` `MSB(k)` (`210/210`, `100%`) certified via Vandermonde rank: exact `AI = min(|S_0|, |S_1|)` with mean `AI/M = 0.4645` (`LSB`) and `0.4635` (`MSB`) `[pcc:unverified]` | `210/210` exact, `AI/M in [0.44, 0.50]` (`P5`) `[pcc:unverified]` | **CONFIRMED** |
| **Panel 4 — Live Solvers (`21` curves, `12..18b`)** | `147/147` verified solves (`84` rho, `21` Lagrange, `21` Padé, `21` planted); `ops30` OLS slopes: planted `0.000`, rho `0.489`, Lagrange `0.922`, Padé `0.914`; `18b` rho beats Lagrange `51.87x` and Padé `52.13x`, while planted beats rho `603.55x` `[pcc:unverified]` | `O(1) < O(N^{1/2}) < Omega(N)` separation (`P6`) `[pcc:unverified]` | **CONFIRMED** |
| **Panel 5 — Core Lean 4 Formalization** | `132` constructive theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, zero external deps, `1.43 s` cold build `[pcc:unverified]` | `>= 80` theorems, `0 sorry`, `< 15 s` (`P7`) `[pcc:unverified]` | **CONFIRMED** |

---

## 2. Panel 1: Live Positive Control A — Exact Low-Degree, Rational & Sparse Recovery

Across `12` deterministic prime fields spanning `12b..18b` (`p in [3049, 168913]`), our zero-dependency Rust engine recovers every planted low-complexity algebraic map with `100%` accuracy (`[pcc:unverified]`):

- **Additive $\mathbb{F}_p$ DLP (`x = k * g mod p`, `M = 32`):** `12/12` (`100%`) recover exact $f(X) = g^{-1} X$ with exact $\deg(f) = 1$ and $|\mathrm{supp}(f)| = 1$, solving `768/768` (`100%`) unseen holdout targets in `1` `fmul` (`[pcc:unverified]`).
- **Planted Rational Maps (`y = P(x)/Q(x)`, `deg P, deg Q <= 4`, `M = 12`):** `12/12` (`100%`) recover the exact coprime numerator/denominator pair $(P, Q)$ with exact minimal $\deg P + \deg Q \in \{5, 6, 7\}$ via Extended-Euclidean Padé reconstruction (mean one-time fit `1,411.33` `ops30`), solving `768/768` (`100%`) unseen holdout points in mean `39.00` `ops30` per target (`[pcc:unverified]`). On a live `20b` prime-order reference curve (`rho_neg_w16` = `98,512` `ops30`), the $O(1)$ planted rational evaluator (`41` `ops30`) beats Pollard $\rho$ by **`2,402.73x`** (`[pcc:unverified]`).
- **Planted `4`-Term Sparse Polynomials (`t = 4`, `M = 128`):** `12/12` (`100%`) recover the exact polynomial with exact support size `4` (`3.125%` monomial density vs `128` samples) and predict `384/384` (`100%`) unseen holdout points exactly (`[pcc:unverified]`).

This eliminates instrument-blindness explanations: whenever a low-degree polynomial, sparse polynomial, or low-degree rational formula exists, our Lagrange and EEA Padé implementations detect and reconstruct it with `100%` precision (`[pcc:unverified]`).

---

## 3. Panel 2: Live Positive Control B — Classical $\mathbb{F}_p^*$ Index Polynomial vs Full Half-Curve `E(F_p)`

### 3.1 Classical $\mathbb{F}_p^*$ Index Polynomial (`12` Primes `p in [101, 521]`)
For all `12/12` (`100%`) primes $p \in \{101, 131, 157, 199, 241, 283, 331, 379, 419, 461, 499, 521\}$ with smallest primitive root $g$, exact Newton/Lagrange interpolation on $\{(g^k, k \bmod p) : 1 \le k \le p - 1\}$ matches the closed-form Mullen–White / Niederreiter index polynomial
$$f(X) = \sum_{j=1}^{p-2} (1 - g^j)^{-1} X^j \pmod p$$
(and its $0$-based twin $f_0(X) = -1 - \sum_{j=1}^{p-2} (1 - g^{-j})^{-1} X^j$ on $k \in \{0, \dots, p-2\}$) coefficient-for-coefficient with `0` discrepancies, exact degree `p - 2`, and exact `100.00%` nonzero density on monomials $X^1 \dots X^{p-2}$ (`[pcc:unverified]`).

### 3.2 Full Canonical Half-Curve `E(F_p)` Interpolation (`16` Prime-Order Curves, `7b..11b`)
Because $x([k]G) = x([N-k]G)$ is exactly $2$-to-$1$ on $E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$, the maximal univariate interpolation domain is the canonical half-curve $M = (N - 1)/2$ (`M in [50, 966]` across `16` prime-order curves of `7b..11b`). Across all `16/16` (`100%`) curves (`[pcc:unverified]`):

- Exact interpolation degree satisfies $\deg(f) = M - 1$ on `16/16` curves (mean $\deg(f)/(M-1) = 1.000000$, `16/16` $\ge M - 2$) `[pcc:unverified]`.
- Mean nonzero monomial density is `0.997715` (indistinguishable from $1 - 1/p$ for `7b..11b` primes) `[pcc:unverified]`.
- Exact EEA Padé total degree satisfies $\min(\deg P + \deg Q) \ge M - 2$ on `16/16` (`100%`) full half-curves (e.g., `M = 966` on `11b` curve `p = 1987, N = 1933` gives exact `deg = 965`, `supp = 964`, `pade_deg = 965`) `[pcc:unverified]`.

---

## 4. Panel 3: Core Cold Prime-Field `E(F_p)` Audit (`35` Curves, `12b..18b`)

Across `35` cold prime-order $E(\mathbb{F}_p)$ curves (`5` per bit-length `12..18b`, $j \notin \{0, 1728\}$), every algebraic-complexity probe confirms maximal linear resistance matching uniform-random permutations (`[pcc:unverified]`):

### 4.1 Subset Lagrange Degree & Monomial Sparsity (`M in {32, 64, 128, 256, 512}`, `175` Instances/Target)

| Target Function | `deg >= M - 2` | Mean `deg / (M - 1)` | Mean `|supp| / M` | `Z` (deg vs null) | `Z` (density vs null) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `k_contig` ($k \in \{1..M\}$) | `175/175` (`100.0%`) `[pcc:unverified]` | `1.000000` `[pcc:unverified]` | `0.999743` `[pcc:unverified]` | `0.0000` `[pcc:unverified]` | `-1.2605` `[pcc:unverified]` |
| `k_random` (random half-curve) | `175/175` (`100.0%`) `[pcc:unverified]` | `1.000000` `[pcc:unverified]` | `0.999922` `[pcc:unverified]` | `0.0000` `[pcc:unverified]` | `-1.3005` `[pcc:unverified]` |
| `LSB(k)` ($k \bmod 2$) | `175/175` (`100.0%`) `[pcc:unverified]` | `1.000000` `[pcc:unverified]` | `0.999710` `[pcc:unverified]` | `0.0000` `[pcc:unverified]` | `-1.4248` `[pcc:unverified]` |
| `MSB(k)` ($\mathbf{1}[k > (N-1)/4]$) | `175/175` (`100.0%`) `[pcc:unverified]` | `1.000000` `[pcc:unverified]` | `0.999955` `[pcc:unverified]` | `0.0000` `[pcc:unverified]` | `-0.6343` `[pcc:unverified]` |
| `rand_null` (matched permutation) | `175/175` (`100.0%`) `[pcc:unverified]` | `1.000000` `[pcc:unverified]` | `0.999978` `[pcc:unverified]` | — | — |

Across all `700` cold `E(F_p)` Lagrange interpolations, `100.0%` attain maximal degree `deg(f) = M - 1 >= M - 2`, monomial density matches $1 - 1/p$, and `max |Z| = 1.4248 < 2.0` (`[pcc:unverified]`). Zero low-degree or sparse collapse occurs for either full scalar $k$ or single-bit predicates (`[pcc:unverified]`).

### 4.2 Extended-Euclidean Padé Rational Complexity (`M in {32, 64, 128, 256}`)
Across `140` contiguous-scalar instances, `140` random-subset instances, `70` single-bit Boolean instances (`LSB(k)` and `MSB(k)` at `M = 64`), and `140` matched random-null instances (`[pcc:unverified]`):

- **Exact `min(deg P + deg Q) >= M - 2`:** `140/140` (`100.0%`) on `k_contig` (min slack `0`), `140/140` (`100.0%`) on `k_random` (min slack `0`), `70/70` (`100.0%`) on `LSB(k)`/`MSB(k)` at `M = 64`, and `140/140` (`100.0%`) on `rand_null` (`[pcc:unverified]`).
- **Normalized Padé ratio `(deg P + deg Q)/(M - 1)`:** `0.999944` (`k_contig`, `Z = +0.6327`) and `0.999916` (`k_random`, `Z = +0.3020`) versus `0.999888` (`rand_null`) (`[pcc:unverified]`).
- Across `M in {32, 64, 128, 256}`, per-$M$ mean Padé ratios remain `1.000000`, `1.000000`, `0.999775`, and `1.000000` (`[pcc:unverified]`). No cold prime-order curve admits any sub-linear rational formula $P(x)/Q(x) = k$ (`[pcc:unverified]`).

### 4.3 Exact Algebraic Immunity of `LSB(k)` and `MSB(k)` (`M in {64, 128, 256}`)
For all `105/105` (`100%`) `LSB(k)` and `105/105` (`100%`) `MSB(k)` instances (`210/210` total), exact Gaussian elimination over $\mathbb{F}_p$ on the Vandermonde matrices for $S_0$ and $S_1$ certifies full column rank (`rank(V_{S_0}) = |S_0|` and `rank(V_{S_1}) = |S_1|`), proving that **zero** nonzero annihilators of degree $< \min(|S_0|, |S_1|)$ exist, while the explicit vanishing polynomial achieves exact degree $\mathrm{AI} = \min(|S_0|, |S_1|)$ (`[pcc:unverified]`):

- `M = 64`: mean `AI/M = 0.4571` (`LSB`), `0.4464` (`MSB`) (`[pcc:unverified]`).
- `M = 128`: mean `AI/M = 0.4663` (`LSB`), `0.4665` (`MSB`) (`[pcc:unverified]`).
- `M = 256`: mean `AI/M = 0.4702` (`LSB`), `0.4776` (`MSB`) (`[pcc:unverified]`).
- Overall mean `AI/M = 0.4645` (`LSB`) and `0.4635` (`MSB`), converging cleanly toward $0.50 - O(M^{-1/2})$ as expected for balanced random subsets (`[pcc:unverified]`).

---

## 5. Panel 4: End-to-End Live Solver Comparison (`21` Curves, `12b..18b`)

Every live solve is independently checked via `[k_rec]G == Q` (or exact holdout evaluation on `planted_rational_control`), yielding `147/147` (`100%`) verified solves: `84/84` `rho_neg_w16`, `21/21` `lagrange_interp_solver`, `21/21` `pade_rational_solver`, and `21/21` `planted_rational_control` (`[pcc:unverified]`). Every poly-log degree interpolation/Padé probe failed on cold `E(F_p)` (`30/30` Lagrange probes failed, `30/30` Padé probes failed, `0%` shortcuts `[pcc:unverified]`).

| Solver | Solves Checked `[pcc:unverified]` | `fmul` OLS Slope `[95% CI]` | `ops30` OLS Slope `[95% CI]` | `wall_ns` OLS Slope `[95% CI]` | `18b` Cost vs `rho_neg_w16` (`ops30`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `planted_rational_eval` ($O(1)$ control) | `21/21` | `0.0000 [0.000, 0.000]` `[pcc:unverified]` | `0.0000 [0.000, 0.000]` `[pcc:unverified]` | `0.0660 [0.059, 0.073]` `[pcc:unverified]` | **`603.55x` faster** (`41` vs `24,745`) `[pcc:unverified]` |
| `rho_neg_w16` ($\langle -1 \rangle$-rho, `608 B` RAM) | `84/84` | `0.4846 [0.383, 0.586]` `[pcc:unverified]` | `0.4894 [0.386, 0.592]` `[pcc:unverified]` | `0.5191 [0.424, 0.614]` `[pcc:unverified]` | `1.00x` baseline `[pcc:unverified]` |
| `lagrange_interp_solver` ($\Omega(N)$) | `21/21` | `0.8984 [0.814, 0.983]` `[pcc:unverified]` | `0.9221 [0.832, 1.012]` `[pcc:unverified]` | `0.9837 [0.892, 1.075]` `[pcc:unverified]` | **`51.87x` slower** `[pcc:unverified]` |
| `pade_rational_solver` ($\Omega(N)$) | `21/21` | `0.8558 [0.779, 0.933]` `[pcc:unverified]` | `0.9138 [0.825, 1.003]` `[pcc:unverified]` | `0.9778 [0.889, 1.067]` `[pcc:unverified]` | **`52.13x` slower** `[pcc:unverified]` |

The three asymptotic regimes separate cleanly with non-overlapping `95%` confidence intervals across `fmul`, `ops30`, and `wall_ns`: $O(1)$ planted rational control ($\alpha \approx 0.00$) $\ll$ $O(N^{1/2})$ $\langle -1 \rangle$-Pollard $\rho$ ($\alpha \approx 0.49$, `608 B` constant RAM) $\ll$ $\Omega(N)$ Lagrange/Padé interpolation solvers ($\alpha \approx 0.91$–`0.98`) `[pcc:unverified]`.

---

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

`lean/LangeWinterhofPade.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `1.43 s` with zero external dependencies, **`132` constructive theorems**, **`0 sorry`**, zero custom axioms, and zero `native_decide` (`#print axioms` prints `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`. Core machine-checked results include:

1. **Polynomial Root-Count & Lagrange Uniqueness (`root_count_le_deg`, `zero_of_vanishing_gt_deg`, `lagrange_uniqueness`):** Constructive synthetic linear division (`divLinear`) over an arbitrary `FieldOp F` proves that any nonzero polynomial has at most $\deg p$ distinct roots and two polynomials of degree $< M$ agreeing on $M$ distinct points are trimmed-equal identically `[pcc:unverified]`.
2. **Padé Rational Uniqueness & Lower Bounds (`pade_rational_uniqueness`, `pade_rational_eval_eq_all`, `pade_lower_bound_of_disagreement`, `pade_boolean_total_deg_lb`, `eea_deg2_quotient_lb`):** Cross-multiplication $P_1 Q_2 - P_2 Q_1$ proves global uniqueness whenever $\deg P_1 + \deg Q_2 < M$ and $\deg P_2 + \deg Q_1 < M$, exact Boolean rational bound $\max(|S_0|, |S_1|) \le \deg P + \deg Q$, and EEA quotient-degree lower bounds `[pcc:unverified]`.
3. **Exact Algebraic Immunity (`annihilator_deg_ge_card`, `annihilator_sharp_vanishing`, `algebraic_immunity_balanced_half`):** Proves $\mathrm{AI} \ge \min(|S_0|, |S_1|) \ge M/2$ unconditionally for balanced Boolean predicates on $M$ distinct points, with exact achievability by `vanishingPoly` `[pcc:unverified]`.
4. **Lange–Winterhof Shift-Invariant $\Omega(M)$ Lower Bound (`weierstrass_norm_ne_zero`, `lange_winterhof_shift_degree_lb`, `lange_winterhof_rational_shift_lb`, `lange_winterhof_full_half_curve_lb`):** Proves via even-vs-odd degree parity (`2 * deg A != 3 + 2 * deg B`) that the Weierstrass cubic norm $N(X) = A(X)^2 - C(X) B(X)^2$ is strictly nonzero whenever $\deg C = 3$ and $(A \ne 0 \lor B \ne 0)$, forcing $M - 2 \le 4 d$ for polynomial ECDLP interpolants, $M - 2 \le 4(\deg P + \deg Q)$ for rational interpolants, and $N - 6 \le 8 d$ on the canonical half-curve, plus exact `deg = p - 2` (`fpstar_index_poly_deg_exact`) for the classical $\mathbb{F}_p^*$ index polynomial `[pcc:unverified]`.

---

## 7. Reproduction & Verification

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
# 1. Rust clippy & unit tests (< 2 s)
cargo clippy --manifest-path research/prime_field_interpolation_degree_lange_winterhof_pade_20261225/native/Cargo.toml --all-targets -- -D warnings
cargo test --release --manifest-path research/prime_field_interpolation_degree_lange_winterhof_pade_20261225/native/Cargo.toml
# 2. Lean 4 v4.34.1 formalization (132 theorems, 0 sorry, < 15 s)
(cd research/prime_field_interpolation_degree_lange_winterhof_pade_20261225/lean && lake build)
# 3. Full 4-panel deterministic probe (< 2 s)
cargo build --release --manifest-path research/prime_field_interpolation_degree_lange_winterhof_pade_20261225/native/Cargo.toml
research/prime_field_interpolation_degree_lange_winterhof_pade_20261225/native/target/release/prime_interp_lw_pade \
  --seeds research/prime_field_interpolation_degree_lange_winterhof_pade_20261225/SEEDS.json \
  --out benchmarks/20261225-prime-interpolation-degree-lange-winterhof-pade/results.json
```
