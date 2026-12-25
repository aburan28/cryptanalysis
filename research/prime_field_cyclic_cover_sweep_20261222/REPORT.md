# REPORT: CYCLIC-COVER-GENUS-SWEEP-20261222

**Experiment ID:** `CYCLIC-COVER-GENUS-SWEEP-20261222`
**Lead:** `LEAD-TRF-small-genus-cover-general`
**Branch:** `research/prime-cyclic-cover-sweep-20261222`
**Date:** 2026-12-22
**Status:** Measured (pre-registered falsifier evaluated verbatim) `[pcc:unverified]`

## 1. Executive Summary & Falsifier Verdict

We evaluated whether degree-$d \in \{3, 4, 5\}$ cyclic Galois covers $C \to E$ (beyond $2$-torsion) or special $j \in \{0, 1728\}$ pullback families over odd-characteristic extension fields $\mathbb{F}_{q^n}$ ($n \in \{2, 3, 4, 5\}$, $q \in \{7, 11, 13, 17, 19\}$) yield low-genus curves whose Gaudry index-calculus exponent $E_{\text{IC}}(g) = 2 - 2/g$ beats generic Pollard rho ($\rho = n/2$) with non-negligible curve density `[pcc:unverified]`.

- **Pre-registered Falsifier — Overall Verdict:** **TRIGGERED** (`falsifier_overall_triggered = true`) `[pcc:unverified]`.
  - **Branch 1** ($d \in \{3, 4, 5\}$, $n \in \{3, 4, 5\}$, $E_{\text{IC}}(g_{\min}) < n/2$ on $\ge 10\%$ of ordinary non-special curves): **TRIGGERED** (`24` of `80` census cells; `3` cells at $n = 3$, all for $d = 3, g_{\min} = 3$ where $q \equiv 1 \pmod 3$, reaching up to `0.376953` / `37.70%`) `[pcc:unverified]`. At $n = 3$, both $d = 4$ cyclic ($g_{\min} = 4, E_{\text{IC}} = 1.5$) and $d = 5$ ($g_{\min} = 5, E_{\text{IC}} = 1.6$) score `0.000000` `[pcc:unverified]`.
  - **Branch 2** (constructed $d = 3$ cover beats `cyclefree_pollard_rho` in cold $\mathbb{F}_q$ FPM at $q \ge 13$): **TRIGGERED verbatim** (`4` of `6` $\mu_3$-admissible $q \ge 13$ primes: $q \in \{13, 19, 61, 103\}$) `[pcc:unverified]`. **Instrument caveat:** our `cyclic3_cover_relation_fpm` benchmark charges only point evaluation, quadratic recovery, cubic residuosity, and a norm check to collect $B + 1$ candidate relations — it does **not** include Jacobian divisor arithmetic, smoothness factoring over the symmetric product, or linear algebra — whereas `cyclefree_pollard_rho` is a full end-to-end DLP solve (including 16-branch table setup and verification) `[pcc:unverified]`. Therefore, Branch 2 records a relation-scan lower bound only and does **not** establish a real end-to-end DLP speedup over Pollard rho `[pcc:unverified]`.
- **Lean 4 Formal Verification:** Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proof in `lean/CyclicCoverGenus.lean` compiled with `0 sorry` and standard axioms only (`propext`, `Quot.sound`, `Classical.choice`) `[pcc:unverified]`. It proves tame cyclic Riemann–Hurwitz $2g - 2 = r(d - 1)$, genus floors $g \ge d$ for $r \ge 2$, $g \ge 4$ for cyclic $d = 4$, impossibility of beating $\rho = 1$ at $n = 2$ for $g \ge 2$, and the exact equivalence `BeatsRho g 3 <-> g < 4` `[pcc:unverified]`.
- **Rust Verification:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/` passed `cargo test --release` (`5/5`) and `cargo clippy --all-targets -- -D warnings` (`0` warnings) `[pcc:unverified]`.

## 2. Part (a): Exact Tame Ramification Profiles ($g \le 8$)

Across $d \in \{2, 3, 4, 5\}$ (cyclic $\mathbb{Z}/d\mathbb{Z}$) and biquadratic $\mathbb{Z}/2\mathbb{Z} \times \mathbb{Z}/2\mathbb{Z}$, exact enumeration yielded `37` canonical tame profiles with $g \le 8$ `[pcc:unverified]`. All minimal profiles ($g \le 5$) appear below:

| $d$ | Group | Mults $(m_i)$ | Ramification $(e_i)$ | $r$ | $g$ | $E_{\text{IC}} = 2 - 2/g$ |
|---:|---|---|---|---:|---:|---:|
| 2 | `Z/2Z` | `[1, 1]` | `[2, 2]` | 2 | 2 | `1.0000` |
| 2 | `Z/2Z` | `[1, 1, 1, 1]` | `[2, 2, 2, 2]` | 4 | 3 | `1.3333` |
| 2 | `Z/2Z` | `[1, 1, 1, 1, 1, 1]` | `[2, 2, 2, 2, 2, 2]` | 6 | 4 | `1.5000` |
| 2 | `Z/2Z` | `[1, 1, 1, 1, 1, 1, 1, 1]` | `[2, 2, 2, 2, 2, 2, 2, 2]` | 8 | 5 | `1.6000` |
| 3 | `Z/3Z` | `[1, 2]` | `[3, 3]` | 2 | 3 | `1.3333` |
| 3 | `Z/3Z` | `[1, 1, 1]` | `[3, 3, 3]` | 3 | 4 | `1.5000` |
| 3 | `Z/3Z` | `[1, 1, 2, 2]` | `[3, 3, 3, 3]` | 4 | 5 | `1.6000` |
| 4 | `Z/4Z` | `[1, 3]` | `[4, 4]` | 2 | 4 | `1.5000` |
| 4 | `Z/4Z` | `[1, 1, 2]` | `[2, 4, 4]` | 3 | 5 | `1.6000` |
| 5 | `Z/5Z` | `[1, 4]` | `[5, 5]` | 2 | 5 | `1.6000` |
| 4 | `Z/2ZxZ/2Z` | `[2, 2, 1]` | `[2, 2, 2]` | 3 | 4 | `1.5000` |
| 4 | `Z/2ZxZ/2Z` | `[2, 2, 0]` | `[2, 2, 2, 2]` | 4 | 5 | `1.6000` |
| 4 | `Z/2ZxZ/2Z` | `[2, 4, 2]` | `[2, 2, 2, 2]` | 4 | 5 | `1.6000` |

Note that minimal genera match the Lean 4 theorem verbatim: `g_min(2) = 2`, `g_min(3) = 3`, `g_min(4, cyclic) = 4`, `g_min(5) = 5` `[pcc:unverified]`.

## 3. Part (b): $\mathbb{F}_{q^n}$ Rationality Census (`80` Cells)

Exact isomorphism-class enumeration was run for $q^n \le 2500$ and deterministic `splitmix64` sampling (`N = 512` ordinary non-special curves) for $q^n > 2500$ `[pcc:unverified]`. Measured $d$-torsion fractions match theoretical $\operatorname{GL}_2(\mathbb{Z}/d\mathbb{Z})$ expectations (`d = 2`: `2/3 = 0.6667`, `d = 3` with $\mu_3$: `3/8 = 0.3750`, `d = 3` without $\mu_3$: `1/2 = 0.5000`, `d = 4`: `~5/12 = 0.4167`, `d = 5` with $\mu_5$: `~5/24 = 0.2083`) `[pcc:unverified]`.

### Summary Across $(n, d)$

| $n$ | $d$ | $g_{\min}$ | $E_{\text{IC}}$ | $\rho = n/2$ | Beats $\rho$? | Max win frac | Cells $\ge 10\%$ |
|---:|---:|---:|---:|---:|---|---:|---:|
| 2 | 2 | 2 | `1.0000` | `1.0` | No | `0.0000` | `0/5` |
| 2 | 3 | 3 | `1.3333` | `1.0` | No | `0.0000` | `0/5` |
| 2 | 4 | 4 | `1.5000` | `1.0` | No | `0.0000` | `0/5` |
| 2 | 5 | 5 | `1.6000` | `1.0` | No | `0.0000` | `0/5` |
| 3 | 2 | 2 | `1.0000` | `1.5` | Yes | `0.6664` | `5/5` |
| 3 | 3 | 3 | `1.3333` | `1.5` | Yes | `0.3770` | `3/5` |
| 3 | 4 | 4 | `1.5000` | `1.5` | No | `0.0000` | `0/5` |
| 3 | 5 | 5 | `1.6000` | `1.5` | No | `0.0000` | `0/5` |
| 4 | 2 | 2 | `1.0000` | `2.0` | Yes | `0.6953` | `5/5` |
| 4 | 3 | 3 | `1.3333` | `2.0` | Yes | `0.4180` | `5/5` |
| 4 | 4 | 4 | `1.5000` | `2.0` | Yes | `0.4609` | `5/5` |
| 4 | 5 | 5 | `1.6000` | `2.0` | Yes | `0.2168` | `5/5` |
| 5 | 2 | 2 | `1.0000` | `2.5` | Yes | `0.6719` | `5/5` |
| 5 | 3 | 3 | `1.3333` | `2.5` | Yes | `0.3848` | `3/5` |
| 5 | 4 | 4 | `1.5000` | `2.5` | Yes | `0.4590` | `2/5` |
| 5 | 5 | 5 | `1.6000` | `2.5` | Yes | `0.2148` | `1/5` |

### Detail at $n = 3$ ($\rho = 1.5$), Including Special $j = 0, 1728$ Twists

| $d$ | $q$ | $q^3$ | Mode | $\mu_d \subset \mathbb{F}_{q^3}^\times$ | `frac_d_tors` | `frac_admissible` | `frac_exponent_win` | $j=0$ | $j=1728$ |
|---:|---:|---:|---|---|---|---|---|---|---|
| 3 | 7 | 343 | exact | Yes | `0.3754` | `0.3754` | `0.3754` | `3/6` | `0/2` |
| 3 | 11 | 1331 | exact | No | `0.4989` | `0.0000` | `0.0000` | `2/2` | `2/2` |
| 3 | 13 | 2197 | exact | Yes | `0.3751` | `0.3751` | `0.3751` | `3/6` | `1/4` |
| 3 | 17 | 4913 | sampled | No | `0.4727` | `0.0000` | `0.0000` | `2/2` | `0/4` |
| 3 | 19 | 6859 | sampled | Yes | `0.3770` | `0.3770` | `0.3770` | `3/6` | `0/2` |

Crucially, these $\mathbb{F}_{q^n}$-rationality densities measure **existence over $\mathbb{F}_{q^n}$**; descending the minimal $r = 2$ cover directly to $\mathbb{F}_q$ additionally requires a Frobenius-stable branch divisor, which fails for generic curves over $\mathbb{F}_{q^n}$ and causes genus blowup under Galois closure `[pcc:unverified]`.

## 4. Part (c): Explicit $d = 3$ Cyclic Covers & $L$-Polynomial Factorization

All `9` constructed $d = 3$ curves over $\mathbb{F}_q$ ($q \in \{7, 13, 19\}$, all $\mu_3$-admissible) passed exact integer division $P_E(T) \mid P_C(T)$ and Weil-bound root checks ($\max \big||T_i| - q^{-1/2}\big| \le 3.174 \times 10^{-9}$) `[pcc:unverified]`:

| $q$ | Family | $g$ | $r$ | Point Counts $(N_1,\dots,N_g)$ | $P_E(T)$ | $P_E \mid P_C$ | Max Root Err |
|---:|---|---:|---:|---|---|---|---|
| 7 | `g2_trigonal_superelliptic` | 2 | 4 | `[10, 76]` | `[1]` | `true` | `3.174e-9` |
| 7 | `g3_cyclic3_tangent_cover` | 3 | 2 | `[14, 62, 350]` | `[1, 2, 7]` | `true` | `5.551e-17` |
| 7 | `g4_cyclic3_secant_cover` | 4 | 3 | `[12, 60, 330, 2400]` | `[1, 2, 7]` | `true` | `5.551e-17` |
| 13 | `g2_trigonal_superelliptic` | 2 | 4 | `[22, 190]` | `[1]` | `true` | `1.512e-9` |
| 13 | `g3_cyclic3_tangent_cover` | 3 | 2 | `[20, 158, 2246]` | `[1, 4, 13]` | `true` | `5.551e-17` |
| 13 | `g4_cyclic3_secant_cover` | 4 | 3 | `[27, 201, 2100, 28509]` | `[1, 4, 13]` | `true` | `5.551e-17` |
| 19 | `g2_trigonal_superelliptic` | 2 | 4 | `[16, 430]` | `[1]` | `true` | `5.772e-10` |
| 19 | `g3_cyclic3_tangent_cover` | 3 | 2 | `[17, 377, 6476]` | `[1, 1, 19]` | `true` | `0.000e0` |
| 19 | `g4_cyclic3_secant_cover` | 4 | 3 | `[15, 411, 6825, 130947]` | `[1, 1, 19]` | `true` | `5.551e-17` |

## 5. Part (c): Cold $\mathbb{F}_q$ FPM — `cyclefree_pollard_rho` vs $d = 3$ Relation Scan

| $q$ | $\mu_3$ | $\#E(\mathbb{F}_q)$ | `rho_fpm` | `rho_steps` | `rho_solved` | `cover_fpm` (scan only) | `cover_rels` | `cover_beats_rho` |
|---:|---|---:|---:|---:|---|---:|---:|---|
| 7 | Yes | 10 | 1587 | 152 | `false` | 64 | 2 | `false` |
| 11 | No | 14 | 2800 | 152 | `false` | 61 | 5 | `false` |
| 13 | Yes | 18 | 190 | 4 | `true` | 160 | 5 | `true` |
| 17 | No | 24 | 253 | 6 | `true` | 72 | 5 | `false` |
| 19 | Yes | 21 | 786 | 6 | `true` | 232 | 5 | `true` |
| 31 | Yes | 24 | 324 | 6 | `true` | 428 | 5 | `false` |
| 61 | Yes | 50 | 642 | 4 | `true` | 524 | 6 | `true` |
| 103 | Yes | 87 | 2214 | 12 | `true` | 1355 | 7 | `true` |

At $q = 31$, even the incomplete relation scan (`428` FPM) exceeds the full `cyclefree_pollard_rho` solve (`324` FPM) `[pcc:unverified]`. At $q \in \{13, 19, 61, 103\}$, `cover_fpm < rho_fpm` triggers Branch 2 verbatim, but omits $\operatorname{Jac}(C_3)$ divisor reduction, smoothness testing, and linear algebra `[pcc:unverified]`.

## 6. Artifacts & Verification

- Raw data: `data/profiles.json`, `data/census.json`, `data/covers.json`, `data/fpm.json`, `data/summary.json`
- Lean 4 proof: `lean/CyclicCoverGenus.lean`, `lean/axioms.txt`
- Rust crate: `native/` (`#![forbid(unsafe_code)]`, zero external deps)
- Protocol & predictions: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`
- Figures: `REPORT.svg`, `REPORT.pdf`
