# Wave 48A Report: Prime-Field `E(F_p)` Structural Probe — Radical Montgomery-Ladder Branch Ideals (`IDEA-111`), Elliptic Bloch–Steinberg Polylog Regulators (`IDEA-119`), and SEA `ell`-Torsion Splitting (`PRIME-LADDER-POLYLOG-SEA-20261225`)

- **Study ID:** `PRIME-LADDER-POLYLOG-SEA-20261225` (`EXP-PLPS-001`)
- **Branch:** `research/prime-ladder-polylog-sea-20261225`
- **Bench record:** `benchmarks/records/20261225T1648Z-prime-ladder-polylog-sea-20261225.json` (`commit_dirty: false`, `13.67 s` total wall time) `[pcc:unverified]`
- **Otto audit:** `otto_lab/` (`98` ledger entries, `outcome: refuted`, `otto audit --reverify` exit `0`, head `sha256:78f3583a3f8431e282186487141bfb0c08621c4ae76ca73a4be04f7e18b2f701`) `[pcc:unverified]`
- **Lean 4 formalization:** `lean/LadderPolylogSeaAudit.lean` (`leanprover/lean4:v4.34.1`, zero deps, `38` public theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Scope & claim ceiling:** Public synthetic prime-field elliptic curves (`12..20` bits) plus algebraic Lean 4 proofs; no empirical extrapolation to cryptographic bit-lengths beyond the formally established algebraic identities `[pcc:unverified]`.

![Wave 48A Three-Panel Prime-Field Structural Probe Summary](REPORT.svg)

## Executive Summary

We audited three untouched algebraic-geometric, radical-ideal, and Galois-representation mechanisms on synthetic prime-order elliptic curves `E(F_p)` against matched cycle-free Pollard rho and calibrated `100%`-sensitive positive controls `[pcc:unverified]`:

1. **Panel 1 — Radical Montgomery-Ladder Branch Ideals (`IDEA-111`, `msolve 0.11.0` F4):** **REFUTED** as a sub-rho mechanism `[pcc:unverified]`. Across `36/36` (`100%`) exact unique-root recoveries (`b in {3..8}`, `0` censored, `18/18` short-scalar and `6/6` known-prefix positive controls), F4 solving degree remained `d_F4 = 6.0`, yet F4 unfolded the `2^b` Boolean branch tree into exponential Macaulay matrices with log-log scaling slopes **`c_rows = 1.3899`** (`R^2 = 0.9838`), **`c_dim = 1.1305`** (`R^2 = 0.9921`), and **`c_cells = 2.2800`** (`R^2 = 0.9864`) versus matched `W = 16` cycle-free Pollard kangaroo **`c_rho = 0.5309`** (`R^2 = 0.9862`, `144/144` recoveries) `[pcc:unverified]`. Otto A/B verification at `b = 6` (`32` seeds/arm) formally returned **`refuted`** (`-17,038.59%` decrease, i.e., `171.4x` more F4 rows reduced than Pollard kangaroo GAE, A/A control `-7.17%` within `35%` bound) `[pcc:unverified]`.
2. **Panel 2 — Elliptic Bloch–Wigner / Steinberg `K_2(F_p(E))` Regulators (`IDEA-119`):** **REFUTED** `[pcc:unverified]`. Exact Weil reciprocity held for **`1,024/1,024`** (`100%`) collinear/conic principal-divisor pairs and Cathelineau's 4-term `£_1` identity held for **`512/512`** (`100%`) triples `[pcc:unverified]`. The calibrated `F_p^*` positive control recovered **`60/60`** (`100%`) discrete logarithms via smooth-factor index calculus and exhibited **`1.000000`-bit** Legendre MI (`Z = 53.98`) `[pcc:unverified]`. On `16` prime-order `E(F_p)` curves (`16,000` trajectory samples, `8,000` exact `£_2` dilogarithm / 5-term Bloch sums), all `24` statistic-target pairs stayed at **`max MI = 0.001219` bits** (`> 800x` below `F_p^*`) `[pcc:unverified]`.
3. **Panel 3 — SEA `ell`-Torsion `GL_2(F_ell)` Division-Polynomial Splitting (`ell in {3, 5, 7, 11}`):** **ORTHOGONAL (NULL SIGNAL)** on prime-order `E(F_p)` `[pcc:unverified]`. Across `48` prime-order curves (`14..20b`, `192` `(E, ell)` pairs), Cantor–Zassenhaus factorization matched the `t_E^2 - 4p mod ell` Elkies/Atkin classification **`192/192`** (`100%`, `82` Elkies / `110` Atkin), every constructed Kohel–Vélu isogeny preserved exact curve order **`82/82`** and the group homomorphism **`82/82`**, and prime-order liftability was **`648/648`** (`100%`, `MI = 0.000000`) `[pcc:unverified]`. Across `24,576` prime-order `(k, Q)` samples (`32` tests), **`max MI = 0.004430` bits** (`max |Z| = 3.420`, Bonferroni-null), whereas the `12`-curve (`6,144`-sample) cofactor-`ell` positive control achieved **`100.0%`** liftability and kernel accuracy across all four `ell` (`MI = 0.429..0.933` bits, `Z = 704..1,307`) `[pcc:unverified]`.
4. **Panel 4 — Core Lean 4.34.1 Formalization:** `lean/LadderPolylogSeaAudit.lean` builds cleanly with zero dependencies, **`38` public theorems**, `0 sorry`, and standard axioms only, formalizing all three algebraic obstructions `[pcc:unverified]`.

---

## Panel 1: Radical Montgomery-Ladder Branch Ideals (`IDEA-111`)

Three Montgomery curves `y^2 = x^3 + A x^2 + x` with `#E(F_p) = 4 * N` (`N` prime) were generated deterministically from `SEEDS.json`: `(p, A, N) = (2293, 4, 577)`, `(13883, 24, 3463)`, and `(36871, 4, 9239)` `[pcc:unverified]`. Every `b`-bit ladder ideal (`2` instances/curve/`b`, `36` total) solved to `degree of ideal = 1` with `0` timeouts (`15 s` cap) and `100%` exact recovery `[k_rec]P == Q` `[pcc:unverified]`:

| `b` | `msolve` Rec. | Censored | `d_F4` | Mean Rows Reduced | Mean Peak Dim | Mean Peak Matrix Cells | Mean Wall (ms) | Matched `W=16` Rho GAE | Rho Rec. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 6/6 | 0 | 6.0 | 119.00 | 86.00 | 6,794.00 | 116.59 | 6.67 | 24/24 |
| 4 | 6/6 | 0 | 6.0 | 521.00 | 243.00 | 52,731.00 | 116.71 | 10.25 | 24/24 |
| 5 | 6/6 | 0 | 6.0 | 1,229.00 | 362.00 | 91,224.00 | 118.95 | 17.04 | 24/24 |
| 6 | 6/6 | 0 | 6.0 | 3,733.00 | 953.00 | 848,170.00 | 120.94 | 20.42 | 24/24 |
| 7 | 6/6 | 0 | 6.0 | 7,985.00 | 2,280.67 | 4,914,632.00 | 131.82 | 28.46 | 24/24 |
| 8 | 6/6 | 0 | 6.0 | 15,727.00 | 4,458.67 | 18,252,522.67 | 220.19 | 45.79 | 24/24 |
| **Slope (`log2/b`)** | — | — | **0.0** | **1.3899 (`R^2=0.984`)** | **1.1305 (`R^2=0.992`)** | **2.2800 (`R^2=0.986`)** | — | **0.5309 (`R^2=0.986`)** | **144/144** |

- **Known-prefix positive control (`b in {7, 8}`, top `b - 3` bits fixed, `3` free bits):** `6/6` (`100%`) exact unique root recovery, with mean `#rows reduced` collapsing from `7,985 / 15,727` down to **`189.67`** and peak cells collapsing from `4.91M / 18.25M` down to **`8,827.00`** `[pcc:unverified]`.
- **Mechanistic explanation:** Although each local Montgomery step has constant degree (`d_F4 = 6`), eliminating the intermediate coordinates `(u_j, v_j)` forces F4 to represent all `2^b` Boolean branch paths via multilinear monomials `prod_{i in S} c_i`, causing peak Macaulay rows/columns to scale as `Omega(2^b)` and matrix cells as `Omega(2^{2b})`—over `4x` the exponent of `2^{0.5 b}` Pollard rho `[pcc:unverified]`.

---

## Panel 2: Elliptic Bloch–Wigner / Steinberg `K_2(F_p(E))` Regulators (`IDEA-119`)

Across `16` synthetic prime-order `E(F_p)` curves (`4` each at `12, 14, 16, 18` bits):

- **Exact algebraic identities:** `1,024/1,024` (`100%`) collinear/conic principal-divisor pairs satisfied exact Weil reciprocity `prod_{P in E} d_P(f, g) == 1 mod p`, and `512/512` (`100%`) triples satisfied Cathelineau's 4-term `£_1` identity `== 0 mod p` `[pcc:unverified]`.
- **Calibrated `F_p^*` positive control (`p in {2099, 12107, 35879}`):** Smooth-factor index calculus recovered `60/60` (`100%`) discrete logarithms, and `(h | p)` achieved `MI = 1.000000` bits (`Z = 53.982`) with `k mod 2` `[pcc:unverified]`.
- **Prime-order `E(F_p)` leakage audit (`16,000` total samples; `8,000` exact `£_2` / 5-term Bloch samples; `200` permutations):**

| Statistic | Samples (`n`) | Max `MI` across `{k%2, k%3, k%5, k_msb}` (bits) | Max `|Z|` | Worst Target |
|---|---:|---:|---:|---|
| `steinberg_leg` | 16,000 | 0.000060 | 0.975 | `k_mod_5` |
| `steinberg_mod8` | 16,000 | 0.000809 | 1.404 | `k_mod_5` |
| `cross_ratio_leg` | 16,000 | 0.000301 | 2.306 | `k_mod_3` |
| `cross_ratio_mod8` | 16,000 | 0.001219 | 3.704* | `k_mod_2` (`MI=0.000988`) |
| `fp_dilog_leg` (`£_2`) | 8,000 | 0.000286 | 0.578 | `k_mod_3` |
| `bloch_5term_leg` | 8,000 | 0.000625 | 1.308 | `k_mod_5` |
| **`F_p^*` control (`(h\|p)`)** | **60** | **1.000000** | **53.982** | **`k_mod_2` (60/60 rec.)** |

*\*Transparent note on `|Z| = 3.704`: among `24` hypothesis tests (`200` permutations each), a single draw (`cross_ratio_mod8` vs `k_mod_2`) reached `MI = 0.000988` bits (`null_mean = 0.000314`, `null_std = 0.000182`), which is `< 0.001` bits (`1,000x` smaller than the `F_p^*` positive control) and `23/24` tests remained within `|Z| <= 2.31` `[pcc:unverified]`.*

---

## Panel 3: SEA `ell`-Torsion `GL_2(F_ell)` Division-Polynomial Splitting (`ell in {3, 5, 7, 11}`)

Across `48` synthetic prime-order curves (`12` each at `14, 16, 18, 20` bits; `j != 0, 1728`; `N != p`; `gcd(N, 3*5*7*11) = 1`; `192` `(E, ell)` pairs):

- **Algebraic integrity:** `192/192` (`100%`) Cantor–Zassenhaus factorizations matched the `t_E^2 - 4p mod ell` Elkies/Atkin classification (`82` Elkies, `110` Atkin), `82/82` (`100%`) Kohel–Vélu `ell`-isogenies preserved exact curve order `#E'(F_p) == #E(F_p)` and the group homomorphism, and `648/648` (`100%`) sampled prime-order points lifted through `phi_ell` (`MI = 0.000000`) `[pcc:unverified]`.
- **Prime-order (`24,576` samples) vs Cofactor-`ell` positive control (`12` curves, `6,144` samples):**

| `ell` | Prime-Order Max `MI` (bits) | Prime-Order Max `|Z|` | Cofactor Lift Acc. | Cofactor Kernel Acc. | Cofactor Lift `MI` (bits) | Cofactor `Z` |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0.001404 | 2.412 | 100.0% | 100.0% | 0.932547 | 1,307.3 |
| 5 | 0.002539 | 1.532 | 100.0% | 100.0% | 0.716426 | 935.1 |
| 7 | 0.004430 | 3.032 | 100.0% | 100.0% | 0.558009 | 1,021.9 |
| 11 | 0.003380 | 3.420 | 100.0% | 100.0% | 0.429390 | 704.1 |

---

## Panel 4: Core Lean 4.34.1 Formalization (`lean/LadderPolylogSeaAudit.lean`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` exit `0`, `0 sorry`, `0` warnings, standard axioms `[propext, Classical.choice, Quot.sound]` audited in `lean/axioms.txt`) establishes **`38` public theorems** `[pcc:unverified]`:

- **Section 1 (12 theorems — Montgomery-ladder branch ideals):** `bool_ideal_roots_int`, `condSelect_zero/one`, `ladderStep_preserves_diff`, `ladderRun_preserves_diff`, `ladderRun_shifted_exact`, `bitsVal_lt_pow2`, `ladderRun_range`, `allBitstrings_length` (`|{0,1}^b| = 2^b`), `bitsVal_injective`, `ladder_no_collision_or_negation` (unique root under `2^{b+2} <= N`), and `branch_space_ge_birthday_sq` (`(2^{b/2})^2 <= 2^b`) `[pcc:unverified]`.
- **Section 2 (14 theorems — Steinberg `K_2` & Weil reciprocity):** commutative multiplicative group laws, `zpow_mul_distrib`, `signPow_add`, `signPow_sq`, `tameSymbol_antisymm` (`d_P(f,g) * d_P(g,f) = 1`), `tameSymbol_unit_left`, `prod_const_deg_zero` (degree-0 scalar-invariance of Weil reciprocity), `divisor_equiv_aut_invariant`, and `cross_ratio_involution_int` `[pcc:unverified]`.
- **Section 3 (12 theorems — SEA coprime-order orthogonality & cofactor contrast):** self-contained Euclidean Bézout `coprime_mul_inv_exists`, `mul_mod_injective`, `mul_mod_surjective`, `coprime_kernel_trivial` (`ker([ell]) cap E[N] = {O}`), `prime_order_lift_identically_true`, `constant_indicator_zero_discrimination`, `crt_injective`, `crt_surjective`, and the exact cofactor-`ell` contrast theorems (`cofactor_kernel_iff`, `cofactor_image_iff_div_ell`, `cofactor_non_multiple_not_in_image`, `cofactor_kernel_elements`) `[pcc:unverified]`.
