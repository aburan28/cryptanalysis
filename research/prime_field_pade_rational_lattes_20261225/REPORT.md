# Wave 56B Report: Padé / Cauchy Rational-Function Reconstruction of Secret Lattès Maps & Minimal Rational-Degree Floor on Prime-Order `E(F_p)`

- **Study ID:** `PRIME-PADE-RATIONAL-LATTES-20261225`
- **Experiment Spec:** `EXP-PPRL-001` ([experiment.yaml](experiment.yaml))
- **Bench Record:** `20261225T2348Z-prime-pade-rational-lattes` (`commit_dirty: false`, wall time `20.43 s` [pcc:unverified])
- **Raw Evidence:** `benchmarks/20261225-prime-pade-rational-lattes/results.json` (`sha256: eb2b12e77ed6da0baba83671d1cee07cffbe9f8c09087f0da176bc168293d34f`)
- **Lean 4 Certificate:** `lean/PadeRationalLattesInterp.lean` (`leanprover/lean4:v4.34.1`, `80` theorems, `0 sorry`, `sha256: e36201374a4032d65deadf476678babf147de6cc885168de5394faf63a0c778b` [pcc:unverified])
- **Visual Summary:** [REPORT.svg](REPORT.svg) | [REPORT.pdf](REPORT.pdf)

> **Scope & Epistemic Hygiene:** Public synthetic prime-order curves `E(F_p)` (`10..24b`) only. Zero external crates (`#![forbid(unsafe_code)]`), zero `PCC-*` claims minted. Every empirical count, ratio, exponent, and finding below is tagged `[pcc:unverified]`.

## 1. Executive Verdict

**Negative rational-reconstruction result (with calibrated positive controls and an exact Eisenstein Voronoï law on `j = 0`) [pcc:unverified]:**

1. **Positive controls (`16..24b`, 100.0% exact recovery):** Exact Cauchy/Padé rational reconstruction over `F_p` recovers `80/80` (`100.0%`) small-`k` Lattès maps (`k in {2..6}`, exact `deg u = k^2`, `deg v = k^2 - 1`, `80/80` exact `k = sqrt(deg u)`, `8,000/8,000` held-out predictions, `0/80` under-degree false positives at `D = k^2 - 1`) AND `80/80` (`100.0%`) small-norm `j = 0` CM endomorphisms (`N(alpha) in {3, 4, 7, 9, 13}`, `8,000/8,000` held-out predictions) despite full-size target scalars `k = (a + b*lambda) mod N` (`min k_eff / sqrt(N) = 16.45`) [pcc:unverified].
2. **Exact minimal rational-degree floor (`10..12b` EEA census, `1,152/1,152` witnesses checked on all `(N-1)/2` abscissas) [pcc:unverified]:**
   - On `12` generic prime-order curves (`768` random targets), `D_min(k)` scales linearly as `Theta(N)` with log-log exponent **`0.998`** and mean normalized degree `D_min(k) / ((N - 1)/4) = 0.9726` overall (`0.9911` across the `744` full-scalar targets with `k_eff^2 >= (N-1)/4`, versus `0.9998` for `random_involution_function_null`; all `24/24` targets in the small-scalar tail `k_eff^2 < (N-1)/4` satisfy `D_min(k) == k_eff^2` exactly, and the residual `0.0087` drop on full-scalar targets traces to a single 12b curve with conductor `7` and quadratic discriminant `-187`) [pcc:unverified].
   - On `6` `j = 0` (`D = -3`) curves (`384` targets), `D_min(k)` equals the exact shortest Eisenstein lattice norm `N_min(alpha_k)` on **`342/342` (`100.0%`)** of incircle targets (`N_min(alpha_k) < (N-1)/4`), yielding mean ratio **`0.5445`** against the exact Eisenstein hexagonal Voronoï expectation **`1 - pi*sqrt(3)/12 = 0.5466`** (within `0.37%`), while STILL scaling linearly as **`Theta(N)`** (no `o(N)` or `o(sqrt(N))` compression) [pcc:unverified].
3. **Bounded-degree Padé held-out prediction & matched `W = 16` Pollard rho (`14..18b`, `24` curves, `96` targets, `480,000` held-out evaluations):**
   - Across all `18` generic curves (`360` fits, `360,000` held-out evals), observed hits are **`10` vs `12.17` expected** by exact uniform `1/p` chance (`Z = -0.62`, `0/360` recoveries) [pcc:unverified].
   - Across all `479` non-recovered fits (`479,000` evals), observed hits are **`13` vs `15.15` expected** (`Z = -0.55`) [pcc:unverified].
   - Remarkably, `1` blind `14b` `j = 0` target (`p = 15817, N = 15919, k = 11733, k_eff = 4186`) happened by finite-size `O(D/N)` chance to possess an Eisenstein endomorphism of norm `N(alpha) = 37 <= 64`: Padé yielded pure chance at `D <= 32` and achieved `1,000/1,000` exact recovery (`deg u = 37, deg v = 36`) at `D = 64`, confirming our instrument catches genuine low-degree maps blindly while showing that at cryptographic sizes `P(N(alpha) <= D) = O(D/N)` is negligible (`< 2^{-190}` at 256 bits) [pcc:unverified].
   - Matched cycle-free `W = 16` Pollard rho verified **`96/96`** solves (`0` restarts, mean `S_rho = 1.280`, `18b` mean `S_rho = 1.408`), dominating generic dense Padé (`O(N^3)` ops) by **`4.39 x 10^11 x`** at `18b` and beating even an idealized 1-op-per-degree `O(D)` oracle by `77.3x` at `18b` [pcc:unverified].
4. **Core Lean 4 formalization:** `lean/PadeRationalLattesInterp.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `1.85 s` with **`80` theorems**, `0 sorry`, no custom axioms, and no `native_decide` [pcc:unverified].

---

## 2. Panel 1 — Positive Controls (`16..24b`)

| Control | Curves | Instances | Exact `(deg u, deg v)` | `k` Recovery | Held-Out Accuracy | Sharpness / Scalar Scale |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **PC1: Small-`k` Lattès** (`k in {2..6}`, `D = k^2`) | 16 | 80 | **80 / 80** (`100.0%`) | **80 / 80** | **8,000 / 8,000** (`100.0%`) | Under-deg `D = k^2 - 1`: **0 / 80** kernels [pcc:unverified] |
| **PC2: `j = 0` Small-Norm CM** (`N(alpha) in {3,4,7,9,13}`) | 16 | 80 | **80 / 80** (`100.0%`) | N/A (CM `alpha`) | **8,000 / 8,000** (`100.0%`) | `min k_eff / sqrt(N) = 16.45` (`min k_eff / N = 0.0303`) [pcc:unverified] |

Both controls confirm that exact homogeneous `F_p` Cauchy/Padé reconstruction with `M = 2D + 2` pairs and `gcd(A, B)` reduction detects hidden low-degree rational maps with `100.0%` sensitivity and `0%` false-positive rate at `D - 1` [pcc:unverified].

---

## 3. Panel 2A — Exact Minimal Rational-Degree `D_min(k)` Census (`10..12b`)

For every curve (`m = (N - 1)/2` distinct abscissas), we precomputed `M(x) = prod(x - x_i)` and exact Lagrange interpolation `I_k(x)`, then applied the Extended Euclidean Algorithm on `(M, I_k)` to extract the provably exact minimal degree `D_min(k)` and constructively verify every witness `(u, v)` on all `m` curve points (`1,152/1,152` witnesses verified `100%` [pcc:unverified]).

| Family (`10..12b`) | Curves | Targets | Witness Check | Mean `D_min / ((N-1)/4)` | Null Mean | Log-Log Slope (`log D_min / log N`) | Special Structure Check |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **Generic `E(F_p)` (all `k`)** | 12 | 768 | 768 / 768 | **0.9726** (`sd 0.1290`) | 0.9998 (`sd 0.0015`) | **0.9980** (`Theta(N)`) | `24/24` small-`k` (`k_eff^2 < ceil`) equal `k_eff^2`; `5/768 < sqrt(N)` (expected `~6.4` from `2/N^{3/4}`) [pcc:unverified] |
| **Generic `E(F_p)` (full-scalar `k_eff^2 >= ceil`)** | 12 | 744 | 744 / 744 | **0.9911** (`sd 0.0603`) | 0.9998 (`sd 0.0015`) | — | Per-curve `|Z| <= 2.89` on all 12 curves; residual `0.0087` from 12b curve `cid=9` (`sf(|D|)=187`, conductor `7`, norm `223`) [pcc:unverified] |
| **`j = 0` CM (`D = -3`)** | 6 | 384 | 384 / 384 | **0.5445** (`sd 0.3217`) | 0.9999 (`sd 0.0005`) | **0.8830** (`Theta(N)`) | **`342/342` (`100.0%`)** incircle targets satisfy `D_min(k) == N_min(alpha_k)`; theory `1 - pi*sqrt(3)/12 = 0.5466` [pcc:unverified] |

**Geometric Explanation of the `j = 0` Constant (`0.54655`):** On a `j = 0` curve (`End(E) = Z[omega]`), the kernel ideal `{(a, b) : a + b*lambda == 0 mod N}` is a regular hexagonal lattice of minimal norm `N`, whose Voronoï cell has circumradius squared `N/3` and inradius squared `N/4`. Integrating `min(r^2, 1/4)` over the regular hexagon yields the exact expectation
$$\mathbb{E}\!\left[\frac{D_{\min}(k)}{(N-1)/4}\right]_{j=0} = 1 - \frac{\pi\sqrt{3}}{12} \approx 0.54655,$$
matching our measured `0.5445` to within `0.0020` [pcc:unverified]. Crucially, this is purely a constant factor (`0.1366 N` vs `0.2500 N`): `D_min(k)` remains strictly linear **`Theta(N)`** on both generic and `j = 0` prime-order curves [pcc:unverified].

---

## 4. Panel 2B — Bounded-Degree Padé Held-Out Prediction & Matched `W = 16` Pollard Rho (`14..18b`)

### 4.1 Bounded-Degree Padé Held-Out Prediction (`24` curves, `96` targets, `480,000` evals)

| Degree `D` | Fits | Held-Out Evals | Observed Hits | Expected `1/p` Hits | `Z` vs Chance | Overdet Hits (`j=2D+2`) | Full Recoveries (`1000/1000`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 96 | 96,000 | 2 | 3.04 | `-0.60` | 0 | 0 [pcc:unverified] |
| 8 | 96 | 96,000 | 6 | 3.04 | `+1.70` | 0 | 0 [pcc:unverified] |
| 16 | 96 | 96,000 | 4 | 3.04 | `+0.55` | 0 | 0 [pcc:unverified] |
| 32 | 96 | 96,000 | 1 | 3.04 | `-1.17` | 0 | 0 [pcc:unverified] |
| 64 (non-recovered) | 95 | 95,000 | 0 | 2.98 | `-1.73` | 0 | 0 [pcc:unverified] |
| 64 (blind `j=0` hit) | 1 | 1,000 | 1,000 | 0.06 | — | 1 | 1 (`14b` `j=0`, `N(a)=37`) [pcc:unverified] |
| **Generic subset (all `D`)** | **360** | **360,000** | **10** | **12.17** | **`-0.62`** | **0** | **0** [pcc:unverified] |
| **All non-recovered (`D < D_min`)** | **479** | **479,000** | **13** | **15.15** | **`-0.55`** | **0** | **0** [pcc:unverified] |

Below the exact algebraic degree threshold `D_min(k)`, Padé rational approximants exhibit **zero partial predictive signal** over uniform `1/p` chance (`13` vs `15.15`, `Z = -0.55`), demonstrating an all-or-nothing cliff at `D = D_min(k)` [pcc:unverified].

### 4.2 E2E Cost Comparison vs Cycle-Free `W = 16` Pollard Rho (`96/96` Solves Checked [pcc:unverified])

| Bits `b` | Solves Checked | Mean `N` | Mean `sqrt(N)` | Measured `W=16` Rho Ops | `S_rho = ops/sqrt(N)` | Generic `D_min ~ (N-1)/4` | Dense Padé `(2D+2)^3/3` | Dense Padé / Rho | Linear-`D` / Rho |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 14 | 20 / 20 | 13,463.8 | 116.03 | 150.10 | `1.282` | 3,365.7 | `1.02 x 10^11` | `6.78 x 10^8 x` | `22.4x` [pcc:unverified] |
| 15 | 20 / 20 | 26,000.2 | 161.25 | 168.00 | `1.028` | 6,499.8 | `7.33 x 10^11` | `4.36 x 10^9 x` | `38.7x` [pcc:unverified] |
| 16 | 20 / 20 | 50,026.6 | 223.67 | 326.95 | `1.465` | 12,506.4 | `5.22 x 10^12` | `1.60 x 10^10 x` | `38.3x` [pcc:unverified] |
| 17 | 20 / 20 | 95,995.4 | 309.83 | 390.65 | `1.242` | 23,998.6 | `3.69 x 10^13` | `9.44 x 10^10 x` | `61.4x` [pcc:unverified] |
| 18 | 16 / 16 | 184,564.0 | 429.61 | 596.56 | `1.408` | 46,140.8 | `2.62 x 10^14` | **`4.39 x 10^11 x`** | **`77.3x`** [pcc:unverified] |

Even for tiny short scalars `k < N^{1/4}` (where `D = k^2 < sqrt(N)`), Pollard kangaroo recovers `k` in `O(k)` group ops, strictly dominating linear-in-degree Padé `O(k^2)` and dense Gaussian Padé `O(k^6)` for every `k >= 2` [pcc:unverified].

---

## 5. Panel 3 — Core Lean 4 Formalization (`lean/PadeRationalLattesInterp.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` in `1.85 s`, **`80` theorems**, `0 sorry`, standard axioms only [pcc:unverified]):

- **Polynomial & Rational Uniqueness:** Abstract `FieldF`, Horner synthetic division (`hornerQuot_spec`, `root_factor`), fundamental root-count bound (`nonzero_poly_root_bound`, `poly_vanishing_gt_deg_is_zero`), general rational-function uniqueness (`rational_uniqueness_poly`, `rational_uniqueness_eval`), symmetric `(D, D)` Padé uniqueness at `M >= 2D + 1` (`pade_dd_uniqueness`, `pade_heldout_exact_agreement`), and constructive underdetermined ambiguity witness (`vanishingPoly_zero_on_mem`, `vanishingPoly_nonzero_outside`, `pade_underdetermined_witness`).
- **Sample-Count, Symmetry & Complexity Bounds:** `pade_existence_dof`, `pade_nonunique_dof`, `pade_min_unique_samples`, `lattes_point_negation_symmetry`, `lattes_scalar_negation_symmetry`, `lattes_degree_exceeds_sqrt_n` (`k^4 > N -> (k^2)^2 > N`), `linear_pade_exceeds_rho`, `dense_pade_exceeds_rho`, `kangaroo_beats_linear_pade` (`k < k^2`), `kangaroo_beats_dense_pade` (`k < k^6`), `generic_pade_cubic_floor`, and Eisenstein norm positivity/multiplicativity (`eisensteinNorm_nonneg`, `eisensteinNorm_eq_zero_iff`, `eisensteinNorm_mul`, `eisenstein_pc2_exact_norms`).
- **Exact Finite-Field Counting & Coverage Lower Bounds:** Exact GCD-factorization recursion `totalMonicPairs_gcd_recursion` (`T(D+1) = p^(2(D+1)+1) + p * T(D)`) establishing `C(D) = p^(2D + 1)`, full-function coverage lower bound `covering_all_functions_lb` (`2D + 1 >= m`), and constructive factorial permutation-coverage lower bound `covering_permutations_omega_m` (`p <= k^2` and `p^(2D+1) >= (2k)! => 4D + 2 >= k`, i.e., `D = Omega(m)`).

---

## 6. Evaluation of Preregistered Predictions (`PREDICTIONS.md`)

- **P1 (PC1 Small-`k` Lattès):** **CONFIRMED** (`80/80` exact recovery, `80/80` `k` recovery, `8,000/8,000` held-out, `0/80` under-degree false positives) [pcc:unverified].
- **P2 (PC2 `j = 0` Small-Norm CM):** **CONFIRMED** (`80/80` exact recovery, `8,000/8,000` held-out, `min k_eff / sqrt(N) = 16.45`) [pcc:unverified].
- **P3 (Panel 2A Generic Floor):** **QUALIFIED CONFIRMATION** — log-log slope `0.9980` confirms `Theta(N)` scaling and full-scalar ratio `0.9911` saturates `(N-1)/4` (all `12/12` per-curve `|Z| < 3.0`), while the unconditional all-`k` mean `0.9726` (`5/768 < sqrt(N)`) reflects exact finite-size sampling into the known `k_eff^2 < (N-1)/4` window (`24/24` exact `k_eff^2`) plus one small-conductor `12b` curve (`sf(|D|) = 187`, conductor `7`) [pcc:unverified].
- **P4 (Panel 2A `j = 0` Voronoï Law):** **CONFIRMED** (`342/342` exact incircle matches, measured mean ratio `0.5445` vs theory `0.5466`, linear `Theta(N)` scaling; finite-size `10..12b` slope `0.883` due to `O(1/sqrt(N))` small-norm tail) [pcc:unverified].
- **P5 (Panel 2B Bounded-Degree Chance Rate):** **CONFIRMED ON GENERIC & NON-RECOVERED FITS** (`10` vs `12.17` hits, `Z = -0.62`, `0/360` recoveries on generic curves; `13` vs `15.15`, `Z = -0.55` across all `479` fits with `D < D_min(k)`), with `1` blind finite-size `14b` `j = 0` recovery (`N(alpha) = 37 <= 64`) validating zero false negatives [pcc:unverified].
- **P6 (Pollard Rho & Lean 4):** **CONFIRMED** (`96/96` verified `W = 16` solves, `0` restarts, `S_rho = 1.280 in [1.0, 2.0]`; `80 >= 35` Lean 4 theorems, `0 sorry`, `1.85 s` build) [pcc:unverified].
