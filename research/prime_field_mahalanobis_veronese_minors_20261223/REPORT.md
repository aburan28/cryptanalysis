# Report: MAHALANOBIS-VERONESE-MINORS-20261223 (`LEAD-EXO-minors-guess-and-determine`)

**Verdict:** `ALL-MINORS-VARIANTS-OBSTRUCTED-LINEAR-SUBSET-BARRIER-CONFIRMED` — closes `LEAD-EXO-minors-guess-and-determine` as `closed_obstructed` within toy scope (`12..28`-bit prime-order curves, implemented variants `V1`–`V4`, `heuristic`, `model-bound`, `novelty-unverified`) [pcc:unverified]. Across all `120` certified prime-order short-Weierstrass curves (`6` bit-rungs `12, 15, 18, 21, 24, 28` × `20` instances/rung across disjoint `SplitMix64` streams `A` and `A'`), every declared Mahalanobis–Mallick–Abdullah Veronese left-kernel zero-minor variant (`V1` all-2-minors, `V2` GESC Schur elimination, `V3a` `APM-2`, `V3b` `APM-3`, and `V4` recursion-once defect-`d` signature hashing) costs strictly more charged field multiplications (`FM = M + S + 10*I`, audited at `I in {5, 10, 40}`) than matched 16-branch negation-map Pollard `rho` at every rung (`3.13x` at `12b`, `120.88x` at `21b`, `113.85x` at `24b`, and `> 138.22x` right-censored lower bound at `28b`) and scales as `N^{0.9445}` (`95%` bootstrap CI `[0.8918, 1.0103]`, `R^2 = 0.9922`) versus `N^{0.5058}` (`[0.4774, 0.5304]`) for Pollard `rho` [pcc:unverified].

## 1. Study Governance, Formal Proofs & Instrument Validity

- **Frozen Protocol & 3-Commit Discipline:** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and `docs/ACTIVE.md` were frozen in Commit 1 (`7b9b99e811`) with zero post-freeze edits; Commit 2 (`bd225ade3d`) landed the zero-dependency `#![forbid(unsafe_code)]` Rust harness (`native/`, `7/7` release tests passing, `0` clippy warnings) and the zero-dependency core Lean 4 formalization (`lean/MahalanobisVeroneseMinors.lean`, `leanprover/lean4:v4.34.1`, `28` proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only); Commit 3 records clean-tree `benchrec.py` measurements (`16.23 s` wall clock, `32` threads, `results/measurements.json`, `sha256: 83210186...ed8a6`), Otto ledger (`18` entries, `otto audit --reverify` exit `0`), and this report [pcc:unverified].
- **Exact Riemann–Roch Rank & `100%` Planted Positive Control (`P1` Confirmed):** All `120 / 120` planted curves and `1,920 / 1,920` unplanted census Veronese matrices achieved exact rank `l = 3 n'` (`n' in {3, 4, 5, 6}`, `l in {9, 12, 15, 18}`) [pcc:unverified]. On `minors_planted_posctrl`, `120 / 120` (`100.0%`) 2-deviation direct, `120 / 120` 2-deviation Jacobi `A^{-1}` complementary, `120 / 120` 3-deviation direct, and `120 / 120` 3-deviation Jacobi `A^{-1}` complementary planted zero-sum relations (`480 / 480`) recovered `[k]P == Q` in exactly `1` kernel with zero direct-collision shortcuts [pcc:unverified]. Across all uncensored solves in all real-curve arms, external `[k_rec]P == Q` verification succeeded with `0` wrong answers [pcc:unverified].
- **Matched Pollard `rho` Calibration (`P2` Confirmed):** Both `rho_neg_w16` and `rho_neg_aa` solved `120 / 120` (`100.0%`) instances uncensored (`2,353.0` median FM at `12b` to `578,794.0` median FM at `28b`), yielding OLS scaling exponents `alpha = 0.5058 [0.4774, 0.5304]` (`R^2 = 0.9830`) and `0.5103 [0.4651, 0.5486]` (`R^2 = 0.9739`), with pooled A/A ratio `1.0663 [0.8628, 1.2477]` containing `1.00` [pcc:unverified].

![Scaling of charged FM and kernel retries across V1-V4 vs matched negation Pollard rho](REPORT.svg)

## 2. Charged-Cost Scaling Across `V1`–`V4` (`P3`) [pcc:unverified]

All five minors variants strictly underperform `rho_neg_w16` at every bit-rung `12b..28b` across all three inversion weights `I in {5, 10, 40}` (`FM_CAP = 80,000,000` at `I = 10`) [pcc:unverified]:

| Rung (`n', l`) | `rho_neg_w16` FM | `V1` FM (`k`) | `V2` FM (`k`) | `V3a` APM-2 FM (`k`) | `V3b` APM-3 FM (`k`) | `V4` GD FM (`k`) | Headline / `rho` (`I=10, 5, 40`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `12b` (`3, 9`) | `2,353` | `10,141` (`1.5`) | `8,532` (`1.0`) | `7,668` (`1.0`) | `7,356` (`1.0`) | `103,962` (`6.5`) | `3.13x / 4.02x / 2.10x` |
| `15b` (`3, 9`) | `4,376` | `77,588` (`9.0`) | `92,481` (`8.0`) | `38,118` (`1.5`) | `99,147` (`1.0`) | `540,029` (`31.0`) | `8.71x / 12.91x / 3.91x` |
| `18b` (`4, 12`) | `10,846` | `588,009` (`29.5`) | `472,921` (`13.5`) | `292,549` (`2.0`) | `980,887` (`1.0`) | `2,178,127` (`46.0`) | `26.97x / 42.38x / 9.38x` |
| `21b` (`4, 12`) | `27,592` | `4.880M` (`226.5`) | `3.770M` (`100.5`) | `3.335M` (`18.0`) | `14.758M` (`8.0`) | `57.014M` (`1152.5`, `6c`) | `120.88x / 190.88x / 41.46x` |
| `24b` (`5, 15`) | `127,577` | `47.629M` (`1109.5`, `8c`) | `25.598M` (`268.0`, `1c`) | `14.525M` (`20.0`) | `55.631M` (`6.0`, `7c`) | `>=80.0M` (`505.0`, `17c`) | `113.85x / 182.13x / 36.33x` |
| `28b` (`6, 18`) | `578,794` | `>=80.0M` (`1000`, `19c`) | `>=80.0M` (`364`, `17c`) | `>=80.0M` (`36`, `15c`) | `>=80.0M` (`3`, `19c`) | `>=80.0M` (`245`, `20c`) | `>=138.2x / >=215.7x / >=50.3x` |

Note: `k` denotes median kernels built; `Nc` denotes right-censored count out of `20` instances at `FM_CAP = 80,000,000` [pcc:unverified].

| Variant / Composite | OLS Exponent `alpha` (`I=10`) | 95% Bootstrap CI (`2,000` resamples) | `R^2` | Uncensored Rungs Fitted |
|---|---:|---|---:|---|
| `rho_neg_w16` (reference) | `0.5058` | `[0.4774, 0.5304]` | `0.9830` | `12, 15, 18, 21, 24, 28` |
| `rho_neg_aa` (A/A control) | `0.5103` | `[0.4651, 0.5486]` | `0.9739` | `12, 15, 18, 21, 24, 28` |
| `V1_all_2_minors` | `0.9903` | `[0.8902, 1.1203]` | `0.9990` | `12, 15, 18, 21` |
| `V2_gesc_schur` | `0.9492` | `[0.8597, 1.0075]` | `0.9977` | `12, 15, 18, 21, 24` |
| `V3a_apm_2` | `0.9404` | `[0.8838, 1.0027]` | `0.9918` | `12, 15, 18, 21, 24` |
| `V3b_apm_3` | `1.2093` | `[1.0601, 1.3194]` | `0.9978` | `12, 15, 18, 21` |
| `V4_gd_defect` | `0.7143` | `[0.4655, 1.0194]` | `0.9983` | `12, 15, 18` (`6/20` cens @ `21b`) |
| `minors_headline` (`I=10`) | `0.9445` | `[0.8918, 1.0103]` | `0.9922` | `12, 15, 18, 21, 24` |
| `minors_headline` (`I=5 / I=40`) | `0.9680 / 0.8601` | `[0.9070, 1.0361]` / `[0.8131, 0.9214]` | `0.9934 / 0.9856` | `12, 15, 18, 21, 24` |

## 3. Resolution of Paper 3's `~1`-Kernel Regime & Inflated-`n'` Diagnostic

- **`V3b_apm_3` Kernel Breakaway:** At `12b, 15b, 18b`, `V3b_apm_3` remains at `1.0` median kernel (`7,356` -> `99,147` -> `980,887` FM) solely because its `O(l^7)` per-kernel minor budget exceeds `N`, already costing `3.13x` to `90.44x` more FM than Pollard `rho` [pcc:unverified]. Once `N >> M_APM3(l)` at `21b` (`N ~ 1.39M`), median kernels jump from `1.0` to `8.0` (`14.76M` FM = `534.89x` worse than `rho`) and `7/20` instances censor at `24b` (`19/20` at `28b`) [pcc:unverified]. Similarly, `V3a_apm_2` rises from `1.0` kernel (`12b`) to `18.0` (`21b`), `20.0` (`24b`), and `>= 36.0` (`28b`, `15/20` censored) [pcc:unverified].
- **Inflated-`n'` Diagnostic (`n'_infl = n' + 2` on `V3a_apm_2`):** Inflating `n'` locks median kernels at `1.0` across `12b, 15b, 18b`, strictly inflating total FM at `12b` (`7,668 -> 18,179`, `2.37x`) and `15b` (`38,118 -> 54,717`, `1.44x`) [pcc:unverified]. At `18b` (`l: 12 -> 18`), amortizing fixed kernel setup over one larger scan reduces `V3a` FM slightly (`292,549 -> 193,237`, `0.66x`), yet still performs `~N` minor checks and costs `17.82x` more FM than `rho_neg_w16` (`10,846` FM), matching Lean Theorem 27 (`R * (K_0 + c_m * M) >= 2 * N` whenever `R * M >= N`) [pcc:unverified].
- **Tradeoff Equivalence (`V2` vs `V1`, `V4` Overhead):** `V2_gesc_schur` cuts median kernels by `2.2x–4.1x` relative to `V1` at `18b..24b` (`100.5` vs `226.5` at `21b`; `268.0` vs `1109.5` at `24b`) while spending proportionally more FM per kernel, keeping total FM within `0.54x..0.80x` of `V1` (`alpha = 0.9492` vs `0.9903`) [pcc:unverified]. `V4_gd_defect` incurs the highest charged FM (`57.01M` at `21b` = `2,066x` worse than `rho`; `17/20` censored at `24b`, `20/20` at `28b`), consistent with Lean Theorem 26 (`C(36,18) > C(18,9) * 2^{17}`) [pcc:unverified].

## 4. Zero Elliptic Structural Advantage (`P4`) [pcc:unverified]

- **Time-to-First-Zero-Minor (`C-structure`):** Matched per-kernel setup parity holds within `0.5%–3.1%` across `12..21b` [pcc:unverified]. Across uncensored strata, `median FM(elliptic) / median FM(randmat)` is `0.7140 [0.4537, 1.1133]` for `V1` (`12..21b`), `0.8766 [0.5766, 1.2413]` for `V3a` (`12..24b`), and `0.8002 [0.5938, 1.0355]` pooled — all 95% bootstrap CIs contain `1.00`, confirming no curve-specific saving [pcc:unverified].
- **`16`-Kernel Zero-Minor Density Census (`1,920` Kernels Each, `12..28b`):** Across `14,955,840` total `<=2`-minor tests per arm (`12b..28b`), real elliptic left-kernel matrices yielded `187` zero minors (`148, 25, 13, 1, 0, 0`) versus `179` zero minors (`149, 23, 4, 2, 1, 0`) for uniform `GL_l(F_p)` random matrices and `184.60` expected under `sum(tested / p)` (`184.01` under `sum(tested / N)`), giving pooled elliptic/randmat density ratio `1.045` (`1.013` vs `1/p` expectation) [pcc:unverified].

## 5. Formal Lean 4 Certificates & Scope Limits

`lean/MahalanobisVeroneseMinors.lean` proves `28` zero-dependency theorems (`0 sorry`, `lake build` clean): plane-cubic Riemann–Roch dimension `choose (n' + 2) 2 - choose (n' - 1) 2 = 3 * n'` (Thms 1–3), exact parameter optimality on `12b..28b` (Thms 4–7), `[A | I_l]` / `[A | J_l]` minor complementarity (Thms 8–11), `V2` Dodgson/Schur lift (Thms 12–13), `V3` Jacobi `3x3` and `4x4` adjugate/inverse complementary minor duality (Thms 14–16), scalar recovery and `V4` defect-`2`/`3` cross-product collision soundness (Thms 17–21), finite-rung subset-coverage deficits and `V4` single-mate exponential retry barrier (Thms 22–26), charged-cost invariance under kernel inflation `R * (K_0 + c_m * M) >= 2 * N` (Thm 27), and linear-vs-`rho` crossover dominance (Thm 28) [pcc:unverified].

**Limits & Closure:** Findings are scoped to the implemented variants `V1`–`V4` on `12..28`-bit prime-order curves under `FM = M + S + I*inv` (`I in {5, 10, 40}`) and do not rule out unrelated non-minor-enumeration algebraic attacks; `LEAD-EXO-minors-guess-and-determine` is closed as `closed_obstructed` within this scope [pcc:unverified].
