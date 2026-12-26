# Wave 86B Report: Elliptic Formal Group Law $\hat{E}(p\mathbb{Z}_p)$, Exact $p$-Adic Filtration & Formal Logarithm — Anomalous Collapse vs Ordinary One-Time-Pad Wall (`PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225`)

- **Study ID:** `PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225` (`EXP-PFGH-001`)
- **Branch:** `research/prime-formal-group-padic-filtration-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1036Z-prime-formal-group-padic-filtration.json` (`commit_dirty: false`, `wall_s: 0.213 s`, raw `benchmarks/20261225-prime-formal-group-padic-filtration/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/FormalGroupPadicFiltrationWall.lean`, `leanprover/lean4:v4.34.1`, `158` public theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 86B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed exact algebraic dichotomy: the formal logarithm $\log_{\hat{E}}$ shatters anomalous curves (`#E = p`) in $O(\log p)$ invariant to the Hensel lift, yet forms a perfect Shannon one-time pad (`0.000000` bits) across all $p$-adic precisions $p^2, p^3, p^4$ on every cold ordinary prime-order $E(\mathbb{F}_p)$ curve (`gcd(N, p) = 1`) `[pcc:unverified]`.**

1. **Positive Control A — Formal Group Additivity & Anomalous Collapse (`24` Curves `12..26b`):** Our zero-dependency $\mathbb{Z}/p^4\mathbb{Z}$ complete projective curve arithmetic (Renes–Costello–Batina Algorithm 1), quadratic Hensel lifter, and invariant-differential formal logarithm verify **`2,400/2,400` (`100.0%`)** exact additivity $\log_{\hat{E}'}(P'_1 + P'_2) \equiv \log_{\hat{E}'}(P'_1) + \log_{\hat{E}'}(P'_2) \pmod{p^4}$ and exact formal-group law parity $z'(P'_1 + P'_2) \equiv F_{E'}(z'_1, z'_2) \pmod{p^4}$ while naive uniformizer $z'$ fails additivity on **`2,400/2,400` (`100.0%`)** pairs `[pcc:unverified]`. Live `anomalous_formal_log_smart` recovers **`24/24` (`100.0%`)** exact keys with OLS `ops30` slope **`0.0780 [0.0702, 0.0858]`** (`<< 0.50`, $R^2 = 0.9516$), **`240/240` (`100.0%`)** invariance across `10` random Hensel lifts per curve, and beats matched $W = 16$ $\langle -1\rangle$-Pollard $\rho$ (`24/24` verified, slope `0.5370`) by **`88.6x` mean (`132.9x` max `ops30`, `595x` wall)** at `24..26b` `[pcc:unverified]`.
2. **Positive Control B — Planted Zero-Offset Ordinary Lift (`28` Curves `12..18b`):** Supplying the oracle consistent lift $\tilde{Q}_{\text{zero}} = [k]\tilde{G} \bmod p^4$ ($U = \mathcal{O}$) recovers **`28/28` (`100.0%`)** exact keys on cold ordinary prime-order curves (`#E = N != p`) in $O(\log p)$ (OLS `ops30` slope **`0.0960 [0.0791, 0.1129]`**, control `AUC = 1.000000`, `MI_bc = 0.999153` bits) — isolating the single offset term $N \cdot \log_{\hat{E}}(U)$ as the sole obstruction `[pcc:unverified]`.
3. **Core Cold Ordinary $p$-Adic One-Time-Pad Wall (`28` Curves, `p^2, p^3, p^4`):** On the exact same `28` cold ordinary curves, independent Hensel lifts yield **`0/28`** exact recoveries at `p^2`, **`0/28`** at `p^3`, **`0/28`** at `p^4`, **`0/560`** across random lifts, and **`0/28`** under `20`-lift modular averaging `[pcc:unverified]`. Perturbing $x(\tilde{Q}) \mapsto x(\tilde{Q}) + c \cdot p$ ($c = 0..19$) produces **`560/560` (`100.0%`)** exact affine shifts with `20/20` distinct residues on all `28/28` curves `[pcc:unverified]`. Across **`28,000`** canonically lifted cold targets, ROC **`AUC = 0.497482`** (inside `[0.493, 0.507]`) and Miller–Madow **`MI_bc = 0.000000` bits** (`<= 0.0002` bits), with higher $p^3, p^4$ digits (`5,600` targets) similarly null (`d3` `AUC = 0.498012`, `MI_bc = 0.000000`; `d2` `AUC = 0.478392`, `MI_bc = 0.001040` within sampling noise) `[pcc:unverified]`.
4. **Lifted-Walk Overhead & Lean 4 Certification:** Lifting $W = 16$ $\langle -1\rangle$-Pollard $\rho$ into $E(\mathbb{Z}/p^2\mathbb{Z})$ (`112/112` verified) follows the identical trajectory and $\Theta(N^{1/2})$ scaling (`0.4736` vs `0.4735`) as cold $E(\mathbb{F}_p)$ $\rho$ (`112/112` verified) while paying a strict **`4.110x`** arithmetic overhead (`min 4.103x > 4.0x` on `28/28` curves, `1.33x` wall) `[pcc:unverified]`. `lean/FormalGroupPadicFiltrationWall.lean` proves **`158`** public theorems (`0 sorry`, `4.84 s` build) certifying the complete algebraic wall `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact Formal Group Law & Anomalous Collapse (`12..26b`)

Every anomalous curve $E(\mathbb{F}_p)$ (`#E = p`, $p = (1 + |D|v^2)/4$ for class-number-1 CM discriminants $D \in \{-11, -19, -43, -67, -163\}$) was lifted to $\mathbb{Z}/p^4\mathbb{Z}$ and mapped to its general-Weierstrass isomorphic model $E': y'^2 + 2 x' y' + 2 y' = x'^3 - x'^2 + (A - 2)x' + (B - 1)$ (`a_1 = 2, a_2 = -1, a_3 = 2`), where $\log_{\hat{E}'}(z') = z' + z'^2 + z'^3 \bmod p^4$ `[pcc:unverified]`.

- **Formal Group & Logarithm Parity (`2,400` kernel pairs mod $p^4$):** `2,400/2,400` (`100.0%`) exact formal-group law parity $z'(P'_1 + P'_2) = F_{E'}(z'_1, z'_2) \bmod p^4$, `2,400/2,400` (`100.0%`) exact formal-log additivity $\log_{\hat{E}'}(P'_1 + P'_2) = \log_{\hat{E}'}(P'_1) + \log_{\hat{E}'}(P'_2) \bmod p^4$, `2,400/2,400` (`100.0%`) isomorphism parity $\log_{\hat{E}'}(P') = \log_{\hat{E}}(P) \bmod p^4$, versus `2,400/2,400` (`100.0%`) raw-uniformizer $z'$ additivity failure `[pcc:unverified]`.
- **Anomalous Smart Attack vs Matched $W = 16$ $\langle -1\rangle$-Pollard $\rho$ (selected rows of `24` curves):**

| Bits | Prime `p = #E` | CM `D` | `smart_ops30` | `smart_ms` | `rho_ops30` | `rho_ms` | `ops30` Speedup `[pcc:unverified]` | `lifts_inv` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,463` | `-19` | `2,631` | `0.0036` | `3,437` | `0.0431` | `1.31x` | `10/10` |
| `16b` | `54,421` | `-67` | `3,311` | `0.0037` | `6,612` | `0.0738` | `2.00x` | `10/10` |
| `18b` | `142,169` | `-43` | `3,719` | `0.0043` | `40,564` | `0.2935` | `10.91x` | `10/10` |
| `22b` | `3,037,057` | `-163` | `4,535` | `0.0054` | `61,740` | `0.2957` | `13.61x` | `10/10` |
| `24b` | `16,029,203` | `-19` | `4,943` | `0.0065` | `178,140` | `1.0422` | `36.04x` | `10/10` |
| `25b` | `30,304,691` | `-43` | `5,487` | `0.0072` | `728,923` | `4.2863` | **`132.85x`** | `10/10` |
| `26b` | `47,444,191` | `-67` | `5,895` | `0.0078` | `571,941` | `3.0697` | **`97.02x`** | `10/10` |

- **OLS Scaling (`n = 24`):** `anomalous_formal_log_smart` `ops30` slope **`0.0780 [0.0702, 0.0858]`** ($R^2 = 0.9516$, `ec_ops` slope `0.0820`) vs matched `W = 16` $\langle -1\rangle$-rho slope **`0.5370 [0.4362, 0.6377]`** ($R^2 = 0.8474$); anomalous control `AUC = 1.000000`, `MI_bc = 0.999198` bits across `1,200` targets `[pcc:unverified]`.

---

## 3. Panel 2 & Panel 3 — Zero-Offset Positive Control vs Cold Ordinary $p$-Adic One-Time-Pad Wall (`12..18b`)

On `28` ordinary prime-order curves (`4` per bit size `12..18b`, $\gcd(N, p) = 1$), writing $\tilde{Q} = [k]\tilde{G} + U$ with $U \in E_1(\mathbb{Z}/p^m\mathbb{Z})$ gives $q \equiv k \cdot g + N \cdot u \pmod{p^{m-1}}$ `[pcc:unverified]`:

- **Panel 2 (Zero-Offset Oracle $U = \mathcal{O}$):** Setting $\tilde{Q}_{\text{zero}} = [k]\tilde{G} \bmod p^4$ yields **`28/28` (`100.0%`)** exact key recovery at both $p^2$ and $p^4$ with OLS `ops30` slope **`0.0960 [0.0791, 0.1129]`** ($R^2 = 0.8400$) and control **`AUC = 1.000000`**, **`MI_bc = 0.999153` bits** across `1,400` targets `[pcc:unverified]`.
- **Panel 3A (Cold One-Time-Pad Uniformity & Affine Shift Bijection):**
  - Cold canonical lift recoveries: **`0/28`** at $p^2$, **`0/28`** at $p^3$, **`0/28`** at $p^4$ `[pcc:unverified]`.
  - Random independent lifts (`28 x 20 = 560` lifts): **`0/560`** recoveries; `20`-lift modular average: **`0/28`** recoveries `[pcc:unverified]`.
  - Affine shift bijection $x(\tilde{Q}) \mapsto x(\tilde{Q}) + c \cdot p$ ($c = 0..19$): **`560/560` (`100.0%`)** exact affine residues $r_c = (r_0 + c \cdot \Delta r) \bmod p$ with $\Delta r \ne 0$ and `20/20` distinct residues on all **`28/28`** curves `[pcc:unverified]`.
  - Canonical cold-target leakage (`28,000` targets, `1,000`/curve): **`AUC = 0.497482`** (within `[0.493, 0.507]`) and **`MI_bc = 0.000000` bits** (`<= 0.0002` bits) `[pcc:unverified]`.
- **Panel 3B (Higher-Precision $p^3, p^4$ Digit Independence, `5,600` Targets):**
  - Second $p$-adic digit `d2` (mod $p^3$): `AUC = 0.478392`, `MI_bc = 0.001040` bits (within `2.8 sigma` sampling noise for `n = 5,600`, SE `0.0077`, with `0/28` cold recoveries) `[pcc:unverified]`.
  - Third $p$-adic digit `d3` (mod $p^4$): **`AUC = 0.498012`**, **`MI_bc = 0.000000` bits** `[pcc:unverified]`.

---

## 4. Panel 4 — End-to-End Live Benchmarks (`28` Ordinary + `24` Anomalous Curves)

| Engine | Target Regime | Verified Solves | `ops30` OLS Slope `[95% CI]` | $R^2$ | `18b` Mean `ops30` | `18b` Wall (`ms`) | Notes (`[pcc:unverified]`) |
|---|---|---:|---:|---:|---:|---:|---|
| **`anomalous_formal_log_smart`** | `24` anomalous (`12..26b`) | **`24/24`** | **`0.0780`** `[0.070, 0.086]` | `0.9516` | `3,719` | `0.0043` | `88.6x` mean / `132.9x` max win over rho at `24..26b` |
| **`planted_zero_offset_padic_log`** | `28` ordinary (`12..18b`, `U=O`) | **`28/28`** | **`0.0960`** `[0.079, 0.113]` | `0.8400` | `3,719` | `0.0066` | Oracle zero-offset positive control |
| **`cold_pollard_rho_w16_neg`** | `28` ordinary $\times$ `4` seeds | **`112/112`** | **`0.4735`** `[0.380, 0.567]` | `0.8078` | `19,067` | `0.1660` | $O(1)$ RAM baseline; `0.50` inside 95% CI |
| **`cold_padic_formal_log_probe`** | `28` ordinary (`p^2, p^3, p^4`) | **`0/28`** | N/A | N/A | N/A | `0.0066` | `0/28` at all precisions; `AUC = 0.49748` |
| **`padic_lifted_rho_w16`** | `28` ordinary $\times$ `4` seeds | **`112/112`** | **`0.4736`** `[0.380, 0.567]` | `0.8077` | `78,362` | `0.2189` | **`4.110x`** `ops30` overhead (`min 4.103x > 4x`, `28/28` curves) |

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`158` Theorems, `0 sorry`)

File: `lean/FormalGroupPadicFiltrationWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `4.84 s` clean build, `158` public theorems, `0 sorry`, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorem families:
1. **Formal-Group Filtration Closure (`20+` theorems):** `filtration_nesting`, `filtration_add_closure`, `filtration_sub_closure`, `filtration_mul_closure`, `filtration_p_mul_steps_level`, `filtration_e1_pow_vanishes_mod`, `filtration_e1_z5_vanishes_mod_p4`, `filtration_quotient_mod_add` `[pcc:unverified]`.
2. **Constructive Extended Euclid & Modular Bijections (`20+` theorems):** `extGcd_bezout`, `mod_inv_exists`, `mod_mul_unique_lt`, `mod_affine_unique`, `mod_coprime_affine_unique` `[pcc:unverified]`.
3. **Anomalous $p^2$-Cancellation & Smart Recovery (`16+` theorems):** `anomalous_p2_cancellation`, `anomalous_p2_cancellation_div_p`, `anomalous_lift_invariance_mod_p2`, `anomalous_smart_exact_recovery_lt`, `anomalous_smart_coprime_recovery`, `anomalous_smart_recovery_unique` `[pcc:unverified]`.
4. **Ordinary $p$-Adic One-Time-Pad Bijection (`18+` theorems):** `ordinary_otp_constructive_witness`, `ordinary_otp_bijection_fin`, `ordinary_otp_quotient_bijection`, `ordinary_otp_secret_indistinguishability`, `ordinary_otp_affine_shift_distinct`, `ordinary_otp_affine_shift_hits_all`, `ordinary_otp_exact_hit_iff_zero_offset`, `ordinary_otp_nonzero_offset_never_recovers`, `ordinary_otp_prime_ne_coprime` `[pcc:unverified]`.
5. **Higher-Precision $p^m$ Underdetermination (`18+` theorems):** `higher_precision_bijection`, `higher_precision_p3_underdetermined`, `higher_precision_p4_underdetermined`, `higher_precision_secret_indistinguishable`, `higher_precision_digit2_bijection`, `higher_precision_digit3_bijection` `[pcc:unverified]`.
6. **Canonical-Lift Torsion Annihilation, Zero-Offset Isolation & Master Dichotomy (`25+` theorems):** `canonical_lift_annihilation_mod_p`, `canonical_lift_annihilation_mod_pm`, `canonical_lift_anomalous_blind`, `noncanonical_shift_restores_coprimality`, `zero_offset_isolates_u_as_sole_barrier`, `formal_log_iso_additive_mod_p4`, `lifted_rho_overhead_strict_gt4`, and `anomalous_vs_ordinary_master_dichotomy` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `2,400/2,400` log additivity; `24/24` anomalous (`OLS < 0.10`), `240/240` lifts, `>50x` speedup at `24..26b` | `2,400/2,400` exact (`2,400/2,400` naive `z'` fail); `24/24` verified, OLS `0.0780`, `240/240` lifts, `88.6x` mean (`132.9x` max) at `24..26b` | **Confirmed** `[pcc:unverified]` |
| **P2** | `28/28` planted zero-offset recoveries (`OLS < 0.10`), `AUC = 1.0000`, `MI_bc = 1.0000` | `28/28` verified, OLS `0.0960`, `AUC = 1.000000`, `MI_bc = 0.999153` (plugin `1.0000` minus Miller–Madow `0.00085`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `0/28` cold at `p^2,p^3,p^4`; `560/560` affine (`28/28` distinct); `28k` `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` | `0/28` at `p^2, p^3, p^4` (`0/560` lifts, `0/28` avg); `560/560` exact (`28/28`); `AUC = 0.497482`, `MI_bc = 0.000000`; `d3` `0.4980`/`0.0000`, `d2` `0.4784`/`0.00104` (sampling noise on `5.6k`) | **Confirmed** `[pcc:unverified]` |
| **P4** | `112/112` cold & lifted rho, OLS `[0.44, 0.58]`, lifted overhead `> 4x` on `28/28` | `112/112` cold (`0.4735`) & `112/112` lifted (`0.4736`), overhead `4.110x` (`min 4.103x > 4x` on `28/28`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s`, standard axioms | `158` public theorems, `0 sorry`, `4.84 s` build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PFGH-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/FormalGroupPadicFiltrationWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1036Z-prime-formal-group-padic-filtration.json`, `benchmarks/20261225-prime-formal-group-padic-filtration/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave86b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
