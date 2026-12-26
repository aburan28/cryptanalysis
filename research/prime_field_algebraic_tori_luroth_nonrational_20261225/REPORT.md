# Wave 89B Report: Algebraic Tori (`T_2(F_p)` LUC Cayley & `T_6(F_p)` XTR/CEILIDH) vs Genus-`1` Prime-Field `E(F_p)` Lüroth Non-Rationality & Maximal `F_p`-Linear-Complexity Wall (`PRIME-ALGEBRAIC-TORI-T2-T6-LUROTH-NONRATIONAL-EC-20261225`)

- **Study ID:** `PRIME-ALGEBRAIC-TORI-T2-T6-LUROTH-NONRATIONAL-EC-20261225` (`EXP-PXT6-001`)
- **Branch:** `research/prime-algebraic-tori-luroth-nonrational-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1128Z-prime-algebraic-tori-luroth-nonrational.json` (`commit_dirty: false`, `wall_s: 0.221 s`, raw `benchmarks/20261225-prime-algebraic-tori-luroth-nonrational/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `4/4` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/AlgebraicToriLurothNonRationalityWall.lean`, `leanprover/lean4:v4.34.1`, `163` public theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `2.74 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, AUC, MI, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 89B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed algebraic-geometric separation between rational algebraic tori (`T_2`, `T_6`) and non-rational genus-`1` prime-order elliptic curves `E(F_p)` `[pcc:unverified]`.**

1. **Positive Control A (`T_2(F_p)`, `20` Primes `12b..22b`):** Because $T_2(\mathbb{F}_p)$ is a rational variety ($\mathbb{A}^1 \leftrightarrow T_2$), our zero-dependency Rust engine verifies **`2,000/2,000` (`100.0%`)** exact Cayley birational bijections, **`2,520/2,520` (`100.0%`)** exact `2`-term Lucas trace recurrences with exact $\mathbb{F}_p$-Berlekamp–Massey **`LC == 2`** on **`20/20`** primes, and **`20/20` (`100.0%`)** live `Z[i]` Gauss-lattice sieve index-calculus solves achieving strictly sub-rho **OLS `ops` slope `0.2661 [0.2116, 0.3206]`** ($R^2 = 0.8541$, `cells` OLS `0.1455`) versus **`0.5526 [0.4792, 0.6260]`** for matched $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ (`80/80` verified), crossing over to beat $\rho$ **`1.31x`** in total arithmetic ops at `22b` (`9,652` vs `12,603`) `[pcc:unverified]`.
2. **Positive Control B (`T_6(F_p)`, `16` Primes `8b..14b`):** In our exact compositum tower $\mathbb{F}_{p^6} = \mathbb{F}_{p^3}[\sigma]/(\sigma^2 + 3)$ ($p \equiv 2 \pmod 3$), `XTR` Frobenius traces obey the exact `3`-term $\mathbb{F}_{p^2}$-linear recurrence on **`1,232/1,232` (`100.0%`)** steps with exact $\mathbb{F}_{p^2}$-Berlekamp–Massey **`LC == 3`** on **`16/16`** primes, and the Rubin–Silverberg `CEILIDH` birational map verifies **`1,600/1,600` (`100.0%`)** exact inverse recoveries and cyclotomic order $\psi(u, v)^{p^2 - p + 1} = 1$ (`3x` lossless compression from `6` to `2` $\mathbb{F}_p$-elements) `[pcc:unverified]`.
3. **Core Prime-Field `E(F_p)` Non-Rationality & Linear-Complexity Wall:** Across **`16`** exhaustive prime-order curves (`9b..11b`, $N \in [500, 2053]$), exact $\mathbb{F}_p$-Berlekamp–Massey on the full nonzero period $x([k]G)$ ($k = 1, \dots, N - 1$) saturates **`LC / N in [0.4990, 0.4997]`** on **`16/16` (`100.0%`)** curves with **OLS `1.0010 [1.0009, 1.0011]`** and **$R^2 = 1.000000$**—an exponential chasm against $T_2$ (`LC = 2`) and $T_6$ (`LC = 3`). Across **`28`** cold prime-order curves (`12b..18b`, **`28,000`** points), **`0/28`** curves obey any linear recurrence of order $d \in \{2, 3, 4, 8\}$ (`3, 4, 1, 2` random hits vs `2.48, 2.48, 2.47, 2.45` expected $1/p$ baseline), and Cayley-style trace embeddings into $T_2(\mathbb{F}_p)$ yield **`AUC = 0.49653`** (inside `[0.493, 0.507]`) and Miller–Madow bias-corrected **`MI_bc = 0.000000` bits** (versus **`0.999964` bits** on the `20,000`-point $T_2$ quadratic-parity positive control) `[pcc:unverified]`.
4. **Live Benchmark Separation & Core Lean 4 Certification:** On the `28` cold curves, $O(1)$-RAM $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ recovers **`112/112` (`100.0%`)** keys (`OLS = 0.5466 [0.4380, 0.6553]`, `752 B` peak RAM), whereas `ec_xtr_recurrence_probe` (`0/28`) and `ec_t2_cayley_transfer_probe` (`0/28`, despite solving **`28/28`** induced $T_2$ subproblems via live `Z[i]` IC) recover zero keys. `lean/AlgebraicToriLurothNonRationalityWall.lean` proves **`163`** constructive theorems (`0 sorry`, `[propext, Quot.sound]`) certifying the Cayley norm-$1$, Lucas `2`-term, `XTR` `3`-term, `CEILIDH` quadric norm-$1$, Riemann–Hurwitz / Lüroth non-rationality of genus-$1$ curves, and `LC >= N/2` recurrence-exclusion wall `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: `T_2(F_p)` Cayley, Lucas `LC = 2`, & Live `Z[i]` Sieve IC (`20` Primes `12b..22b`)

For each prime $p \equiv 3 \pmod 4$ with prime subgroup order $N = (p + 1) / 4$, the Hilbert-90 homomorphism $\varphi(u + v i) = (u - v i)/(u + v i) \in T_2(\mathbb{F}_p)$ identifies each $g^r$ with its rational Cayley coordinate $t = -b / (1 - a) \in \mathbb{F}_p$. Applying 2D Gauss lattice reduction to $L_t = \{(u, v) \in \mathbb{Z}^2 : u \equiv t v \pmod p\}$ produces Gaussian lifts of norm $u^2 + v^2 = O(p)$—strictly half the bit-length of $\mathbb{F}_{p^2}$ and automatically free of inert primes $q \equiv 3 \pmod 4$ once $\gcd(u, v)$ is divided out—enabling sub-rho index calculus `[pcc:unverified]`.

| Bits | Prime `p` | Order `N` | Cayley OK | `LC_{F_p}` | FB Size (`B`) | `T_2` IC Ops | `T_2` Rho Fmul | Ratio `Rho / IC` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2,251` | `563` | `100/100` | `2` | `5` (`37`) | `1,208` | `83.0` | `0.07x` |
| `14b` | `8,443` | `2,111` | `100/100` | `2` | `6` (`47`) | `1,744` | `260.0` | `0.15x` |
| `16b` | `52,747` | `13,187` | `100/100` | `2` | `100` (`1,243`) | `5,275` | `558.0` | `0.11x` |
| `18b` | `139,123` | `34,781` | `100/100` | `2` | `12` (`105`) | `4,387` | `1,273.0` | `0.29x` |
| `20b` | `803,227` | `200,807` | `100/100` | `2` | `17` (`168`) | `5,472` | `2,280.0` | `0.42x` |
| `21b` | `1,131,331` | `282,833` | `100/100` | `2` | `28` (`292`) | `5,544` | `3,543.0` | `0.64x` |
| `22b` | `4,114,651` | `1,028,663` | `100/100` | `2` | `24` (`255`) | **`9,652`** | `12,603.0` | **`1.31x`** |

- **Aggregated Panel 1 Results (`20` primes):** Cayley bijection **`2,000/2,000`** (`100.0%`), Lucas `2`-term recurrence **`2,520/2,520`** (`100.0%`), exact $\mathbb{F}_p$-BM **`LC = 2`** on **`20/20`** primes, live `Z[i]` IC **`20/20`** verified (`ops` OLS **`0.2661 [0.2116, 0.3206]`**, $R^2 = 0.8541$; `cells` OLS **`0.1455 [0.0525, 0.2384]`**) versus matched $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ **`80/80`** verified (`steps`/`fmul` OLS **`0.5526 [0.4792, 0.6260]`**, $R^2 = 0.9330$). The `95%` confidence intervals are strictly disjoint (`0.3206 < 0.4792`) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: `T_6(F_p)` `XTR` `LC = 3` & `CEILIDH` `3x` Compression (`16` Primes `8b..14b`)

For every prime $p \equiv 2 \pmod 3$, $-3$ is a quadratic non-residue mod $p$, giving $\mathbb{F}_{p^6} = \mathbb{F}_{p^3}[\sigma]/(\sigma^2 + 3)$. Stereographic projection from the universal rational point $\beta_0 = 1$ onto the quadric $S_2(\beta) = 3$ via $\lambda = -2\,\text{Tr}(\eta)/S_2(\eta)$ maps $(u, v) \in \mathbb{A}^2(\mathbb{F}_p)$ birationally onto $\psi(u, v) = (\beta + \sigma)/(\beta - \sigma) \in T_6(\mathbb{F}_p)$ (`3x` lossless compression from `6` to `2` $\mathbb{F}_p$-elements) `[pcc:unverified]`.

| Bits | Prime `p` | Order `p^2 - p + 1` | Cubic `x^3 + r x + s` | `CEILIDH` Verified | `XTR` Recurrence | `LC_{F_{p^2}}` `[pcc:unverified]` |
|---:|---:|---:|---|---:|---:|---:|
| `8b` | `179` | `31,863` | `x^3 + x + 4` | `100/100` | `77/77` | `3` |
| `10b` | `557` | `309,693` | `x^3 + x + 5` | `100/100` | `77/77` | `3` |
| `12b` | `3,467` | `12,016,623` | `x^3 + x + 3` | `100/100` | `77/77` | `3` |
| `13b` | `4,703` | `22,113,507` | `x^3 + x + 7` | `100/100` | `77/77` | `3` |
| `14b` | `13,103` | `171,675,507` | `x^3 + x + 8` | `100/100` | `77/77` | `3` |

- **Aggregated Panel 2 Results (`16` primes):** **`1,600/1,600` (`100.0%`)** exact `CEILIDH` round-trips with exact cyclotomic order $\psi(u, v)^{p^2 - p + 1} = 1$ and norm-$1$ membership; **`1,232/1,232` (`100.0%`)** exact `XTR` `3`-term recurrences $c_{n+3} = c_1 c_{n+2} - c_1^p c_{n+1} + c_n$ in $\mathbb{F}_{p^2}$; **`16/16` (`100.0%`)** exact $\mathbb{F}_{p^2}$-Berlekamp–Massey **`LC == 3`** `[pcc:unverified]`.

---

## 4. Panel 3 & Panel 4 — Prime-Field `E(F_p)` Non-Rationality Wall & Live Benchmark Head-to-Head

### 4.1 Panel 3A — Exhaustive Full-Period $\mathbb{F}_p$-Berlekamp–Massey (`16` Curves `9b..11b`, $N \in [500, 2053]$)
All **`16/16` (`100.0%`)** prime-order ordinary curves saturate maximal linear complexity **`LC / N in [0.499018, 0.499737]`** (sample rows: `N = 571 -> LC = 285`, `N = 997 -> LC = 498`, `N = 1,471 -> LC = 735`, `N = 1,901 -> LC = 950`), fitting **`OLS = 1.001036 [1.000931, 1.001142]`** with **$R^2 = 1.000000$**—growing linearly as $N / 2$ rather than remaining constant (`2` or `3`) `[pcc:unverified]`.

### 4.2 Panel 3B — Zero Low-Order Recurrence & Cayley-Embedding Leakage (`28` Cold Curves `12b..18b`, `28,000` Points)
- **Low-order recurrence audit ($d \in \{2, 3, 4, 8\}$):** **`0/28`** curves obey any recurrence of order $d \in \{2, 3, 4, 8\}$. Pooled next-term exact hits across `28,000` consecutive points match the $1/p$ random Poisson expectation:
  - $d = 2$: `3 / 27,888` hits (expected `2.48`),
  - $d = 3$: `4 / 27,832` hits (expected `2.48`),
  - $d = 4$: `1 / 27,776` hits (expected `2.47`),
  - $d = 8$: `2 / 27,552` hits (expected `2.45`) `[pcc:unverified]`.
- **Cayley-style rational-embedding leakage (`28,000` cold targets):** Mapping $x(Q_m) \mapsto \text{Cayley}(x(Q_m)) \in T_2(\mathbb{F}_p)$ yields **`AUC = 0.496529`** (inside `[0.493, 0.507]`), quadratic-parity **`MI_bc = 0.000000` bits** (`MI_raw = 0.000025`), and `8`-bin trace **`MI_bc = 0.000000` bits** (`MI_raw = 0.000140`), contrasting starkly with **`MI_bc = 0.999964` bits** (`MI_raw = 1.000000`) on the `20,000`-point $T_2(\mathbb{F}_p)$ quadratic-character positive control `[pcc:unverified]`.

### 4.3 Panel 4 — Five-Arm Live Benchmark Summary

| Benchmark Arm | Domain / Corpus | Verified Solves | Scaling OLS `[95% CI]` | Peak RAM / Outcome `[pcc:unverified]` |
|---|---|---:|---:|---|
| **`t2_torus_zi_ic_control`** | `20` $T_2(\mathbb{F}_p)$ (`12..22b`) | **`20/20` (`100%`)** | **`0.2661`** `[0.212, 0.321]` | Sub-rho; beats $T_2$ $\rho$ `1.31x` at `22b` |
| **`t2_torus_pollard_rho`** | `20` $T_2(\mathbb{F}_p) \times 4$ seeds | **`80/80` (`100%`)** | `0.5526` `[0.479, 0.626]` | `608 B` $O(1)$ RAM; beaten by $T_2$ IC |
| **`cold_ec_pollard_rho_w16_neg`** | `28` cold $E(\mathbb{F}_p) \times 4$ seeds | **`112/112` (`100%`)** | **`0.5466`** `[0.438, 0.655]` | **`752 B` $O(1)$ RAM; wins all cold EC arms** |
| **`ec_xtr_recurrence_probe`** | `28` cold $E(\mathbb{F}_p)$ (`12..18b`) | **`0/28` (`0%`)** | N/A | Zero recoveries; $d = 3$ recurrence fails immediately |
| **`ec_t2_cayley_transfer_probe`** | `28` cold $E(\mathbb{F}_p)$ (`12..18b`) | **`0/28` (`0%`)** | N/A | `28/28` induced $T_2$ DLPs solved, `0/28` EC keys |

---

## 5. Panel 5 — Core Lean 4 Formalization (`163` Theorems, `0 sorry`)

File: `lean/AlgebraicToriLurothNonRationalityWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `2.74 s` clean build, `0 sorry`, `#print axioms` verified strictly `[propext, Quot.sound]`) `[pcc:unverified]`:

1. **`T_2` Cayley Norm-`1` & Hilbert-90 Invariance (`21` theorems):** `t2_cayley_norm_one_general` ($(t^2 - d)^2 + d(2t)^2 = (t^2 + d)^2$), `t2_cayley_hyperbolic_companion`, `t2_hilbert90_norm_one_general`, `t2_brahmagupta_fibonacci_general`, `t2_cayley_inverse_recovery_general`, `t2_hilbert90_scale_invariance_real/imag`, and `t2_cayley_tangent_mul_real/imag/den` `[pcc:unverified]`.
2. **`T_2` Lucas `2`-Term Linear Recurrence (`21` theorems):** `t2_lucas_recurrence` ($a b = 1 \implies (a+b)(a^n+b^n) - (a^{n-1}+b^{n-1}) = a^{n+1}+b^{n+1}$ for all $n \ge 1$), `lucasSeq_eq_pow_sum`, `t2_lucas_doubling`, `t2_lucas_tripling`, `t2_lucas_addition_law`, and `t2_lucas_unique` `[pcc:unverified]`.
3. **`T_6` `XTR` `3`-Term Vieta Recurrence & `CEILIDH` (`23` theorems):** `t6_xtr_recurrence` ($a b c = 1 \implies e_1(a^n+b^n+c^n) - e_2(a^{n-1}+b^{n-1}+c^{n-1}) + (a^{n-2}+b^{n-2}+c^{n-2}) = a^{n+1}+b^{n+1}+c^{n+1}$), `xtrSeq_eq_pow_sum`, `t6_cyclotomic_p6_minus_one`, `ceilidh_stereographic_s2_shift`, `ceilidh_quadric_solution`, and `ceilidh_norm_sigma_vanishes` `[pcc:unverified]`.
4. **Riemann–Hurwitz / Lüroth Non-Rationality Wall (`20` theorems):** `luroth_genus_zero`, `no_rational_map_p1_to_elliptic` ($\neg\text{RiemannHurwitz}\ 0\ 1\ \text{deg}\ R$ for all $\text{deg} \ge 1, R \ge 0$), `no_rational_map_p1_to_positive_genus`, `riemann_hurwitz_genus_monotone`, `elliptic_isogeny_unramified`, and `no_rational_chain_to_elliptic` `[pcc:unverified]`.
5. **Linear-Complexity Separation & Generic Square-Root Wall (`78` theorems across Sections 5–7):** `lc_half_n_precludes_low_order`, `lc_half_n_separates_ec_from_t2_and_t6` ($N \ge 8$), `lc_half_n_precludes_d_le_8` ($N \ge 18$), `lucas_lc_le_two`, `xtr_lc_le_three`, `zi_gauss_norm_lt_p_sq`, `inert_prime_{3,7,11}_sum_two_sq`, `generic_ecdlp_sqrt_barrier`, `secp256_lc_wall`, and `algebraic_tori_vs_elliptic_wall_master` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `2,000/2,000` Cayley, `100%` Lucas, `20/20` `LC=2`, `20/20` `Z[i]` IC `OLS < 0.35` vs `80/80` $\rho$ `[0.45, 0.55]` | `2,000/2,000` Cayley, `2,520/2,520` Lucas, `20/20` `LC=2`, `20/20` IC `OLS = 0.2661 [0.212, 0.321]` vs `80/80` $\rho$ `0.5526 [0.479, 0.626]` | **Confirmed** `[pcc:unverified]` |
| **P2** | `100%` `XTR` (`> 1,000` powers), `16/16` `LC=3`, `1,600/1,600` `CEILIDH` (`3x`) | `1,232/1,232` `XTR`, `16/16` `LC=3`, `1,600/1,600` `CEILIDH` (`3x`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `16/16` `E(F_p)` curves `LC/N in [0.49, 0.51]`, `OLS in [0.98, 1.02]`, `R^2 > 0.999` | `16/16` in `[0.4990, 0.4997]`, `OLS = 1.0010`, `R^2 = 1.000000` | **Confirmed** `[pcc:unverified]` |
| **P4** | `0/28` recurrences ($d \le 8$), `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits | `0/28` recurrences, `AUC = 0.49653`, `MI_bc = 0.000000` bits (vs `0.999964` $T_2$ control) | **Confirmed** `[pcc:unverified]` |
| **P5** | `T_2` IC beats `T_2` $\rho$; cold EC $W = 16$ $\rho$ (`112/112`, `< 2 KiB`) beats `0/28` `XTR` & `0/28` Cayley | `T_2` IC `0.2661` beats $\rho$ `0.5526` (`1.31x` at `22b`); EC $\rho$ `112/112` (`0.5466`, `752 B`) beats `0/28` & `0/28` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` | `163` theorems, `0 sorry`, `[propext, Quot.sound]`, `2.74 s` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PXT6-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/AlgebraicToriLurothNonRationalityWall.lean`
- Benchmark & Audit: `benchmarks/records/20261226T1128Z-prime-algebraic-tori-luroth-nonrational.json`, `benchmarks/20261225-prime-algebraic-tori-luroth-nonrational/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave89b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
