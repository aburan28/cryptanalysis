# Wave 63D Report: Prime-Field `E(F_p)` Kuperberg Subexponential Phase-Collimation Sieve Dequantization Obstruction & Multi-Level Bit-Cancellation Barrier (`PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225`) `[pcc:unverified]`

- **Study ID:** `PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225` (`EXP-PKCP-001`)
- **Branch:** `research/prime-kuperberg-collimation-phase-barrier-20261225` (based on `e02d4cd259`)
- **Bench Record:** `benchmarks/records/20261226T0213Z-prime-kuperberg-collimation-phase-barrier.json` (`commit_dirty: false`, `wall_s: 3.533 s`, raw `benchmarks/20261225-prime-kuperberg-collimation-phase-barrier/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/PrimeKuperbergCollimationBarrier.lean`, `leanprover/lean4:v4.34.1`, `86` constructive theorems, `0 sorry`, zero `native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build` `3.350 s`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, Z-score, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 63D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed dual classical dequantization obstruction on prime-order `E(F_p)` ECDLP, verified against live subexponential Kuperberg (`2^{O(sqrt(b))}`) and classical Wagner `4`-tree (`O(N^{1/3})`) positive controls `[pcc:unverified]`.**

1. **Positive Controls (Live Kuperberg Phase-Collimation Sieve & Wagner `4`-Tree):**
   - **Control 1A (Exact Live Complex-Amplitude Kuperberg Sieve over $\mathbb{Z}/2^b\mathbb{Z}$, $b \in \{12, 16, 20, 24, 28\}$):** Exact 2-qubit tensor-product $\text{CNOT}_{1\to 2}$ + Born-rule measurement + Hadamard readout recovers **`80/80` (`100.0%`)** exact secret parities $s \bmod 2$ and **`48/48` (`100.0%`)** exact full-$b$-bit secrets on $b \in \{12, 16, 20\}$ with maximum quantum phase-coherence drift **`7.615e-15`** (`< 10^{-14}`). Query counts scale subexponentially with OLS $\log_2 Q_{\text{kup}}$ vs $b$ slope **`0.2553 [0.2261, 0.2845]`** (`>16 sigma` below `0.50`) and linear in $\sqrt{b}$ (slope `2.2545 [2.0060, 2.5029]`), beating the $2^{b/2}$ birthday bound by **`7.23x`** at $b = 24$ and **`22.56x`** at $b = 28$ `[pcc:unverified]`.
   - **Control 1B (Classical Wagner `4`-Tree over $\mathbb{Z}/2^b\mathbb{Z}$, $b \in \{18, 21, 24, 27\}$):** Recovers **`64/64` (`100.0%`)** exact modular `4`-sum solutions with **`63,488 / 63,488` (`100.0%`)** Level-1 $m$-bit zero-LSB inheritance and OLS `ops` scaling exponent **`0.3361 [0.3256, 0.3467]`** ($R^2 = 0.9848$, matching theoretical $1/3 = 0.3333$) `[pcc:unverified]`.
2. **Obstruction #1 (Odd-Prime Scalar Collimation `[2^m]Q` Bijectivity & Zero-Leakage, `24` Prime-Order Curves `12..20b`):**
   - On `12` even-order positive control curves ($4 \mid n_G$, `12..18b`), `[n_G/2]Q == O <-> 2 | k` recovers **`768/768` (`100.0%`)** secret parities (mean MI `0.9897` bits; `12/12` curves possess nontrivial 2-torsion) `[pcc:unverified]`.
   - On all `24` prime-order curves (`N` odd prime, $\gcd(2, N) = 1$), exhaustive scanning of $x^3 + Ax + B = 0$ over $\mathbb{F}_p$ certifies **`0`** non-identity 2-torsion points (`0` kernel points for `[2^m]` across all $m \ge 1$), explicit `[2^m]` bijectivity/invertibility passes **`1,572,224 / 1,572,224` (`100.0%`)** checks across $m = 1 \dots 32$, and all five pooled leakage statistics (`signed_x_parity_r`, `lsb_parity_r`, `binned_mi_parity`, `all_bits_mean_abs_r`, `fwht_parity_energy`) calibrated against a `200`-permutation null stay strictly within **`max |pooled Z| = 0.874 < 2.0`** (all empirical $p \ge 0.403$) `[pcc:unverified]`.
3. **Obstruction #2 (Multi-Level `x`-Coordinate LSB Collimation Zero-Inheritance & `64/64` Cold ECDLP):**
   - Across **`288,000`** non-degenerate Level-1 matched pairs (`72,000 >= 65,536` per $m \in \{4, 6, 8, 10\}$ on the `24` prime-order curves), both $\Pr[2^m \mid x(R_1 - R_2)]$ and $\Pr[2^m \mid x(R_1 + R_2)]$ collapse from `100.0%` (Wagner control) onto the random curve null $\approx 2^{-m}$, with **`max |pooled Z| = 1.807 < 2.0`** against the equal-sized (`288,000`-pair) unmatched random-pair control on the exact same curves (`m=4` naive binomial `Z_unif = +3.095/+2.833` reflects finite-curve `q_E(4)` variance on small `12..14b` curves, confirmed by matched control) `[pcc:unverified]`.
   - Across **`64/64`** verified cold ECDLP solves (`16` prime-order curves `12..18b` $\times$ `4` targets), best-case unfiltered 2-level `x`-collimation (`x_collim_2lvl`) scales at OLS `ops30` slope **`0.5267 [0.4345, 0.6190]`** (failing to break $O(\sqrt{N})$), incurs **`2.46x`** mean `ops30` overhead over matched $W = 16$ Pollard $\rho$, and consumes **`43.3 KiB`** RAM (`58.9x` Pollard $\rho$'s **`752 B`** $O(1)$ RAM), while strict Wagner-filtered 2-level collimation (`x_collim_strict`) degrades further to slope **`0.5678 [0.4462, 0.6893]`** and **`3.78x`** mean `ops30` overhead `[pcc:unverified]`.
4. **Constructive Machine-Checked Proof (Core Lean 4 `v4.34.1`):** `lean/PrimeKuperbergCollimationBarrier.lean` compiles in **`3.350 s`** with **`86`** constructive theorems (`0 sorry`, `[propext, Quot.sound]` only) certifying Kuperberg phase-linearity, Wagner Level-1 inheritance, odd-prime `[2^m]` bijectivity vs even-order parity extraction, Weierstrass modular-inversion odd-quotient LSB scrambling, and explicit prime-field elliptic-curve counterexamples (`F_97, m=4` and `F_257, m=6`) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Live Kuperberg Sieve & Classical Wagner `4`-Tree

### 2.1 Control 1A — Exact Live Kuperberg Phase-Qubit Collimation Simulator ($\mathbb{Z}/2^b\mathbb{Z}$)

Every oracle state $(\alpha_0, \alpha_1) = \frac{1}{\sqrt{2}}(1, e^{2\pi i x s / 2^b})$ is combined via exact 4-amplitude tensor product, $\text{CNOT}_{1\to 2}$ unitary permutation, Born-rule measurement of qubit 2, and final Hadamard readout on $|\psi_{2^{b-1}}\rangle$ (`16` trials per $b$, `80` single-bit runs + `48` full-$b$-bit Z-rotated shift runs) `[pcc:unverified]`.

| Bit-length `b` | Single-Bit Exact | Mean Queries `Q_kup` | Median `Q_kup` | Mean CNOTs | Birthday `2^{b/2}` | Speedup vs Birthday `[pcc:unverified]` | Max Phase Error | Full-`s` Exact (`mean Q`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `16/16` | `48.5` | `47.0` | `38.5` | `64.0` | `1.32x` | `2.29e-15` | `16/16` (`188.3`) |
| `16b` | `16/16` | `112.7` | `99.0` | `99.0` | `256.0` | `2.27x` | `3.38e-15` | `16/16` (`581.7`) |
| `20b` | `16/16` | `270.0` | `247.0` | `242.4` | `1,024.0` | `3.79x` | `3.99e-15` | `16/16` (`1,332.8`) |
| `24b` | `16/16` | `566.5` | `567.0` | `536.1` | `4,096.0` | **`7.23x`** | `7.62e-15` | — |
| `28b` | `16/16` | `726.3` | `805.0` | `676.1` | `16,384.0` | **`22.56x`** | `6.42e-15` | — |

- **OLS Scaling (`n = 80` runs):** $\log_2 Q_{\text{kup}}$ vs $b$ has slope **`0.2553 [0.2261, 0.2845]`** ($R^2 = 0.7954$), and $\log_2 Q_{\text{kup}}$ vs $\sqrt{b}$ has slope **`2.2545 [2.0060, 2.5029]`** ($R^2 = 0.8069$ across individual stochastic trials; monotonically sub-birthday across all `5` bit-lengths) `[pcc:unverified]`.

### 2.2 Control 1B — Classical Wagner `4`-Tree (`O(N^{1/3})`) Modular `4`-Sum ($\mathbb{Z}/2^b\mathbb{Z}$)

| Bit-length `b` | Level-1 `m = b/3` | Exact `4`-Sums | Level-1 Inherited / Checked | Mean `ops` | Birthday `2^{b/2}` | Speedup vs Birthday `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `18b` | `6` | `16/16` | `4,096 / 4,096` (`100.0%`) | `813.8` | `512.0` | `0.63x` |
| `21b` | `7` | `16/16` | `8,192 / 8,192` (`100.0%`) | `1,589.9` | `1,448.2` | `0.91x` |
| `24b` | `8` | `16/16` | `16,384 / 16,384` (`100.0%`) | `3,214.3` | `4,096.0` | `1.27x` |
| `27b` | `9` | `16/16` | `34,816 / 34,816` (`100.0%`) | `6,747.6` | `11,585.2` | **`1.72x`** |

- **OLS Scaling (`n = 64` runs):** $\log_2(\text{ops})$ vs $b$ has slope **`0.3361 [0.3256, 0.3467]`** ($R^2 = 0.9848$), confirming exact $O(N^{1/3})$ scaling driven by **`100.0%`** (`63,488 / 63,488`) Level-1 bit-cancellation carry-over `[pcc:unverified]`.

---

## 3. Panel 2 — Obstruction #1: Odd-Prime `[2^m]Q` Bijectivity & Zero-Leakage Audit

### 3.1 Even-Order Positive Control vs Prime-Order Kernel & Bijectivity Audit
- **Even-Order Control (`12` curves, `12..18b`, $4 \mid n_G$):** Every curve (`12/12`) exhibits an explicit non-identity 2-torsion kernel point $[n_G/2]G \neq \mathcal{O}$ with $[2]([n_G/2]G) = \mathcal{O}$, and `[n_G/2]Q == O <-> 2 | k` achieves **`768/768` (`100.0%`)** exact parity extraction (mean empirical MI = **`0.9897`** bits across `64`-target draws, zero conditional entropy) `[pcc:unverified]`.
- **Prime-Order Corpus (`24` curves, `12..20b`, odd prime $N$):** Exhaustive root counting of $x^3 + Ax + B \equiv 0 \pmod p$ over all $x \in \mathbb{F}_p$ certifies **`0`** non-identity 2-torsion points on **`24/24`** curves, and explicit iteration of $[2^m]P$ ($m = 1 \dots 32$) with inverse verification $[2^{-m} \bmod N]([2^m]P) = P$ passes **`1,572,224 / 1,572,224` (`100.0%`)** checks `[pcc:unverified]`.

### 3.2 Zero-Leakage Statistical Audit (`24` Prime-Order Curves $\times$ `1,024` Targets $\times$ `m = 1..b`, `200`-Permutation Null)

| Pooled Leakage Statistic | Observed (`24`-Curve Mean) | `200`-Perm Mean | `200`-Perm Std | Pooled `Z` `[pcc:unverified]` | Two-Sided Empirical `p` |
|---|---:|---:|---:|---:|---:|
| `signed_x_parity_r` | `-0.000855` | `+0.000006` | `0.001525` | **`-0.564`** | `0.577` |
| `lsb_parity_r` | `+0.000393` | `-0.000078` | `0.001519` | **`+0.310`** | `0.761` |
| `binned_mi_parity` (bits) | `0.005036` | `0.004943` | `0.000135` | **`+0.692`** | `0.547` |
| `all_bits_mean_abs_r` | `0.025095` | `0.024893` | `0.000241` | **`+0.840`** | `0.413` |
| `fwht_parity_energy` | `0.936196` | `0.995456` | `0.067811` | **`-0.874`** | `0.403` |

- **Result:** Across all five metrics, **`max |pooled Z| = 0.874 < 2.0`** (`min p = 0.403`). Because `[2^m]` is a bijection on $E(\mathbb{F}_p)$ for odd prime $N$, classical scalar collimation `[2^m]Q` never collapses even scalars to $\mathcal{O}$ and leaks zero parity or bit information about $k$ without quantum phase interference `[pcc:unverified]`.

---

## 4. Panel 3 — Obstruction #2: Multi-Level `x`-Coordinate LSB Collimation Zero-Inheritance & Cold ECDLP

### 4.1 Zero-Inheritance Audit (`288,000` Matched Pairs = `72,000` per `m`, `24` Prime-Order Curves)

| `m` | Matched Pairs | `R_1 - R_2` Rate (`hits`) | `R_1 + R_2` Rate (`hits`) | Unmatched Ctrl `diff / sum` | Uniform `2^{-m}` | `Z` vs Ctrl (`diff / sum`) `[pcc:unverified]` | `Z` vs `2^{-m}` (`diff / sum`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `72,000` | `0.06529` (`4,701`) | `0.06506` (`4,684`) | `0.06296 / 0.06338` | `0.06250` | **`+1.807 / +1.301`** | `+3.095 / +2.833` |
| `6` | `72,000` | `0.01476` (`1,063`) | `0.01571` (`1,131`) | `0.01589 / 0.01631` | `0.01563` | **`-1.738 / -0.903`** | `-1.863 / +0.180` |
| `8` | `72,000` | `0.00383` (`276`) | `0.00415` (`299`) | `0.00415 / 0.00417` | `0.00391` | **`-0.961 / -0.041`** | `-0.314 / +1.060` |
| `10` | `72,000` | `0.00118` (`85`) | `0.00114` (`82`) | `0.00147 / 0.00103` | `0.00098` | **`-1.521 / +0.641`** | `+1.752 / +1.394` |

- **Diagnosis of Zero Carry-Over & Finite-Curve `q_E(4)` Effect:** Relative to the `100.0%` Level-1 carry-over in Panel 1B Wagner (`63,488 / 63,488`), short-Weierstrass chord inversion $(x_2 - x_1)^{-1} \bmod p$ destroys `93.5%` (`m = 4`) through `99.88%` (`m = 10`) of cancelled LSBs immediately. Against the exact equal-sized unmatched random-pair control on the same `24` curves, **`max |pooled Z| = 1.807 < 2.0`** across all `m in {4, 6, 8, 10}` and both `R_1 - R_2` and `R_1 + R_2`. The modest naive binomial excursion at `m = 4` (`Z_unif = +3.095 / +2.833`) arises from finite-curve variation of the exact curve density $q_E(4) = |\{P \in E(\mathbb{F}_p)\setminus\{\mathcal{O}\} : 16 \mid x(P)\}|/(N-1)$ on small `12..14b` curves (confirmed because the unmatched control on the same curves is also elevated above `0.06250` and matches `emp_p` within `1.81 sigma`, while `m = 6, 8, 10` all have `|Z_unif| < 1.9` and `m = 6, 8` are slightly below `2^{-m}`) `[pcc:unverified]`.

### 4.2 Cold ECDLP Comparison (`64/64` Verified Solves across `16` Prime-Order Curves `12..18b`) `[pcc:unverified]`

| Solver | Verified Solves | `ops30` OLS Slope `[95% CI]` `[pcc:unverified]` | `ops30` $R^2$ | Mean `ops30` Ratio vs Rho | Peak Working RAM |
|---|---:|---:|---:|---:|---:|
| **`pollard_rho_w16`** ($W = 16$, Brent) | `64/64` | **`0.3901`** `[0.281, 0.500]` | `0.4479` | `1.00x` | **`752 B`** (`O(1)`) |
| **`x_collim_2lvl`** (best-case unfiltered Level-2) | `64/64` | **`0.5267`** `[0.434, 0.619]` | `0.6755` | **`2.46x`** | **`44,288 B`** (`43.3 KiB`) |
| **`x_collim_wagner_strict`** (strict `2^{m_1} \mid x(D)` filter) | `64/64` | **`0.5678`** `[0.446, 0.689]` | `0.5821` | **`3.78x`** | `6,656 B` (`6.5 KiB`) |

- **Result:** Neither 2-level `x`-collimation architecture beats $O(\sqrt{N})$ (`ops30` slopes `0.5267` and `0.5678`, both above `0.50`). Because Level-1 pairs carry zero cancelled LSBs into Level 2, `x_collim_2lvl` pays `3` EC ops per Level-2 point (`2.46x` mean `ops30` vs matched Pollard $\rho$) plus `58.9x` higher peak memory (`43.3 KiB` vs `752 B`), while enforcing a strict Wagner-style Level-2 filter (`2^{m_1} \mid x(D)`) rejects `1 - 2^{-m_1}` of Level-1 outputs and degrades further to `3.78x` mean `ops30` (`O(2^{m_1/2}\sqrt{N})`) `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Core Lean 4 Formalization (`86` Theorems, `0 sorry`)

File: `lean/PrimeKuperbergCollimationBarrier.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `3.350 s`, `86` constructive theorems, `0 sorry`, zero `native_decide`, `#print axioms` strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems (`86` total):
- **Kuperberg Phase-Linearity & Wagner Inheritance:** `kuperberg_diff_bit_cancellation`, `kuperberg_sum_bit_cancellation`, `kuperberg_phase_collimation_soundness` ($\text{phaseExp}_n(2^m c, s) = 2^m \cdot \text{phaseExp}_{n-m}(c, s)$), `kuperberg_cnot_sub_collimation`, `kuperberg_cnot_add_collimation`, `kuperberg_parity_extraction_soundness` ($\text{phaseExp}_n(2^{n-1}, s) = 2^{n-1}(s \bmod 2)$), `kuperberg_shift_reduction`, `wagner_four_tree_level1_inheritance`, and `linear_multilevel_cancellation_compose` `[pcc:unverified]`.
- **Odd-Prime `[2^m]` Bijectivity vs Even-Order Control:** `coprime_two_pow_of_odd`, `two_pow_mul_inv_odd` ($2^m (t+1)^m \equiv 1 \pmod{2t+1}$), `odd_scalar_doubling_kernel_trivial` ($2^m k \equiv 0 \pmod N \iff k \equiv 0 \pmod N$), `odd_scalar_doubling_injective`, `odd_scalar_doubling_surjective`, `oddDoublingFin_bijective`, `cyclic_odd_doubling_trivial_kernel`, contrasted against `even_order_half_collimation_parity` ($M k \equiv 0 \pmod{2M} \iff 2 \mid k$) and `even_order_two_torsion_cyclic` `[pcc:unverified]`.
- **Short-Weierstrass `x(P - Q)` Modular-Inversion Scrambling & Universal Negation:** `modular_inverse_forces_odd_wrap_quotient` (for odd $p$ and $m \ge 1$, $(2^m d) u = 1 + q p \implies q$ is odd), `odd_wrap_breaks_parity`, `weierstrass_cleared_chord_eq`, explicit verified prime-field curve witnesses (`witnessE97` over $\mathbb{F}_{97}$ at $m = 4$: $P=(1,10), Q=(17,9)$, $x(P-Q) = 77$, $x(P+Q) = 18$; `witnessE257` over $\mathbb{F}_{257}$ at $m = 6$: $P=(0,1), Q=(64,2)$, $x(P-Q) = 80$, $x(P+Q) = 209$), and universal negation theorems `weierstrass_x_sub_lsb_carry_false`, `weierstrass_x_add_lsb_carry_false`, and `weierstrass_m6_neither_sub_nor_add_carries` `[pcc:unverified]`.
- **Complexity Lower Bounds:** `generic_birthday_sum_lower_bound`, `two_level_unfiltered_collimation_overhead`, `strict_filter_zero_inheritance_blowup`, `strict_filter_even_m_sqrt_blowup` ($W \ge 2^r \sqrt{N}$), `wagner_4tree_strictly_sub_birthday`, `kuperberg_subexponential_beats_birthday_pow`, and `prime_field_kuperberg_collimation_barrier_summary` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Kuperberg `80/80` parity, `48/48` full-$s$, err `< 1e-10`, slope `< 0.35`, `> 4x` @24b, `> 10x` @28b | `80/80` parity, `48/48` full-$s$, max err `7.62e-15`, slope `0.2553`, `7.23x` @24b, `22.56x` @28b | **Confirmed** `[pcc:unverified]` |
| **P2** | Wagner `64/64` exact, `100%` L1 inheritance, OLS slope `[0.30, 0.37]` | `64/64` exact, `63,488/63,488` (`100.0%`) L1 inheritance, slope `0.3361 [0.326, 0.347]` | **Confirmed** `[pcc:unverified]` |
| **P3** | Even control `768/768` (`100%`), prime `0` kernel points (`m=1..32`), `max |pooled Z| < 2.0` | Even `768/768` (`100%`), prime `0` 2-torsion, `1,572,224/1,572,224` bij, `max |Z| = 0.874 < 2.0` | **Confirmed** `[pcc:unverified]` |
| **P4** | `72,000` pairs/m (`m in {4,6,8,10}`), `Pr[2^m | x(R1+-R2)]` matches null with `max |Z| < 2.0` | `max |Z_ctrl| = 1.807 < 2.0` across all `m` & `+-`; `m=4` naive `Z_unif = +3.095/+2.833` from finite-curve `q_E(4)` variance (no positive carry-over vs matched curve control) | **Confirmed vs matched curve control (finite-curve `q_E(4)` effect documented)** `[pcc:unverified]` |
| **P5** | `64/64` verified cold solves; `x_collim_2lvl` slope `[0.45, 0.58]`, `>= 1.5x` rho, `O(sqrt(N))` RAM vs `< 2 KiB` | `64/64` verified; `x_collim_2lvl` slope `0.5267`, `2.46x` rho, `43.3 KiB` RAM; strict `0.5678`, `3.78x` rho; rho `752 B` RAM | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 55` theorems, `0 sorry`, standard axioms only | `86` constructive theorems, `0 sorry`, `[propext, Quot.sound]`, `3.350 s` build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PKCP-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/PrimeKuperbergCollimationBarrier.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0213Z-prime-kuperberg-collimation-phase-barrier.json`, `benchmarks/20261225-prime-kuperberg-collimation-phase-barrier/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave63d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
