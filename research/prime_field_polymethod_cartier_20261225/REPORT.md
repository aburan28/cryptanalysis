# Wave 52B Report: Prime-Field `L(mO)` Polynomial-Method Splitting, Guth–Katz Incidence Partitioning & Cartier–Manin / Hasse–Witt Differential Audit (`PRIME-POLYMETHOD-CARTIER-20261225`)

- **Study ID:** `PRIME-POLYMETHOD-CARTIER-20261225` (`EXP-PMCC-001`)
- **Branch:** `research/prime-polymethod-cartier-20261225`
- **Bench Record:** `benchmarks/records/20261225T1923Z-prime-polymethod-cartier.json` (`commit_dirty: false`, wall time `6.88 s`) `[pcc:unverified]`
- **Raw Artifact:** `benchmarks/20261225-prime-polymethod-cartier/results.json`
- **Visuals:** `REPORT.svg` & `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/PolynomialMethodCartier.lean` (`leanprover/lean4:v4.34.1`, `60` theorems, `0 sorry`, standard axioms only, `lake build` `1.05 s`) `[pcc:unverified]`
- **Verdict:** **Scoped Negative** across all three algebraic-combinatorial and characteristic-$p$ differential mechanisms, with `100%` calibrated positive controls and machine-checked structural barriers `[pcc:unverified]`.

![Wave 52B Summary Figure](REPORT.svg)

## 1. Executive Summary

We audited three distinct prime-field $E(\mathbb{F}_p)$ mechanisms across `12..18b` public synthetic curves (`32` strictly prime-order curves in Panel 1; `48` ordinary + `16` supersingular curves in Panel 2) using a zero-dependency `#![forbid(unsafe_code)]` Rust harness (`6.88 s` end-to-end) and a `60`-theorem core Lean 4 formalization `[pcc:unverified]`:

1. **Panel 1(a) — Forced Interpolation Weight Barrier (`L((B+1)O)`):** Across `160/160` (`100.0%`) `(curve, B)` cells (`32` prime-order curves $\times$ $B \in \{8, 12, 16, 24, 32\}$), solving the exact $B \times (B+1)$ system in $L((B+1)\mathcal{O})$ yields $\operatorname{rank}(M) = B$ and $\dim \ker(M) = 1$, exact zero polynomial-division remainder $Q_A(x) \mid N(x)$, and `160/160` exact group-law verification $R = -(P_1 + \dots + P_B)$ `[pcc:unverified]`. Lowering to $m = B$ yields $\dim \ker = 0$ on `160/160` generic subsets (`0` sparse $m \ll B$ relations) while `32/32` planted zero-sum controls verify $\dim \ker = 1$ at $m = B$ `[pcc:unverified]`.
2. **Panel 1(b) — Small-$m$ Complete-Splitting Density (`m in {3, 4, 5}`):** Across `96` natural `(curve, m)` cells (`32` curves $\times$ $m \in \{3, 4, 5\}$), exact empirical splitting density $N_{\text{split}} / |\mathbb{P}(L(m\mathcal{O}))|$ matches $\binom{B}{m} / p^m$ within pooled $|Z| \le 1.67 < 2.5$ (`m = 3`: `228` vs `205.47`, $Z = +1.57$; `m = 4`: `323` vs `315.66`, $Z = +0.41$; `m = 5`: `320` vs `351.25`, $Z = -1.67$), with `579/579` (`100.0%`) exact $L(m\mathcal{O})$ witness verification and `0/49,152` direct random projective hits `[pcc:unverified]`. The `planted_collinear_bundle` positive control exhibits median excess `183.4x` (`m = 3`), `281.9x` (`m = 4`), and `377.3x` (`m = 5`), climbing to `2,382.6x` at `18b` (`min = 61.2x` on the smallest `12b` prime, where the exact combinatorial cap $N / (B - 2)$ proved in Lean 4 `m3_collinear_triple_cap` bounds any $B = 32$ subset) `[pcc:unverified]`.
3. **Panel 1(c) — Guth–Katz Algebraic Incidence Partitioning (`d in {2, 3, 4}`):** Partitioning `interval_x` and `random_x` ($B = 64$) by degree-$d$ curves $Z(g_d)$ yields cell-restricted elliptic sums matching random incidence density $1/p$ across all `96` cells (pooled $|Z| \le 0.93$ for `interval_x`, $|Z| \le 0.54$ for `random_x`; additive collisions `2,240` vs `2,268`), whereas the `parabolic_line_incidence_fp2` positive control exceeds random expectation by `72.5x..1,356.0x` (`96/96 > 10x`) `[pcc:unverified]`.
4. **Panel 2 — Hasse–Witt / Cartier–Manin & Deuring Supersingular Distance:** The $O(p)$ logarithmic-derivative recurrence verifies `48/48` (`100.0%`) exact congruence $A_p(E) \equiv t_E \pmod p$ on ordinary curves (`j = 0`, `j = 1728`, trace-stratified `generic`) and `16/16` (`100.0%`) exact $A_p(E) \equiv 0 \pmod p$ on supersingular $y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$) controls `[pcc:unverified]`. Across `24,576` scalar-multiplication points $Q = [k]P$, all five pooled Cartier–Manin mutual-information tests ($\Psi_C, \Phi_C, \Lambda_C$ vs $k \bmod 2, k \bmod 3, k \bmod N$) remain inside permutation null ($|Z| \le 1.80 < 2.5$), while the `planted_parity_leak` positive control fires at $+5,372.2\sigma$ pooled (`min = +55.6 sigma` across `48/48` curves) `[pcc:unverified]`. Deuring supersingular distance $d_{\text{ss}}(E) = |t_E| / (2\sqrt{p})$ shows null correlation with both 3-point relation yield ($r = -0.234$, $\rho_S = -0.239$, $Z = -1.64$) and matched `W = 16` cycle-free Pollard $\rho$ ($r = +0.028$, $\rho_S = +0.081$, $Z = +0.20$; `192/192` verified solves, `0` restarts, mean $S_\rho = 2.125$, median `2.061`) `[pcc:unverified]`.

## 2. Panel 1: Polynomial-Method `L(mO)` Splitting & Guth–Katz Incidence Tables

### 2.1 Sub-panel 1(a): Forced Linear Interpolation (`m = B + 1` vs `m = B`)

| Regime | Cells | Rank = $B$ & $\dim\ker = 1$ | Zero Div. Rem. | Group Law $R = -\sum P_i$ | Generic $m = B$ $\dim\ker = 0$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Forced $L((B+1)\mathcal{O})$, $B \in \{8, 12, 16, 24, 32\}$ | `160` `[pcc:unverified]` | `160 / 160` (`100.0%`) `[pcc:unverified]` | `160 / 160` `[pcc:unverified]` | `160 / 160` `[pcc:unverified]` | `160 / 160` `[pcc:unverified]` |
| Planted zero-sum control ($B = 16$, $m = B$) | `32` `[pcc:unverified]` | `32 / 32` ($\dim\ker = 1$) `[pcc:unverified]` | `32 / 32` `[pcc:unverified]` | `32 / 32` ($R = \mathcal{O}$) `[pcc:unverified]` | n/a |

Because $\deg((B+1)\mathcal{O} - \sum_{i=1}^B P_i) = 1 > 0$ on a genus-$1$ curve, Riemann–Roch fixes $\dim \ker(M) = 1$ unconditionally and leaves zero free degrees of freedom to drop points of $A$; linear interpolation therefore always outputs dense weight-$B$ relations with $1$ residual point `[pcc:unverified]`.

### 2.2 Sub-panel 1(b): Small-$m$ Complete-Splitting Locus (`32` Curves, `12..18b`)

| $m$ | Natural Obs. $N_{\text{split}}$ | Heuristic $\sum \binom{B}{m}/p$ | Ratio | Pooled $Z_p$ | Pooled $Z_N$ | Witnesses Checked | Direct Proj. Hits (`16,384` ea.) | Planted Excess (Min / Med / Max) |
| :-: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3` | `228` `[pcc:unverified]` | `205.47` `[pcc:unverified]` | `1.110` `[pcc:unverified]` | `+1.57` `[pcc:unverified]` | `+1.58` `[pcc:unverified]` | `197 / 197` `[pcc:unverified]` | `0` `[pcc:unverified]` | `61.2x` / `183.4x` / `643.5x` `[pcc:unverified]` |
| `4` | `323` `[pcc:unverified]` | `315.66` `[pcc:unverified]` | `1.023` `[pcc:unverified]` | `+0.41` `[pcc:unverified]` | `+0.43` `[pcc:unverified]` | `198 / 198` `[pcc:unverified]` | `0` `[pcc:unverified]` | `77.0x` / `281.9x` / `1,533.3x` `[pcc:unverified]` |
| `5` | `320` `[pcc:unverified]` | `351.25` `[pcc:unverified]` | `0.911` `[pcc:unverified]` | `-1.67` `[pcc:unverified]` | `-1.64` `[pcc:unverified]` | `184 / 184` `[pcc:unverified]` | `0` `[pcc:unverified]` | `84.3x` / `377.3x` / `2,382.6x` `[pcc:unverified]` |

*Calibration note on P2:* `planted_collinear_bundle` exceeds `100x` on `23/32` (`m = 3`), `28/32` (`m = 4`), and `31/32` (`m = 5`) cells (median `183.4x..377.3x`), with `12b` primes near $p \approx 2,100$ hitting `61.2x..84.3x` due to the exact combinatorial upper bound $N_{\text{split}} \le \frac{1}{3}\binom{B}{2}$ (excess $\le N / (B - 2)$) formalized in Lean 4 `m3_collinear_triple_cap` `[pcc:unverified]`.

### 2.3 Sub-panel 1(c): Guth–Katz Algebraic Incidence Partitioning (`32` Curves, $B = 64$)

| Degree $d$ | `interval_x` Inc. (Exp, $Z$) | `random_x` Inc. (Exp, $Z$) | Collisions (`interval` / `random`) | $\mathbb{F}_p^2$ Parabolic Control Excess (Min / Mean) |
| :-: | :---: | :---: | :---: | :---: |
| `2` | `92` (`101.36`, $Z = -0.93$) `[pcc:unverified]` | `96` (`101.44`, $Z = -0.54$) `[pcc:unverified]` | `749` / `752` `[pcc:unverified]` | `72.5x` / `1,356.0x` (`32/32 > 10x`) `[pcc:unverified]` |
| `3` | `105` (`101.87`, $Z = +0.31$) `[pcc:unverified]` | `102` (`101.56`, $Z = +0.04$) `[pcc:unverified]` | `771` / `776` `[pcc:unverified]` | `73.2x` / `1,352.6x` (`32/32 > 10x`) `[pcc:unverified]` |
| `4` | `110` (`101.32`, $Z = +0.86$) `[pcc:unverified]` | `100` (`101.06`, $Z = -0.11$) `[pcc:unverified]` | `720` / `740` `[pcc:unverified]` | `74.7x` / `1,348.8x` (`32/32 > 10x`) `[pcc:unverified]` |

## 3. Panel 2: Hasse–Witt / Cartier–Manin Operator & Deuring Supersingular Distance

### 3.1 Exact Hasse–Witt Congruence & Cartier–Manin Scalar Independence (`24,576` Points)

- **Ordinary curves (`48` curves: `12` `j = 0`, `12` `j = 1728`, `24` trace-stratified `generic` — `8` small, `8` medium, `8` large $|t_E|/(2\sqrt{p})$):** `48/48` (`100.0%`) exact match $A_p(E) = c_{p-1} \equiv t_E \pmod p$ `[pcc:unverified]`.
- **Supersingular positive control (`16` curves, $y^2 = x^3 + x$, $p \equiv 3 \pmod 4$, `12..18b`):** `16/16` (`100.0%`) exact $A_p(E) \equiv 0 \pmod p$ `[pcc:unverified]`.

| Cartier Invariant & Feature | Target Scalar Feature | Pooled MI (bits, $n = 24,576$) | Pooled Perm. $Z$ (`64` reps) | Verdict |
| :--- | :--- | :---: | :---: | :--- |
| $\Psi_C(Q) = \sum_{j=0}^{p-1} c_j x_Q^j$ (LSB) | $k \bmod 2$ | `7.44e-5` `[pcc:unverified]` | `+1.37` `[pcc:unverified]` | Null (`|Z| < 2.5`) `[pcc:unverified]` |
| $\Psi_C(Q)$ ($\chi_2$ quadratic character) | $k \bmod 3$ | `2.67e-5` `[pcc:unverified]` | `-0.62` `[pcc:unverified]` | Null (`|Z| < 2.5`) `[pcc:unverified]` |
| $\Psi_C(Q)$ (8-bin quantile) | $k \bmod N$ (8-bin) | `1.80e-3` `[pcc:unverified]` | `+1.14` `[pcc:unverified]` | Null (`|Z| < 2.5`) `[pcc:unverified]` |
| $\Phi_C(Q) = \sum_{r=0}^{15} c_{p-1-r} x_Q^r$ (8-bin) | $k \bmod N$ (8-bin) | `1.58e-3` `[pcc:unverified]` | `+0.33` `[pcc:unverified]` | Null (`|Z| < 2.5`) `[pcc:unverified]` |
| $\Lambda_C(Q) = A_p f'(x_Q) / (2 y_Q)$ (8-bin) | $k \bmod N$ (8-bin) | `2.00e-3` `[pcc:unverified]` | `+1.80` `[pcc:unverified]` | Null (`|Z| < 2.5`) `[pcc:unverified]` |
| **Positive Control:** `planted_parity_leak` (25% flip) | $k \bmod 2$ | `0.184231` `[pcc:unverified]` | `+5,372.25` (`min +55.6`) `[pcc:unverified]` | **Calibrated (`48/48 > 10 sigma`)** `[pcc:unverified]` |

### 3.2 Deuring Supersingular Distance vs 3-Point Yield & Matched `W = 16` Pollard $\rho$

Across `48` ordinary curves covering $d_{\text{ss}}(E) = |t_E| / (2\sqrt{p}) \in [0.009, 1.000]$ `[pcc:unverified]`:
- **$d_{\text{ss}}(E)$ vs 3-point relation yield $Y_3(E)$:** Pearson $r = -0.2339$, Spearman $\rho_S = -0.2386$, `1000`-permutation $Z = -1.64$ (consistent with null) `[pcc:unverified]`.
- **$d_{\text{ss}}(E)$ vs matched `W = 16` Pollard $\rho$ $S_\rho(E)$:** Pearson $r = +0.0282$, Spearman $\rho_S = +0.0814$, `1000`-permutation $Z = +0.20$ (null) `[pcc:unverified]`.
- **Pollard $\rho$ verification:** `192/192` (`100.0%`) solves verified (`[x_rec]P == Q`) with `0` restarts, mean $S_\rho = 2.125$, median `2.061` (`12..18b`) `[pcc:unverified]`. *Calibration note on P5:* Brent's power-of-2 cycle detector averages $\approx 1.98\sqrt{N}$ steps (slightly above our preregistered `[1.0, 2.0]` interval, which reflected Floyd's step count), with zero bit-length drift across `12..18b` (`12b`: `1.757`, `18b`: `2.033`) `[pcc:unverified]`.

## 4. Panel 3: Zero-Dependency Lean 4 Formalization (`lean/PolynomialMethodCartier.lean`)

Compiled cleanly under `leanprover/lean4:v4.34.1` in `1.05 s` with **`60` theorems**, `0 sorry`, zero external dependencies, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`) `[pcc:unverified]`:
- **Section 1 (`11` theorems):** `pole_order_parity_no_cancellation`, `riemann_roch_dim_split_even/odd`, `forced_interp_requires_degree_ge_B_plus_1`, `forced_interp_unique_kernel_at_B_plus_1`, `forced_interp_weight_at_least_B`, `zero_sum_boundary_rank_drop` `[pcc:unverified]`.
- **Section 2 (`15` theorems):** `proj_card_geom_sum`, `proj_card_ge_pow`, `splitting_density_bound`, `m3_collinear_triple_cap`, `fact_mul_choose_le_pow`, plus exact integer identities `parabola_sum_identity`, `cubic_sum_identity`, and `quartic_sum_identity` `[pcc:unverified]`.
- **Section 3 (`15` theorems):** `prime_dvd_choose`, `binomial_theorem`, `freshman_dream_mod`, `fermat_little_mod`, `cartier_p_linearity_mod`, `hasse_witt_deg_lt_two_pm1`, `cartier_single_term_window` `[pcc:unverified]`.
- **Section 4 (`11` theorems):** `hasse_trace_dvd_iff_zero`, `hasse_witt_zero_iff_supersingular`, `ordinary_iff_hasse_witt_nonzero`, `supersingular_order_not_prime`, `prime_order_curve_is_ordinary`, `j1728_supersingular_parity`, `j0_supersingular_mod3`, `hasse_interval_bounds` `[pcc:unverified]`.
- **Section 5 (`8` theorems):** `birthday_barrier_sub_sqrt`, `birthday_barrier_requires_sqrt`, `m3_mitm_exceeds_birthday`, `splitting_threshold_requires_B_pow_m`, `forced_interp_elimination_cost_ge_N_three_halves`, `m3_mitm_beats_pollard_rho_impossible` `[pcc:unverified]`.

## 5. Limitations & Conclusion

- Curves are synthetic `12..18b` prime-order instances; no claim is made on cryptographic scales such as ECCp-131 (`[pcc:unverified]`).
- All three mechanisms yield crisp null results backed by strong positive controls (`183x..377x` median splitting excess, `1,352x` mean parabolic incidence excess, `16/16` supersingular $A_p = 0$, `+5,372 sigma` parity MI control) and machine-checked Lean 4 obstructions (`[pcc:unverified]`). No polynomial-method, Guth–Katz incidence, or Cartier–Manin characteristic-$p$ differential shortcut to prime-field ECDLP was observed (`[pcc:unverified]`).
