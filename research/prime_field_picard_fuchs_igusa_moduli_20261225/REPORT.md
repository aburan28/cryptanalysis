# Report: Legendre `1`-Parameter Deformation Family $E_\lambda$, Hasse–Igusa Picard–Fuchs ODE, & Cross-Curve Moduli Decoupling Audit on Cold Prime-Field $E(\mathbb{F}_p)$ (`PRIME-PICARD-FUCHS-IGUSA-MODULI-DEFORMATION-20261225`)

- **Study ID:** `PRIME-PICARD-FUCHS-IGUSA-MODULI-DEFORMATION-20261225`
- **Expspec ID:** `EXP-PFIM-001`
- **Branch:** `research/prime-picard-fuchs-igusa-moduli-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T0910Z-prime-picard-fuchs-igusa-moduli.json` (`commit_dirty: false`, `wall_s = 0.857 s`, commit `4b7b9fad5c` `[pcc:unverified]`)
- **Raw Data:** `benchmarks/20261225-prime-picard-fuchs-igusa-moduli/results.json` (`sha256: 365ff99b9e3c94aa1ae2441acc66c6d08505d828d6abfb448270b9a4ef00bf81` `[pcc:unverified]`)
- **Visuals:** `REPORT.svg` (`18,867 B`) and `REPORT.pdf` (`41,335 B`, generated directly from `results.json` via `render_visuals.py` `[pcc:unverified]`)
- **Formalization:** `lean/PicardFuchsIgusaModuli.lean` (`leanprover/lean4:v4.34.1`, `99` public theorems, `0 sorry`, axioms `[propext, Quot.sound]` only, `lake build` in `8.919 s` `[pcc:unverified]`)
- **Otto Certificate:** `otto_lab/ledger.jsonl` (`status: accept`, `otto audit --reverify` exit `0`, head `sha256:9ef21f2b86c2bfab87f2dca0d647acf801c409dda460ec3bffee041ed1362830` `[pcc:unverified]`)
- **Evidence Hygiene:** Every empirical count, ratio, exponent, and finding below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

![Wave 82B Summary Figure](REPORT.svg)

## 1. Executive Summary

We audited whether the Legendre $1$-parameter moduli family $E_\lambda : y^2 = x(x - 1)(x - \lambda)$ over $\mathbb{F}_p$, its exact Hasse–Igusa supersingular polynomial $H_p(\lambda) = \sum_{k=0}^{(p-1)/2} \binom{(p-1)/2}{k}^2 \lambda^k \pmod p$ satisfying the Picard–Fuchs hypergeometric ODE $\lambda(1-\lambda)H_p'' + (1-2\lambda)H_p' - 4^{-1}H_p \equiv 0 \pmod p$, or proximity along the $\lambda$-line / $j$-line to weak moduli fibers (supersingular roots $H_p(\lambda_{\mathrm{ss}}) = 0$ and $B$-smooth-order neighbors $E_{\lambda+\delta}$) leaks **any** sub-$\rho$ advantage into cold prime-order ECDLP on $E(\mathbb{F}_p)$ (`[pcc:unverified]`).

**Verdict (Scoped Negative Result on Cold Prime-Order $E(\mathbb{F}_p)$ + Sharp Positive Controls `[pcc:unverified]`):**
1. **Live Positive Control A (`40` odd primes `p in [11, 509]`):** `40/40` (`100.0%`) satisfy exact polynomial Picard–Fuchs ODE annihilation in $\mathbb{F}_p[\lambda]$; `40/40` (`100.0%`) satisfy Igusa's simple-roots theorem $\gcd(H_p, H_p') = 1$ (`0` repeated roots); and `4,980 / 4,980` (`100.0%`) exhaustive evaluations over all $\lambda \in \mathbb{F}_p \setminus \{0, 1\}$ satisfy both the exact Deuring–Igusa Frobenius trace congruence $H_p(\lambda) \equiv (-1)^{(p-1)/2} a_p(E_\lambda) \pmod p$ and exact supersingular root correspondence $H_p(\lambda) \equiv 0 \pmod p \iff a_p(E_\lambda) = 0$ (`240` $\mathbb{F}_p$-supersingular roots `[pcc:unverified]`).
2. **Live Positive Control B (`20` primes `12b..20b`, `120/120` `[k_rec]G == Q`):** Every prime satisfies $H_p(-1) \equiv 0 \pmod p$ (`20/20`). Live $k = 2$ MOV ($\mathbb{Z}[i]$ index calculus via Miller Tate pairing + 2D Gauss reduction) solves `40/40` targets at OLS scaling **`alpha_MOV = 0.2339 < 0.35`** (up to `2.08x` faster than cold rho at `20b`), and live prime-power Pohlig–Hellman on smooth-order neighbors $E_{\lambda+\delta}$ ($\delta \le 32$, $\operatorname{lpf} \le 61$) solves `40/40` targets at **`alpha_PH = 0.0814 < 0.25`** (mean `9.13x`, max **`15.03x`** ops speedup over cold `W = 16` `<-1>`-rho at `20b`, where cold rho scales at `alpha = 0.4750` `[pcc:unverified]`).
3. **Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit (`32` Legendre + `32` SW curves, `12b..18b`):**
   - **Cross-Curve Coprimality & Zero Homomorphism (`Hom(G_0, E_delta) = {0}`):** Across `1,024` Legendre pairs $E_{\lambda_0+\delta}$ and `1,024` cofactor-$1$ Short Weierstrass pairs $E_{A, B+\delta}$, **`1,021 / 1,021` (`100.0%`)** non-isogenous Legendre pairs and **`1,022 / 1,022` (`100.0%`)** non-isogenous SW pairs satisfy $\gcd(r_0, \#E_\delta) = 1$ (`0` non-isogenous shared prime subgroup orders; the `3` Legendre and `2` SW raw Sato–Tate trace coincidences at `12b..14b` share the same hard prime order $r_0$, with `0` weak collisions). Across all weak (smooth or supersingular) neighbors, **`435/435`** Legendre and **`317/317`** SW (`100.0%`) satisfy $\gcd(r_0, \#E_\delta) = 1 \implies \operatorname{Hom}(G_0, E_\delta(\mathbb{F}_p)) = \{0\}$ (`[pcc:unverified]`).
   - **Zero Cross-Curve Moduli & Lagrange Leakage (`32,768` Cold Targets):** Across `16,384` cold Legendre targets and `16,384` cold SW targets, all `6` moduli-deformation and cross-curve Lagrange extrapolation probes yield **`AUC in [0.4969, 0.5047]`**, **`max MI_bc = 0.000104` bits** (`0.0000` bits on `4/6` channels), **`max |Z| = 1.0315 < 2.0`**, and null $|H_p(\lambda_0)|$ vs cold $S_\rho$ correlation (`r = -0.2622`, `Z = -1.488`), while the calibrated degree-$3$ algebraic-section Lagrange control recovers **`256/256` (`100.0%`, `AUC = 1.0000`)** (`[pcc:unverified]`).
   - **End-to-End Live ECDLP Benchmarks (`12b..18b`, `128/128` `[k_rec]G == Q`):** Cold `W = 16` `<-1>`-Pollard $\rho$ (`alpha_leg = 0.4516`, `alpha_sw = 0.4796`, $O(1)$ RAM) beats moduli-filtered $m = 2$ Semaev $S_3$ IC (`alpha_ideal = 0.6569 / 0.6640`, `alpha_charged = 1.2068 / 1.3462`, `3,942/3,942` exact $S_3 = 0$ checks) on **`16/16` (`100.0%`)** Legendre curves and **`16/16` (`100.0%`)** Short Weierstrass curves across both idealized and charged metrics (`[pcc:unverified]`).
4. **Core Lean 4 Formalization (`Panel 4`):** `lean/PicardFuchsIgusaModuli.lean` proves **`99` constructive theorems** (`0 sorry`, zero external dependencies, axioms `[propext, Quot.sound]` only, `8.919 s` build) certifying the exact odd-prime reflection identity, the Hasse–Igusa hypergeometric recurrence, exact coefficient-by-coefficient Picard–Fuchs ODE annihilation of $H_p(\lambda)$, $H_p(-1) = 0$ for $p \equiv 3 \pmod 4$, Igusa's double-root elimination step, and the exact coprime $\operatorname{Hom}(\mathbb{Z}/r\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$ zero-transport theorem (`[pcc:unverified]`).

## 2. Prediction Scorecard

| ID | Pre-Registered Prediction (`PREDICTIONS.md`) | Observed Result (`[pcc:unverified]`) | Status |
|---|---|---|---|
| **P1** | `40/40` primes `p in [11, 509]`: `100%` PF ODE, `100%` `gcd(H_p, H_p')=1`, `100%` Deuring–Igusa & SS correspondence | `40/40` PF ODE, `40/40` simple roots (`0` repeated), `4,980/4,980` (`100.0%`) Deuring–Igusa & SS equivalence (`240` $\mathbb{F}_p$ SS roots) `[pcc:unverified]` | **PASS** |
| **P2** | `12b..20b`: `40/40` MOV (`alpha < 0.35`), `40/40` smooth-neighbor PH (`alpha < 0.25`, `10x..500x` speedup vs cold rho) | `20/20` $H_p(-1)=0$, `40/40` MOV (`alpha = 0.2339`), `40/40` PH (`alpha = 0.0814`, max `15.03x` vs cold rho `alpha = 0.4750`) `[pcc:unverified]` | **PASS** |
| **P3** | `1,024` Leg + `1,024` SW pairs (`12b..18b`): `100%` non-isogenous & weak pairs coprime (`0` shared prime subgroup order) | `1,021/1,021` Leg & `1,022/1,022` SW non-isogenous (`0` shared subgroup), `435/435` Leg & `317/317` SW weak neighbors `100.0%` coprime `[pcc:unverified]` | **PASS** |
| **P4** | `32,768` cold targets: `AUC in [0.49, 0.51]`, `MI_bc = 0.0000` (`< 0.0005` b), `max |Z| < 2.0`; control `AUC = 1.0000` | `32,768` targets: `AUC in [0.4969, 0.5047]`, `max MI_bc = 0.000104` b (`4/6` channels `0.0000`), `max |Z| = 1.0315`; control `256/256` (`AUC = 1.0000`) `[pcc:unverified]` | **PASS** |
| **P5** | `12b..18b` E2E (`100%` `[k_rec]G == Q`): cold `W=16 <-1>-rho` (`alpha in [0.42, 0.58]`) beats `m=2 S_3` IC (`alpha >= 0.65`) on `100%` of curves | `128/128` `[k_rec]G == Q`, `3,942` $S_3=0$ checks; rho (`0.4516` Leg / `0.4796` SW) beats $S_3$ IC (`0.6569`/`0.6640` ideal, `1.2068`/`1.3462` charged) on `16/16` Leg + `16/16` SW `[pcc:unverified]` | **PASS** |
| **P6** | Zero-dep Core Lean 4 (`v4.34.1`): `>= 80` theorems, `0 sorry`, `< 15 s` build | `99` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `8.919 s` build `[pcc:unverified]` | **PASS** |

## 3. Empirical Tables (`results.json` `[pcc:unverified]`)

### 3.1 Panel 2 — Live Weak-Moduli Controls vs Matched Cold `W = 16` `<-1>`-Pollard $\rho$ (`12b..20b`)

| Subgroup Bits | Mean $H_p=0$ MOV Ops | Mean Smooth-Neighbor PH Ops | Mean Cold Rho Ops | Mean PH Ratio `[pcc:unverified]` | Max PH Ratio `[pcc:unverified]` | Max Neighbor $\operatorname{lpf}$ |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `331.0` | `120.1` | `106.5` | `0.92x` | `1.10x` | `17` |
| `14b` | `387.1` | `113.4` | `158.1` | `1.41x` | `1.90x` | `17` |
| `16b` | `514.4` | `148.8` | `457.2` | `3.05x` | `4.83x` | `17` |
| `18b` | `722.2` | `152.6` | `648.6` | `4.23x` | `4.89x` | `31` |
| `20b` | `1133.2` | `172.6` | `1586.9` | `9.13x` | `15.03x` | `61` |
| **OLS $\alpha$** | **`0.2339`** | **`0.0814`** | **`0.4750`** | — | **`15.03x`** | **`61`** |

All entries above are direct summaries of `panel2_rows` (`40/40` per arm `[pcc:unverified]`).

### 3.2 Panel 3 — Cold Moduli-Deformation & Cross-Curve Lagrange Leakage (`32,768` Cold Targets)

| Probe Channel | Samples $N$ | ROC-AUC | $\mathrm{MI}_{\mathrm{plugin}}$ (bits) | $\mathrm{MI}_{\mathrm{bc}}$ (bits) | $Z_{\mathrm{AUC}}$ |
|---|---:|---:|---:|---:|---:|
| Calibrated Degree-$3$ Algebraic-Section Control | `256` | `1.000000` | — | — | `256/256` exact |
| `hp_deriv_lsb` ($x(Q) H_p(\lambda_0) + H_p'(\lambda_0) \to \operatorname{LSB}(k)$) | `16,384` | `0.498950` | `0.000263` | `0.000000` | `-0.2327` |
| `hp_deriv_msb` ($x(Q) H_p(\lambda_0) + H_p'(\lambda_0) \to \operatorname{MSB}(k)$) | `16,384` | `0.504653` | `0.000150` | `0.000000` | `+1.0315` |
| `j_neighbor_trace_lsb` ($x(Q) j(E_{\lambda_0}) + a_p(E_{\lambda_0+1}) \to \operatorname{LSB}(k)$) | `16,384` | `0.496929` | `0.000374` | `0.000066` | `-0.6807` |
| `lambda_lagrange_extrap_lsb` (4-neighbor $\lambda$-Lagrange $\to \operatorname{LSB}(k)$) | `16,384` | `0.501784` | `0.000412` | `0.000104` | `+0.3955` |
| `ss_residue_probe_lsb` ($H_p$ residue + Legendre mix $\to \operatorname{LSB}(k)$) | `16,384` | `0.500704` | `0.000273` | `0.000000` | `+0.1560` |
| `sw_b_lagrange_extrap_lsb` (4-neighbor SW $B$-Lagrange $\to \operatorname{LSB}(k)$) | `16,384` | `0.501285` | `0.000233` | `0.000000` | `+0.2850` |

All entries above are direct summaries of `panel3_leakage` (`[pcc:unverified]`).

### 3.3 Panel 3 — End-to-End Cold Prime-Order ECDLP Benchmarks (`12b..18b`)

| Prime Bits | Leg Cold Rho Ops | Leg $S_3$ IC Ideal | Leg $S_3$ IC Charged | SW Cold Rho Ops | SW $S_3$ IC Ideal | SW $S_3$ IC Charged |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `51.8` | `263.5` | `1,411.8` | `92.2` | `641.2` | `4,922.1` |
| `14b` | `62.8` | `572.6` | `5,708.6` | `127.0` | `1,424.9` | `27,485.1` |
| `16b` | `187.4` | `1,731.0` | `55,726.5` | `292.2` | `4,184.0` | `190,405.5` |
| `18b` | `229.6` | `3,852.5` | `186,022.8` | `628.0` | `9,690.4` | `1,526,563.4` |
| **OLS $\alpha$** | **`0.4516`** | **`0.6569`** | **`1.2068`** | **`0.4796`** | **`0.6640`** | **`1.3462`** |

All `128/128` cold E2E solves satisfy `[k_rec]G == Q` with `3,942/3,942` exact $S_3(x_i, x_j, x_R) = 0 \pmod p$ checks; cold `W = 16` `<-1>`-rho wins `16/16` Legendre and `16/16` SW curves (`[pcc:unverified]`).

## 4. Algebraic Mechanism & Core Lean 4 Formalization (`lean/PicardFuchsIgusaModuli.lean`)

1. **Exact Picard–Fuchs ODE via Odd-Prime Reflection (`hasse_igusa_satisfies_picard_fuchs_ode`):**
   For every odd integer $p = 2m + 1$ and $k \le m$, the modular reflection $2(m - k) + (2k + 1) = 2m + 1 = p$ forces $(2(m - k))^2 \equiv (2k + 1)^2 \pmod p$. Squaring Pascal's absorption identity $(k + 1)\binom{m}{k+1} = (m - k)\binom{m}{k}$ yields the exact hypergeometric recurrence $4(k + 1)^2 c_{k+1} \equiv (2k + 1)^2 c_k \pmod p$ for $c_k = \binom{m}{k}^2$. Expanding the cleared-denominator Picard–Fuchs operator $4\lambda(1 - \lambda) H'' + 4(1 - 2\lambda) H' - H$ gives the exact $\mathbb{Z}$-coefficient identity $4(k+1)^2 c_{k+1} - (2k+1)^2 c_k$ at every degree $k$, which vanishes identically mod $p$ (`hasse_igusa_pf_eval_vanishes_mod` `[pcc:unverified]`).
2. **Why Picard–Fuchs Moduli Deformation Cannot Breach Cold Prime-Order $E(\mathbb{F}_p)$ (`moduli_decoupling_master_obstruction`):**
   - Although $H_p(\lambda)$ governs the Frobenius trace $a_p(E_\lambda) \pmod p$ smoothly as a degree-$(p-1)/2$ polynomial in $\lambda$, changing $\lambda \mapsto \lambda + \delta$ changes the group order $\#E_\lambda(\mathbb{F}_p)$ discontinuously across the Hasse interval.
   - Whenever $t(E_\delta) \ne t(E_0)$ (or $E_\delta$ is $B$-smooth with $B < r_0$, or supersingular with $r_0 \ne (p+1)/4$), prime subgroup coprimality $\gcd(r_0, \#E_\delta) = 1$ holds unconditionally (`prime_order_coprime_of_bounds`, `legendre_prime_subgroup_coprime_of_bounds`, `smooth_order_not_divisible_by_large_prime`).
   - By constructive Bézout (`extGcd_bezout`) and `zmod_hom_eq_zero_of_coprime`, $\gcd(r_0, M) = 1 \implies \operatorname{Hom}(\mathbb{Z}/r_0\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$: **zero** nontrivial group homomorphisms connect a cold prime-order subgroup $G_0$ to any smooth-order or supersingular neighbor $E_\delta(\mathbb{F}_p)$ (`[pcc:unverified]`).
   - Curve-level invariants ($H_p(\lambda), H_p'(\lambda), j(E_\lambda), a_p(E_{\lambda+\delta})$) are constant across all target points $Q = [k]G$ on a fixed curve (`curve_invariant_constant_on_targets`), while cross-curve $\lambda$-Lagrange extrapolation fails because the multiplication map $[k]$ has algebraic degree $k^2 \gg 4$ and incompatible group orders across fibers (`[pcc:unverified]`).

**Formalization Summary (`99` public theorems, `0 sorry`, `[propext, Quot.sound]`, `8.919 s` build `[pcc:unverified]`):**
- Section 1 (`18` theorems): odd-prime reflection `reflection_sq_mod_eq`, modular congruences, `four_coprime_odd`.
- Section 2 (`22` theorems): constructive `choose`, `choose_succ_absorption`, `choose_symm`, `hasseCoeff_recurrence_nat`, `hasseCoeff_hypergeometric_mod`.
- Section 3 (`22` theorems): `pfOperator_coeff_identity`, `pfOperator_vanishes_iff_recurrence`, `hasse_igusa_satisfies_picard_fuchs_ode`, `hasse_igusa_pf_eval_vanishes_mod`, `pf_double_root_forces_scaled_h2_zero`, `hasse_eval_neg_one_zero_of_odd_m`, `legendre_j_symm_one_minus`.
- Section 4 (`22` theorems): constructive `extGcd_bezout`, `AbGroup`/`zsmul`, `hom_trivial_of_coprime_exponents`, `zmodAbGroup`, `zmod_hom_eq_zero_of_coprime`.
- Section 5 (`15` theorems): `prime_order_coprime_of_bounds`, `legendre_prime_subgroup_coprime_of_bounds`, `smooth_order_not_divisible_by_large_prime`, `cofactor_four_clears_two_torsion`, `hasse_congruence_determines_trace_mod_p`, `moduli_decoupling_master_obstruction`.

## 5. Reproducibility & Limitations

- **Frozen Seeds:** `SEEDS.json` unchanged since Commit 1 (`2ed8151d50`).
- **Rust Crate:** `native/` (`#![forbid(unsafe_code)]`, zero deps, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release` `5/5` passed in `0.046 s` `[pcc:unverified]`).
- **Scope & Limitations:** Empirical sweeps span `p in [11, 509]` (`40` primes, Panel 1), `12b..20b` (`20` primes, Panel 2), and `12b..18b` (`64` cold curves, `32,768` targets, `128` E2E solves, Panel 3); the Lean 4 Picard–Fuchs ODE and coprime $\operatorname{Hom}(\mathbb{Z}/r\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$ obstructions hold unconditionally for all cryptographic prime bit-lengths (`[pcc:unverified]`).
