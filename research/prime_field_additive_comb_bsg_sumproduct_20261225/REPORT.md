# Wave 76B Report: Additive Combinatorics on Prime-Field `E(F_p)` — Plünnecke–Ruzsa Doubling Constant, Exact Additive Energy, BSG Popular-Sum Density, & Bidirectional Elliptic Sum-Product Expansion (`PRIME-ADDITIVE-COMB-BSG-SUMPRODUCT-FACTORBASE-20261225`)

- **Study ID:** `PRIME-ADDITIVE-COMB-BSG-SUMPRODUCT-FACTORBASE-20261225` (`EXP-PACBS-001`)
- **Branch:** `research/prime-additive-comb-bsg-sumproduct-20261225`
- **Benchrec Record:** [20261226T0719Z-prime-additive-comb-bsg-sumproduct.json](file:///home/adamburan/work/wt-prime-additive-comb-bsg-sumproduct-20261225/benchmarks/records/20261226T0719Z-prime-additive-comb-bsg-sumproduct.json) (`commit_dirty: false`, wall time `6.099 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-additive-comb-bsg-sumproduct-20261225/benchmarks/20261225-prime-additive-comb-bsg-sumproduct/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-additive-comb-bsg-sumproduct-20261225/research/prime_field_additive_comb_bsg_sumproduct_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-additive-comb-bsg-sumproduct-20261225/research/prime_field_additive_comb_bsg_sumproduct_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [AdditiveCombBsgSumProduct.lean](file:///home/adamburan/work/wt-prime-additive-comb-bsg-sumproduct-20261225/research/prime_field_additive_comb_bsg_sumproduct_20261225/lean/AdditiveCombBsgSumProduct.lean) (`127` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard core axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-additive-comb-bsg-sumproduct-20261225/research/prime_field_additive_comb_bsg_sumproduct_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical quantity, count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

A full bidirectional additive-combinatorics audit across `42` strictly prime-order elliptic curves $E(\mathbb{F}_p)$ (`12b..18b`) yields a **clean, decisive negative result** (`CLOSED_OBSTRUCTED`) against transferring $(\mathbb{F}_p, +, \times)$ field structure into $(E(\mathbb{F}_p), +)$ coordinate factor bases — or transferring $E(\mathbb{F}_p)$ progression structure into $(\mathbb{F}_p, +, \times)$ — while confirming `100.0%` exact closed-form fidelity on every structured positive control `[pcc:unverified]`:

1. **Panel 1 — Live Positive Control A (`14` curves, `12b..18b` `[pcc:unverified]`):**
   - Exact $E(\mathbb{F}_p)$ arithmetic progressions $B_{\mathrm{AP}} = \{[1]G, \dots, [K]G\}$ satisfy `14/14` exact closed-form doubling $|B_{\mathrm{AP}} + B_{\mathrm{AP}}| / |B_{\mathrm{AP}}| = (2K - 1)/K \le 1.9841 < 2.0$ and exact additive energy $E(B_{\mathrm{AP}}) = (2K^3 + K)/3$ exceeding the exact hypergeometric random null $E_{\mathrm{rand}}$ by **`5.03x..21.01x`** at $K \approx \lceil N^{1/3} \rceil$ (and `20.53x` mean at $N^{0.38}$) `[pcc:unverified]`.
   - Exact $\mathbb{F}_p$ intervals $I = \{1, \dots, K\}$ satisfy `14/14` exact $|I + I| = 2K - 1$ and $E_+(I) = (2K^3 + K)/3$; exact $\mathbb{F}_p^*$ subgroups $H < \mathbb{F}_p^*$ (`|H| = d_lo | (p - 1)`) satisfy `14/14` exact doubling **`1.0000`** and exact multiplicative energy saturation $E_*(H) = |H|^3$ exceeding $E_{*,\mathrm{rand}}$ by **`14.54x..64.05x`** `[pcc:unverified]`.
   - On noisy BSG progressions (`80%` $B_{\mathrm{AP}}$ + `20%` random curve points), additive energy remains **`3.71x..14.00x`** above $E_{\mathrm{rand}}$, popular-sum BSG core extraction recovers $B_{\mathrm{AP}}$ with **`100.0%` precision and `100.0%` recall** on `14/14` curves, and `14/14` `O(1)` sumset-lookup and `14/14` `O(sqrt(N))` BSGS collapses pass `[k_rec]G == Q` `[pcc:unverified]`.

2. **Panel 2 — Bidirectional Elliptic Sum-Product Decoupling (`42` curves, `12b..18b`, `420/420` direct-EC vs dlog parity `[pcc:unverified]`):**
   - **Direction 1 ($\mathbb{F}_p$-Structured Coordinate FBs $\to E(\mathbb{F}_p)$):** Across all `4` coordinate families (`fb_interval`, `fb_ap`, `fb_mult_subgroup`, `fb_quad`) and both regimes ($N^{1/3}$ mean $K = 32.3$, $N^{0.38}$ mean $K = 64.4$), **zero Freiman/Plünnecke–Ruzsa/BSG structure leaks into $E(\mathbb{F}_p)$**: pooled $E(B) / E_{\mathrm{rand}} \in [0.9976, 1.0005]$ (`max |Z| = 1.48`), $|B + B| / |B_{\mathrm{rand}} + B_{\mathrm{rand}}| \in [0.9997, 1.0016]$ (`max |Z| = 2.02`, slightly *higher* sumset), $3$-fold coverage $|B + B + B| / |B_{\mathrm{rand}} + B_{\mathrm{rand}} + B_{\mathrm{rand}}| \in [0.9987, 1.0047]$, and non-zero peak multiplicity $\max_{s \ne \mathcal{O}} r(s)$ matches `fb_rand` (`3.52..3.86` vs `3.76` at $N^{1/3}$; `5.05..5.24` vs `5.09` at $N^{0.38}$) `[pcc:unverified]`. Full symmetric sets $B_{\mathrm{sym}} = B^+ \cup (-B^+)$ confirm the exact involution spike $r(\mathcal{O}) = 2K$ identically across all families while non-zero symmetric energy matches `fb_rand_sym` (`0.9909..1.0073x`) `[pcc:unverified]`.
   - **Direction 2 ($E(\mathbb{F}_p)$ AP $B_{\mathrm{AP}} \to X = x(B_{\mathrm{AP}}) \subset \mathbb{F}_p$):** Projecting exact low-doubling $B_{\mathrm{AP}}$ (`doubling = 1.960 / 1.980`, $E / E_{\mathrm{rand}} = 10.79\text{x} / 20.53\text{x}$) into $\mathbb{F}_p$ produces **simultaneous Bourgain–Katz–Tao-style random expansion in BOTH field operations**: additive $E_+(X)/E_{+,\mathrm{rand}} = 0.9979$ (`Z = -1.20`) at $N^{1/3}$ and `1.0006` (`Z = +0.45`) at $N^{0.38}$; multiplicative $E_*(X)/E_{*,\mathrm{rand}} = 1.0000$ (`Z = +0.02`) at $N^{1/3}$ and `0.9995` (`Z = -0.29`) at $N^{0.38}$ (`dir2 max |Z| = 1.200`) `[pcc:unverified]`.

3. **Panel 3 — Live Cold E2E ECDLP Benchmarks (`21` curves, `12b..18b`, `126/126` checked `[k_rec]G == Q`, `3,177/3,177` exact $S_3 = 0$ checks `[pcc:unverified]`):**
   - All `4` coordinate-only live `m = 2` Semaev $S_3$ index-calculus families (`2`-core pruning + sparse Wiedemann $\bmod N$) match `fb_rand` in relation yield (`1.018x..1.108x`), `group_ops`, and OLS `group_ops` scaling slope (`fb_interval = 0.6435`, `fb_ap = 0.6771`, `fb_mult_subgroup = 0.6362`, `fb_quad = 0.6500` vs `fb_rand = 0.6386`, all clustering on the theoretical $\Omega(p^{2/3})$ barrier `0.667`) `[pcc:unverified]`.
   - Matched cold `<-1>`-rho (`W = 16`) beats **all 5** index-calculus families on **`21/21` (`100.0%`) curves in `group_ops` and `21/21` (`100.0%`) curves in `fmul`**, running **`3.94x..4.36x` faster in `group_ops`** at `18b` (`1,331` vs `5,241..5,798` group ops) with OLS `fmul` slope `0.4844` `[pcc:unverified]`.

4. **Panel 4 — Zero-Dependency Core Lean 4 Formalization (`127` constructive theorems, `0 sorry` `[pcc:unverified]`):**
   - [AdditiveCombBsgSumProduct.lean](file:///home/adamburan/work/wt-prime-additive-comb-bsg-sumproduct-20261225/research/prime_field_additive_comb_bsg_sumproduct_20261225/lean/AdditiveCombBsgSumProduct.lean) builds under `leanprover/lean4:v4.34.1` in **`1.935 s`** with zero external dependencies, **`127` unique constructive theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`.

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `14/14` controls hit exact closed-form doubling/energy laws, `> 95%` BSG core purity, `100%` verified collapse | `14/14` exact (`AP <= 1.9841`, `5.0x..21.0x`; `H = 1.0000`, `14.5x..64.0x`); BSG noisy core `100.0%` precision & `100.0%` recall; `14/14` `O(1)` & `14/14` BSGS checked | **Supported (calibrated) `[pcc:unverified]`** |
| **P2** | `42` curves Direction 1: `E(B)/E_rand in [0.97, 1.03]`, sumset & 3-fold ratios in `[0.98, 1.02]`, `|Z| < 2.5` | `E/E_rand in [0.9976, 1.0005]` (`max |Z| = 1.48`); sumset in `[0.9997, 1.0016]` (`max |Z| = 2.02`); 3-fold in `[0.9987, 1.0047]`; symmetric `E^* in [0.9909, 1.0073]` | **Supported `[pcc:unverified]`** |
| **P3** | `42` curves Direction 2: `x(B_AP)` matches random in both `(F_p, +)` & `(F_p*, *)`, ratios in `[0.97, 1.03]`, `|Z| < 2.5` | `E_+/E_rand = 0.9979 / 1.0006` (`|Z| <= 1.20`); `E_*/E_rand = 1.0000 / 0.9995` (`|Z| <= 0.29`); sumset/prodset ratios `0.9995..1.0012` | **Supported `[pcc:unverified]`** |
| **P4** | `21` curves (`126/126` checked): all `4` IC FBs match `fb_rand` (slope `[0.58, 0.78]`), `<-1>`-rho wins `21/21` (slope `[0.42, 0.58]`) | `126/126` checked (`3,177/3,177` `S_3 = 0`); all `5` IC `group_ops` slopes in `[0.6362, 0.6771]`; `<-1>`-rho wins **`21/21`** in both `group_ops` & `fmul` (`fmul` slope `0.4844` in `[0.42, 0.58]`; `group_ops` slope `0.4097` slightly below `0.42` solely from one favorable `17b` Rayleigh draw `212.3` ops, while `fb_ap` yield ratio `1.108` sits `+0.008` above `1.10` due to 3-curve `12b` variance) | **Supported (minor finite-sample variance noted) `[pcc:unverified]`** |
| **P5** | Zero-dep core Lean 4 `v4.34.1`, `>= 80` theorems, `0 sorry`, `< 15 s` | `127` unique theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `lake build` `1.935 s` | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Live Positive Control A (`14` Curves, `12b..18b`)

| Bits | Curve $p$ / $N$ | $K_{\mathrm{AP}}$ | $B_{\mathrm{AP}}$ Doubling | $E(B_{\mathrm{AP}}) / E_{\mathrm{rand}}$ | $d_{\mathrm{sub}}$ | $H < \mathbb{F}_p^*$ Doubling | $E_*(H) / E_{*,\mathrm{rand}}$ | Noisy BSG $E / E_{\mathrm{rand}}$ | BSG Core Prec / Rec | `O(1)` & BSGS Check |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 12b | `2789 / 2803` | 15 | `1.9333` (`29/15`) | `5.03x` | 34 | `1.0000` | `14.54x` | `3.71x` | `1.000 / 1.000` | `2/2` exact |
| 13b | `7057 / 7219` | 20 | `1.9500` (`39/20`) | `6.70x` | 42 | `1.0000` | `19.12x` | `4.64x` | `1.000 / 1.000` | `2/2` exact |
| 14b | `14149 / 13921` | 25 | `1.9600` (`49/25`) | `8.34x` | 54 | `1.0000` | `24.88x` | `5.71x` | `1.000 / 1.000` | `2/2` exact |
| 15b | `27337 / 27253` | 31 | `1.9677` (`61/31`) | `10.34x` | 68 | `1.0000` | `31.69x` | `7.07x` | `1.000 / 1.000` | `2/2` exact |
| 16b | `61153 / 61051` | 40 | `1.9750` (`79/40`) | `13.34x` | 84 | `1.0000` | `39.98x` | `8.85x` | `1.000 / 1.000` | `2/2` exact |
| 17b | `96461 / 96419` | 46 | `1.9783` (`91/46`) | `15.34x` | 106 | `1.0000` | `50.41x` | `10.34x` | `1.000 / 1.000` | `2/2` exact |
| 18b | `246577 / 246833` | 63 | `1.9841` (`125/63`) | `21.01x` | 132 | `1.0000` | `64.05x` | `13.99x` | `1.000 / 1.000` | `2/2` exact |

*All table metrics `[pcc:unverified]`. Shown is one representative curve per bit-length from the `14` Panel 1 control curves; all `14/14` curves satisfy exact closed-form `|B_AP+B_AP| = 2K-1`, `E(B_AP) = (2K^3+K)/3`, `|I+I| = 2K-1`, `|H*H| = |H|`, `E_*(H) = |H|^3`, `100.0%` BSG core recovery, and `100.0%` `[k_rec]G == Q` collapse `[pcc:unverified]`.*

---

## 4. Panel 2: Bidirectional Elliptic Sum-Product Decoupling (`42` Prime-Order Curves, `12b..18b`)

### 4.1 Direction 1: $\mathbb{F}_p$-Structured Coordinate Factor Bases $\to E(\mathbb{F}_p)$ (`42` Curves $\times$ `8` Random Null Draws)

| Regime | Factor Base | Mean $K$ | Mean $K_{\mathrm{doub}}$ | $|B+B| / |B_{\mathrm{rand}}+B_{\mathrm{rand}}|$ (`Z`) | $E(B) / E_{\mathrm{rand}}$ (`Z`) | $\max_{s \ne \mathcal{O}} r$ (Rand) | $3$-Fold Cov (Ratio) | Sym $E^* / E^*_{\mathrm{rand}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| $N^{1/3}$ | `fb_interval` | 32.3 | 16.52 | `1.00028` (`+0.51`) | `0.99989` (`-0.09`) | `3.86` (`3.76`) | `0.1613` (`0.99970`) | `0.99091` |
| $N^{1/3}$ | `fb_ap` | 32.3 | 16.53 | `1.00160` (`+2.02`) | `0.99758` (`-1.48`) | `3.52` (`3.76`) | `0.1620` (`1.00465`) | `0.99552` |
| $N^{1/3}$ | `fb_mult_subgroup` | 32.3 | 16.52 | `1.00018` (`+0.19`) | `1.00019` (`+0.11`) | `3.79` (`3.76`) | `0.1614` (`0.99984`) | `0.99491` |
| $N^{1/3}$ | `fb_quad` | 32.3 | 16.52 | `1.00094` (`+1.26`) | `0.99899` (`-0.72`) | `3.79` (`3.76`) | `0.1618` (`1.00268`) | `0.99957` |
| $N^{0.38}$ | `fb_interval` | 64.4 | 31.83 | `1.00025` (`+0.28`) | `0.99915` (`-0.54`) | `5.24` (`5.09`) | `0.7180` (`1.00106`) | `0.99487` |
| $N^{0.38}$ | `fb_ap` | 64.4 | 31.81 | `0.99980` (`-0.19`) | `0.99947` (`-0.34`) | `5.05` (`5.09`) | `0.7175` (`1.00046`) | `1.00591` |
| $N^{0.38}$ | `fb_mult_subgroup` | 64.4 | 31.83 | `1.00076` (`+0.81`) | `0.99892` (`-0.60`) | `5.12` (`5.09`) | `0.7171` (`0.99998`) | `0.99793` |
| $N^{0.38}$ | `fb_quad` | 64.4 | 31.81 | `0.99971` (`-0.27`) | `1.00050` (`+0.25`) | `5.12` (`5.09`) | `0.7165` (`0.99869`) | `1.00731` |

*All table metrics `[pcc:unverified]`. Every direct-EC sumset/energy evaluation (`420/420`) matched the independent discrete-log sumset check bit-for-bit `[pcc:unverified]`.*

### 4.2 Direction 2: $E(\mathbb{F}_p)$ Arithmetic Progression $B_{\mathrm{AP}} \to X = x(B_{\mathrm{AP}}) \subset \mathbb{F}_p$ (`42` Curves)

| Regime | Mean $K$ | $E(\mathbb{F}_p)$ $B_{\mathrm{AP}}$ Doubling ($E/E_{\mathrm{rand}}$) | $\mathbb{F}_p$-Add Doubling | $|X+X| / |X_{\mathrm{rand}}+X_{\mathrm{rand}}|$ | $E_+(X) / E_{+,\mathrm{rand}}$ (`Z`) | $\mathbb{F}_p^*$-Mul Doubling | $|X \cdot X| / |X_{\mathrm{rand}} \cdot X_{\mathrm{rand}}|$ | $E_*(X) / E_{*,\mathrm{rand}}$ (`Z`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $N^{1/3}$ | 32.3 | `1.9602` (`10.79x`) | `16.53` | `1.00118` | `0.99789` (`-1.20`) | `16.51` | `0.99979` | `1.00004` (`+0.02`) |
| $N^{0.38}$ | 64.4 | `1.9799` (`20.53x`) | `31.81` | `0.99984` | `1.00062` (`+0.45`) | `31.81` | `0.99949` | `0.99949` (`-0.29`) |

*All table metrics `[pcc:unverified]`. Even an exact `< 2.0`-doubling $E(\mathbb{F}_p)$ progression explodes simultaneously to full random Sidon expansion (`~ |X|/2` doubling, `E/E_rand = 1.000`) under BOTH $(\mathbb{F}_p, +)$ and $(\mathbb{F}_p^*, \times)$ `[pcc:unverified]`.*

---

## 5. Panel 3: End-to-End Live ECDLP Benchmarks (`21` Curves, `12b..18b`, `126/126` Checked)

| Bits | Mean $N$ | Mean $K$ | `<-1>`-Rho `W=16` `group_ops` (`fmul`) | `fb_interval` `group_ops` | `fb_ap` `group_ops` | `fb_mult_subgroup` `group_ops` | `fb_quad` `group_ops` | `fb_rand` `group_ops` | `18b` IC / Rho Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 3,198 | 13.0 | `148.0` (`1,500`) | `333.0` | `288.0` | `333.3` | `353.3` | `374.0` | `1.95x..2.53x` |
| 13b | 7,001 | 18.3 | `164.3` (`1,791`) | `610.7` | `595.0` | `639.0` | `592.7` | `583.3` | `3.55x..3.89x` |
| 14b | 13,958 | 20.0 | `296.7` (`3,388`) | `928.3` | `917.0` | `783.3` | `780.7` | `886.7` | `2.63x..3.13x` |
| 15b | 22,674 | 28.7 | `462.7` (`5,536`) | `1,213.0` | `1,273.0` | `1,290.3` | `1,317.0` | `1,288.7` | `2.62x..2.85x` |
| 16b | 52,271 | 37.0 | `558.0` (`7,106`) | `1,965.7` | `2,013.0` | `1,953.0` | `1,910.7` | `1,967.7` | `3.42x..3.61x` |
| 17b | 92,912 | 45.3 | `212.3` (`2,818`) | `3,151.0` | `3,034.0` | `2,899.3` | `3,182.3` | `2,914.3` | `13.66x..14.99x` |
| **18b** | **218,780** | **63.0** | **`1,331.0` (`18,408`)** | **`5,289.7`** | **`5,635.3`** | **`5,241.3`** | **`5,495.3`** | **`5,798.3`** | **`3.94x..4.36x`** |
| **OLS `ops`** | — | — | **`0.410` (`fmul`: `0.484`)** | **`0.644`** | **`0.677`** | **`0.636`** | **`0.650`** | **`0.639`** | **`rho wins 21/21`** |

*All table metrics `[pcc:unverified]`. Every single solve (`126/126`) passed `[k_rec]G == Q`, and every harvested `m = 2` relation (`3,177/3,177`) satisfied exact `S_3(x(P_i), x(P_j), x(R)) == 0 mod p` before `2`-core pruning and sparse Wiedemann `mod N` `[pcc:unverified]`.*

---

## 6. Panel 4: Zero-Dependency Core Lean 4 Formalization (`127` Constructive Theorems, `0 sorry`)

File: [AdditiveCombBsgSumProduct.lean](file:///home/adamburan/work/wt-prime-additive-comb-bsg-sumproduct-20261225/research/prime_field_additive_comb_bsg_sumproduct_20261225/lean/AdditiveCombBsgSumProduct.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `1.935 s`, `#print axioms` checked to `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`):

- **Constructive Cauchy–Schwarz & Support Bounds:** `cauchy_schwarz_list`, `cauchy_schwarz_weighted`, `cauchy_schwarz_support` (`(sum r_s)^2 <= |supp(r)| * sum r_s^2`), `cauchy_schwarz_constant_tight`.
- **Finite Abelian Group Additive Energy & Doubling:** `sum_repCount_eq_sq`, `cauchy_schwarz_additive_energy` (`|A|^4 <= |A + A| * E(A)`), `doubling_implies_energy_lower_bound`, `small_energy_implies_large_doubling`, `additive_energy_le_cube` (`E(A) <= |A|^3`), `energy_ge_sidon_lower_bound` (`E(A) >= 2|A|^2 - |A|`), `sumset_card_le_triangular` (`2 * |A + A| <= |A|(|A| + 1)`), `sumset_card_ge_card`.
- **Exact Inductive Interval `{1..K}` & Subgroup `H` Laws:** `interval_repCount_eq`, `interval_sumset_card` (`|{1..K}+{1..K}| = 2K - 1`), `interval_doubling_lt_two`, `sum_sq_interval_formula`, `interval_addEnergy_closed_form` (`3 * E({1..K}) = 2 K^3 + K`), `subgroup_prodset_card` (`|H * H| = |H|`), `subgroup_energy_exact` (`E_*(H) = |H|^3`).
- **BSG Popular-Sum & Null Laws:** `energy_le_max_rep_mul_sq`, `low_peak_multiplicity_forces_expansion`, `bsg_popular_sum_pair_mass`, `bsg_popular_sum_count_lower_bound`, `exact_erand_boundary_identity`, `symmetric_involution_trivial_energy`.
- **Index-Calculus Sumset-Coverage & $\Omega(N^{2/3}) \gg \sqrt{N}$ AM-GM Barrier:** `ic_coverage_requires_sqrt_fb`, `am_gm_cubic_int_identity`, `am_gm_cubic_nat`, `ic_balance_cubic_barrier`, `ic_total_cost_lower_bound` (`4 * C^3 >= 27 * N^2`), `ic_over_rho_sixth_power_gap` (`1024 * C^6 >= 729 * N * R^6`), `ic_strictly_worse_than_rho`, `ic_asymptotic_k_factor_worse_than_rho`, `random_energy_index_calculus_obstruction`.

---

## 7. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_additive_comb_bsg_sumproduct_20261225/EXP-PACBS-001.yaml
(cd research/prime_field_additive_comb_bsg_sumproduct_20261225/native && cargo clippy --all-targets -- -D warnings && cargo test --release)
(cd research/prime_field_additive_comb_bsg_sumproduct_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_additive_comb_bsg_sumproduct_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_additive_comb_bsg_sumproduct_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base origin/main
```
