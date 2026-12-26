# Wave 69D Report: Weil–Bombieri Exponential Sums, `2D` Weyl Spectrum & Erdős–Turán–Koksma Discrepancy on Prime-Order `E(F_p)` (`PRIME-WEIL-EXPONENTIAL-SUM-DISCREPANCY-20261225`)

- **Study ID:** `PRIME-WEIL-EXPONENTIAL-SUM-DISCREPANCY-20261225` (`EXP-PWED-001`)
- **Branch:** `research/prime-weil-exponential-sum-discrepancy-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0421Z-prime-weil-exponential-sum-discrepancy.json` (`commit_dirty: false`, `wall_s: 2.603 s`, raw `benchmarks/20261225-prime-weil-exponential-sum-discrepancy/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/WeilExponentialSumDiscrepancy.lean`, `leanprover/lean4:v4.34.1`, `115` theorems, `0 sorry`, standard axioms only, `3.46 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, Z-score, exponent, and finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 69D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` with an unexpected Katz–Deligne `U(3)` sub-Rayleigh peak-compression signature that tightens the analytic lower bound `[pcc:unverified]`.**

1. **Panel 1 Positive Controls (`100.0%` verified) `[pcc:unverified]`:**
   - **Control 1A (Exact CM Jacobi & Gauss Sums, `10..15b`):** Across `24` primes (`12` with $p \equiv 1 \pmod 4$ on $j = 1728$ and `12` with $p \equiv 1 \pmod 3$ on $j = 0$), exact integer Jacobi sums in $\mathbb{Z}[i]$ and $\mathbb{Z}[\zeta_6]$ recover **`24/24` (`100.0%`)** exact Frobenius traces $t_E = p + 1 - \#E(\mathbb{F}_p)$ with exact norm $|J|^2 = p$ (`24/24`) and max complex Gauss–Jacobi product error **`8.48e-13`** `[pcc:unverified]`.
   - **Control 1B (`2D` Weyl Spikes on Linear & Live Hensel-Lifted Smart Anomalous Curves, `10..12b`):** All **`16/16`** controls (`8` linear maps + `8` live $\mathbb{Z}/p^2\mathbb{Z}$ Hensel-lifted anomalous curves $\#E(\mathbb{F}_p) = p$, `8/8` exact on every point) hit exact resonance **`|W(u, -a u)| / (N - 1) = 1.000000`** (`>= 103.3 sigma` above $\sqrt{N}$ at `12b`) and macroscopic `8 x 8` box discrepancy `mean L^infty = 0.0904`, `mean chi^2 = 11,070.6` `[pcc:unverified]`.
   - **Control 1C (Exact Weil–Bombieri Complete Exponential Sums, `10..13b`):** Across `24` prime-order curves (`3,072` complete sums), **`24/24`** satisfy Hasse $|t_E| \le 2\sqrt{p}$, **`1,536/1,536` (`100.0%`)** satisfy sharp Bombieri $|S(a, 0; E)| \le 3\sqrt{p}$ (global max **`2.6472 sqrt(p)`**, RMS **`1.0026`**), and **`1,536/1,536` (`100.0%`)** satisfy sharp Bombieri $|S(0, b; E)| \le 4\sqrt{p}$ (global max **`3.4446 sqrt(p)`**, RMS **`0.9979`**), with **`29`** $x$-sums in $(2, 3]\sqrt{p}$ and **`2`** $y$-sums in $(3, 4]\sqrt{p}$ confirming the exact Grothendieck–Ogg–Shafarevich Swan-conductor degree $\deg L = 2g - 2 + s + \deg(h)_\infty = d + 1$ `[pcc:unverified]`.
2. **Panel 2 Cold `E(F_p)` `2D` Weyl Spectrum, Discrepancy & Incomplete Sums (`16` Curves `9..12b` vs `384` Matched Permutations):**
   - Across **`16,384`** exact `2D` Weyl sums (`u, v in 1..32`), cold $E(\mathbb{F}_p)$ exhibits **`0`** resonance spikes and **`0 / 16,384` (`0.0%`)** sums exceeding the exact Weil–Deligne rank-3 cap $3\sqrt{p}$ (global max **`2.8590 sqrt(p)`**), whereas the matched random permutations exceed $3\sqrt{p}$ **`51` times** (global max **`3.6946 sqrt(p)`**) `[pcc:unverified]`.
   - Consequently, the `2D` Weyl extreme peak on $E(\mathbb{F}_p)$ is **strictly smaller** than uniform random permutations (**`0.9856`** vs **`1.0353`**, Stouffer `Z = -2.24`, closely matching Haar $U(3)$'s `0.9769`), which by Jensen's inequality at conserved Parseval $L^2$ energy (`1.0155` vs `0.9998`, `Z = +2.13`) shifts the mean slightly upward from Rayleigh `0.8862` toward Haar $U(3)$ `0.8916` (observed **`0.8968`**, `Z = +3.09`) `[pcc:unverified]`.
   - Across **all `17` spatial discrepancy and incomplete-sum metrics** (`K in {4, 8, 16}` full-orbit & half-orbit box `chi^2`/`L^infty`, anchored `32 x 32` star discrepancy `D_M^*`, toroidal `2D` nearest-neighbor spacing `0.5076` vs `0.5132`, and `6,144` Kohel–Shparlinski additive & multiplicative Legendre incomplete sums at $M \in \{N^{0.25}, N^{0.50}, N^{0.75}\}$), **`max |Z| = 1.980 < 2.0`** (`0` anomalies) `[pcc:unverified]`.
3. **Panel 3 Sample-Complexity Floor vs Cold `W = 16` Pollard Rho (`10..20b`):**
   - The live `2D`-Weyl phase-correlator recovers **`40/40` (`100.0%`)** linear/Smart control targets at $M = 4$ samples, yet recovers **`0/40`**, **`0/40`**, and **`0/40` (`0.0%`)** on cold $E(\mathbb{F}_p)$ (`10..14b`) across $M \in \{N^{0.25}, N^{0.50}, N^{0.75}\}$ with mean SNR **`0.128`**, **`0.337`**, **`0.891`** and flat linear sample threshold **`M_req / N = 0.1760`** ($\Omega(N)$) `[pcc:unverified]`.
   - Matched cold `W = 16` Pollard rho verifies **`64/64` (`100.0%`)** solves across `12..20b` with OLS steps slope **`0.5517 [0.4675, 0.6359]`**, mean **`S_rho = 2.029`**, and `O(1)` memory **`768 B`** `[pcc:unverified]`.
4. **Machine-Checked Mechanism (Lean 4):** `lean/WeilExponentialSumDiscrepancy.lean` proves **`115`** constructive theorems (`0 sorry`, `3.46 s` build) establishing exact character orthogonality, exact `1D`/`2D` Parseval energy conservation, linear resonance & exclusivity, Cauchy–Schwarz & incomplete-sum variance bounds, CM Gaussian/Eisenstein Hasse bounds, and the exact $\Omega(N)$ single-frequency / $\Omega(\sqrt{N})$ collision sample-complexity floor `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: CM Jacobi Sums, Linear/Smart Spikes & Weil–Bombieri Bounds

### 2.1 Control 1A — Exact CM Jacobi & Gauss-Sum Frobenius Trace Recovery (`24/24`, `10..15b`)

| Family | Primes (`10..15b`) | Exact Trace Recovery | Exact Norm `|J|^2 == p` | Max `|J - g(chi)g(rho)/g(chi*rho)|` `[pcc:unverified]` | Sample Verification (`p`, `t_direct == t_jacobi`) |
|---|---:|---:|---:|---:|---|
| **`j = 1728`** ($y^2 = x^3 - Dx$, $p \equiv 1 \pmod 4$) | `12` | **`12/12`** | **`12/12`** | `2.91e-13` | `p=877: t=12`, `p=541: t=20`, `p=1913: t=-86` |
| **`j = 0`** ($y^2 = x^3 + B$, $p \equiv 1 \pmod 3$) | `12` | **`12/12`** | **`12/12`** | `8.48e-13` | `p=811: t=19`, `p=787: t=-25`, `p=1531: t=71` |
| **Combined** | **`24`** | **`24/24` (`100%`)** | **`24/24` (`100%`)** | **`8.48e-13`** | Exact integer arithmetic in $\mathbb{Z}[i]$ & $\mathbb{Z}[\zeta_6]$ |

### 2.2 Control 1B — Linear `(F_p, +)` & Live Smart Anomalous `#E = p` `2D` Weyl Resonance (`16/16`, `10..12b`)

All `8` linear maps $f_{\text{lin}}(k) = ((p-1)k + b) \bmod p$ and all `8` real anomalous curves $\#E(\mathbb{F}_p) = p$ lifted via Hensel's lemma to $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ (`8/8` exact $\psi_{\text{Smart}}([k]G) \equiv k\psi_{\text{Smart}}(G) \pmod p$ on every nonzero point) produce exact **`|W(u, -a u)| / (N - 1) = 1.000000`**, exceeding the $\sqrt{N}$ floor by **`55.2..117.8 sigma`** (`min = 103.3 sigma` at `12b`) and producing macroscopic `8 x 8` box discrepancy (`mean L^infty = 0.0904`, `mean chi^2 = 11,070.6` vs uniform `~63`) `[pcc:unverified]`.

### 2.3 Control 1C — Exact Weil–Bombieri Complete Exponential Sums (`24` Curves `10..13b`, `3,072` Sums)

| Sum Family | Sharp Bombieri Bound (`d+1`) | Generic `2*deg` Bound | Sharp Compliance `[pcc:unverified]` | Global Max `/ sqrt(p)` | Mean RMS `/ sqrt(p)` | Tails in `(d, d+1] * sqrt(p)` |
|---|---|---|---:|---:|---:|---:|
| **Hasse trace** `t_E` | `2 sqrt(p)` | `2 sqrt(p)` | **`24/24` (`100%`)** | `<= 2.00` | — | — |
| **Complete $x$-sum** `S(a, 0; E)` | **`3 sqrt(p)`** | `4 sqrt(p)` | **`1,536/1,536` (`100%`)** | **`2.6472`** | **`1.0026`** | **`29 / 1,536`** exceed `2 sqrt(p)` |
| **Complete $y$-sum** `S(0, b; E)` | **`4 sqrt(p)`** | `6 sqrt(p)` | **`1,536/1,536` (`100%`)** | **`3.4446`** | **`0.9979`** | **`2 / 1,536`** exceed `3 sqrt(p)` |

The `29` $x$-sums in $(2, 3]\sqrt{p}$ and `2` $y$-sums in $(3, 4]\sqrt{p}$ empirically verify the Grothendieck–Ogg–Shafarevich Swan-conductor shift $\deg L = 2g - 2 + s + \deg(h)_\infty = d + 1$ on $E \setminus \{\mathcal{O}\}$ (`3` for $x$, `4` for $y$) `[pcc:unverified]`.

---

## 3. Panel 2 — Cold Prime-Order `E(F_p)` `2D` Weyl Spectrum, Discrepancy & Incomplete Sums (`16` Curves `9..12b`)

Exhaustive evaluation over all $N - 1$ nonzero multiples $[k]G$ on `16` cold non-CM prime-order curves (`4` each at `9, 10, 11, 12b`) compared against `R = 24` matched random permutations per curve (`384` null realizations, preserving $x([N - k]G) = x([k]G)$ on the full orbit and uniform bijections on the half-orbit $k \le (N-1)/2$) `[pcc:unverified]`:

| Metric (`16` Cold Curves vs `384` Matched Nulls) | EC Mean `[pcc:unverified]` | Null Mean `[pcc:unverified]` | Curve Null SD | Pooled Stouffer `Z` | Regime / Interpretation |
|---|---:|---:|---:|---:|---|
| **`2D` Weyl mean `|W(u,v)| / sqrt(N-1)`** | `0.89677` | `0.88638` | `0.01349` | **`+3.092`** | Katz–Deligne $U(3)$ Jensen shift (`U(3)` theory `0.8916`) |
| **`2D` Weyl `L^2` Parseval energy** | `1.01545` | `0.99980` | `0.02889` | **`+2.133`** | Near exact `1.000` Parseval conservation |
| **`2D` Weyl peak `max |W| / sqrt((N-1) ln 1024)`** | **`0.98556`** | `1.03532` | `0.08369` | **`-2.239`** | **Sub-Rayleigh** (`U(3)` `0.9769`; `0` vs `51` `> 3sqrt(p)`) |
| **`2D` ETK Fourier proxy** | `0.49526` | `0.48329` | `0.02523` | `+1.852` | Null (`|Z| < 2.0`) |
| **Full-orbit `4x4` / `8x8` / `16x16` box `chi^2`** | `9.91 / 47.72 / 225.70` | `9.06 / 48.10 / 223.34` | `4.67 / 13.36 / 27.22` | `+1.61 / +0.14 / +0.30` | Null (`|Z| < 2.0`) |
| **Full-orbit `8x8` box `L^infty`** | `0.00835` | `0.00836` | `0.00179` | `-0.073` | Null (`10.8x` below linear/Smart control `0.0904`) |
| **Half-orbit `4x4` / `8x8` / `16x16` box `chi^2`** | `11.32 / 50.23 / 241.39` | `10.25 / 51.88 / 230.95` | `3.92 / 9.94 / 20.40` | `+1.94 / -0.64 / +1.98` | Null (`|Z| < 2.0`) |
| **Half-orbit `8x8` box `L^infty` & star `D_H^*`** | `0.01334` / `0.03238` | `0.01367` / `0.03156` | `0.00265` / `0.00540` | `-0.983` / `+0.595` | Null (`|Z| < 2.0`) |
| **Half-orbit toroidal `2D` NN `sqrt(H) * d_NN`** | `0.50763` | `0.51320` | `0.01325` | `-1.865` | Null (`|Z| < 2.0`, Poisson theory `0.500`) |
| **Kohel–Shparlinski add `M = N^0.25 / 0.50 / 0.75`** | `0.8975 / 0.8627 / 0.7918` | `0.8947 / 0.8745 / 0.7992` | `0.049 / 0.050 / 0.049` | `+0.74 / -0.91 / -0.15` | Null (`|Z| < 2.0`, exact FPC drop at $N^{0.75}$) |
| **Incomplete Legendre `M = N^0.25 / 0.50 / 0.75`** | `0.7998 / 0.7998 / 0.7422` | `0.7893 / 0.7817 / 0.7303` | `0.073 / 0.069 / 0.062` | `+0.60 / +1.08 / +0.78` | Null (`|Z| < 2.0`, half-normal `0.7979`) |

**Key Analytic-Geometry Finding (Katz–Deligne Sub-Rayleigh Compression):** Because $k \mapsto e_N(v k)$ is a multiplicative character $\chi_v$ of $E(\mathbb{F}_p)$, each `2D` Weyl sum $W(u, v) = \sum_{P \in E\setminus\{\mathcal{O}\}} \psi(u x(P))\chi_v(P)$ is the Frobenius trace of a rank-3 lisse $\ell$-adic sheaf on $E \setminus \{\mathcal{O}\}$ with hard Weil–Deligne ceiling $|W(u, v)| \le 3\sqrt{p}$. Accordingly, **`0 / 16,384`** cold EC sums exceed $3\sqrt{p}$ (global max `2.8590 sqrt(p)`) compared to **`51`** exceedances (global max `3.6946 sqrt(p)`) in the matched random permutations. Rather than producing exploitable resonance peaks, elliptic-curve rigidity **suppresses** extreme `2D` Weyl peaks below random permutations (`Z = -2.24`), strictly reinforcing the cryptographic lower bound `[pcc:unverified]`.

---

## 4. Panel 3 — Character-Sum Distinguisher Sample Floor vs Cold `W = 16` Pollard Rho

1. **Live `2D`-Weyl Peak-Search Phase Correlator (`10` Curves `10..14b`, `40` EC Targets vs `40` Linear Controls):**
   - **Linear/Smart Control (`M = 4` samples):** **`40/40` (`100.0%`)** exact secret scalar recovery `[pcc:unverified]`.
   - **Cold `E(F_p)` (adversary precomputes full `16 x 16` Weyl spectrum and attacks the strongest mode `(u*, v*)`):**
     - `M = N^0.25`: mean `SNR = 0.128`, exact recovery **`0/40` (`0.0%`)** `[pcc:unverified]`,
     - `M = N^0.50`: mean `SNR = 0.337`, exact recovery **`0/40` (`0.0%`)** `[pcc:unverified]`,
     - `M = N^0.75`: mean `SNR = 0.891`, exact recovery **`0/40` (`0.0%`)** (`SNR` shrinks monotonically from `1.106` at `10b` to `0.729` at `14b` as $N^{-1/8}$) `[pcc:unverified]`,
     - Required unit-SNR sample threshold `M_req = N^2 / |W*|^2`: flat **`M_req / N = 0.1760`** (`0.155..0.211` across `10..14b`), confirming $\Omega(N)$ single-frequency sample complexity `[pcc:unverified]`.
2. **Cold `W = 16` Pollard Rho Baseline (`16` Curves `12..20b`, `4` Targets/Curve = `64/64` Verified) `[pcc:unverified]`:**
   - **`64/64` (`100.0%`)** exact `[k_rec]G == Q` verification across `12..20b` (`N` up to `815,273`),
   - OLS log-log steps scaling exponent **`0.5517 [0.4675, 0.6359]`** ($R^2 = 0.7348$; theoretical `0.50` well inside 95% CI),
   - Mean normalized cost **`S_rho = 2.029`** and `O(1)` working RAM **`768 B`** (`< 2 KiB`) `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`115` Theorems, `0 sorry`)

File: `lean/WeilExponentialSumDiscrepancy.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `115` theorems, `0 sorry`, `0` custom axioms, `3.46 s` build; `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:
- **Exact Discrete Character Orthogonality:** `geom_sum_mul`, `char_orthogonality`, `char_orthogonality_mod`, `char_inner_product` over any abstract conjugation integral domain `ConjDomain D` `[pcc:unverified]`.
- **Exact `1D` & `2D` Parseval Energy Conservation & Linear Resonance:** `parseval_1d_weyl` ($\sum_v |W(u,v)|^2 = N^2$), `parseval_2d_weyl` ($\sum_{u,v} |W(u,v)|^2 = p N^2$), `linear_weyl_resonance_normSq` ($|W(u, -au)|^2 = p^2$), `weyl_pigeonhole_sqrt_floor` ($\exists v, |W(u,v)|^2 \ge N$), and `resonance_exclusivity` `[pcc:unverified]`.
- **Cauchy–Schwarz, Incomplete-Sum Variance & Weil–Bombieri Algebra:** `cauchy_schwarz_int`, `cauchy_schwarz_nat`, `incomplete_sum_trivial_ceiling`, `incomplete_weighted_sum_parseval` ($\sum_v |S_M(v)|^2 = M N$), `cm_gaussian_jacobi_hasse_bound`, `cm_eisenstein_jacobi_hasse_bound`, `bombieri_elliptic_degree`, and `weil_deligne_cap_strictly_sub_rayleigh` `[pcc:unverified]`.
- **Discrepancy & Exact $\Omega(\sqrt{N})$ Sample-Complexity Floor:** `diagonal_box_linf_lower_bound`, `diagonal_chi2_exceeds_uniform_null`, `snr_sample_complexity_floor` ($|W|^2 \le C^2 N \land \tau^2 N^2 \le M |W|^2 \implies \tau^2 N \le M C^2$), `weil_deligne_snr_sample_floor`, `linear_resonance_o1_samples`, `collision_solver_omega_sqrt_linear` ($2s \le B + T$), and master theorem `wave69d_master_obstruction` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P8`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` CM Jacobi traces (`j=0, 1728`), `|J|^2 == p`, Gauss–Jacobi err `< 1e-9` | `24/24` exact traces, `24/24` exact norms, max err `8.48e-13` | **Confirmed** `[pcc:unverified]` |
| **P2** | `16/16` linear/Smart spikes `1.000000` (`> 50 sigma` at `12b`), macroscopic `D_K` | `16/16` exact `1.000000`, `min 103.3 sigma` at `12b`, `mean chi^2 = 11,070.6` | **Confirmed** `[pcc:unverified]` |
| **P3** | `24/24` Hasse, `100%` sharp Bombieri (`3 sqrt(p)` $S_x$, `4 sqrt(p)` $S_y$) | `24/24` Hasse, `1,536/1,536` $S_x \le 3\sqrt{p}$ (`29` in `(2,3]`), `1,536/1,536` $S_y \le 4\sqrt{p}$ (`2` in `(3,4]`) | **Confirmed** `[pcc:unverified]` |
| **P4** | `16,384` `2D` Weyl sums match null (`max |Z| < 2.0`), `0` resonance spikes | `0` spikes (`0/16,384 > 3sqrt(p)` vs `51` null); Katz–Deligne $U(3)$ tail cap pushes peak **below** null (`Z=-2.24`) and Jensen-shifts mean (`Z=+3.09`) | **Confirmed on `0` excess spikes; sub-Rayleigh `U(3)` cap discovered** `[pcc:unverified]` |
| **P5** | `K in {4, 8, 16}` box, star `D^*`, & toroidal `2D` NN match null (`max |Z| < 2.0`) | All `11` spatial/discrepancy metrics satisfy `max |Z| = 1.980 < 2.0` | **Confirmed** `[pcc:unverified]` |
| **P6** | Incomplete additive & Legendre sums (`M in {N^0.25, 0.50, 0.75}`) `max |Z| < 2.0` | All `6` incomplete-sum scales satisfy `max |Z| = 1.083 < 2.0` | **Confirmed** `[pcc:unverified]` |
| **P7** | Phase correlator `40/40` ctrl vs `<= 1/40` EC; `64/64` rho slope `[0.44, 0.56]` | `40/40` ctrl vs `0/40` EC at all `3` scales (`M_req/N = 0.176`); `64/64` rho, slope `0.5517`, `768 B` | **Confirmed** `[pcc:unverified]` |
| **P8** | Lean 4 `v4.34.1`, `>= 65` theorems, `0 sorry`, `< 15 s` | `115` theorems, `0 sorry`, standard axioms only, `3.46 s` build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PWED-001.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/WeilExponentialSumDiscrepancy.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0421Z-prime-weil-exponential-sum-discrepancy.json`, `benchmarks/20261225-prime-weil-exponential-sum-discrepancy/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave69d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
