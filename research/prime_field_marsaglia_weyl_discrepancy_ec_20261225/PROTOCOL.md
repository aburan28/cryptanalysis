# Protocol: Marsaglia Hyperplane Collapse, Coveyou–MacPherson Spectral Test & Weyl–Koksma–Hlawka Discrepancy vs Prime-Order `E(F_p)` (`PRIME-MARSAGLIA-HYPERPLANE-WEYL-DISCREPANCY-SPECTRAL-EC-20261225`)

- **Study ID:** `PRIME-MARSAGLIA-HYPERPLANE-WEYL-DISCREPANCY-SPECTRAL-EC-20261225`
- **Expspec ID:** `EXP-PVDC-001`
- **Branch:** `research/prime-marsaglia-weyl-discrepancy-ec-20261225`
- **Base Commit:** `0f676a343`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 120` public constructive theorems, `0 sorry`), public synthetic primes and cold synthetic prime-order curves only.

## 1. Research Question

Linear Congruential Generators (`LCG`: $x_{n+1} \equiv a x_n + c \pmod p$) and additive $\mathbb{F}_p^+$ progressions ($x_k \equiv k g \pmod p$) fail **Marsaglia's Hyperplane Theorem** catastrophically—collapsing onto $\le (d! \, p)^{1/d}$ parallel hyperplanes detected in $O(1)$ by the **Coveyou–MacPherson dual-lattice Spectral Test** and Weyl trigonometric sums. On prime-order elliptic curves $E(\mathbb{F}_p)$, consecutive abscissas $(x([k]G), x([k+1]G))$ **do** satisfy an exact 1-dimensional algebraic incidence relation via the third Semaev summation polynomial:
$$S_3\big(x([k]G),\, x([k+1]G),\, x(G)\big) \equiv 0 \pmod p.$$
We test rigorously across five matched panels:
- **Q1 (Panel 1 — Marsaglia & Spectral Positive Control A):** Across `24` synthetic primes (`12b..22b`), do both $\mathbb{F}_p^+$ additive progressions and `LCG`s (both small multipliers $a \in [2, 17]$ and full-range random multipliers $a$) exhibit `24/24` (`100.0%`) exact Marsaglia hyperplane collapse with unit-modulus Weyl spectral coherence $|W(v^*)| = 1.0000$ on the dual-lattice vector $v^*$ and `24/24` (`100.0%`) exact $O(1)$ key/parameter recovery (OLS `ops30` slope `~0.00 << 0.50`) `[pcc:unverified]`?
- **Q2 (Panel 2 — Exact Algebraic `S_3` Curve-Incidence Positive Control B):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`) and `1,000` consecutive pairs per curve (`28,000` pairs total), does `S_3(x([k]G), x([k+1]G), x(G)) == 0 (mod p)` hold `28,000/28,000` (`100.0%`), and does exact $O(1)$ quadratic root extraction on `S_3(x(Q), X, x(G)) == 0` recover `{x([k-1]G), x([k+1]G)}` `28,000/28,000` (`100.0%`) without knowing `k` `[pcc:unverified]`?
- **Q3 (Panel 3 — Weyl–Koksma–Hlawka Equidistribution, Dual-Lattice Spectral Wall & Pure-`(G, Q)` Zero `k`-Leakage):** Despite `100.0%` exact `S_3` algebraic incidence, does mod-`p` wrap-around completely equidistribute $(x([k_0+j]G)/p, x([k_0+j+1]G)/p)$ in $[0, 1)^2$ across all `28` cold curves—with uniform 1D star discrepancy $D_M^*(1\mathrm{D})$, full `8x8` and `16x16` 2D grid occupancy (`0/28` Marsaglia-line collapse), zero dual-lattice Weyl peaks over `288` 2D (`[-8, 8]^2 \ {0}`) and `728` 3D (`[-4, 4]^3 \ {0}`) frequency vectors (`> 25 sigma` below `LCG`/`F_p^+` `1.0000`), `28,000/28,000` pure-`(G, Q)` forward `S_3` chain simulation, and `AUC ~ 0.50`, `MI_bc ~ 0.000` bits `[pcc:unverified]`?
- **Q4 (Panel 4 — End-to-End Live Benchmarks):** Do live `lcg_spectral_3output_o1_control` (`24/24`, `O(1)`) and `fp_plus_1output_o1_control` (`24/24`, `O(1)`) contrast sharply against `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `O(sqrt(N))`, `O(1)` RAM), `cold_ec_marsaglia_spectral_probe` (`0/28` cold solves), and `cold_ec_s3_orbit_extrapolation_probe` (`0/28` cold solves despite `100%` exact `S_3` step prediction) `[pcc:unverified]`?
- **Q5 (Panel 5 — Machine-Checked Lean 4 Certification):** Can we prove `>= 120` constructive zero-`sorry` theorems in zero-dependency core Lean 4 (`v4.34.1`, standard axioms `[propext, Quot.sound]` only) certifying Marsaglia's LCG/$\mathbb{F}_p^+$ hyperplane collapse and 3-output recovery, Semaev `S_3` symmetry/Vieta quadratic-root identities and pure-`(G, Q)` orbit simulatability, discrete Parseval/Erdős–Turán/chi-square occupancy walls, and the $\Omega(\sqrt{N})$ generic barrier plus `2^{256}` `secp256k1` arithmetic bounds `[pcc:unverified]`?

## 2. Panel 1: Marsaglia Hyperplane & Coveyou–MacPherson Spectral Positive Control A (`24` Primes `12b..22b`)

### 2.1 Prime Corpus (`24` Synthetic Primes)
Deterministically sampled from `SEEDS.json` (`panel1_prime_gen`) across bit-lengths:
`[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 21, 22, 22, 22, 22]`.
For each prime $p$, generate `M = 1,000` consecutive outputs from:
1. **`F_p^+` additive progression:** $x_j = (k_0 + j) \cdot g \bmod p$ ($g \in [2, p-2]$, $k_0 \in [2, p-2]$).
   - Dual-lattice vector $v^* = (-1, 1)$ has $\|v^*\| = \sqrt{2} \ll \sqrt{p}$ and exact Weyl sum $|W(v^*)| = \left|\frac{1}{M}\sum_{j=0}^{M-1} e^{2\pi i (-x_j + x_{j+1})/p}\right| = 1.0000$.
   - Exact `O(1)` 1-output recovery: $k_0 = x_0 \cdot g^{-1} \bmod p$ (`1` inversion + `1` multiplication, `ops30 = 31`).
2. **Small-multiplier `LCG` ($a \in [2, 8]$) and broader small-`a` ($a \in [2, 17]$):** $x_{n+1} = (a x_n + c) \bmod p$ with non-degenerate $x_1 \ne x_0$.
   - Exact dual-lattice vector $v^* = (-a, 1)$ has $\|v^*\| = \sqrt{a^2 + 1} \ll \sqrt{p}$ and exact Weyl sum $|W(v^*)| = 1.0000$.
   - 2D box-grid (`8x8` and `16x16`) occupancy collapses far below uniform and yields giant $\chi^2$.
   - Exact `O(1)` 3-output parameter recovery: $a = (x_2 - x_1)(x_1 - x_0)^{-1} \bmod p$, $c = (x_1 - a x_0) \bmod p$, verified on all `1,000` outputs.
3. **Random-multiplier `LCG` ($a \in [18, p-2]$):**
   - Gauss–Lagrange 2D reduction on the dual lattice $\Lambda^* = \mathbb{Z}(p, 0) + \mathbb{Z}(-a, 1)$ recovers a short dual vector $v_{\text{short}}^* = (h_1, h_2)$ satisfying $\|v_{\text{short}}^*\| \le \sqrt{2/\sqrt{3}} \, p^{1/2}$ (Marsaglia bound) and exact $|W(v_{\text{short}}^*)| = 1.0000$.
   - Exact `O(1)` 3-output recovery of $(a, c)$ verified on all `1,000` outputs.

## 3. Panel 2: Exact Algebraic `S_3` Curve-Incidence Positive Control B (`28` Cold Curves `12b..18b`)

### 3.1 Cold Prime-Order Curve Corpus (`28` Curves)
Deterministically sampled from `SEEDS.json` (`panel2_curve_gen`) across bit-lengths:
`[12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 18, 18, 18, 18]`.
Each curve $E: y^2 = x^3 + A x + B \pmod p$ satisfies:
- Strictly prime order $N = \#E(\mathbb{F}_p)$ (exact point count + Miller–Rabin), non-anomalous ($N \ne p$), $4A^3 + 27 B^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$.
- Generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ and cold starting scalar $k_0 \in [10, N - 1015]$ (guaranteeing all `1,003` consecutive points $[k_0 + j]G$ are affine and distinct from $\pm G$).

### 3.2 Exact `S_3` Incidence & `O(1)` Quadratic Root Prediction
Using the third Semaev summation polynomial:
$$S_3(x_1, x_2, x_3) = (x_1 - x_2)^2 x_3^2 - 2\big((x_1 + x_2)(x_1 x_2 + A) + 2 B\big) x_3 + (x_1 x_2 - A)^2 - 4 B(x_1 + x_2) \pmod p,$$
for every curve and every $j \in \{0, \dots, 999\}$ (`28,000` consecutive pairs):
1. Verify $S_3(x([k_0+j]G), x([k_0+j+1]G), x(G)) \equiv 0 \pmod p$ (`28,000/28,000`).
2. Given ONLY $(x(Q), x(G))$ where $Q = [k_0+j]G$ (blind to $k_0+j$), solve the quadratic $S_3(x(Q), X, x(G)) \equiv 0 \pmod p$ via Tonelli–Shanks in $\mathbb{F}_p$ and verify exact unordered root-set match $\{r_1, r_2\} = \{x([k_0+j-1]G), x([k_0+j+1]G)\}$ (`28,000/28,000`).

## 4. Panel 3: Cold `E(F_p)` Weyl–Koksma–Hlawka Equidistribution & Marsaglia Non-Existence Wall (`28` Curves `12b..18b`)

### 4.1 Panel 3A — 1D Star Discrepancy $D_M^*$ & 2D Box-Grid Discrepancy / Occupancy
Across all `28` cold curves (`M = 1,000` consecutive points `[k_0 + j]G`):
- Exact 1D Kolmogorov–Smirnov star discrepancy $D_M^*(1\mathrm{D}) = \max_{1 \le i \le M} \max(|i/M - u_{(i)}|, |u_{(i)} - (i-1)/M|)$ of $u_j = x([k_0+j]G)/p$.
- Exact 2D box-grid occupancy, Pearson $\chi^2$, and grid star discrepancy $D_M^*(2\mathrm{D})$ of $(u_j, u_{j+1}) \in [0, 1)^2$ on BOTH `8x8` (`64` cells) and `16x16` (`256` cells) grids, compared directly against Panel 1 `LCG` and `F_p^+` controls.

### 4.2 Panel 3B — 2D & 3D Dual-Lattice Weyl Trigonometric Spectral Audit
For every curve and `M = 1,000` consecutive coordinates:
- Evaluate exact 2D Weyl sums $|W(h_1, h_2)| = \left|\frac{1}{M}\sum_{j=0}^{M-1} e^{2\pi i (h_1 x_j + h_2 x_{j+1})/p}\right|$ over ALL `288` non-zero vectors $(h_1, h_2) \in [-8, 8]^2 \setminus \{0\}$.
- Evaluate exact 3D Weyl sums $|W(h_1, h_2, h_3)|$ over ALL `728` non-zero vectors $(h_1, h_2, h_3) \in [-4, 4]^3 \setminus \{0\}$.
- Compare $\max_h |W(h)|$ and RMS $|W(h)|$ against theoretical Rayleigh noise floor $\sqrt{(\ln(\#H/2) + \gamma)/M}$ and against Panel 1 `LCG`/`F_p^+` exact `1.0000` peaks (`> 25 sigma` separation).

### 4.3 Panel 3C — Pure-`(G, Q)` Next-State Simulation & Zero `k`-Leakage Audit
Across `28` cold curves $\times$ `1,000` cold random targets $Q_j = [k_j]G$ (`28,000` instances):
- Simulate `(x(Q_j), x(Q_j + G), x(Q_j + [2]G))` strictly from `(E, G, Q_j)` (zero access to `k_j`) and verify `28,000/28,000` (`100.0%`) exact match with `(x([k_j]G), x([k_j+1]G), x([k_j+2]G))`.
- Compute ROC-`AUC` (predicting $k_j \ge N/2$ and $k_j \bmod 2$) and Miller–Madow bias-corrected mutual information `MI_bc` (in bits, `8`-bin discretization) between 2D/3D local spectral features and `k_j`.

## 5. Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + `24` Control Primes `12b..22b`)

Using shared counted prime-field arithmetic (`ops30 = fmul + 30 * finv`, `wall_ms`, `peak_bytes`):
1. `lcg_spectral_3output_o1_control` (`24/24` primes `12..22b`, exact 3-output `(a, c)` recovery, `O(1)`).
2. `fp_plus_1output_o1_control` (`24/24` primes `12..22b`, exact 1-output `k` recovery, `O(1)`).
3. `cold_ec_pollard_rho_w16_neg` (`112/112` solves: `28` cold curves $\times$ `4` targets, Teske `W = 16` walk with Brent cycle detection, `O(sqrt(N))`, `O(1)` RAM).
4. `cold_ec_marsaglia_spectral_probe` (`28` cold curves: searches `288` 2D + `728` 3D dual vectors for a hyperplane peak $|W(h)| > 0.50$ to extract a linear relation mod `p` and solve for `k`).
5. `cold_ec_s3_orbit_extrapolation_probe` (`28` cold curves: deterministic `S_3` quadratic root chaining from `(G, Q)` over a bounded sub-$\sqrt{N}$ budget $T = 2\lceil N^{1/4}\rceil$ steps to attempt reaching `O` or `G` without generic `sqrt(N)` collision search).

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 120` Public Theorems, `0 sorry`)

- File: `lean/MarsagliaWeylDiscrepancyEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 120` public `theorem` declarations, `0 sorry`, standard axioms `[propext, Quot.sound]` only).
- Formalizes:
  1. Exact Marsaglia Hyperplane Theorem for `LCG` and $\mathbb{F}_p^+$ (1-step, 2-step, annihilator, hyperplane count, and exact 3-output / 1-output recovery),
  2. Semaev `S_3` full $S_3$-symmetry, elementary symmetric form, quadratic Vieta sum/product/discriminant factorization `16 y_1^2 y_2^2`, and pure-`(G, Q)` $O(j)$-orbit simulatability without `k`,
  3. Discrete Parseval / energy conservation, Marsaglia unit-coherence vs random noise floor, chi-square grid-occupancy wall, and Erdős–Turán / box-discrepancy lower bounds,
  4. Generic $\Omega(\sqrt{N})$ birthday/AM-GM wall, bounded `S_3` orbit coverage impossibility, and `2^{256}` `secp256k1` arithmetic certification.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 control failing exact `|W(v^*)| == 1.0000` (within `1e-9`) or exact $O(1)$ key/parameter recovery invalidates Panel 1.
- Any Panel 2 `S_3` incidence or quadratic root mismatch out of `28,000` pairs invalidates Panel 2.
- Any Panel 4 Pollard $\rho$ solve failing `[k_rec]G == Q` out of `112` solves invalidates Panel 4.
- Any `sorry`, custom `axiom`, or `native_decide` in Lean 4 invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
