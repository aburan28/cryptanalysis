# Wave 69A: Prime-Field $E(\mathbb{F}_p)$ Cayley Expander Spectral Gap, Fiedler Laplacian Embeddings, and Pollard-Rho Mixing Optimality

- **Study ID:** `PRIME-CAYLEY-EXPANDER-SPECTRAL-GAP-20261225` (`EXP-PCES-001`)
- **Branch:** `research/prime-cayley-expander-spectral-gap-20261225`
- **Implementation Commit:** `e3317f442648fb49ff73a58cb5307d7af2924c5e`
- **Verdict:** **`CLOSED_OBSTRUCTED`** (`falsifier_triggered = false`, clean-tree `benchrec` wall `11.337 s < 20 s`, `commit_dirty = false`) `[pcc:unverified]`
- **Formalization:** Zero-dependency core Lean 4 (`v4.34.1`, [`CayleyExpanderSpectralGap.lean`](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/lean/CayleyExpanderSpectralGap.lean)) — `114` constructive kernel-checked theorems, `0 sorry`, standard axioms only (`[propext, Quot.sound]`) `[pcc:unverified]`

![Wave 69A Summary](REPORT.svg)

---

## 1. Executive Summary

We investigate whether **spectral graph theory** — specifically Fiedler-vector ($v_2$) normalized Laplacian embeddings, Cheeger conductance partitioning $h(G)$, or slow-mixing bottlenecks on coordinate-induced $E(\mathbb{F}_p)$ graphs ($S_3$-relation graphs $G_{S_3}(B)$, $x$-window proximity graphs $G_x(\delta)$, and $r$-adding Cayley graphs $\mathrm{Cay}(E(\mathbb{F}_p), \pm S)$) — can recover scalar ordering $k$, subgroup cosets, or any sub-rho ($< O(\sqrt{N})$) discrete-log shortcut on cold prime-order elliptic curves $E(\mathbb{F}_p)$. Conversely, we measure and formally establish how the exact **Cayley-graph spectral gap** $1 - \lambda_2$ quantitatively governs both Expander Mixing Lemma edge discrepancy and $r$-adding Pollard rho collision optimality `[pcc:unverified]`.

All three preregistered panels passed cleanly with zero falsifiers triggered (`11.334 s` sweep runtime, `11.337 s` `benchrec` wall, `commit_dirty = false`) `[pcc:unverified]`:

1. **Panel 1 (Positive Controls — 100.0% Calibrated Recovery `[pcc:unverified]`):**
   - **Control 1A (Scrambled $\mathbb{Z}/N\mathbb{Z}$ $2$-Generator Cycles, $N \in \{509, 1009, 2003\}$):** Monotone lazy-power deflated Lanczos matches exact $\lambda_2 = \cos(2\pi/N)$ with `0.00e+00` error across all `3/3` sizes ($1 - \lambda_2 = \Theta(1/N^2)$ with $(1-\lambda_2)N^2 = 19.739 \approx 2\pi^2$), and the Fiedler pair $(v_2, v_3)$ recovers `100.0%` of the cyclic discrete-log ordering $k$ (`|circular_corr| = 1.000000`, adjacent ordering accuracy `100.0%` on `3/3`) `[pcc:unverified]`.
   - **Control 1B (Planted Composite-Order Subgroup Cosets, $2 \mid \#E$ and $3 \mid \#E$):** Across `4/4` composite-order $E(\mathbb{F}_p)$ graphs ($d_{\mathrm{in}} = 16, d_{\mathrm{out}} = 1$), Cheeger conductance drops to `0.0588` ($c=2$) and `0.0398` ($c=3$) with $\lambda_2 \in [0.8889, 0.9465]$, and Fiedler spectral clustering recovers `100.0%` of exact $k \bmod 2$ and $k \bmod 3$ cosets `[pcc:unverified]`.

2. **Panel 2 (Cold Prime-Order $E(\mathbb{F}_p)$ Spectral Gap, Alon–Roichman Rapid Mixing & Fiedler Leakage Audit — 16 Curves, `9..12b` `[pcc:unverified]`):**
   - **Exact $r$-Adding Cayley Spectrum (`r in {2, 4, 8, 16, 32}`):** Mean $\lambda_2$ collapses monotonically from `0.9917` (`r = 2`) to `0.3482` (`r = 32`, $\lambda_* = 0.3721$ approaching the Ramanujan floor `0.2480`), widening spectral gap $1 - \lambda_2$ by `78.5x` (`0.0083 -> 0.6518`) and cutting exact lazy total-variation mixing time $t_{\mathrm{mix}}(1/4)$ by `232.3x` across the cohort (`1,189.50 -> 5.12` steps; at `12b`, `2,442.25 -> 6.00` steps, a `407.0x` collapse from $\Theta(N)$ to $O(\log N)$) `[pcc:unverified]`. Exact DFT vs deflated Lanczos discrepancy is `0.00000000` (`< 1e-8`) across all `16/16` curves `[pcc:unverified]`.
   - **Coordinate-Induced $S_3$-Relation Graph $G_{S_3}(B)$ ($|B| = 16, d = 32$):** $G_{S_3}(B)$ is an exact $32$-regular symmetric Abelian sum graph with mean $\lambda_2 = 0.5158$ and Cheeger conductance $h(G) = 0.2939$ (exact DFT vs Lanczos error `0.00000000`), statistically indistinguishable from matched random Abelian sum graphs (cohort $Z_{\lambda_2} = -1.22$, $Z_h = +1.72$) and leaking zero scalar bits: mean `|corr(v_2, cos(2 pi k/N))| = 0.000000`, `AUC(k < N/2) = 0.4968` ($Z = -0.54$), `AUC(LSB) = 0.5005` ($Z = +0.08$), `AUC(k mod 3) = 0.4999` ($Z = -0.02$) `[pcc:unverified]`.
   - **$x$-Window Proximity Graph $G_x(\delta)$ (`|x(P) - x(Q)| <= delta`):** Exhibits a severe geometric bottleneck in $\mathbb{F}_p$ $x$-coordinate space (mean $\lambda_2 = 0.9999$, Cheeger $h = 0.00046$, mean `|corr(v_2, x)| = 0.7175`), yet this geometric embedding is completely orthogonal to discrete-log scalars: mean `|corr(v_2, cos(2 pi k/N))| = 0.0412` (vs Erdős–Rényi null `0.0295`), `AUC(k < N/2) = 0.4997` ($Z = -0.05$), `AUC(LSB) = 0.5000` ($Z = -0.002$), `AUC(k mod 3) = 0.5019` ($Z = +0.32$), `0` scalar recovery `[pcc:unverified]`. Across all `8` cohort tests, `max |Z_cohort| = 1.722 < 2.0` `[pcc:unverified]`.

3. **Panel 3 (Expander Mixing Lemma & Live `12..18b` $r$-Adding Pollard Rho Optimality `[pcc:unverified]`):**
   - **Exact EML Verification:** Across `12,288 / 12,288` (`100.0%`) vertex subset pairs (`x`-intervals, scalar-intervals, uniform random subsets) on `16` curves $\times$ `2` graph families ($G_{S_3}(B)$ and $\mathrm{Cay}(E(\mathbb{F}_p), \pm S)$), both standard and tight Expander Mixing Lemma inequalities hold with `0` violations (`max_ratio_std = 0.3530`, `max_ratio_tight = 0.4863`) `[pcc:unverified]`.
   - **Live Verified Pollard Rho (`12..18b`, `1,920 / 1,920` Verified `[k_rec]G == Q`):** Teske collision inflation $C_{\mathrm{Teske}} = T_{\mathrm{coll}} / \sqrt{\pi N / 2}$ drops sharply as the Cayley spectral gap $1 - \lambda_2$ widens: from `5.1179x` at `r = 2` (mean gap `0.0003`, scaling slope `0.6603` — worse than $\sqrt{N}$ and climbing from `3.376x` at `12b` to `6.584x` at `18b`) to `1.3682x` (`r = 4`, gap `0.0190`), `1.0216x` (`r = 8`, gap `0.1598`), `1.0246x` (`r = 16`, gap `0.3556`), and `1.0118x` (`r = 32`, gap `0.5074`, OLS log-log slope `0.5144`, confirming the optimal $\Omega(\sqrt{N})$ birthday floor with zero sub-rho escape) `[pcc:unverified]`.

---

## 2. Panel 1: Positive Controls (Calibration of Fiedler & Cheeger Pipeline)

To ensure our zero-dependency symmetric Lanczos eigensolver and Cheeger sweep have full sensitivity whenever low-conductance geometric or subgroup structure exists, we test two positive controls on randomly scrambled vertex indices (hiding all discrete-log labels $k$ from the solver).

### 2.1 Control 1A — Scrambled $\mathbb{Z}/N\mathbb{Z}$ $2$-Generator Cycle Graphs

| Label | Bits | $N$ | Exact $\lambda_2$ | Lanczos $\lambda_2$ | $|\Delta \lambda_2|$ | Gap $1 - \lambda_2$ | $(1 - \lambda_2) N^2$ | $|\mathrm{circ\_corr}|$ | Order Recovery |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cyc-9b` | 9 | 509 | `0.99992381` | `0.99992381` | `0.00e+00` | `7.62e-05` | `19.7390` | `1.000000` | `100.0%` |
| `cyc-10b` | 10 | 1009 | `0.99998061` | `0.99998061` | `0.00e+00` | `1.94e-05` | `19.7391` | `1.000000` | `100.0%` |
| `cyc-11b` | 11 | 2003 | `0.99999508` | `0.99999508` | `0.00e+00` | `4.92e-06` | `19.7392` | `1.000000` | `100.0%` |

*All figures in Table 2.1 are empirical measurements `[pcc:unverified]`.* The spectral gap scales exactly as $2\pi^2 / N^2$ ($2\pi^2 \approx 19.7392$), and the orthogonal Fiedler pair $(v_2, v_3)$ recovers `100.0%` of the hidden cyclic discrete-log ordering on `3/3` controls `[pcc:unverified]`.

### 2.2 Control 1B — Planted Composite-Order Subgroup Coset Graphs ($2 \mid \#E$ and $3 \mid \#E$)

| Label | $p$ | $\#E(\mathbb{F}_p)$ | Cosets $c$ | $(d_{\mathrm{in}}, d_{\mathrm{out}})$ | $\lambda_2$ | $\lambda_3$ | Cheeger $h(G)$ | Coset Recovery |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| `coset2-a` | 521 | 566 | 2 | `(16, 1)` | `0.8889` | `0.6921` | `0.0588` | `100.0%` |
| `coset2-b` | 523 | 562 | 2 | `(16, 1)` | `0.8889` | `0.5340` | `0.0588` | `100.0%` |
| `coset3-a` | 607 | 633 | 3 | `(16, 1)` | `0.9465` | `0.9455` | `0.0398` | `100.0%` |
| `coset3-b` | 613 | 579 | 3 | `(16, 1)` | `0.9457` | `0.9455` | `0.0398` | `100.0%` |

*All figures in Table 2.2 are empirical measurements `[pcc:unverified]`.* Whenever a composite-order subgroup bottleneck exists, Cheeger conductance collapses below `0.06` and spectral clustering recovers `100.0%` (`4/4`) of exact $k \bmod 2$ and $k \bmod 3$ labels `[pcc:unverified]`.

---

## 3. Panel 2: Exact Cayley Spectral Gap, Rapid Mixing & Coordinate-Graph Fiedler Audit

### 3.1 Exact Abelian $r$-Adding Cayley Spectrum & Lazy TV Mixing Time (`16` Curves, `9..12b`)

Across all `16` cold prime-order $E(\mathbb{F}_p)$ curves ($N \in [269, 2143]$), exact character sums $\lambda_j = \frac{1}{r}\sum_{m=1}^r \cos(2\pi j s_m / N)$ agree with zero-dependency deflated Lanczos to `0.00000000` max discrepancy (`r = 16` cross-check across all `16` curves) `[pcc:unverified]`:

| Generators $r$ | Degree $d=2r$ | Mean $\lambda_2$ | Mean $\lambda_*$ | Mean Gap $1-\lambda_2$ | Ramanujan $\frac{2\sqrt{2r-1}}{2r}$ | Cohort Mean $t_{\mathrm{mix}}(1/4)$ | `12b` Mean $t_{\mathrm{mix}}(1/4)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `4` | `0.9917` | `0.9953` | `0.0083` | `0.8660` | `1189.50` | `2442.25` |
| `4` | `8` | `0.9024` | `0.9293` | `0.0976` | `0.6614` | `38.12` | `90.00` |
| `8` | `16` | `0.7089` | `0.7506` | `0.2911` | `0.4841` | `9.56` | `11.50` |
| `16` | `32` | `0.4912` | `0.5215` | `0.5088` | `0.3480` | `6.00` | `7.00` |
| `32` | `64` | `0.3482` | `0.3721` | `0.6518` | `0.2480` | `5.12` | `6.00` |

*All figures in Table 3.1 are empirical measurements `[pcc:unverified]`.* Moving from `r = 2` to `r = 32` expands the spectral gap by `78.5x` and collapses exact TV mixing time from `2,442.25` steps (`12b`, $\Theta(N)$) to `6.00` steps ($O(\log N)$, a `407.0x` reduction) `[pcc:unverified]`.

### 3.2 Coordinate-Induced $G_{S_3}(B)$ and $G_x(\delta)$ vs Matched Nulls & Fiedler Scalar Leakage

| Graph Family (`16` Curves, `9..12b`) | Mean $\lambda_2$ | Mean Cheeger $h(G)$ | Null Spectral Comparison | Mean $|\mathrm{corr}(v_2, \cos\frac{2\pi k}{N})|$ | Mean $\mathrm{AUC}(k < N/2)$ ($Z$) | Mean $\mathrm{AUC}(\mathrm{LSB})$ ($Z$) | Mean $\mathrm{AUC}(k \bmod 3)$ ($Z$) |
|---|---:|---:|---|---:|---:|---:|---:|
| $G_{S_3}(B)$ (`|B|=16, d=32`) | `0.5158` | `0.2939` | Abelian null $Z_{\lambda_2} = -1.22$, $Z_h = +1.72$; ER $\lambda_2 = 0.3341$ | `0.000000` | `0.4968` (`-0.54`) | `0.5005` (`+0.08`) | `0.4999` (`-0.02`) |
| $G_x(\delta)$ (`|x(P)-x(Q)| <= delta`) | `0.9999` | `0.00046` | Geometric $x$-cut (`|corr(v_2, x)| = 0.7175`) | `0.0412` | `0.4997` (`-0.05`) | `0.5000` (`-0.002`) | `0.5019` (`+0.32`) |
| Erdős–Rényi $G(N, 32/N)$ null | `0.3341` | `0.3928` | Unstructured non-Abelian expander floor | `0.0295` | `0.5000` (ref) | `0.5000` (ref) | `0.5000` (ref) |

*All figures in Table 3.2 are empirical measurements `[pcc:unverified]`.* Two complementary structural obstructions close the entire spectral attack surface on cold prime-order $E(\mathbb{F}_p)$:
- **Group-Law Coordinate Graphs ($G_{S_3}(B)$):** Connecting $(P, Q)$ iff $x(P + Q) \in B$ induces an exact $2|B|$-regular symmetric Abelian sum graph whose eigenbasis consists of Fourier characters $\cos(2\pi j k/N), \sin(2\pi j k/N)$ with eigenvalues $\pm \frac{1}{|B|}\sum_{x(R)\in B}\cos(2\pi j k_R/N)$. Because the discrete logs $k_R$ of small-$x$ points behave pseudorandomly in $\mathbb{Z}/N\mathbb{Z}$, $G_{S_3}(B)$ is an Alon–Roichman expander (`s3_lam2 = 0.5158`, `h = 0.2939`, matching random Abelian sum graphs with `Z = -1.22`, and showing zero low-conductance communities; the small offset above Erdős–Rényi `0.3341` is the exact Abelian $\sqrt{(\log N)/d}$ vs non-Abelian $2/\sqrt{d}$ character-sum extreme-value factor) `[pcc:unverified]`. Its Fiedler vector selects a pseudorandom high frequency $j^* \neq 1$, giving exact `0.000000` correlation with $\cos(2\pi k/N)$ and chance `0.500` AUC across every scalar predicate `[pcc:unverified]`.
- **Pure Coordinate-Proximity Graphs ($G_x(\delta)$):** Connecting points by $|x(P) - x(Q)| \le \delta$ creates a strong 1D geometric bottleneck along the $x$-axis ($\lambda_2 = 0.9999$, $h = 0.00046$, $|\mathrm{corr}(v_2, x)| = 0.7175$), proving that Fiedler embedding does find $\mathbb{F}_p$-coordinate geometry — yet the discrete-log map $k \mapsto x([k]G)$ scrambles those geometric communities into white noise in $\mathbb{Z}/N\mathbb{Z}$ (`AUC in [0.4997, 0.5019]`, `|Z| <= 0.32`) `[pcc:unverified]`.

---

## 4. Panel 3: Expander Mixing Lemma & Spectral-Gap-to-Pollard-Rho Optimality

### 4.1 Exact Expander Mixing Lemma Audit (`12,288` Subset Pairs)

Across all `16` prime-order curves from Panel 2 and both $32$-regular graph families ($G_{S_3}(B)$ and $\mathrm{Cay}(E(\mathbb{F}_p), \pm S)$ at $r = 16$), we evaluated `128` subset pairs $(A, B)$ per family across three subset classes (`x`-intervals, scalar-intervals, uniform random subsets; `16 * 2 * 3 * 128 = 12,288` pairs total) `[pcc:unverified]`:

- **Standard EML** $|e(A, B) - \frac{d}{N}|A||B|| \le (d \lambda_*) \sqrt{|A||B|}$: **`12,288 / 12,288` (`100.0%`) satisfied**, `0` violations, maximum tightness ratio `0.3530` `[pcc:unverified]`.
- **Tight EML** $|e(A, B) - \frac{d}{N}|A||B|| \le (d \lambda_*) \sqrt{|A|(1 - |A|/N)|B|(1 - |B|/N)}$: **`12,288 / 12,288` (`100.0%`) satisfied**, `0` violations, maximum tightness ratio `0.4863` `[pcc:unverified]`.

Near-Ramanujan discrepancy quantitatively forbids any $x$-interval, scalar-interval, or arbitrary vertex subset $B \subset E(\mathbb{F}_p)$ from accumulating super-random $S_3$ edges above $\frac{d}{N}|B|^2 + (d\lambda_*)|B|$ `[pcc:unverified]`.

### 4.2 Live Verified `12..18b` $r$-Adding Pollard Rho Collision Optimality (`1,920 / 1,920` Checked `[pcc:unverified]`)

Across `8` cold prime-order $E(\mathbb{F}_p)$ curves (`2` each at `12b, 14b, 16b, 18b`) and `r in {2, 4, 8, 16, 32}`, all `1,920 / 1,920` (`100.0%`) solves verified $[k_{\mathrm{rec}}]G == Q$ `[pcc:unverified]`:

| Generators $r$ | Mean Cayley $\lambda_2$ | Mean Gap $1 - \lambda_2$ | Mean Teske Ratio $T_{\mathrm{coll}} / \sqrt{\pi N / 2}$ | OLS $\log_2$ Slope $\alpha(r)$ | `12b` Teske | `14b` Teske | `16b` Teske | `18b` Teske |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `0.9997` | `0.0003` | `5.1179x` | `0.6603` | `3.3756x` | `4.4683x` | `6.0437x` | `6.5838x` |
| `4` | `0.9810` | `0.0190` | `1.3682x` | `0.5150` | — | — | — | — |
| `8` | `0.8402` | `0.1598` | `1.0216x` | `0.4893` | — | — | — | — |
| `16` | `0.6444` | `0.3556` | `1.0246x` | `0.5210` | — | — | — | — |
| `32` | `0.4926` | `0.5074` | `1.0118x` | `0.5144` | `0.9636x` | `1.0332x` | `1.0106x` | `1.0398x` |

*All figures in Table 4.2 are empirical measurements `[pcc:unverified]`.* At `r = 2`, the vanishing Cayley spectral gap (`0.00053` at `12b` down to `0.00002` at `18b`) causes slow mixing and growing collision inflation (`3.38x -> 6.58x`, super-$\sqrt{N}$ slope `0.6603`) `[pcc:unverified]`. Widening the Cayley spectral gap via $r = 32$ (`gap = 0.5074`) drives collision steps straight onto the optimal `1.0118x` birthday floor (`slope = 0.5144`), confirming both rapid-mixing optimality and zero sub-rho escape `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization

[`lean/CayleyExpanderSpectralGap.lean`](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/lean/CayleyExpanderSpectralGap.lean) compiles cleanly under `leanprover/lean4:v4.34.1` with **zero external dependencies**, **`114` constructive theorems**, **`0 sorry`**, and **only `[propext, Quot.sound]`** axioms `[pcc:unverified]`:

1. **Finite Sums, Lagrange Identity & Exact Cauchy–Schwarz:** `lagrange_identity`, `cauchy_schwarz_int`, `orthPart_sum_zero`, `orthPart_normSq`, `sumFin_sq_le_n_mul_normSq`.
2. **Symmetric $d$-Regular Adjacency & Laplacian Operators:** `adj_const_eigenvector` ($A \mathbf{1} = d \mathbf{1}$), `adj_symm_bilinear`, `adj_preserves_orth`, `lap_const_zero`, `lap_quad_form_identity` ($2\langle f, Lf\rangle = \sum_{u,v} A_{uv}(f_u - f_v)^2$), `lap_quad_form_nonneg`.
3. **Exact Expander Mixing Lemma:** `edgesBetween_orth_identity`, `expander_mixing_lemma_tight`, `expander_mixing_lemma` ($(N e(A,B) - d|A||B|)^2 \le N^2 \mu^2 |A||B|$), `eml_zero_mu_exact`.
4. **Cheeger / Spectral-Gap Conductance Bound:** `lap_quad_ind_eq_cutEdges`, `spectral_bound_implies_gap_lower`, `cut_expansion_lower_bound`, `cheeger_easy_inequality` ($(d-\mu_2)|S| \le 2 e(S, \bar{S})$, i.e. $1 - \lambda_2 \le 2 h(G)$), `cheeger_volume_form`, `no_low_conductance_community`.
5. **$S_3$-Relation Subgraph Edge-Count Cap:** `s3_subgraph_edge_sq_cap`, `s3_subgraph_edge_cap` ($N e(B,B) \le d|B|^2 + N \mu |B|$), `s3_subgraph_edge_cap_tight`, `independent_set_cap`.
6. **Symmetric $r$-Adding Cayley Walks on $\mathbb{Z}/N\mathbb{Z}$:** `cayleyEntry_symm`, `uniform_stationary`, `iterAdj_preserves_sum`, `iterAdj_l2_contraction` ($\|A^t f_\perp\|^2 \le \mu^{2t}\|f_\perp\|^2$), `spectral_gap_faster_contraction`.
7. **Rapid-Mixing $\Omega(\sqrt{N})$ Birthday Floor & Synthesis:** `two_mul_pairCount`, `birthday_collision_below_half`, `birthday_omega_sqrt_floor` ($N \le 2\binom{T}{2} \implies N < T^2$), `birthday_scaled_sqrt_floor`, and `expander_ecdlp_obstruction_summary`.

---

## 6. Reproducibility & Audit Artifacts

- **Protocol & Predictions:** [PROTOCOL.md](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/PROTOCOL.md), [PREDICTIONS.md](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/PREDICTIONS.md), [SEEDS.json](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/SEEDS.json), [EXP-PCES-001.yaml](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/EXP-PCES-001.yaml).
- **Zero-Dep Rust Crate (`#![forbid(unsafe_code)]`):** [Cargo.toml](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/native/Cargo.toml), [main.rs](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/native/src/main.rs), [spectral.rs](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/native/src/spectral.rs), [ec.rs](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/native/src/ec.rs).
- **Raw Benchmark Record:** [20261226T0404Z-prime-cayley-expander-spectral-gap.json](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/benchmarks/records/20261226T0404Z-prime-cayley-expander-spectral-gap.json) (`commit_dirty = false`, `wall_s = 11.337 s`) and [results.json](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/benchmarks/20261225-prime-cayley-expander-spectral-gap/results.json) `[pcc:unverified]`.
- **Visuals & Otto Audit:** [REPORT.svg](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/REPORT.svg), [REPORT.pdf](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/REPORT.pdf), [otto_lab/verify.py](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/otto_lab/verify.py), [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-cayley-expander-spectral-gap-20261225/research/prime_field_cayley_expander_spectral_gap_20261225/otto_lab/ledger.jsonl).
