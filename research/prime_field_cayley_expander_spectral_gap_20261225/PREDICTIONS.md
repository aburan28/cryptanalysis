# Pre-Registered Predictions: Wave 69A (`PRIME-CAYLEY-EXPANDER-SPECTRAL-GAP-20261225`)

Frozen in Commit 1 prior to implementation and measurement. All quantitative claims carry `[pcc:unverified]`.

- **P1 (Panel 1 — Positive Controls: Exact Cycle Fiedler Ordering & Planted Coset Partitioning, confidence 0.99):**
  - **Control 1A:** Across all `3` scrambled $\mathbb{Z}/N\mathbb{Z}$ cycle graphs ($N \in \{509, 1009, 2003\}$), exact spectral gap $1 - \lambda_2 = 1 - \cos(2\pi/N) = \Theta(1/N^2)$ matches Lanczos within $< 10^{-8}$, and the extracted Fiedler pair $(v_2, v_3)$ achieves `100.0%` exact recovery of the cyclic discrete-log ordering $k$ with $|\mathrm{circular\_corr}(\mathrm{atan2}(v_3, v_2), 2\pi k/N)| = 1.0000$ `[pcc:unverified]`.
  - **Control 1B:** Across all `4` planted composite-order subgroup coset graphs (`2` with $2 \mid \#E$, `2` with $3 \mid \#E$), Cheeger sweep conductance satisfies $h(G) < 0.12$, $\lambda_2 > 0.85$, and Fiedler spectral clustering achieves `100.0%` exact $k \bmod 2$ and $k \bmod 3$ coset recovery `[pcc:unverified]`.

- **P2 (Panel 2A — Exact Abelian $r$-Adding Cayley Spectrum & Alon–Roichman Rapid Mixing, confidence 0.99):**
  Across all `16` prime-order $E(\mathbb{F}_p)$ curves ($9..12\text{b}$), as $r$ increases across $\{2, 4, 8, 16, 32\}$, mean nontrivial eigenvalue $\lambda_2$ collapses monotonically from $\approx 0.98..0.995$ at $r = 2$ down toward the Alon–Boppana / Ramanujan floor $2\sqrt{2r-1}/(2r) \approx 0.248$ at $r = 32$ (reaching $\lambda_2 \le 0.48$ at $r = 32$), expanding spectral gap $1 - \lambda_2$ by $> 25\times$ and cutting exact lazy TV mixing time $t_{\mathrm{mix}}(1/4)$ from $\Theta(N)$ ($> 100$ steps at $12\text{b}$) down to $O(\log N)$ ($\le 12$ steps at $r = 32$), with exact DFT vs Lanczos max error $< 10^{-7}$ `[pcc:unverified]`.

- **P3 (Panel 2B & 2C — Coordinate-Induced $G_{S_3}(B)$ and $G_x(\delta)$ Fiedler Scalar-Leakage Null, confidence 0.98):**
  - Across all `16` prime-order $E(\mathbb{F}_p)$ curves ($9..12\text{b}$), $G_{S_3}(B)$ ($|B| = 16, d = 32$) is a rapid-mixing expander ($\lambda_2 \le 0.65$, Cheeger $h(G) > 0.25$) indistinguishable from matched random Abelian sum graphs (`|Z_cohort| < 2.0`), with zero Fiedler scalar leakage (`mean |corr| < 0.06`, mean `AUC` within $[0.485, 0.515]$ across `k < N/2`, `LSB(k)`, and `k mod 3`, all cohort `|Z| < 2.0`, `0` scalar recovery) `[pcc:unverified]`.
  - On $G_x(\delta)$ (`|x(P) - x(Q)| <= delta`), the Fiedler vector recovers the $x$-coordinate geometry (`mean |corr(v_2, x)| > 0.95`, $\lambda_2 > 0.98$, $h(G_x) < 0.05$) while leaking **zero** discrete-log scalar information (`mean |corr(v_2, cos(2 pi k/N))| < 0.06`, mean `AUC` within $[0.485, 0.515]$ across all three scalar predicates, all cohort `|Z| < 2.0`, `0` scalar recovery) `[pcc:unverified]`.

- **P4 (Panel 3 — Expander Mixing Lemma Exactness & Spectral-Gap-to-Pollard-Rho Optimality, confidence 0.99):**
  - `100.0%` (`12,288 / 12,288`) of vertex subset pairs $(A, B)$ (`x`-intervals, scalar-intervals, random subsets) on $G_{S_3}(B)$ and $\mathrm{Cay}(E(\mathbb{F}_p), \pm S)$ satisfy the exact Expander Mixing Lemma $|e(A, B) - \frac{d}{N}|A||B|| \le (d \lambda_*) \sqrt{|A||B|}$ with `0` violations `[pcc:unverified]`.
  - Across `1,920` live $12..18\text{b}$ $r$-adding Pollard rho solves (`100.0%` verified $[k_{\mathrm{rec}}]G == Q$), Teske collision inflation $C_{\mathrm{Teske}}(r) = T_{\mathrm{coll}} / \sqrt{\pi N / 2}$ decreases monotonically as spectral gap $1 - \lambda_2$ increases across $r \in \{2, 4, 8, 16, 32\}$ — dropping from $> 2.5\times$ inflation at $r = 2$ (tiny spectral gap, slow mixing) to $\approx 0.95..1.10\times$ at $r = 32$ (large spectral gap, rapid mixing) with OLS log-log slope $\alpha(32) \in [0.46, 0.54]$ (`Omega(sqrt(N))` floor, zero sub-rho escape) `[pcc:unverified]`.

- **P5 (Zero-Dependency Core Lean 4 Formalization, confidence 0.99):**
  `lean/CayleyExpanderSpectralGap.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with $\ge 65$ kernel-checked constructive theorems, `0 sorry`, `0` custom axioms, and zero external dependencies `[pcc:unverified]`.
