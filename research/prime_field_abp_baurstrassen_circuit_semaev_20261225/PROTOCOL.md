# Protocol: Prime-Field `E(F_p)` Arithmetic Circuits, `ABPs`, Baur–Strassen Reverse-Mode Differentiation & Paterson–Stockmeyer Batch Semaev Evaluation (`PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225`)

- **Study ID:** `PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225`
- **Expspec ID:** `EXP-PABC-001`
- **Branch:** `research/prime-abp-baurstrassen-circuit-semaev-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 65` theorems, `0 sorry`), public synthetic curves only.

## 1. Research Questions

Elliptic division polynomials $\psi_k(x)$ have exponential degree $(k^2 - 1)/2$ yet admit tiny $O(\log k)$-size algebraic straight-line programs (`SLPs`), and Semaev's summation polynomial $S_3(x_1, x_2, x_3)$ admits a constant-size arithmetic circuit and width-`4` Algebraic Branching Program (`ABP`). We test rigorously whether compact arithmetic circuits, `ABPs`, Baur–Strassen reverse-mode partial derivatives, or low-rank Nisan–Wigderson evaluation factorizations can evaluate a prime-field $E(\mathbb{F}_p)$ discrete-log oracle or batch Semaev relation indicator $\Phi_B(x_1, x_2) = \prod_{x_3 \in B} S_3(x_1, x_2, x_3)$ in sub-$\sqrt{N}$ non-scalar multiplications:

- **Q1 (Panel 1 — Positive Controls: `O(log k)` `psi_k` `SLP`, Baur–Strassen Adjoint & Low-Rank `ABP` Controls):** Does our zero-dependency Rust arithmetic circuit DAG + Baur–Strassen reverse-mode adjoint engine achieve `100%` exactness on (a) $O(\log k)$ division-polynomial `SLPs` up to $k \approx 2^{20}$ against direct EC scalar multiplication $[k]P$ across `12..22b` prime-order curves, (b) Baur–Strassen partial derivatives on $\psi_k(x)$ and $S_3(x_1, x_2, x_3)$ with adjoint/forward op overhead strictly `<= 3.0x`, and (c) low-rank Nisan evaluation-matrix positive controls (fixed-$x_3$ $S_3$ rank `<= 3`, factored rank-$r$ polynomials, and Smart anomalous `#E(F_p) = p` $p$-adic lift DLP rank `<= 2`) `[pcc:unverified]`?
- **Q2 (Panel 2 — Nisan–Wigderson Evaluation-Matrix Rank & Shifted Partial-Derivative Audit):** Across cold prime-order $E(\mathbb{F}_p)$ curves (`10..16b`), do (a) Nisan DLP evaluation/Hankel/indicator matrices ($M \in \{16, 32, 64, 128\}$) saturate full $\mathbb{F}_p$-rank (`100.0%`, vs rank `<= 2` for additive $(\mathbb{F}_p, +)$, multiplicative $\mathbb{F}_p^*$ homomorphic channel, and anomalous Smart lifts), (b) batch Semaev $\Phi_B(x_1, x_2)$ saturate the exact generic degree ceiling $\min(2|B|+1, M)$ and binary $Z_B(x_1, x_2)$ match random bipartite graphs, and (c) univariate DLP interpolants $L_{\text{DLP}}(x)$ saturate exact degree $M - 1$ (`100%` Lange–Winterhof) and `100%` full shifted-derivative / Wronskian rank (`0` low-order ADE collapse) `[pcc:unverified]`?
- **Q3 (Panel 3 — Live Paterson–Stockmeyer `O(sqrt(d))` Circuit Evaluation vs Cold `E(F_p)` Pollard $\rho$):** Does Paterson–Stockmeyer cut non-scalar multiplications for degree-$2|B|$ $\Phi_B$ evaluation from $2|B|$ to $\le 2\sqrt{2|B|}$ (`100%` exact), yet fail to beat matched $W = 16$ Pollard $\rho$ (`64/64` verified cold `12..18b` solves, `O(1)` RAM), hitting $\Omega(N^{2/3})$ (single-target/linear-overhead balance) and $\Omega(N^{4/5})$ ($B^2$ LA balance) non-scalar complexity vs $O(N^{1/2})$ Pollard $\rho$ `[pcc:unverified]`?
- **Q4 (Core Lean 4 Machine-Checked Formalization):** Can we certify in zero-dependency core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`) the SLP degree-doubling bound, Baur–Strassen adjoint exactness & `<= 3x` multiplicative bound, Nisan `ABP` width >= Hankel rank lower bound (plus rank `<= 2` additive/anomalous & rank `<= 3` $S_3$ controls), Paterson–Stockmeyer $O(\sqrt{d})$ upper & lower bounds, $\Omega(\sqrt{N})$ non-scalar floor for $d = \Theta(N)$ DLP circuits, and the weighted AM-GM $\Omega(N^{2/3})$ and $\Omega(N^{4/5})$ batch-Semaev barriers `[pcc:unverified]`?

## 2. Panel 1: Positive Controls (`12..22b` Prime-Order & `10..14b` Anomalous Curves)

### 2.1 Zero-Dep Arithmetic Circuit / `SLP` DAG Engine with Baur–Strassen Reverse Mode
- DAG gate set over $\mathbb{F}_p$: `Input`, `Const`, `Add`, `Sub`, `Neg`, `Scale`, `Square`, `Mul`.
- Exact forward evaluation tracks `fwd_total_ops` and `fwd_non_scalar_muls`.
- Exact **Baur–Strassen reverse-mode adjoint pass** sweeps nodes backward from the output, skipping zero-init additions and zero adjoints, returning `(f(x), df/dx_1, ..., df/dx_n)` and tracking `rev_total_ops`, `rev_non_scalar_muls`, `combined_non_scalar_muls / fwd_non_scalar_muls` (strictly `<= 3.0x`), and `rev_total_ops / fwd_total_ops` (strictly `<= 3.0x`).

### 2.2 Positive Control Suite
1. **`O(log k)` Division Polynomial `psi_k(x)` `SLP` (`12` prime-order curves, `12..22b`):**
   - Division-free double-and-add recurrence maintaining the 8-tuple $(f_{m-3}, \dots, f_{m+4})$ of reduced division polynomials ($\psi_k = f_k$ for odd $k$, $\psi_k = 2y f_k$ for even $k$).
   - Verify `100%` exactness across $k \in \{3, 5, 7, 17, 100, 1023, 65537, 2^{16}+3, 2^{20}-1, N\}$ against direct affine double-and-add scalar multiplication: exact vanishing $f_N(x) = 0$ at $[N]P = \mathcal{O}$ and exact rational coordinate identity $x([k]P) = x - \psi_{k-1}\psi_{k+1}/\psi_k^2$ whenever $[k]P \ne \mathcal{O}$.
   - Verify $\Theta(\log k)$ circuit size (`< 1,000` non-scalar muls at $k = 2^{20}-1$) vs exponential degree $(k^2 - 1)/2 \approx 5.5 \times 10^{11}$.
2. **Baur–Strassen Reverse-Mode Exactness (`psi_k` & Semaev `S_3`):**
   - Verify `100%` exact agreement between Baur–Strassen reverse-mode `df_k/dx` and exact dual-number ($\mathbb{F}_p[\varepsilon]/(\varepsilon^2)$) + symbolic polynomial derivatives across curves and $k$ values.
   - Verify `100%` exact agreement between Baur–Strassen `(dS_3/dx_1, dS_3/dx_2, dS_3/dx_3)` and exact symbolic partial derivatives of $S_3(x_1, x_2, x_3)$ across `4,800` random triples (`400` triples $\times$ `12` curves), verifying `rev_ops / fwd_ops <= 3.0x` and `(fwd_muls + rev_muls) / fwd_muls <= 3.0x` on every single circuit.
3. **Low-Rank `ABP` / Nisan Hankel-Matrix Positive Controls:**
   - **(a) Fixed-$x_3$ bivariate $S_3(x_1, x_2; x_3)$** on $64 \times 64$ grids across `12` curves: verify exact $\mathbb{F}_p$-rank `<= 3` (exact `3`).
   - **(b) Factored low-degree polynomials** $F(x_1, x_2) = \sum_{j=1}^r g_j(x_1) h_j(x_2)$ for $r \in \{2, 4, 8\}$ on $64 \times 64$ grids: verify exact $\mathbb{F}_p$-rank `== r`.
   - **(c) Smart anomalous `#E(F_p) = p` $p$-adic lift `DLP` map** on `6` genuine anomalous curves (`10..14b`): compute exact $\mathbb{Z}/p^2\mathbb{Z}$ canonical lift and formal-group slope $s(P) = (t([p]\tilde{P})/p) \bmod p$, verify `100%` exact single-query DLP recovery $[k]G = Q$, and verify exact $\mathbb{F}_p$-rank `<= 2` (`== 2`) for the $64 \times 64$ bivariate DLP matrix $H_{\text{Smart}}(u, v) = \text{dlog}_G(P_u + Q_v) \bmod p$.

## 3. Panel 2: Nisan–Wigderson Evaluation-Matrix Rank & Shifted Partial-Derivative Audit (`10..16b`)

Across `16` cold prime-order $E(\mathbb{F}_p)$ curves (`4` curves each at `10, 12, 14, 16b`), compute exact $\mathbb{F}_p$-ranks via exact Gaussian elimination mod $p$:

1. **Bivariate DLP Evaluation & Hankel Matrices (`M in {16, 32, 64, 128}`):**
   - `H_split(u, v) = dlog_G(P_{uM + v}) mod p` (input-partitioned Nisan evaluation matrix of $x \mapsto \text{dlog}_G(x)$),
   - `H_hankel(u, v) = dlog_G(P_{u + v}) mod p` (Nisan Hankel matrix of consecutive $x$-ordered curve points),
   - `H_ind(u, v) = I(x(P_u + Q_v) in B)` (binary bivariate relation indicator for macroscopic $|B| = \lfloor p/4 \rfloor$),
   - `H_wrap_ord(u, v) = dlog_G([u]G + [N - v]G) mod p` (ordinary-curve mod-$N$ wrap staircase reduced mod $p$, proving $N \ne p$ destroys the anomalous rank-2 additive map!),
   - Controls: additive group $(\mathbb{F}_p, +)$ (`rank == 2`), multiplicative $\mathbb{F}_p^*$ homomorphic channel (`rank == 2`), and uniform random $\mathbb{F}_p$ matrix (`rank == M`).
2. **Batch Semaev Relation Indicator $\Phi_B(x_1, x_2)$ & Zero-Indicator $Z_B(x_1, x_2)$ (`|B| in {4, 8, 16, 32, 64}`, $M = 128$):**
   - Cold $x$-interval $B_x \subset \mathbb{F}_p$: compute exact $\mathbb{F}_p$-rank of $\Phi_B(x_1, x_2) = \prod_{x_3 \in B_x} S_3(x_1, x_2, x_3)$ on $M \times M$ grid ($M = 128$) and compare against exact generic ceiling $\min(2|B| + 1, M)$ AND against factored low-rank polynomial controls of equal degree $2|B|$ (`rank == 1` and `rank == 4`).
   - Exact binary relation-hit matrix $Z_B(x_1, x_2) = \mathbf{1}[\Phi_B(x_1, x_2) = 0] \in \{0, 1\}$: compare exact $\mathbb{F}_p$-rank against density-matched random bipartite graphs across $|B| \in \{4, 8, 16, 32, 64\}$ plus macroscopic $|B| = \lfloor p/4 \rfloor$ (`rank ~ M`).
3. **Univariate `E(F_p)` DLP Interpolant $L_{\text{DLP}}(x)$ Monomial & Shifted Partial-Derivative / Wronskian Audit (`10..14b`, `12` curves):**
   - Exact Newton divided-difference interpolation of $L_{\text{DLP}}(x)$ on $M \in \{32, 64, 128\}$ curve points: verify `100%` interpolation accuracy, exact degree `M - 1` (`100%` Lange–Winterhof saturation), and dense nonzero monomial count vs `deg == 1` additive control.
   - Exact $\mathbb{F}_p$-rank of the shifted derivative / Wronskian span $\{x^j L_{\text{DLP}}^{(r)}(x) : 0 \le r \le 4, 0 \le j \le 4\}$ (`25` functions on $M = 64$, degree $D = 63 < p$): compare cold $E(\mathbb{F}_p)$ (`25/25` full rank — zero order-$\le 4$, degree-$\le 4$ ADE collapse!) against monomial $x^D$, shifted power $(x + c)^D$, and low-degree positive controls (strict rank collapse!).

## 4. Panel 3: Live Paterson–Stockmeyer `O(sqrt(d))` Circuit Evaluation vs Cold `E(F_p)` Pollard $\rho$ (`12..18b`)

1. **Paterson–Stockmeyer Non-Scalar Speedup on Batch $\Phi_B$ (`|B| in {4, 8, 16, 32, 64, 128, 256}`, $d = 2|B|$):**
   - Expand $P_{B, x_1}(X) = \prod_{x_3 \in B} S_3(x_1, X, x_3)$ via exact Karatsuba product tree; verify `100%` match between direct product, Horner ($d$ non-scalar muls), and Paterson–Stockmeyer ($\le 2\sqrt{d}$ non-scalar muls).
   - Verify exact Baur–Strassen SLP + $p$-adic Hensel Newton quadratic root extraction on $S_3(x_1, x_2, x_3) = 0$ (`100%` algebraic vanishing).
2. **Live `64/64` Verified Cold `E(F_p)` Solves (`16` curves across `12, 14, 16, 18b`, `4` targets/curve):**
   - Compare on identical scalar-blind targets `(E, G, Q)` (verifying `[k_rec]G == Q` on `64/64` = `100%`):
     1. `pollard_rho_w16`: Teske $W = 16$ adding walk with Brent cycle detection (`O(1)` RAM `< 2 KiB`),
     2. `ps_semaev_n23`: Live $m = 2$ Semaev decomposition using Paterson–Stockmeyer batch $\Phi_B$ evaluation at the $N^{2/3}$-optimal factor base $B = \lceil 0.25 N^{2/3} \rceil$, recording BOTH optimistic Paterson–Stockmeyer non-scalar complexity (`B + eval_non_scalar_muls`) and full counted `ops30` + wall time,
     3. `ps_semaev_n25`: Live $m = 2$ Semaev decomposition at the $B^2$-LA-optimal factor base $B = \lceil N^{2/5} \rceil$, recording BOTH optimistic non-scalar + LA floor (`B^2 + eval_non_scalar_muls`) and full counted `ops30` + wall time.
   - Fit OLS log-log scaling slopes with `95%` CIs across `12..18b` (`n = 16` curves) and demonstrate that even optimistic Paterson–Stockmeyer non-scalar complexity scales as $\Omega(N^{2/3})$ (`~0.67`) and $\Omega(N^{4/5})$ (`~0.80`) vs $O(N^{1/2})$ (`~0.50`) for `pollard_rho_w16`!

## 5. Invalidating & Censoring Conditions
- Any discrepancy in `psi_k` SLP vs direct scalar mult, Baur–Strassen vs symbolic/dual partial derivatives, or Paterson–Stockmeyer vs Horner invalidates the corresponding panel.
- Any failure of positive controls (`S_3` rank > 3, factored rank != `r`, Smart anomalous DLP rank > 2 or failed recovery, ADE controls failing to drop rank) invalidates the rank instrument.
- Any ECDLP solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or theorem count `< 65` invalidates the Lean 4 formalization.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
