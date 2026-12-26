# Protocol: Prime-Field Fiber Products `C = E x_{P^1} E_aux` (`V_4`-Quotient `Jac(C) ~ E x E_aux x Jac(H)`) & Shared-`x` Weak-Curve Relation Transfer (`PRIME-FIBER-PRODUCT-SHARED-X-20261225`)

- **Study ID:** `PRIME-FIBER-PRODUCT-SHARED-X-20261225`
- **Expspec ID:** `EXP-PFPX-001`
- **Branch:** `research/prime-fiber-product-shared-x-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

We test a prime-field geometric construction coupling a hard prime-order target curve $E / \mathbb{F}_p: y_1^2 = f_1(x)$ to a trivially broken weak auxiliary curve $E_{\mathrm{aux}} / \mathbb{F}_p: y_2^2 = f_2(x)$ over the **same** prime field $\mathbb{F}_p$ via their exact fiber product over $\mathbb{P}^1_x$:
$$C = E \times_{\mathbb{P}^1} E_{\mathrm{aux}} : \quad y_1^2 = f_1(x), \quad y_2^2 = f_2(x), \qquad \gcd(f_1, f_2) = 1.$$
Because $\mathrm{Aut}(C)$ contains the Klein four-group $V_4 = \{1, \sigma_1, \sigma_2, \sigma_1\sigma_2\}$ acting by $\sigma_1(x, y_1, y_2) = (x, -y_1, y_2)$ and $\sigma_2(x, y_1, y_2) = (x, y_1, -y_2)$, $C$ admits three explicit $\mathbb{F}_p$-quotients:
1. $C / \langle \sigma_2 \rangle \cong E$ (hard prime-order target curve, $g = 1$),
2. $C / \langle \sigma_1 \rangle \cong E_{\mathrm{aux}}$ (weak auxiliary curve, $g = 1$: either anomalous $\#E_{\mathrm{aux}}(\mathbb{F}_p) = p$ with $1$-query Smart–Satoh–Araki $p$-adic DLP, or supersingular $k = 2$ with exact MOV modified Tate pairing DLP over $\mathbb{F}_{p^2}$),
3. $C / \langle \sigma_1 \sigma_2 \rangle \cong H: Y^2 = f_1(x) f_2(x)$ (smooth monic degree-6 genus-2 hyperelliptic curve when $\gcd(f_1, f_2) = 1$).

Because both $E$ and $E_{\mathrm{aux}}$ share a common branch point at $x = \infty \in \mathbb{P}^1$, the smooth projective normalization $\widetilde{C}$ has $2$ rational points at infinity (each ramified of index $2$ over $\mathbb{P}^1$), Riemann–Hurwitz genus $g(\widetilde{C}) = g(E) + g(E_{\mathrm{aux}}) + g(H) = 1 + 1 + 2 = 4$, and Kani–Rosen Jacobian isogeny decomposition $\mathrm{Jac}(\widetilde{C}) \sim E \times E_{\mathrm{aux}} \times \mathrm{Jac}(H)$.

We address four falsifiable questions:
- **Q1 (Exact Kani–Rosen Geometry & Weak-Curve Oracles):** Across `32` prime-field pairs (`16` anomalous + `16` supersingular $k=2$, `12..18b`), does the exact projective Kani–Rosen point-count identity $\#\widetilde{C}(\mathbb{F}_p) + 2(p + 1) = \#E(\mathbb{F}_p) + \#E_{\mathrm{aux}}(\mathbb{F}_p) + \#H(\mathbb{F}_p)$ hold with zero discrepancy, does the shared-$x$ density converge to $|X_{\mathrm{shared}}| / p \to 0.2500$, and do the Smart–Satoh–Araki (`1`-query $p$-adic lift) and MOV modified Tate pairing oracles solve `100%` of shared-$x$ points on $E_{\mathrm{aux}}(\mathbb{F}_p)$ `[pcc:unverified]`?
- **Q2 (Cross-Quotient Shared-$x$ Leakage & Relation Transfer):** Across `24,000+` shared-$x$ points, `50,000+` exact $3$-point relations on $E_{\mathrm{aux}}(\mathbb{F}_p)$, and `20,000+` smooth $4$-point principal divisors in $\mathrm{Jac}(H)(\mathbb{F}_p)$ supported on $\pi_H(C(\mathbb{F}_p))$, does ANY discrete-log mutual information ($k_E$ vs $k_{\mathrm{aux}}$) or relation-coincidence rate transfer to $E(\mathbb{F}_p)$ above random chance (`4/N` for $E_{\mathrm{aux}}$ 3-relations, `8/N` for $\mathrm{Jac}(H)$ 4-divisors), while isomorphic positive controls (`iso_same_x` and `iso_weierstrass_u`) register `100.0%` transfer and `> 100 sigma` MI `[pcc:unverified]`?
- **Q3 (Shared-$x$ Factor-Base Sieve vs Unfiltered `E(F_p)` vs Matched Pollard $\rho$):** Does filtering an $x$-interval factor base $[1..L]$ to shared-$x$ fiber-product points $\mathcal{F}_C = \pi_E(C(\mathbb{F}_p)) \cap [1..L]$ impose the exact per-point $1/2$ ($1/4$ for $2$-sums, $1/8$ for $3$-sums) smoothness penalty relative to unfiltered $\mathcal{F}_E$ and remain strictly slower than matched $W = 16$ cycle-free Pollard $\rho$ (`100%` verified solves, `ops30`, wall time) `[pcc:unverified]`?
- **Q4 (Core Lean 4 Formalization):** Can we prove the exact $V_4$ Kani–Rosen idempotent orthogonality algebra in $\mathbb{Q}[V_4]$, the pointwise and summed fiber-product point-count identity, the Riemann–Hurwitz genus decomposition, the $1/2^m$ shared-$x$ filtration penalty, and $\gcd(N_E, N_{\mathrm{aux}}) = 1 \implies \mathrm{Hom}(E_{\mathrm{aux}}, E) = 0$ in zero-dependency Lean 4 (`v4.34.1`, `>= 35` theorems, `0 sorry`) `[pcc:unverified]`?

## 2. Panel 1: Curve Corpus, Exact Kani–Rosen Decomposition & Weak-Curve Oracles (`32` Pairs, `12..18b`)

### 2.1 Deterministic Corpus (`32` Pairs)
Generated from `SEEDS.json` across bit-schedule `[12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 16, 16, 17, 17, 18]` per family:
1. **Family A — Prime-Order $E \times$ Anomalous $E_{\mathrm{aux}}$ (`16` pairs):**
   - Primes $p$ constructed via CM class-number-1 discriminants $D \in \{-7, -11, -19, -43, -67\}$ ($4p = 1 + |D| v^2$), giving an explicit ordinary elliptic curve $E_{\mathrm{aux}}: y_2^2 = x^3 + A_2 x + B_2$ (selecting the twist with trace $t_2 = +1$) verified to satisfy $\#E_{\mathrm{aux}}(\mathbb{F}_p) = p$.
   - Paired with a deterministic generic ($j \notin \{0, 1728\}$) strictly prime-order target curve $E: y_1^2 = x^3 + A_1 x + B_1$ over the same $\mathbb{F}_p$ with $\#E(\mathbb{F}_p) = N$ prime, $N \ne p$ (so $\gcd(N, p) = 1$), and $\gcd(f_1, f_2) = 1$ in $\mathbb{F}_p[x]$.
2. **Family B — Prime-Order $E \times$ Supersingular $k = 2$ $E_{\mathrm{aux}}$ (`16` pairs):**
   - Primes $p \equiv 3 \pmod 4$ such that $q = (p + 1) / 4$ is an odd prime, paired with $E_{\mathrm{aux}}: y_2^2 = x^3 - x$, which is supersingular with trace $t_2 = 0$, $\#E_{\mathrm{aux}}(\mathbb{F}_p) = p + 1 = 4q$, and exact group structure $E_{\mathrm{aux}}(\mathbb{F}_p) \cong (\mathbb{Z}/2\mathbb{Z})^2 \times \mathbb{Z}/q\mathbb{Z}$.
   - Paired with a deterministic generic ($j \notin \{0, 1728\}$) strictly prime-order target curve $E: y_1^2 = x^3 + A_1 x + B_1$ over the same $\mathbb{F}_p$ with $\#E(\mathbb{F}_p) = N$ prime, $\gcd(N, p + 1) = 1$, and $\gcd(f_1, f_2) = 1$.

### 2.2 Exact Point-Count & Weak-Curve Oracle Checks
- **Kani–Rosen Identity:** For every $x \in \mathbb{F}_p$, evaluate $\chi_1(x) = \left(\frac{f_1(x)}{p}\right)$ and $\chi_2(x) = \left(\frac{f_2(x)}{p}\right)$, tallying $\#E_{\mathrm{aff}}, \#E_{\mathrm{aux,aff}}, \#H_{\mathrm{aff}}, \#C_{\mathrm{aff}}$, and $|X_{\mathrm{shared}}| = \#\{x \in \mathbb{F}_p : \chi_1(x) = \chi_2(x) = +1\}$. On `12..15b`, additionally verify explicit affine point enumeration matches the Legendre sums. Add the exact rational points at infinity ($1$ on $E$, $1$ on $E_{\mathrm{aux}}$, $2$ on $H$, $2$ on $\widetilde{C}$) and assert:
  $$\#\widetilde{C}(\mathbb{F}_p) + 2(p + 1) = \#E(\mathbb{F}_p) + \#E_{\mathrm{aux}}(\mathbb{F}_p) + \#H(\mathbb{F}_p).$$
- **Anomalous $1$-Query Oracle (Smart–Satoh–Araki):** Lift $E_{\mathrm{aux}}$ to $\widetilde{E} / (\mathbb{Z}/p^2\mathbb{Z})$ (non-canonical lift verified via $\psi_p([p]\widetilde{G}_{\mathrm{aux}}) \not\equiv 0 \pmod p$), Hensel-lift every sampled shared-$x$ point $R$ to $\widetilde{R} \in \widetilde{E}(\mathbb{Z}/p^2\mathbb{Z})$, compute $[p]\widetilde{R}$ via complete Renes–Costello–Batina projective addition over $\mathbb{Z}/p^2\mathbb{Z}$, extract $k_{\mathrm{aux}} = \psi_p([p]\widetilde{R}) \cdot \psi_p([p]\widetilde{G}_{\mathrm{aux}})^{-1} \bmod p$, and verify $[k_{\mathrm{aux}}] G_{\mathrm{aux}} = R$ on `100%` of points.
- **Supersingular $k = 2$ MOV Oracle:** Decompose every sampled shared-$x$ point $R \in E_{\mathrm{aux}}(\mathbb{F}_p)$ as $T_2(R) = [q]R \in E_{\mathrm{aux}}[2]$ and $S = R - T_2(R) \in E_{\mathrm{aux}}[q]$. Evaluate the distortion-map modified reduced Tate pairing $\hat{t}_q(G_q, S) = f_{q, G_q}(\phi(S))^{(p^2-1)/q} \in \mu_q \subset \mathbb{F}_{p^2}^*$ ($\phi(x, y) = (-x, i y)$, denominator-eliminated unconditionally because $f_2(-x) = -y^2$ is a non-residue for $p \equiv 3 \pmod 4$), solve the discrete log $k_q$ in $\mu_q \subset \mathbb{F}_{p^2}^*$, and verify $T_2(R) + [k_q] G_q = R$ on `100%` of points.

## 3. Panel 2: Cross-Quotient Shared-`x` Correlation & Relation-Transfer Audit (`12..18b`)

On each of the `32` pairs, collect up to `1,000` canonical shared-$x$ points $(x, y_1, y_2) \in C(\mathbb{F}_p)$ ($y_1, y_2 \le (p-1)/2$; all of $X_{\mathrm{shared}}$ when $|X_{\mathrm{shared}}| < 1000$, yielding `30,000+` total points):
1. **Discrete-Log Mutual Information (`2a`):** Compute exact $k_E \in [1, N-1]$ and oracle-recovered $k_{\mathrm{aux}}$ ($k_{\mathrm{aux}} \in [1, p-1]$ for anomalous, $k_q \in [0, q-1]$ for supersingular). For $m \in \{2, 3, 4, 8\}$, compute empirical mutual information $I_m(k_E \bmod m; k_{\mathrm{aux}} \bmod m)$ in bits against `20` Fisher–Yates permutation-null replicates (reporting $|Z_m|$), plus Pearson $r$ and circular correlation of $(k_E / N, k_{\mathrm{aux}} / N_{\mathrm{aux}})$.
2. **Relation-Coincidence Transfer (`2b`):** Harvest `2,000` exact $3$-point relations $R_i \pm R_j = \pm R_k$ ($i < j$, $k \notin \{i, j\}$) on $E_{\mathrm{aux}}(\mathbb{F}_p)$ per pair (`64,000` total) using the oracle logs and verifying group arithmetic directly. Measure the exact hit rate that the shared-$x$ projections on $E$ satisfy $P_i \pm_E P_j = \pm P_k$ (any of the `4` sign combinations), comparing against the exact random baseline $4 / N$.
3. **Genus-2 Quotient $\mathrm{Jac}(H)$ Cross-Transfer (`2c`):** On $H: Y^2 = F(x) = f_1(x) f_2(x)$ (monic degree $6$), let $\alpha_2 = c_5 / 2$ so $F(x) - (x^3 + \alpha_2 x^2 + a_1 x + a_0)^2$ has degree $\le 4$. Harvest `1,000` exact smooth $4$-point principal divisors $\mathrm{div}(Y - g(x)) = (S_1) + (S_2) + (S_3) + (S_4) - (\infty^+) - 3(\infty^-)$ per pair (`32,000` total) supported strictly on $\pi_H(C(\mathbb{F}_p))$ (interpolating $g$ through pairs $(S_1, S_2)$ and factoring the residual quadratic in $O(1)$), verifying $F(x_i) = g(x_i)^2$ for all `4` distinct $x_i \in X_{\mathrm{shared}}$. Test whether the corresponding $E$-points satisfy any of the `8` signed relations $P_1 \pm P_2 \pm P_3 \pm P_4 = \mathcal{O}$ in $E(\mathbb{F}_p)$ vs the exact random baseline $8 / N$.
4. **Isomorphic Positive Controls (`2d`):** Run the identical MI and relation-transfer detector on all `32` target curves $E$ under two isomorphic controls:
   - `iso_same_x`: $E_{\mathrm{aux}}: y_2^2 = c^2 f_1(x)$ ($c \in \mathbb{F}_p^* \setminus \{\pm 1\}$) sharing the exact same $x$-coordinate with $G_{\mathrm{aux}} = (x(G_E), c y(G_E))$,
   - `iso_weierstrass_u`: $E_{\mathrm{aux}}: y_2^2 = u^6 f_1(x / u^2)$ ($u \in \mathbb{F}_p^* \setminus \{\pm 1\}$) paired along the isomorphism $\phi(x, y_1) = (u^2 x, u^3 y_1)$ with $G_{\mathrm{aux}} = \phi(G_E)$.

## 4. Panel 3: Shared-`x` Factor-Base Sieve vs Unfiltered `E(F_p)` vs Matched `W = 16` Pollard $\rho$ (`12..18b`)

Across all `32` pairs (`12..18b`), set the canonical $x$-interval $L = \min(p - 1, \lfloor 2.5 \sqrt{N} \rfloor)$ defining unfiltered $\mathcal{F}_E = \{P = (x, y_1) \in E(\mathbb{F}_p) : 1 \le x \le L,\ y_1 \le (p-1)/2\}$ and shared-$x$ filtered $\mathcal{F}_C = \{P \in \mathcal{F}_E : \chi_2(x) = +1\} = \pi_E(C(\mathbb{F}_p)) \cap [1..L]$:
- Measure exact smoothness hit ratios of $\mathcal{F}_C$ vs $\mathcal{F}_E$ for $m = 1$ direct hits (expected $1/2$), $m = 2$ pair-sum decomposition $R = P_i \pm P_j$ (expected $1/4$), and $m = 3$ triple-sum decomposition $R = P_i \pm P_j \pm P_k$ (expected $1/8$).
- Measure end-to-end relation-collection trials, group ops, and wall time to collect $|\mathcal{F}| + 4$ independent $m = 2$ relations on $\mathcal{F}_C$ vs $\mathcal{F}_E$ (capped cleanly for bounded runtime).
- Run matched $W = 16$ Teske cycle-free Pollard $\rho$ (Brent cycle detection, deterministic restart on degenerate collision) across `4` scalar-blind targets per curve (`128` instances total), verifying `[x_rec] G_E == Q_E` on `100%`, reporting `group_ops`, `S_rho = group_ops / sqrt(N)`, extrapolated `ops30`, and wall time.

## 5. Panel 4: Zero-Dependency Lean 4 Formalization

File: `lean/FiberProductSharedX.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`>= 35` theorems):
- Exact $V_4 = \{1, \sigma_1, \sigma_2, \sigma_1\sigma_2\}$ group algebra and Kani–Rosen idempotents $e_0, e_E, e_{\mathrm{aux}}, e_H \in \mathbb{Q}[V_4]$: $e_0 + e_E + e_{\mathrm{aux}} + e_H = 1$, $e_i^2 = e_i$, and pairwise orthogonality $e_i e_j = 0$ ($i \ne j$).
- Exact pointwise fiber-product point-count identity $(1 + \chi_1)(1 + \chi_2) + 2 = (1 + \chi_1) + (1 + \chi_2) + (1 + \chi_1\chi_2)$ and summed affine + projective Kani–Rosen theorem $\#\widetilde{C}(\mathbb{F}_p) + 2(p+1) = \#E(\mathbb{F}_p) + \#E_{\mathrm{aux}}(\mathbb{F}_p) + \#H(\mathbb{F}_p)$.
- Exact Riemann–Hurwitz genus decomposition $g(\widetilde{C}) = g(E) + g(E_{\mathrm{aux}}) + g(H) = 1 + 1 + 2 = 4$.
- Exact $1/2^m$ shared-$x$ factor-base density penalty and coprime-order group-homomorphism triviality $\gcd(N_E, N_{\mathrm{aux}}) = 1 \implies \mathrm{Hom}(E_{\mathrm{aux}}, E) = 0$.

## 6. Invalidating & Censoring Conditions
- Any Kani–Rosen point-count mismatch across the `32` pairs invalidates Panel 1.
- Any Smart–Satoh–Araki or MOV pairing discrete-log verification failure invalidates Panel 1/2.
- Any isomorphic positive control with relation transfer `< 100.0%` or `Z <= 100 sigma` invalidates Panel 2.
- Any unverified Pollard $\rho$ solve (`[x_rec] G_E != Q_E`) invalidates Panel 3.
- Any `sorry`, custom axiom, or build failure invalidates Panel 4.
