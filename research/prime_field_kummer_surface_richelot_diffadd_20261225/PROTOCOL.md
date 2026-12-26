# Wave 66D Protocol: Prime-Field `E(F_p)` `(2, 2)`-Richelot Gluing, Kummer Quartic Surface `K(C) \subset P^3`, and Differential-Addition Audit (`PRIME-KUMMER-SURFACE-RICHELOT-DIFFADD-20261225`)

- **Study ID:** `PRIME-KUMMER-SURFACE-RICHELOT-DIFFADD-20261225` (`EXP-PKSR-001`)
- **Branch:** `research/prime-kummer-surface-richelot-diffadd-20261225`
- **Immutable Seeds:** `SEEDS.json` (`SplitMix64`, `seed_uint64 = 6644202612250001`)
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Question
Can gluing a prime-order (or odd prime-order subgroup `<G_1>` of a) prime-field elliptic curve $E_1(\mathbb{F}_p)$ into a $(2, 2)$-Richelot-split genus-$2$ hyperelliptic Jacobian $\mathrm{Jac}(C)(\mathbb{F}_p)$ via the explicit dual gluing map $\hat{\Phi}: E_1 \times E_2 \to \mathrm{Jac}(C)$ and projecting onto the explicit Kummer quartic surface $K(C) = \mathrm{Jac}(C)/\{\pm 1\} \subset \mathbb{P}^3$ (with its $16$-node / $16$-trope $16_6$ projective symmetry and fast Gaudry squared-Kummer differential addition `xDBL`/`xADD`) yield more relations, higher Mumford-support smoothness, usable $2$-torsion symmetry beyond $\{\pm 1\}$, or any sub-rho ($< O(\sqrt{N})$) algorithm for coordinate-only prime-order $E_1(\mathbb{F}_p)$ ECDLP?

Conversely, does the forward split $\Phi: \mathrm{Jac}(C) \to E_1 \times E_2$ deliver a genuine $\Theta(p) \to O(p^{1/2})$ speedup for genus-$2$ Jacobians of order $r_1 r_2 \approx p^2$, while the reverse embedding $E_1 \to \mathrm{Jac}(C) \to K(C)$ strictly degrades $E_1(\mathbb{F}_p)$ index calculus to $\Omega(p^{2/3})$ (and $\Theta(p)$ to $\Theta(p^{4/3})$ for full-rank / signed-graph relation collection) because $g = 2$ Mumford splitting squares the factor-base hit probability to $\frac{1}{2}(B/p)^2$ against a rank-$1$ subgroup of order $r_1 \approx p$?

## 2. Explicit Algebraic Construction
1. **Bielliptic `(2, 2)`-Richelot-Split Genus-$2$ Curve & Quintic Model $C_5$:**
   - Choose distinct nonzero $e_1, e_2, e_3 \in \mathbb{F}_p^*$ with $e_i^2$ pairwise distinct and set $a_i = e_i^2$.
   - The bielliptic sextic $C_{\text{bi}}: Y^2 = c (X^2 - a_1)(X^2 - a_2)(X^2 - a_3)$ maps via the exact Möbius isomorphism $X = e_3 + 1/x$, $Y = y / x^3$ (with $c = (2 e_3 (a_3 - a_1)(a_3 - a_2))^{-1} \bmod p$) onto the monic quintic:
     $$C_5: y^2 = f_5(x) = c (2 e_3 x + 1)\big((a_3 - a_1)x^2 + 2 e_3 x + 1\big)\big((a_3 - a_2)x^2 + 2 e_3 x + 1\big).$$
   - The two quotient elliptic curves over $\mathbb{F}_p$ are:
     $$E_1: v_1^2 = (u_1 - c a_1)(u_1 - c a_2)(u_1 - c a_3), \qquad E_2: v_2^2 = (u_2 - k_2/a_1)(u_2 - k_2/a_2)(u_2 - k_2/a_3)$$
     where $k_2 = -c a_1 a_2 a_3 \bmod p$. Both $E_1, E_2$ are selected so that $\#E_1$ and $\#E_2$ have large distinct odd prime subgroup orders $r_1, r_2$ ($\gcd(r_1, r_2) = 1$, $\gcd(2, r_1 r_2) = 1$).
   - The explicit $(2, 2)$-Richelot forward map $\Phi = (\phi_1, \phi_2): \mathrm{Jac}(C_5) \to E_1 \times E_2$ and dual gluing map $\hat{\Phi}: E_1 \times E_2 \to \mathrm{Jac}(C_5)$ satisfy $\Phi(\hat{\Phi}(P_1, P_2)) = ([2]P_1, [2]P_2)$ and $\hat{\Phi}(\Phi(D)) = [2]D$ identically.
   - For pure prime-order $E_1(\mathbb{F}_p)$ (`#E_1 = r` prime, zero $\mathbb{F}_p$-rational $2$-torsion), we also construct the exact bielliptic gluing $C_{\text{bi}}: Y^2 = X^6 + a X^4 + b X^2 + d$ from $E_1: v^2 = u^3 + a u^2 + b u + d$ ($d \neq 0$) via $\hat{\Phi}(P_1, \mathcal{O}) = (X^2 - x(P_1), y(P_1))$.
2. **Exact Kummer Quartic Surface $K(C_5) \subset \mathbb{P}^3$, $16_6$ Configuration, & Fast Squared Kummer `xDBL`/`xADD`:**
   - Cassels–Flynn map $\kappa: \mathrm{Jac}(C_5) \to K(C_5) \subset \mathbb{P}^3$, $(u, v) \mapsto (K_1 : K_2 : K_3 : K_4)$, satisfying the exact Cassels–Flynn quartic $\delta_K(K_1, K_2, K_3, K_4) = 0$.
   - Explicit $16$ $\mathbb{F}_p$-rational nodes (image of $\mathrm{Jac}(C_5)[2] \cong (\mathbb{Z}/2\mathbb{Z})^4$) and $16$ $\mathbb{F}_p$-rational trope linear forms $T_0, \dots, T_{15}$ ($1$ infinity trope $K_1 = 0$, $5$ Weierstrass-infinity tropes $w_i^2 K_1 - w_i K_2 + K_3 = 0$, $10$ Weierstrass-pair tropes $T_{i,j}$), forming the exact $16_6$ Kummer configuration.
   - Exact $\mathbb{F}_p$-rational Göpel tetrad linear isomorphism $M: K(C_5) \xrightarrow{\sim} K^{\text{sq}}(C) \subset \mathbb{P}^3$ onto Gaudry's fast squared Kummer surface with Hudson quartic $\delta_K^{\text{sq}}(X, Y, Z, T) = 0$ and projective differential addition `xDBL` and `xADD`.

## 3. Experimental Panels
- **Panel 1 (Exact Richelot Gluing, Kummer Quartic Verification, & Forward Split-Jacobian Positive Control):**
  1. Across `15` split curves (`14, 16, 18, 20, 22b`, `3` per bit-size) × `256` random checks per curve (`3,840` checks total), verify `100%` exact: $\Phi(\hat{\Phi}(P_1, P_2)) = ([2]P_1, [2]P_2)$, $\hat{\Phi}(\Phi(D)) = [2]D$, $\delta_K(\kappa(D)) = 0$, $\delta_K^{\text{sq}}(\kappa_{\text{sq}}(D)) = 0$, $16_6$ node-trope incidence (`16` nodes × `6` tropes, `16` tropes × `6` nodes), Gaudry `xDBL` vs Cantor `[2]D`, and Gaudry `xADD` vs Cantor `D_1 + D_2`.
  2. Live Forward Split-Jacobian Positive Control (`12, 14, 16, 18, 20b`, `3` curves × `2` targets = `30` hard `Jac(C_5)` DLP instances of order $r_1 r_2$): solve each instance by BOTH (a) forward split $\Phi \to E_1, E_2$ + two $O(\sqrt{p})$ Pollard rho solves + CRT lift and (b) generic `Jac(C_5)` `W=16` Pollard rho, verifying `[k_rec]D == Q` on `100%` of solves and measuring OLS exponents in $\log_2 p$ and group-op / wall-time speedups.
- **Panel 2 (Reverse Embedding `E_1 -> Jac(C) -> K(C)`: Smoothness, `16`-Trope Geometry Audit, & Live Reverse-Gluing Gaudry `g = 2` Index Calculus vs Cold `E_1` Pollard Rho):**
  1. Mumford degree-$2$ smoothness census (`14..22b`, `15` split curves + `5` pure prime-order $E_1$ bielliptic curves, `4,096` samples/curve/regime, $|B_x|/p = 0.125$): compare uniform $\mathrm{Jac}(C_5)$, companion-randomized $\hat{\Phi}([k]G_1, [c]G_2)$, pure $\hat{\Phi}([k]G_1, \mathcal{O})$ (generic prefix FB vs $\iota$-closed FB), and pure prime-order $E_1$ against $\frac{1}{2}(|B_x|/p)^2$.
  2. `8`-feature Kummer $\mathbb{P}^3$ / `16`-trope geometry & scalar-leakage audit (`14..22b`, `1,024` samples/curve): quantify the exact $2$-descent subgroup bias on the `15` non-trivial tropes (`+1` on `100%` of $\hat{\Phi}(\langle G_1 \rangle, \mathcal{O})$ vs `~50%` on uniform $\mathrm{Jac}(C_5)$) AND audit `max |Z|`, ROC `AUC`, and Pearson `R^2` against scalar $k$ across all `8` features.
  3. Live end-to-end reverse-gluing Gaudry $g = 2$ index calculus (`rev_gaudry_classic_fb` with $B = \lfloor 2.5 p^{2/3} \rfloor$ and `rev_gaudry_opt_fb` with $B = \lfloor 0.55 p \rfloor$, exact signed-graph cycle elimination mod $r_1$) vs matched cold $E_1(\mathbb{F}_p)$ `W = 16` Pollard rho on `24` cold targets across `12, 14, 16, 18b` (`72` total live solves, `100%` `[k_rec]G_1 == Q` verified).
- **Panel 3 (Projective Kummer `xDBLADD` vs Montgomery `E_1` `x`-Only Arithmetic & `2`-Torsion Equivalence-Class Symmetry Audit):**
  1. Verify $\hat{\Phi}(\langle G_1 \rangle, \mathcal{O}) \cap \mathrm{Jac}(C_5)[2] = \{\mathcal{O}\}$ (`100%` disjoint across all `15` split curves) and verify `0/15` nonzero $2$-torsion translates preserve $\hat{\Phi}(\langle G_1 \rangle)$, collapsing the `32`-element Kummer symmetry group $(\mathbb{Z}/2\mathbb{Z})^4 \rtimes \{\pm 1\}$ strictly to $\{\pm 1\}$ (`sqrt(2)` factor only, confirmed on `24` live negation-quotiented walks `12..18b`).
  2. Exact projective `F_p`-op count and `200,000`-step live microbenchmark (plus `1,000` randomized exact-parity checks) comparing Gaudry Fast Squared Kummer `xDBL`/`xADD`/`xDBLADD`, Montgomery $E_1$ `x`-only `xDBL`/`xADD`/`xDBLADD`, and native $E_1$ Jacobian `r`-adding walk step.
- **Formalization (Zero-Dep Core Lean 4 `v4.34.1`):**
  - `lean/KummerSurfaceRichelotDiffAdd.lean` with `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `lake build < 15 s`.

## 4. Invalidation & Censoring Rules
- Any failure of Richelot dual/forward identities, Cassels–Flynn/Hudson quartics, $16_6$ incidence, or Kummer `xDBL`/`xADD` vs Cantor parity invalidates the study.
- Any live DLP recovery failing `[k_rec]G == Q` (or `[k_rec]D == Q`) invalidates the study.
- Any `sorry`, custom `axiom`, or `native_decide` in Lean 4 invalidates the formalization.
- Any step exceeding wall timeout is recorded `censored` and never silently dropped.
