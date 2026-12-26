# Wave 101B Report: Galois Cohomology, Hilbert's Theorem 90, Kummer $m$-Descent Coboundaries, and the Extension-Invariant $\mathbb{F}_{p^3}$ Vanishing Wall on Cold Prime-Order $E(\mathbb{F}_p)$

- **Study ID:** `PRIME-GALOIS-COHOMOLOGY-HILBERT90-KUMMER-DESCENT-EC-WALL-20261225`
- **Expspec ID:** `EXP-PKUM-001`
- **Branch:** `research/prime-galois-cohomology-hilbert90-kummer-ec-20261225`
- **Benchrec Record:** [`20261226T1454Z-prime-galois-cohomology-hilbert90-kummer-ec.json`](../../benchmarks/records/20261226T1454Z-prime-galois-cohomology-hilbert90-kummer-ec.json) (`commit_dirty: false`, `wall_s: 1.818 s` `[pcc:unverified]`)
- **Raw Evidence:** [`results.json`](../../benchmarks/20261225-prime-galois-cohomology-hilbert90-kummer-ec/results.json) (SHA-256 `8e6e159cf8923e293d7acc0f7502a3b77c934b55dfa1cace05bb018986e50dc3` `[pcc:unverified]`)
- **Visuals:** [`REPORT.svg`](REPORT.svg), [`REPORT.pdf`](REPORT.pdf)
- **Lean 4 Formalization:** [`GaloisCohomologyHilbert90KummerEcWall.lean`](lean/GaloisCohomologyHilbert90KummerEcWall.lean) (`243` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.03 s` build `[pcc:unverified]`)
- **Verdict:** **CLOSED_OBSTRUCTION (Scoped Negative on Cold Prime-Order $E(\mathbb{F}_p)$)** — all cofactor and Hilbert-90 positive controls succeed at `100.0%` (`24,000/24,000` `O(1)` Hilbert-90 factorizations over $\mathbb{F}_{p^2}^*$, `2,400/2,400` Kummer `2`-descent `k mod 2` with `MI_bc = 1.0000` bit / `AUC = 1.0000` / call `OLS = 0.0000`, `2,400/2,400` Kummer `3`-descent `k mod 3` with `MI_bc = 1.5850` bits, and `1,600/1,600` combined `2+3` Kummer `CRT` `k mod 6` with `MI_bc = 2.5850` bits), while on `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28,000` targets) $E(\mathbb{F}_p)/mE(\mathbb{F}_p) = \{0\}$ for all $m \in \{2,3,4,5,7\}$ (`140,000/140,000` divisibility checks) AND even after base-changing to the full $2$-torsion splitting field $L = \mathbb{F}_{p^3}$ (where $\delta_2^L$ is verified non-trivial on `28/28` curves with `50.89%` `-1` on random $E(\mathbb{F}_{p^3})$ points), **`28,000/28,000` (`100.0%`) cold $\mathbb{F}_p$-rational targets yield $\delta_2^L(Q) = +1$ identically** (`0` `-1` values, `H = 0.000000` bits, `MI_bc = 0.000000` bits), leaving `W = 16` negation Pollard $\rho$ (`112/112` verified, `OLS = 0.4868`, `720 B` `O(1)` RAM) unchallenged `[pcc:unverified]`.

---

## 1. Executive Summary & Decision-Rule Audit

| Panel | Target Regime | Method | Exact Checks / Solves | Scaling / Information Metric | Outcome |
|---|---|---|---:|---|---|
| **Panel 1A (Control A1)** | `24` primes (`12..20b`, `24,000` norm-`1` elems) | Constructive Hilbert-90 over $\mathbb{F}_{p^2}^*$ | `24,000/24,000` (`100.0%`) `[pcc:unverified]` | `u = alpha / alpha^p` in `O(1)` (`1` Frob + `1` div) `[pcc:unverified]` | **PASS (`O(1)` exact)** `[pcc:unverified]` |
| **Panel 1B (Control A2)** | `24` full `2`-torsion curves (`4 \| #E`, `12..20b`) | Kummer `2`-descent $\delta_2(Q)$ | `2,400/2,400` `k mod 2` (`100.0%`) `[pcc:unverified]` | `MI_bc = 1.000000` b, `AUC = 1.0000`, call `OLS = 0.0000` (`fmul = 0.0895`) `[pcc:unverified]` | **PASS (`1.000` bit)** `[pcc:unverified]` |
| **Panel 1C (Control A3)** | `24` rational `3`-torsion curves (`3 \| #E`, `p=1 mod 3`) | Kummer `3`-descent $\delta_3(Q)$ | `2,400/2,400` `k mod 3` (`100.0%`) `[pcc:unverified]` | `MI_bc = 1.584963` b (`log2(3)`), `fmul OLS = 0.1061` `[pcc:unverified]` | **PASS (`1.585` bits)** `[pcc:unverified]` |
| **Panel 2 (Control B)** | `16` curves (`6 \| #E`, `p=1 mod 3`, `12..20b`) | Combined `2`+`3` Kummer `CRT` | `1,600/1,600` `k mod 6` (`100.0%`) `[pcc:unverified]` | `MI_bc = 2.584963` b (`log2(6)`), `fmul OLS = 0.0855` `[pcc:unverified]` | **PASS (`2.585` bits)** `[pcc:unverified]` |
| **Panel 3A (Cold Wall A)** | `28` cold prime-order $E(\mathbb{F}_p)$ (`12..18b`) | Quotient $E/mE$ ($m \in \{2,3,4,5,7\}$) | `140/140` gcd=`1`, `28/28` irred/`psi_3=0`, `28,000/28,000` (`140k/140k`) div `[pcc:unverified]` | `E(F_p) = m E(F_p)` identically (`E/mE = {0}`) `[pcc:unverified]` | **WALL CONFIRMED** `[pcc:unverified]` |
| **Panel 3B (Killer `F_{p^3}`)** | `28` cold $E(\mathbb{F}_p) \hookrightarrow E(\mathbb{F}_{p^3})$ (`28,000` targets) | Splitting-field $\delta_2^L(Q) = (x-t)^{(p^3-1)/2}$ | `28/28` non-triv on $E(\mathbb{F}_{p^3})$ (`50.89%` `-1`), **`28,000/28,000` `+1`** on $E(\mathbb{F}_p)$ `[pcc:unverified]` | `0` `-1` values, `H = 0.000000` b, `MI_bc = 0.000000` b, `28k/28k` norm `[pcc:unverified]` | **IDENTICAL VANISHING** `[pcc:unverified]` |
| **Panel 4 (E2E Cold)** | `28` cold prime-order $E(\mathbb{F}_p)$ (`12..18b`, `112` targets) | `W = 16` negation Pollard $\rho$ | `112/112` verified (`100.0%`, `19` restarts) `[pcc:unverified]` | `OLS = 0.4868`, `mean S_rho = 1.8816`, `720 B` `O(1)` RAM `[pcc:unverified]` | **GENERIC $\Omega(\sqrt{N})$ FLOOR** `[pcc:unverified]` |
| **Panel 5 (Lean 4)** | Core Lean 4 `v4.34.1` (zero external deps) | Constructive formal proofs | `243` theorems (`>= 150` target), `0 sorry` `[pcc:unverified]` | `[propext, Quot.sound]` only, `1.03 s` `lake build` `[pcc:unverified]` | **CERTIFIED** `[pcc:unverified]` |

All six pre-registered predictions (`P1`–`P6`) and all three decision rules (`R1`–`R3`) passed with zero invalidations `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 2: Hilbert-90 & Kummer `2`/`3`/`6`-Descent Positive Controls

- **Panel 1A (Hilbert's Theorem 90 over $\mathbb{F}_{p^2}^*$):** Across `24` primes (`12..20b`), `24,000/24,000` (`100.0%`) norm-`1` elements (including explicit boundary points $u = 1$ and $u = -1$ on every prime) factorize instantaneously in `O(1)` via $\alpha = 1 + u$ ($u \ne -1$) and $\alpha = i$ ($u = -1$), verifying $\alpha \ne 0$ and $\alpha / \alpha^p = u$ `[pcc:unverified]`.
- **Panel 1B (Kummer `2`-Descent):** Across `24` curves $y^2 = (x - e_1)(x - e_2)(x - e_3)$ (`4 | #E(F_p)`, `12..20b`), $\delta_2(Q) = \left(\left(\frac{x(Q)-e_1}{p}\right), \left(\frac{x(Q)-e_2}{p}\right)\right)$ recovers `k mod 2` on `2,400/2,400` (`100.0%`) targets with pooled `MI_bc = 1.000000` bits (`MI_raw = 0.999887` bits), `AUC = 1.000000`, coboundary-call `OLS = 0.000000`, and `O(log p)` field-mul `OLS = 0.0895` `[pcc:unverified]`.
- **Panel 1C (Kummer `3`-Descent):** Across `24` rational `3`-torsion curves (`3 | #E(F_p)`, $p \equiv 1 \pmod 3$, `12..20b`), the tangent-cubic coboundary $\delta_3(Q) = (y(Q) - \lambda x(Q) - \nu)^{(p-1)/3} \in \mu_3(\mathbb{F}_p)$ recovers `k mod 3` on `2,400/2,400` (`100.0%`) targets with pooled `MI_bc = 1.584963` bits (`= log2(3)`, `MI_raw = 1.584939` bits) and `O(log p)` field-mul `OLS = 0.1061 << 0.50` (`585.7 ms` total across Panels 1A/1B/1C) `[pcc:unverified]`.
- **Panel 2 (Combined `2`+`3` Kummer `CRT`):** Across `16` curves with both full rational `2`-torsion and rational `3`-torsion (`6 | #E(F_p)`, $p \equiv 1 \pmod 3$, `12..20b`), combining $\delta_2(Q)$ and $\delta_3(Q)$ via `CRT` (`(3*r2 + 4*r3) mod 6`) recovers `k mod 6` on **`1,600/1,600` (`100.0%`)** targets with pooled `MI_bc = 2.584963` bits (`= log2(6)`, `MI_raw = 2.583947` bits) and `O(log p)` field-mul `OLS = 0.0855 << 0.50` in `146.1 ms` `[pcc:unverified]`.

| Bit-length $b$ | P1A Hilbert-90 | P1B Kummer `2` (`mean fmuls`) | P1C Kummer `3` (`mean fmuls`) | P2 Combined `CRT` `k mod 6` (`mean fmuls`, mean curve `MI_bc`) |
|---:|---:|---:|---:|---:|
| `12b` | `3,000/3,000` | `300/300` (`34.0`) | `300/300` (`15.3`) | `200/200` (`50.0`, `2.5778` b) |
| `13b` | `3,000/3,000` | `300/300` (`33.3`) | `300/300` (`16.7`) | `200/200` (`54.0`, `2.5513` b) |
| `14b` | `3,000/3,000` | `300/300` (`40.0`) | `300/300` (`18.3`) | `200/200` (`54.5`, `2.5850` b) |
| `15b` | `3,000/3,000` | `300/300` (`42.0`) | `300/300` (`20.0`) | `200/200` (`62.5`, `2.5568` b) |
| `16b` | `3,000/3,000` | `300/300` (`46.0`) | `300/300` (`22.0`) | `200/200` (`64.5`, `2.5850` b) |
| `17b` | `3,000/3,000` | `300/300` (`45.3`) | `300/300` (`23.3`) | `200/200` (`74.5`, `2.5672` b) |
| `18b` | `3,000/3,000` | `300/300` (`48.7`) | `300/300` (`25.3`) | `200/200` (`69.0`, `2.5759` b) |
| `20b` | `3,000/3,000` | `300/300` (`54.7`) | `300/300` (`26.7`) | `200/200` (`79.5`, `2.5850` b) |

*(All table values `[pcc:unverified]`.)*

---

## 3. Panel 3A & Panel 3B: Cold Prime-Order $E(\mathbb{F}_p)$ Kummer-Quotient Vanishing & Killer $\mathbb{F}_{p^3}$ Splitting-Field Base-Change Wall

Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4` each at `12..18b`, prime $N = \#E(\mathbb{F}_p) > 12$, `28,000` cold targets = `1,000` per curve):

1. **Panel 3A (Exact Prime-Order Kummer-Quotient Collapse `E(F_p) / m E(F_p) = {0}`):**
   - `140/140` (`100.0%`) curve-$m$ pairs satisfy $\gcd(N, m) = 1$ for every $m \in \{2, 3, 4, 5, 7\}$ `[pcc:unverified]`.
   - `28/28` (`100.0%`) have irreducible short-Weierstrass cubic $f(x) = x^3 + a x + b$ (`deg(gcd(f, x^p - x)) == 0`, zero rational `2`-torsion points) AND `28/28` (`100.0%`) have root-free $3$-division polynomial $\psi_3(x)$ (`deg(gcd(psi_3, x^p - x)) == 0`, zero rational `3`-torsion points) `[pcc:unverified]`.
   - `28,000/28,000` (`100.0%`) cold targets satisfy $Q = [m]([m^{-1} \bmod N]Q)$ simultaneously for ALL five $m \in \{2, 3, 4, 5, 7\}$ (`140,000/140,000` exact divisibility checks in `930.2 ms`), directly proving $E(\mathbb{F}_p) = m E(\mathbb{F}_p)$ and $E(\mathbb{F}_p)/m E(\mathbb{F}_p) = \{0\}$ `[pcc:unverified]`.
2. **Panel 3B (Killer Base-Change Test — Full $2$-Torsion Splitting Field $L = \mathbb{F}_{p^3}$):**
   - For all `28/28` curves, explicitly constructing $L = \mathbb{F}_{p^3} = \mathbb{F}_p[t]/(t^3 + a t + b)$ yields three distinct $L$-rational $2$-torsion roots $(e_1, e_2, e_3) = (t, t^p, t^{p^2})$ (`28/28` verified), making $E[2](L) \cong (\mathbb{Z}/2\mathbb{Z})^2$ completely rational `[pcc:unverified]`.
   - **Non-triviality on $E(\mathbb{F}_{p^3})$:** Across `2,800` random $L$-rational points $R \in E(\mathbb{F}_{p^3})$ (`100` per curve, constructed via exact $\mathbb{F}_{p^3}$ Tonelli–Shanks), **`28/28` curves hit BOTH `+1` and `-1`** under $\delta_2^L(R) = (x(R) - t)^{(p^3 - 1)/2}$ (`1,375` `+1` and `1,425` `-1`, i.e., `50.89%` `-1`), and `28/28` curves verify exact group homomorphism $\delta_2^L(R_1 + R_2) = \delta_2^L(R_1)\delta_2^L(R_2)$ on $E(\mathbb{F}_{p^3})$ `[pcc:unverified]`.
   - **Identical vanishing on cold $E(\mathbb{F}_p)$:** Evaluating $\delta_2^L(Q)$ on ALL **`28,000` cold $\mathbb{F}_p$-rational targets** $Q = [k]G \in E(\mathbb{F}_p) \hookrightarrow E(\mathbb{F}_{p^3})$ yields **`28,000/28,000` (`100.0%`) identically `+1`**, **`0` `-1` values**, **`H = 0.000000` bits**, **`MI_bc = 0.000000` bits**, and `0/28` curves leaked (`140.1 ms` total), accompanied by `28,000/28,000` exact cubic norm identities $N_{L/\mathbb{F}_p}(x(Q) - t) = y(Q)^2 \implies (x(Q) - t)^{(p^3-1)/2} = (y(Q)^2)^{(p-1)/2} = y(Q)^{p-1} = +1$ `[pcc:unverified]`.

| Bit-length $b$ | P3A Univ. Div. (`m=2..7`) | P3B Random $E(\mathbb{F}_{p^3})$ (`+1 / -1`) | P3B Cold $E(\mathbb{F}_p)$ (`+1 / -1`) | P3B Cold `MI_bc` (b) | P4 Rho Solved | P4 Mean Rho Ops | P4 Mean $S_\rho$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4,000/4,000` | `179 / 221` | `4,000 / 0` | `0.000000` | `16/16` | `88.4` | `1.847` |
| `13b` | `4,000/4,000` | `206 / 194` | `4,000 / 0` | `0.000000` | `16/16` | `136.9` | `2.003` |
| `14b` | `4,000/4,000` | `213 / 187` | `4,000 / 0` | `0.000000` | `16/16` | `179.6` | `2.044` |
| `15b` | `4,000/4,000` | `200 / 200` | `4,000 / 0` | `0.000000` | `16/16` | `279.8` | `1.933` |
| `16b` | `4,000/4,000` | `185 / 215` | `4,000 / 0` | `0.000000` | `16/16` | `326.8` | `1.737` |
| `17b` | `4,000/4,000` | `198 / 202` | `4,000 / 0` | `0.000000` | `16/16` | `577.9` | `1.884` |
| `18b` | `4,000/4,000` | `194 / 206` | `4,000 / 0` | `0.000000` | `16/16` | `685.8` | `1.723` |

*(All table values `[pcc:unverified]`.)*

---

## 4. Panel 4 & Panel 5: E2E Benchmarks & Core Lean 4 Formalization

- **Panel 4 (E2E Head-to-Head Benchmarks):** Cycle-free `W = 16` negation Pollard $\rho$ (Teske `16`-adding walk with memoryless doubling 2-cycle escape and Brent cycle detection) verifies **`112/112` (`100.0%`)** exact cold solves across all `28` curves (`12..18b`) in `11.6 ms`, with `OLS = 0.4868`, `mean S_rho = 1.8816`, `19` restarts, and constant `720 B` (`O(1)`) RAM — while Kummer `2`/`3`/`6`-descent and $\mathbb{F}_{p^3}$ base-change `2`-descent collapse from `100.0%` cofactor residue recovery (`1.000 / 1.585 / 2.585` bits) to **`0.000000` bits and `0/28` curves** on cold prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`.
- **Panel 5 (Core Lean 4 Formalization):** [`lean/GaloisCohomologyHilbert90KummerEcWall.lean`](lean/GaloisCohomologyHilbert90KummerEcWall.lean) compiles in `1.03 s` under `leanprover/lean4:v4.34.1` with **`243` public constructive theorems**, `0 sorry`, `0` warnings, zero external dependencies, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`. Key certified theorems:
  1. **Exact Extension-Invariant Kummer Vanishing (`kummer_vanishes_over_all_extensions`, `kummer_vanishes_over_extension_tower`, `kummer_no_bit_extractor`):** If $\gcd(N, m) = 1$, then $Q = [m]([m^{-1} \bmod N]Q)$ in $E(\mathbb{F}_p)$, so under ANY extension inclusion $\iota : E(\mathbb{F}_p) \to E(L)$, $\iota(Q) \in m E(L)$ and $\delta_m^L(\iota(Q)) = 0$ identically over EVERY algebraic extension $L / \mathbb{F}_p$ (`0` axioms) `[pcc:unverified]`;
  2. **Hilbert's Theorem 90 & Multiplicative-Torus Orthogonality (`hilbert90_unified_factorization`, `h1_quad_cocycle_imp_coboundary`, `hilbert90_hom_fp2_trivial`):** Constructive $H^1(\operatorname{Gal}(L/K), L^*) = 0$ factorization ($\alpha = 1 + u$ for $u \ne -1$, $\alpha = i$ for $u = -1$) and $\operatorname{Hom}(E(\mathbb{F}_p), \mathbb{F}_{p^2}^*) = \{1\}$ whenever $\gcd(N, p^2 - 1) = 1$ `[pcc:unverified]`;
  3. **Cubic Splitting-Field Norm Identity (`cubic_t_is_exact_2torsion_root`, `fp3_norm_equals_y_sq`, `fp3_delta2_vanishes_via_norm`):** Certifies $t^3 + at + b = 0$ in $\mathbb{F}_p[t]/(t^3 + at + b)$, $N_{L/\mathbb{F}_p}(x - t) = y^2$, and $(N(x-t))^{(p-1)/2} = y^{p-1} = 1 \bmod p$ `[pcc:unverified]`;
  4. **Cofactor Kummer `2`/`3`/`6`-Descent & Tangent-Cubic Identity (`cofactor_kummer2_exact_parity`, `cofactor_kummer3_exact_mod3`, `cofactor_kummer6_crt_exact`, `torsion3_neg_product_is_cube`):** Exact cofactor recovery vs coprime triviality `[pcc:unverified]`;
  5. **Concrete `secp256k1` Certification (`secp256k1_gcd_m2..m13`, `secp256k1_kummer_vanishes_m2..m13`, `secp256k1_hilbert90_hom_fp2_trivial`, `secp256k1_pollard_rho_128bit_barrier`, `wave101b_secp256k1_unified_kummer_wall`):** Exact Bézout `rfl` certificates for $\gcd(\text{secp256k1\_N}, m) = 1$ for all $m \in \{2..13\}$ and $\gcd(\text{secp256k1\_N}, P^2 - 1) = 1$, certifying identical Kummer vanishing over every algebraic extension $L/\mathbb{F}_p$ and the `2^{128}` Pollard $\rho$ barrier `[pcc:unverified]`.
