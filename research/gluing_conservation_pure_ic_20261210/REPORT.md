# Curve Gluing for Pure Index Calculus ECDLP: Lean 4 Conservation Formalization & Multi-Replicate Pure-Rust `ICM` Engine

## 1. Executive Summary

This package delivers a four-module **Lean 4.36.0** formalization (`28` primary theorems, `41` kernel-audited declarations, zero `sorryAx`, zero `native_decide`, zero custom axioms, wired into `CORE_LEAN_PROJECTS`) and a zero-dependency **Pure-Rust** engine (`crates/gluing-pure-ic`) characterizing $(2,2)$-curve gluing, higher-level covers, and Weil descent in **100% Pure Index Calculus** on strictly ordinary non-special elliptic curves ($j(E) \not\equiv 0, 1728$). All empirical runs and exploratory host CPU timing ratios carry no signed PCC record (`[pcc:unverified]`). [pcc:unverified]

1. **Clifford–Riemann–Roch & Frey–Kani Gluing Conservation Over Prime Fields (`thm01`–`thm08`):** For any genus-$g$ curve $C/\mathbb{F}_p$ ($g \ge 2$) equipped with a branched cover $\pi : C \to E$, Riemann–Roch and Clifford's theorem force every base-point-free linear series $g^r_d$ ($r \ge 1$) to leave residual unknown degree $d - r \ge 1$, with equality $d - r = 1$ if and only if $C$ is hyperelliptic and $g^r_d = g^1_2$ (`thm03`). Because any $g^1_2$ fibers through the hyperelliptic involution $\iota_C$, its pushforward relation on an odd-order elliptic factor $E$ collapses tautologically to $[m]O_E = O_E$ (`thm04`), keeping prime-field genus-2 gluing smoothness at $\Theta((|\mathcal{B}|/p)^2)$ versus $\Theta(|\mathcal{B}|/p)$ for native genus-1 Semaev $S_3$ (`thm06`, `ICM-29`, `ICM-34`). [pcc:unverified]
2. **Universal $(2,2)$-Self-Gluing Eliminates Twist Leakage (`thm09`–`thm20`, `ICM-22`, `ICM-26`, `ICM-28..30`, `ICM-32..34`):** Whenever $E(\mathbb{F}_p)$ has odd prime order $n$, its $2$-torsion cubic $f(x) = x^3 + a x + b$ is irreducible over $\mathbb{F}_p$, and Frobenius root cycling defines an explicit $\mathbb{F}_p$-rational order-3 Möbius map $T_\sigma \in \operatorname{PGL}_2(\mathbb{F}_p)$ constructing an untwisted $(2,2)$-self-gluing $C_{EE}/\mathbb{F}_p$ with $\operatorname{Jac}(C_{EE}) \sim_{(2,2)} E \times E$ (`thm09`–`thm14`). Explicit $(x_0, \alpha, \gamma)$ certificates and ordinary guards are proved completely axiom-free (`[]`) for all five NIST prime curves (**P-192, P-224, P-256, P-384, P-521**) in `thm15`–`thm20` and cross-checked live at 256 bits on **NIST P-256** in Rust. Across `7` primes $p \in [1019..10007]$ and `3` independent replicates (`r0`, `r1`, `r2`) under matched 2-core RREF `col_G`-pivot extraction, $(2,2)$-self-gluing reduces trials by **`2.28x–17.68x`** and counted `FPM` by **`1.94x–14.92x`** against twist-gluing on every `(p, rep)` cell while native genus-1 $S_3$ remains fastest over $\mathbb{F}_p$. [pcc:unverified]
3. **Higher-Level Covers, Vélu Isogeny Neighbors, and Prym Obstructions (`thm26`–`thm28`, `ICM-23..25`, `ICM-27`):** Level-3 trace compatibility ($3 \mid t_E$, `thm26`) and degree-3 Chebyshev–Kuhn genus-2 covers $C_c : Y^2 = (X^2 - 4)(X^3 - 3 X - c) \xrightarrow{\deg 3} E_1$ solve scalar-blind Pure-IC across $p \in \{839, 1019, 1307\}$ (`ICM-23`); bounded $\ell \in \{3, 5\}$ Vélu isogeny-neighbor search discovers `4` rational 3-isogenies and `1` rational 5-isogeny at $p = 4003$ and solves the composed degree-12 route end-to-end (`thm27`, `ICM-24`, `ICM-25`); rational-2-torsion Prym covers yield `0/224` odd-order curve matches (`thm28`, `ICM-27`). [pcc:unverified]
4. **Extension-Field Gluing + Weil Descent Wins End-to-End (`m = 2` and `m = 3`, `thm07`–`thm08`, `thm21`–`thm25`, `ICM-37`, `ICM-38`):** For $m = 2$ ($\mathbb{F}_{q^2} \to \mathbb{F}_q$, $q \in [31..251], q^2 \le 63,001$), Galois-stable reciprocal $(2,2)$-gluing beats matched-$|\mathcal{B}|$ native $S_3$ at $q = 251$ by **`216.3x–275.0x` fewer trials**, **`16.08x–20.26x` fewer counted `FPM`**, and **`21.83x–27.49x` faster exploratory host CPU wall time** across `r0..r2` (lowering empirical trial slope vs $\log n$ from `0.860–1.117` to **`0.453–0.538`**). For $m = 3$ ($\mathbb{F}_{q^3} \to \mathbb{F}_q$, $q \in [17..43], q^3 \le 79,507$, sub-$\sqrt{n}$ $O(n^{4/9})$ regime `thm25`), Galois-twisted Ciani smooth plane-quartic genus-3 descent ($\operatorname{Jac}(C_{\text{Ciani}}/\mathbb{F}_q) \sim_{(2,2,2)} \operatorname{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$) crosses strictly below matched 2-core $S_3$ total `FPM` by $q = 29$ in all three replicates (`q = 23` in `r0`) and achieves **`15.3x–19.9x` fewer trials**, **`1.78x–2.30x` fewer counted `FPM`**, and **`2.13x–3.03x` faster exploratory host CPU wall time** at $q = 43$ (empirical trial slope **`-0.058..0.082`** vs `0.754..0.973` for $S_3$). [pcc:unverified]

---

## 2. Strict `ecdlp-index-calculus-only` & Measurement Hygiene

- **Ordinary non-special curves enforced programmatically:** Every curve instance ($E/\mathbb{F}_p$, $E/\mathbb{F}_{q^2}$, $E/\mathbb{F}_{q^3}$, Chebyshev–Kuhn subcovers, Vélu neighbors, and all five NIST prime curves) programmatically asserts $\Delta(E) \neq 0$, $j(E) \neq 0, 1728$, Tate non-isogeny over the base field to $j \in \{0, 1728\}$, non-supersingularity ($t_E \not\equiv 0 \pmod p$), non-anomalousness ($\#E \neq p$), and high MOV embedding degree. Negative unit tests check immediate rejection of $j = 0$, $j = 1728$, singular, and anomalous inputs. [pcc:unverified]
- **100% Pure Index Calculus & matched 2-core LA stopping rule:** Every solve uses an explicit sub-square-root coordinate factor base ($|\mathcal{B} \cup \mathcal{L}| < 0.45\sqrt{n} = o(n^{1/2})$), algebraic Mumford/Diem/Semaev decomposition, optional 1-LP signed gain-graph cycle elimination, homogeneous modular RREF `col_G`-pivot extraction over $\mathbb{Z}/n\mathbb{Z}$ (identical 2-core stopping rule across candidate and baseline arms), and scalar-blind $[x_{\text{rec}}]G = Q$ replay. Zero BSGS, zero Pollard $\rho$ / kangaroo, zero birthday/MITM walks, and zero Pohlig–Hellman subroutines exist anywhere in the crate. All host CPU timings are exploratory (`Tier: unisolated local host`, `[pcc:unverified]`), paired with deterministic field-operation counts (`FPM = fmul + fsqr + 10 * finv`). [pcc:unverified]

---

## 3. Deliverable 1: Lean 4.36.0 Formalization (`research/gluing_conservation_pure_ic_20261210/lean/`)

### 3.1 Module & Theorem Inventory (`41` Audited Declarations, `28` Primary Theorems, `0` `sorryAx`, `0` `native_decide`)

| Module | Theorems | Core Formalized Mathematical Statements | Axioms Used |
| :--- | :--- | :--- | :--- |
| `CliffordRiemannRochAndFreyKani.lean` | `projDim_le_degree`, `thm01`–`thm08` | Non-special & Clifford residual bounds ($d - r = g$ when $h^1 = 0$; $d - r \ge r + 1$ when special; $d - r = 1 \iff (r=1, d=2)$); tautological pushforward of $g^1_2$ on odd-order $E$; Frey–Kani anti-isometric pullback orthogonality; prime-field exponent gap ($3/4 < 1$) vs $\mathbb{F}_{q^2} \to \mathbb{F}_q$ ($1/2 < 3/4$) and $\mathbb{F}_{q^3} \to \mathbb{F}_q$ ($4/9 < 1/2$) descent exponents | Standard core (`propext`, `Classical.choice`, `Quot.sound`) |
| `UniversalSelfGluingAndMobius.lean` | `thm09`–`thm14` | Order-3 $\operatorname{PGL}_2$ matrix cube $M^3 = -(\alpha - x_0)^3 I_2$; universal Möbius identities $f(x_0) = (\alpha - x_0)^3$, $f(\alpha) = -(\alpha - x_0)^3$, $\Delta_f = (9(\alpha - x_0)(\alpha^2 - \alpha x_0 + x_0^2))^2$; $p \equiv 3 \pmod 4$ opposite-square dichotomy; $\pi_2$ curve morphism & 3-cycle character product $(\Delta_0 \Delta_1 \Delta_2)^2$; 1-inversion balanced Mumford exact polynomial division $F_6(X) - V(X)^2 = (X^2 - s_1)(X^2 - s_2)(u_2 X^2 + u_1 X + u_0)$; Puiseux `L3`/`L4` degree drop | Standard core (`propext`, `Classical.choice`, `Quot.sound`) |
| `NistPrimeCurvesGluingCertificates.lean` | `thm15`–`thm20` | Exact multi-hundred-bit ordinary non-special guards ($\Delta \not\equiv 0$, $j \not\equiv 0, 1728$, $t \not\equiv 0$, $n \neq p$, $4p - t^2 \in [1, 4p)$), smallest odd prime trace divisors ($\ell \mid t_E$: `89`, `17626237`, `113`, `1327`, `3`), and explicit $(2,2)$-self-gluing $(x_0, \alpha, \gamma)$ certificates for **P-192, P-224, P-256, P-384, and P-521** | **`[]` (completely axiom-free kernel reduction)** |
| `CubicExtensionCianiAndHigherCovers.lean` | `thm21`–`thm28` | Ciani $V_4$ Klein-four quartic invariance; biquadratic quotient square completion; symmetric Ciani discriminant $B_1^2 - 4 A_1 C_1 = -16 \alpha_1 \Delta_{\text{Ciani}}$; biquadratic-to-Weierstrass birational map; Bezout $6 + 6 = 12$ target smoothing & $4/9 < 1/2$ sub-$\sqrt{n}$ 0-LP Pure-IC exponent; `ICM-23` level-3 trace anti-isometry criterion; `ICM-24`/`ICM-26` coprime isogeny-cover subgroup retention; `ICM-27` rational-2-torsion Prym odd-order obstruction | Standard core (`propext`, `Classical.choice`, `Quot.sound`) |

### 3.2 Kernel & Repository Gate Receipts

- `lake build`: `Build completed successfully (12 jobs).` (exit `0`) [pcc:unverified]
- `lake env leanchecker --fresh GluingConservationPureIC`: fresh kernel replay passed (exit `0`) [pcc:unverified]
- `tools/lean/AuditAxioms.lean`: `audited 41 theorems; 0 failing, 0 trusted (native_decide)` (exit `0`) [pcc:unverified]
- Registered in `CORE_LEAN_PROJECTS` inside `tools/lean/current-corpus-gate.py` (`check_core_lean_projects` replay passed across all `5` `.lean` files, `test_current_corpus_gate.py` `92` unit tests OK). [pcc:unverified]

---

## 4. Deliverable 2: Pure-Rust Crate (`crates/gluing-pure-ic/`) & 3-Replicate (`r0..r2`) Results

### 4.1 Live 256-Bit NIST P-256 `(2,2)`-Self-Gluing Certificate

`certify_nist_p256_self_gluing()` computes $r^{p_{256}} \bmod (r^3 - 3 r + b_{256})$ from scratch in `[u64; 4]` arithmetic, matching Lean 4 `thm18` bit-for-bit and checking the 1-inversion balanced Mumford divisor identity on $R_1 = G_{256}, R_2 = [2]G_{256}$ (`[pcc:unverified]`): [pcc:unverified]

- $j(E_{256}) = \texttt{0x1198954424ebb0f8479de43131caece8ee0a9b13a558c21e0b2f74e3fcd36aa3} \notin \{0, 1728\}$ [pcc:unverified]
- $x_0 = \texttt{0xa69c0254a389c0ba9d2c1ada61820a3782ad10984d959dc723057d175be7127f}$ [pcc:unverified]
- $\alpha = \texttt{0xb42a338306b0d32e16bfa27b15167c84e26ff6197ebe132f18c8bf26cbeb4dcb}$ [pcc:unverified]
- $\gamma = \sqrt{f_{256}(x_0)} = \texttt{0xf3ed23811a027b3b16f06341dd0386a3e98f56bf98ae1abcbaa285f82305b992}$ [pcc:unverified]

### 4.2 Prime-Field 3-Arm 0-LP Pure-IC Scaling Ladder (`ICM-22`, `ICM-26`, `ICM-28..30`, `ICM-33`, `ICM-34`)

Representative `r0` rows (`p = 1019..10007`, matched $|\mathcal{B}| < 0.45\sqrt{n}$, matched 2-core RREF `col_G`-pivot extraction; across all `21` `(p, rep)` cells in `results.json`, self-gluing beats twist-gluing by `2.28x–17.68x` trials and `1.94x–14.92x` `FPM` `[pcc:unverified]`): [pcc:unverified]

| $p$ | $n = \#E(\mathbb{F}_p)$ | $j(E)$ | $|\mathcal{B}|$ | Twist-Gluing Trials (`r0`) | Self-Gluing Dual-Proj Trials (`r0`) | Self vs Twist Speedup (Trials / `FPM`, `r0`) | Native $S_3$ ($g=1$) Trials (`r0`) | Replay $x_{\text{rec}}$ (`r0`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1019` | `977` | `1` | `12` | `53,513` | `3,027` | **`17.68x` / `14.92x`** | `604` | `326` (`[x]G=Q`) |
| `2003` | `2039` | `301` | `18` | `36,419` | `10,729` | **`3.39x` / `2.81x`** | `2,172` | `1706` (`[x]G=Q`) |
| `3011` | `3067` | `2353` | `24` | `77,697` | `19,969` | **`3.89x` / `3.21x`** | `3,058` | `1594` (`[x]G=Q`) |
| `4003` | `4093` | `2304` | `27` | `118,887` | `50,589` | **`2.35x` / `1.94x`** | `4,110` | `1165` (`[x]G=Q`) |
| `6011` | `5953` | `5436` | `33` | `146,785` | `46,628` | **`3.15x` / `2.67x`** | `6,269` | `1147` (`[x]G=Q`) |
| `8011` | `8087` | `1822` | `39` | `364,175` | `73,978` | **`4.92x` / `4.11x`** | `6,049` | `1179` (`[x]G=Q`) |
| `10007` | `10193` | `7852` | `42` | `418,527` | `132,126` | **`3.17x` / `2.63x`** | `9,242` | `3530` (`[x]G=Q`) |

### 4.3 Prime-Field 1-LP Cycle Ladder (`ICM-32`) & Higher Covers / Controls (`ICM-23`, `ICM-24`, `ICM-25`, `ICM-27`)

- **1-LP Signed Gain-Graph Cycle Ladder (`ICM-32`, `p = 2003..8011`, `r0..r2`):** $T_\sigma$-closed 3-cycle partitions $(\mathcal{B}_{\text{core}}, \mathcal{L})$ with $|\mathcal{B}_{\text{core}} \cup \mathcal{L}| < 0.45\sqrt{n}$ preserve 0-LP/1-LP status across both projections $(\pi_{1*}, \pi_{2*})$ and solve `15/15` `(p, rep)` cells (`r0` trials: `18,264`, `36,150`, `42,232`, `57,887`, `78,850` for self-gluing 1-LP vs `1,096`, `2,213`, `1,424`, `1,959`, `4,432` for $S_3$ 1-LP). [pcc:unverified]
- **Degree-3 Chebyshev–Kuhn Cover (`ICM-23`, `p in {839, 1019, 1307}`):** Confirms $3 \nmid t_E$ on the prime-ladder base curves and executes Cantor genus-2 Pure-IC on $C_c : Y^2 = (X^2 - 4)(X^3 - 3 X - c) \xrightarrow{\deg 3} E_1$ (`n_sub in {199, 257, 311}`, $|\mathcal{B}| \in \{6, 6, 7\}$) using a 4096-element factor-base coset chain (`0` extra unknowns, `9/9` `[x_rec]G = Q` solves across `r0..r2`). [pcc:unverified]
- **Vélu Odd-Isogeny Neighbor Cover Search (`ICM-24`, `ICM-25`) & Prym Control (`ICM-27`):** Scans $\ell \in \{3, 5\}$ Vélu isogenies across $p \in [1019..10007]$, discovering `4` rational 3-isogenies and `1` rational 5-isogeny at $p = 4003$ ($n = 4093$) and solving the degree-12 (`3 x 4`) route end-to-end across `r0..r2`; rational-2-torsion Prym covers yield `0/32` odd-order target matches per prime (`0/224` total) vs `7/7` for order-3 Frobenius `C_{EE}`. [pcc:unverified]

### 4.4 Quadratic Extension $m = 2$ ($\mathbb{F}_{q^2} \to \mathbb{F}_q$) Conjugate `(2,2)`-Gluing + Weil Descent (`ICM-37`, `ICM-38`)

Matched-$|\mathcal{B}|$ scalar-blind Pure-IC comparison on $E/\mathbb{F}_{q^2}$ ($j(E) \notin \mathbb{F}_q, j(E) \neq 0, 1728$) across $q \in [31..251]$ (`r0` table below; across `r0..r2` at $q = 251$, speedup is **`216.3x–275.0x` trials**, **`16.08x–20.26x` `FPM`**, and **`21.83x–27.49x` exploratory CPU wall time**, lowering empirical trial slope vs $\log n$ from `0.860–1.117` to **`0.453–0.538`** `[pcc:unverified]`): [pcc:unverified]

| $q$ | $q^2$ | $n = \#E(\mathbb{F}_{q^2})$ | $|\mathcal{B}|$ | Native $S_3(\mathbb{F}_{q^2})$ Trials (`r0`) | Conjugate-Glued $\operatorname{Jac}(C/\mathbb{F}_q)$ Trials (`r0`) | Trial Speedup (`r0`) | `FPM` Speedup (`r0`) | Exploratory Wall Speedup (`r0`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `31` | `961` | `907` | `12` | `1,613` | `40` | **`40.3x`** | **`3.42x`** | **`2.25x`** |
| `47` | `2,209` | `2,243` | `20` | `2,285` | `72` | **`31.7x`** | **`2.72x`** | **`1.42x`** |
| `71` | `5,041` | `4,943` | `30` | `5,501` | `87` | **`63.2x`** | **`5.18x`** | **`4.29x`** |
| `103` | `10,609` | `10,631` | `44` | `7,160` | `124` | **`57.7x`** | **`4.74x`** | **`3.63x`** |
| `151` | `22,801` | `22,619` | `64` | `17,359` | `181` | **`95.9x`** | **`7.57x`** | **`10.27x`** |
| `199` | `39,601` | `39,727` | `85` | `33,951` | `250` | **`135.8x`** | **`10.49x`** | **`11.88x`** |
| `251` | `63,001` | `63,179` | `108` | `60,750` | `278` | **`218.5x`** | **`16.21x`** | **`21.83x`** |

### 4.5 Cubic Extension $m = 3$ ($\mathbb{F}_{q^3} \to \mathbb{F}_q$) Galois-Twisted Ciani Genus-3 Plane-Quartic Descent (`ICM-37`, `ICM-38`)

Setting $X_k = U + \theta^{q^{k-1}} V + (\theta^{q^{k-1}})^2 W$ produces an $\mathbb{F}_q$-rational smooth plane quartic $C_{\text{Ciani}} : \sum \alpha_k X_k^4 + \sum \beta_k X_i^2 X_j^2 = 0$ with $\operatorname{Jac}(C_{\text{Ciani}}/\mathbb{F}_q) \sim_{(2,2,2)} \operatorname{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ (`thm21`–`thm25`). Combining Diem secant-line sieving (`deg = 4 - 2 = 2`) with root-free degree-6 Galois-trace cubic target smoothing (`6 + 6 = 12` Bezout disjointness) crosses strictly below matched 2-core $S_3$ total `FPM` by $q = 29$ across all three replicates (`q = 23` in `r0`), reaching **`15.3x–19.9x` fewer trials**, **`1.78x–2.30x` fewer counted `FPM`**, and **`2.13x–3.03x` faster exploratory CPU wall time** at $q = 43$ with flat empirical trial slope **`-0.058..0.082`** vs `0.754..0.973` for $S_3$ (`[pcc:unverified]`): [pcc:unverified]

| $q$ | $q^3$ | $n = \frac{1}{4}\#E(\mathbb{F}_{q^3})$ | $|\mathcal{B}|$ | Native $S_3(\mathbb{F}_{q^3})$ Trials (`r0`) | Ciani Genus-3 $\mathbb{F}_q$ Trials (Lines + Cubics, `r0`) | Trial Speedup (`r0`) | `FPM` Speedup (`r0`) | Exploratory Wall Speedup (`r0`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `17` | `4,913` | `1,229` | `15` | `1,120` | `750` (`105 + 645`) | **`1.5x`** | `0.31x` | `0.20x` |
| `19` | `6,859` | `1,747` | `17` | `1,325` | `1,444` (`136 + 1,308`) | `0.9x` | `0.18x` | `0.12x` |
| `23` | `12,167` | `3,011` | `23` | `3,736` | `618` (`253 + 365`) | **`6.0x`** | **`1.06x`** | `0.80x` |
| `29` | `24,389` | `6,121` | `30` | `5,605` | `477` (`435 + 42`) | **`11.8x`** | **`1.82x`** | **`1.52x`** |
| `37` | `50,653` | `12,613` | `38` | `10,879` | `723` (`703 + 20`) | **`15.0x`** | **`2.21x`** | **`1.89x`** |
| `43` | `79,507` | `19,853` | `44` | `15,504` | `963` (`946 + 17`) | **`16.1x`** | **`1.87x`** | **`2.13x`** |

---

## 5. Validated `ICM` Protocol Cards (`42/42` `protocolctl.py validate-run` Records)

All `14` cover/gluing/cost cards in `research/igusa_cm_ecdlp_experiments_20261208/protocols.json` (`ICM-22`, `ICM-23`, `ICM-24`, `ICM-25`, `ICM-26`, `ICM-27`, `ICM-28`, `ICM-29`, `ICM-30`, `ICM-32`, `ICM-33`, `ICM-34`, `ICM-37`, `ICM-38`) were prepared and populated across all three independent replicates (`r0`, `r1`, `r2` -> `3 x 14 = 42` run records), passing `protocolctl.py validate-run` (`42/42` `VALID RUN RECORD`, `[pcc:unverified]`). [pcc:unverified]

---

## 6. Reproducible Verification Commands

```bash
# 1. Build and kernel-audit the 4-module Lean 4.36.0 package
/Users/adamburan/.elan/bin/lake -d research/gluing_conservation_pure_ic_20261210/lean build
/Users/adamburan/.elan/bin/lake -d research/gluing_conservation_pure_ic_20261210/lean env leanchecker --fresh GluingConservationPureIC
/Users/adamburan/.elan/bin/lake -d research/gluing_conservation_pure_ic_20261210/lean env lean --run tools/lean/AuditAxioms.lean --trusted tools/lean/trusted-native.txt GluingConservationPureIC GluingConservationPureIC.CliffordRiemannRochAndFreyKani GluingConservationPureIC.UniversalSelfGluingAndMobius GluingConservationPureIC.NistPrimeCurvesGluingCertificates GluingConservationPureIC.CubicExtensionCianiAndHigherCovers

# 2. Run Pure-Rust release unit tests and 3-replicate 14-card ICM runner
/Volumes/SSD990-2/indexsmash-toolchain-offload-20261117/stable-aarch64-apple-darwin/bin/cargo test --release --manifest-path crates/gluing-pure-ic/Cargo.toml --target-dir /Volumes/SSD990-2/cargo-target-gluing-pure-ic
for rep in r0 r1 r2; do
  /opt/homebrew/bin/python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py prepare-all --replicate "$rep" --out "/Volumes/SSD990-2/cargo-target-gluing-pure-ic/icm-gluing-multi/$rep"
done
/Volumes/SSD990-2/cargo-target-gluing-pure-ic/release/gluing-pure-ic-runner --json-out research/gluing_conservation_pure_ic_20261210/results.json --populate-icm-multi /Volumes/SSD990-2/cargo-target-gluing-pure-ic/icm-gluing-multi

# 3. Validate all 3 x 14 = 42 completed ICM run records
for rep in r0 r1 r2; do
  for id in ICM-22 ICM-23 ICM-24 ICM-25 ICM-26 ICM-27 ICM-28 ICM-29 ICM-30 ICM-32 ICM-33 ICM-34 ICM-37 ICM-38; do
    /opt/homebrew/bin/python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py validate-run "/Volumes/SSD990-2/cargo-target-gluing-pure-ic/icm-gluing-multi/${rep}/${id}/run.json"
  done
done
```
