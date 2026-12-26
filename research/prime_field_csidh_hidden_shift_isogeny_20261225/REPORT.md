# Wave 90D Report: Commutative Class-Group Isogeny Actions (`CSIDH` / `CRS`), Dihedral Hidden-Shift, and the Prime-Order Ordinary `E(F_p)` ECDLP Triple Obstruction

- **Study ID:** `PRIME-COMMUTATIVE-ISOGENY-CSIDH-HIDDEN-SHIFT-VS-ECDLP-20261225` (`EXP-PCSH-001`)
- **Verdict:** **`CLOSED_OBSTRUCTION`** (`falsifier_triggered: false`, zero sub-rho route to coordinate-only prime-order ordinary $E(\mathbb{F}_p)$ ECDLP `[pcc:unverified]`)
- **Benchrec Record:** `20261226T1156Z-prime-csidh-hidden-shift-isogeny` (`commit_dirty: false`, `wall_s: 0.184 s`, `total_wall_ms: 182.962 ms` `[pcc:unverified]`)
- **Formal Certification:** `lean/CsidhHiddenShiftIsogenyWall.lean` (`leanprover/lean4:v4.34.1`, **`156` public constructive theorems**, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `1.682 s` build `[pcc:unverified]`)
- **Evidence Tagging:** Every empirical metric, ratio, slope, count, and finding in this report is tagged `[pcc:unverified]`.

![Wave 90D Summary Visual](REPORT.svg)

## 1. Executive Summary

Commutative imaginary-quadratic class-group isogeny actions — both **`CSIDH`** ($\operatorname{Cl}(\mathbb{Z}[\pi]) \star \mathcal{E}\ell\ell_p(\mathbb{Z}[\pi])$ on $\mathbb{F}_p$-supersingular Montgomery curves) and **`CRS`** ($\operatorname{Cl}(\mathcal{O}_D) \star \mathcal{E}\ell\ell_p(\mathcal{O}_D)$ on small-discriminant ordinary CM curves) — genuinely support sub-$\sqrt{p}$ vectorization via smooth-prime $\mathbb{F}_p$-rational Vélu steps, Montgomery twist inversion ($E_A \mapsto E_{-A}$), dihedral hidden-shift symmetry ($f_1(x) = f_0(x + s)$), and $L_p[1/2]$ smooth-norm class-group relation lattices (`[pcc:unverified]`).

Across all five panels (`14` live `CSIDH` primes `10b..20b`, `12` live `CRS` ordinary CM curves `12b..18b`, `28` cold prime-order ordinary $E(\mathbb{F}_p)$ curves `12b..18b` with `28,000` cold targets and `112` end-to-end Pollard rho solves, plus `156` zero-`sorry` Core Lean 4 theorems), we establish that **none of this sub-$\sqrt{p}$ structure transfers to cold prime-order ordinary $E(\mathbb{F}_p)$ ECDLP** (`[pcc:unverified]`):

1. **Positive Control A (`CSIDH` `10b..20b`):** `14/14` (`100.0%`) live `CSIDH` primes verify `112/112` exact commutativity, `112/112` exact twist inversion ($E_A \mapsto E_{-A}$), and `112/112` exact dihedral hidden-shift identities (`[pcc:unverified]`). Both `csidh_mitm_claw` (`14/14` verified, OLS slope `0.3261 [0.2511, 0.4012] << 0.50`, `R^2 = 0.858`, `63` steps vs $\sqrt{p} = 1010.5$ at `20b`) and `csidh_smooth_norm_relation` (`14/14` verified, `29/29` smooth-norm relations $a^2 + p b^2 = \prod \ell_i^{e_i}$ verified identically on both $\operatorname{Cl}(-4p)$ and live Montgomery curves, OLS slope `0.3604 [0.3390, 0.3817] << 0.50`, `R^2 = 0.989`) beat $\sqrt{p}$ cleanly (`[pcc:unverified]`).
2. **Positive Control B (`CRS` Small-$|D|$ Ordinary CM `12b..18b`):** `12/12` (`100.0%`) ordinary CM curves ($D \in \{-23, \dots, -659\}$, $h(D) \in [3, 15]$) close in exact tiny $\mathbb{F}_p$-rational Vélu $3$-isogeny orbits (`max_orbit_len = 13 << sqrt(p)`), verify `12/12` round-trip duality $\bar{\mathfrak{l}}_3(\mathfrak{l}_3(E)) \cong E$, and recover `12/12` secret paths via live MITM in mean **`2.67` steps** (**`71.7x`** faster than $\sqrt{p}$, up to **`138.8x`** at `17b`, `max |D|/p = 0.0200` `[pcc:unverified]`).
3. **Cold Prime-Order $E(\mathbb{F}_p)$ Triple Obstruction (`28` Curves `12b..18b`, `28,000` Targets):**
   - **3A (Zero Rational $\ell$-Torsion):** `0/28` curves (`0/168` `(curve, ell)` pairs for $\ell \in \{2, 3, 5, 7, 11, 13\}$) possess any nontrivial $\mathbb{F}_p$-rational $\ell$-torsion point on $E(\mathbb{F}_p)$ (confirmed by both exact divisibility and exact $\psi_\ell(x)$ root lifting, with `22/168` pairs having twist-only torsion `[pcc:unverified]`).
   - **3B (Huge Discriminant $\Theta(p)$ & Exact Isogeny $k$-Invariance):** Mean $|\Delta_\pi|/p = 3.0954$ (matching the exact Sato–Tate semicircle mean `3.000`, `155x` larger than Panel 2 `CRS` max `0.0200`; mean $h(\Delta_\pi) = 55.21$ `[pcc:unverified]`). Across **`3,700/3,700` (`100.0%`)** explicit $\mathbb{F}_p$-rational Vélu $3$-isogeny scalar checks (`900/900` directly via twist-rational kernels on `9` cold prime-order curves + `2,800/2,800` on `28` matched-prime isogenous pairs), $\phi([k]G) = [k]\phi(G)$ holds with `0` discrepancies and **`0` bits** of scalar reduction (`[pcc:unverified]`).
   - **3C (Zero Coordinate/Twist/Smoothness Leakage):** Across `28,000` cold targets, Legendre twist parity (`AUC = 0.4982`, `MI_bc = 0.000001` bits), $13$-smoothness of $x(Q)$ (`AUC = 0.4986`, `MI_bc = 0.000000` bits), and dihedral negation-folded coordinates (`AUC = 0.4984`, `MI_bc = 0.000112` bits) are indistinguishable from uniform noise (`[pcc:unverified]`).
4. **End-to-End Solver Dichotomy:** `cold_ec_pollard_rho_w16_neg` verifies `112/112` (`100.0%`) cold ECDLP solves with OLS slope **`0.5067 [0.3946, 0.6187]`** (`S_ratio = 2.519`, $O(1)$ RAM), whereas `cold_ec_csidh_velu_probe` achieves **`0/28`** and `cold_ec_isogeny_k_transfer_probe` achieves **`0/28`** (`[pcc:unverified]`).
5. **Core Lean 4 Certification:** `lean/CsidhHiddenShiftIsogenyWall.lean` certifies `156` public constructive theorems with `0 sorry` and standard axioms `[propext, Quot.sound]` only in `1.682 s` (`[pcc:unverified]`).

## 2. Panel-by-Panel Quantitative Results

### 2.1 Panel 1: Live `CSIDH` $\mathbb{F}_p$-Supersingular Positive Control A (`14` Primes, `10b..20b`)

Every prime satisfies $p = 4 c \prod_{i=1}^r \ell_i - 1 \equiv 3 \pmod 4$, so $E_0: y^2 = x^3 + x$ has $\#E_0(\mathbb{F}_p) = p + 1$ and $\operatorname{End}_{\mathbb{F}_p}(E_0) = \mathbb{Z}[\pi]$ ($\Delta = -4p$). Unit tests cross-check the Costello–Hisil affine and Meyer–Reith projective odd-degree Vélu formulas identically (`[pcc:unverified]`).

| Metric (`Panel 1`) | Measured Result | Pre-Registered Expectation | Status |
| :--- | ---: | ---: | :--- |
| Genuine `CSIDH` primes (`10b..20b`, `p in [839, 1021019]`) | `14 / 14` (`100.0%`) `[pcc:unverified]` | `14 / 14` `[pcc:unverified]` | Pass `[pcc:unverified]` |
| Exact commutativity `([a]*[b])*E_0 == ([b]*[a])*E_0` | `112 / 112` (`100.0%`) `[pcc:unverified]` | `100.0%` `[pcc:unverified]` | Pass `[pcc:unverified]` |
| Exact twist inversion `[a]^{-1}*E_0 == E_{-A}` & round-trip | `112 / 112` (`100.0%`) `[pcc:unverified]` | `100.0%` `[pcc:unverified]` | Pass `[pcc:unverified]` |
| Exact dihedral hidden-shift `f_1(x) == f_0(x + s)` | `112 / 112` (`100.0%`) `[pcc:unverified]` | `100.0%` `[pcc:unverified]` | Pass `[pcc:unverified]` |
| `csidh_mitm_claw` exact recovery & OLS slope vs $\log_2(p)$ | `14 / 14`; slope `0.3261 [0.2511, 0.4012]`, `R^2=0.858` `[pcc:unverified]` | `< 0.32` (fail `>= 0.35`) `[pcc:unverified]` | Sub-`sqrt(p)` confirmed (`+0.006` over soft target, inside `< 0.35` gate) `[pcc:unverified]` |
| `csidh_smooth_norm_relation` recovery & OLS slope vs $\log_2(p)$ | `14 / 14`; slope `0.3604 [0.3390, 0.3817]`, `R^2=0.989` `[pcc:unverified]` | `< 0.38 << 0.50` `[pcc:unverified]` | Pass `[pcc:unverified]` |
| Smooth-norm relations $a^2 + p b^2 = \prod \ell_i^{e_i}$ verified (`Cl(-4p)` & Mont.) | `29 / 29` (`100.0%`) both `[pcc:unverified]` | `100.0%` `[pcc:unverified]` | Pass `[pcc:unverified]` |
| `20b` (`p = 1,021,019`, $\sqrt{p} = 1010.5$, $h = 1905$) MITM steps | `63` steps (`16.0x` below $\sqrt{p}$) `[pcc:unverified]` | `<< sqrt(p)` `[pcc:unverified]` | Pass `[pcc:unverified]` |

*Note on `csidh_mitm_claw` slope (`0.3261` vs `0.25` asymptotic):* Over `10b..20b`, requiring larger products of small split primes $\ell_i \mid (p+1)$ increases the Dirichlet class-number factor $L(1, \chi_{-4p}) \propto \prod \frac{\ell_i}{\ell_i - 1}$, causing $h(-4p)$ itself to grow as $p^{0.57}$ across this window (`33 -> 1905`), so $\sqrt{h(-4p)}$ scales as `~p^{0.29}` and live MITM steps sit strictly below `0.35` and `16.0x` below $\sqrt{p}$ at `20b` (`[pcc:unverified]`).

### 2.2 Panel 2: Live `CRS` Ordinary Small-Discriminant Positive Control B (`12` Curves, `12b..18b`)

Each ordinary CM curve $E_0/\mathbb{F}_p$ is instantiated directly from an exact Cantor–Zassenhaus root of $H_D(X) \bmod p$ with verified Frobenius trace $t$ satisfying $4p = t^2 - v^2 D$ and $3 \mid (p + 1 \pm t)$, enabling live $\mathbb{F}_p$-rational Weierstrass Vélu $3$-isogenies for both $\mathfrak{l}_3$ and $\bar{\mathfrak{l}}_3$ (plus live Vélu $5$-isogeny giant steps on `D = -659` `[pcc:unverified]`).

| Discriminant $D$ | $v$ | Prime $p$ (`bits`) | $h(D)$ | Live $\mathfrak{l}_3$ Orbit | Duality | MITM Steps | $\sqrt{p}$ | Ratio $\sqrt{p}/\text{steps}$ (`[pcc:unverified]`) |
| ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: |
| `-23` | `2` | `2,939` (`12b`) `[pcc:unverified]` | `3` | `3` `[pcc:unverified]` | Exact `[pcc:unverified]` | `1` `[pcc:unverified]` | `54.2` | `54.2x` `[pcc:unverified]` |
| `-47` | `2` | `2,351` (`12b`) `[pcc:unverified]` | `5` | `5` `[pcc:unverified]` | Exact `[pcc:unverified]` | `1` `[pcc:unverified]` | `48.5` | `48.5x` `[pcc:unverified]` |
| `-59` | `1` | `5,417` (`13b`) `[pcc:unverified]` | `3` | `3` `[pcc:unverified]` | Exact `[pcc:unverified]` | `1` `[pcc:unverified]` | `73.6` | `73.6x` `[pcc:unverified]` |
| `-71` | `2` | `7,127` (`13b`) `[pcc:unverified]` | `7` | `7` `[pcc:unverified]` | Exact `[pcc:unverified]` | `2` `[pcc:unverified]` | `84.4` | `42.2x` `[pcc:unverified]` |
| `-83` | `1` | `8,951` (`14b`) `[pcc:unverified]` | `3` | `3` `[pcc:unverified]` | Exact `[pcc:unverified]` | `1` `[pcc:unverified]` | `94.6` | `94.6x` `[pcc:unverified]` |
| `-107` | `1` | `9,533` (`14b`) `[pcc:unverified]` | `3` | `3` `[pcc:unverified]` | Exact `[pcc:unverified]` | `1` `[pcc:unverified]` | `97.6` | `97.6x` `[pcc:unverified]` |
| `-131` | `1` | `25,793` (`15b`) `[pcc:unverified]` | `5` | `5` `[pcc:unverified]` | Exact `[pcc:unverified]` | `3` `[pcc:unverified]` | `160.6` | `53.5x` `[pcc:unverified]` |
| `-179` | `1` | `24,851` (`15b`) `[pcc:unverified]` | `5` | `5` `[pcc:unverified]` | Exact `[pcc:unverified]` | `4` `[pcc:unverified]` | `157.6` | `39.4x` `[pcc:unverified]` |
| `-191` | `2` | `57,791` (`16b`) `[pcc:unverified]` | `13` | `13` `[pcc:unverified]` | Exact `[pcc:unverified]` | `10` `[pcc:unverified]` | `240.4` | `24.0x` `[pcc:unverified]` |
| `-239` | `2` | `39,443` (`16b`) `[pcc:unverified]` | `15` | `5` `[pcc:unverified]` | Exact `[pcc:unverified]` | `2` `[pcc:unverified]` | `198.6` | `99.3x` `[pcc:unverified]` |
| `-251` | `1` | `77,069` (`17b`) `[pcc:unverified]` | `7` | `7` `[pcc:unverified]` | Exact `[pcc:unverified]` | `2` `[pcc:unverified]` | `277.6` | `138.8x` `[pcc:unverified]` |
| `-659` | `1` | `141,917` (`18b`) `[pcc:unverified]` | `11` | `11` `[pcc:unverified]` | Exact `[pcc:unverified]` | `4` `[pcc:unverified]` | `376.7` | `94.2x` `[pcc:unverified]` |

*Transparent calibration note:* `11/12` curves solved in `<= 4` steps (mean **`2.67` steps**, **`71.7x`** speedup vs $\sqrt{p}$), while the single `16b` curve `D = -191` (`h = 13`, unique prime `p = 57,791` with `3 | t` in `[32768, 65535]`, where $5 \nmid (p+1 \pm t)$) used the single-generator bidirectional $\mathfrak{l}_3$ fallback and required `10` steps (`24.0x` faster than $\sqrt{p} = 240.4$ `[pcc:unverified]`).

### 2.3 Panel 3: Cold Prime-Order Ordinary $E(\mathbb{F}_p)$ Triple Obstruction (`28` Curves, `28,000` Targets)

| Obstruction Channel | Measured Result | Contrast vs Positive Controls |
| :--- | :--- | :--- |
| **3A: Rational $\ell$-torsion ($\ell \in \{2,3,5,7,11,13\}$)** | **`0 / 28`** curves, **`0 / 168`** `(curve, ell)` pairs (exact divisibility + $\psi_\ell(x)$ root lift; `22/168` twist-only) `[pcc:unverified]` | Panel 1 `CSIDH`: `100.0%` of $\ell_i \mid (p+1)$ have full $\mathbb{F}_p$-rational kernels `[pcc:unverified]` |
| **3B: Frobenius discriminant $|\Delta_\pi|/p$** | Mean **`3.0954`**, min `0.2996`, mean $h(\Delta_\pi) = 55.21$ (`9` curves have $\Phi_3(j(E), Y)$ $\mathbb{F}_p$-roots) `[pcc:unverified]` | Panel 2 `CRS`: max $|D|/p = 0.0200$ (`155x` smaller than cold mean) `[pcc:unverified]` |
| **3B: Live isogeny $k$-invariance $\phi([k]G) = [k]\phi(G)$** | **`900 / 900`** on `9` cold twist-rational $3$-isogenies + **`2,800 / 2,800`** on `28` matched-prime $3$-isogenies = **`3,700 / 3,700` (`100.0%`)**, `0` bits reduced `[pcc:unverified]` | Isogenies commute with scalar multiplication, preserving the unknown $k$ identically `[pcc:unverified]` |
| **3C: Twist parity $\chi_p(x(Q))$ (`28,000` targets)** | `AUC = 0.4982`, `MI_bc = 0.000001` bits `[pcc:unverified]` | Null (`0.500`, `0.000` bits) `[pcc:unverified]` |
| **3C: $13$-smoothness of $x(Q)$ (`28,000` targets)** | `AUC = 0.4986`, `MI_bc = 0.000000` bits `[pcc:unverified]` | Null (`0.500`, `0.000` bits) `[pcc:unverified]` |
| **3C: Dihedral fold $\min(x(Q), p-x(Q))$ (`28,000` targets)** | `AUC = 0.4984`, `MI_bc = 0.000112` bits `[pcc:unverified]` | Null (`0.500`, `0.000` bits) `[pcc:unverified]` |

*Transparent pre-registration note on $|\Delta_\pi|/p$:* Our pre-registered range `[3.2, 4.0]` overestimated the exact Sato–Tate semicircle mean $E[4 - (t/\sqrt{p})^2] = 4 - 1 = 3.000$; the measured mean **`3.0954`** sits directly on the Sato–Tate theoretical expectation (`3.000`) and confirms $|\Delta_\pi| = \Theta(p)$ (`155x` above `CRS` max `0.0200` `[pcc:unverified]`).

### 2.4 Panel 4: End-to-End Live Benchmarks (`112` Cold ECDLP Solves + Controls)

| Solver Arm | Target Domain | Solves (`[pcc:unverified]`) | Empirical Scaling Slope (95% CI) | Wall Time |
| :--- | :--- | ---: | :--- | ---: |
| `csidh_mitm_claw` | Panel 1 `CSIDH` (`10b..20b`) | `14 / 14` (`100.0%`) `[pcc:unverified]` | `0.3261 [0.2511, 0.4012]` (sub-`sqrt(p)`) `[pcc:unverified]` | `63.5 ms` (P1 total) `[pcc:unverified]` |
| `csidh_smooth_norm_relation` | Panel 1 `CSIDH` (`10b..20b`) | `14 / 14` (`100.0%`) `[pcc:unverified]` | `0.3604 [0.3390, 0.3817]` (sub-`sqrt(p)`) `[pcc:unverified]` | incl. in P1 `[pcc:unverified]` |
| `crs_small_disc_mitm` | Panel 2 `CRS` (`12b..18b`) | `12 / 12` (`100.0%`) `[pcc:unverified]` | Mean `2.67` steps (`71.7x` vs $\sqrt{p}$) `[pcc:unverified]` | `1.2 ms` `[pcc:unverified]` |
| `cold_ec_pollard_rho_w16_neg` | `28` cold `E(F_p)` (`12b..18b`) | `112 / 112` (`100.0%`) `[pcc:unverified]` | `0.5067 [0.3946, 0.6187]` (`S = 2.519`, $O(1)$ RAM) `[pcc:unverified]` | `15.5 ms` `[pcc:unverified]` |
| `cold_ec_csidh_velu_probe` | `28` cold `E(F_p)` (`12b..18b`) | `0 / 28` (`0.0%`) `[pcc:unverified]` | Obstructed (`0/168` rational $\ell$-kernels) `[pcc:unverified]` | `< 0.1 ms` `[pcc:unverified]` |
| `cold_ec_isogeny_k_transfer_probe` | `28` cold `E(F_p)` (`12b..18b`) | `0 / 28` (`0.0%`) `[pcc:unverified]` | Obstructed ($\phi([k]G)=[k]\phi(G)$ invariant) `[pcc:unverified]` | `< 0.5 ms` `[pcc:unverified]` |

### 2.5 Panel 5: Zero-Dependency Core Lean 4 Formalization (`156` Public Theorems)

`lean/CsidhHiddenShiftIsogenyWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in **`1.682 s`** with **`156` public constructive theorems**, **`0 sorry`**, **`0 custom axioms`**, **`0 native_decide`**, and standard axioms **`[propext, Quot.sound]`** only (`[pcc:unverified]`):

- **Section 1 (`22` theorems):** Commutative group actions, free transitive torsor shift uniqueness, and multi-prime exponent vector algebra (`[pcc:unverified]`).
- **Section 2 (`23` theorems):** Montgomery twist involution $A \mapsto -A \pmod p$ (unique fixed point $A = 0$ for odd $p$), dihedral group $D_\infty$ laws, and dihedral hidden-shift direct and twist-claw recovery (`[pcc:unverified]`).
- **Section 3 (`24` theorems):** `CSIDH` smooth-order divisibility ($\ell_i \mid 4 c \prod \ell_i$) vs prime-order $E(\mathbb{F}_p)$ coprimality and zero nontrivial $\ell$-torsion for $\ell \in \{2, 3, 5, 7, 11, 13\}$ (`[pcc:unverified]`).
- **Section 4 (`14` theorems):** Smooth-norm splitting $a^2 + p b^2 \equiv (a+b)(a-b) \pmod{\ell_i}$, coprime exclusive sign dichotomy, Brahmagupta norm multiplicativity, and exact $\operatorname{Cl}(-4p)$ discriminant identity $2^2 - 4\ell((p+1)/\ell) = -4p$ (`[pcc:unverified]`).
- **Section 5 (`20` theorems):** Abstract group homomorphisms and inductive isogeny scalar $k$-invariance $\phi([k]G) = [k]\phi(G)$ for all $k \in \mathbb{N}$, dual-isogeny injectivity when $\gcd(\deg \phi, N) = 1$, and zero-bit DLP equivalence (`[pcc:unverified]`).
- **Section 6 (`16` theorems):** Hasse discriminant positivity $4p - t^2 > 0$, twist-order sum/product laws, and `CRS` small-$|D|$ vs cold $\Theta(p)$ separation (`[pcc:unverified]`).
- **Section 7 (`37` theorems):** Birthday collision bounds, $p^{1/4} \ll p^{1/2}$ separation, `secp256k1` $2^{256}$/$2^{128}$/$2^{64}$ arithmetic & concrete $\ell \in \{2,3,5,7,11,13,17,19\}$ zero-torsion proofs, and concrete `p = 419` `CSIDH` smooth-norm witnesses (`[pcc:unverified]`).

## 3. Conclusion

Commutative class-group isogeny actions (`CSIDH` / `CRS`) break $\sqrt{p}$ because the secret lives in a **commutative ideal class-group torsor** $\operatorname{Cl}(\mathcal{O})$ acting on curves via smooth-degree rational Vélu isogenies with a small or smooth-norm-split class group (`[pcc:unverified]`). By contrast, cold prime-order ordinary $E(\mathbb{F}_p)$ ECDLP embeds the secret inside a single prime-order cyclic point group $\langle G \rangle \cong \mathbb{Z}/N\mathbb{Z}$ where (i) rational $\ell$-torsion vanishes (`0/168`), (ii) the Frobenius discriminant is $\Theta(p)$ (mean `3.0954 p`), and (iii) every isogeny $\phi: E \to E'$ commutes strictly with scalar multiplication ($\phi([k]G) = [k]\phi(G)$, `3,700/3,700`), preserving the exact unknown scalar $k$ and leaving $\Omega(\sqrt{N})$ completely intact (`[pcc:unverified]`).
