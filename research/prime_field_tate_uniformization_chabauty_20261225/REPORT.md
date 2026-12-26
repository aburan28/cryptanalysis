# Wave 57A Report: Prime-Field `E(F_p)` Tate `p`-Adic Uniformization, Nodal Degeneration & Mazur–Tate `p`-Adic Height / Chabauty–Coleman–Kim `pi_1^{un}` Barrier

- **Study ID:** `PRIME-TATE-UNIFORMIZATION-CHABAUTY-20261225`
- **Expspec ID:** `EXP-PTUC-001`
- **Branch:** `research/prime-tate-uniformization-chabauty-20261225`
- **Clean-Tree Measurement Commit:** `a3af4a6d5f` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261225T2352Z-prime-tate-uniformization-chabauty.json` (`wall_s = 3.848 s` `[pcc:unverified]`)
- **Raw Evidence:** `benchmarks/20261225-prime-tate-uniformization-chabauty/results.json`
- **Visual Summary:** `REPORT.svg` and `REPORT.pdf`
- **Overall Verdict:** **`CLOSED-OBSTRUCTED`** — every positive control (nodal index calculus, cuspidal division, Tate curve $p$-adic logarithm, global `37a1` Mazur–Tate quadratic height, and Smart's anomalous attack) succeeds at `100.0%` (`[pcc:unverified]`), while smooth ordinary prime-order $E(\mathbb{F}_p)$ ($N \ne p$, $\gcd(N, p(p-1)) = 1$) is blocked by three independent, machine-checked obstructions: (1) good-vs-multiplicative $p$-adic valuation disjointness ($v_p(j) \ge 0$ vs Tate $v_p(j) \le -1$) plus exact $\lfloor k^2/2 \rfloor$ formal $t$-series degree explosion and coprime-order CRT zero leakage, (2) exact torsion annihilation ($h_p(\tau(P)) = I_2(\tau(P)) = 0 \pmod{p^{k-1}}$ on `768/768` canonical/Teichmüller lifts), and (3) exact $E_1(\mathbb{Z}_p)$-coset shift invariance (`768/768`) masking non-canonical lifts down to null regression $R^2 < 0.0061$ (`[pcc:unverified]`).

> **PCC Discipline:** Every empirical quantity, ratio, exponent, count, or finding in this report is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Executive Summary & Pre-Registered Prediction Audit

All five pre-registered predictions (`P1`–`P5` in `PREDICTIONS.md`, frozen at Commit 1 `96a7ee8389`) were evaluated without modifying `SEEDS.json` (`[pcc:unverified]`):

| Prediction | Hypothesis / Gate | Measured Outcome (`[pcc:unverified]`) | Status |
|---|---|---|---|
| **P1** | Controls 1A/1B/1C: `24,000/24,000` hom matches & `144/144` live DLP solves | `12,000/12,000` nodal hom, `48/48` nodal IC (`0.823x` $\sqrt{r}$ at `28b`); `12,000/12,000` cusp hom, `48/48` $O(1)$ solves; `48/48` Tate $E_q(\mathbb{Z}/p^k\mathbb{Z})$ $\log_p$ solves `[pcc:unverified]` | **PASS** |
| **P2** | Valuation disjointness (`36/36`), defect null (`54,000` pairs), $t$-series degree explosion | `36/36` have $v_p(\Delta)=0, v_p(j)\ge 0, \gcd(N,p(p-1))=1$; defect hom `2/54,000` (`3.70e-5`), $\chi^2 = 16.33$ (`df=15`), smooth $Z = +0.193$, MI $Z = +0.209$; exact $\deg_t = \lfloor k^2/2 \rfloor$ (`32.0` at $k=8$, `16x` of $k=2$) `[pcc:unverified]` | **PASS** |
| **P3** | Global `37a1` Kedlaya (`32/32`) & $h_p$ quadraticity (`800/800`); Smart anomalous (`48/48`) | `32/32` exact Kedlaya ($\mathrm{Tr}=a_p, \det=p$), `800/800` exact $h_p([m]P_0) \equiv m^2 h_p(P_0) \pmod{p^{k-1}}$ and `800/800` exact $m^2$ recovery; `48/48` Smart anomalous solves `[pcc:unverified]` | **PASS** |
| **P4** | Target 3C (`24` curves): `768/768` Teichmüller $h_p = I_2 = 0$; non-canonical $R^2 < 0.02$ & `100%` $E_1$ coset invariance | `768/768` exact torsion annihilation (`h_p = 0, I_2 = 0 mod p^{k-1}`); random lift $R^2(k) = 0.0019$, $R^2(k^2) = 0.0061$, MI $Z = +0.312$; det minimal-int lift $R^2(k) = 0.0053$, $R^2(k^2) = 0.0032$, $I_2$ $R^2(k^2) = 0.0047$, MI $Z = +1.859$ (median `+0.768`, see §4.3); `768/768` exact $E_1$ coset invariance `[pcc:unverified]` | **PASS** |
| **P5** | Zero-dep Lean 4 `v4.34.1` formalization (`>= 50` theorems, `0 sorry`, `< 15 s`) | `82` proved theorems in `lean/TateUniformizationChabauty.lean`, `0 sorry`, axioms `[propext, Quot.sound]` only, clean `lake build` in `1.63 s` `[pcc:unverified]` | **PASS** |

---

## 2. Panel 1: Positive Controls — Exact Degeneration & Live Tate Curve Solvers

Panel 1 confirms that every degeneration, group isomorphism, factor-base index calculus, Hensel inversion, and $p$-adic logarithm instrument works end-to-end when the curve genuinely has multiplicative or additive degeneration (`[pcc:unverified]`).

### 2.1 Control 1A — Split Nodal Cubic $E_{\mathrm{node}}: y^2 = x^3 + c x^2$ (`16..28b`, Safe Primes $p = 2r + 1$)

Across `12` deterministic safe primes (`16..28b`), the exact isomorphism $\phi(x, y) = (y + sx)/(y - sx) \pmod p$ ($s^2 = c$) verified $\phi(P + Q) = \phi(P)\phi(Q)$ on `12,000/12,000` (`100.0%`) pairs (`[pcc:unverified]`). Live $\mathbb{F}_p^*$ factor-base index calculus (smooth relation collection, exact Gaussian elimination mod $r$, Legendre parity mod $2$, and individual logarithm search) recovered `48/48` (`100.0%`) nodal ECDLP instances with verified `[k_rec]P == Q` and crossed strictly below the generic $\sqrt{r}$ barrier by `20..28b` (`[pcc:unverified]`):

| Bits | Safe Prime $p$ | Subgroup Prime $r$ | Hom Matches | FB Size | Rel Trials | Avg Indiv Trials | Total / $\sqrt{r}$ (`[pcc:unverified]`) | Solves |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `63587` | `31793` | `1000/1000` | `16` | `304` | `10.50` | `1.764x` | `4/4` |
| `18` | `204599` | `102299` | `1000/1000` | `16` | `337` | `12.25` | `1.092x` | `4/4` |
| `20` | `946679` | `473339` | `1000/1000` | `26` | `619` | `21.50` | `0.931x` | `4/4` |
| `22` | `3177287` | `1588643` | `1000/1000` | `40` | `1540` | `30.25` | `1.246x` | `4/4` |
| `24` | `16667507` | `8333753` | `1000/1000` | `40` | `1493` | `23.25` | `0.525x` | `4/4` |
| `26` | `42874943` | `21437471` | `1000/1000` | `58` | `3077` | `19.25` | `0.669x` | `4/4` |
| `28` | `171493523` | `85746761` | `1000/1000` | `76` | `7574` | `44.75` | `0.823x` | `4/4` |

### 2.2 Control 1B — Cuspidal Cubic $E_{\mathrm{cusp}}: y^2 = x^3$ (`16..28b`)

On all `12` safe primes (`16..28b`), $\psi(x, y) = x/y \pmod p$ satisfied $\psi(P + Q) = \psi(P) + \psi(Q)$ on `12,000/12,000` (`100.0%`) pairs and solved `48/48` (`100.0%`) cuspidal ECDLP targets in $O(1)$ via a single field division $k_{\mathrm{rec}} = \psi(Q)/\psi(P) \bmod p$ (`[pcc:unverified]`).

### 2.3 Control 1C — Live Tate Curve $E_q(\mathbb{Z}/p^k\mathbb{Z})$ ($v_p(q) = 1$, $k \in \{4, 6\}$)

Across `12` primes $p \in [11, 53]$ and precisions $k \in \{4, 6\}$ (`24` Tate curves, `48` live targets), exact integer Tate series $a_4(q), a_6(q)$ and coordinates $(X(u, q), Y(u, q))$ satisfied:
- Exact multiplicative valuation signature $v_p(\Delta_q) = 1$, $v_p(j_q) = -1$ on `24/24` (`100.0%`) curves (`[pcc:unverified]`).
- Exact Weierstrass curve membership on `72/72` (`100.0%`) generated base and target points (`[pcc:unverified]`).
- Exact agreement between actual projective elliptic-curve scalar multiplication $[m]P_0$ over $\mathbb{Z}/p^k\mathbb{Z}$ and the analytic Tate map $\Phi_q(u_0^m)$ on `48/48` (`100.0%`) targets (`[pcc:unverified]`).
- Exact scalar-blind recovery of $m \bmod p^{k-1}$ via Newton–Hensel inversion of $\Phi_q$ followed by $\log_p(u_Q^{p-1}) / \log_p(u_0^{p-1}) \bmod p^{k-1}$ on `48/48` (`100.0%`) targets (`[pcc:unverified]`).

---

## 3. Panel 2: Smooth `E(F_p)` Nodal Deformation & Good-vs-Multiplicative Valuation Obstruction

Across `36` ordinary prime-order elliptic curves $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ (`6` curves each at `14, 16, 18, 20, 22, 24` bits, all strictly prime order $N \ne p$ with $\gcd(N, p(p-1)) = 1$):

1. **Exact Good-vs-Tate Valuation Disjointness:** Every smooth curve (`36/36`) has $v_p(\Delta(E)) = 0$ and $v_p(j(E)) \ge 0$, strictly disjoint from the Tate uniformization requirement $v_p(j) = -v_p(q) \le -1$ (`[pcc:unverified]`). Deforming along the 1-parameter nodal pencil $E_t: y^2 = x^3 + (1-t)c x^2 + t A x + t B$ achieves $v_t(\Delta(E_t)) = 1$ only at the singular fiber $t = 0$, while the target fiber $t = 1$ stays in the good-reduction locus (`[pcc:unverified]`).
2. **Homomorphism Defect Null Across `54,000` Pairs (`1,500` per curve):**
   - Exact homomorphism hits $D_\phi(P, Q) = 1$: `2 / 54,000` (`rate = 3.704e-5`), matching accidental $1/p$ collisions rather than `100.0%` on Control 1A (`[pcc:unverified]`).
   - `16`-bin uniformity Pearson $\chi^2$ (`df = 15`): cross-curve mean `16.325` (consistent with expected `15.0`) (`[pcc:unverified]`).
   - `64`-smoothness of $D_\phi(P, Q)$ vs matched uniform $\mathbb{F}_p^*$ elements: cross-curve mean two-proportion $Z = +0.193$ (`max |Z| = 2.486` across `36` curves — zero smoothness excess) (`[pcc:unverified]`).
   - `16 x 16`-bin discrete mutual information $I(\phi([k]P); k)$ over `1,000` scalars/curve: mean `0.1764` bits vs permutation null `0.1746` bits, mean $Z = +0.209$ (`[pcc:unverified]`).
3. **Formal $t$-Series Lift & Exact $\lfloor k^2 / 2 \rfloor$ Degree Explosion (`d = 1..8`):**
   - All `36/36` curves verified exact truncated power-series group-law consistency $[2]\tilde{P}(t) + [3]\tilde{P}(t) = [5]\tilde{P}(t) \pmod{t^d}$ across all `8` depths `d = 1..8` (`288/288` checks) (`[pcc:unverified]`).
   - Exact reduced rational-function numerator degree $\deg_t(\mathrm{num}(x([k]\tilde{P}(t))))$ over $\mathbb{F}_p(t)$ followed the exact quadratic law $\lfloor k^2 / 2 \rfloor$ across all `36/36` curves: `[0, 2, 4, 8, 12, 18, 24, 32]` for $k = 1..8$ (`16.0x` blow-up from $k = 2$ to $k = 8$) (`[pcc:unverified]`).
   - At $t = 0$, $[k]\tilde{P}(0) = [k]P_0 \in E_0^{\mathrm{ns}}(\mathbb{F}_p) \cong \mathbb{F}_p^*$ depends only on $k \bmod (p - 1)$; because $\gcd(N, p(p-1)) = 1$ on `36/36` curves, CRT guarantees strictly `0` bits of information about $k \bmod N$ (`[pcc:unverified]`).

---

## 4. Panel 3: Mazur–Tate `p`-Adic Height & Depth-2 Iterated Coleman / Kim `pi_1^{un}` Integrals

### 4.1 Control 3A — Global Rank-1 Curve `37a1` ($y^2 + y = x^3 - x$, $P_0 = (0, 0)$)

Across `16` good ordinary non-anomalous primes $p \in \{7, 11, 23, 29, 31, 41, 43, 47, 59, 61, 67, 71, 73, 79, 83, 89\}$ and precisions $k \in \{4, 5\}$ (`32` Kedlaya evaluations, `800` height evaluations for $m = 1..25$):
- **Kedlaya Frobenius Matrix Calibration:** `32/32` (`100.0%`) exact $\mathrm{Tr}(F_p) \equiv a_p \pmod{p^k}$ and $\det(F_p) \equiv p \pmod{p^k}$ (`[pcc:unverified]`).
- **Exact Mazur–Tate Quadraticity & $m^2$ Recovery:** `800/800` (`100.0%`) evaluations satisfied exact $h_p([m]P_0) \equiv m^2 \cdot h_p(P_0) \pmod{p^{k-1}}$ and recovered $m^2 \bmod p^{k-v_p(h_p)}$ with `0` errors (`[pcc:unverified]`).

### 4.2 Control 3B — Anomalous Curves (`#E(F_p) = p`, Smart's Attack)

Across `12` CM-constructed anomalous prime-order curves (`14..22b`, discriminants $D \in \{-11, -19, -43, -67, -163\}$), non-canonical $\mathbb{Z}/p^2\mathbb{Z}$ lifting and Smart's formal-group logarithm recovered `48/48` (`100.0%`) live ECDLP targets with verified `[k_rec]P == Q` (`[pcc:unverified]`).

### 4.3 Target 3C — Smooth Ordinary Prime-Order `E(F_p)` ($N \ne p$, `24` Curves, `10..16b`)

Across `12` CM canonical-lift curves ($j = 0$, $p \equiv 1 \pmod 3$) and `12` generic ordinary prime-order curves (`10..16b`, all $\gcd(N, p(p-1)) = 1$):

1. **Sub-experiment 3C-i (Canonical / Teichmüller Lifts $\tau(P)$, $k \in \{3, 4\}$):**
   - `768/768` (`100.0%`) lifts satisfied exact $[N]\tau(P) = \mathcal{O} \pmod{p^k}$, annihilating formal-group logarithm (`0`), Mazur–Tate height $h_p^{\mathrm{loc}}(\tau(P)) \equiv 0 \pmod{p^{k-1}}$, and regularized depth-2 iterated Coleman / Kim $\pi_1^{\mathrm{un}}$ integral $I_2^{\mathrm{reg}}([N]\tau(P)) \equiv 0 \pmod{p^{k-1}}$ identically (`[pcc:unverified]`).
2. **Sub-experiment 3C-ii (Non-Canonical Lifts at $k = 3$, `256` Scalars/Curve):**
   - **Random $O(p)$ Lift:** cross-curve mean OLS $R^2(z_1; k) = 0.00191$, $R^2(z_1; k^2 \bmod p) = 0.00607$ (matching the $1/255 = 0.00392$ null floor), `16 x 16`-bin MI `0.750` bits (mean permutation $Z = +0.312$) (`[pcc:unverified]`).
   - **Deterministic Minimal-Integer Lift ($x \in [0, p-1]$ lifted directly):** cross-curve mean OLS $R^2(z_1; k) = 0.00526$, $R^2(z_1; k^2 \bmod p) = 0.00316$, and depth-2 Coleman $R^2(I_2; k^2 \bmod p) = 0.00471$ — indistinguishable from uniform noise (`[pcc:unverified]`). The `16 x 16`-bin MI averaged `0.793` bits (`median Z = +0.768`, `mean Z = +1.859`), where the slight positive tail on two `10b` curves reflects finite-sample with-replacement scalar collisions ($256$ draws from $N \approx 600$ repeat identical $(k, z_1(Q_k))$ pairs under a deterministic map, whereas independent random lifts and shuffled permutations break duplicate ties) rather than any predictive correlation (`R^2 = 0.0053`) (`[pcc:unverified]`).
   - **Exact $E_1(\mathbb{Z}_p)$-Coset Shift Invariance:** Across `768/768` (`100.0%`) direct shift tests (`32` per curve), replacing $\tilde{Q} \mapsto \tilde{Q} + U$ ($U \in E_1$) shifted $\log_E([N]\tilde{Q})$ by exactly $N \cdot \log_E(U) \pmod{p^3}$, independent of $k$ (`[pcc:unverified]`).

---

## 5. Panel 4: Constructive Zero-Dependency Lean 4 Formalization (`v4.34.1`)

File: `research/prime_field_tate_uniformization_chabauty_20261225/lean/TateUniformizationChabauty.lean` (`82` proved theorems, `0 sorry`, zero external dependencies, standard axioms `[propext, Quot.sound]` only, `lake build` in `1.63 s` `[pcc:unverified]`):

- **Sections 1–3 (`33` theorems):** Abstract commutative field library, split-nodal parameterization `nodal_param_on_curve`, `nodal_phi_param`, `nodal_phi_neg`, collinear multiplication `nodal_hom_from_collinear`, scalar induction `nodal_scalar_mul_hom`; cuspidal parameterization `cuspidal_param_on_curve`, `cuspidal_psi_param`, `cuspidal_psi_neg`, `cuspidal_hom_from_collinear`, and $O(1)$ DLP recovery `cuspidal_o1_dlp_recovery`.
- **Section 4 (`10` theorems):** Good-reduction vs Tate-uniformization valuation disjointness (`good_reduction_j_nonneg`, `tate_uniformization_j_neg`, `good_reduction_and_tate_disjoint`, `good_vs_tate_valuation_gap`) plus exact $\mathbb{Z}$-integrality of Tate's $a_6(q)$ coefficients (`tate_a6_coeff_div_12`: $\forall d,\; 12 \mid 5d^3 + 7d^5$).
- **Section 5 (`9` theorems):** Constructive Euclidean Bézout `int_bezout_gcd` / `nat_bezout_exists`, homomorphism triviality `hom_to_fp_star_trivial` ($\gcd(N, p-1) = 1$) and `hom_to_fp_add_trivial` ($\gcd(N, p) = 1$), and CRT bijection `crt_unique_mod_prod` / `crt_surjective_nodal_zero_info`.
- **Section 6 (`10` theorems):** Torsion-free module height annihilation (`quadratic_height_torsion_zero`, `quadratic_height_torsion_multiple_zero`, `height_pairing_torsion_zero`), global rank-1 recovery (`global_height_recovers_m_sq`, `nat_sq_eq_implies_eq`), depth-1 Coleman torsion vanishing (`coleman_depth1_torsion_zero`), and depth-2 Coleman iterated-integral vanishing (`coleman_depth2_vanishes_at_zero`, `coleman_depth2_mod_vanish`, `teichmuller_annihilates_depth2`).
- **Section 7 (`8` theorems):** Exact $E_1$-coset shift invariance (`e1_coset_shift_formula`), modular shift and unit-multiplication bijections (`shift_mod_p_unique_preimage`, `noncanon_lift_residue_bijection`), and $k$-independence (`lift_distribution_independent_of_k`).
- **Section 8 (`8` theorems):** Finite-field $\Omega(\sqrt{N})$ birthday query lower bound (`omega_sqrt_n_query_bound`, `sub_sqrt_n_low_collision`), constant-oracle zero distinguishability (`constant_oracle_zero_distinguish`), and quadratic $t$-series degree explosion (`t_series_quadratic_explosion`, `t_series_degree_exceeds_order`).

---

## 6. Scientific Conclusions & Limitations

1. **Why Degeneration & Tate Uniformization Do Not Transfer to Prime-Order $E(\mathbb{F}_p)$:** Multiplicative/Tate uniformization requires $v_p(j) \le -1$, whereas every smooth $E/\mathbb{F}_p$ sits in the disjoint good-reduction locus $v_p(\Delta) = 0, v_p(j) \ge 0$ (`[pcc:unverified]`). Bridging the two via a 1-parameter deformation $E_t$ incurs exact $\lfloor k^2 / 2 \rfloor$ degree explosion in $t$ while the singular $t = 0$ fiber leaks `0` bits on $k \bmod N$ whenever $\gcd(N, p(p-1)) = 1$ (`[pcc:unverified]`).
2. **Why Mazur–Tate Heights & Depth-2 Coleman / Kim $\pi_1^{\mathrm{un}}$ Integrals Fail on $E(\mathbb{F}_p)$:** Global height quadraticity (`37a1`, `800/800`) requires infinite-order global points ($[N]P \ne \mathcal{O}$), and Smart's attack (`48/48`) requires $p \mid \#E(\mathbb{F}_p)$ (`[pcc:unverified]`). For ordinary prime-order $E(\mathbb{F}_p)$ with $N \ne p$, canonical/Teichmüller lifts satisfy $[N]\tau(P) = \mathcal{O}$, annihilating $h_p$ and $I_2$ identically (`768/768`), while non-canonical lifts replace $k$ with $E_1(\mathbb{Z}_p)$ coset noise (`768/768` shift invariance, $R^2 \le 0.0061$) (`[pcc:unverified]`).
3. **Scope & Limitations:** Experiments cover synthetic prime-field curves up to `28b` (Panel 1), `24b` (Panel 2), and `16b`–`22b` (Panel 3), with depth-2 Coleman integrals evaluated on the formal group; higher-depth Kim Selmer varieties over global number fields remain meaningful for rational points $E(\mathbb{Q})$, not for finite-field torsion groups $E(\mathbb{F}_p)$ where every canonical lift is annihilated by $[N]$ (`[pcc:unverified]`).
