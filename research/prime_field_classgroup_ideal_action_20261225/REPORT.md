# Wave 52A Report: Imaginary Quadratic Ideal Class Group `Cl(O)` Subexponential `L(1/2)` Smoothness vs Prime-Field `E(F_p)` DLP (`PRIME-CLASSGROUP-IDEAL-ACTION-20261225`) `[pcc:unverified]`

- **Study ID:** `PRIME-CLASSGROUP-IDEAL-ACTION-20261225`
- **Expspec ID:** `EXP-PCGIA-001` (`schema: crypto.experiment/v1`, validated via `expspec validate`)
- **Benchrec ID:** `20261225T1915Z-prime-classgroup-ideal-action` (`commit_dirty: false`, `wall_s: 4.979`, exit `0`) `[pcc:unverified]`
- **Raw Artifact:** [`benchmarks/20261225-prime-classgroup-ideal-action/results.json`](../../benchmarks/20261225-prime-classgroup-ideal-action/results.json) (`sha256: 3daaed9b537322a6122d2315dcbc81fe6937667e45afb3da37e388140ef09d20`)
- **Visuals:** [`REPORT.svg`](./REPORT.svg) | [`REPORT.pdf`](./REPORT.pdf)
- **Lean 4 Certification:** [`lean/ClassGroupIdealTransfer.lean`](./lean/ClassGroupIdealTransfer.lean) (`62` theorems, `0 sorry`, standard axioms only, `2.404 s` build) `[pcc:unverified]`
- **Verdict:** **`CLOSED_OBSTRUCTION`** — The positive control confirms live $L_\Delta(1/2)$ subexponential index calculus in $\mathrm{Cl}(\Delta)$ (`slope = 0.1688 [0.0049, 0.3326] < 0.50`, beating matched $\mathrm{Cl}(\Delta)$ Pollard $\rho$ on `5/6` discriminants at `24..28b`), yet all three concrete transfer bridges into prime-order $E(\mathbb{F}_p)$ ECDLP (`B1`, `B2`, `B3`) fail completely with zero secret-scalar leakage and no advantage over matched $W = 16$ cycle-free Pollard $\rho$ `[pcc:unverified]`.

![Wave 52A Summary Figure](./REPORT.svg)

---

## 1. Executive Summary

An ordinary elliptic curve $E/\mathbb{F}_p$ has an imaginary quadratic endomorphism ring $\mathcal{O} = \mathrm{End}(E)$ of negative discriminant $\Delta_\pi = t_E^2 - 4p = v^2 \Delta_K < 0$. Its ideal class group $\mathrm{Cl}(\mathcal{O})$ enjoys two striking properties: (i) genuine subexponential $L_\Delta(1/2)$ index calculus via $B$-smooth Gauss-reduced binary quadratic forms (Hafner–McCurley), and (ii) a free, transitive action on the isogeny graph $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$ via Vélu $\ell$-isogenies. A recurring cryptanalytic question is whether $\mathrm{Cl}(\mathcal{O})$'s subexponential smoothness can be transported to accelerate the prime-order elliptic curve discrete logarithm problem $Q = [k]P$ on $E(\mathbb{F}_p)$ `[pcc:unverified]`.

We executed a strictly pre-registered three-panel study (`SEEDS.json` frozen in Commit 1; zero-dependency `#![forbid(unsafe_code)]` Rust probe; `62`-theorem zero-dependency Lean 4 `v4.34.1` formalization):

| Panel / Bridge | Scope & Integrity | Key Empirical Measurement `[pcc:unverified]` | Outcome |
| :--- | :--- | :--- | :--- |
| **Panel 1 (Positive Control)** | `16` fundamental discriminants (`16..28b`), `512/512` Gauss group-law triples, `194/194` verified relations, `32/32` IC & `32/32` $\rho$ solves | `Cl(Delta)` IC OLS slope `0.1688 [0.0049, 0.3326]` vs Pollard $\rho$ `0.5005 [0.3797, 0.6214]`; IC beats $\rho$ on `5/6` discriminants at `24..28b` (`0.21x–0.64x` at `26..28b`) | **POSITIVE CONTROL CONFIRMED** `[pcc:unverified]` |
| **Panel 2 — B1 (Frobenius Collapse)** | `32` prime-order curves (`12..20b`, `16` maximal $v=1$, `16` volcano $v>1$), `10,240` points, `40,960` $\mathbb{Z}[\pi]$ evaluations | `10,240/10,240` (`100.0%`) $\pi(P)=P$, `40,960/40,960` (`100.0%`) $(a+b\pi)(P)=[a+b\bmod N]P$ (`0` non-scalar deviations), `16/16` $v>1$ generators collapse to scalars | **OBSTRUCTED (`0` free DOF)** `[pcc:unverified]` |
| **Panel 2 — B2 (`Ell_O(F_p)` Walks & Loops)** | `24` prime-order curves (`12..18b`), $\ell \in \{3,5,7,11\}$ Kohel–Vélu isogenies, `1,920` walk steps, `96` dual chains, `24` closed loops | `1,920/1,920` equivariance, `96/96` duals, orbit MI `0.6643` vs null `0.6555` bits (`max|Z|=2.914`), transported 3-pt yield ratio `1.000000`, `24/24` loops (`96/96` `k`-indep, **`0.000000` bits leaked**) | **OBSTRUCTED (`0.000000` bits)** `[pcc:unverified]` |
| **Panel 2 — B3 (Smooth Search vs $\rho$)** | `96` arbitrary targets (`12..18b`, `100%` verified across all 3 arms) + `24/24` planted smooth checks | `pollard_rho_w16` slope `0.4681` (`S=1.853`) beats `smooth_mitm` (`steps` slope `0.6102`, `ops` slope `0.7316`, `90.07x` ops) and `smooth_single_blind` (`probes` slope `0.8959`, `ops` slope `0.9817`, `564.20x` ops) on **`24/24` curves** | **OBSTRUCTED ($\Omega(\sqrt{N})$ / $\Omega(N)$)** `[pcc:unverified]` |
| **Panel 3 (Lean 4 Formalization)** | `lean/ClassGroupIdealTransfer.lean` (`v4.34.1`, zero deps, `2.404 s` build) | `62` proved theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, standard axioms only | **FORMALLY CERTIFIED** `[pcc:unverified]` |

---

## 2. Panel 1 — Positive Control: Live $L_\Delta(1/2)$ Binary Quadratic Form Index Calculus in $\mathrm{Cl}(\Delta)$

Across `16` negative fundamental discriminants $\Delta = -p$ ($p \equiv 3 \pmod 4$, spanning `16..28` bits with prime class numbers $h(\Delta) \in [53, 11161]$ certified by exhaustive reduced-form enumeration `[pcc:unverified]`):

1. **Exact Gauss Arithmetic:** All `512/512` random group-law triples verified exact associativity, commutativity, identity, inverse, discriminant preservation, and reduction invariants (`100.0%` `[pcc:unverified]`).
2. **Live $B$-Smooth Index Calculus:** Using 1-composition incremental Hafner–McCurley random walks over split prime ideals $\ell \le B(\Delta)$ and Gauss reduction ($a \le \sqrt{|\Delta|/3}$), `194/194` collected relations verified exact ideal recomposition $\mathrm{reduce}(\prod \mathfrak{p}_\ell^{s_\ell v_\ell}) == (a, b, c)$, `100%` of factor-base discrete logarithms verified $G^{\log_G(\mathfrak{p}_j)} == \mathfrak{p}_j$, and `32/32` target DLPs $G^k = H$ verified exact recovery `[pcc:unverified]`.
3. **Subexponential Scaling & Crossover vs Matched Pollard $\rho$ `[pcc:unverified]`:**
   - **$\mathrm{Cl}(\Delta)$ Index Calculus total group ops OLS vs $\log_2 h(\Delta)$:** slope **`0.1688`** (`95%` CI `[0.0049, 0.3326]`, $R^2 = 0.259$), with upper `95%` CI strictly `< 0.50` `[pcc:unverified]`.
   - **$\mathrm{Cl}(\Delta)$ Matched $W = 16$ Pollard $\rho$ OLS vs $\log_2 h(\Delta)$:** slope **`0.5005`** (`95%` CI `[0.3797, 0.6214]`, $R^2 = 0.849$), tracking exact $\sqrt{h(\Delta)}$ birthday scaling `[pcc:unverified]`.
   - **Direct Head-to-Head Crossover (`24..28b`):** Index calculus directly outperformed Pollard $\rho$ in total group operations on **`5/6`** discriminants at `24..28b`, achieving `0.21x` at `24b` ($h=6151$), `0.34x` at `26b` ($h=5939$), `0.36x` at `27b` ($h=11161$), and `0.64x` at `28b` ($h=11047$) `[pcc:unverified]`.

| Bits | Discriminant $\Delta$ | $h(\Delta)$ | $B$ | $|\mathcal{F}_B|$ | Rels Verified | Walk Steps | IC Total Ops | $\mathrm{Cl}(\Delta)$ $\rho$ Mean Ops | IC / $\rho$ Ratio `[pcc:unverified]` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `16` | `-34183` | `67` | `23` | `5` | `11/11` | `17` | `17` | `11.0` | `1.55x` |
| `16` | `-39359` | `263` | `23` | `6` | `12/12` | `23` | `23` | `38.5` | `0.60x` |
| `18` | `-201827` | `139` | `33` | `5` | `11/11` | `29` | `30` | `29.5` | `1.02x` |
| `20` | `-868603` | `107` | `45` | `6` | `12/12` | `38` | `43` | `29.0` | `1.48x` |
| `22` | `-3836731` | `419` | `41` | `6` | `12/12` | `45` | `46` | `69.5` | `0.66x` |
| `24` | `-15982559` | `6151` | `38` | `8` | `14/14` | `38` | `45` | `217.5` | **`0.21x`** |
| `25` | `-24199603` | `773` | `41` | `7` | `13/13` | `89` | `93` | `114.0` | **`0.82x`** |
| `26` | `-42739391` | `5939` | `44` | `6` | `12/12` | `58` | `61` | `179.0` | **`0.34x`** |
| `27` | `-119419103` | `11161` | `50` | `10` | `16/16` | `84` | `94` | `259.0` | **`0.36x`** |
| `28` | `-147229559` | `11047` | `52` | `7` | `13/13` | `75` | `79` | `124.0` | **`0.64x`** |

*(Full `16`-discriminant record in `results.json`.)* Why does $\mathrm{Cl}(\Delta)$ succeed so effortlessly? Because **every group element $(a, b, c) \in \mathrm{Cl}(\Delta)$ exposes an explicit, reduced integer norm $a \le \sqrt{|\Delta|/3}$** that can be tested for $B$-smoothness in $O(|\mathcal{F}_B|)$ integer divisions without knowing any discrete logarithm!

---

## 3. Panel 2 — Testing Three Concrete $\mathrm{Cl}(\mathcal{O}) \leftrightarrow E(\mathbb{F}_p)$ Transfer Bridges

### 3.1 Bridge (B1): Frobenius-Ideal Scalar Collapse (`32` Curves, `12..20b`)

Across `32` prime-order ordinary elliptic curves (`12..20b`), stratified evenly into `16` maximal-order curves ($v = 1$, $\Delta_\pi = \Delta_K$) and `16` non-maximal volcano curves ($v > 1$, $\Delta_\pi = v^2 \Delta_K$) `[pcc:unverified]`:
- **Frobenius Fixed-Point Identity:** `10,240/10,240` (`100.0%`) sampled affine points satisfied $\pi(P) = (x(P)^p, y(P)^p) == P$, and `10,240/10,240` satisfied both $\pi^2(P) - [t_E]\pi(P) + [p]P == \mathcal{O}$ and $[1 - t_E + p]P == [N]P == \mathcal{O}$ `[pcc:unverified]`.
- **Complete $\mathbb{Z}[\pi]$ Collapse:** `40,960/40,960` (`100.0%`) evaluations of $a + b\pi \in \mathbb{Z}[\pi]$ collapsed identically to $[a + b \bmod N]P$ with **`0` non-scalar deviations** `[pcc:unverified]`.
- **Non-Maximal Order Denominator Collapse:** On `16/16` (`100.0%`) volcano curves with $v > 1$, every maximal-order generator $\omega = (\pi - r)/d$ ($d \mid v$, $\gcd(d, N) = 1$) collapsed identically to the pure scalar $[(1 - r) d^{-1} \bmod N]$ on $E(\mathbb{F}_p)$ `[pcc:unverified]`.

**Structural Conclusion (B1):** Because $E(\mathbb{F}_p) = \ker(\pi - 1)$ is the $+1$-eigenspace of Frobenius, the entire two-dimensional quadratic order $\mathcal{O} \supseteq \mathbb{Z}[\pi]$ maps onto the one-dimensional cyclic scalar ring $\mathbb{Z}/N\mathbb{Z}$ via $\pi \mapsto 1$. No quadratic-ideal structure introduces any extra non-scalar endomorphism degree of freedom on $E(\mathbb{F}_p)$ `[pcc:unverified]`.

### 3.2 Bridge (B2): $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$ Smooth-Ideal Isogeny Walks & Class-Group Loop Collapse (`24` Curves, `12..18b`)

Across `24` prime-order ordinary curves (`12..18b`) equipped with horizontal Kohel–Vélu $\ell$-isogenies ($\ell \in \{3, 5, 7, 11\}$, kernel polynomials extracted via exact Frobenius-eigenspace division-polynomial GCDs over $\mathbb{F}_p[X]$):

1. **Exact Equivariance & Dual Composition:** Across `96` smooth walks (`4` walks of length `5` per curve, `4` targets per curve), **`1,920/1,920` (`100.0%`)** walk steps satisfied exact equivariance $Q_{\mathfrak{a}} == [k] P_{\mathfrak{a}}$ and homomorphism preservation $\phi_{\mathfrak{a}}(P + Q) == \phi_{\mathfrak{a}}(P) + \phi_{\mathfrak{a}}(Q)$, and **`96/96` (`100.0%`)** full walks verified exact dual-isogeny composition $\hat{\phi}_{\mathfrak{a}}(\phi_{\mathfrak{a}}(P)) == [\mathrm{N}(\mathfrak{a})] P$ and $\hat{\phi}_{\mathfrak{a}}(\phi_{\mathfrak{a}}(Q)) == [\mathrm{N}(\mathfrak{a})] Q$ `[pcc:unverified]`.
2. **Zero Coordinate-Transfer Mutual Information Excess:** Computing binned `8x8` mutual information $I(x(Q_{\mathfrak{a}}); k)$ per walk across `64` distinct scalars and `8` within-walk Fisher–Yates permutation-null replicates yielded mean observed MI `0.664341` bits vs permutation-null mean `0.655539` bits (`max|Z| = 2.9136 < 3.0` across all `24` curves `[pcc:unverified]`). Walking the isogeny graph $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$ creates zero observable coordinate leakage about $k$.
3. **Zero Excess on Transported Factor-Base `3`-Point Relations:** Transporting a canonical size-`24` factor base $\mathcal{F} \mapsto \phi_{\mathfrak{a}}(\mathcal{F})$ produced an exact **`1.000000`** ratio on both homogeneous ($P_i + P_j = P_k$) and target-shifted ($P_i + P_j + P_k = Q_{\mathfrak{a}}$) relation counts across all `24` curves (`0` excess, mathematically forced by $\gcd(\ell, N) = 1$ bijectivity `[pcc:unverified]`).
4. **Class-Group Relation Loop Collapse (`0.000000` Bits Leaked):** Non-backtracking BFS over $\{3, 5, 7, 11\}$-isogenies found a genuine nontrivial closed $\mathrm{Cl}(\mathcal{O})$-relation loop $\phi_{\text{loop}}: E \to E$ on **`24/24` (`100.0%`)** curves (BFS sizes `13..51` vertices, smooth degrees `3^a 5^b 7^c 11^d` up to `44,289,025` `[pcc:unverified]`). Evaluating $\phi_{\text{loop}}$ on $P$ and across all `4` independent targets $Q_r = [k_r]P$ per curve (`96/96` evaluations) verified $\phi_{\text{loop}}(Q_r) == [c_{\text{loop}}] Q_r$ with the **identical $k$-independent scalar** $c_{\text{loop}} \bmod N$ and **`max_loop_bits_leaked = 0.000000` bits** `[pcc:unverified]`.

**Structural Conclusion (B2):** Even when one discovers a rich subexponential supply of smooth $\mathrm{Cl}(\mathcal{O})$-relations $\prod \mathfrak{l}_i^{e_i} = (\alpha)$ closing loops in $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$, every loop endomorphism $\phi_{\text{loop}} \in \mathrm{End}(E)$ commutes with scalar multiplication $[k]$ and acts on $E(\mathbb{F}_p)$ as a single global eigenvalue $c_{\text{loop}} \bmod N$ independent of $k$. Thus $\mathrm{Cl}(\mathcal{O})$-relations encode relations in $\mathrm{End}(E)$, never relations involving the secret scalar $k$ `[pcc:unverified]`.

### 3.3 Bridge (B3): Smooth-Norm Principal-Ideal Search vs Matched $W = 16$ Pollard $\rho$ (`12..18b`)

Across all `24` curves (`12..18b`) × `4` arbitrary scalar-blind targets (`96` instances) plus `24` planted $11$-smooth-$k$ positive checks (`100.0%` verified `[k_rec]P == Q` across every arm `[pcc:unverified]`):

- **Planted $11$-Smooth Positive Check (`24/24` verified):** When $k$ is genuinely $11$-smooth, the smoothness-ordered enumerator hits $k$ in only `1.92%` of $N$ on average (`planted_mean_probe_fraction_of_n = 0.019169` `[pcc:unverified]`), confirming the enumerator genuinely exploits smooth targets when present.
- **Arbitrary Scalar-Blind Targets (`96/96` verified per arm) `[pcc:unverified]`:**

| Solver Arm (`12..18b`, `96/96` verified) | Primary Cost Metric | OLS Log-Log Slope vs $\log_2 N$ (`95%` CI) `[pcc:unverified]` | $R^2$ | Mean Cost vs Matched $\rho$ `[pcc:unverified]` | Curves Beating $\rho$ |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **`pollard_rho_w16` (Baseline)** | Group ops | **`0.4681`** `[0.3463, 0.5899]` (`S = 1.853`) | `0.741` | `1.00x` | — |
| **`smooth_single_blind`** | Raw probes | **`0.8959`** `[0.7658, 1.0261]` ($\Omega(N)$) | `0.902` | — | `0/24` |
| **`smooth_single_blind`** | Exact group ops | **`0.9817`** `[0.8187, 1.1448]` ($\Omega(N)$) | `0.875` | **`564.20x`** | `0/24` |
| **`smooth_mitm`** | Raw MITM steps | **`0.6102`** `[0.5444, 0.6759]` ($\ge \Omega(\sqrt{N})$) | `0.943` | `8.38 * sqrt(N)` | `0/24` |
| **`smooth_mitm`** | Exact group ops | **`0.7316`** `[0.6546, 0.8085]` | `0.946` | **`90.07x`** | `0/24` |

**Key Mathematical Insight from (B3):** Why did multiplicative `smooth_mitm` scale *even worse* than $N^{0.50}$ (`raw steps` slope `0.6102`, `8.38 * sqrt(N)` steps instead of `~1.5 * sqrt(N)`)? Because $B$-smooth integers have **high multiplicative energy** ($2 \cdot 6 = 3 \cdot 4 = 12$, etc.): multiplying two smooth sets $S_1 \cdot S_2$ produces heavy duplicate collisions in $\mathbb{Z}/N\mathbb{Z}$, covering far fewer distinct residues per pair $(s_1, s_2)$ than unstructured sets! Even with a zero-collision optimal pairing, covering $\mathbb{Z}/N\mathbb{Z}$ blindly requires $|S_1| \cdot |S_2| \ge N \implies |S_1| + |S_2| \ge 2\sqrt{N}$, and unlike binary quadratic forms in $\mathrm{Cl}(\Delta)$, a curve point $Q = [k]P \in E(\mathbb{F}_p)$ exposes no norm $a \le \sqrt{|\Delta|/3}$ to test whether $k$ is $B$-smooth `[pcc:unverified]`.

---

## 4. Panel 3 — Zero-Dependency Lean 4 Formalization (`lean/ClassGroupIdealTransfer.lean`)

Compiled cleanly under `leanprover/lean4:v4.34.1` in `2.404 s` with **`62` proved theorems**, **`0 sorry`**, **`0` custom axioms**, **`0 native_decide`**, and standard axioms only (`[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

1. **Binary Quadratic Forms & $\mathrm{SL}_2(\mathbb{Z})$ Invariance (`14` theorems):** `disc_invForm`, `disc_S_invariance`, `S_involutive`, `disc_T_invariance`, `T_zero`, `T_comp`, `T_inv_left`, `disc_actMat_scale`, `disc_unimodular_invariance`, `disc_neg_det_invariance`, `gauss_reduction_norm_bound` ($3a^2 \le -\Delta$), `disc_principal_even`, `disc_principal_odd`.
2. **Frobenius Fixed-Point Scalar Collapse (`24` theorems):** Full zero-dependency `AbGroup` + `smulInt` module laws plus `frobenius_iter_fixed`, `frobenius_linear_collapse`, `frobenius_poly_collapse` (arbitrary integer polynomials $f(\pi)(P) = [f(1)]P$), `frobenius_charpoly_collapse`, and `frobenius_nonmax_order_collapse` (exact denominator division for $v > 1$ volcano orders).
3. **Isogeny-Walk Equivariance & Loop $k$-Independence (`12` theorems):** `hom_smulInt_equivariance`, `hom_comp_equivariance`, `isogeny_chain_equivariance`, `dual_isogeny_norm_equivariance`, `inj_hom_iff_3pt_homog`, `inj_hom_iff_3pt_shifted`, `loop_eigenvalue_k_independence`, `loop_eigenvalue_constant_across_targets`, `cyclic_endos_commute`.
4. **Blind Smooth-Ideal MITM Cardinality & Birthday Floor (`12` theorems):** `listProd_length`, `surj_list_length_ge`, `mitm_product_cardinality_bound` ($N \le |S_1| \cdot |S_2|$), `nat_am_gm_square` ($4ab \le (a+b)^2$), `mitm_birthday_square_bound`, `mitm_birthday_linear_bound` ($2s \le a + b$), `mitm_covering_birthday_floor` ($4N \le (|S_1| + |S_2|)^2$), `single_sided_covering_bound`, `single_sided_sum_hit_times`, `half_cover_mitm_bound`.

---

## 5. Pre-Registered Predictions & Falsification Audit

All `5` pre-registered predictions (`P1–P5` in `EXP-PCGIA-001.yaml` / `PREDICTIONS.md`) matched empirical observations with zero invalidations and zero falsification triggers (`falsifier_triggered = false`) `[pcc:unverified]`:
- **P1 (Panel 1 Positive Control):** PASSED (`512/512` triples, `32/32` IC solves, slope `0.1688 < 0.50`, `5/6` wins at `24..28b`) `[pcc:unverified]`.
- **P2 (Bridge B1):** PASSED (`10,240/10,240` Frobenius fixed points, `40,960/40,960` $\mathbb{Z}[\pi]$ scalar collapse, `0` deviations, `16/16` $v > 1$ collapsed) `[pcc:unverified]`.
- **P3 (Bridge B2):** PASSED (`1,920/1,920` equivariance, `96/96` duals, `max|Z| = 2.914 < 3.0`, transported ratio `1.000000`, `24/24` loops, `96/96` `k`-independent, `0.000000` bits leaked) `[pcc:unverified]`.
- **P4 (Bridge B3):** PASSED (`96/96` verified across all 3 arms, `24/24` planted smooth checks, `single_ops` slope `0.9817`, `mitm_steps` slope `0.6102`, `pollard_rho_w16` wins `24/24` curves) `[pcc:unverified]`.
- **P5 (Panel 3 Lean 4):** PASSED (`62 >= 35` theorems, `0 sorry`, `2.404 s` build) `[pcc:unverified]`.
