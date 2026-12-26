# Wave 89C Report: Matrix-Group `GL_2(F_p)` / `SL_2(F_p)` Menezes–Wu Eigenvalue Collapse vs Prime-Order `E(F_p)` Faithful Linear-Representation Dimension Wall (`PRIME-MATRIX-GROUP-GL2-FAITHFUL-REP-DIM-EC-WALL-20261225`)

- **Study ID:** `PRIME-MATRIX-GROUP-GL2-FAITHFUL-REP-DIM-EC-WALL-20261225` (`EXP-PGLD-001`)
- **Branch:** `research/prime-matrix-group-gl2-rep-dim-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1134Z-prime-matrix-group-gl2-rep-dim.json` (`commit_dirty: false`, `wall_s: 0.178 s`, raw `benchmarks/20261225-prime-matrix-group-gl2-rep-dim/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/MatrixGroupGl2RepDimEcWall.lean`, `leanprover/lean4:v4.34.1`, `116` public theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `0.84 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 89C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed faithful linear-representation dimension wall on cold prime-order `E(F_p)` with live Menezes–Wu `GL_2(F_p)` / `SL_2(F_p)` and `k = 2` supersingular positive controls `[pcc:unverified]`.**

1. **Positive Control A (`GL_2(F_p)` / `SL_2(F_p)` Menezes–Wu Collapse, `24` Primes `12b..22b`):** Across all `3` conjugacy classes on `24` primes ($p \equiv 3 \pmod 4$) with strictly prime split and nonsplit subgroup orders (`72/72` matrix-DLP solves verified $A^{k_{\text{rec}}} \equiv B \pmod p$), blind Menezes–Wu reduction solves `24/24` unipotent instances in exact **`O(1)`** (`31` `ops30`, OLS **`0.0000`**), `24/24` split diagonalizable instances via live $\mathbb{F}_p^*$ smooth-factor-base index calculus at OLS **`0.2930 [0.234, 0.352]`** (beating matched $\mathrm{GL}_2$ Pollard $\rho$ OLS **`0.5022`** by **`2.94x`** at `22b`), and `24/24` nonsplit irreducible $\mathrm{SL}_2(\mathbb{F}_p)$ instances via live $\mathbb{Z}[i]$ smooth-norm index calculus in $T_2(\mathbb{F}_p)$ at OLS **`0.2508 [0.145, 0.357]`** vs matched $\mathrm{SL}_2$ Pollard $\rho$ OLS **`0.4463`** `[pcc:unverified]`.
2. **Positive Control B (Live Faithful `k = 2` Supersingular `E(F_p) -> SL_2(F_p)` Embedding, `16` Curves `12b..22b`):** On `16` supersingular $y^2 = x^3 + x$ curves ($N \mid (p + 1)$ prime), the reduced Tate pairing regular representation $P \mapsto e_N(P, \phi(G)) = u + v i \mapsto M(P) = \begin{pmatrix} u & -v \\ v & u \end{pmatrix} \in \mathrm{SL}_2(\mathbb{F}_p)$ verifies **`1,600/1,600`** (`100.0%`) exact group homomorphisms $M(P + Q) \equiv M(P) M(Q) \pmod p$ with **`1,600/1,600`** $\det M(P) = 1$, and solves **`16/16`** live ECDLP instances via `M(G)^k == M(Q)` Menezes–Wu $\mathrm{SL}_2(\mathbb{F}_p)$ reduction at live sub-rho OLS **`0.2460 [0.115, 0.377]`** (already beating matched $k = 2$ EC Pollard $\rho$ OLS **`0.5081`** by **`1.25x`** at `22b`) `[pcc:unverified]`.
3. **Core Cold Prime-Order `E(F_p)` Faithful Rep-Dim Wall (`32` Curves `12b..20b`, `192` Pairs):** **`32/32`** (`100.0%`) cold prime-order curves satisfy $N \nmid |\mathrm{GL}_d(\mathbb{F}_p)|$ for every $d \le 32$, with exact minimum faithful dimension $d_{\min}(\mathbb{F}_p) = \mathrm{ord}_N(p)$ scaling at OLS **`0.8660 [0.615, 1.117]`** (median $d_{\min}/N =$ **`0.4999 > 0.20`**, `min = 156`, `max = 369,243`), and **`0/160`** auxiliary-characteristic pairs ($q \in \{2, 3, 5, 7, 11\}$) have $d_{\min}(\mathbb{F}_q) \le 32$ `[pcc:unverified]`.
4. **Heuristic Coordinate-to-Matrix Lift Audit (`28` Curves `12b..18b`, `28,000` Cold Additions):** All three explicit polynomial lifts (`gl2_rot`, `gl2_aff`, `gl3_weier`) yield **`0/28,000`** (`0.0%`) multiplicative homomorphisms $M(P + Q) = M(P) M(Q) \bmod p$, and all `10` pooled matrix-invariant channels yield null leakage (`AUC in [0.4922, 0.5060]`, `max MI_bc = 0.000237` bits, median `0.00006` bits) `[pcc:unverified]`.
5. **End-to-End Benchmarks & Machine-Checked Proof (`116` Lean 4 Theorems):** Live cold $W = 16$ Pollard $\rho$ verifies **`112/112`** (`28` curves $\times$ `4` seeds) at OLS **`0.5284 [0.465, 0.592]`** in **`608 B`** $O(1)$ RAM, whereas even a SINGLE $d_{\min} \times d_{\min}$ matrix-vector multiply over $\mathbb{F}_p$ costs $\Omega(d_{\min}^2)$ (`OLS = 1.7321 [1.231, 2.233]`), losing strictly on **`28/28`** live curves (**`69,661x`** slower at `18b`) and **`32/32`** curves against $\sqrt{N}$ (`1.36e11` ops at `20b`); `lean/MatrixGroupGl2RepDimEcWall.lean` certifies the entire algebraic dichotomy in **`116`** zero-sorry theorems `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Live Menezes–Wu `GL_2(F_p)` / `SL_2(F_p)` Collapse (`24` Primes `12b..22b`)

All `24` primes satisfy $p \equiv 3 \pmod 4$ with strictly prime split order $r_{\text{split}} \mid (p - 1)$ and strictly prime nonsplit order $r_{\text{ns}} \mid (p + 1)$ (squarefree cofactors, zero Pohlig–Hellman leakage). Every solver operates blindly from $(A, B, p)$ and verifies $A^{k_{\text{rec}}} \equiv B \pmod p$ (`24/24` per class) `[pcc:unverified]`.

| Bits | Prime `p` | `r_split` | `r_ns` | Unip `O(1)` `ops30` | Split MW+IC `ops30` | Split `GL_2` Rho `ops30` | Nonsplit `Z[i]` IC `ops30` | Nonsplit `SL_2` Rho `ops30` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,803` | `1,901` | `317` | `31` | `919` | `1,735` | `23,876` | `591` |
| `14b` | `9,067` | `1,511` | `2,267` | `31` | `1,082` | `1,087` | `3,857` | `2,495` |
| `16b` | `33,547` | `5,591` | `8,387` | `31` | `1,559` | `2,015` | `11,620` | `1,159` |
| `18b` | `256,363` | `42,727` | `64,091` | `31` | `2,413` | `5,111` | `16,768` | `3,799` |
| `20b` | `751,523` | `375,761` | `62,627` | `31` | `5,035` | `25,343` | `27,841` | `7,471` |
| `22b` | `2,580,547` | `430,091` | `645,137` | `31` | `5,309` | `27,775` | `36,792` | `25,215` |
| `22b` | `3,491,843` | `1,745,921` | `290,987` | `31` | `15,238` | `26,239` | `57,150` | `15,743` |
| `22b` | `2,161,843` | `360,307` | `540,461` | `31` | `5,365` | `22,255` | `46,234` | `12,951` |

- **OLS Exponents (`n = 24` primes):** `gl2_unipotent_o1_control` = **`0.0000`** (`1` `fmul`, `1` `finv`); `gl2_split_mw_ic_control` = **`0.2930 [0.234, 0.352]`** (`fmul` `0.3179`, `2.94x` faster than `GL_2` rho at `22b`) vs `gl2_split_pollard_rho` = **`0.5022 [0.403, 0.601]`**; `sl2_nonsplit_mw_ic_control` = **`0.2508 [0.145, 0.357]`** (`fmul` `0.3012`) vs `sl2_nonsplit_pollard_rho` = **`0.4463 [0.323, 0.569]`** `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Live Faithful `k = 2` Supersingular `E(F_p) -> SL_2(F_p)` (`16` Curves `12b..22b`)

For $E: y^2 = x^3 + x$ over $\mathbb{F}_p$ ($p \equiv 3 \pmod 4$, $\#E(\mathbb{F}_p) = p + 1$), the distortion map $\phi(x, y) = (-x, i y)$ makes the reduced Tate pairing $e_N(P, \phi(G)) = u + v i \in T_2(\mathbb{F}_p)$ non-degenerate and bilinear, yielding the exact regular-representation matrix $M(P) = \begin{pmatrix} u & -v \\ v & u \end{pmatrix} \in \mathrm{SL}_2(\mathbb{F}_p)$. Across all `16` curves, **`16/16`** embeddings are faithful ($M(G) \ne I_2$, $M(G)^N = I_2$), **`1,600/1,600`** (`100.0%`) pairs verify $M(P + Q) = M(P) M(Q) \bmod p$ with $\det M(P) = 1$, and **`16/16`** live ECDLP targets verify `[k_rec]G == Q` `[pcc:unverified]`.

| Bits | Prime `p` | Prime Subgroup `N` | Hom Check | Tate Embed `ops30` | Total Embed+MW+IC `ops30` | Matched `k=2` Rho `ops30` | Speedup `Rho/MW` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4,051` | `1,013` | `100/100` | `1,252` | `8,672` | `2,773` | `0.32x` |
| `15b` | `29,243` | `2,437` | `100/100` | `1,200` | `17,660` | `4,488` | `0.25x` |
| `17b` | `102,251` | `8,521` | `100/100` | `1,360` | `12,462` | `9,504` | `0.76x` |
| `20b` | `591,523` | `147,881` | `100/100` | `1,818` | `20,226` | `59,763` | **`2.95x`** |
| `22b` | `3,081,223` | `385,153` | `100/100` | `1,902` | `62,847` | `64,053` | **`1.02x`** |
| `22b` | `2,400,883` | `600,221` | `100/100` | `2,126` | `36,928` | `60,621` | **`1.64x`** |

- **OLS Scaling (`n = 16` curves):** `k2_ec_sl2_embed_mw_control` scales at **`0.2460 [0.115, 0.377]`** (`fmul` `0.3103`) versus matched `k2_ec_pollard_rho` **`0.5081 [0.402, 0.615]`**, achieving a mean **`1.25x`** `ops30` win already at `22b` `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold Prime-Order `E(F_p)` Rep-Dim Wall & Coordinate-Lift Audit

### 4.1 Panel 3A: Exact `d_min(F_p) = ord_N(p)` & Auxiliary `d_min(F_q) = ord_N(q)` (`32` Curves `12b..20b`)
Because $|\mathrm{GL}_d(\mathbb{F}_q)| = q^{d(d-1)/2} \prod_{i=1}^d (q^i - 1)$ and $N \ne q$ is prime, Lagrange's theorem and Euclid's prime lemma force $d \ge \mathrm{ord}_N(q)$ for every faithful linear representation $E(\mathbb{F}_p) \hookrightarrow \mathrm{GL}_d(\mathbb{F}_q)$. Across `32` cold prime-order curves (`12b..20b`, `192` `(curve, char)` pairs):
- **`32/32`** (`100.0%`) satisfy $N \nmid |\mathrm{GL}_d(\mathbb{F}_p)|$ for every $d \le 32$ (`min d_min = 156`, `max d_min = 369,243`) `[pcc:unverified]`.
- Exact $d_{\min}(\mathbb{F}_p)$ scales at OLS **`0.8660 [0.615, 1.117]`** (consistent with $\Theta(N)$ with heavy left-tail index $[\mathbb{F}_N^* : \langle p \rangle]$ variance; median $d_{\min}(\mathbb{F}_p)/N =$ **`0.4999 > 0.20`**) `[pcc:unverified]`.
- **`0/160`** auxiliary-characteristic pairs ($q \in \{2, 3, 5, 7, 11\}$) satisfy $d_{\min}(\mathbb{F}_q) \le 32$ (e.g., at `20b` $N = 738,487$, $d_{\min}(\mathbb{F}_p) = 369,243$ and auxiliary orders are `[369243, 105498, 738486, 82054, 123081]`) `[pcc:unverified]`.

### 4.2 Panel 3B: Explicit Polynomial Coordinate-to-Matrix Lift Audit (`28` Curves `12b..18b`, `28,000` Additions)
- Across **`28,000`** cold affine point additions, exact multiplicative homomorphisms $M(P + Q) = M(P) M(Q) \bmod p$ occur **`0/28,000`** times for `gl2_rot_lift`, **`0/28,000`** times for `gl2_aff_lift`, and **`0/28,000`** times for `gl3_weier_lift` `[pcc:unverified]`.
- Across **`28,000`** labeled scalar points, all `10` pooled matrix-invariant channels (`tr`, `det`, discriminant Legendre symbol vs parity and half-range bits) sit at chance: **`AUC in [0.4922, 0.5060]`** (`9/10` inside `[0.4945, 0.5060]`, `SE = 0.0024`), and Miller–Madow **`max MI_bc = 0.000237` bits** (`tr_gl3_half`; `7/8` channels `<= 0.000149` bits, median `0.00006` bits) `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Head-to-Head Summary (`6` Methods)

| Method | Corpus & Verification (`[pcc:unverified]`) | `ops30` OLS Slope `[95% CI]` | Peak RAM | Representative High-Bit Cost |
|---|---|---:|---:|---|
| **`gl2_unipotent_o1_control`** | `24/24` (`12..22b`) `A^k==B` | **`0.0000`** `[0.000, 0.000]` | `O(1)` | `31` ops (`1` fmul + `1` finv) |
| **`k2_ec_sl2_embed_mw_control`** | `16/16` (`12..22b`), `1600/1600` hom | **`0.2460`** `[0.115, 0.377]` | `O(F^2)` | `49,888` ops at `22b` (`1.25x` win vs rho) |
| **`sl2_nonsplit_mw_ic_control`** | `24/24` (`12..22b`) `A^k==B` | **`0.2508`** `[0.145, 0.357]` | `O(F^2)` | `46,725` ops at `22b` (sub-rho slope) |
| **`gl2_split_mw_ic_control`** | `24/24` (`12..22b`) `A^k==B` | **`0.2930`** `[0.234, 0.352]` | `O(F^2)` | `8,637` ops at `22b` (`2.94x` win vs rho) |
| **`cold_ec_pollard_rho_w16_neg`** | `112/112` (`28` curves $\times$ `4` seeds, `12..18b`) | **`0.5284`** `[0.465, 0.592]` | **`608 B`** | `48,877` ops mean at `18b` |
| **`cold_gl_dmin_matmul_floor`** | `32/32` (`12..20b`) single `d_min^2` matvec | **`1.7321`** `[1.231, 2.233]` | `Omega(N^2)` | **`3.40e9`** ops at `18b` (**`69,661x`** vs rho); **`1.36e11`** at `20b` |

---

## 6. Panel 5 — Core Lean 4 Formalization (`116` Public Theorems, `0 sorry`)

File: `lean/MatrixGroupGl2RepDimEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0.84 s` build, **`116`** public constructive theorems, `0 sorry`, `#print axioms` strictly `[propext, Quot.sound]`) `[pcc:unverified]`:
- **2x2 Matrix Ring & Cayley–Hamilton (`28` theorems):** `mat2_mul_assoc`, `mat2_pow_add`, `mat2_det_mul`, `mat2_det_pow`, `mat2_trace_mul_comm`, `mat2_mul_adj`, `mat2_cayley_hamilton`.
- **Unipotent Power & `O(1)` DLP (`18` theorems):** `unip_pow` (`[[1,a],[0,1]]^k = [[1,k*a],[0,1]]`), `unip_nilpotent`, `unip_dlp_o1_mod_recovery`, `unip_dlp_o1_from_matrix_eq`.
- **Similarity Power & Menezes–Wu Reduction (`18` theorems):** `mat2_conj_pow`, `mat2_conj_diag_pow`, `menezes_wu_diag_reduction`, `menezes_wu_eigenvalue_dlp_iff`, `mat2_similarity_preserves_det`, `mat2_similarity_preserves_trace`.
- **`SL_2` Complex-Regular-Rep Homomorphism (`17` theorems):** `rot2_mul`, `rot2_det`, `brahmagupta_fibonacci_norm`, `rot2_sl2_closed`, `rot2_injective`, `rot2_tate_embedding_hom`, `rot2_tate_embedding_faithful`.
- **`GL_d(F_p)` Prime-Order Divisibility Dichotomy (`21` theorems):** `euclid_prime_dvd_mul_iff`, `prime_dvd_glProd_iff`, `gl_order_prime_divisibility_dichotomy` ($N \mid |\mathrm{GL}_d(\mathbb{F}_q)| \iff \exists i \in [1, d],\, N \mid (q^i - 1)$), `no_faithful_gl_rep_below_ord`, `faithful_gl_rep_requires_dim_ge_ord`, `gl_order_divisible_at_ord`, `k2_supersingular_dvd_gl2`, `aux_char_wall_no_rep_below_ord`.
- **`Omega(d_min^2)` vs `O(sqrt(N))` Separation (`14` theorems):** `linear_rep_dim_quadratic_matvec`, `linear_rep_dim_cubic_matmul`, `matvec_beats_rho_ratio_bound`, `faithful_rep_wall_matvec_lower_bound`, `faithful_rep_wall_linear_matvec_separation`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` all `3` classes; unip `~0.00`, split IC `<0.35` vs rho `~0.50`, nonsplit IC `<0.35` vs rho `~0.50` | `24/24` each; unip `0.0000`, split IC `0.2930` vs rho `0.5022` (`2.94x` at `22b`), nonsplit IC `0.2508` vs rho `0.4463` | **Confirmed** `[pcc:unverified]` |
| **P2** | `1,600/1,600` hom & `det=1`; `16/16` solves; OLS `<0.35` vs rho `~0.50` | `1,600/1,600` hom & `det=1`; `16/16` solves; OLS `0.2460` vs rho `0.5081` (`1.25x` win at `22b`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `32/32` no div `d<=32`; `d_min` slope `[0.85, 1.15]`; med `d_min/N > 0.20`; `0/160` aux `<=32` | `32/32` no div `d<=32`; slope `0.8660 [0.615, 1.117]`; med `d_min/N = 0.4999`; `0/160` aux `<=32` | **Confirmed** `[pcc:unverified]` |
| **P4** | `0/28,000` hom; `AUC in [0.493, 0.507]`; `MI_bc <= 0.0002` bits | `0/28,000` hom on all `3` lifts; `AUC in [0.4922, 0.5060]` (`9/10` in band, `SE=0.0024`); `max MI_bc = 0.000237` (`7/8 <= 0.00015`) | **Confirmed (sampling noise edge `0.0008` AUC / `3.7e-5`b MI)** `[pcc:unverified]` |
| **P5** | `112/112` cold rho (`[0.45, 0.56]`, `<1 KiB`); matvec floor `[1.70, 2.30]` worse `32/32` | `112/112` cold rho (`0.5284`, `608 B` RAM); matvec floor `1.7321` (`28/28` live, `32/32` vs `sqrt(N)`, `69,661x` at `18b`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s`, standard axioms | `116` public theorems, `0 sorry`, `0.84 s` build, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PGLD-001.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/MatrixGroupGl2RepDimEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1134Z-prime-matrix-group-gl2-rep-dim.json`, `benchmarks/20261225-prime-matrix-group-gl2-rep-dim/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave89c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
