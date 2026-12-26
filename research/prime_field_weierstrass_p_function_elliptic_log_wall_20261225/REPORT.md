# Wave 99B Report: Complex-Analytic Weierstrass $\wp$-Function Uniformization, Carlson $R_F$ / Gauss AGM Elliptic Logarithm, and the $p$-adic Formal-Log Orthogonality Wall on Prime-Order $E(\mathbb{F}_p)$

- **Study ID:** `PRIME-COMPLEX-ANALYTIC-WEIERSTRASS-P-FUNCTION-ELLIPTIC-LOG-WALL-20261225`
- **Expspec ID:** `EXP-PWPF-001`
- **Branch:** `research/prime-weierstrass-p-function-elliptic-log-20261225`
- **Benchrec Record:** [`20261226T1418Z-prime-weierstrass-p-function-elliptic-log.json`](../../benchmarks/records/20261226T1418Z-prime-weierstrass-p-function-elliptic-log.json) (`commit_dirty: false`, `wall_s: 0.34 s` `[pcc:unverified]`)
- **Raw Evidence:** [`results.json`](../../benchmarks/20261225-prime-weierstrass-p-function-elliptic-log/results.json) (SHA-256 `b72fa0880168ebdf387bfe9965e1be785ed4685278b50db54627f397c070983e` `[pcc:unverified]`)
- **Visuals:** [`REPORT.svg`](REPORT.svg), [`REPORT.pdf`](REPORT.pdf)
- **Lean 4 Formalization:** [`WeierstrassPFunctionEllipticLogWall.lean`](lean/WeierstrassPFunctionEllipticLogWall.lean) (`218` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.65 s` build `[pcc:unverified]`)
- **Verdict:** **CLOSED_OBSTRUCTION (Scoped Negative on Cold Prime-Order $E(\mathbb{F}_p)$)** — both positive controls succeed at `100.0%` (`96/96` `O(1)` `E(R)` solves via `AGM` + Carlson `R_F`, `OLS = -0.0004`; `64/64` `O(log p)` anomalous Smart `p`-adic formal-log solves, `23.03x` faster than Pollard $\rho$ at `20b`), while both methods collapse identically to `0/112` (`0/28` curves, `0.00000` bits pooled `MI_bc`) on cold prime-order `E(F_p)` (`gcd(N, p) = 1`), where `W = 16` negation Pollard $\rho$ verifies `112/112` solves (`OLS = 0.5166`, `576 B` `O(1)` RAM) `[pcc:unverified]`.

---

## 1. Executive Summary & Decision-Rule Audit

| Panel | Target Regime | Method | Solves / Checks | Scaling / Leakage Metric | Outcome |
|---|---|---|---:|---|---|
| **Panel 1 (Control A)** | `24` real curves $E^0(\mathbb{R})$ (`12..24b`) | Gauss `AGM` + Carlson `R_F` | `24/24` periods, `2,400/2,400` hom, `96/96` direct + `96/96` wrap `[pcc:unverified]` | `max_agm = 4`, `max_rf = 8`, `OLS = -0.0004`, `max_hom_err = 4.21e-13` `[pcc:unverified]` | **PASS (`O(1)` exact)** `[pcc:unverified]` |
| **Panel 2 (Control B)** | `16` anomalous $E(\mathbb{F}_p)$ (`#E = p`, `12..20b`) | Smart $\mathbb{Z}/p^2\mathbb{Z}$ formal log vs `W = 16` $\rho$ | `64/64` Smart, `64/64` $\rho$ `[pcc:unverified]` | Smart `OLS = 0.0697` vs $\rho$ `0.4543` (`23.03x` ops at `20b`) `[pcc:unverified]` | **PASS (`O(log p)` exact)** `[pcc:unverified]` |
| **Panel 3A (Cold Wall A)** | `28` cold $E(\mathbb{F}_p)$ (`12..18b`, `28,000` targets) | Naive $\mathbb{R}$-lift Carlson `R_F` & angle | `0/112` solves (`0/28` curves), `27,998/28,000` hom fail `[pcc:unverified]` | `pooled r_k = -0.0028`, `AUC = 0.4997`, `pooled MI_bc = 0.00000` b `[pcc:unverified]` | **NULL / WALL CONFIRMED** `[pcc:unverified]` |
| **Panel 3B (Cold Wall B)** | `28` cold $E(\mathbb{F}_p)$ (`12..18b`, `28,000` targets) | $\mathbb{Z}/p^2\mathbb{Z}$ $[N]\tilde{Q}$ + deg-`15` $\mathbb{F}_p$ series | `28,000/28,000` $E_1$ & OTP, `0/112` solves, `27,994/28,000` ser fail `[pcc:unverified]` | `pooled r_k = -0.0176`, `AUC = 0.4908`, `pooled MI_bc = 0.00000` b `[pcc:unverified]` | **NULL / WALL CONFIRMED** `[pcc:unverified]` |
| **Panel 4 (E2E Cold)** | `28` cold $E(\mathbb{F}_p)$ (`12..18b`, `112` targets) | `W = 16` negation Pollard $\rho$ | `112/112` verified (`100.0%`, `24` restarts) `[pcc:unverified]` | `OLS = 0.5166`, `mean S_rho = 1.4212`, `576 B` `O(1)` RAM `[pcc:unverified]` | **GENERIC $\Omega(\sqrt{N})$ FLOOR** `[pcc:unverified]` |
| **Panel 5 (Lean 4)** | Core Lean 4 `v4.34.1` (zero deps) | Constructive formal proofs | `218` theorems (`>= 140` target), `0 sorry` `[pcc:unverified]` | `[propext, Quot.sound]` only, `1.65 s` `lake build` `[pcc:unverified]` | **CERTIFIED** `[pcc:unverified]` |

All six pre-registered predictions (`P1`–`P6`) and all three decision rules (`R1`–`R3`) passed with zero invalidations `[pcc:unverified]`.

---

## 2. Panel 1: Positive Control A — Live `O(1)` Real Elliptic Logarithm (`AGM` + Carlson `R_F`)

On `24` real short-Weierstrass curves $y^2 = (x - e_1)(x - e_2)(x - e_3)$ ($e_1 > e_2 > e_3$, $e_1 + e_2 + e_3 = 0$), pure `f64` Gauss `AGM` and Carlson `R_F` verify exact Weierstrass period uniformization $\omega_1 = \pi / \operatorname{AGM}(\sqrt{e_1 - e_3}, \sqrt{e_1 - e_2}) = 2 R_F(0, e_1 - e_2, e_1 - e_3)$ on `24/24` curves (`max_period_err = 4.44e-16 < 1e-13`, `max_agm_iters = 4`, `max_rf_iters = 8 < 12`), exact addition homomorphism $z(P_1 + P_2) \equiv z(P_1) + z(P_2) \pmod{\omega_1}$ on `2,400/2,400` (`100.0%`) random pairs (`max_hom_err = 4.21e-13 < 1e-10`), `96/96` (`100.0%`) `O(1)` direct-quotient `E(R)` ECDLP solves across `12..24b` (`max_dlog_frac_err = 5.59e-9`, `mean_dlog_rf_iters = 7.6875`, `OLS = -0.00035`), AND `96/96` (`100.0%`) generic wraparound modular identities (`max_wrap_err = 5.16e-11 < 1e-10`) plus `96/96` (`100.0%`) exact 2D Gauss–Lagrange lattice wraparound recoveries in `1.34 ms` total `[pcc:unverified]`.

| Bit-length $b$ | Curves | Max `AGM` Iters | Mean `R_F` Iters (`G+Q`) | Hom Pass (`< 1e-10`) | Direct `O(1)` Solves | Wrap ID Pass | Wrap Lattice Solves |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `4` | `7.75` | `400/400` | `16/16` | `16/16` | `16/16` |
| `14b` | `4` | `4` | `7.62` | `400/400` | `16/16` | `16/16` | `16/16` |
| `16b` | `4` | `4` | `7.81` | `400/400` | `16/16` | `16/16` | `16/16` |
| `18b` | `4` | `4` | `7.62` | `400/400` | `16/16` | `16/16` | `16/16` |
| `20b` | `3` | `4` | `7.50` | `300/300` | `12/12` | `12/12` | `12/12` |
| `22b` | `3` | `4` | `7.67` | `300/300` | `12/12` | `12/12` | `12/12` |
| `24b` | `2` | `4` | `7.88` | `200/200` | `8/8` | `8/8` | `8/8` |

*(All table values `[pcc:unverified]`.)*

---

## 3. Panel 2: Positive Control B — Live `O(log p)` Smart $p$-adic Formal Logarithm on Anomalous $E(\mathbb{F}_p)$

On `16` anomalous prime curves (`#E(F_p) = p`, `12..20b`) generated via class-number-`1` CM discriminants $D \in \{-7, -11, -19, -43, -67, -163\}$, Hensel-lifting to $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ with complete Renes–Costello–Batina projective arithmetic solves `64/64` (`100.0%`) targets via $\psi([p]\tilde{Q}) \psi([p]\tilde{G})^{-1} \bmod p$ with `OLS` group-ops slope `0.0697` (vs `0.4543` for matched `W = 16` negation Pollard $\rho$, `64/64` verified), achieving a **`23.03x`** ops speedup at `20b` (`54.0` ops vs `1,243.4` ops) in `7.84 ms` total `[pcc:unverified]`.

| Bit-length $b$ | Anomalous Curves | Smart Solved | Smart Mean Ops | Rho Solved | Rho Mean Ops | Ops Speedup (`Rho / Smart`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2` | `8/8` | `36.0` | `8/8` | `90.8` | `2.52x` |
| `13b` | `2` | `8/8` | `43.0` | `8/8` | `138.4` | `3.22x` |
| `14b` | `2` | `8/8` | `38.0` | `8/8` | `113.5` | `2.99x` |
| `15b` | `2` | `8/8` | `44.0` | `8/8` | `148.8` | `3.38x` |
| `16b` | `2` | `8/8` | `46.0` | `8/8` | `300.9` | `6.54x` |
| `17b` | `2` | `8/8` | `47.0` | `8/8` | `383.2` | `8.15x` |
| `18b` | `2` | `8/8` | `52.0` | `8/8` | `734.2` | `14.12x` |
| `20b` | `2` | `8/8` | `54.0` | `8/8` | `1,243.4` | `23.03x` |

*(All table values `[pcc:unverified]`.)*

---

## 4. Panel 3A & 3B: Cold Prime-Order $E(\mathbb{F}_p)$ Dual Obstruction Audit (`28` Curves, `28,000` Targets)

Across `28` cold ordinary prime-order curves (`4` each at `12..18b`, `#E(F_p) = N != p`, `gcd(N, p) = 1`, `28,000` targets = `1,000` per curve):

1. **Panel 3A (Naive $\mathbb{R}$-Lift Carlson `R_F` / Archimedean Wraparound Wall):**
   - `0/112` solves (`0/28` curves), `mean |r_mod| = 0.0268`, `mean |r_k| = 0.0288`, `pooled r_mod = -0.0137`, `pooled r_k = -0.0028` `[pcc:unverified]`.
   - High-bit classification `mean AUC = 0.4997` (`mean theta AUC = 0.4951`), `mean MI_bc = 0.00674` bits (`mean MI_raw = 0.04063` bits), **`pooled MI_bc = 0.00000` bits** across all `28,000` targets `[pcc:unverified]`.
   - `27,998/28,000` (`99.993%`) random affine pairs violate the `E(R)` addition homomorphism, directly confirming that `mod p` reduction destroys Archimedean order topology and the Weierstrass uniformization `[pcc:unverified]`.
2. **Panel 3B (Non-Anomalous $\mathbb{Z}/p^2\mathbb{Z}$ Kernel Orthogonality & Truncated $\mathbb{F}_p$ Series Wall):**
   - `28,000/28,000` (`100.0%`) lifts satisfy $[N]\tilde{Q} \in E_1(\mathbb{Z}/p^2\mathbb{Z})$ (`v_p(-X/Y) >= 1`), `28,000/28,000` (`100.0%`) kernel fiber shifts $\tilde{Q} \mapsto \tilde{Q} + U$ preserve `Q mod p` identically, AND `28,000/28,000` (`100.0%`) shift $\psi([N]\tilde{Q})$ by exact $+N \psi(U) \bmod p$ — proving empirically that the formal-log output is a uniform $\mathbb{Z}/p\mathbb{Z}$ one-time pad controlled solely by the lift fiber `[pcc:unverified]`.
   - `0/112` solves (`0/28` curves), `mean |r_k| = 0.0269`, `pooled r_k = -0.0176`, `mean AUC = 0.4908`, `mean MI_bc = 0.00493` bits, **`pooled MI_bc = 0.00000` bits** `[pcc:unverified]`.
   - Exact degree-`15` truncated $\mathbb{F}_p$ formal elliptic logarithm $\log_{\hat{E}}^{(15)}(-x/y)$ fails the homomorphism identity on **`27,994/28,000` (`99.979%`)** affine pairs, because every affine $E(\mathbb{F}_p)$ point has $v_p(t) \le 0$ outside the $p$-adic convergence disk $|t|_p < 1$ and $1/p$ has an unavoidable pole at $n = p$ in $\mathbb{F}_p$ `[pcc:unverified]`.

| Bit-length $b$ | 3A `|r_mod|` | 3A `AUC` | 3A `MI_bc` (b) | 3B `AUC` | 3B `MI_bc` (b) | 3B Series Fail | P4 Rho Solved | P4 Mean Rho Ops | P4 Mean $S_\rho$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `0.0244` | `0.5106` | `0.01397` | `0.4933` | `0.01001` | `3,997/4,000` | `16/16` | `86.9` | `1.455` |
| `13b` | `0.0352` | `0.5083` | `0.00663` | `0.4873` | `0.01056` | `3,999/4,000` | `16/16` | `90.8` | `1.152` |
| `14b` | `0.0338` | `0.5004` | `0.01184` | `0.4965` | `0.00195` | `3,999/4,000` | `16/16` | `127.1` | `1.154` |
| `15b` | `0.0144` | `0.5245` | `0.00358` | `0.4831` | `0.00415` | `3,999/4,000` | `16/16` | `217.4` | `1.378` |
| `16b` | `0.0212` | `0.4885` | `0.00492` | `0.5094` | `0.00229` | `4,000/4,000` | `16/16` | `281.2` | `1.359` |
| `17b` | `0.0307` | `0.4873` | `0.00318` | `0.4841` | `0.00359` | `4,000/4,000` | `16/16` | `582.4` | `1.903` |
| `18b` | `0.0280` | `0.4783` | `0.00308` | `0.4822` | `0.00199` | `4,000/4,000` | `16/16` | `684.2` | `1.548` |

*(All table values `[pcc:unverified]`.)*

---

## 5. Panel 4 & Panel 5: E2E Head-to-Head Benchmark & Core Lean 4 Formalization

- **Panel 4 (E2E Benchmarks):** Cycle-free `W = 16` negation Pollard $\rho$ solves **`112/112` (`100.0%`)** cold prime-order instances across `28` curves (`12..18b`) with `OLS = 0.5166`, `mean S_rho = 1.4212`, `24` restarts, and constant `576 B` (`O(1)`) RAM, whereas both `O(1)` `E(R)` `AGM`/Carlson and `O(log p)` Smart $p$-adic formal-log drop from `100.0%` on their respective controls (`96/96` and `64/64`) to **`0/112`** on cold prime-order `E(F_p)` `[pcc:unverified]`.
- **Panel 5 (Core Lean 4 Formalization):** [`lean/WeierstrassPFunctionEllipticLogWall.lean`](lean/WeierstrassPFunctionEllipticLogWall.lean) compiles in `1.65 s` under `leanprover/lean4:v4.34.1` with **`218` public constructive theorems**, `0 sorry`, zero external dependencies, zero custom axioms, zero `native_decide`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`. It formally proves:
  1. **Non-orderability of every $\mathbb{F}_p$ ($p \ge 2$):** `no_strict_add_order_mod`, `no_pos_cone_mod`, `no_order_preserving_embed_nat/int` (`p * 1 = 0 mod p` contradicts strict additive positivity);
  2. **Exact $\operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/p\mathbb{Z}) = \{0\}$ vanishing for $\gcd(N, p) = 1$:** `add_hom_vanishes_of_coprime`, `no_injective_hom_of_coprime`, contrasted against `anomalous_id_hom_nontrivial` for $N = p$;
  3. **Exact $\mathbb{Z}/p^2\mathbb{Z}$ lift-fiber one-time-pad invariance:** `split_smul_N_annihilates_base`, `split_smul_N_independent_of_k`, `fiber_otp_hits_any_target`, contrasted against `anomalous_smart_recovers_k`;
  4. **Ordered-ring `AGM` & Carlson `R_F` algebraic invariants:** `agm_quadratic_gap_int`, `agm_step_quadratic_contraction`, `agm_geom_mean_between`, full $S_3$-symmetry of `R_F`, and `real_three_root_disc_pos`;
  5. **Formal power series pole at $n = p$ & convergence disk wall:** `formal_series_pole_at_p`, `formal_log_truncates_deg1_on_e1`, `unit_param_pow_never_zero_mod_p`;
  6. **Concrete `secp256k1` & `NIST P-256` certification:** `secp256k1_bezout_cert` (`rfl`), `secp256k1_gcd_eq_one`, `secp256k1_hom_vanishes`, `secp256k1_fiber_otp_any_target`, `secp256k1_pollard_rho_128bit_barrier`, and `wave99b_secp256k1_unified_wall` `[pcc:unverified]`.
