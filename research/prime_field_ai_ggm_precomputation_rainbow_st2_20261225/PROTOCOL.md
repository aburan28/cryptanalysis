# Protocol: Auxiliary-Input / Non-Uniform Preprocessing in the Generic Group Model (`AI-GGM`, Corrigan–Gibbs–Kogan `S T^2 = Omega(N)`), Live Hellman & Oechslin Rainbow-Table Precomputation Solvers on Prime-Field `E(F_p)`, Single-Target Total-Work `P + T >= 2 sqrt(N)` Optimality, and `L`-Target Amortization vs Kuhn–Struik Pollard Rho (`PRIME-AI-GGM-PRECOMPUTATION-RAINBOW-ST2-20261225`)

- **Study ID:** `PRIME-AI-GGM-PRECOMPUTATION-RAINBOW-ST2-20261225`
- **Expspec ID:** `EXP-AIGGM-001`
- **Branch:** `research/prime-ai-ggm-precomputation-rainbow-st2-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, threshold, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 80` constructive theorems, `0 sorry`), public synthetic prime-field curves only.

## 1. Research Questions

In the Auxiliary-Input Generic Group Model (`AI-GGM`, Corrigan–Gibbs–Kogan 2018; Bernstein–Lange 2013), an adversary allowed `S` words of curve-specific precomputed advice and `T` online group operations succeeds on a random prime-order ECDLP target $Q = [k]G \in E(\mathbb{F}_p)$ with probability at most $\epsilon = O((S T^2 + T^2) / N)$, giving the tight tradeoff $S T^2 = \Theta(N)$ (e.g., $S = N^{1/3}$ storage, $T_{\text{online}} = N^{1/3}$ online group ops, $P = N^{2/3}$ offline preprocessing ops). We rigorously audit both the **positive** live online sub-$\sqrt{N}$ speedup of additive-walk Hellman and Oechslin Rainbow tables on `E(F_p)` and the **negative** cold single-target total-work ($P + T \ge 2\sqrt{N}$) and multi-target Kuhn–Struik amortization obstructions:

- **Q1 (Live Positive Control A — Exact Live Additive-Walk Hellman & Oechslin Rainbow-Table Solvers on `E(F_p)`, `12b..18b`):** Using `O(1)`-addition-per-step additive random-walk step functions $F_j(P) = P + [s_{j, h_j(P)}]G$ with exact discrete-log offset tracking and distinguished-point (`DP`) termination across `32` prime-order curves `E(F_p)` (`12b..18b`), do our live Hellman (`r = 4` DP tables) and Oechslin Rainbow (`K = 2` colored DP-Rainbow table) solvers achieve `100%` exact `[k_rec]G == Q` recovery (`>= 75%` direct table hit rate before rerandomization/fallback) AND **live sub-$\sqrt{N}$ online time** ($T_{\text{online}} \sim N^{1/3}$, OLS `log_2(T_online)` vs `log_2(N)` slope `< 0.40 < 0.50`) at storage $S \approx N^{1/3}$, beating cold `W = 16` `<-1>`-Pollard rho by `>= 3x..15x` in online group ops at `16b..18b` `[pcc:unverified]`?
- **Q2 (Core Cold Prime-Field Audit — Corrigan–Gibbs–Kogan `S * T^2 = Omega(N)` Tradeoff Sweep & Single-Target Total-Work `P + T >= 2 sqrt(N)` Barrier, `32` Prime-Order Curves `12b..18b`):** Across storage points $S \in \{N^{1/6}, N^{1/4}, N^{1/3}, N^{1/2}\}$ and `4` preprocessing strategies — (i) additive-walk Hellman DP table, (ii) additive-walk Oechslin DP-Rainbow table, (iii) precomputed BSGS baby-step table, and (iv) globally smallest-`x` coordinate-biased index table — do we observe:
  - `0` violations of $S T_{\text{online}}^2 = \Omega(\epsilon N)$ across all `4` strategies (with Rainbow and Hellman OLS `log_2(S T_{\text{online}}^2 / \epsilon)` vs `log_2(N)` slope `~ 1.00`, Rainbow strictly beating Hellman in normalized $S T^2 / (\epsilon N)$, and both BSGS and `small-x` matching $S T = \Theta(N) \implies S T^2 = \Theta(N T)$ with zero coordinate shortcut) `[pcc:unverified]`?
  - Single-target (`L = 1`) total work $P + T_{\text{online}}$ scaling at OLS slope `>= 0.50` (`~ 0.67` at $S = N^{1/3}$, rising from `~ 0.58` at $N^{1/6}$ to `~ 0.75` at $N^{1/2}$), losing strictly to cold `W = 16` `<-1>`-rho (`~ 0.50`) on `32/32` (`100%`) of curves `[pcc:unverified]`?
- **Q3 (Panel 3 — Live `L`-Target Amortization vs Kuhn–Struik Multi-Target Pollard Rho & `256`-Bit Resource Wall):** On live multi-target batches $L \in \{1, 4, 16, 64, 256\}$ across `10` curves (`14b..18b`), does live signed-Union-Find Kuhn–Struik `<-1>`-rho (`100%` verified `[k_i]G == Q_i`) achieve $O(\sqrt{N / L})$ per-target work, dominating amortized Rainbow total work $(P + L T_{\text{online}}) / L \ge 2 \sqrt{N / L}$ across all batch sizes $L$, with minimum penalty ratio and full-amortization/online-latency crossover at $L^* = N^{1/3}$ — and what are the exact `256`-bit (`secp256k1` / `P-256`) `AI-GGM` resource walls ($S = 2^{64} \implies T_{\text{online}} \ge 2^{96}, P \ge 2^{160}$, $L^* > 2^{85.3}$) `[pcc:unverified]`?
- **Q4 (Core Lean 4 `v4.34.1` Formalization):** Can we prove constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 80` theorems, `0 sorry`, `< 15 s` build) the additive-walk exact recovery invariants, chain-coverage and Corrigan–Gibbs–Kogan $S T^2 = \Omega(\epsilon N)$ bounds, exact integer AM-GM single-target total-work optimality $(P + T)^2 \ge 4 N$, BSGS / `small-x` vs Rainbow $S T^2$ separation, exact $L$-target AM-GM $(P + L T)^2 \ge 4 L N$ & $L^* = N^{1/3}$ amortization crossover, and exact `256`-bit security-wall certificates `[pcc:unverified]`?

## 2. Deterministic Prime-Order Curve Suite (`32` Curves, `12b..18b`)

All primes, curve coefficients, base points $G$, and targets $Q$ are deterministically sampled from `SEEDS.json` (`splitmix64-v1`):
- `32` ordinary prime-order Short Weierstrass curves $E(\mathbb{F}_p): y^2 = x^3 + A x + B \pmod p$ (`j != 0, 1728`, `N = #E(F_p)` strictly prime, `N != p` non-anomalous, cofactor `h = 1`):
  - `5` curves each at `b in {12, 13, 14, 15}` and `4` curves each at `b in {16, 17, 18}` (`32` total).
  - Exact group order verified via point counting / BSGS + deterministic Miller–Rabin primality test + `[N]G == O`.

## 3. Exact Preprocessing Algorithms & Baselines

1. **Additive-Walk Distinguished-Point Hellman Table (`hellman_dp`):**
   - `r = 4` independent additive-walk DP tables, each storing `m = max(1, S / r)` distinct DP endpoints `(x_dp, y_parity, k_dp)` under walk $F_j(P) = P + S_{j, h_j(P)}$ (`R = 32` precomputed `G`-multiples per table, `O(1)` EC addition per step, exact offset tracking) with DP density $\theta_H = 1 / t_H$, $t_H = \max(2, \lfloor c_H \sqrt{N / S} \rfloor)$.
   - Online: scan tables `j = 0..r-1`, walking from $Q$ until hitting a DP (capped at `8 * t_H`); if stored, recover $k_{\text{rec}} = (k_{\text{dp}} - \Delta) \bmod N$ immediately (`0` false alarms). If uncovered on pass 1, rerandomize $Q^{(u)} = Q + [r_u]G$ and repeat until exact `[k_rec]G == Q` recovery.
2. **Additive-Walk Oechslin `K = 2` DP-Rainbow Table (`rainbow_dp`):**
   - Single table of `S` distinct final DP endpoints from `K = 2` colored DP-segments $P_0 \xrightarrow{F_0 \text{ to DP}_0} P_1 \xrightarrow{F_1 \text{ to DP}_1} P_2$ with segment length $t_R = \max(2, \lfloor c_R \sqrt{N / (2 S)} \rfloor)$.
   - Online: test color 1 first ($Q \xrightarrow{F_1} \text{DP}_1$, avg $t_R$ steps), then color 0 ($Q \xrightarrow{F_0} \text{DP}_0 \xrightarrow{F_1} \text{DP}_1$, avg $2 t_R$ steps). Because chains colliding in color 1 share the same final point $E = [k_E]G$, deduplicated endpoints preserve 100% exact offset recovery across both colors. Rerandomize $Q + [r_u]G$ on uncovered tail for 100% exact solve.
3. **Precomputed BSGS Baby-Step Table (`bsgs_precomp`):**
   - Offline: precompute `{[0]G, [1]G, ..., [S-1]G}` (`P = S`, storage `S`).
   - Online: giant steps $Q - [j S]G$ until match (`T_online ~ N / (2 S)`, `epsilon = 1.0`, $S T_{\text{online}} \approx N / 2$).
4. **Globally Smallest-`x` Coordinate-Biased Index Table (`small_x_index`):**
   - Offline: scan all $k \in \{1, \dots, N-1\}$ (`P = N - 1`, idealized strongest coordinate-biased index!) and store the exact `S` points with globally smallest affine $x([k]G)$ (`x <= B_max`).
   - Online: walk $Q + [j]G$ sequentially, checking the table whenever $x \le B_{\max}$, until hitting a stored point (`T_online ~ N / S`, `S * T_online ~ N`).
5. **Cold Single-Target Baseline (`cold_neg_rho_w16`):**
   - `W = 16` parallel `<-1>`-negation Pollard rho with DP table and full short-cycle escape (`P = 0`, `O(1)` memory, `T ~ sqrt(pi N / 4)`).
6. **Live `L`-Target Kuhn–Struik `<-1>`-Rho (`kuhn_struik_rho`):**
   - `W = 16` parallel `<-1>`-negation walkers cycling over unsolved targets $Q_1, \dots, Q_L$ with a signed Union-Find component graph linking colliding targets ($s_1 k_{t_1} - s_2 k_{t_2} \equiv a_2 - a_1 \pmod N$) and solving entire components upon any opposite-sign collision (`T_total ~ sqrt(pi L N / 2)`, `W_KS(L) ~ sqrt(N / L)` per target, `O(L)` RAM).

## 4. Panel Specifications

- **Panel 1 (Live Positive Control A — Sub-$\sqrt{N}$ Online Rainbow & Hellman Solvers, `32` Curves `12b..18b`):** At $S = \lceil N^{1/3} \rceil$, run `8` targets/curve (`256` targets total per solver = `768` verified solves across `rainbow_dp`, `hellman_dp`, and `cold_neg_rho_w16`). Record exact `100%` verification, direct 1-pass coverage $\epsilon$, online group ops, `ops30`, wall `ns`, OLS scaling slopes with `95%` CIs, online speedup over cold rho at `16b..18b`, and single-target total-work ratio $(P + T_{\text{online}}) / T_{\text{rho}}$.
- **Panel 2 (Core Cold Audit — `S` Tradeoff Sweep Across `4` Strategies, `32` Curves `12b..18b`):** For each curve and each $S \in \{\lceil N^{1/6} \rceil, \lceil N^{1/4} \rceil, \lceil N^{1/3} \rceil, \lceil N^{1/2} \rceil\}$ (`128` curve-storage cells), evaluate `hellman_dp`, `rainbow_dp`, `bsgs_precomp`, and `small_x_index` (`4` targets/cell = `2,048` verified solves). Verify `0` violations of $S T^2 = \Omega(\epsilon N)$, OLS slopes of $\log_2(S T^2 / \epsilon)$ vs $\log_2(N)$, BSGS & `small-x` $S T = \Theta(N)$ collapse, and single-target $P + T_{\text{online}}$ beating/losing counts vs cold `<-1>`-rho.
- **Panel 3 (Live `L`-Target Amortization vs Kuhn–Struik `<-1>`-Rho & `256`-Bit Wall):** Across `10` curves (`2` each at `14b..18b`) and $L \in \{1, 4, 16, 64, 256\}$ (`50` batches, `3,410` targets $\times 2$ arms = `6,820` verified solves), compare live amortized Rainbow `(P + L * T_on) / L` vs live `L`-target Kuhn–Struik `<-1>`-rho and independent single-target rho; compute exact `256`-bit (`secp256k1` / `P-256`) `AI-GGM` table for $S \in \{2^{32}, 2^{48}, 2^{64}, 2^{80}, 2^{85}, 2^{96}, 2^{128}\}$.
- **Panel 4 (Core Lean 4 `v4.34.1` Formalization):** `lean/AiGgmPrecomputationRainbow.lean`, zero external deps, `>= 80` constructive `0-sorry` theorems, `lake build < 15 s`, standard axioms only.

## 5. Invalidating & Censoring Conditions
- Any ECDLP solve failing `[k_rec]G == Q` or any curve failing prime-order `[N]G == O` verification invalidates Panels 1–3.
- Any `sorry`, custom axiom, `native_decide`, or theorem count `< 80` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
