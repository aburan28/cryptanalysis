# Protocol: Silverman's `Xedni` Calculus, JKSSST Coefficient Blowup & Generic Rank-`r` Independence Wall, & Mestre–Nagao Filtering on Cold Prime-Order `E(F_p)` (`PRIME-SILVERMAN-XEDNI-CALCULUS-HEIGHT-RANK-WALL-20261225`)

- **Study ID:** `PRIME-SILVERMAN-XEDNI-CALCULUS-HEIGHT-RANK-WALL-20261225`
- **Expspec ID:** `EXP-PXED-001`
- **Branch:** `research/prime-silverman-xedni-height-rank-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) with arbitrary-precision signed `BigInt` arithmetic and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` theorems, `0 sorry`), public synthetic prime-order curves and textbook LMFDB curves (`11a1`, `37a1`, `389a1`, `5077a1`) only.

## 1. Research Questions

Silverman's `Xedni` calculus (`1999`) reverses standard index calculus by choosing $r$ points $P_1, \dots, P_r \in E(\mathbb{F}_p)$ ($P_i = [u_i]G + [v_i]Q$) first, lifting them to small integer points $\tilde{P}_i = (X_i, Y_i) \in \mathbb{Z}^2$, and solving for a global elliptic curve $E_{\text{lift}} / \mathbb{Q}$ passing through all $r$ lifted points with $E_{\text{lift}} \bmod p \equiv E(\mathbb{F}_p)$, hoping for a nontrivial Mordell–Weil dependence $\sum_{i=1}^r m_i \tilde{P}_i = \mathcal{O}$ in $E_{\text{lift}}(\mathbb{Q})$. Jacobson–Koblitz–Silverman–Stein–Teske (`JKSSST`, `2000`) analyzed why this approach stalls on cold prime-order curves. We test five tightly linked questions:

- **Q1 (Panel 1 — Positive Control A: Exact `4`-Point `Xedni` Lifter & Planted Dependent-Lift `O(1)` Recovery):** Does our zero-dependency `BigInt` general-Weierstrass `Xedni` `4`-point solver achieve `100.0%` (`280/280`) exact integer lift parity (`E_lift(X_i, Y_i) == 0` in $\mathbb{Z}$ for all $i=1..4$ AND `E_lift mod p == E(F_p)`) across `28` cold curves (`12b..18b`), AND recover **`28/28` (`100.0%`)** exact `[k_rec]G == Q` discrete logs in `O(1)` scaling (`OLS < 0.10 << 0.50`) on planted small-height dependent lifts derived from rank-`1` LMFDB curve `37a1` `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B: Exact Mestre–Nagao Sum Calibration on LMFDB `r = 0, 1, 2, 3` Curves):** Does our zero-dependency Mestre–Nagao sum $S(E, B) = \sum_{q \le B,\; q\text{ good}} (1 - (q - 1)/\#E(\mathbb{F}_q)) \ln q = \sum_{q \le B,\; q\text{ good}} (-a_q + 2)/\#E(\mathbb{F}_q) \ln q$ strictly order LMFDB `11a1` ($r = 0$), `37a1` ($r = 1$), `389a1` ($r = 2$), and `5077a1` ($r = 3$) monotonically across $B \in \{100, 250, 500\}$ `[pcc:unverified]`?
- **Q3 (Panel 3 — Core Cold `E(F_p)` JKSSST Double Obstruction & Mestre–Nagao Filtering):** Across `28` cold prime-order curves (`12b..18b`, `4` per bit-length, `280` exact `r = 4` lifts + `28` LLL-reduced `r = 5` plane-cubic lifts):
  - **3A (Height & Discriminant Blowup):** Do `log_2(max |a_i|)` and `log_2 |Delta(E_lift)|` grow strictly linearly with $b = \log_2 p$ with $\log_2 |\Delta(E_{\text{lift}})| / \log_2 p \gg 4.0$ (`100%` of lifts), demonstrating the exact JKSSST coefficient/discriminant height explosion `[pcc:unverified]`?
  - **3B (Multi-Prime Certified `Z`-Linear Independence):** Across all `280` cold `Xedni` lifts and all `(7^4 - 1)/2 = 1,200` canonical nontrivial vectors $m \in [-3, 3]^4 \setminus \{0\}$ (`336,000` candidate relations total) reduced modulo `8` good auxiliary primes $q_1, \dots, q_8$, do **`0 / 336,000`** (`0/280` lifts, `0/28` curves) survive as global Mordell–Weil relations—certifying generic `Z`-linear independence ($\operatorname{rank}(E_{\text{lift}}) \ge 4$) in direct contrast to `100.0%` detection on Panel 1 planted lifts `[pcc:unverified]`?
  - **3C (Mestre–Nagao Rank Bias & Filtering):** Are cold `Xedni` lifts automatically biased toward high rank (`S(E_lift, B = 200) > 0`, consistent with `r >= 3..4`), and does filtering for lowest `S(E_lift, 200)` still yield `0/28` cold relations `[pcc:unverified]`?
- **Q4 (Panel 4 — Head-to-Head End-to-End Live Benchmarks):** On `28` curves (`12b..18b`), how do `planted_xedni_dep_control` (`28/28`, `O(1)`), `cold_pollard_rho_w16_neg` (`28 x 4 = 112/112` verified, `OLS ~ 0.50`, `O(1)` RAM), `cold_xedni_4pt_probe` (`0/28`), and `cold_xedni_mestre_filtered_probe` (`0/28`) compare in verified recovery rate, exact arithmetic cost, wall time, and scaling exponent `[pcc:unverified]`?
- **Q5 (Panel 5 — Core Lean 4 Formalization):** Can we constructively prove `>= 105` theorems (`0 sorry`, zero external deps, `leanprover/lean4:v4.34.1`, `< 15 s` build) certifying `Xedni` global-to-mod-`p` relation soundness, good-prime local-obstruction witness soundness, `Z`-linear independence zero-relation obstruction, general-Weierstrass discriminant weight-`12` scaling (`Delta(u a_1, u^2 a_2, u^3 a_3, u^4 a_4, u^6 a_6) = u^12 Delta`), and Mestre–Nagao sign/monotonicity algebra `[pcc:unverified]`?

## 2. Corpus & Mathematical Specification

### 2.1 Cold Prime-Order Curve Corpus (`28` Curves, `12b..18b`)
Deterministically sampled from `SEEDS.json` (`cold_curve_gen`) across bit-lengths `12, 13, 14, 15, 16, 17, 18` (`4` distinct curves per bit-length = `28` curves). Each curve $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ satisfies:
- $p$ prime with exact bit-length $b$ ($2^{b-1} \le p < 2^b$, $p > 3$),
- Non-singular ($4A^3 + 27B^2 \not\equiv 0 \pmod p$), non-special $j$-invariant ($A \not\equiv 0, B \not\equiv 0 \pmod p$),
- Strictly prime group order $N = \#E(\mathbb{F}_p)$ with $N \ne p$ (non-anomalous), verified by exact point counting and primality proof,
- Generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ and scalar-blind target $Q = [k_{\text{secret}}] G$ with $k_{\text{secret}} \in [2, N-2]$.

### 2.2 Panel 1: Exact `Xedni` `4`-Point Global Curve Lifter & Planted `37a1` Control
- **Exact `4`-Point General-Weierstrass Solver:** Given $E: y^2 = x^3 + A x + B \pmod p$ and `4` distinct points $P_i = (x_i, y_i) \in E(\mathbb{F}_p)$ lifted to small integers $(X_i, Y_i) \in \mathbb{Z}^2$ with $(X_i, Y_i) \equiv (x_i, y_i) \pmod p$, parameterize $a_1 = p u_1, a_2 = p u_2, a_3 = p u_3, a_4 = A + p u_4, a_6 = B + p u_6$ ($u_k \in \mathbb{Z}$).
  - Define exact integer residuals $R_i = (X_i^3 + A X_i + B - Y_i^2)/p \in \mathbb{Z}$.
  - Eliminate $u_6$ using row `1` to form a `3 x 4` integer linear system $M_3 (u_1, u_2, u_3, u_4)^T = \Delta R$.
  - Compute the exact lower-triangular column Hermite Normal Form $M_3 U = [L \mid 0]$ via unimodular `BigInt` column operations (giving both the exact integer particular solution $u^{(0)}$ when divisible and the exact primitive integer kernel vector $v \in \mathbb{Z}^5$). If a local divisor obstructs integrality on the initial centered lift $(-p/2, p/2)^2$, shift $X_4 \leftarrow X_4 + s p$ ($s = \pm 1, \pm 2, \dots$, preserving $(X_4, Y_4) \bmod p = P_4$) until an exact integer solution $u^{(0)} \in \mathbb{Z}^5$ exists.
  - Perform exact 1D lattice minimization over $a(t) = a^{(0)} + t p v$ ($t \in \mathbb{Z}$) to minimize coefficient norm $\|a(t)\|_2$, and assert BOTH `E_lift(X_i, Y_i) == 0` in $\mathbb{Z}$ for all $i=1..4$ AND `a_1, a_2, a_3 == 0 mod p, a_4 == A mod p, a_6 == B mod p` AND $\Delta(E_{\text{lift}}) \ne 0$.
- **Planted Dependent-Lift Control (`28` Prime-Order Reductions of `37a1`, `12b..18b`):**
  - Use the exact short-Weierstrass integral model of rank-`1` LMFDB `37a1` ($y^2 + y = x^3 - x$ scaled by $(X, Y) = (4x, 8y + 4)$): $E_{37a1}^{\text{short}}: Y^2 = X^3 - 16 X + 16$ ($\Delta = 2^{12} \cdot 37 = 151,552$, good at all odd primes $p \ne 37$).
  - Sample `28` primes (`4` per bit-length `12..18`) where $N = \#E_{37a1}^{\text{short}}(\mathbb{F}_p)$ is strictly prime ($N \ne p$).
  - Set $G = (0, 4) \bmod p$, pick random $k_{\text{secret}} \in [2, N-2]$, $Q = [k_{\text{secret}}]G$, and plant $P_1, P_2, P_3, P_4$ as mod-$p$ reductions of the exact dependent integer points $\tilde{P}_1 = (0, 4) = [1]G$, $\tilde{P}_2 = (4, 4) = [2]G$, $\tilde{P}_3 = (-4, 4) = [-3]G$ (collinear: $\tilde{P}_1 + \tilde{P}_2 + \tilde{P}_3 = \mathcal{O}$), $\tilde{P}_4 = (8, 20) = [-4]G$ with blinded $(u_i, v_i)$ satisfying $P_i = [u_i]G + [v_i]Q$.
  - Feed ONLY `(p, A mod p, B mod p, G, Q, {(P_i, u_i, v_i)})` (never $k_{\text{secret}}$ and never the global model!) to the exact `Xedni` `4`-point solver, run the exact same multi-prime (`8` good primes) relation detector over canonical $m \in [-3, 3]^4 \setminus \{0\}$, verify $\sum m_i \tilde{P}_i = \mathcal{O}$ **exactly in $E_{\text{lift}}(\mathbb{Q})$**, solve $k_{\text{rec}} = -(\sum m_i u_i)(\sum m_i v_i)^{-1} \bmod N$, and verify `[k_rec]G == Q`.

### 2.3 Panel 2: Exact Mestre–Nagao Sum Calibration (`11a1`, `37a1`, `389a1`, `5077a1`)
- Evaluate exact $S(E, B) = \sum_{q \le B,\; q \text{ good}} (1 - (q - 1)/\#E(\mathbb{F}_q)) \ln q = \sum_{q \le B,\; q \text{ good}} (-a_q + 2)/\#E(\mathbb{F}_q) \ln q$ (and pure Nagao $S_{\text{Nagao}}(E, B) = \sum (-a_q/\#E(\mathbb{F}_q)) \ln q$) for $B \in \{100, 250, 500\}$ on:
  - `11a1` ($r = 0$): $y^2 + y = x^3 - x^2 - 10x - 20$ ($\Delta = -11^5 = -161,051$),
  - `37a1` ($r = 1$): $y^2 + y = x^3 - x$ ($\Delta = 37$),
  - `389a1` ($r = 2$): $y^2 + y = x^3 + x^2 - 2x$ ($\Delta = 389$),
  - `5077a1` ($r = 3$): $y^2 + y = x^3 - 7x + 6$ ($\Delta = 5077$).
- Verify exact parity between the two algebraic forms of $S(E, B)$ and strict monotonic rank ordering $S(11a1) < S(37a1) < S(389a1) < S(5077a1)$ at all three bounds $B \in \{100, 250, 500\}$.

### 2.4 Panel 3: Cold JKSSST Height Explosion, Multi-Prime Independence & Mestre–Nagao Distribution
- **3A (Height Explosion):** Measure exact bit-lengths $\log_2(\max |a_i|)$ and $\log_2 |\Delta(E_{\text{lift}})|$ across all `280` cold `r = 4` Weierstrass lifts (`10` lifts per curve across `28` curves `12b..18b`) plus `28` LLL-reduced `r = 5` general plane-cubic lifts (`1` per curve, exact 5D integer LLL on the kernel of the `5 x 10` linear lift system satisfying $C(X_i, Y_i) = 0$ in $\mathbb{Z}$ for $i=1..5$ and $C \bmod p \equiv Y^2 - X^3 - A X - B$). Fit OLS slopes of $\log_2(\max |a_i|)$ and $\log_2 |\Delta(E_{\text{lift}})|$ against $b = \log_2 p$.
- **3B (Multi-Prime Certified `Z`-Linear Independence):** For all `280` cold `r = 4` lifts, select `8` good auxiliary primes $q_1, \dots, q_8 \ge 101$ ($q_j \ne p$, $q_j \nmid \Delta(E_{\text{lift}})$). Test all `(7^4 - 1)/2 = 1,200` canonical nontrivial vectors $m \in [-3, 3]^4 \setminus \{0\}$ (`336,000` candidate relations total) via exact general-Weierstrass EC arithmetic in $E_{\text{lift}}(\mathbb{F}_{q_j})$. Record exact survivor counts after `1, 2, ..., 8` primes and exact certified non-relation counts.
- **3C (Mestre–Nagao Distribution & Filtering):** Compute $S(E_{\text{lift}}, B = 200)$ across all `280` cold `Xedni` lifts and compare against the calibrated `11a1..5077a1` benchmarks at $B = 200$. Filter each curve's `20`-lift pool (`10` primary + `10` extra = `560` total exact lifts) for the minimum-$S(E_{\text{lift}}, 200)$ curve and re-run multi-prime relation search up to $m \in [-4, 4]^4 \setminus \{0\}$ (`3,280` canonical vectors per filtered lift = `91,840` extra candidate relations).

### 2.5 Panel 4: Head-to-Head End-to-End Live Benchmarks (`28` Curves `12b..18b`)
Compare four arms with `100%` `[k_rec]G == Q` verification on every claimed recovery:
1. `planted_xedni_dep_control` (`28` planted `37a1` curves, `12b..18b`),
2. `cold_pollard_rho_w16_neg` (`28` cold curves $\times$ `4` deterministic targets/seeds = `112` runs, Teske $W = 16$ adding walk with negation canonicalization, $O(1)$ RAM),
3. `cold_xedni_4pt_probe` (`28` cold curves $\times$ `10` lifts = `280` exact lifts, `336,000` candidate relations),
4. `cold_xedni_mestre_filtered_probe` (`28` cold curves $\times$ `20`-lift Mestre–Nagao minimum-$S$ filter, `91,840` candidate relations in `[-4, 4]^4 \ {0}`).

### 2.6 Panel 5: Zero-Dependency Core Lean 4 Formalization
- File: `lean/SilvermanXedniHeightRankWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 105` theorems, `0 sorry`, `< 15 s` build, standard axioms only).
- Machine-checks: (1) `Xedni` global-to-mod-`p` relation soundness & uniqueness, (2) good-prime local-obstruction witness soundness & finite-box certification, (3) `Z`-linear independence zero-relation obstruction (`gcd(0, N) = N != 1`), (4) exact general-Weierstrass invariants `b_2, b_4, b_6, b_8, c_4, c_6, Delta`, weight-`12` scaling `Delta_scaled = u^12 * Delta`, `1728 * Delta = c_4^3 - c_6^2`, and LMFDB `11a1/37a1/389a1/5077a1` evaluations, and (5) lift congruence invariance & Mestre–Nagao numerator/monotonicity algebra.

## 3. Invalidating & Censoring Conditions
- Any Panel 1 `Xedni` lift failing `E_lift(X_i, Y_i) == 0` in $\mathbb{Z}$ or `E_lift mod p == E(F_p)`, or any planted `37a1` control failing `[k_rec]G == Q`, invalidates Panel 1.
- Any failure of monotonic ordering `S(11a1) < S(37a1) < S(389a1) < S(5077a1)` at $B \in \{100, 250, 500\}$ invalidates Panel 2.
- Any discrepancy between `BigInt` exact rational arithmetic and mod-$q$ reduction on `E_lift` invalidates Panel 3.
- Any `cold_pollard_rho_w16_neg` solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
