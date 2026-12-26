# Protocol: Multiparty Threshold Shamir / Feldman / Pedersen VSS & DKG vs. Cold Prime-Field `E(F_p)` ECDLP (`PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225`)

- **Study ID:** `PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225`
- **Expspec ID:** `EXP-PTHS-001`
- **Wave:** `91A`
- **Branch:** `research/prime-threshold-shamir-feldman-dkg-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Question

Shamir $(t, n)$ threshold secret sharing with Feldman/Pedersen verifiable secret sharing (`VSS`) and threshold distributed key generation (`DKG`) reconstructs a secret $k \in \mathbb{Z}/N\mathbb{Z}$ in $O(t^2)$ ($O(1)$ in $\log N$) Lagrange interpolation from any $t$ valid shares while publishing $t$ elliptic-curve commitments $C_j = [a_j]G \in E(\mathbb{F}_p)$ with $C_0 = [k]G = Q$. Does holding $t - 1$ valid shares **plus** all $t$ public Feldman commitments $C_0, \dots, C_{t-1}$ (or threshold `DKG` partial-key algebraic structure on $E(\mathbb{F}_p)$) yield **any** sub-rho advantage over bare $(G, Q)$ prime-field $E(\mathbb{F}_p)$ ECDLP `[pcc:unverified]`?

We decompose this into five pre-registered panels covering positive controls (exact $t$-share reconstruction, active degree-drop fault, biased top-coefficient `O(N^{1/4})` Kangaroo collapse), the core $(t-1)$-share + Feldman transcript simulator reduction and zero-leakage audit across `28,000` cold transcripts, a 5-arm end-to-end live solver comparison on `28` cold prime-order curves (`12b..18b`), and a zero-dependency Lean 4 formalization (`>= 120` constructive theorems, `0 sorry`).

## 2. Panel 1: Exact `t`-Share Shamir + Feldman & Pedersen VSS Positive Control A (`24` Prime-Order Curves, `12b..22b`)

- **Corpus (`24` curves):** `4` distinct non-anomalous strictly prime-order Weierstrass curves $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ (`#E(F_p) = N` prime, $N \ne p$) at each of `6` bit-lengths $b \in \{12, 14, 16, 18, 20, 22\}$, frozen in `SEEDS.json`.
- **Thresholds:** $(t, n) \in \{(2, 3), (3, 5), (4, 7), (5, 9)\}$ (`4` configurations $\times$ `24` curves $\times$ `4` trials = `384` VSS trials).
- **Feldman VSS & `O(t^2)` Lagrange Reconstruction:**
  - Sample $k \in [1, N-1]$ and degree-$(t-1)$ polynomial $f(x) = k + \sum_{j=1}^{t-1} a_j x^j \bmod N$ with $a_{t-1} \ne 0$.
  - Publish $C_j = [a_j]G$ ($C_0 = Q = [k]G$) and shares $(i, y_i = f(i) \bmod N)$ for $i = 1, \dots, n$.
  - Verify Feldman check $[y_i]G = \sum_{j=0}^{t-1} [i^j \bmod N] C_j$ on all $n$ honest shares (`100%` pass) and reject corrupted share $y_i + 1 \bmod N$ (`100%` rejection).
  - Reconstruct $k_{\text{rec}} = \sum_{i \in S} \lambda_i y_i \bmod N$ from a $t$-subset $S \subset \{1, \dots, n\}$ in $O(t^2)$ modular operations; verify $k_{\text{rec}} = k$ and $[k_{\text{rec}}]G = Q$ (`100%` exact).
  - Measure matched $W = 16$ cycle-free Pollard $\rho$ on the same `24` curves (`12b..22b`, `4` targets/curve = `96` solves) and confirm Lagrange $O(t^2)$ OLS exponent $\approx 0.00$ in $\log_2 N$, beating Pollard $\rho$ by $> 100\times$ at `22b` `[pcc:unverified]`.
- **Pedersen VSS & Trapdoor Equivocation vs. Binding Control:**
  - Sample $s \in [2, N-1]$, set $H = [s]G$, sample blinding polynomial $g(x) = r_0 + \sum_{j=1}^{t-1} b_j x^j \bmod N$, publish $D_j = [a_j]G + [b_j]H$.
  - Verify $[f(i)]G + [g(i)]H = \sum_{j=0}^{t-1} [i^j \bmod N] D_j$ on `100%` of honest shares.
  - With known trapdoor $s$, forge an opening $(k', r_0')$ for arbitrary $k' \ne k$ via $r_0' = r_0 + (k - k') s^{-1} \bmod N$ in $O(1)$ (`[k']G + [r_0']H = D_0`, `100%` exact), and verify discrete-log binding extraction $s_{\text{rec}} = (k' - k)(r_0 - r_0')^{-1} \bmod N = s$ (`100%` exact).

## 3. Panel 2: Active Fault / Degree-Drop / Biased-Coefficient Collapse Positive Control B (`24` Curves, `12b..22b`)

Across all `24` prime-order curves (`12b..22b`, `4` trials/curve = `96` trials per control):
1. **Dealer Degree-Drop Fault ($a_{t-1} = 0$, $C_{t-1} = \mathcal{O}$):** For $(t, n) \in \{(3, 5), (4, 7), (5, 9)\}$, the dealer sets $a_{t-1} = 0$. Given only $t - 1$ shares, exact degree-$(t-2)$ Lagrange interpolation recovers $k$ in $O((t-1)^2)$ with `100%` (`96/96`) verified `[k_rec]G == Q` `[pcc:unverified]`.
2. **Biased Top-Coefficient / Small-Window Mask ($0 \le a_{t-1} < W = \lfloor \sqrt{N} \rfloor$):** Holding $t - 1$ shares $\{(x_r, y_r)\}_{r=1}^{t-1}$ and $Q = C_0$, the exact 1-DOF affine reduction $k = k_0 + c \cdot a_{t-1} \bmod N$ (where $k_0 = p_{t-2}(0)$ and $c = \prod_{r=1}^{t-1} (-x_r) \bmod N$) yields the interval ECDLP $Q - [k_0]G = [a_{t-1}]([c]G)$ over $[0, W)$. Live Pollard Kangaroo solves `100%` (`96/96`) of instances in $O(\sqrt{W}) = O(N^{1/4})$ group operations with OLS slope $\approx 0.25$ vs. $\approx 0.50$ Pollard $\rho$ `[pcc:unverified]`.

## 4. Panel 3: Core Cold `(t-1)`-Share + Full Feldman Transcript Simulator Equivalence & Zero-Leakage Wall (`28` Curves `12b..18b`, `28,000` Transcripts)

- **Corpus (`28` cold curves):** `4` distinct non-anomalous strictly prime-order curves $E(\mathbb{F}_p)$ at each of `7` bit-lengths $b \in \{12, 13, 14, 15, 16, 17, 18\}$, frozen in `SEEDS.json`. `1,000` independent cold transcripts per curve (`250` per threshold $(t,n) \in \{(2,3),(3,5),(4,7),(5,9)\}$) = `28,000` transcripts total.
- **Panel 3A (Exact `(t-1)`-Share Simulator Identity):** Given ONLY $(G, Q)$ and the $t - 1$ shares $\{(x_r, y_r)\}_{r=1}^{t-1}$ (zero knowledge of $k, a_1, \dots, a_{t-1}$), construct $f_0(x) = \sum_{j=0}^{t-1} a_j^{(0)} x^j$ ($f_0(0) = 0, f_0(x_r) = y_r$) and $L_0(x) = \prod_{r=1}^{t-1} \frac{x - x_r}{-x_r} = \sum_{j=0}^{t-1} \ell_j x^j$ ($L_0(0) = 1, L_0(x_r) = 0$). Verify `C_j == [a_j^{(0)}]G + [ell_j]Q` for ALL $j = 0, \dots, t - 1$ on **`28,000 / 28,000` (`100.0%`)** of transcripts.
- **Panel 3B (Zero Information Leakage Audit):** Across all `28,000` cold transcripts, compute ROC-AUC and Miller–Madow bias-corrected mutual information `MI_bc` (16-bin quantization, in bits) between secret $k$ (`LSB(k)` and `MSB(k)`) and: (i) $(t-1)$-share sum, (ii) Feldman commitment $x$-coordinate aggregate $\sum_{j=1}^{t-1} x(C_j) \bmod p$, and (iii) simulator offset $a_1^{(0)}$, contrasted sharply against the $t$-share Lagrange parity positive control (`AUC = 1.000`, `MI_bc ~ 1.000` bit) `[pcc:unverified]`.
- **Panel 3C (Pedersen ZK Simulation & `m`-of-`m` Additive DKG Split):**
  - Verify Pedersen simulator identity $D_j = [a_j^{(0)}]G + [b_j^{(0)}]H + [\ell_j]D_0$ on `2,800` transcripts (`100/curve`, `100.0%` exact).
  - For $m \in \{2, 3, 5, 8\}$ (`2,800` instances across `28` curves), split $k = \sum_{r=1}^m k_r \bmod N$ with $Q_r = [k_r]G$, reveal $m - 1$ shares, and verify exact algebraic collapse $Q_m = Q - \sum_{r=1}^{m-1} [k_r]G = [k_m]G$ (`100.0%`) with zero leakage (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits) `[pcc:unverified]`.

## 5. Panel 4: End-to-End Live 5-Arm Benchmarks (`28` Cold Prime-Order Curves, `12b..18b`)

On the exact same `28` cold prime-order curves (`12b..18b`, `4` scalar-blind targets/curve = `112` targets for Arms 1–4, `28` curves for Arm 5):
1. `shamir_t_share_lagrange_o1`: `112/112` verified, $O(t^2)$ modular ops, OLS $\approx 0.00$.
2. `biased_top_coeff_tminus1_kangaroo`: `112/112` verified, $a_{t-1} < \lfloor \sqrt{N} \rfloor$, live Pollard Kangaroo, OLS $\approx 0.25$ (strictly sub-rho).
3. `cold_ec_pollard_rho_w16_neg`: `112/112` verified, $W = 16$ cycle-free negation-map Pollard $\rho$, $O(\sqrt{N})$, $O(1)$ RAM, OLS $\approx 0.50$.
4. `cold_tminus1_feldman_augmented_rho`: `112/112` verified, $W = 16$ negation-map Pollard $\rho$ whose stepping table explicitly mixes the public Feldman commitments $C_1, \dots, C_{t-1}$ tracked via exact simulator linear coordinates $(a_j^{(0)}, \ell_j)$; tests whether Feldman commitment structure gives any sub-rho speedup over bare $(G, Q)$ (`ratio ~ 1.0x`, `|Welch Z|` small, OLS $\approx 0.50$).
5. `cold_tminus1_lagrange_extrapolation_probe`: `0/28` solves (direct $(t-1)$-share Lagrange extrapolation on cold transcripts with $a_{t-1} \ne 0$).

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 120` Public Theorems)

File: `lean/ThresholdShamirFeldmanDkgEcWall.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`. Formalizes Lagrange basis identities, interpolation uniqueness, Shamir $(t-1)$-share bijection/equivocation, Feldman commitment simulator reduction, Pedersen trapdoor vs. discrete-log binding, additive DKG split collapse, degree-drop & biased-$a_{t-1}$ `O(sqrt(W))` interval reduction, generic $\Omega(\sqrt{N})$ square-root wall, and `2^256` secp256k1 arithmetic certification.

## 7. Invalidating & Censoring Conditions

- Any honest Feldman or Pedersen VSS verification failure, or any corrupted share passing verification, invalidates Panel 1.
- Any failure of degree-drop or biased-$a_{t-1}$ Kangaroo positive controls (`< 100%` verified `[k_rec]G == Q`) invalidates Panel 2.
- Any mismatch in the `28,000` Feldman simulator identities (`< 100.0%`) or `t`-share positive-control leakage (`AUC < 0.999`) invalidates Panel 3.
- Any unverified solve (`[k_rec]G != Q`) in Arms 1–4 of Panel 4 invalidates Panel 4.
- Any `sorry`, custom axiom, `Classical.choice` leakage, `< 120` public theorems, or build failure invalidates Panel 5.
