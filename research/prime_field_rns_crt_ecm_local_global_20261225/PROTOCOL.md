# Protocol: Residue Number Systems (`RNS` / CRT Ring Splitting), Lenstra `ECM`, and Why Multi-Modular Parallelism Breaks Factoring & `E(Z/MZ)` DLP Yet Preserves `Omega(sqrt(p))` on Prime-Field `E(F_p)` (`PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225`)

- **Study ID:** `PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225`
- **Expspec ID:** `EXP-PRNS-001`
- **Branch:** `research/prime-rns-crt-ecm-local-global-20261225`
- **Base Commit:** `0f676a343`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` theorems, `0 sorry`), public synthetic composite moduli and synthetic prime-order curves only.

## 1. Research Questions

Lifting elliptic-curve arithmetic over a composite ring $\mathbb{Z}/M\mathbb{Z} \cong \prod_i \mathbb{Z}/q_i\mathbb{Z}$ unlocks two classic sub-$\sqrt{M}$ collapses: Lenstra's elliptic curve factoring method (`ECM`), which exploits non-invertible denominators $1 < \gcd(z, M) < M$ whenever $\#E(\mathbb{F}_{q_i})$ is smooth, and Chinese Remainder Theorem (`CRT`) splitting of $E(\mathbb{Z}/M\mathbb{Z})$ discrete logarithms into independent $E(\mathbb{F}_{q_i})$ sub-problems in $O(\sum_i \sqrt{q_i})$. We test rigorously why both multi-modular collapses succeed live over $\mathbb{Z}/M\mathbb{Z}$ yet fail completely on prime-field $E(\mathbb{F}_p)$:

- **Q1 (Positive Control A — Live Lenstra `ECM` Factorization over $\mathbb{Z}/M\mathbb{Z}$):** Does our zero-dependency Rust stage-1 Lenstra `ECM` engine recover exact nontrivial factors (`q_1 * q_2 == M`) on `24/24` (`100.0%`) composite moduli `M = q_1 * q_2` (`24b..44b`, balanced semiprimes and smooth-factor targets) with OLS log-log scaling slope strictly `< 0.35 << 0.50` in $\log_2(M)$ versus `~0.50` for odd trial division `[pcc:unverified]`?
- **Q2 (Positive Control B — Live Multi-Prime `E(Z/MZ)` CRT-Split DLP Collapse):** On `24` multi-prime composite curves $E(\mathbb{Z}/M\mathbb{Z})$ with $M = q_1 q_2 q_3$ (`q_i` primes `7b..11b`, `M` `21b..33b`, pairwise coprime prime orders $\#E(\mathbb{F}_{q_i})$), does CRT-splitting into independent $E(\mathbb{F}_{q_i})$ `W = 16` `<-1>`-rho sub-problems + exact CRT recombination verify `24/24` (`100.0%`) exact `[k_rec]G == Q mod M` with OLS slope `< 0.25 << 0.50` in $\log_2(M)$, beating unsplit `E(Z/MZ)` rho by `10x..500x+` `[pcc:unverified]`?
- **Q3 (Core Prime-Field `E(F_p)` Zero-Divisor Rigidity & Auxiliary-Modulus Non-Commutativity):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`), do `ECM`-style `[B!]P mod p` sweeps (`> 100,000` group steps) produce `0` nontrivial $\gcd(\text{denom}, p)$ splits, and across `280` `(curve, q)` pairs ($q \in \{11, 13, 17, 19, 23, 29, 31, 37, 41, 43\}$) do (a) naive integer reductions break the Weierstrass curve equation on `> 90%` (`~ (q-1)/q`) of `28,000` cold points, and (b) exact CRT-repaired curve lifts produce local discrete logs $k_q$ uncorrelated with $k \bmod N$ (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits, `0/28` CRT reconstructions recovering $k$) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks — Exact `RNS` Representation vs Native `F_p` Rho):** Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`, `4` seeds/curve = `112` solves), does replacing native $\mathbb{F}_p$ arithmetic inside $W = 16$ `<-1>`-rho with a `4`-prime Garner `RNS` basis preserve exact `1.0000x` group-op parity (`112/112` verified, identical `~0.50` scaling slope) while incurring a strict `> 3x` `fmul`/basis-extension overhead, with `0/28` cold recoveries from `rns_crt_local_lift_probe` `[pcc:unverified]`?
- **Q5 (Machine-Checked Formalization):** Can we formalize the exact CRT ring isomorphism, prime-field zero-divisor impossibility & `ECM` rigidity, $\bmod p$ wrap-around non-commutativity modulo any auxiliary $q \nmid p$, the CRT-split vs prime-field complexity dichotomy, and `RNS` basis-representation group-isomorphism invariance in zero-dependency core Lean 4 (`v4.34.1`, `>= 105` public theorems, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Live Lenstra `ECM` Factorization (`24` Composites `24b..44b`)

### 2.1 Composite Modulus Corpus (`24` Moduli)
Deterministically sampled from `SEEDS.json` (`panel1_ecm_moduli`) across bit-lengths:
`[24, 24, 26, 26, 28, 28, 30, 30, 32, 32, 34, 34, 36, 36, 38, 38, 40, 40, 42, 42, 44, 44, 44, 44]`.
Even-indexed moduli (`12` targets) are balanced semiprimes $M = q_1 q_2$ with $q_1 \in [0.60\sqrt{M}, 0.95\sqrt{M}]$; odd-indexed moduli (`12` targets) are smooth-factor / mildly asymmetric semiprimes $M = q_1 q_2$ with $q_1 \in [M^{0.34}, M^{0.46}]$ (ensuring both balanced and smooth-factor regimes are tested).

### 2.2 Stage-1 Lenstra `ECM` Engine & Reference
- **Zero-Dep Stage-1 `ECM`:** Short-Weierstrass arithmetic $y^2 = x^3 + a x + b \pmod M$ initialized from random $(x_0, y_0, a) \bmod M$ with $b = (y_0^2 - x_0^3 - a x_0) \bmod M$. Computes $[B_1!]P \bmod M$ by multiplying successively by prime powers $r^{e} \le B_1$, catching any non-invertible denominator $z$ with $1 < \gcd(z, M) < M$.
- **Strict Bounds:** Smoothness bound $B_1 \in [30, 450]$ scaled subexponentially with $\log_2 M$ and curve cap `max_curves = 100` so every modulus terminates deterministically well under `2 s` total wall time.
- **Reference:** Exact odd trial division up to $\lfloor \sqrt{M} \rfloor$ on identical `24` moduli (verified `q_1 * q_2 == M`) to measure the live $O(M^{1/2})$ baseline slope alongside `ECM`'s sub-`0.35` slope.

## 3. Panel 2: Positive Control B — Multi-Prime `E(Z/MZ)` CRT-Split DLP (`24` Curves `21b..33b`)

### 3.1 Multi-Prime Composite Curve Corpus (`24` Curves)
Deterministically sampled from `SEEDS.json` (`panel2_ezmz_curves`) across `6` tiers (`4` curves per tier):
`(7,7,7), (7,8,8), (8,8,9), (9,9,9), (9,10,10), (10,11,11)` bits for $(q_1, q_2, q_3)$, spanning $M = q_1 q_2 q_3 \in [21\text{b}, 33\text{b}]$.
Each component $E_i(\mathbb{F}_{q_i})$ has prime order $N_i = \#E_i(\mathbb{F}_{q_i})$ with pairwise distinct (hence coprime) $N_1, N_2, N_3$. Curve parameters $(A, B)$ and base point $G$ are lifted to $\mathbb{Z}/M\mathbb{Z}$ via exact CRT; secret $k \in [2, N_1 N_2 N_3 - 2]$ defines $Q = [k]G \bmod M$.

### 3.2 Matched Solvers on `E(Z/MZ)`
1. **`crt_split_ezmz_control`:** Projects $(E, G, Q)$ modulo $q_1, q_2, q_3$, runs $W = 16$ `<-1>`-rho independently on each $E(\mathbb{F}_{q_i})$ to recover $k_i = k \bmod N_i$, reconstructs $k_{\text{rec}} = \text{CRT}(k_1, k_2, k_3) \bmod (N_1 N_2 N_3)$, and verifies $[k_{\text{rec}}]G = Q \bmod M$.
2. **`unsplit_ezmz_rho`:** Runs blind $W = 16$ `<-1>`-rho directly on the unsplit cyclic group $E(\mathbb{Z}/M\mathbb{Z})$ of order $N_M = N_1 N_2 N_3$ (without factor knowledge), verifying $[k_{\text{rec}}]G = Q \bmod M$ on all `24/24` curves and measuring exact speedup ratios and OLS scaling slopes in $\log_2(M)$.

## 4. Panel 3: Cold Prime-Field `E(F_p)` Zero-Divisor Rigidity & Auxiliary-Modulus Non-Commutativity (`28` Curves `12b..18b`)

### 4.1 Cold Prime-Order Curve Corpus (`28` Curves)
Deterministically sampled from `SEEDS.json` (`panel3_fp_curves`): `4` prime-order curves at each bit length $b \in \{12, 13, 14, 15, 16, 17, 18\}$ (`28` curves), each ordinary ($N = \#E(\mathbb{F}_p)$ prime, $N \ne p$, $j \notin \{0, 1728\}$).

### 4.2 Sub-Panel 3A: Zero-Divisor Rigidity
Run `28` `ECM`-style `[B!]P mod p` sweeps (`B1 = 100`, `16` curves/points per prime `p`, `> 100,000` group steps total) using the exact Panel 1 Weierstrass `gcd(denom, p)` routine. Audit total group steps, total modular inversions, and nontrivial split count (`1 < gcd(denom, p) < p`).

### 4.3 Sub-Panel 3B: Auxiliary-Modulus `q != p` Non-Commutativity & Zero Leakage
Across all `28` curves and `10` auxiliary primes $q \in \{11, 13, 17, 19, 23, 29, 31, 37, 41, 43\}$ (`280` `(curve, q)` pairs):
- **Probe 1 (Naive Integer Reduction):** Sample `100` cold points $Q_j = [k_j]G$ per `(curve, q)` pair (`28,000` points total) and measure the exact fraction where $(y(Q_j)\bmod q)^2 \not\equiv (x(Q_j)\bmod q)^3 + (A\bmod q)(x(Q_j)\bmod q) + (B\bmod q) \pmod q$.
- **Probe 2 (Exact CRT-Repaired Curve Lift):** For `100` valid nonsingular cold trials per `(curve, q)` pair (`28,000` exact local dlogs where $Q_{\text{lift}} \in \langle G_{\text{lift}} \rangle$ on $E_{\text{lift}}(\mathbb{F}_q)$), construct $(A_{\text{lift}}, B_{\text{lift}}, G_{\text{lift}}, Q_{\text{lift}}) \in \mathbb{Z}^6$ satisfying BOTH exact reduction to $(A, B, G, Q) \bmod p$ AND exact curve membership of both $G_{\text{lift}}, Q_{\text{lift}}$ on $E_{\text{lift}}(\mathbb{F}_q)$. Solve exact local $k_q \in [0, \text{ord}(G_q) - 1]$, compute ROC-AUC of $k_q/\text{ord}(G_q)$ predicting $k \ge N/2$ (and parity `k & 1`), compute Miller–Madow bias-corrected mutual information `MI_bc` in bits, and attempt full multi-prime CRT reconstruction of $k$ across all `10` auxiliary primes for each of the `28` curves (`rns_crt_local_lift_probe`).

## 5. Panel 4: End-to-End Live Benchmarks (`28` Prime-Order `E(F_p)` Curves x `4` Seeds = `112` Solves)

Compare all five arms on identical seeded instances:
1. `crt_split_ezmz_control` (`24` composite `E(Z/MZ)` curves, `24/24` verified),
2. `ecm_factorization_control` (`24` composite `M = q_1 q_2`, `24/24` verified),
3. `pollard_rho_w16_neg_fp` (`28` prime-field curves $\times$ `4` seeds = `112` solves, $W = 16$ `<-1>`-rho, `112/112` verified),
4. `rns_arith_rho_w16_fp` (exact `4`-prime Garner `RNS` basis `{1009, 1013, 1019, 1021}` inside the identical $W = 16$ `<-1>`-rho walk on all `112` targets -> exact `1.0000x` group-op parity, strict `> 3x` `fmul`/basis-extension overhead, identical `~0.50` scaling slope),
5. `rns_crt_local_lift_probe` (`28` prime-field curves -> `0/28` cold recoveries).

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

- File: `lean/RnsCrtEcmLocalGlobalWall.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 105` public theorems, `0 sorry`, standard axioms only (`#print axioms` checked).
- Formally certifies: (1) exact 2-prime and 3-prime CRT ring isomorphism & constructive Bézout reconstruction, (2) prime-field zero-divisor impossibility & `ECM` rigidity vs composite zero-divisor factor extraction, (3) $\bmod p$ wrap-around non-commutativity modulo any auxiliary $q \nmid p$ & non-existence of ring homomorphisms $\mathbb{Z}/p\mathbb{Z} \to \mathbb{Z}/q\mathbb{Z}$, (4) CRT-split vs prime-field complexity dichotomy (`(a + b)^2 < a^2 b^2`, `(a + b + c)^2 < a^2 b^2 c^2`), and (5) `RNS` basis-representation group-isomorphism & step-count invariance with strict channel overhead.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 `ECM` failure to factor `24/24` composites (`q_1 * q_2 != M`) invalidates Panel 1.
- Any Panel 2 `E(Z/MZ)` CRT-split or unsplit rho solve failing `[k_rec]G == Q mod M` invalidates Panel 2.
- Any Panel 3A nontrivial $\gcd(\text{denom}, p)$ on prime $p$ or any CRT-repaired lift failing mod-$p$ or mod-$q$ curve equations invalidates Panel 3.
- Any Panel 4 `pollard_rho_w16_neg_fp` or `rns_arith_rho_w16_fp` solve failing `[k_rec]G == Q` or breaking `1.0000x` exact group-op parity invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or `< 105` theorem count invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
