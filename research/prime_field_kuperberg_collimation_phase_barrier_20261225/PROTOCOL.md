# Protocol: Prime-Field `E(F_p)` Kuperberg Subexponential Phase-Collimation Sieve Dequantization Obstruction & Multi-Level Bit-Cancellation Barrier (`PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225`)

- **Study ID:** `PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225`
- **Expspec ID:** `EXP-PKCP-001`
- **Branch:** `research/prime-kuperberg-collimation-phase-barrier-20261225`
- **Base Commit:** `e02d4cd259`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, Z-score, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` constructive theorems, `0 sorry`), public synthetic curves only.

## 1. Research Questions

Kuperberg's Dihedral Hidden Subgroup Problem (DHSP) sieve solves abelian hidden-shift problems over $\mathbb{Z}/2^b\mathbb{Z}$ in **subexponential $2^{O(\sqrt{\log N})}$** time by iteratively pairing quantum phase-labelled coset states $|\psi_{b_1}\rangle \otimes |\psi_{b_2}\rangle$ whose classical labels match on $m \approx \sqrt{b}$ least-significant bits ($b_1 \equiv \pm b_2 \pmod{2^m}$), cancelling $m$ bits per sieve level via CNOT + Born-rule measurement ($b_{\text{new}} = b_1 \pm b_2$) until the target state $|\psi_{2^{b-1}}\rangle = (|0\rangle + (-1)^{s \bmod 2}|1\rangle)/\sqrt{2}$ is collimated and Hadamard-measured. Analogously, Wagner's classical generalized birthday `4`-tree solves modular `4`-sum over $\mathbb{Z}/2^b\mathbb{Z}$ in **$O(N^{1/3})$** time because Level-1 bit-cancellation ($a_1 + a_2 \equiv 0 \pmod{2^m}$) is **100% inherited** into Level 2.

We test rigorously whether **either** natural classical dequantization of Kuperberg's phase-collimation sieve can transfer to prime-order elliptic-curve discrete logarithms $E(\mathbb{F}_p)$ ($N = \#E(\mathbb{F}_p)$ odd prime):

- **Q1 (Positive Controls — Live Subexponential Kuperberg Sieve & Classical Wagner `4`-Tree):**
  1. Does an exact complex-amplitude single-qubit CNOT + Born-rule Kuperberg collimation sieve over $\mathbb{Z}/2^b\mathbb{Z}$ ($b \in \{12, 16, 20, 24, 28\}$) achieve `100.0%` (`80/80`) exact recovery of $s \bmod 2$ (plus `48/48` exact full-$b$-bit recovery of $s$ on $b \in \{12, 16, 20\}$) with subexponential query scaling $\log_2 Q_{\text{kup}}(b)$ linear in $\sqrt{b}$ and OLS exponent vs $b$ decisively `<< 0.50`, dramatically beating $2^{b/2}$ at $b = 24, 28$ `[pcc:unverified]`?
  2. Does a classical 2-level Wagner `4`-tree over $\mathbb{Z}/2^b\mathbb{Z}$ ($b \in \{18, 21, 24, 27\}$) achieve `100.0%` (`64/64`) exact modular `4`-sum recovery with `100.0%` Level-1 $m$-bit inheritance and OLS `ops` exponent `~ 0.333 << 0.50` `[pcc:unverified]`?
- **Q2 (Obstruction #1 — Odd-Prime Scalar Collimation `[2^m]Q` Bijectivity & Zero-Leakage Audit):**
  On `24` prime-order curves $E(\mathbb{F}_p)$ (`12..20b`, odd prime $N$, $\gcd(2, N) = 1$) contrasted with `12` even-order curves ($2^r \mid \#E$, where $[n_G/2]Q = \mathcal{O} \iff 2 \mid k$ yields `100.0%` parity extraction):
  Does `[2^m]` have **`0` non-identity kernel points** (`100.0%` bijection for every $m = 1 \dots 32$), and does `x([2^m]Q)` ($m = 1 \dots b$) leak zero parity or bit information about $k$ via correlation, binned MI, multi-bit correlation, and FWHT calibrated against a `200`-permutation null (`max |pooled Z| < 2.0`) `[pcc:unverified]`?
- **Q3 (Obstruction #2 — Multi-Level `x`-Coordinate LSB Collimation Zero-Inheritance & Cold ECDLP):**
  On the same `24` prime-order curves (`12..20b`) across $m \in \{4, 6, 8, 10\}$ with `72,000` (`>= 65,536`) non-degenerate matched pairs $(R_1, R_2)$ satisfying $x(R_1) \equiv x(R_2) \pmod{2^m}$ per $m$:
  Does `Pr[2^m | x(R_1 +- R_2)]` match the uniform random null $2^{-m}$ (`max |pooled Z| < 2.0`, versus `100.0%` in Wagner control), and across `64/64` verified cold ECDLP solves (`12..18b`) does `2`-level `x`-collimation search fail to beat $O(\sqrt{N})$ while incurring strict EC-op and memory overhead vs matched `W = 16` Pollard $\rho$ `[pcc:unverified]`?
- **Q4 (Machine-Checked Formal Verification in Core Lean 4):**
  Can we prove constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only): (a) exact Kuperberg phase-linearity soundness & Wagner Level-1 inheritance, (b) exact odd-prime `[2^m]` bijectivity / trivial kernel vs even-order `[#E/2]` parity extraction, and (c) short-Weierstrass `x(P - Q)` modular-inversion LSB scrambling & explicit constructive zero-carry counterexamples preserving $\Omega(\sqrt{N})$ `[pcc:unverified]`?

## 2. Panel 1: Positive Controls (Live Kuperberg Sieve & Wagner `4`-Tree)

### 2.1 Control 1A — Exact Live Kuperberg Phase-Qubit Collimation Simulator
- Bit-lengths: $b \in \{12, 16, 20, 24, 28\}$, `16` independent deterministic secrets per $b$ (`80` total single-bit runs).
- Quantum state representation: each register stores both its classical label $x \in \mathbb{Z}/2^b\mathbb{Z}$ and its exact complex 1-qubit state vector $(\alpha_0, \alpha_1) \in \mathbb{C}^2$, initialized to $\alpha_0 = 1/\sqrt{2}$, $\alpha_1 = e^{2\pi i x s / 2^b}/\sqrt{2}$.
- Combination physics: given two states $|\psi_{x_1}\rangle, |\psi_{x_2}\rangle$, form the exact 4-amplitude 2-qubit tensor product, apply the exact $\text{CNOT}_{1 \to 2}$ unitary permutation, compute exact Born probabilities $P(q_2 = 0)$ and $P(q_2 = 1)$, sample $q_2 \in \{0, 1\}$ from the PRNG, renormalize the surviving post-measurement qubit 1, update $x_{\text{new}} = (x_1 + x_2) \bmod 2^b$ (if $q_2 = 0$) or $(x_1 - x_2) \bmod 2^b$ (if $q_2 = 1$), and assert phase coherence $|\alpha_1 / \alpha_0 - e^{2\pi i x_{\text{new}} s / 2^b}| < 10^{-10}$.
- Multi-level collimation schedule: partition the $b - 1$ lower bits into $L = \max(2, \lfloor \sqrt{b - 1} + 0.5 \rfloor)$ levels with balanced bit widths $m_\ell \approx \text{round}(\sqrt{b})$ summing to $b - 1$. At level $\ell$, bucket states by unordered folded residue $\min(r, 2^{m_\ell} - r)$ where $r = (x \gg k_\ell) \bmod 2^{m_\ell}$; on collision combine via CNOT + Born measurement, promote states achieving $\text{tz}(x_{\text{new}}) \ge k_{\ell+1}$, and recycle nonzero non-promoted states back into their exact trailing-zero level.
- Termination & readout: upon reaching $\text{tz}(x) = b - 1$ ($x = 2^{b-1}$), apply exact single-qubit Hadamard $H$, compute exact Born probabilities $P(0), P(1)$, measure $\hat{s}_0 \in \{0, 1\}$, and verify $\hat{s}_0 == (s \bmod 2)$ and $P(\hat{s}_0) > 1 - 10^{-12}$.
- Full-$b$-bit secret recovery (`48` runs: `16` per $b \in \{12, 16, 20\}$): iterate single-bit extraction from $j = 0$ to $b - 1$, applying exact single-qubit $Z$-phase de-rotation $R_z(-2\pi x \hat{s}_{\text{known}} / 2^b)$ to every oracle state to shift the hidden secret $s \mapsto (s - \hat{s}_{\text{known}}) / 2^j \bmod 2^{b-j}$, verifying exact $\hat{s} == s$.
- Metrics: exact accuracy (`80/80` single-bit, `48/48` full-$s$), mean/median query count $Q_{\text{kup}}(b)$, birthday speedup $2^{b/2} / Q_{\text{kup}}(b)$, OLS slope of $\log_2 Q_{\text{kup}}$ vs $b$ (`<< 0.50`) and vs $\sqrt{b}$ ($R^2$).

### 2.2 Control 1B — Classical Wagner `4`-Tree (`O(N^{1/3})`) Modular `4`-Sum
- Bit-lengths: $b \in \{18, 21, 24, 27\}$ (`m = b / 3` exact), `16` independent trials per $b$ (`64` total solves).
- Lists $L_1, L_2, L_3, L_4 \subset \mathbb{Z}/2^b\mathbb{Z}$ of size $|L_j| = 2 \cdot 2^{b/3}$.
- Level 1: bucket-match $(a_1, a_2) \in L_1 \times L_2$ with $a_1 + a_2 \equiv 0 \pmod{2^m}$ into $L_{12}$ (capped at $2 \cdot 2^m$ pairs), and $(a_3, a_4) \in L_3 \times L_4$ with $a_3 + a_4 \equiv 0 \pmod{2^m}$ into $L_{34}$. Verify `100.0%` of Level-1 outputs satisfy $2^m \mid (a_1 + a_2)$ and $2^m \mid (a_3 + a_4)$.
- Level 2: hash-match $u \in L_{12}$ against $(-v) \bmod 2^b$ for $v \in L_{34}$ to find exact $(a_1 + a_2 + a_3 + a_4) \equiv 0 \pmod{2^b}$.
- Metrics: `64/64` exact solutions, `100.0%` Level-1 LSB inheritance, OLS log-log slope of total `ops` vs $b$ (`~ 0.333 << 0.50`).

## 3. Panel 2: Obstruction #1 — Odd-Prime `[2^m]Q` Bijectivity & Zero-Leakage Audit

### 3.1 Curve Corpora
- **Prime-Order Corpus (`24` curves, `12..20b`):** Bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 18, 19, 19, 19, 20, 20, 20]`. Each curve $E: y^2 = x^3 + A x + B$ over prime $\mathbb{F}_p$ has verified strictly prime order $N = \#E(\mathbb{F}_p)$ (odd prime, $\gcd(2, N) = 1$), $j(E) \notin \{0, 1728\}$, non-singular discriminant, and generator $G \neq \mathcal{O}$ verified $[N]G = \mathcal{O}$.
- **Even-Order Positive Control (`12` curves, `12..18b`):** Bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 18]`. Each curve has $2^r \mid \#E(\mathbb{F}_p)$ ($r \ge 2$) with generator $G$ of even order $n_G = 2^r \cdot q_{\text{odd}}$. On `64` targets per curve (`768` targets), verify $[n_G / 2]Q = \mathcal{O} \iff 2 \mid k$ achieves `100.0%` (`768/768`) parity recovery, `MI = 1.0000` bit, and nontrivial 2-torsion kernel point $[n_G/2]G \neq \mathcal{O}$.

### 3.2 Bijectivity & Zero-Leakage Protocol on Prime-Order Curves
1. **Exhaustive Kernel Audit (`24/24` curves):** Verify $x^3 + Ax + B \not\equiv 0 \pmod p$ for ALL $x \in [0, p-1]$, certifying `0` points of order `2` and therefore `0` non-identity points in $\ker([2^m])$ for ALL $m \ge 1$. Additionally, iterate $[2^m]P$ for $m = 1 \dots 32$ on $S = \min(N - 1, 2048)$ distinct non-identity points per curve and verify $[2^m]P \neq \mathcal{O}$ and $[2^{-m} \bmod N]([2^m]P) = P$ on `100.0%` of pairs.
2. **Zero-Leakage Statistical Audit (`24` curves $\times$ `1024` targets $\times$ $m = 1 \dots b$ vs `200`-Permutation Null):**
   For each curve $c$ and each doubling depth $m \in \{1, \dots, b\}$, compute $X_{i,m} = x([2^m][k_i]G)$ across `1024` random secrets $k_i \in [1, N-1]$. Measure five pooled statistics across all `24` curves and all $m = 1 \dots b$:
   - `signed_x_parity_r`: mean Pearson correlation between $X_{i,m}$ and $k_i \bmod 2$;
   - `lsb_parity_r`: mean Pearson correlation between $X_{i,m} \bmod 2$ and $k_i \bmod 2$;
   - `binned_mi_parity`: mean `8`-bin empirical mutual information $I(\text{bin}_8(X_{i,m}); k_i \bmod 2)$;
   - `all_bits_mean_abs_r`: mean $|r(X_{i,m} \bmod 2, \text{bit}_j(k_i))|$ across all $j \in \{0, \dots, b-1\}$;
   - `fwht_parity_energy`: normalized squared Walsh–Hadamard coefficient $|\hat{f}_m(1)|^2 / 2^{10}$ of $f_m(u) = (-1)^{x([2^m][u+1]G) \bmod 2}$ over $u \in \{0, \dots, 1023\}$ (plus max spectral coefficient $\max_{w \neq 0} |\hat{f}_m(w)| / 2^5$).
   Calibrate all five pooled statistics against **`200`** independent secret-label permutations per curve (and random sign/permutation null for FWHT), reporting exact pooled Z-scores $Z = (\bar{T}_{\text{obs}} - \mu_{\text{perm}}) / \sigma_{\text{perm}}$ and two-sided empirical $p$-values.

## 4. Panel 3: Obstruction #2 — Multi-Level `x`-Coordinate LSB Collimation Zero-Inheritance & Cold ECDLP

### 4.1 Zero-Inheritance Audit (`24` Prime-Order Curves $\times$ `m in {4, 6, 8, 10}`)
- For each of the `24` prime-order curves and each $m \in \{4, 6, 8, 10\}$, collect `3,000` non-degenerate pairs $(R_1, R_2)$ satisfying $x(R_1) \neq x(R_2)$ and exact Level-1 LSB match $x(R_1) \equiv x(R_2) \pmod{2^m}$ (`72,000 >= 65,536` pairs per $m$; `288,000` total pairs).
- Compute both $R_{\text{diff}} = R_1 - R_2$ and $R_{\text{sum}} = R_1 + R_2$, and measure the exact empirical inheritance probabilities $\hat{p}_{\text{diff}}(m) = \Pr[2^m \mid x(R_{\text{diff}})]$ and $\hat{p}_{\text{sum}}(m) = \Pr[2^m \mid x(R_{\text{sum}})]$.
- Compare against (a) the exact uniform null $2^{-m}$ (binomial pooled Z-score), (b) an equal-sized (`72,000` pairs per $m$) **unmatched random-pair control** $(U_1, U_2)$ on the exact same curves (two-sample Z-score), and (c) the `100.0%` inheritance in the Panel 1B Wagner control.

### 4.2 Cold ECDLP Comparison (`64/64` Verified Solves, `12..18b`)
- On `16` prime-order curves spanning `12..18b` (`4` deterministic scalar-blind targets per curve = `64` targets total), run two complete, verified cold ECDLP solvers on identical `(E, G, Q)` targets:
  1. **`x_collim_2lvl` (Best-Case 2-Level `x`-Coordinate LSB Collimation):** Level 0 generates $R = [a]G + [b]Q$ and buckets by $x(R) \bmod 2^{m_1}$ ($m_1 = \max(3, b/4)$); every bucket match $(R_1, R_2)$ emits $D = R_1 - R_2$ into a Level-2 collision table keyed by $x(D)$ until a nontrivial collision recovers `[k_rec]G == Q`.
  2. **`pollard_rho_w16` (Matched `W = 16` Pollard $\rho$):** Teske $W = 16$-adding walk with Brent cycle detection ($O(1)$ memory) verifying `[k_rec]G == Q`.
- Record exact `ec_ops`, `fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ms`, `peak_bytes`, and OLS scaling exponents with `95%` CIs across `12..18b`.

## 5. Panel 4: Constructive Core Lean 4 Formalization (`>= 55` Theorems, `0 sorry`)

- File: `lean/PrimeKuperbergCollimationBarrier.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `0 sorry`, standard axioms only, zero `native_decide`).
- Formalizes and proves:
  1. Exact Kuperberg phase-linearity soundness, $m$-bit phase cancellation, final-bit parity extraction, shift reduction, and Wagner `4`-tree Level-1 inheritance;
  2. Odd-prime `[2^m]` trivial kernel, injectivity, explicit modular inverse $(t+1)^m$, surjectivity/bijectivity on `Fin N`, abstract odd-order cyclic group automorphism, and contrast with even-order `[#E/2]` parity extraction;
  3. Short-Weierstrass `x(P - Q)` algebraic slope identity, modular-inversion mod-odd-$p$ odd-quotient scrambling, and explicit constructive prime-field elliptic-curve witnesses proving universal negation of `x`-LSB carry-over for both $P - Q$ and $P + Q$;
  4. Complexity-theoretic lower bounds separating subexponential Kuperberg & $O(N^{1/3})$ Wagner from zero-inheritance 2-level `x`-collimation ($\ge 3\sqrt{N}$ unfiltered; $\Omega(N^{3/4})$ strict-filtered).

## 6. Invalidating & Censoring Conditions
- Any Panel 1A Kuperberg extraction failing $\hat{s}_0 == s \bmod 2$, failing full-$s$ recovery, or violating complex-amplitude phase coherence $> 10^{-10}$ invalidates Control 1A.
- Any Panel 1B Wagner `4`-tree solution failing $(a_1 + a_2 + a_3 + a_4) \bmod 2^b == 0$ or Level-1 inheritance $< 100.0\%$ invalidates Control 1B.
- Any Panel 2 even-order control failing `100.0%` parity extraction or any prime-order curve exhibiting a non-identity point in $\ker([2^m])$ invalidates Panel 2.
- Any Panel 3 cold solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` in Lean 4 invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
