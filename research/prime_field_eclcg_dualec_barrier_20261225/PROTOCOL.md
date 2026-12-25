# Protocol: `EC-LCG` Lattice State-Recovery vs Translation-Invariant ECDLP & Dual_EC_DRBG Trapdoor Equivalence Audit (`PRIME-ECLCG-DUALEC-BARRIER-20261225`)

- **Study ID:** `PRIME-ECLCG-DUALEC-BARRIER-20261225`
- **Expspec ID:** `EXP-ECDB-001`
- **Branch:** `research/prime-eclcg-dualec-barrier-20261225`
- **Base Commit:** `90d8b167a9`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

We audit two landmark elliptic-curve PRNG cryptanalytic mechanisms on synthetic prime-order curves $E(\mathbb{F}_p)$ to determine rigorously why neither yields any sub-$\sqrt{N}$ shortcut to coordinate-only prime-field ECDLP:

- **Q1 (`EC-LCG` LLL State Recovery vs ECDLP Translation Invariance):**
  1. *(Positive Control)* Given only truncated MSBs $\tilde{x}_i$ (dropping $\ell \in \{2, 4, 6\}$ LSBs) of four consecutive `EC-LCG` outputs $x_i = x(P_0 + [i]G)$ ($i \in \{0, 1, 2, 3\}$) across `24` prime-order curves (`20..32b`), does our exact Riemann–Roch / $S_3$-linearized multilinear kernel LLL lattice recover the exact hidden LSBs and exact secret point $P_0 = (x_0, y_0)$ with `100%` accuracy at $\ell \in \{2, 4\}$ (and match the theoretical $\ell < b/4 + 1$ phase transition at $\ell = 6$)?
  2. *(ECDLP Audit)* When $P_0 = Q = [k]G$ with full exact coordinates ($\ell = 0$) across `32` prime-order curves (`14..22b`), do simultaneous-Diophantine LLL lattices ($\sum c_i x(Q + [i]G) \equiv 0 \pmod p$) or consecutive-difference $S_3$ trajectory lattices ($m \in \{4, 8, 12\}$) produce shorter vectors than `random_fp_vector_null` or leak any mutual information about $k = \log_G(Q)$?
- **Q2 (Dual_EC_DRBG Trapdoor Equivalence vs Trapdoor-Free Audit):**
  1. *(Positive Control)* Given the trapdoor $e = \log_P(Q)$ across `24` prime-order curves (`14..22b`) and top-bit truncation widths $t \in \{0, 2, 4, 6\}$, does the $[e^{-1} \bmod N]$ backdoor achieve `100.0%` (`96/96`) exact internal state $s_2$ recovery and next-output prediction in $\le 2^t$ trapdoor scalar multiplications?
  2. *(Trapdoor-Free Audit)* Without knowing $e = \log_P(Q)$, do `L = 64`-block Dual_EC output streams exhibit statistically significant cross-block autocorrelation, bit-bias, or low-bit collision anomalies relative to `random_stream_null` ($\max |Z| < 2.5$), and does recovering $e$ or internal state hit the exact $O(\sqrt{N})$ matched $W = 16$ cycle-free Pollard $\rho$ floor (`96/96` checked solves) and $O(N)$ / $O(2^{b-t})$ direct state-exhaustion floor `[pcc:unverified]`?
- **Q3 (Core Lean 4 Structural Formalization):**
  Can we formalize `>= 35` constructive/algebraic theorems in zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) establishing exact `EC-LCG` shift equivariance & translation invariance of rational coordinate identities, exact Dual_EC trapdoor algebraic equivalence & converse uniqueness of $e = \log_P(Q) \bmod N$, sign-invariance of $[e^{-1} \bmod N]$ ($x$-coordinate parity cancellation), and the $\Omega(\sqrt{N})$ birthday barrier `[pcc:unverified]`?

## 2. Panel 1: Live `EC-LCG` LLL Coordinate Recovery vs ECDLP Translation Invariance

### 2.1 Part 1A — Positive Control: Riemann–Roch / $S_3$-Linearized `EC-LCG` LLL State Recovery (`24` Curves, `20..32b`)
- **Corpus (`24` curves):** Deterministic prime-order Weierstrass curves $E: y^2 = x^3 + A x + B$ over prime $\mathbb{F}_p$ ($N = \#E(\mathbb{F}_p)$ prime, cofactor $h = 1$) across bit-lengths `20..32b` (`SEEDS.json` `panel1a_bit_schedule`: two curves each at `20..30b`, one each at `31b, 32b`).
- **Truncation Model:** For each curve, generator $G$, secret initial state $P_0 = [k_0]G$, and $\ell \in \{2, 4, 6\}$, compute $x_i = x(P_0 + [i]G)$ ($i = 0, 1, 2, 3$) and reveal only $\tilde{x}_i = x_i - (x_i \bmod 2^\ell)$ (dropping $\ell$ LSBs).
- **Exact Algebraic Linearization:** On a genus-1 curve $E$, the coordinate functions $x_i = x(P_0 + [i]G)$ have poles of order $2$ at $[-i]G$. Hence all `15` multilinear monomials of degree $\le 3$ in $(x_0, x_1, x_2, x_3)$ lie in the Riemann–Roch space $\mathcal{L}(2\mathcal{O} + 2(-G) + 2(-2G) + 2(-3G))$, whose dimension is $\deg(D) = 8$. By elementary linear algebra over $\mathbb{F}_p$ using only public $(E, G)$ trajectories (zero secret information), we extract the exact `7`-dimensional universal nullspace of degree-$\le 3$ multilinear identities vanishing on every quadruple $(x(P), x(P+G), x(P+2G), x(P+3G))$ (generalizing the Semaev $S_3$ / chord-slope identities).
- **Centered Weighted Kernel LLL Lattice:** Substituting $x_i = \hat{x}_i + \delta_i$ with $\hat{x}_i = \tilde{x}_i + 2^{\ell - 1}$ and $|\delta_i| \le V = 2^{\ell - 1}$ yields `7` exact linear congruences modulo $p$ in the `15` centered multilinear monomials $u_S = \prod_{i \in S} \delta_i$ ($|S| \le 3$, degree sum $\Sigma = 4 \cdot 1 + 6 \cdot 2 + 4 \cdot 3 = 28$). Scaling column $S$ by $W_S = V^{3 - |S|}$ gives a `15 x 15` integer kernel lattice in `i128` with Minkowski separation condition $V^{28} \ll p^7 \iff \ell < b/4 + 1$.
- **Exact Point Recovery & Verification:** LLL ($\delta = 0.99$, exact `i128` row operations) extracts candidate $\delta = (\delta_0, \delta_1, \delta_2, \delta_3)$ from the reduced basis, reconstructs $x_0 = \hat{x}_0 + \delta_0$, solves $y_0^2 \equiv x_0^3 + A x_0 + B \pmod p$, disambiguates $\pm y_0$ via $x(P_0 + G) == x_1$, and verifies exact match against the secret point $P_0 = (x_0, y_0)$ and all four LSBs $(\epsilon_0, \epsilon_1, \epsilon_2, \epsilon_3)$.

### 2.2 Part 1B — ECDLP Translation-Invariance & Short-Relation Audit (`32` Curves, `14..22b`)
- **Corpus (`32` curves):** Prime-order curves across `14..22b` (`4` curves each at `14..18b`, `3` each at `19..22b`).
- **Full-Coordinate Trajectory Lattices (`l = 0`, `m in {4, 8, 12}`):** For each curve and target $Q = [k]G$ (`64` deterministic targets per curve, `2048` total targets; `8` null replicates per `(curve, m)`):
  1. *Simultaneous-Diophantine Trajectory Lattice:* $\Lambda_{\text{traj}}(Q, m) = \{ c \in \mathbb{Z}^m : \sum_{i=0}^{m-1} c_i x(Q + [i]G) \equiv 0 \pmod p \}$, determinant $p$, normalized shortest LLL vector $\rho_{\text{traj}} = \|v_1\|_2 / p^{1/m}$.
  2. *$S_3$ Consecutive-Difference Lattice:* $\Lambda_{\text{diff}}(Q, m) = \{ c \in \mathbb{Z}^m : \sum_{i=1}^{m} c_i \Delta_i(Q) \equiv 0 \pmod p \}$ where $\Delta_i(Q) = (x(Q + [i]G) - x(Q + [i-1]G)) \bmod p$, determinant $p$, normalized shortest LLL vector $\rho_{\text{diff}} = \|v_1\|_2 / p^{1/m}$.
  3. *Negative Control (`random_fp_vector_null`):* Identical LLL reduction on uniformly random vectors $r \in \mathbb{F}_p^m$ (`8` replicates per curve & $m$), reporting per-cell and pooled Z-scores ($|Z| < 2.5$).
- **Translation-Invariance & Mutual Information Audit:**
  1. *Exact Algebraic Recurrence Invariance:* Verify on `100%` of shifted pairs $(Q, Q + [\Delta]G)$ that the `EC-LCG` Riemann–Roch nullspace basis is identically invariant under $P_0 \mapsto P_0 + [\Delta]G$ (`0.000000` bits exact algebraic MI with $k$).
  2. *Empirical Trajectory-Vector vs $k$ Mutual Information:* Across all `2048` `(curve, target)` evaluations at each $m \in \{4, 8, 12\}$, quantize the shortest trajectory vector feature (`v_1[0] mod 4` and norm quartile) against $k$ (`k mod 4` and $k$-quartile) and compute both raw plug-in MI, Miller–Madow bias-corrected MI ($\max(0, \hat{I}_{\text{plug}} - \frac{(r-1)(c-1)}{2 T \ln 2})$), and matched random-permutation null Z-score.

## 3. Panel 2: Live Dual_EC_DRBG Trapdoor Control vs Trapdoor-Free Audit (`24` Curves, `14..22b`)

### 3.1 Corpus (`24` Prime-Order Curves, `14..22b`)
Deterministic prime-order curves (`3` each at `14..20b` = `21` curves, `2` at `21b`, `1` at `22b` = `24` curves total). On each curve with prime order $N$ and bit-length $b = \lceil \log_2 p \rceil$, fix generator $P$, secret trapdoor $e \in \{2, \dots, N - 2\}$ ($\gcd(e, N) = 1$), and $Q = [e] P$.
Dual_EC transition: $r_i = x([s_i] Q) \bmod 2^{b - t}$, $s_{i+1} = x([s_i] P) \bmod N$ (mapping $0 \mapsto 1$).

### 3.2 Part 2A — Positive Control: Live `[e^{-1} mod N]` Backdoor Recovery (`96/96` Instances)
Across all `24` curves and truncation widths $t \in \{0, 2, 4, 6\}$ (`96` instances):
- Given $d = e^{-1} \bmod N$ and consecutive truncated outputs $(r_1, r_2, r_3)$, enumerate top-$t$-bit prefixes $h \in \{0, \dots, 2^t - 1\}$, form $x_{\text{cand}} = (h \ll (b - t)) \mid r_1 < p$, filter by quadratic residuosity on $E$, and compute ONE trapdoor scalar multiplication $[d] R_{\text{cand}}$ per QR prefix (exploiting exact $x([d](-R)) = x([d] R)$ sign invariance!).
- Verify candidate $s_2^{\text{cand}} = x([d] R_{\text{cand}}) \bmod N$ against $r_2$ (and $r_3$ if needed to disambiguate small-field $b-t$ collisions), then predict $r_4$ and check exact match against true $(s_2, r_4)$ `[pcc:unverified]`.
- Record `trapdoor_scalar_muls` (must satisfy `<= 2^t` on `100%` of `96/96` runs) and `total_scalar_muls`.

### 3.3 Part 2B — Trapdoor-Free Distinguisher & ECDLP / State-Exhaustion Floor
1. **Output-Stream Pseudorandomness Audit (`L = 64` blocks per curve, `t = 2`, `24` curves):**
   Compare each Dual_EC output stream $(r_1, \dots, r_{64})$ against `32` matched `random_stream_null` replicates (each drawing `64` independent uniform curve $x$-coordinates truncated identically mod $2^{b-2}$) on three statistics:
   - Monobit `1`-bit balance (bit-bias),
   - Lag-1 Pearson cross-block autocorrelation $\text{Corr}(r_i, r_{i+1})$,
   - Low-`6`-bit bucket pairwise collision count ($r_i \bmod 64$, expected $31.5$).
   Report per-curve max $|Z|$ and pooled $|Z|$ across all `24` curves (`|Z_pooled| < 2.5`).
2. **Matched `W = 16` Cycle-Free Pollard $\rho$ Backdoor & ECDLP Recovery (`96/96` Solves):**
   On every one of the `24` curves (`14..22b`), run Teske $W = 16$-adding cycle-free Pollard $\rho$ (Brent cycle detection, deterministic restart on degenerate collisions) on `4` scalar-blind targets per curve (`96` total solves, with Target 0 being the exact unknown Dual_EC backdoor $Q = [e]P$!). Verify `[k_rec] P == Q` on `100%` (`96/96`) solves and measure $S_\rho = \text{ops} / \sqrt{N}$.
3. **Trapdoor-Free Direct State-Exhaustion Control (`14b` curves, `t = 2`):**
   Run an exact bounded-cap live linear scan over $s_1 \in [1, N-1]$ checking $x([s_1]Q) \bmod 2^{b-t} == r_1$ and $x([s_2]Q) \bmod 2^{b-t} == r_2$ on the three `14b` curves to verify empirically that trapdoor-free state recovery scales as $\Theta(N)$ ($\sim N/2$ expected scalar multiplications), strictly worse than Pollard $\rho$'s $O(\sqrt{N})$ backdoor recovery and exponentially worse than the $O(2^t)$ trapdoor!

## 4. Panel 3: Zero-Dependency Core Lean 4 Formalization

File: `lean/EcLcgDualEcBarrier.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`#print axioms` checked `[pcc:unverified]`). Establishes `>= 35` theorems covering:
1. Exact `EC-LCG` shift equivariance, universal rational-identity translation invariance, and zero-MI collapse of shift-invariant functionals,
2. Exact Dual_EC trapdoor algebraic equivalence ($[e^{-1} \bmod N]([s]Q) = [s]P$), $\pm y$ sign-invariance of $x$-coordinate recovery, exact truncation decomposition, and converse uniqueness of $e = \log_P(Q) \bmod N$ from a single nontrivial pair $([s]P, [s]Q)$ with $\gcd(s, N) = 1$,
3. Exact $\Omega(\sqrt{N})$ birthday collision barrier and trapdoor vs Pollard-$\rho$ vs state-exhaustion separation inequalities (`[pcc:unverified]`).

## 5. Invalidating & Censoring Conditions
- Any failure of `EC-LCG` LLL recovery to achieve `100%` (`24/24`) exact `P_0` recovery at `l = 2` or `l = 4` invalidates Panel 1A.
- Any `EC-LCG` Riemann–Roch nullspace basis failing `x(P + [i]G)` vanishing on test points invalidates Panel 1A/1B.
- Any Dual_EC trapdoor run failing exact `s_2` / next-output recovery or exceeding `2^t` trapdoor scalar multiplications invalidates Panel 2A.
- Any unverified Pollard $\rho$ solve (`[k_rec] P != Q`) invalidates Panel 2B.
- Any `sorry`, custom axiom, or `lake build` failure invalidates Panel 3.
