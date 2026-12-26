# Protocol: Prime-Field `E(F_p)` Tate `p`-Adic Uniformization, Nodal Degeneration & Mazur–Tate `p`-Adic Height / Chabauty–Coleman–Kim `pi_1^{un}` Barrier (`PRIME-TATE-UNIFORMIZATION-CHABAUTY-20261225`)

- **Study ID:** `PRIME-TATE-UNIFORMIZATION-CHABAUTY-20261225`
- **Expspec ID:** `EXP-PTUC-001`
- **Branch:** `research/prime-tate-uniformization-chabauty-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Scientific Mission & Research Questions

We investigate whether lifting or deforming an ordinary prime-order elliptic curve $E/\mathbb{F}_p$ toward multiplicative/additive degeneration (Tate curve $E_q(\mathbb{Q}_p) \cong \mathbb{Q}_p^* / q^{\mathbb{Z}}$, split nodal cubic $E_{\mathrm{ns}}(\mathbb{F}_p) \cong \mathbb{F}_p^*$, or cuspidal cubic $E_{\mathrm{ns}}(\mathbb{F}_p) \cong \mathbb{F}_p^+$), or evaluating canonical Mazur–Tate $p$-adic heights $h_p(P)$ and depth-2 iterated Coleman / Kim unipotent $\pi_1^{\mathrm{un}}$ integrals on canonical or non-canonical $\mathbb{Z}/p^k\mathbb{Z}$ lifts of $E(\mathbb{F}_p)$, yields any sub-$\rho$ relation or discrete-logarithm leakage on prime-order $E(\mathbb{F}_p)$.

- **Q1 (Positive Controls Calibration):** Do exact nodal degeneration ($\phi: E_{\mathrm{ns}}(\mathbb{F}_p) \xrightarrow{\sim} \mathbb{F}_p^*$ with live factor-base index calculus), cuspidal degeneration ($\psi: E_{\mathrm{ns}}(\mathbb{F}_p) \xrightarrow{\sim} \mathbb{F}_p^+$ in $O(1)$), and live Tate curves $E_q(\mathbb{Z}/p^k\mathbb{Z})$ ($v_p(q) = 1$, $k \in \{4, 6\}$, solved via Hensel inversion + $\log_p$) achieve `100%` exact discrete-logarithm recovery (`[pcc:unverified]`)?
- **Q2 (Smooth `E(F_p)` Nodal Deformation & Valuation Obstruction):** Across `36` ordinary prime-order curves $E/\mathbb{F}_p$ (`14..24b`, $\gcd(N, p(p-1)) = 1$), do 1-parameter nodal/j-line deformations $E_t$, the nodal map $\phi(x, y) = (y + sx)/(y - sx)$, or formal $t$-series lifts $[k]\tilde{P}(t) \bmod t^d$ ($d = 1..8$) exhibit any valuation loophole, homomorphism-defect statistical/smoothness bias, or $k \bmod N$ leakage (`[pcc:unverified]`)?
- **Q3 (Mazur–Tate `p`-Adic Height & Depth-2 Iterated Coleman / Kim `pi_1^{un}` Integrals):** While canonical $h_p$ recovers exact quadratic scaling $h_p([m]P_0) \equiv m^2 h_p(P_0) \pmod{p^{k-1}}$ on global rank-1 $37\mathrm{a}1(\mathbb{Q})$ across `16` good ordinary primes and Smart's formal-group logarithm recovers $k \bmod p$ on `12` anomalous curves (`#E(F_p) = p`), do canonical Serre–Tate / Teichmüller lifts or non-canonical (both deterministic minimal-integer and random $O(p)$) lifts of smooth ordinary prime-order $E(\mathbb{F}_p)$ ($N \ne p$) yield any nonzero $h_p$, depth-2 iterated integral $I_2$, or $k$-dependent signal (`[pcc:unverified]`)?
- **Q4 (Constructive Machine-Checked Obstruction):** Can the nodal/cuspidal isomorphisms, good-vs-Tate valuation disjointness, prime-order homomorphism triviality into $\mathbb{F}_p^*$ and $\mathbb{F}_p^+$, quadratic height torsion annihilation, $E_1$-coset lift invariance, and $\Omega(\sqrt{N})$ generic barrier be proved constructively in zero-dependency Lean 4 (`v4.34.1`, `>= 50` theorems, `0 sorry`, standard axioms only) (`[pcc:unverified]`)?

## 2. Panel 1: Positive Controls — Exact Degeneration & Live Tate Curve Solvers

### 2.1 Control 1A — Split Nodal Cubic $E_{\mathrm{node}}: y^2 = x^3 + c x^2$ over $\mathbb{F}_p$ (`16..28b`)
- **Corpus (`12` primes):** Deterministic safe primes $p = 2r + 1$ ($r$ prime) across bit-lengths `[16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 28]` from `SEEDS.json`, with nonzero quadratic residue $c = s^2 \bmod p$.
- **Exact Isomorphism Verification:** Construct $\phi(x, y) = (y + sx)/(y - sx) \pmod p$ ($\phi(\mathcal{O}) = 1$). Verify $\phi(P + Q) = \phi(P) \cdot \phi(Q)$ across `1,000` deterministic pairs per prime (`12,000` pairs total, `>= 10,000`).
- **Live Index-Calculus ECDLP Solver:** Solve `4` live nodal ECDLP instances per prime (`48` instances total) in $E_{\mathrm{ns}}(\mathbb{F}_p)$ by mapping $P, Q \mapsto u_P = \phi(P), u_Q = \phi(Q) \in \mathbb{F}_p^*$ and solving $u_P^k \equiv u_Q \pmod p$ via live $\mathbb{F}_p^*$ factor-base index calculus (smooth relation collection over small prime factor base $\mathcal{B}$, exact Gaussian elimination mod $r$ plus Legendre symbol mod $2$, and individual logarithm smoothness search). Verify `[k_rec]P == Q` directly on $E_{\mathrm{ns}}(\mathbb{F}_p)$ and compare relation+solve trials against $\sqrt{r}$ to confirm real sub-$\rho$ smoothness.

### 2.2 Control 1B — Cuspidal Cubic $E_{\mathrm{cusp}}: y^2 = x^3$ over $\mathbb{F}_p$ (`16..28b`)
- On the same `12` primes (`16..28b`), construct $\psi(x, y) = x / y \pmod p$ ($\psi(\mathcal{O}) = 0$).
- Verify $\psi(P + Q) = \psi(P) + \psi(Q) \pmod p$ across `1,000` pairs per prime (`12,000` pairs total).
- Solve `4` live cuspidal ECDLP instances per prime (`48` instances total) in $O(1)$ field division $k_{\mathrm{rec}} = \psi(Q) \cdot \psi(P)^{-1} \bmod p$ and verify `[k_rec]P == Q` directly on $E_{\mathrm{ns}}(\mathbb{F}_p)$.

### 2.3 Control 1C — Live Tate Curve $E_q(\mathbb{Z}/p^k\mathbb{Z})$ ($v_p(q) = 1$, $k \in \{4, 6\}$)
- **Corpus (`12` primes $\times$ `2` precisions = `24` curve instances, `2` targets each = `48` solves):** Primes $p \in [11, 79]$ with $q = p \cdot c_q$ ($p \nmid c_q$, so $v_p(q) = 1$) and precisions $k \in \{4, 6\}$.
- Compute exact integer Tate power series $a_4(q) = -5 s_3(q)$, $a_6(q) = -(5 s_3(q) + 7 s_5(q))/12 \bmod p^k$, and Tate parameterization $(X(u, q), Y(u, q)) \bmod p^k$ for base unit $u_0 \in (\mathbb{Z}/p^k\mathbb{Z})^*$ ($u_0 \not\equiv 1 \pmod p$).
- Verify $P_0 = \Phi_q(u_0)$ lies on $E_q: Y^2 + X Y \equiv X^3 + a_4(q) X + a_6(q) \pmod{p^k}$, compute $Q = [m] P_0$ via the **actual long-Weierstrass elliptic-curve group law** over $\mathbb{Z}/p^k\mathbb{Z}$, and verify $Q == \Phi_q(u_0^m) \pmod{p^k}$.
- **Scalar-Blind Solver:** Given only $(E_q, P_0, Q)$, invert $\Phi_q$ via Hensel lifting (starting from $u \equiv Y/(X + Y) \pmod p$) to recover $u_0, u_Q \bmod p^k$, project to $1 + p\mathbb{Z}_p$ via $w_0 = u_0^{p-1}, w_Q = u_Q^{p-1} \bmod p^k$, and recover $m_{\mathrm{rec}} \equiv \log_p(w_Q) / \log_p(w_0) \pmod{p^{k-1}}$. Verify $m_{\mathrm{rec}} \equiv m \pmod{p^{k-1}}$ on `48/48` (`100%`).

## 3. Panel 2: Smooth `E(F_p)` Nodal Deformation & Good-vs-Multiplicative Valuation Obstruction

### 3.1 Curve Corpus (`36` Ordinary Prime-Order Curves, `14..24b`)
Deterministic selection from `SEEDS.json`: `6` ordinary prime-order elliptic curves $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ at each bit-length $b \in \{14, 16, 18, 20, 22, 24\}$ (`36` curves total), strictly satisfying $N = \#E(\mathbb{F}_p)$ prime, $N \ne p$, $a_p \not\equiv 0 \pmod p$, and $\gcd(N, p(p-1)) = 1$.

### 3.2 Measurements
1. **Good-vs-Multiplicative Valuation Audit:** Compute integer lift invariants $\Delta(E) = -16(4A^3 + 27B^2)$ and $c_4(E) = -48A$. Verify $v_p(\Delta(E)) = 0$ and $v_p(j(E)) = 3 v_p(c_4) - v_p(\Delta) \ge 0$ on all `36` curves, contrasted against $v_p(\Delta_q) = 1, v_p(j_q) = -1$ on all Control 1C Tate curves.
2. **Explicit 1-Parameter Deformation Families:**
   - Nodal-to-smooth family $E_t: y^2 = x^3 + (1 - t) c x^2 + t A x + t B$ ($c = s^2 \in (\mathbb{F}_p^*)^2$): verify exact $\Delta(E_t) \in \mathbb{F}_p[t]$ has $v_t(\Delta) = 1$ at $t = 0$ (multiplicative node) and $\Delta(E_1) = \Delta(E) \ne 0$ at $t = 1$.
   - $j$-line family $j(\tau) = j(E) / \tau$: verify $v_\tau(j) = -1$ at $\tau = 0$ vs $v_p(j(E)) \ge 0$ at $\tau = 1$.
3. **Homomorphism Defect of $\phi$ on Smooth $E(\mathbb{F}_p)$ (`54,000` Pairs):**
   - Sample `1,500` random pairs $(P, Q) \in E(\mathbb{F}_p)^2$ per curve (`54,000` pairs total, `>= 50,000`), evaluating $D_\phi(P, Q) = \phi(P + Q) \cdot (\phi(P)\phi(Q))^{-1} \in \mathbb{F}_p^*$.
   - Measure: (a) exact homomorphism hit rate $\Pr[D_\phi = 1]$, (b) `16`-bin uniformity Pearson $\chi^2$ (`df = 15`) and Z-score vs uniform $\mathbb{F}_p^*$, (c) $B_{\mathrm{sm}}$-smoothness rate (`B_sm = 64`) of $D_\phi(P, Q)$ vs `1,500` matched uniform random $\mathbb{F}_p^*$ elements (two-proportion Z-score), and (d) `16 x 16`-bin discrete mutual information $I(\phi([k]P); k)$ across `1,000` scalars $k$ per curve vs matched permutation null.
4. **Formal $t$-Series Lift & Degree Explosion (`d = 1..8`):**
   - Lift nodal base point $P_0 \in E_0^{\mathrm{ns}}(\mathbb{F}_p)$ to a formal section $\tilde{P}(t) \in E_t(\mathbb{F}_p[[t]]/(t^d))$ for $d = 1..8$, verify exact scalar-multiplication consistency $[k_1 + k_2]\tilde{P}(t) \equiv [k_1]\tilde{P}(t) + [k_2]\tilde{P}(t) \pmod{t^d}$, measure exact rational-function $t$-degree growth $\deg_t(\mathrm{num}(x([k]\tilde{P}(t))))$ for $k = 1..8$ (confirming $\Theta(k^2)$ degree explosion), and confirm $t = 0$ nodal reduction depends exclusively on $k \bmod (p - 1)$ with `0` bits of information on $k \bmod N$ ($\gcd(N, p(p-1)) = 1$).

## 4. Panel 3: Mazur–Tate `p`-Adic Height & Depth-2 Iterated Coleman / Kim `pi_1^{un}` Integrals

### 4.1 Control 3A — Global Rank-1 Curve `37a1` ($y^2 + y = x^3 - x$, $P_0 = (0, 0)$)
- Across `16` good ordinary non-anomalous primes $p \ge 7$ (`>= 12` primes) and precisions $k \in \{4, 5\}$:
  - Compute the exact $2 \times 2$ Monsky–Washnitzer Frobenius matrix $F_p$ on $H^1_{\mathrm{dR}}(E/\mathbb{Q}_p)$ via Kedlaya's algorithm, verifying $\mathrm{Tr}(F_p) \equiv a_p \pmod{p^k}$ and $\det(F_p) \equiv p \pmod{p^k}$.
  - Extract the unique unit-root eigenvalue $\alpha_p \in \mathbb{Z}_p^*$ and canonical Eisenstein shift $c_2 = E_2(E, \omega)/12 \bmod p^k$.
  - Compute exact formal-group series $\log_E(t)$, $\sigma_p(z) = \exp(-\frac{c_2}{2} z^2) \sigma_{\mathrm{alg}}(z)$, and exact elliptic divisibility sequence denominator $\psi_N(P_0)$ (using Ayad's coprimality for `37a1` where $\Delta = 37$ is prime and $(0, 0)$ is nonsingular at $37$).
  - Evaluate $h_p([m]P_0) \bmod p^{k-1}$ for all $m = 1, \dots, 25$, verifying exact quadraticity $h_p([m]P_0) \equiv m^2 \cdot h_p(P_0) \pmod{p^{k-1}}$ across `100%` of `(prime, k, m)` triples (`16 x 2 x 25 = 800` evaluations) and recovering $m^2 \bmod p^{k-1}$ exactly (`100%`).

### 4.2 Control 3B — Anomalous `p`-Torsion Curves (`#E(F_p) = p`, Smart's Attack)
- Construct `12` anomalous prime-order curves (`14..22b`, via class-number-1 CM discriminants $D \in \{-11, -19, -43, -67, -163\}$ with $4p = 1 + |D| v^2$, twist selected so $a_p = +1 \implies \#E(\mathbb{F}_p) = p$).
- Solve `4` live ECDLP targets per curve (`48` instances total) via non-canonical $\mathbb{Z}/p^2\mathbb{Z}$ lift and Smart's formal-group logarithm $k_{\mathrm{rec}} = (t([p]\tilde{Q})/p) \cdot (t([p]\tilde{P})/p)^{-1} \bmod p$, verifying `[k_rec]P == Q` on `48/48` (`100%`).

### 4.3 Target 3C — Smooth Ordinary Prime-Order `E(F_p)` (`N != p`, `24` Curves, `k in {3, 4}`)
- **Corpus (`24` curves, `10..16b`):** `12` CM ordinary prime-order curves ($j \in \{0, -32768, -884736\}$, where the integral $j$-invariant model is directly the canonical Serre–Tate lift $E^{\mathrm{can}}/\mathbb{Z}_p$) and `12` generic ordinary prime-order curves ($j \notin \{0, 1728\}$), all with prime order $N \ne p$, $\gcd(N, p) = 1$.
- **Sub-experiment 3C-i (Canonical / Teichmüller Lifts $\tau(P)$):**
  - Compute exact Teichmüller $N$-torsion lifts $\tau(P) \in \tilde{E}(\mathbb{Z}/p^k\mathbb{Z})$ (`k = 3, 4`) satisfying $[N]\tau(P) = \mathcal{O} \pmod{p^k}$ across `16` points $[m]P$ per curve (`24 x 2 x 16 = 768` evaluations).
  - Evaluate formal-group $\log_E([N]\tau(P))$, local Mazur–Tate height $h_p^{\mathrm{loc}}(\tau(P))$, and regularized depth-2 iterated Coleman / Kim $\pi_1^{\mathrm{un}}$ integral $I_2^{\mathrm{reg}}([N]\tau(P)) = \int_0^{z} z(X(z) - z^{-2} + c_2)\,dz \bmod p^{k-1}$.
  - Verify exact **torsion annihilation**: `100%` (`768/768`) yield $\log_E = 0$, $h_p^{\mathrm{loc}} = 0$, and $I_2^{\mathrm{reg}} = 0 \pmod{p^{k-1}}$.
- **Sub-experiment 3C-ii (Non-Canonical Lifts — Random $O(p)$ & Deterministic Minimal-Integer):**
  - On all `24` curves (`k = 3`), lift `256` scalar multiples $Q_k = [k]P$ via:
    1. **Random $O(p)$ lift:** $\tilde{Q}_k = \tau(Q_k) + U_k$ with uniform $U_k \in E_1(\mathbb{Z}/p^k\mathbb{Z})$ (implemented via $x + p r_x$ and Hensel-lifted $y$).
    2. **Deterministic minimal-integer lift:** literal integer $x(Q_k) \in [0, p-1]$ lifted to $\mathbb{Z}/p^k\mathbb{Z}$ with Hensel-lifted $y$.
  - Compute $h_p^{\mathrm{loc}}(\tilde{Q}_k)$, $z_1(\tilde{Q}_k) = (\log_E([N]\tilde{Q}_k)/p) \bmod p$, and depth-2 $I_2^{\mathrm{reg}}([N]\tilde{Q}_k) / p^2 \bmod p$.
  - Measure: (a) linear $R^2$ against $k$, (b) quadratic $R^2$ against $k^2 \bmod p$, (c) `16 x 16`-bin mutual information against $k$ (vs permutation null), and (d) exact $E_1(\mathbb{Z}_p)$ coset-shift invariance (adding $U \in E_1$ shifts $\log_E([N]\tilde{Q}_k)$ by $N \log_E(U)$ independently of $k$, verified `100%`).

## 5. Panel 4: Constructive Zero-Dependency Lean 4 Formalization (`v4.34.1`)

File: `lean/TateUniformizationChabauty.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 50` constructive proved theorems, `0 sorry`, standard axioms only (`#print axioms` verified `[pcc:unverified]`). Formalizes:
1. Exact split-nodal cubic algebraic multiplication law & group isomorphism $\phi: E_{\mathrm{ns}}(F) \to F^*$, and cuspidal cubic additive isomorphism $\psi: E_{\mathrm{ns}}(F) \to F^+$.
2. Good-reduction vs Tate-uniformization $p$-adic valuation disjointness ($v_p(\Delta) = 0 \implies v_p(j) \ge 0$, contradicting Tate $v_p(q) \ge 1 \iff v_p(j) = -v_p(q) < 0$).
3. Group homomorphism triviality: for any prime $N$ with $\gcd(N, p - 1) = 1$ (resp. $\gcd(N, p) = 1$), every homomorphism $\mathbb{Z}/N\mathbb{Z} \to \mathbb{F}_p^*$ (resp. $\mathbb{Z}/N\mathbb{Z} \to \mathbb{F}_p^+$) is identically trivial.
4. Quadratic $p$-adic height torsion annihilation: for any torsion-free additive module $M$ and quadratic form $h([m]P) = m^2 h(P)$, $[N]P = \mathcal{O}$ ($N \ne 0$) implies $h(P) = 0$ identically; plus depth-2 Coleman iterated-integral vanishing on torsion.
5. Non-canonical lift $E_1(\mathbb{Z}_p)$-coset shift invariance and exact zero-mutual-information / uniform-distribution invariance under random $p \cdot u$ shifts.
6. Finite-field $\Omega(\sqrt{N})$ query/collision lower-bound consequences when deformation/height oracles carry zero information on $k \bmod N$.

## 6. Invalidation & Censoring Conditions
- Any Control 1A/1B/1C failure (`< 100%` homomorphism check or `< 100%` exact DLP recovery) invalidates Panel 1.
- Any Control 3A failure of Kedlaya $\mathrm{Tr}(F_p) = a_p$, $\det(F_p) = p$, or $h_p([m]P_0) \equiv m^2 h_p(P_0) \pmod{p^{k-1}}$ invalidates the $p$-adic height engine.
- Any Control 3B failure (`< 100%` Smart anomalous solve) invalidates the formal-group logarithm engine.
- Any Lean `sorry`, custom axiom, or `< 50` theorems invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently omitted.
