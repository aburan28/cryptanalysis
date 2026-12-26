# Protocol: Imaginary Quadratic Ideal Class Group `Cl(O)` Subexponential `L(1/2)` Smoothness vs Prime-Field `E(F_p)` DLP (`PRIME-CLASSGROUP-IDEAL-ACTION-20261225`) `[pcc:unverified]`

- **Study ID:** `PRIME-CLASSGROUP-IDEAL-ACTION-20261225`
- **Expspec ID:** `EXP-PCGIA-001`
- **Branch:** `research/prime-classgroup-ideal-action-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, threshold, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

The ideal class group $\mathrm{Cl}(\mathcal{O})$ of the imaginary quadratic endomorphism ring $\mathcal{O} = \mathrm{End}(E)$ of an ordinary elliptic curve $E/\mathbb{F}_p$ (discriminant $\Delta = t_E^2 - 4p < 0$) genuinely admits subexponential $L_\Delta(1/2)$ index calculus via $B$-smooth binary quadratic forms (Hafner–McCurley), and acts freely and transitively on the isogeny graph $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$ via Vélu $\ell$-isogenies. We test rigorously whether $\mathrm{Cl}(\mathcal{O})$'s subexponential smoothness can be transferred to solve the prime-order $E(\mathbb{F}_p)$ discrete logarithm problem $Q = [k]P$ `[pcc:unverified]`:

- **Q1 (Positive Control — Live $L_\Delta(1/2)$ Index Calculus in $\mathrm{Cl}(\Delta)$):** Does an exact zero-dependency binary quadratic form index-calculus solver on `16` negative fundamental discriminants ($|\Delta| \in [2^{15}, 2^{28})$, prime class numbers $h(\Delta)$) verify exact Gauss group laws, solve `100%` of target DLPs $G^k = H$ in $\mathrm{Cl}(\Delta)$, and exhibit an empirical OLS log-log scaling exponent strictly $< 0.50$ relative to $h(\Delta)$, directly beating matched $W = 16$ Pollard $\rho$ in $\mathrm{Cl}(\Delta)$ `[pcc:unverified]`?
- **Q2 (Three Concrete $\mathrm{Cl}(\mathcal{O}) \leftrightarrow E(\mathbb{F}_p)$ Transfer Bridges):** Across `32` prime-order ordinary elliptic curves (`12..20b`, covering both maximal $v = 1$ and non-maximal $v > 1$ volcano orders) and `24` isogeny-rich prime-order curves (`12..18b`), can any of three transfer bridges — (B1) Frobenius-ideal endomorphism rings $\mathbb{Z}[\pi] \subseteq \mathcal{O}$, (B2) $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$ smooth-ideal Vélu isogeny walks and closed class-group relation loops, or (B3) smooth-norm principal-ideal search (single-sided and multiplicative MITM) — extract secret-scalar information or beat matched $W = 16$ cycle-free Pollard $\rho$ on arbitrary prime-field ECDLP targets `[pcc:unverified]`?
- **Q3 (Machine-Checked Structural Obstructions):** Can binary quadratic form $\mathrm{SL}_2(\mathbb{Z})$ discriminant invariance and Gauss norm reduction, Frobenius fixed-point scalar collapse, isogeny-walk equivariance and class-group loop $k$-independence, and the blind smooth-ideal MITM cardinality birthday floor $|S_1| \cdot |S_2| \ge N \implies (|S_1| + |S_2|)^2 \ge 4N$ be formalized with `>= 35` theorems in zero-dependency Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1 — Positive Control: Live Subexponential $L_\Delta(1/2)$ Index Calculus in $\mathrm{Cl}(\Delta)$ (`16..28b`) `[pcc:unverified]`

### 2.1 Discriminant Corpus (`16` Fundamental Discriminants)
Deterministic selection from `SEEDS.json` across bit lengths $b \in \{16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28\}$ (`2` discriminants each at `16, 20, 24` bits and `1` each at the remaining `10` bit lengths, total `16` discriminants `[pcc:unverified]`):
- Each discriminant is $\Delta = -p$ with prime $p \equiv 3 \pmod 4$, guaranteeing fundamental discriminant $\Delta \equiv 1 \pmod 4$ and odd class number $h(\Delta)$ by genus theory.
- We select deterministic primes $p \equiv 3 \pmod 4$ whose exact class number $h(\Delta)$ (certified by exhaustive enumeration of all reduced positive-definite binary quadratic forms $(a, b, c)$ with $-a < b \le a \le c$, $b \ge 0$ when $a = c$) is an odd prime $h(\Delta) \ge 17$, guaranteeing cyclic $\mathrm{Cl}(\Delta) \cong \mathbb{Z}/h(\Delta)\mathbb{Z}$ and exact modular linear algebra over $\mathbb{F}_{h(\Delta)}$.

### 2.2 Exact Binary Quadratic Form Arithmetic & Verification
- Every class is represented by its unique Gauss-reduced primitive form $(a, b, c)$ with $b^2 - 4ac = \Delta < 0$, $-a < b \le a \le c$, and $b \ge 0$ if $a = c$.
- All intermediate products use exact `i128` arithmetic with checked divisibility assertions (`rem == 0`).
- **Group-law audit:** On all `16` discriminants, verify identity, inverse `(a, -b, c)`, commutativity, associativity (`32` random triples per discriminant), exact generator order $G^{h(\Delta)} = I$ and $G \neq I$, and exact match with exhaustive reduced-form count $h(\Delta)$ `[pcc:unverified]`.

### 2.3 Live Hafner–McCurley Index Calculus vs Matched `Cl(Delta)` Pollard $\rho$
- **Factor base $\mathcal{F}_B$:** All split prime ideals $\mathfrak{p}_\ell = (\ell, b_\ell, c_\ell)$ with prime $\ell \le B$ and $\left(\frac{\Delta}{\ell}\right) = +1$ (for $\ell = 2$: $\Delta \equiv 1 \pmod 8$, $\mathfrak{p}_2 = (2, 1, (1-\Delta)/8)$).
- **Smoothness bound $B$:** Deterministic $L_\Delta(1/2)$-motivated schedule $B(\Delta) = \max\big(23, \lceil c_0 \exp(\tfrac{1}{2}\sqrt{\ln|\Delta| \ln\ln|\Delta|}) \rceil\big)$ (with adaptive growth if $|\mathcal{F}_B| < 5$ or rank deficit occurs).
- **Relation collection & verification:** Sample random exponent combinations $G^u \cdot \prod_{j \in S} \mathfrak{p}_j^{e_j}$, Gauss-reduce to $(a, b, c)$ with $a \le \sqrt{|\Delta|/3}$, trial-divide $a$ over $\mathcal{F}_B$, determine exact ideal signs $s_\ell \in \{+1, -1\}$, and **directly re-verify** $\mathrm{reduce}(\prod \mathfrak{p}_\ell^{s_\ell v_\ell}) == (a, b, c)$ on `100%` of harvested relations.
- **Exact linear algebra & DLP solve:** Solve the overdetermined full-rank system over $\mathbb{F}_{h(\Delta)}$ for $\{\log_G(\mathfrak{p}_j)\}_{j=1}^r$, verify $G^{\log_G(\mathfrak{p}_j)} == \mathfrak{p}_j$ on `100%` of factor-base primes, and solve `2` deterministic targets $H = G^k$ per discriminant (`32` total $\mathrm{Cl}(\Delta)$ DLP solves) via individual-log smoothing $H \cdot G^w \sim \prod \mathfrak{p}_j^{s_j v_j}$, verifying $G^{k_{\mathrm{rec}}} == H$ on `100%` of solves `[pcc:unverified]`.
- **Matched baseline:** Solve the exact same `32` $\mathrm{Cl}(\Delta)$ DLP targets with $W = 16$ cycle-free Pollard $\rho$ in $\mathrm{Cl}(\Delta)$, measuring exact group operations (compositions + reductions) and fitting OLS log-log exponents with `95%` confidence intervals vs $\log_2 h(\Delta)$.

## 3. Panel 2 — Three Concrete $\mathrm{Cl}(\mathcal{O}) \leftrightarrow E(\mathbb{F}_p)$ Transfer Bridges

### 3.1 Bridge (B1): Frobenius-Ideal Scalar Collapse (`32` Curves, `12..20b`)
- **Corpus (`32` curves):** `4` curves each at `12, 13, 14, 15, 16, 17, 18` bits (`28` curves) plus `2` curves each at `19, 20` bits (`4` curves), all strictly prime-order ordinary curves $E/\mathbb{F}_p: y^2 = x^3 + Ax + B$ ($j(E) \notin \{0, 1728\}$, $N = \#E(\mathbb{F}_p)$ prime, trace $t_E = p + 1 - N \neq 0$).
- **Order stratification:** Explicitly includes both maximal-order curves ($v = 1$, $\Delta_\pi = t_E^2 - 4p = \Delta_K$ fundamental) and non-maximal volcano curves ($v > 1$, $\Delta_\pi = v^2 \Delta_K$ with nontrivial conductor $v \ge 2$).
- **Audit (`10,240` point evaluations):** On `320` deterministic affine points $P \in E(\mathbb{F}_p)$ per curve (`32 * 320 = 10,240` points `[pcc:unverified]`):
  1. Verify $\pi(P) = (x(P)^p, y(P)^p) == P$.
  2. Verify $\pi^2(P) - [t_E]\pi(P) + [p]P == \mathcal{O}$ and $[1 - t_E + p]P == \mathcal{O}$.
  3. For `4` deterministic pairs $(a, b) \in \mathbb{Z}^2$ per point (`40,960` endomorphism evaluations `[pcc:unverified]`), verify $([a]P + [b]\pi(P)) == [(a + b) \bmod N] P$ with `0` non-scalar deviations.
  4. On all non-maximal ($v > 1$) curves, verify that every maximal-order generator $\omega = (\pi - r)/d$ ($d \mid v$, $\gcd(d, N) = 1$) acts as the pure scalar $[(1 - r) d^{-1} \bmod N]$ on $E(\mathbb{F}_p)$.

### 3.2 Bridge (B2): $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$ Smooth-Ideal Isogeny-Walk Equivariance & Loop Collapse (`24` Curves, `12..18b`)
- **Corpus (`24` curves):** `4` prime-order ordinary curves each at `12..16b` and `2` each at `17..18b` (`24` curves total `[pcc:unverified]`), each having at least two split primes $\ell \in \{3, 5, 7, 11\}$ with $\left(\frac{\Delta_\pi}{\ell}\right) = +1$ (horizontal $\mathbb{F}_p$-rational $\ell$-isogeny directions on the volcano crater).
- **Exact Kohel–Vélu $\ell$-isogenies ($\ell \in \{3, 5, 7, 11\}$):**
  - Kernel polynomials $h_K(X) \in \mathbb{F}_p[X]$ of degree $(\ell - 1)/2$ are extracted directly via Frobenius eigenspace GCDs on the exact $\ell$-th division polynomial $\psi_\ell(X)$: $g_1 = \gcd(\psi_\ell, X^p \psi_\lambda^2 - \phi_\lambda)$ and $g_2 = \gcd(g_1, f^{(p-1)/2} \psi_\lambda^3 - \tilde{\omega}_\lambda)$.
  - Codomain curves $E'$ and point maps $\phi(x, y) = (x', y')$ are computed via Kohel's closed-form power-sum & derivative Vélu formulas over $\mathbb{F}_p$.
- **Four exact measurements per curve:**
  1. **Equivariance & dual-isogeny verification:** Walk `4` deterministic $B$-smooth ideal paths $\mathfrak{a} = \prod \ell_i^{e_i}$ of length `4..6` per curve across `4` targets $Q = [k]P$, verifying `100.0%` exact $Q_{\mathfrak{a}} == [k] P_{\mathfrak{a}}$, curve membership on $E_{\mathfrak{a}}$, homomorphism preservation $\phi_{\mathfrak{a}}(P + Q) == \phi_{\mathfrak{a}}(P) + \phi_{\mathfrak{a}}(Q)$, and exact dual-isogeny composition $\hat{\phi}_{\mathfrak{a}}(\phi_{\mathfrak{a}}(P)) == [\mathrm{N}(\mathfrak{a})] P$ and $\hat{\phi}_{\mathfrak{a}}(\phi_{\mathfrak{a}}(Q)) == [\mathrm{N}(\mathfrak{a})] Q$ `[pcc:unverified]`.
  2. **Coordinate-transfer MI audit:** Across `64` distinct scalars $k$ and visited orbit curves $E_{\mathfrak{a}}$, measure binned mutual information $I(x(Q_{\mathfrak{a}}); k)$ (8×8 quantile/mod bins) against `8` Fisher–Yates permutation-null replicates, reporting mean `MI`, `MI_null`, and `|Z|` `[pcc:unverified]`.
  3. **Transported factor-base `3`-point relation yield:** Compare homogeneous ($P_i + P_j = P_k$) and target-shifted ($P_i + P_j + P_k = Q_{\mathfrak{a}}$) relation counts on transported factor bases $\mathcal{F}_{\mathfrak{a}} = \phi_{\mathfrak{a}}(\mathcal{F})$ ($B = 24$) vs the base curve $E$ (exact ratio `1.000000` by bijectivity), and compare fresh $x$-interval factor bases on $E_{\mathfrak{a}}$ vs $E$ `[pcc:unverified]`.
  4. **Closed $\mathrm{Cl}(\mathcal{O})$-relation loop collapse:** Run a non-backtracking BFS over $\{3, 5, 7, 11\}$-isogenies in $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$ until a genuine nontrivial cycle $\mathfrak{a} \mathfrak{b}^{-1} = (\alpha)$ closes a loop $\phi_{\text{loop}}: E \to E$ (via the unique isomorphism $\iota: E_{\mathfrak{b}} \xrightarrow{\sim} E_{\mathfrak{a}}$ and dual walk $\hat{\phi}_{\mathfrak{b}} \circ \phi_{\mathfrak{a}}$). Evaluate $\phi_{\text{loop}}$ on $P$ and on `4` independent targets $Q_r = [k_r] P$, verifying exact $\phi_{\text{loop}}(P) == [c_{\text{loop}}] P$ and $\phi_{\text{loop}}(Q_r) == [c_{\text{loop}}] Q_r$ with identical $k$-independent eigenvalue $c_{\text{loop}} \bmod N$ and `0.000000` bits of mutual information with $k$ `[pcc:unverified]`.

### 3.3 Bridge (B3): Smooth-Norm Principal-Ideal Search vs Matched $W = 16$ Pollard $\rho$ (`12..18b`)
- **Corpus (`96` ECDLP instances):** All `24` curves of (B2) (`12..18b`) × `4` deterministic scalar-blind targets $Q = [k]P$ per curve (`96` arbitrary targets), plus `24` planted $B$-smooth-$k$ positive-check targets (`1` per curve) `[pcc:unverified]`.
- **Three exact arms (all `100%` verified `[k_rec]P == Q`) `[pcc:unverified]`:**
  1. `pollard_rho_w16`: Matched $W = 16$ cycle-free Teske adding walk with Brent cycle detection and deterministic restart on degenerate collisions.
  2. `smooth_single_blind`: Single-sided enumerator of $B$-smooth integers / principal-ideal norms modulo $N$ (starting from $L_N(1/2)$ smoothness tier $B_0$ and expanding smoothness tiers without duplicates until $[s]P == Q$). Also verified on the `24` planted smooth-$k$ targets to confirm the enumerator genuinely prioritizes $B$-smooth scalars `[pcc:unverified]`!
  3. `smooth_mitm`: Multiplicative smooth-norm meet-in-the-middle search with baby-step table $S_1$ of size $M = \lceil \sqrt{N} \rceil$ ($B$-smooth products, growing $B$ lazily to reach size $M$) and giant-step smooth probes $[s_2^{-1} \bmod N] Q \in S_1 P$.
- **Cost accounting:** Exact `group_ops` (EC point additions/doublings), `ops30` (group ops + table/inversion overhead scaled into canonical 30-op units), raw ideal-step count (generous 1-op-per-probe lower bound), and wall-clock time, with OLS log-log scaling exponents and `95%` CIs across `12..18b` `[pcc:unverified]`.

## 4. Panel 3 — Core Lean 4 Formalization (`lean/ClassGroupIdealTransfer.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only, `lake build` `< 5 s`) proving `>= 35` theorems covering:
1. Binary quadratic form $\mathrm{SL}_2(\mathbb{Z})$ discriminant invariance ($S$, $T_k$, general unimodular $M$) and Gauss reduction bound $3a^2 \le -\Delta$.
2. Frobenius fixed-point scalar collapse for linear and arbitrary polynomial endomorphisms in $\mathbb{Z}[\pi]$ and non-maximal order denominators $d \mid v$.
3. Group-homomorphism equivariance along arbitrary smooth isogeny chains, dual-isogeny norm law, bijective relation-count preservation, and exact class-group loop $k$-independence.
4. Blind smooth-ideal MITM product covering bound $|S_1| \cdot |S_2| \ge N$, quadratic birthday floor $(|S_1| + |S_2|)^2 \ge 4N$, and single-sided expected hit-time bound `[pcc:unverified]`.

## 5. Invalidating & Censoring Conditions
- Any failure of binary quadratic form group laws, reduced-form count mismatch, unverified $\mathrm{Cl}(\Delta)$ relation, or failed $\mathrm{Cl}(\Delta)$ DLP verification invalidates Panel 1.
- Any failure of $\mathrm{Cl}(\Delta)$ index calculus to achieve scaling exponent `< 0.50` invalidates the Panel 1 positive control.
- Any point off-curve, non-homomorphic Vélu evaluation, dual-isogeny mismatch, or failed `[k_rec]P == Q` check invalidates Panel 2.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 3.
- Any step exceeding its wall-time budget is recorded censored and never silently dropped.
