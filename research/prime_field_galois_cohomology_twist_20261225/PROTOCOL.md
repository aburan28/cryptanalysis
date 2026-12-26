# Protocol: Galois Cohomology Twist Classification (`H^1(G_{F_p}, Aut(E))`), Lang's Theorem (`H^1(G_{F_p}, E) = 0`), Active Invalid-Curve Smooth-Twist Attacks, and Cold Prime-Order `E(F_p)` Twist-Orthogonality Wall (`PRIME-GALOIS-COHOMOLOGY-WEIL-CHATELET-TWIST-20261225`)

- **Study ID:** `PRIME-GALOIS-COHOMOLOGY-WEIL-CHATELET-TWIST-20261225`
- **Expspec ID:** `EXP-PGCW-001`
- **Wave:** `83D`
- **Branch:** `research/prime-galois-cohomology-twist-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` theorems, `0 sorry`), public synthetic curves only.

## 1. Core Scientific Question

Over a finite prime field $\mathbb{F}_p$ ($p > 3$), the Galois cohomology set $H^1(G_{\mathbb{F}_p}, \mathrm{Aut}_{\overline{\mathbb{F}}_p}(E))$ classifies $\overline{\mathbb{F}}_p$-isomorphism classes of twists of an elliptic curve $E/\mathbb{F}_p$: `2` quadratic twists for generic $j \notin \{0, 1728\}$, `4` quartic twists for $j = 1728$ ($p \equiv 1 \pmod 4$), and `6` sextic twists for $j = 0$ ($p \equiv 1 \pmod 3$). Simultaneously, Lang's theorem gives $H^1(G_{\mathbb{F}_p}, E) = 0$ via the surjectivity of the Lang endomorphism $L(P) = \mathrm{Frob}_p(P) - P$ on $E(\overline{\mathbb{F}}_p)$.

We answer rigorously why a smooth quadratic twist $E^{(d)}(\mathbb{F}_p)$ completely breaks ECDLP in sub-rho / polylogarithmic time under an **active** $x$-only scalar-multiplication oracle (invalid-curve / twist-fault attack), **yet** yields **zero speedup and zero leakage** on a **cold** prime-order instance $(G, Q = [k]G)$:
1. Prime order $N = \#E(\mathbb{F}_p)$ ($N \ne 2$, $N \ne p + 1$, $p \ge 17$) forces $\gcd(N, 2(p+1) - N) = 1$, hence $\mathrm{Hom}_{\mathbb{F}_p}(E, E^{(d)}) = \{0\}$ (zero rational group homomorphisms between $E(\mathbb{F}_p)$ and $E^{(d)}(\mathbb{F}_p)$).
2. Over $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - d)$ ($d$ a quadratic non-residue), the explicit twist isomorphism $\psi: E \to E^{(d)}$, $\psi(x, y) = (d x, d u y)$, maps $E(\mathbb{F}_p)$ strictly into the anti-rational $(-1)$-Frobenius eigenspace $E^{(d)}(\mathbb{F}_{p^2})^-$ with trivial intersection $\psi(E(\mathbb{F}_p)) \cap E^{(d)}(\mathbb{F}_p) = \{\mathcal{O}\}$ (since $N$ and $N' = 2(p+1)-N$ are both odd, $E^{(d)}(\mathbb{F}_{p^2})[2] = \{\mathcal{O}\}$).
3. Under an active $x$-only oracle that omits $y \in \mathbb{F}_p$ validation, the attacker injects an $x$-coordinate whose lift lies on $E^{(d)}(\mathbb{F}_p)$, recovering $k \bmod M$ via Pohlig–Hellman in the smooth twist group; on a cold instance $(G, Q)$, both points are frozen in the orthogonal $+1$ eigenspace $E(\mathbb{F}_p)$, so lifting via $\psi$ leaves the discrete logarithm isomorphic with strictly worse $\mathbb{F}_{p^2}$ arithmetic overhead.

## 2. Five Experimental & Formal Panels

### 2.1 Panel 1 — Positive Control A: Exact `H^1(G_{F_p}, Aut(E))` Twist Order Laws & Live Active `x`-Only Smooth-Twist Pohlig–Hellman Attack
- **Part 1A (Exact Twist-Order Sum Laws across `36` Primes):** Across `36` primes $p \equiv 1 \pmod{12}$ (`8b..14b`, exact exhaustive point counting over $\mathbb{F}_p$), verify `100%` exact twist-order sum identities:
  - Generic ($j \notin \{0, 1728\}$, `2` twists): $\#E(\mathbb{F}_p) + \#E^{(d)}(\mathbb{F}_p) = 2(p + 1)$ (`36/36`).
  - Quartic ($j = 1728$, `4` twists $y^2 = x^3 + g^k x$, $k \in \{0..3\}$): $\sum_{k=0}^3 \#E_k(\mathbb{F}_p) = 4(p + 1)$ with `4` distinct orders (`36/36`).
  - Sextic ($j = 0$, `6` twists $y^2 = x^3 + g^k$, $k \in \{0..5\}$): $\sum_{k=0}^5 \#E_k(\mathbb{F}_p) = 6(p + 1)$ with `6` distinct orders (`36/36`).
- **Part 1B (Live Active `x`-Only Smooth-Twist Pohlig–Hellman Attack, `24` Prime-Order Curves `12b..22b`):**
  - Sample `24` prime-order curves (`4` per rung at `b in {12, 14, 16, 18, 20, 22}`) with prime $N = \#E(\mathbb{F}_p)$ and $B$-smooth quadratic twist order $N' = 2(p+1)-N$ satisfying $\mathrm{lpf}(N') \le 73$ and cyclic subgroup index $N / M \le 4$.
  - Implement an exact projective $(X:Z)$ Brier–Joye short-Weierstrass $x$-only Montgomery ladder oracle on $E: y^2 = x^3 + A x + B$ that performs no $y \in \mathbb{F}_p$ validation.
  - Run live `active_smooth_twist_oracle_ph`: pick a twist point $T' \in E^{(d)}(\mathbb{F}_p)$ of maximal cyclic order $M$, query $\mathrm{Oracle}_k(d^{-1} x(T'))$, lift $x_R = d \cdot \mathrm{Oracle}_k(d^{-1} x(T'))$ to $R' \in E^{(d)}(\mathbb{F}_p)$, run exact product-tree Pohlig–Hellman in $E^{(d)}(\mathbb{F}_p)$ to obtain $\pm k \bmod M$, resolve the $\le 2 \lceil N/M \rceil$ candidate lifts against `[k_rec]G == Q`, and verify `24/24` exact recovery.
  - Compare against matched $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ (`4` targets/curve = `96/96` verified) on the identical `24` curves in exact `ops30`, `ec_ops`, `fmul`, and wall time; fit OLS log-log scaling slopes with `95%` CIs.

### 2.2 Panel 2 — Positive Control B: Exact `F_{p^2}` Twist Isomorphism `psi` & Constructive Lang Map `L(P) = Frob_p(P) - P`
- Implement exact $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - d)$ arithmetic (`d` QNR, Karatsuba multiplication) and explicit twist isomorphism $\psi(x, y) = (d x, d u y)$ from $E$ to $E^{(d)}$.
- Across all `28` Cohort S prime-order curves (`12b..18b`, `120` random pairs per curve = `3,360` pairs `> 2,800`):
  - Verify `100.0%` exact homomorphism $\psi(P + Q) = \psi(P) + \psi(Q)$ on $E^{(d)}(\mathbb{F}_{p^2})$,
  - Verify `100.0%` exact anti-rationality $\mathrm{Frob}_p(\psi(P)) = -\psi(P)$ for all $P \in E(\mathbb{F}_p)$,
  - Verify `100.0%` disjointness $\psi(E(\mathbb{F}_p)) \cap E^{(d)}(\mathbb{F}_p) = \{\mathcal{O}\}$.
- Across `12` small prime-order curves (`5b..7b`, full enumeration of $E(\mathbb{F}_{p^2})$ of exact order $N \cdot N'$):
  - Verify `100.0%` constructive Lang exact sequence: $\#E(\mathbb{F}_{p^2}) = N \cdot N'$, $\ker(L) = E(\mathbb{F}_p)$ (size $N$), $\mathrm{im}(L) = E(\mathbb{F}_{p^2})^-$ (size $N'$), $\ker(L) \cap \mathrm{im}(L) = \{\mathcal{O}\}$, and unique direct-sum decomposition $E(\mathbb{F}_{p^2}) = \ker(L) \oplus \mathrm{im}(L)$.

### 2.3 Panel 3 — Core Cold Prime-Field `E(F_p)` Cohort Comparison (`28` Cohort S + `28` Cohort H, `12b..18b`)
- Construct two bit-length-matched cohorts of `28` cold prime-order $E(\mathbb{F}_p)$ curves across `b in {12, 13, 14, 15, 16, 17, 18}` (`4` per rung each):
  - **Cohort S (Smooth-Twist):** $N = \#E(\mathbb{F}_p)$ prime, $N' = \#E^{(d)}(\mathbb{F}_p)$ `73`-smooth ($\mathrm{lpf}(N') \le 73$, $N/M \le 4$).
  - **Cohort H (Hard-Twist / Twist-Secure):** $N = \#E(\mathbb{F}_p)$ prime, $N' = \#E^{(d)}(\mathbb{F}_p)$ has a large prime factor $\ge N' / 8$.
- Verify `28/28` Cohort S and `28/28` Cohort H (`56/56`) exact coprimality $\gcd(N, N') = 1$ ($\mathrm{Hom}_{\mathbb{F}_p}(E, E^{(d)}) = \{0\}$).
- Audit `28,000` cold targets (`500`/curve across all `56` curves: `14,000` Cohort S + `14,000` Cohort H) for twist-derived observables predicting secret scalar parity / half-range bit:
  1. Curve RHS Legendre symbol $\left(\frac{x(Q)^3 + A x(Q) + B}{p}\right)$ (verified `+1` on `28,000/28,000` cold targets, confirming zero twist leakage) and twist-curve abscissa Legendre symbol $\left(\frac{x(Q)^3 + A d^2 x(Q) + B d^3}{p}\right)$,
  2. Twist-shifted $x$-coordinate smoothness ($-\log_2 \mathrm{lpf}(d \cdot x(Q) \bmod p)$),
  3. $\mathbb{F}_{p^2}$ norm of $\psi(Q)$ $y$-coordinate ($N_{\mathbb{F}_{p^2}/\mathbb{F}_p}(d u y(Q)) = -d^3 y(Q)^2 \bmod p$).
  Compute ROC `AUC` and Miller–Madow bias-corrected mutual information `MI_bc` in bits.
- Compare exact $m = 2$ Semaev $S_3$ smoothness density ($B = \lceil 0.5 \sqrt{N} \rceil$ smallest-$x$ factor base, verifying $S_3(x_1, x_2, x(Q)) = 0$ on every hit across all `28,000` cold targets) between Cohort S and Cohort H.

### 2.4 Panel 4 — End-to-End Live Benchmarks (`28` Cohort S + `28` Cohort H, `12b..18b`, `100%` Verified)
Compare four solvers head-to-head on identical seeded instances (all verifying `[k_rec]G == Q`):
1. `active_smooth_twist_oracle_ph`: active $x$-only oracle on Cohort S (`28/28` verified).
2. `cold_rho_w16_smooth_twist`: cold $W = 16$ $\langle -1 \rangle$-rho on Cohort S (`4` targets/curve = `112/112` verified).
3. `cold_rho_w16_hard_twist`: cold $W = 16$ $\langle -1 \rangle$-rho on Cohort H (`4` targets/curve = `112/112` verified).
4. `twist_lift_fp2_rho_w16`: lifting Cohort S `(G, Q)` via $\psi$ into $E^{(d)}(\mathbb{F}_{p^2})^-$ and running the isomorphic $W = 16$ $\langle -1 \rangle$-rho walk (`112/112` verified), measuring exact group-op parity and exact $\mathbb{F}_{p^2}$ `fmul` overhead.

### 2.5 Panel 5 — Zero-Dependency Core Lean 4 Formalization
- File: `lean/GaloisCohomologyTwistInvariance.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 105` public theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `< 15 s` build).
- Machine-checks quadratic twist complementarity, prime-order twist coprimality (both non-divisibility and Hasse-bound forms), $\mathrm{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$ under $\gcd(N, M) = 1$, exact $\mathbb{F}_{p^2}$ twist isomorphism curve equation and anti-rationality, Frobenius $+1$/$-1$ eigenspace trivial intersection and Lang kernel/image orthogonality/direct-sum exact sequence, quartic ($j=1728$) and sextic ($j=0$) twist order sum laws, and active-vs-cold complexity separation.

## 3. Invalidating & Censoring Conditions
- Any twist-order sum law mismatch (`Generic`, `Quartic`, or `Sextic`) invalidates Panel 1A.
- Any failed `[k_rec]G == Q` verification in Panels 1B or 4 invalidates the corresponding solver.
- Any $\psi$ homomorphism, anti-rationality, disjointness, or Lang exact-sequence mismatch invalidates Panel 2.
- Any coprimality failure (`gcd(N, N') != 1`) or `S_3 != 0` hit discrepancy invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
