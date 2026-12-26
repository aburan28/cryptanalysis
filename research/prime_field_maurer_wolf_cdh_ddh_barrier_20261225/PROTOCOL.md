# Protocol: Prime-Field `E(F_p)` Maurer–Wolf Auxiliary-Curve `CDH => DLP` Polynomial-Time Reduction vs Cold Coordinate `DDH`/`CDH` Indistinguishability Barrier (`PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225`)

- **Study ID:** `PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225`
- **Expspec ID:** `EXP-PMWC-001`
- **Branch:** `research/prime-maurer-wolf-cdh-ddh-barrier-20261225`
- **Base Commit:** `e02d4cd259`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, AUC, Z-score, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only), public synthetic curves only.

## 1. Research Questions

Maurer and Wolf proved that any exact Computational Diffie–Hellman (`CDH`) oracle on a prime-order cyclic group $E(\mathbb{F}_p)$ of order $N$ reduces ECDLP to **polynomial time** by executing a smooth-order auxiliary elliptic curve $E_{\text{aux}}(\mathbb{F}_N)$ implicitly inside the exponent $\mathbb{Z}/N\mathbb{Z}$. Conversely, in the generic group model, both `DDH` and `CDH` require $\Omega(\sqrt{N})$ group queries. We test all four links in this barrier end-to-end:

- **Q1 (Panel 1 — Positive Control: Live Maurer–Wolf `CDH => DLP` Reduction & Auxiliary Smoothness Census):** On `16` prime-order elliptic curves $E(\mathbb{F}_p)$ spanning `14..24b` (`4` cold targets per curve = `64` solves), does a genuine end-to-end Maurer–Wolf solver—using an encapsulated opaque `CDH` oracle (which never receives the secret key), implicit $\mathbb{F}_N$ addition/multiplication/inversion/Legendre/Tonelli–Shanks square-root, cyclic $B$-smooth auxiliary curves $E_{\text{aux}}(\mathbb{F}_N)$ ($q_{\max} \le B = \max(31, \lfloor 0.5 b^2 \rfloor)$), and implicit Jacobian product-tree Pohlig–Hellman—recover `64/64` (`100.0%`) exact discrete logarithms (`[k_rec]G == Q`), with polylogarithmic `CDH`-query scaling strictly separated from matched cold $W = 16$ Pollard $\rho$ ($O(N^{0.50})$) `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control 1B: Live `DDH` Distinguishing on Weak Curves):** On `12` supersingular $k = 2$ curves (`14..20b`, reduced Tate pairing $e_N(A, \phi(B)) \stackrel{?}{=} e_N(G, \phi(C))$) and `12` cyclic even-order $2 \mid \#E$ curves (`14..20b`, Kummer $2$-descent homomorphism $\delta_2(P) = ((x(P) - e_0) \mid p)$), do our live distinguishers achieve exact `100.0%` (`AUC = 1.000`) `DDH` distinguishing on $k = 2$ pairing curves and exact `~50.0%` (`AUC ~ 0.750`) parity-bit `DDH` distinguishing on $2 \mid \#E$ curves `[pcc:unverified]`?
- **Q3 (Panel 3 — Cold Prime-Order `E(F_p)` Coordinate-Only `DDH` & Approximate-`CDH` Audit):** Across `32` prime-order curves $E(\mathbb{F}_p)$ (`12..20b`), `32,768` real DDH triples $([a]G, [b]G, [ab]G)$ vs `32,768` random triples $([a]G, [b]G, [c]G)$ (`65,536` total triples), does ANY of `8` coordinate/algebraic/statistical distinguishers—including normalized $x$-product, Legendre triple product, Semaev $S_3(x_A, x_B, x_C)$ statistic, $x(A \pm B) - x(C)$ proximity, LSB XOR parity, out-of-sample `8x8` mutual-information log-likelihood, out-of-sample degree-`<= 2` ridge classifier/regressor, and `3`-point secant determinant Legendre symbol—achieve non-negligible `DDH` or approximate-`CDH` advantage (`AUC` outside `[0.49, 0.51]` or `|pooled Z| >= 2.0`) `[pcc:unverified]`?
- **Q4 (Panel 4 — Constructive Lean 4 Formal Verification):** Can we prove constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only): (a) the exact Maurer–Wolf implicit field homomorphism and Fermat-inversion theorem, (b) smooth-order Pohlig–Hellman CRT reconstruction soundness and complexity bound, (c) the generic-group $O(q^2 / N)$ `DDH`/`CDH` query lower bound via Schwartz–Zippel degree-2 collision counting, and (d) the weak-curve pairing and parity-bit positive controls `[pcc:unverified]`?

## 2. Panel 1: Live End-to-End Maurer–Wolf `CDH => DLP` Solver (`16` Curves `14..24b`, `64` Solves)

### 2.1 Prime-Order Curve Corpus & Encapsulated `CDH` Oracle
- Sample `16` prime-order curves $E(\mathbb{F}_p): y^2 = x^3 + A x + B_c$ deterministically from `SEEDS.json` (`panel1_curve_gen`) across bit-lengths `[14, 14, 15, 15, 16, 16, 18, 18, 19, 19, 20, 20, 22, 22, 24, 24]`, with prime $p$, exact prime order $N = \#E(\mathbb{F}_p)$ (certified by Hasse-interval BSGS + `[N]G == O` + Miller–Rabin primality), $N \ne p$, and $j(E) \notin \{0, 1728\}$.
- **Opaque `CdhOracle` boundary:** `CdhOracle::new(curve, G, N)` takes ONLY public curve parameters and NEVER receives any target secret $k$. Given arbitrary curve points $(P, Q) \in E(\mathbb{F}_p)^2$, `oracle.cdh(P, Q)` resolves discrete logs privately via its internal BSGS+cache and returns $[u v \bmod N]G$, incrementing `cdh_queries`. The Maurer–Wolf solver operates exclusively on `EcPoint` values and has zero access to scalars.

### 2.2 Smooth Auxiliary Curve $E_{\text{aux}}(\mathbb{F}_N)$ & Smoothness Census
- For each curve order $N$ (bit-length $b$), set smoothness bound $B = \max(31, \lfloor 0.5 b^2 \rfloor)$.
- Search curves $E_{\text{aux}} / \mathbb{F}_N : Y^2 = X^3 - 3 X + b_{\text{aux}}$ ($b_{\text{aux}} = 1, 2, \dots$) for the first **cyclic** curve whose exact point count $M = \#E_{\text{aux}}(\mathbb{F}_N)$ (computed via Hasse-interval BSGS + quadratic-twist verification) has largest prime factor $q_{\max} \le B$, together with an explicit generator $P_{\text{aux}}$ of exact order $M$.
- Independently sample `64` auxiliary curves $E_{\text{aux}} / \mathbb{F}_N$ per prime $N$ (`1,024` auxiliary curves total) from `panel1_aux_census` to measure the empirical $B$-smoothness fraction and median largest prime factor across $14..24$ bits.

### 2.3 Implicit $\mathbb{F}_N$ & $E_{\text{aux}}(\mathbb{F}_N)$ Solver Pipeline
For each of `4` cold targets $Q = [k]G$ per curve (`64` targets total):
1. Shift $\tilde{x}_d = Q + [d]G = [k + d]G$ for $d = 0, 1, 2, \dots$ until $\tilde{w} = \tilde{x}_d^3 - 3 \tilde{x}_d + b_{\text{aux}} G$ satisfies the implicit Legendre test $\tilde{w}^{(N-1)/2} = +G$.
2. Compute the implicit square root $\tilde{y}_d = \sqrt{\tilde{w}}$ via $\tilde{w}^{(N+1)/4}$ when $N \equiv 3 \pmod 4$ or **implicit Tonelli–Shanks** when $N \equiv 1 \pmod 4$, verifying $\mathrm{CDH}(\tilde{y}_d, \tilde{y}_d) = \tilde{w}$.
3. Lift to the implicit point $\tilde{P} = (\tilde{x}_d, \tilde{y}_d, G)$ on $E_{\text{aux}}(\mathbb{F}_N)$ in Jacobian coordinates.
4. Execute **implicit product-tree Pohlig–Hellman** across all prime-power factors $q_i^{e_i} \parallel M$, solving each prime-order subproblem with implicit BSGS ($s = \lceil \sqrt{q_i} \rceil$) and **implicit Montgomery batch inversion** (`1` Fermat inversion $\tilde{z}^{N-2}$ per batch), and recombine $m \bmod M$ via exact CRT.
5. Compute $x([m] P_{\text{aux}}) \in \mathbb{F}_N$ **explicitly** on $E_{\text{aux}}(\mathbb{F}_N)$, set $k_{\text{rec}} = (x([m] P_{\text{aux}}) - d) \bmod N$, and verify $[k_{\text{rec}}]G = Q$.
6. Run matched cold $W = 16$ cycle-free Pollard $\rho$ (Brent cycle detection) on the exact same `64` `(E, G, Q)` targets, verifying $[k_{\text{rec}}]G = Q$ on `64/64` solves, and fit OLS log-log scaling slopes vs $N$ (`95%` CIs) for both `cdh_queries` and `rho_steps`.

## 3. Panel 2: Weak-Curve `DDH` Positive Controls (`24` Curves `14..20b`)

1. **Supersingular `k = 2` Tate Pairing (`12` Curves, `14..20b`):** Sample primes $p \equiv 3 \pmod 4$ with $N = (p + 1)/4$ prime; $E(\mathbb{F}_p): y^2 = x^3 + x$ with distortion map $\phi(x, y) = (-x, i y)$ over $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$ and reduced Tate pairing $e_N(P, \phi(Q)) = f_{N, P}(\phi(Q))^{(p^2 - 1)/N}$. Verify non-degeneracy and bilinearity on `12/12` curves, then score `256` real DDH + `256` random triples per curve (`6,144` total) via $e_N(A, \phi(B)) \stackrel{?}{=} e_N(G, \phi(C))$.
2. **Even-Order `2 | #E` `2`-Descent (`12` Curves, `14..20b`):** Sample curves $E(\mathbb{F}_p): y^2 = (x - e_0)(x^2 + u x + v)$ with cyclic order $\#E(\mathbb{F}_p) = 2 N$ ($N$ odd prime, $u^2 - 4v$ QNR mod $p$), verifying $\delta_2(P) = ((x(P) - e_0) \mid p)$ satisfies $\delta_2(P + Q) = \delta_2(P)\delta_2(Q)$ and $\delta_2(G) = -1$ on `12/12` curves. Score `256` real DDH + `256` random triples per curve (`6,144` total) via the parity match $(\delta_2(A) = -1 \land \delta_2(B) = -1) \iff (\delta_2(C) = -1)$.

## 4. Panel 3: Cold Prime-Order `E(F_p)` Coordinate-Only `DDH` & Approx-`CDH` Audit (`32` Curves, `65,536` Triples)

Sample `32` prime-order curves (`12..20b`, `4` per bit-length in `{12, 13, 14, 15, 16, 17, 18, 20}`) and `1,024` real DDH triples + `1,024` random triples per curve (`32,768` vs `32,768`). Evaluate all `8` distinguishers:
1. `d1_norm_x_prod`: $x(A) x(B) x(C) / p^3$,
2. `d2_legendre_prod`: $(x(A)|p)(x(B)|p)(x(C)|p)$,
3. `d3_semaev_s3_stat`: $S_3(x(A), x(B), x(C)) / p$ (and Legendre QR indicator $(S_3 | p)$),
4. `d4_add_sub_prox`: circular distance $\min(|x(A+B)-x(C)|, |x(A-B)-x(C)|)/(p/2)$,
5. `d5_lsb_xor_parity`: $\mathrm{LSB}(x(A)) \oplus \mathrm{LSB}(x(B)) \oplus \mathrm{LSB}(x(C))$,
6. `d6_mi_8x8`: `8x8` binned `(x(A), x(B))` vs `x(C)` mutual information (bits) and out-of-sample (50/50 split) log-likelihood ratio AUC,
7. `d7_deg2_ridge`: out-of-sample (50/50 split, $\lambda = 1.0$) degree-`<= 2` (`28`-feature) ridge classifier on `(x(A), y(A), x(B), y(B), x(C), y(C))` plus approximate-`CDH` degree-`<= 2` regression $R^2$ predicting $x(C)/p$ from `(x(A), y(A), x(B), y(B))`,
8. `d8_secant_det_leg`: Legendre symbol of $\det\bigl(\begin{smallmatrix}1&x_A&y_A\\1&x_B&y_B\\1&x_C&y_C\end{smallmatrix}\bigr) \bmod p$.

Compute exact tie-corrected ROC AUC and pooled two-sample $Z$-score for each distinguisher across all `32` curves.

## 5. Panel 4: Constructive Core Lean 4 Formalization (`>= 55` Theorems, `0 sorry`)

File: `lean/MaurerWolfCdhDdhBarrier.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `lake build < 15 s`, `0 sorry`, standard axioms only). Proves:
1. Maurer–Wolf implicit ring isomorphism $\mathbb{F}_N \cong (G, +, \mathrm{cdh})$, Fermat's Little Theorem, exact implicit multiplicative inversion $\mathrm{cdh}^{N-2}$, implicit Legendre/square-root soundness, and shift recovery;
2. Smooth-order Pohlig–Hellman pairwise-coprime CRT reconstruction uniqueness/existence, prime-power digit lifting, and $O(\sum \sqrt{q_i})$ complexity bound;
3. Generic-group `DDH` and `CDH` $\le O(q^2 / N)$ Schwartz–Zippel degree-2 collision bound and $\Omega(\sqrt{N})$ query lower bound;
4. Bilinear-pairing `DDH` collapse and even-order parity-bit `50%` (`AUC = 3/4`) distinguishing identity.

## 6. Invalidating & Censoring Conditions
- Any Panel 1 solve failing `[k_rec]G == Q` or any non-smooth auxiliary curve ($q_{\max} > B$) invalidates Panel 1.
- Any Panel 2 Tate pairing failing bilinearity/non-degeneracy or any $\delta_2$ failing homomorphism parity invalidates Panel 2.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
