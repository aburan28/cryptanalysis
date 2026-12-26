# Protocol: Quartic-Extension Genus-5 Humbert Cover (`F_{q^4}`) vs Prime-Field `E(F_p)` Obstruction (`PRIME-QUARTIC-HUMBERT-G5-COVER-VS-FP-20261225`)

- **Study ID:** `PRIME-QUARTIC-HUMBERT-G5-COVER-VS-FP-20261225`
- **Expspec ID:** `EXP-PQHG-001`
- **Lead Audited:** `LEAD-TRF-quartic-genus5-humbert-cover`
- **Branch:** `research/prime-quartic-humbert-g5-cover-vs-fp-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 65` theorems, `0 sorry`), public synthetic curves only.

## 1. Core Scientific Question

For an elliptic curve $E$ defined over a **quartic extension field $\mathbb{F}_{q^4}$** ($q$ odd, $\#E(\mathbb{F}_{q^4}) \sim q^4$, Pollard $\rho$ cost $O(q^2)$), a **genus-$5$ twisted Humbert cover** $H_5 \subset \mathbb{P}^4$ (a smooth complete intersection of $3$ diagonal quadrics admitting $(\mathbb{Z}/2\mathbb{Z})^4$ sign-flip automorphisms and explicit quotient morphisms onto elliptic curves) enables Diem–Gaudry–Thériault (`GTTD`) double-large-prime index calculus on $\operatorname{Jac}(H_5)(\mathbb{F}_q)$ in $O(q^{2 - 2/5}) = O(q^{1.60})$, genuinely beating $O(q^2)$ Pollard $\rho$ on $E(\mathbb{F}_{q^4})$ by $\Theta(q^{0.40})$.

We directly audit `LEAD-TRF-quartic-genus5-humbert-cover` on the prime-field transfer question: can a **same-field genus-$5$ Humbert cover** over a prime field $\mathbb{F}_p$ ($n = 1$), OR base-changing $E_1(\mathbb{F}_p) \to E_1(\mathbb{F}_{p^4})$ and descending to a genus-$5$ Humbert cover over $\mathbb{F}_p$, EVER yield a sub-$O(p^{1/2})$ algorithm for prime-order $E(\mathbb{F}_p)$ ECDLP?

- **Q1 (Panel 1 — Positive Control: Explicit Smooth $H_5 \subset \mathbb{P}^4$, $5$-Quotient Splitting & $\mathbb{F}_{q^4}$ Win):** Do our explicitly constructed smooth diagonal Humbert curves $H_5 \subset \mathbb{P}^4$ (`12` curves over odd primes `8..13b`) satisfy `100.0%` exact smoothness ($\operatorname{rank}(J(P)) = 3$), exact $|(\mathbb{Z}/2\mathbb{Z})^4| = 16$ automorphism action, `100.0%` validity of all $5$ explicit degree-$8$ elliptic quotient maps $\pi_k : H_5 \to E_k$, `100.0%` exact Kani–Rosen point-count splitting $\#H_5(\mathbb{F}_p) + 4(p+1) = \sum_{k=1}^5 \#E_k(\mathbb{F}_p)$, and `100.0%` exact hyperplane-section $8$-point canonical relation pushforward $\sum_{j=1}^8 \pi_k(P_j) = \mathcal{O}_{E_k}$, alongside a verified $\mathbb{F}_{q^4}$ Weil-descent regime where $O(q^{1.60}) < O(q^{2.00})$ by $q^{0.40}$ (`2^{25.6}x` at $q = 2^{64}$ / `256b`) `[pcc:unverified]`?
- **Q2 (Panel 2 — Same-Field $\mathbb{F}_p$ `8`-Point Hyperplane Audit, `5`-Quotient Coprime Orthogonality & Base-Change Trapping):** When fixing $3$ factor-base points $P_1, P_2, P_3 \in B_H \subset H_5(\mathbb{F}_p)$ to generate a $\mathbb{P}^3$ hyperplane pencil intersecting $H_5$ in $5$ residual points $P_4..P_8$, does the residual splitting rate match the exact random null $(|B_H|/p)^5 / 5!$ (and exact finite-population hypergeometric rate) with `max |Z| < 2.0` (zero enrichment), do the remaining $4$ elliptic quotients $E_2..E_5$ yield strictly `0` extra `mod r_1` rank and `100.0%` fiber cancellation $\pi_{1,*}(\pi_k^*(Q)) = \mathcal{O}_{E_1}$, and does base-changing $E_1(\mathbb{F}_p) \to E_1(\mathbb{F}_{p^4})$ trap $E_1(\mathbb{F}_p)$ in the $1$-dimensional $\operatorname{Frob}_p = +1$ eigenspace with $\gcd(r_1, \#E_1(\mathbb{F}_{p^4}) / \#E_1(\mathbb{F}_p)) = 1$ so $g = 5$ descent still costs $\Omega(p^{1.60})$ `[pcc:unverified]`?
- **Q3 (Panel 3 — Live End-to-End `n = 4` vs `n = 1` Cost & Cold `W = 16` Pollard $\rho$ Verification):** Across `16` smooth Humbert curves spanning `10..20b` (`64` cold blind targets total), does cold $W = 16$ Montgomery-batched cycle-free Pollard $\rho$ verify `64/64` (`100%`) solves at OLS slope `~0.50` and $O(1)$ RAM (`< 2 KiB`), while live $H_5(\mathbb{F}_p)$ $8$-relation hyperplane search and calibrated $g = 5$ GTTD scaling grow at slope `1.600` in $\log_2 p$, exposing the exact `+1.10` exponent penalty (`2^{281.6}x` worse at `256b` prime field) `[pcc:unverified]`?
- **Q4 (Machine-Checked Lean 4 Formalization):** Can complete-intersection adjunction ($g = 5$, $\deg = 8$, $2g-2 = 8$), $|(\mathbb{Z}/2\mathbb{Z})^4| = 16$ character-table $5$-quotient splitting, Bézout $8$-point canonical pushforward linearity, exact GTTD $g = 5$ exponent $8/5 = 1.60$, the Quartic-Extension Win Theorem ($8/5 < 2$, gap $2/5$), the Prime-Field $n = 1$ Obstruction Theorem ($8/5 > 1/2$, penalty $11/10$), and $5$-quotient coprime orthogonality be formally certified in zero-dependency core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1: Positive Control — Explicit Smooth Genus-`5` Humbert Curves & `F_{q^4}` `O(q^{1.60}) < O(q^2)` Regime

### 2.1 Explicit Smooth Humbert Curve Corpus (`12` Curves, `8..13b`)
For each prime bit-length in `[8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13]` (`SEEDS.json`), deterministically generate an odd prime $p > 3$ and generic pairs $(a_i, b_i) \in \mathbb{F}_p^2$ ($i = 0..4$) defining
$$
H_5 \subset \mathbb{P}^4: \quad \sum_{i=0}^4 X_i^2 = 0, \quad \sum_{i=0}^4 a_i X_i^2 = 0, \quad \sum_{i=0}^4 b_i X_i^2 = 0
$$
subject to:
1. All $\binom{5}{3} = 10$ three-by-three minors of $M = \begin{pmatrix} 1 & \cdots & 1 \\ a_0 & \cdots & a_4 \\ b_0 & \cdots & b_4 \end{pmatrix}$ are nonzero mod $p$ (guaranteeing geometric smoothness over $\overline{\mathbb{F}}_p$).
2. Solving $M \cdot (X_0^2, \dots, X_4^2)^T = 0$ yields $X_0^2 = s, X_1^2 = t, X_j^2 = u_j s + v_j t$ ($j = 2, 3, 4$) with $5$ pairwise distinct branch roots in $\mathbb{P}^1(\mathbb{F}_p)$, giving $5$ explicit smooth Weierstrass elliptic quotients $E_1, \dots, E_5$ (one for each omitted coordinate $X_k$) and explicit degree-$8$ morphisms $\pi_k : H_5 \to E_k$.
3. Minimal cofactor on the target quotient $E_1$: $\#E_1(\mathbb{F}_p) = 4 r_1$ with $r_1$ an odd prime (since diagonal Humbert curves over $\mathbb{F}_p$ have full rational $2$-torsion $E_k[2] \subset E_k(\mathbb{F}_p)$, making $h = 4$ the exact algebraic minimum) AND $\gcd(r_1, 2 \cdot \prod_{k=2}^5 \#E_k(\mathbb{F}_p)) = 1$.

### 2.2 Exact Algebraic Geometry Checks (`100.0%` Required)
- Enumerate all $\mathbb{F}_p$-points of $H_5(\mathbb{F}_p)$ across all `12` curves.
- Verify $Q_0(P) = Q_1(P) = Q_2(P) = 0$ and exact Jacobian rank $\operatorname{rank}(J(P)) = 3$ on `100.0%` of points.
- Verify all `16` projective sign-flip automorphisms $(\mathbb{Z}/2\mathbb{Z})^4$ preserve $H_5(\mathbb{F}_p)$ (`100.0%` exact).
- Verify `100.0%` point-map validity $\pi_k(P) \in E_k(\mathbb{F}_p)$ for all $P \in H_5(\mathbb{F}_p)$ and all $k \in \{1..5\}$.
- Verify exact Kani–Rosen trace/point-count identity $\#H_5(\mathbb{F}_p) + 4(p+1) = \sum_{k=1}^5 \#E_k(\mathbb{F}_p)$ on `12/12` curves.
- Verify exact hyperplane-section $8$-point canonical relation pushforward $\sum_{j=1}^8 \pi_k(P_j) = \mathcal{O}_{E_k}$ for all $k \in \{1..5\}$ on `100.0%` of splitting $\mathbb{P}^4$ hyperplanes (cross-checking our algebraic $4$-step norm + degree-$8$ root solver against full brute-force point scan on `8..10b` curves).

### 2.3 Quartic-Extension `F_{q^4}` Positive Control
- Construct live quartic-extension elliptic curves $E / \mathbb{F}_{q^4}$ over $q \in \{7, 11, 13, 17, 19, 23\}$ verifying exact $4$-dimensional Weil-restriction order $\#E(\mathbb{F}_{q^4}) \sim q^4$ vs base-field curve order $\sim q$ and exact $g = 5 = 4 + 1$ twisted Humbert Jacobian dimension.
- Evaluate the calibrated $g = 5$ GTTD/Diem double-large-prime cost model ($|B| = q^{4/5}$, relation search + $B^2$ Wiedemann $= O(q^{8/5}) = O(q^{1.60})$) vs $E(\mathbb{F}_{q^4})$ Pollard $\rho$ ($O(q^2)$) across $\log_2 q \in \{8, 12, 16, 20, 24, 32, 48, 64\}$ (`32b..256b` quartic fields), verifying the exact $q^{0.40}$ win (`2^{25.6}x` at $q = 2^{64}$).

## 3. Panel 2: Same-Field Prime `F_p` (`n = 1`) Hyperplane Relation Audit, `5`-Quotient Orthogonality & Base-Change Trapping

Using the `12` explicit smooth Humbert curves (`8..13b`) from Panel 1:
1. **Residual Splitting Probability Audit:** Select a factor base $B_H \subset H_5(\mathbb{F}_p)$ of fraction $\alpha = 0.65$ (`|B_H| = round(0.65 * #H_5)`). For `30,000` random hyperplanes per curve (`360,000` total) drawn from $\mathbb{P}^3$ pencils through $3$ fixed points $(P_1, P_2, P_3) \in B_H^3$, compute the exact degree-$5$ residual polynomial $R_5(x)$ via our $4$-step norm solver, count exact $5$-point residual splits in $H_5(\mathbb{F}_p)$ and in $B_H$, and compare against both the asymptotic random null $(|B_H|/p)^5 / 5!$ and the exact finite-population null $\frac{1}{5!} \prod_{j=0}^4 \frac{|B_H|-3-j}{\#H_5-3-j}$ (with binomial $Z$-scores).
2. **`5`-Quotient Coprime Orthogonality:**
   - Pull back split fibers $\pi_k^{-1}(Q)$ ($k \in \{2..5\}$) to $8$ points on $H_5(\mathbb{F}_p)$ and push forward via $\pi_1$, verifying $\sum_{P \in \pi_k^{-1}(Q)} \pi_1(P) = \mathcal{O}_{E_1}$ on `100.0%` of fibers.
   - Compute exact $\mathbb{F}_{r_1}$-rank of $E_1$ relation matrices before and after appending pushed relations from $E_2, E_3, E_4, E_5$, verifying strictly `0` extra `mod r_1` rank on `12/12` curves.
3. **Base-Change $E_1(\mathbb{F}_p) \to E_1(\mathbb{F}_{p^4})$ Frobenius Trapping:**
   - Compute exact $\#E_1(\mathbb{F}_{p^4}) = (p+1-t_1)(p+1+t_1)(p^2+1+t_1^2-2p)$ and verify exact $\mathbb{F}_{p^4}$ arithmetic Frobenius invariance $\operatorname{Frob}_p(P) = P$ on `64` points per curve (`768/768`).
   - Verify $\gcd(r_1, \#E_1(\mathbb{F}_{p^4})/\#E_1(\mathbb{F}_p)) = 1$ on `12/12` Humbert $E_1$ curves AND $\gcd(\#E(\mathbb{F}_p), \#E(\mathbb{F}_{p^4})/\#E(\mathbb{F}_p)) = 1$ on `12/12` cofactor-$1$ prime-order $E(\mathbb{F}_p)$ curves (`8..13b`).

## 4. Panel 3: Live End-to-End `n = 4` vs `n = 1` Cost & Cold `W = 16` Pollard $\rho$ (`10..20b`)

Across `16` explicit smooth Humbert curves spanning `10..20b` (`#E_1(F_p) = 4 r_1`, $r_1$ prime, $\gcd(r_1, 2 \prod_{k=2}^5 \#E_k) = 1$):
1. Run `4` cold blind scalar targets per curve (`64/64` total) with $W = 16$ Montgomery-batched cycle-free Pollard $\rho$ on $E_1(\mathbb{F}_p)[r_1]$, verifying `[k_rec]G == Q` on `64/64` solves, recording `ops30`, `fmul`, `wall_ms`, `peak_bytes` (`< 2 KiB`), and OLS scaling slope vs $\log_2 r_1$ and $\log_2 p$.
2. Benchmark live $H_5(\mathbb{F}_p)$ $8$-relation hyperplane-pencil solving (`200` trials/curve) and calibrate the exact $g = 5$ GTTD cost model (`|B| = p^{4/5}`, total cost $\Theta(p^{1.60})$, OLS slope `= 1.600` in $\log_2 p$).
3. Compare $n = 4$ (`1.60 < 2.00`, win $q^{0.40} = 2^{25.6}\times$ at `256b`) vs $n = 1$ (`1.60 > 0.50`, loss $p^{1.10} = 2^{281.6}\times$ at `256b`).

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization

File: `lean/QuarticHumbertG5CoverVsFp.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 65` proved theorems, `0 sorry`, standard axioms only, `lake build < 15 s`), formalizing complete-intersection adjunction ($g = 5$, $\deg = 8$), $|(\mathbb{Z}/2\mathbb{Z})^4| = 16$ character-table $5$-quotient splitting, Bézout $8$-point pushforward linearity, GTTD $g = 5$ exponent $8/5$, Quartic-Extension Win Theorem ($8/5 < 2$), Prime-Field $n = 1$ Obstruction Theorem ($8/5 > 1/2$), general $n$-extension threshold $n > 4 - 4/g$, and $5$-quotient coprime orthogonality.

## 6. Invalidating & Censoring Conditions
- Any smoothness failure ($\operatorname{rank}(J(P)) \ne 3$), automorphism failure, point-map failure, Kani–Rosen point-count mismatch, or $8$-point hyperplane pushforward failure invalidates Panel 1.
- Any algebraic norm-solver vs brute-force scan mismatch invalidates the hyperplane engine.
- Any nonzero `mod r_1` rank gain from $E_2..E_5$ or fiber non-cancellation invalidates Panel 2 orthogonality.
- Any Pollard $\rho$ solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Lean 4 formalization.
