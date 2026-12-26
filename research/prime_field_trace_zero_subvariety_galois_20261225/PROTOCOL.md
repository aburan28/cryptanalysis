# Protocol: Frey–Lange Trace-Zero Subvarieties $T_n(E)$, Galois Descent, and Base-Change Extension Index Calculus vs Cold Prime-Order $E(\mathbb{F}_p)$ ECDLP (`PRIME-GALOIS-DESCENT-ARTIN-SCHREIER-TRACE-ZERO-VARIETY-20261225`)

- **Study ID:** `PRIME-GALOIS-DESCENT-ARTIN-SCHREIER-TRACE-ZERO-VARIETY-20261225`
- **Expspec ID:** `EXP-PTZV-001`
- **Branch:** `research/prime-trace-zero-subvariety-galois-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero registered claim IDs are minted.

## 1. Research Questions

For a prime-field elliptic curve $E/\mathbb{F}_p: y^2 = x^3 + a x + b$ ($p > 3$ prime, Frobenius trace $t = p + 1 - N$, $N = \#E(\mathbb{F}_p)$ prime) and prime extension degree $n \in \{3, 5\}$, the Frey–Lange trace-zero subvariety
$$T_n(E) = \ker\bigl(\operatorname{Tr}_{\mathbb{F}_{p^n}/\mathbb{F}_p} : E(\mathbb{F}_{p^n}) \to E(\mathbb{F}_p)\bigr), \qquad \operatorname{Tr}_n(P) = \sum_{j=0}^{n-1} \pi^j(P)$$
satisfies $\#T_n(E) = \#E(\mathbb{F}_{p^n}) / \#E(\mathbb{F}_p) = \Theta(p^{n-1})$, exact orthogonal direct-sum splitting $E(\mathbb{F}_{p^n}) = E(\mathbb{F}_p) \oplus T_n(E)$ whenever $n \nmid N$, an $O(1)$ Frobenius endomorphism $\pi(x, y) = (x^p, y^p)$ satisfying $\pi^2 + \pi + 1 = 0$ on $T_3(E)$ (yielding a $6$-fold $\langle -1, \pi \rangle$ symmetry speedup $\approx \sqrt{6} \approx 2.45\times$ in Pollard $\rho$ `[pcc:unverified]`), exact Semaev–Frey–Lange compression $S_3(x, x^p, x^{p^2}) = e_2^2 - 4 e_1 e_3 - 2 a e_2 - 4 b e_1 + a^2 = 0$, and $O(p^{2 - 2/n})$ extension index calculus ($O(p^{4/3}) < O(p^{3/2}) = |E(\mathbb{F}_{p^3})|^{1/2}$ `[pcc:unverified]`).

We rigorously test whether trace-zero projection, Galois descent, or base-change into $T_n(E)$ or $E(\mathbb{F}_{p^n})$ can yield **any** sub-$\rho$ ($< O(\sqrt{N})$) shortcut for a cold coordinate-only prime-order $E(\mathbb{F}_p)$ ECDLP across five panels:

- **Q1 (Panel 1 — Live $E(\mathbb{F}_{p^3})$ & $T_3(E)$ Exact Orthogonal Splitting, Frobenius $\pi$ Positive Control A, and Sub-$\rho$ $O(p^{4/3})$ IC):** Across `16` prime-field curves $E(\mathbb{F}_p)$ (`p` in `5b..11b`, `#T_3(E)` in `10b..22b`, `#E(F_{p^3})` in `15b..33b`) with explicit irreducible cubic extensions $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(f_3(u))$, do all curves satisfy `100.0%` exact Weil–Hasse trace-zero cardinality $\#T_3(E) = p^2 + (t - 1)p + (t^2 + t + 1)$ and $\#E(\mathbb{F}_{p^3}) = \#E(\mathbb{F}_p)\cdot \#T_3(E)$, `100.0%` orthogonal splitting $P = P_{\mathbb{F}_p} + P_{T_3}$, `100.0%` $\pi^2 + \pi + 1 = 0$ and $S_3(x, x^p, x^{p^2}) = 0$ compression, a live $\approx \sqrt{6}$ (`2.45x`) Frobenius-quotient $\langle -1, \pi \rangle$ Pollard $\rho$ speedup on $T_3(E)$ (`96/96` verified), and live $O(p^{4/3})$ trace-zero subspace index calculus + sparse Wiedemann LA on $E(\mathbb{F}_{p^3})$ strictly beating bare $E(\mathbb{F}_{p^3})$ Pollard $\rho$ (`OLS < 0.445` vs `~0.50` in $\log_2 |E(\mathbb{F}_{p^3})|$) (`[pcc:unverified]`)?
- **Q2 (Panel 2 — Live $T_5(E)$ Exact Quintic Trace-Zero Positive Control B):** Across `8` prime-field curves over explicit irreducible quintic extensions $\mathbb{F}_{p^5} = \mathbb{F}_p[u]/(f_5(u))$ (`p` in `5b..8b`), do all curves satisfy exact `#T_5(E) = #E(F_{p^5}) / #E(F_p)`, `100.0%` 5-term Frobenius annihilation $\sum_{j=0}^4 \pi^j(P_{T_5}) = \mathcal{O}$ (`400/400` points), and exact $E(\mathbb{F}_p) \cap T_5(E) = \{\mathcal{O}\}$ (`[pcc:unverified]`)?
- **Q3 (Panel 3 — Core Prime-Field Cold $E(\mathbb{F}_p)$ Triple Obstruction across `28` Curves `12b..18b`, `28,000` Targets):**
  - **(3A)** Does $T_1(E) = \ker(\operatorname{id}) = \{\mathcal{O}\}$ hold trivially at $n = 1$, and does base-changing all `28,000` cold targets $(G, Q_i = [k_i]G) \in E(\mathbb{F}_p)$ into $E(\mathbb{F}_{p^3})$ and applying $\phi_{T_3}(P) = [3]P - \operatorname{Tr}_3(P)$ annihilate `28,000 / 28,000` (`100.0%`) to $\mathcal{O}$ (`[pcc:unverified]`)?
  - **(3B)** Does the exact congruence $\#T_3(E) + N(2p + t + 2) = 3(p^2 + p + 1)$ yield the exact embedding-degree equivalence $N \mid \#T_3(E) \iff N \mid (p^2 + p + 1) \iff \operatorname{ord}_N(p) = 3$ (verified positively on an explicit $k = 3$ MNT control curve!), while on `28/28` cold curves ($k \ne 3$) $\gcd(N, \#T_3(E)) = 1$ holds and masked targets $Q'_i = Q_i + R_i$ satisfy $\phi_{T_3}(Q'_i) = \phi_{T_3}(R_i)$ identically with `AUC ~ 0.50` and `MI_bc ~ 0.000` bits (`[pcc:unverified]`)?
  - **(3C)** Does base-change Gaudry–Diem $O(p^{2 - 2/n})$ incur a strictly super-$\rho$ scaling penalty for every $n \ge 2$ (`+213.3` bits at $n = 3$ and `+281.6` bits at $n = 5$ on `256b` prime-order curves) (`[pcc:unverified]`)?
- **Q4 (Panel 4 — Live End-to-End 5-Arm Benchmark):** Across `28` cold prime-order curves (`12b..18b`) plus the $E(\mathbb{F}_{p^3})$ / $T_3(E)$ positive controls, does `cold_ec_pollard_rho_w16_neg` (`112/112` verified, $O(\sqrt{N})$, $O(1)$ RAM) strictly dominate both `cold_ec_t3_projection_probe` (`0/28` solves, `100%` annihilated) and `cold_ec_basechange_efp3_ic_cost` (`28/28` losses, super-$\rho$ $O(p^{4/3})$ vs $O(p^{1/2})$) (`[pcc:unverified]`)?
- **Q5 (Panel 5 — Core Lean 4 Formalization):** Can Weil–Hasse $T_3, T_5$ cardinality factorizations, the exact $k = 3$ and $k = 5$ embedding-degree divisibility equivalences, $S_3$ symmetric compression, $n = 1$ triviality, $n = 3, 5$ cold annihilation and masked invariance, coprime direct-sum $\operatorname{Hom} = \{0\}$ orthogonality, and the universal super-$\rho$ inequality $2 - 2/n > 1/2$ ($\forall n \ge 2$) plus `secp256k1` `256b` penalties be proved in zero-dependency Lean 4 (`v4.34.1`, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `< 15 s` build) (`[pcc:unverified]`)?

## 2. Panel 1: Live $E(\mathbb{F}_{p^3})$ & $T_3(E)$ Exact Orthogonal Splitting, Frobenius $\pi$ Control, and $O(p^{4/3})$ IC

### 2.1 Curve Corpus (`16` Curves, `5b..11b`) + `1` MNT $k = 3$ Positive Control
- Deterministically generate `16` prime-field curves $E(\mathbb{F}_p): y^2 = x^3 + a x + b$ across `panel1_bit_schedule` (`5..11b`) with prime $p > 5$, prime $N = \#E(\mathbb{F}_p) > 3$, $N \nmid (p^2 + p + 1)$ ($k \ne 3$), and largest prime factor $r \mid \#T_3(E)$ satisfying $r > \#T_3(E) / 16$ (for clean cyclic prime-order $T_3(E)$ subgroups), plus an explicit irreducible cubic $f_3(u) = u^3 + c_1 u + c_0 \in \mathbb{F}_p[u]$ (checked root-free over $\mathbb{F}_p$).
- Separately construct `1` explicit $k = 3$ MNT-type control curve ($N > 3$ prime with $N \mid (p^2 + p + 1)$) and verify live that $N \mid \#T_3(E)$ (`gcd(N, #T_3(E)) == N`), demonstrating both directions of our congruence theorem (`[pcc:unverified]`).

### 2.2 Exact Identities Verified on `100%` of Curves & `1,600` Points
For each of the `16` curves:
1. Exact Weil–Hasse identity: `#T_3(E) == p^2 + (t - 1)p + (t^2 + t + 1)`, `#E(F_{p^3}) == N * #T_3(E)`, and `#T_3(E) + N*(2*p + t + 2) == 3*(p^2 + p + 1)`.
2. Across `100` random points $P \in E(\mathbb{F}_{p^3})$ (`1,600` total): compute $P_{\mathbb{F}_p} = [3^{-1} \bmod N]\operatorname{Tr}_3(P)$ and $P_{T_3} = P - P_{\mathbb{F}_p}$, and verify:
   - $P_{\mathbb{F}_p} + P_{T_3} = P$, $\pi(P_{\mathbb{F}_p}) = P_{\mathbb{F}_p}$, $[N]P_{\mathbb{F}_p} = \mathcal{O}$,
   - $\pi^2(P_{T_3}) + \pi(P_{T_3}) + P_{T_3} = \mathcal{O}$, $[#T_3(E)]P_{T_3} = \mathcal{O}$,
   - Whenever $P_{T_3} \ne \mathcal{O}$: $S_3(x, x^p, x^{p^2}) = 0$ and $e_2^2 - 4 e_1 e_3 - 2 a e_2 - 4 b e_1 + a^2 = 0$ where $(e_1, e_2, e_3) \in \mathbb{F}_p^3$ are the elementary symmetric invariants of $(x, x^p, x^{p^2})$ (`[pcc:unverified]`).
3. Across `20` random pairs $(P_1, P_2)$ per curve (`320` total) on the $\mathbb{F}_p$-subspace $x = c u$, verify our exact $O(1)$ cubic Weil-restriction $S_3(c_1 u, c_2 u, x_S) = 0$ solver recovers $(c_1, c_2)$ with `100.0%` accuracy (`[pcc:unverified]`).

### 2.3 Live Frobenius-Quotient $\langle -1, \pi \rangle$ $6$-Fold Symmetry Pollard $\rho$ on $T_3(E)$
- On the first `12` curves (`5b..10b`, `8` targets per curve = `96` targets total), work in the prime-order subgroup $G_{T_3} \in T_3(E)$ of order $r \mid \#T_3(E)$.
- Compute the exact Frobenius eigenvalue $\lambda_\pi \in \mathbb{F}_r$ satisfying $\pi(G_{T_3}) = [\lambda_\pi]G_{T_3}$ and $\lambda_\pi^2 + \lambda_\pi + 1 \equiv 0 \pmod r$.
- Run BOTH bare $W = 16$ Pollard $\rho$ on $T_3(E)$ and $\langle -1, \pi \rangle$ Frobenius-quotient $W = 16$ Pollard $\rho$ (canonicalizing each state to the lexicographically minimal element in $\{\pm P, \pm \pi(P), \pm \pi^2(P)\}$ and updating $(a, b) \bmod r$ by $\pm \lambda_\pi^j$, with deterministic fruitless-cycle escape).
- Verify `96/96` exact $[k_{\text{rec}}]G_{T_3} == Q_{T_3}$ for both arms and measure the mean speedup ratio $\text{ops}_{\text{bare}} / \text{ops}_{\text{frob}}$ (`[pcc:unverified]`).

### 2.4 Live $O(p^{4/3})$ Trace-Zero Subspace Index Calculus + Sparse Wiedemann on $E(\mathbb{F}_{p^3})$ vs Bare $E(\mathbb{F}_{p^3})$ Pollard $\rho$
- On `10` curves (`panel1_ic_bit_schedule`, `5b..9b`, `|E(F_{p^3})|` spanning `~13b..26b`, `2` targets per curve = `20` solves per arm):
  - **Bare $E(\mathbb{F}_{p^3})$ Pollard $\rho$:** Solve $Q = [k]G$ directly in the cyclic group of order $M = N \cdot r \approx p^3$ (generic $O(M^{1/2}) = O(p^{3/2})$ scaling).
  - **Trace-Zero Subspace Index Calculus + Sparse Wiedemann ($O(p^{4/3})$):**
    - Solve the $E(\mathbb{F}_p)$ component in $O(p^{1/2})$ via $W = 16$ Pollard $\rho$.
    - On the $T_3(E)$ subgroup of prime order $r \approx p^2$, build a factor base $\mathcal{F} \subset T_3(E)$ of size $B = \lceil c_0 \cdot p^{2/3} \rceil$ from the $S_3$-compressed trace-zero subspace, precompute $\mathcal{F} + \mathcal{F}$ ($\frac{1}{2}B^2 = O(p^{4/3})$ ops), collect $B + 4$ linear relations $a_i G_{T_3} + b_i Q_{T_3} = P_u + P_v$ ($O(p^2/B) = O(p^{4/3})$ ops), and solve the resulting weight-4 sparse homogeneous linear system over $\mathbb{F}_r$ via **scalar Wiedemann (Berlekamp–Massey)** in $O(B^2) = O(p^{4/3})$ field ops.
    - Recombine via CRT modulo $N \cdot r$ and verify `20/20` exact $[k_{\text{rec}}]G == Q$ in $E(\mathbb{F}_{p^3})$!
  - Note on transparency: We report both the live $T_3(E)$ subspace IC + Wiedemann total ops (scaling as $O(p^{4/3}) = O(|E(\mathbb{F}_{p^3})|^{4/9})$) and the analytical Gaudry–Diem $S_4$ Weil-restriction double-large-prime complexity on generic $E/\mathbb{F}_{p^3}$ (which shares the exact same $O(p^{4/3}) = O(|E(\mathbb{F}_{p^3})|^{4/9})$ scaling exponent), contrasting both against bare $E(\mathbb{F}_{p^3})$ Pollard $\rho$'s $O(|E(\mathbb{F}_{p^3})|^{1/2}) = O(p^{3/2})$ (`[pcc:unverified]`).

## 3. Panel 2: Live $T_5(E)$ Exact Quintic Trace-Zero Verification Positive Control B

- On `8` prime-field curves (`panel2_bit_schedule`, `5b..8b`, prime $N > 5$) with explicit irreducible quintic extensions $\mathbb{F}_{p^5} = \mathbb{F}_p[u]/(f_5(u))$ (verified irreducible over $\mathbb{F}_p$ by checking no roots in $\mathbb{F}_p$ and $\gcd(u^{p^2} - u, f_5(u)) = 1$):
  - Verify exact $\#T_5(E) = p^4 + (t-1)p^3 + (t^2-2t+1)p^2 + (t^3-3t^2-2t-1)p + (t^4+t^3+t^2+t+1)$, exact $\#E(\mathbb{F}_{p^5}) = N \cdot \#T_5(E)$, and exact $\#T_5(E) \equiv 5(p^4+p^3+p^2+p+1) \pmod N$.
  - Across `50` random points per curve (`400` total), verify `100.0%` exact orthogonal splitting $P = P_{\mathbb{F}_p} + P_{T_5}$, exact 5-term Frobenius annihilation $\sum_{j=0}^4 \pi^j(P_{T_5}) = \mathcal{O}$, $[#T_5(E)]P_{T_5} = \mathcal{O}$, and $E(\mathbb{F}_p) \cap T_5(E) = \{\mathcal{O}\}$ (`[pcc:unverified]`).

## 4. Panel 3: Core Prime-Field Cold $E(\mathbb{F}_p)$ Triple Obstruction (`28` Curves `12b..18b`, `28,000` Targets)

Deterministically generate `28` cold prime-order curves $E(\mathbb{F}_p)$ (`4` per bit-size across `12b..18b`, prime $p$, prime $N = \#E(\mathbb{F}_p) > 3$, $k \ne 3$) and `1,000` cold targets $(G, Q_i = [k_i]G)$ per curve (`28,000` targets total):
- **3A ($n = 1$ Trivial Kernel & Base-Change Annihilation):** Verify $T_1(E) = \{\mathcal{O}\}$ (`0` non-trivial points) and verify that lifting all `28,000` cold targets into $E(\mathbb{F}_{p^3})$ and applying $\phi_{T_3}(P) = [3]P - \operatorname{Tr}_3(P)$ yields $\phi_{T_3}(G) = \mathcal{O}$ and $\phi_{T_3}(Q_i) = \mathcal{O}$ on `28,000 / 28,000` (`100.0%`) targets (`[pcc:unverified]`).
- **3B (Coprime Direct-Sum Orthogonality & Masked $Q' = Q + R$ Zero-Leakage Wall):** Verify $\gcd(N, \#T_3(E)) = 1$ on `28/28` curves. For each of the `28,000` cold targets, form $Q'_i = Q_i + R_i$ with random $R_i = [m_i]H \in T_3(E)$, verify exact algebraic invariance $\phi_{T_3}(Q'_i) == \phi_{T_3}(R_i)$ on `28,000 / 28,000` targets, and measure pooled ROC AUC (predicting $\text{LSB}(k_i)$ and $k_i > N/2$ from trace-zero invariants $(e_1, e_2)$ and $m_i$) and Miller–Madow bias-corrected mutual information $\widehat{\text{MI}}_{\text{bc}}$ (`16 x 16` bins) (`[pcc:unverified]`).
- **3C (Base-Change Gaudry–Diem Super-$\rho$ Scaling Penalty):** Compute exact log-cost ratios of $O(p^{2 - 2/n})$ ($n \in \{2, 3, 5\}$) vs prime-field $O(N^{1/2})$ across all `28` curves and at `256b` (`secp256k1` / `P-256`) (`[pcc:unverified]`).

## 5. Panel 4: Live End-to-End 5-Arm Benchmark (`28` Cold Curves + Controls)

Compare live:
1. `efp3_gaudry_diem_subrho_control` (`20/20` verified on `10` $E(\mathbb{F}_{p^3})$ curves, $O(p^{4/3})$ vs $O(p^{3/2})$ rho),
2. `t3_frobenius_quotient_rho_control` (`96/96` verified on `12` $T_3(E)$ curves, $\approx \sqrt{6}\times$ vs bare $T_3$ rho),
3. `cold_ec_pollard_rho_w16_neg` (`112/112` verified across `28` cold $E(\mathbb{F}_p)$ curves, $O(\sqrt{N})$, $O(1)$ RAM),
4. `cold_ec_t3_projection_probe` (`0/28` cold curves, `0/28,000` cold targets solved),
5. `cold_ec_basechange_efp3_ic_cost` (`28/28` losses against `cold_ec_pollard_rho_w16_neg`, super-$\rho$ $O(p^{4/3})$ vs $O(p^{1/2})$) (`[pcc:unverified]`).

## 6. Panel 5: Core Lean 4 Formalization (`lean/TraceZeroSubvarietyGaloisWall.lean`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`) certifying:
1. Exact $T_3$ and $T_5$ Weil–Hasse cardinality factorizations over $\mathbb{Z}$,
2. Exact congruence identities $\#T_3(E) + N(2p + t + 2) = 3(p^2 + p + 1)$ and $\#T_5(E) \equiv 5\Phi_5(p) \pmod N$, proving $N \mid \#T_3(E) \iff N \mid (p^2 + p + 1) \iff \operatorname{ord}_N(p) = 3$ for prime $N > 3$ and cold-curve coprimality $\gcd(N, \#T_3(E)) = 1$,
3. Semaev $S_3$ symmetric compression identity $S_3(x_1, x_2, x_3) = e_2^2 - 4 e_1 e_3 - 2 a e_2 - 4 b e_1 + a^2$ and $S_3$-symmetry,
4. Abstract Frobenius group action: $n = 1$ triviality ($\ker(\operatorname{Tr}_1) = \{0\}$), $n = 3, 5$ cold annihilation ($\pi(P) = P \implies \phi_n(P) = 0$), masked invariance ($\phi_n(Q + R) = \phi_n(R)$), $\pi^2 + \pi + 1 = 0$ on $T_3$, $6$-fold $\langle -1, \pi \rangle$ orbit closure,
5. Coprime direct-sum orthogonality ($\gcd(N, M) = 1 \implies \operatorname{Hom}(\mathbb{Z}/M, \mathbb{Z}/N) = \{0\}$ and uniform projection fibers),
6. Universal Gaudry–Diem super-$\rho$ wall ($2 - 2/n > 1/2$ for all $n \ge 2$; sub-$\rho$ on $E(\mathbb{F}_{p^n})$ for $n \ge 3$ via $(n-2)^2 > 0$; `256b` `+213` bit and `+281` bit penalties) (`[pcc:unverified]`).

## 7. Execution & Verification Contract

- **Rust Crate:** Zero external dependencies (`Cargo.toml` empty `[dependencies]`), `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `timeout 15 cargo test --release` `< 2 s`.
- **Benchrec:** Clean-tree `tools/benchrec.py` (`commit_dirty: false`, `timeout 30 <binary>`, wall time `< 5 s`, strictly `< 20 s`).
- **Otto & Gate:** Pinned Otto certificate checker (`otto verify`, `otto audit --reverify` exit `0`), `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf}` all `< 64 KiB`, `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
