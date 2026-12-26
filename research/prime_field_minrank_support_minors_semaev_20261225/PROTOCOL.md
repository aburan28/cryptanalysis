# Protocol: Prime-Field `E(F_p)` MinRank, Kipnis–Shamir & Support-Minors Algebraic Modeling of Semaev `S_3`/`S_4` Matrix Pencils & Collinear Secants (`PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225`)

- **Study ID:** `PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225`
- **Expspec ID:** `EXP-PMSM-001`
- **Branch:** `research/prime-minrank-support-minors-semaev-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

Multivariate MinRank cryptanalysis — specifically **Support-Minors (`SM`) modeling** (Bardet et al., Eurocrypt 2020) and **Kipnis–Shamir (`KS`) kernel modeling** — solves genuine low-rank matrix-pencil instances over $\mathbb{F}_p$ in polynomial time whenever the matrix pencil exhibits low target rank $r$. We investigate whether MinRank modeling can exploit low-rank matrix structure in prime-field elliptic-curve relation systems on $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ — specifically the $3 \times 3$ symmetric Semaev Gram matrix $M_3(x_Q)$, the $S_4$ bilinear matrix slices $M_4^{(5\times 5)}(x_3, x_Q)$ and $M_4^{(6\times 6)}(x_3, x_Q)$, the $3 \times 3$ collinear-secant matrix $C(P_1, P_2, Q)$, and the Sylvester-resultant pencil $\operatorname{Sylv}_{x_1}(S_3, P_B)$ — to accelerate $E(\mathbb{F}_p)$ point decompositions over direct $S_3$ F4, exact MITM, or matched Pollard $\rho$:

- **Q1 (Positive Controls — Live `SM` & `KS` Engine Calibration and `3 x 3` Collinear Rank-`2` Detection):** Does our zero-dependency Rust + `msolve 0.11.0` Support-Minors (`SM`) and Kipnis–Shamir (`KS`) engine achieve `100.0%` (`48/48`) exact secret recovery on planted low-rank `F_p` MinRank instances (`r in {1, 2}`, `K in {4, 6, 8}`, `m, n in {4, 5, 6}`) — solving instantaneously at exact linearized degree `b = 1` via `SM` and recovering `100.0%` via live `msolve 0.11.0` `KS` — while also detecting exact `rank(C(P_1, P_2, Q)) == 2` on `100.0%` (`2,400/2,400`) of genuine $E(\mathbb{F}_p)$ relations $P_1 + P_2 = Q$ and `rank == 3` on `100.0%` (`2,400/2,400`) of non-collinear triples across `24` prime-order curves (`12..20b`) `[pcc:unverified]`?
- **Q2 (Algebraic Rank & Determinant Spectrum of `M_3(x_Q)` and `S_4` Matrix Slices):** Writing $S_3(x_1, x_2, x_Q) = [1, x_1, x_1^2] \, M_3(x_Q) \, [1, x_2, x_2^2]^T$ over `32` prime-order curves (`12..20b`), does $\det(M_3(x_Q))$ satisfy the exact closed-form reduced $4$-division polynomial identity
  $$\det(M_3(x_Q)) = 2(x_Q^6 + 5 A x_Q^4 + 20 B x_Q^3 - 5 A^2 x_Q^2 - 4 A B x_Q - 8 B^2 - A^3) = \tilde{\psi}_4(x_Q)$$
  with `100.0%` identity accuracy, yielding full `rank == 3` on `100.0%` (`16,384/16,384`) of prime-order curve points $Q \in E(\mathbb{F}_p)$ (since $4 \nmid N$) and `>= 99.9%` of uniform field abscissas $x \in \mathbb{F}_p$ (`<= 6` twist $4$-torsion zeros per curve), and do both $S_4$ matrix slices ($5 \times 5$ raw bilinear $M_4^{(5\times 5)}(x_3, x_Q)$ and $6 \times 6$ symmetric-coordinate Gram $M_4^{(6\times 6)}(x_3, x_Q)$) exhibit full non-degenerate rank across `8,192` pairs with zero systematic rank drop `[pcc:unverified]`?
- **Q3 (Live `msolve 0.11.0` F4 Comparison vs. Direct `S_3`, Exact MITM & Matched `W = 16` Pollard $\rho$):** Across `p in {103, 307, 1009}` and `|B| in {4, 6, 8, 10}` (`24` planted distinct-abscissa decomposition instances, `96` live `msolve 0.11.0` F4 runs with strict `2 s` per-call timeouts), do Kipnis–Shamir (`KS`), Support-Minors (`SM`), and Sylvester-Resultant MinRank preserve `100.0%` solution-set parity with direct $S_3$ and exact MITM while still hitting the factor-base degree floor `d_F4 >= |B|` and incurring massive peak Macaulay-cell blowups (`>> 10x..1,000x` vs. direct $S_3$) and massive cost overheads vs. exact MITM and matched `W = 16` Pollard $\rho$ `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):** Can we prove the exact $\det(M_3(x_Q)) = \tilde{\psi}_4(x_Q)$ identity over any commutative ring, the `<= 6` root ceiling in any integral domain of char $\ne 2$, exact `SM`/`KS` rank-$r$ equivalences, collinear-secant MinRank ideal containment inside $S_3 = 0$ (plus spurious diagonal degeneracy), factor-base degree floor `deg(P_B) = |B|`, Macaulay monomial inflation, and $\Omega(\sqrt{N})$ preservation in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1: Positive Controls (Planted `F_p` MinRank & `E(F_p)` Collinear-Triple Rank-`2`)

### 2.1 Control 1A — Planted `F_p` MinRank (`SM` & `KS`)
- Field: $p = 1009$.
- Parameter grid (`6` linearizable configurations covering `r in {1, 2}`, `K in {4, 6, 8}`, `m, n in {4, 5, 6}`):
  `(m, n, r, K) in {(4,4,1,4), (5,5,1,6), (6,6,1,8), (5,5,2,4), (6,6,2,4), (6,6,2,6)}`, `8` planted instances per configuration (`48` instances total).
- Underdetermined boundary control: `(6, 6, 2, 8)` (`8` instances), where $m\binom{n}{r+1} = 120 < (K+1)\binom{n}{r} - 1 = 134$, verifying that `b = 1` linearization exhibits kernel dimension `15 > 1` exactly as predicted by Bardet et al.
- Planting protocol: Sample secret $x^* \in (\mathbb{F}_p^*)^K$, full-rank factors $L \in \mathbb{F}_p^{m \times r}$ and $R = [I_r \mid R'] \in \mathbb{F}_p^{r \times n}$, form $M^* = L R$ (verified exact $\operatorname{rank}(M^*) = r$), sample random $M_1, \dots, M_K \in \mathbb{F}_p^{m \times n}$, and set $M_0 = M^* - \sum_{k=1}^K x^*_k M_k$.
- Solvers evaluated on every planted instance:
  1. **Support-Minors (`SM`) at `b = 1`:** Construct the exact $m\binom{n}{r+1} \times (K+1)\binom{n}{r}$ Laplace-expanded bilinear Macaulay matrix over $\mathbb{F}_p$, compute exact RREF and right nullspace, extract $x_k = (x_k c_{T^*}) / c_{T^*}$, and verify exact `x_rec == x*` and `rank(M(x_rec)) == r`.
  2. **Kipnis–Shamir (`KS`) via live `msolve 0.11.0`:** Formulate $M(x) \cdot [K; I_{n-r}] = 0$ ($m(n-r)$ bilinear equations in $K + r(n-r)$ variables), invoke `msolve -g 2 -v 2 -t 1 --signature-f4 0` with a strict `2 s` timeout, parse the reduced DRL Gröbner basis, extract unique `x_rec`, and verify exact `x_rec == x*`.

### 2.2 Control 1B — `E(F_p)` Collinear-Triple `3 x 3` Rank-`2` Detection
- Curves: `24` prime-order curves across `12..20b` (`3` curves per bit-length `b in {12, 13, 14, 15, 16, 17, 18, 20}`), deterministically generated from `SEEDS.json`.
- On each curve, sample `100` genuine distinct-abscissa relations $P_1 + P_2 = Q$ (`2,400` total) and `100` random non-collinear triples $(P_1, P_2, R)$ with $R \ne \pm(P_1 + P_2)$ and distinct abscissas (`2,400` total).
- Compute exact $\operatorname{rank}_{\mathbb{F}_p}(C(P_1, P_2, Q))$ where $C(P_1, P_2, Q) = \begin{pmatrix} 1 & x_1 & y_1 \\ 1 & x_2 & y_2 \\ 1 & x_Q & -y_Q \end{pmatrix}$, verifying `rank == 2` on `2,400/2,400` relations and `rank == 3` on `2,400/2,400` non-collinear triples.

## 3. Panel 2: Exact Algebraic Rank & Determinant Spectrum of `M_3(x_Q)` and `S_4` Matrix Slices

- Curves: `32` prime-order curves across `12..20b` (`4` curves per bit-length `b in {12, 13, 14, 15, 16, 17, 18, 20}`, comprising `3` generic and `1` `j = 0` curve per bit-length).
- **Part 2A (`M_3(x_Q)`):**
  - On each curve, evaluate `M_3(x)` on `512` affine curve points $Q \in E(\mathbb{F}_p)$ (`16,384` total) AND `512` uniform field abscissas $x \in \mathbb{F}_p$ (`16,384` total).
  - Verify `100.0%` exact identity $\det(M_3(x)) \equiv \tilde{\psi}_4(x) \pmod{p}$ on all `32,768` evaluations, exact $S_3(x_1, x_2, x_Q) = v(x_1)^T M_3(x_Q) v(x_2)$ on `16,384` triples, exact `rank(M_3(x_Q)) == 3` on `100.0%` of prime-order curve points, and `rank(M_3(x)) == 3` on `>= 99.9%` of uniform field abscissas (verifying every rank-drop abscissa is a root of $\tilde{\psi}_4$ lying on the quadratic twist $E^d(\mathbb{F}_p)$, and exhausting all $x \in \mathbb{F}_p$ on `12..15b` curves to verify exact root count $\le 6$).
- **Part 2B (`S_4` Matrix Slices):**
  - On each of the `32` curves, sample `256` pairs $(x_3, x_Q)$ of affine curve points (`8,192` pairs total).
  - Build both (i) the unique $5 \times 5$ symmetric bilinear matrix $M_4^{(5\times 5)}(x_3, x_Q)$ in $[1, x_1, x_1^2, x_1^3, x_1^4] \times [1, x_2, x_2^2, x_2^3, x_2^4]$ and (ii) the canonical $6 \times 6$ symmetric Gram matrix $M_4^{(6\times 6)}(x_3, x_Q)$ in degree-$\le 2$ symmetric monomials $[1, e_1, e_2, e_1^2, e_1 e_2, e_2^2]$ ($e_1 = x_1 + x_2, e_2 = x_1 x_2$).
  - Verify `100.0%` (`8,192/8,192`) exact evaluation identity against $\operatorname{Res}_z(S_3(x_1, x_2, z), S_3(x_3, x_Q, z))$ and measure exact ranks over $\mathbb{F}_p$.

## 4. Panel 3: Live `msolve 0.11.0` F4 Comparison vs. Exact MITM & Matched Pollard $\rho$

- Primes & factor-base sizes: `p in {103, 307, 1009}` (deterministic prime-order curve per prime), `|B| in {4, 6, 8, 10}`, `2` planted distinct-abscissa decompositions $Q = P_1 + P_2$ (`x_1 != x_2`, `x_1, x_2 in B`, secant line not through $(0,0)$, no doubling hit $[2]P = \pm Q$ in `B`) per `(p, |B|)` = `24` instances.
- Four live `msolve 0.11.0` F4 arms (`-g 2 -v 2 -t 1 --signature-f4 0`, hard `2 s` per-call timeout, `96` primary runs + `4` raw-unfiltered `KS` diagnostic runs at `p = 307` quantifying the spurious $x_1 = x_2$ diagonal component):
  1. **Direct `S_3` (`2` vars: `x_1, x_2`):** `S_3(x_1, x_2, x_Q) = 0, P_B(x_1) = 0, P_B(x_2) = 0`.
  2. **Kipnis–Shamir (`KS`) Collinear-Secant MinRank (`7` vars: `x_1, y_1, x_2, y_2, k_1, k_2, w`):** `C * [1, k_1, k_2]^T = 0`, curve equations, Rabinowitsch non-degeneracy `w*(x_1 - x_2) - 1 = 0`, and `P_B(x_1) = P_B(x_2) = 0`.
  3. **Support-Minors (`SM`) Collinear-Secant MinRank (`8` vars: `x_1, y_1, x_2, y_2, c_0, c_1, c_2, w`):** maximal `3 x 3` Laplace minors `c_0 - x_1 c_1 + y_1 c_2 = 0`, `c_0 - x_2 c_1 + y_2 c_2 = 0`, `c_0 - x_Q c_1 - y_Q c_2 = 0`, affine chart `c_0 + 2 c_1 + 3 c_2 - 1 = 0`, curve equations, `w*(x_1 - x_2) - 1 = 0`, and `P_B(x_1) = P_B(x_2) = 0`.
  4. **Sylvester-Resultant MinRank (`|B| + 3` vars: `x_2, s_2, u_1..u_{|B|+1}`):** linearized Sylvester matrix pencil `Sylv_{x_1}(S_3, P_B) * [1, u_1, ..., u_{|B|+1}]^T = 0`, `s_2 - x_2^2 = 0`, and `P_B(x_2) = 0`.
- Exact baselines:
  5. **Exact Hash-Table MITM:** Build table of `x(P)` for `P in B` and probe `Q - P` for all `P in B`, verifying `100.0%` exact solution-set parity against all four `msolve` reduced Gröbner bases on every uncensored instance.
  6. **Matched `W = 16` Cycle-Free Pollard $\rho$:** Teske `W = 16`-adding walk with Brent cycle detection across `24` solves on `p in {103, 307, 1009}` (`8` targets per curve) plus `32` solves across the `12..20b` Panel 2 curves (`1` target per curve), verifying `[k_rec]G == Q` on `100.0%` (`56/56`) of solves.

## 5. Panel 4: Zero-Dependency Lean 4 Formalization

File: `lean/MinRankSupportMinorsSemaev.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 55` constructive proved theorems, `0 sorry`, standard axioms only (`#print axioms` checked), `lake build < 15 s` `[pcc:unverified]`.

## 6. Invalidation & Censoring Conditions
- Any failure of Control 1A (`< 48/48` exact recovery in `SM` or `KS`) or Control 1B (`< 2,400/2,400` rank-`2` or `< 2,400/2,400` rank-`3`) invalidates Panel 1.
- Any mismatch in $\det(M_3(x)) = \tilde{\psi}_4(x)$ or $S_3$/$S_4$ matrix-form evaluation parity invalidates Panel 2.
- Any solution-set parity mismatch across uncensored Panel 3 solvers, or any unverified Pollard $\rho$ solve (`[k_rec]G != Q`), invalidates Panel 3.
- Any `msolve` call exceeding `2.0 s` is explicitly recorded as `censored: true` and never silently dropped.
- Any `sorry`, custom axiom, or build failure invalidates Panel 4.
