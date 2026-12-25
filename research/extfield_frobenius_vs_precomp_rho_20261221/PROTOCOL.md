# Protocol: Extension-Field ($\mathbb{F}_{p^2}$ and $\mathbb{F}_{p^3}$) Frobenius-Orbit Index Calculus vs Equal-Memory Precomputed Rho

**Study ID:** `extfield_frobenius_vs_precomp_rho_20261221`
**Rank / Source:** Rank 4 from the IC Bottleneck Review (PR #3040)
**Date frozen:** `2026-12-25T14:15:00Z`
**Status:** Frozen prior to implementation and measurement.

---

## 1. Research Question

Does Frobenius-orbit folding in extension-field elliptic curve index calculus over $\mathbb{F}_{p^2}$ and $\mathbb{F}_{p^3}$ reduce total cost relative to:
1. Non-Frobenius negation-folded extension-field index calculus (`IC_raw`),
2. Cold Frobenius-accelerated Pollard rho (`RHO_pi`), and
3. Equal-memory Bernstein--Lange precomputed-table Pollard rho (`RHO_precomp`),

under one complete base-field $\mathbb{F}_p$ operation cost boundary across both cold ($K = 1$) and amortized multi-target ($K \in \{10, 100\}$) workloads on growing prime-order subgroup ladders?

---

## 2. Relation Semantics and Group Structure

### 2.1 Extension Towers and Frobenius Endomorphism
- **Base field $\mathbb{F}_p$:** odd prime $p$ with exact `CountedFp` accounting for every multiplication (`M`), squaring (`S`), addition/subtraction/negation (`A`), and inversion (`I`), plus breakdown call counts for Legendre symbol tests and Tonelli--Shanks square roots (whose internal `M/S/A` ops are charged directly to `M/S/A` with zero double-counting).
- **Quadratic extension $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - \eta)$:** $\eta \in \mathbb{F}_p^\times$ is the smallest positive quadratic non-residue. Frobenius acts as $\pi(c_0 + c_1 u) = c_0 - c_1 u$ (1 base `A`).
- **Cubic extension $\mathbb{F}_{p^3} = \mathbb{F}_p[w]/(w^3 - \xi)$:** $p \equiv 1 \pmod 3$, $\xi \in \mathbb{F}_p^\times$ is the smallest positive cubic non-residue, and $\omega = \xi^{(p-1)/3} \in \mathbb{F}_p^\times$ is a primitive cube root of unity. Frobenius acts as $\pi(c_0 + c_1 w + c_2 w^2) = c_0 + (\omega c_1) w + (\omega^2 c_2) w^2$ (2 base `M`).

### 2.2 Curves and Prime-Order Trace-Zero Subgroups
- Short Weierstrass curves $E/\mathbb{F}_p : y^2 = x^3 + a x + b$ ($a, b \in \mathbb{F}_p$, $j \notin \{0, 1728\}$).
- Prime-order subgroup $G \subset E(\mathbb{F}_{p^k})$ of prime order $\ell$ such that $\gcd(\ell, \#E(\mathbb{F}_p)) = 1$.
- **Fixed subfield subgroup $W_{\mathrm{fix}} = E(\mathbb{F}_p) = \ker(\pi - 1)$:** because $\gcd(\ell, \#E(\mathbb{F}_p)) = 1$, $W_{\mathrm{fix}} \cap G = \{\mathcal{O}\}$, so $W_{\mathrm{fix}}$ has rank $0$ in $G$ and is excluded by cofactor projection $P \mapsto [h]P$ where $h = \#E(\mathbb{F}_{p^k})/\ell$.
- **Frobenius eigenvalue $t_\pi \pmod \ell$:**
  - On $G \subset E(\mathbb{F}_{p^2})$: $G \subset \ker(1 + \pi)$ (quadratic trace-zero subgroup isomorphic to a subgroup of the quadratic twist $E'(\mathbb{F}_p)$), so $\pi(P) = -P$ and $t_\pi \equiv -1 \pmod \ell$. The combined orbit group $H = \langle \pi, -1 \rangle$ collapses to $\langle -1 \rangle$ of order $2$ (Burnside orbit count on $G \setminus \{\mathcal{O}\}$ is $(\ell - 1)/2$).
  - On $G \subset E(\mathbb{F}_{p^3})$: $G \subset \ker(1 + \pi + \pi^2)$ (cubic trace-zero subgroup), so $\pi(P) = [t_\pi]P$ where $t_\pi^2 + t_\pi + 1 \equiv 0 \pmod \ell$ and $t_\pi \not\equiv \pm 1 \pmod \ell$. The combined orbit group $H = \langle \pi, -1 \rangle$ has order $6$ (Burnside orbit count on $G \setminus \{\mathcal{O}\}$ is $(\ell - 1)/6$; under $\langle \pi \rangle$ alone it is $(\ell - 1)/3$).

### 2.3 Canonical Orbit Representatives and Relation Semantics
- Every point $P \in G \setminus \{\mathcal{O}\}$ is canonicalized to a unique representative $(P_{\mathrm{canon}}, s, r)$ with $P_{\mathrm{canon}} = s \cdot \pi^r(P)$ ($s \in \{+1, -1\}$, $0 \le r < k$), minimizing the lexicographic coordinate tuple $(x, y)$.
- **Factor base:** $B$ distinct $H$-orbits sampled directly on $E(\mathbb{F}_{p^k})$ without discrete-log knowledge (coordinate sampling, square-root lift, cofactor projection into $G$), with the generator orbit $\{G_{\mathrm{gen}}\}_H$ placed at column $0$.
- **Relations:** full-point subgroup relations modulo $\ell$ folded by $H$ into canonical coefficient vectors in $\mathbb{F}_\ell^B$. Duplicate, zero, and unit-scaled rows are filtered before elimination.
- **Linear algebra and verification:** exact Gaussian elimination over $\mathbb{F}_\ell$ produces a pivot-certificate nullspace vector normalized to $\log_{G_{\text{gen}}}(F_0) = 1$, replayed independently against every retained relation. Every solved target $Q$ is verified by explicit scalar multiplication $[l_Q]G_{\text{gen}} = Q$.

---

## 3. Complete Cost Boundary and Multi-Target Accounting

One uniform cost boundary is charged across all arms:
- **Setup / cold phase (paid once per curve):**
  - Factor-base coordinate sampling, Legendre tests, Tonelli--Shanks square roots, rejected candidates, and cofactor projections.
  - Pair-table / large-prime table construction and relation extraction (`IC_raw`, `IC_frob`, `IC_frob_1lp`), or DP precomputation walks (`RHO_precomp`).
  - Exact $\mathbb{F}_\ell$ linear algebra (counted separately as `la_fl_ops` and included in wall-clock time; base-field $\mathbb{F}_p$ ops remain exact `M + S + A + I`).
- **Online / target phase (paid per target $Q$):**
  - Coordinate-only arbitrary target descent (`IC_*`) or online DP walks (`RHO_pi`, `RHO_precomp`).
  - Explicit scalar-multiplication verification $[l_Q]G_{\text{gen}} = Q$.
- **Primary cost metric:** exact base-field operation count `total_fp_ops = M + S + A + I`, reported alongside raw `(M, S, A, I)`, wall-clock time (microseconds), and peak table memory (entry count and bytes).
- **Cold and amortized formulas for $K \in \{1, 10, 100\}$:**
  $$\mathrm{Cost}_{\mathrm{amort}}(K) = \frac{\mathrm{Cost}_{\mathrm{cold}}}{K} + \frac{1}{K} \sum_{i=1}^{K} \mathrm{Cost}_{\mathrm{online}}(Q_i).$$
  Cold cost is $K = 1$. Nested prefixes of the same 100 arbitrary targets per curve are used for $K = 1, 10, 100$.

---

## 4. Experimental Arms

1. **`IC_raw`:** Non-Frobenius negation-folded ($H = \langle -1 \rangle$) pair-table index calculus in $G$.
2. **`IC_frob`:** Frobenius-orbit folded ($H = \langle \pi, -1 \rangle$) pair-table index calculus in $G$.
3. **`IC_frob_1lp`:** Narrow-base ($B_{\mathrm{1lp}} = \lceil 0.65 B_{\mathrm{frob}} \rceil$) Frobenius-orbit index calculus with exact single-large-prime (1LP) merging in $G$.
4. **`RHO_pi`:** Cold Frobenius-accelerated distinguished-point Pollard rho ($H = \langle \pi, -1 \rangle$, 64-branch Teske r-adding walk with deterministic 2-cycle escape), run independently per target with zero precomputation.
5. **`RHO_precomp`:** Equal-memory Bernstein--Lange precomputed-table Pollard rho using the same Frobenius-orbit DP walk, sized to exact peak-memory parity $W = \mathrm{peak\_entries}(\mathrm{IC\_frob})$ on each curve, with DP chain length $L = 2^d \le \min(\sqrt{N_{\mathrm{orb}}/W}, N_{\mathrm{orb}}/(4W))$ ($L \ge 1$).

---

## 5. Ladder Design, Statistical Plan, and Evidence Taxonomy

### 5.1 Growing-Rung Ladders
- **$\mathbb{F}_{p^2}$ ladder:** 4 rungs targeting subgroup bit-lengths $b \in \{10, 12, 14, 16\}$ ($\ell \in [2^{b-1}, 2^b)$), 3 independent curves per rung, $K_{\max} = 100$ arbitrary out-of-base targets per curve (12 curves, 1200 target solves per arm).
- **$\mathbb{F}_{p^3}$ ladder:** 4 rungs targeting subgroup bit-lengths $b \in \{10, 12, 14, 16\}$ ($\ell \in [2^{b-1}, 2^b)$), 3 independent curves per rung, $K_{\max} = 100$ arbitrary out-of-base targets per curve (12 curves, 1200 target solves per arm).
- **Identical target laws:** all five arms solve the exact same 100 coordinate-only arbitrary targets on every curve.

### 5.2 Statistical Plan
- Primary endpoint: geometric-mean ratio of `total_fp_ops` (and wall-clock time) of `IC_frob` relative to `IC_raw`, `RHO_pi`, and `RHO_precomp` at each rung and $K \in \{1, 10, 100\}$.
- Uncertainty: non-parametric cluster bootstrap (2000 resamples, seed derived from `SEEDS.json`) resampling at the curve-target cluster level, reporting 95% percentile confidence intervals. A CI containing $1.0$ is classified as **inconclusive**, never equivalence.
- Censoring: any unsolved target within the per-target step cap is recorded as censored (never silently dropped) and reported explicitly.

### 5.3 Evidence Taxonomy and Scope
- Results at $\ell \le 2^{16}$ are **small-ladder empirical measurements**; no asymptotic security extrapolation to cryptographic sizes is claimed.
- Each arm comparison is classified strictly as: **component gain**, **end-to-end gain** (for a stated $K$ and memory budget), **dominated mechanism**, **scoped negative**, or **inconclusive**.
- All measurements not backed by a verified PCC certificate carry the `[pcc:unverified]` marker.
