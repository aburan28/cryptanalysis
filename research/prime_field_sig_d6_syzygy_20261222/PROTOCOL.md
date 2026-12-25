# SIG-D6-SYZYGY-CASCADE-20261222 — Protocol

**Experiment ID:** `SIG-D6-SYZYGY-CASCADE-20261222`
**Leads:** `LEAD-ICE-syzygy-cascade-signatures` + `LEAD-ICE-chained-semaev-dreg-vs-semiregular`
**Branch:** `research/prime-sig-d6-syzygy-20261222`
**Directory:** `research/prime_field_sig_d6_syzygy_20261222/`
**Status:** Frozen prior to implementation and measurement (Commit 1).

## 1. Scientific Question

1. After repairing trivial-syzygy subtraction in the Boolean quotient ring
   $B_n = \mathbb{F}_2[x_0, \dots, x_{n-1}] / \langle x_i^2 + x_i \rangle$
   (explicitly subtracting the exact span of Koszul syzygies
   $m(f_j e_i + f_i e_j)$ and idempotent/Frobenius syzygies
   $m(f_j + 1) e_j$ rather than miscounting them as non-rewritable),
   does a Weil-descended chained $S_3$ system over $\mathbb{F}_{2^k}$ exhibit
   a growing non-rewritable syzygy excess $N_{\mathrm{syz}}(D) - N_{\mathrm{syz,null}}(D)$
   relative to a block-topology- and degree-profile-matched random Boolean null
   for $n \in \{6, 9, 12, 15\}$ and $D \in \{2, 3, 4, 5, 6\}$?
2. Does the effective $\mathbb{F}_2$ Macaulay degree of regularity $d_{\mathrm{reg}}(n)$
   of descended chained $S_3$ depart below the shape-matched null by $\ge 1$
   as $n$ grows to $15$?
3. Does the repaired trivial-syzygy subtractor pass a planted-syzygy positive
   control with exact unit slope $+1.0$?

## 2. Algebraic Construction

### 2.1 Boolean Quotient Ring $B_n$
- Variables: $x_0, \dots, x_{n-1}$ with $n = 3k$, $k \in \{2, 3, 4, 5\}$ ($n \in \{6, 9, 12, 15\}$).
- Irreducible polynomials over $\mathbb{F}_2$:
  - $k = 2$: $z^2 + z + 1$
  - $k = 3$: $z^3 + z + 1$
  - $k = 4$: $z^4 + z + 1$
  - $k = 5$: $z^5 + z^2 + 1$
- Basis: squarefree monomials represented as `u16` bitmasks; multiplication is bitwise OR
  (automatically enforcing $x_i^2 = x_i$).
- Degrees: $D \in \{2, 3, 4, 5, 6\}$.
- Column space dimension at degree $D$: $V(n, D) = \sum_{d=0}^D \binom{n}{d}$.

### 2.2 Arms

1. **`chained_s3` (Target arm):**
   Three unknown $\mathbb{F}_{2^k}$ coordinates $(u_0, u_1, u_2)$ ($n = 3k$ bits)
   and three chained Semaev $S_3$ equations over the binary ordinary elliptic curve
   with nonzero constant $b \in \mathbb{F}_{2^k}^*$:
   $$S_3(x, y, c) = (x y + c x + c y)^2 + c x y + b = 0.$$
   Specifically:
   - Block 0 (variables $u_0, u_1$): $S_3(u_0, u_1, c_1) = 0$ ($k$ Boolean equations, degree $\le 2$)
   - Block 1 (variables $u_1, u_2$): $S_3(u_1, u_2, c_2) = 0$ ($k$ Boolean equations, degree $\le 2$)
   - Block 2 (variables $u_2, u_0$): $S_3(u_2, u_0, Q_x) = 0$ ($k$ Boolean equations, degree $\le 2$)
   Because squaring in $\mathbb{F}_{2^k}$ is $\mathbb{F}_2$-linear, every descended
   equation has Boolean degree $\le 2$, yielding a square system of $m = 3k = n$ equations.

2. **`shape_matched_null` (Baseline / null arm):**
   Identical $n = 3k$, $m = 3k$, identical 3-block variable-incidence topology
   (Block 0 on $\{u_0, u_1\}$, Block 1 on $\{u_1, u_2\}$, Block 2 on $\{u_2, u_0\}$),
   and identical per-equation monomial count `(count_deg0, count_deg1, count_deg2)`
   as the paired `chained_s3` instance, with monomials sampled uniformly without
   replacement from the corresponding block's variable subset.

3. **`planted_syzygy_control` (Positive control arm):**
   Synthetic Boolean system starting from a base random system $(f_1, \dots, f_m)$
   and injecting $c \in \{0, 1, 2, 3\}$ explicit planted linear Koszul syzygies
   (appending redundant equations $f_{m+r} = f_{2r-2} + f_{2r-1}$ or degree-3
   combinations $f_{m+r} = g_{r,1} f_{r,1} + g_{r,2} f_{r,2}$ with known multiplier
   degrees), verifying that the excess non-rewritable syzygy count
   $\Delta N_{\mathrm{syz}}(D) = N_{\mathrm{syz}}(c) - N_{\mathrm{syz}}(0)$
   tracks the exact planted subspace dimension with unit slope $+1.0$.

4. **`aa_replicate` (A/A control arm):**
   Independent target points $Q_x$ (and constants $b, c_1, c_2$) on `chained_s3`
   with disjoint seeds from `SEEDS.json`, confirming pipeline reproducibility
   and measuring between-instance variance.

## 3. Exact Macaulay & Trivial-Syzygy Measurement

For system $F = (f_1, \dots, f_m)$ with degrees $d_j = \deg(f_j)$ at degree $D$:
- **Macaulay matrix $M_D$:** rows are $m \cdot f_j \pmod{\langle x_i^2 + x_i \rangle}$
  for $1 \le j \le m$ and squarefree monomials $m$ with $\deg(m) \le D - d_j$.
  Total rows $R_D = \sum_{j=1}^m V(n, D - d_j)$.
- **Exact rank $\operatorname{rk}(M_D)$:** exact $\mathbb{F}_2$ Gaussian elimination.
- **Total syzygy dimension:** $\dim \ker(\Phi_D) = R_D - \operatorname{rk}(M_D)$.
- **Exact trivial syzygy subspace $T_D \subseteq \ker(\Phi_D)$:** span over $\mathbb{F}_2$ of:
  1. Koszul commutativity syzygies: $m(f_j e_i + f_i e_j)$ for $1 \le i < j \le m$
     and $\deg(m) \le D - d_i - d_j$,
  2. Boolean idempotent / Frobenius syzygies: $m(f_j + 1) e_j$ for $1 \le j \le m$
     and $\deg(m) \le D - 2 d_j$.
  Every generator is verified in code to lie in $\ker(\Phi_D)$ before measuring $\dim(T_D)$
  by exact $\mathbb{F}_2$ Gaussian elimination.
- **Non-rewritable syzygy count:**
  $$N_{\mathrm{syz}}(D) = \dim \ker(\Phi_D) - \dim(T_D) \ge 0.$$
- **Effective degree of regularity $d_{\mathrm{reg}}(n)$:**
  Smallest $D \in \{2, \dots, 6\}$ at which the $\mathbb{F}_2$ Macaulay rank achieves
  the full-rank / zero-dimensional collapse threshold relative to the Hilbert function,
  reported alongside both:
  - the Boolean semi-regular series $[t^D] (1+t)^n / \prod_j (1+t^{d_j})$, and
  - the polynomial Fröberg series $[t^D] \prod_j (1-t^{d_j}) / (1-t)^n$.

## 4. Pre-registered Falsifier

The null hypothesis (that descended chained $S_3$ behaves like a block-topology-matched
semi-regular Boolean system at $n \le 15, D \le 6$) is **falsified** if and only if
either:
1. `chained_s3` exhibits a non-rewritable syzygy excess
   $\Delta N_{\mathrm{syz}}(n, D) = N_{\mathrm{syz}}^{\mathrm{S3}}(n, D) - N_{\mathrm{syz}}^{\mathrm{null}}(n, D)$
   growing monotonically with $n$ across $n \in \{6, 9, 12, 15\}$ and exceeding
   $2 \times$ the null sample variance (standard deviation $\times 2$ / variance $\times 2$
   reported explicitly) at $n = 15$, OR
2. `chained_s3` exhibits a genuine $d_{\mathrm{reg}}(n)$ deficit $\ge 1$ below
   `shape_matched_null` persisting through $n = 15$.

## 5. Verification & Artifacts

- Zero-dependency Rust crate (`#![forbid(unsafe_code)]`) in `native/`.
- Zero-dependency core Lean 4 proof (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only)
  in `lean/BooleanSyzygy.lean` verifying the Boolean-ring Koszul identity `a * b + b * a = 0`
  and idempotent identity `f * (f + 1) = 0`.
- Otto lab in `otto_lab/` passing `otto audit --reverify` (exit `0`).
- Bench record closed `measured` with `commit_dirty: false`.
- All empirical claims tagged `[pcc:unverified]`. Zero `PCC-*` IDs minted.
