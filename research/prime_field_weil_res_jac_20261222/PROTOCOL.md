# Protocol — WEIL-RESTRICTION-JACOBIAN-CLASS-20261222

Frozen before measurement: 2026-12-22.
Study ID: `WEIL-RESTRICTION-JACOBIAN-CLASS-20261222`.
Lead: `LEAD-TRF-weil-restriction-jacobian-class`.
Branch: `research/prime-weil-res-jac-20261222`.
Seeds: `SEEDS.json`.
Every empirical number or claim in this study is `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Scientific Question

How often does the Weil restriction $A = \mathrm{Res}_{\mathbb{F}_{q^n}/\mathbb{F}_q}(E)$ of an ordinary, non-subfield elliptic curve $E / \mathbb{F}_{q^n}$ share its Frobenius $L$-polynomial (equivalently, its $\mathbb{F}_q$-isogeny class, by Tate's theorem) with the Jacobian $\mathrm{Jac}(C)$ of a smooth projective curve $C / \mathbb{F}_q$ of genus $n$ — including classes missed by the explicit GHS $x$-line cover?

## 2. Exact $L$-Polynomial Convention

For a smooth projective curve $C / \mathbb{F}_q$ of genus $n$ with point counts $N_k = \#C(\mathbb{F}_{q^k})$ ($1 \le k \le n$), its monic reciprocal $L$-polynomial is
$$P_C(T) = T^{2n} + a_1 T^{2n-1} + \dots + a_n T^n + q a_{n-1} T^{n-1} + \dots + q^n$$
(equivalently $L_C(T) = 1 + a_1 T + \dots + a_n T^n + \dots + q^n T^{2n}$), so that:
- $s_k = q^k + 1 - N_k$ are the power sums of the $2n$ Frobenius eigenvalues,
- $a_1 = -s_1 = N_1 - (q + 1)$,
- $a_2 = (s_1^2 - s_2)/2 = (a_1^2 + N_2 - (q^2 + 1))/2$,
- $a_3 = (-s_1^3 + 3 s_1 s_2 - 2 s_3)/6$,
- $\#\mathrm{Jac}(C)(\mathbb{F}_q) = P_C(1) = L_C(1)$.

For an elliptic curve $E / \mathbb{F}_{q^n}$ with trace $t_E = q^n + 1 - \#E(\mathbb{F}_{q^n})$ and $P_E(T) = T^2 - t_E T + q^n$:
$$P_{\mathrm{Res}(E)}(T) = P_E(T^n) = T^{2n} - t_E T^n + q^n.$$
Thus:
- At $n = 2$: $a_1 = 0$ and $a_2 = -t_E$. (Note: in standard indexing $a_1$ is the coefficient of $T^1$ in $L_C(T)$ / $T^{2n-1}$ in $P_C(T)$, so the non-zero middle coefficient is $a_2 = -t_E$.)
- At $n = 3$: $a_1 = 0$, $a_2 = 0$, and $a_3 = -t_E$.
- For all $n \ge 1$: $\#\mathrm{Jac}(C)(\mathbb{F}_q) = 1 - t_E + q^n = \#E(\mathbb{F}_{q^n})$.

## 3. Target Isogeny-Class Set (Ordinary Non-Subfield)

For prime $q \in \{2, 3, 5, 7\}$ and $n \in \{2, 3\}$, a trace $t_E \in \mathbb{Z}$ belongs to the **ordinary non-subfield** target set $\mathcal{T}(q, n)$ if and only if:
1. Hasse bound: $|t_E| \le \lfloor 2 q^{n/2} \rfloor$.
2. Ordinary: $q \nmid t_E$.
3. Non-subfield: $t_E$ is not equal to the base-changed trace over $\mathbb{F}_{q^n}$ of any elliptic curve over $\mathbb{F}_q$:
   - for $n = 2$: $t_E \ne t_0^2 - 2q$ for all $t_0 \in \mathbb{Z}$ with $|t_0| \le \lfloor 2\sqrt{q} \rfloor$;
   - for $n = 3$: $t_E \ne t_0^3 - 3q t_0$ for all $t_0 \in \mathbb{Z}$ with $|t_0| \le \lfloor 2\sqrt{q} \rfloor$.

Every $t_E \in \mathcal{T}(q, n)$ is additionally verified to be realized by an explicit elliptic curve $E / \mathbb{F}_{q^n}$ (via direct curve search in the Rust instrument) `[pcc:unverified]`.

## 4. Census Cells

### Control: $n = 2$ (Exhaustive)
- $q = 2$: Artin–Schreier curves $y^2 + h(x)y = f(x)$ over $\mathbb{F}_2$ with $h$ monic of degree $0 \le \deg h \le 3$ and $\deg f \le 6$, filtered for exact smoothness over $\overline{\mathbb{F}_2}$ (affine and infinity).
- $q \in \{3, 5, 7\}$: Hyperelliptic curves $y^2 = f(x)$ over $\mathbb{F}_q$ with $f$ squarefree of degree $5$ (monic) or degree $6$ (leading coefficient in $\{1, u_q\}$ for a fixed quadratic non-residue $u_q \in \mathbb{F}_q^\times$).

### Target: $n = 3$
- **Hyperelliptic** ($y^2 + h(x)y = f(x)$ with $\deg h \le 4, \deg f \le 8$ at $q = 2$; $y^2 = f(x)$ deg $7$ monic and deg $8$ with lc $\in \{1, u_q\}$ for odd $q$):
  - $q = 2$: exhaustive.
  - $q = 3$: exhaustive.
  - $q = 5$: exhaustive.
  - $q = 7$: deterministic seeded sample (`SEEDS.json`: $1{,}000{,}000$ trials).
- **Smooth plane quartics** ($F(X, Y, Z) = 0$ homogeneous of degree $4$ in $\mathbb{P}^2(\mathbb{F}_q)$, normalized monic by first non-zero coefficient):
  - $q = 2$: exhaustive ($2^{15} - 1 = 32{,}767$ nonzero ternary quartics).
  - $q = 3$: exhaustive ($(3^{15} - 1)/2 = 7{,}174{,}453$ normalized ternary quartics).
  - $q = 5$: deterministic seeded sample (`SEEDS.json`: $2{,}000{,}000$ trials).
  - $q = 7$: deterministic seeded sample (`SEEDS.json`: $1{,}000{,}000$ trials).

Smoothness over $\overline{\mathbb{F}_q}$ for a plane quartic $F = 0$ is verified by checking that the Jacobian system $F = F_X = F_Y = F_Z = 0$ has no solution in $\mathbb{P}^2(\mathbb{F}_{q^d})$ for $d \in \{1, 2, 3, 4\}$ (note: $F = 0$ is required in characteristic $2$ since Euler's identity vanishes) `[pcc:unverified]`.

## 5. Controls

1. **Planted positive control:** Construct an explicit genus-2 curve $H / \mathbb{F}_q$ ($q \in \{3, 5\}$) that satisfies $a_1 = 0$ and $a_2 = -t_E$ for a verified ordinary elliptic curve $E / \mathbb{F}_{q^2}$, and confirm both $P_H(T) = P_E(T^2)$ and $\#\mathrm{Jac}(H)(\mathbb{F}_q) = \#E(\mathbb{F}_{q^2})$ `[pcc:unverified]`. Also verify the explicit bielliptic construction $H: y^2 = x^6 + a x^4 + b x^2 + c$ whose Jacobian decomposes as $E_1 \times E_2$.
2. **A/A replicate control:** Re-run the exact same seeded pipeline on `(n=3, q=5)` with an independent replicate seed (`aa_seed`) and also verify byte-identical replay on the primary seed.

## 6. Pre-registered Falsifier

At $n = 3$, **FALSIFIED / SUPPORTED** threshold:
- `>= 10%` of distinct ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ $L$-polynomials are realized by a smooth genus-3 hyperelliptic or plane-quartic Jacobian over $\mathbb{F}_q$ for all $q \in \{2, 3, 5\}$.

If `< 10%` for at least one $q \in \{2, 3, 5\}$, the falsifier is **NOT triggered** (supporting scarcity of genus-3 Jacobians in $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ isogeny classes).

## 7. Formal Verification & Software Gates

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/`, passing `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proof in `lean/WeilRestrictionLPoly.lean` with `0 sorry` and standard axioms only, proving:
  - $P_{\mathrm{Res}(E)}(T) = T^{2n} - t_E T^n + q^n$,
  - coefficient extraction forcing $a_1 = 0$ and $a_2 = 0$ for all $n \ge 3$,
  - point-count equality $\#\mathrm{Jac}(C)(\mathbb{F}_q) = \#E(\mathbb{F}_{q^n}) = q^n + 1 - t_E$.
- `benchrec.py` closed `measured` record with `commit_dirty: false`.
- `REPORT.{md,svg,pdf}` `< 64 KiB` each, `pcc lint-prose` exit `0`.
- Build directories `native/target/` and `lean/.lake/` deleted before final commit.
