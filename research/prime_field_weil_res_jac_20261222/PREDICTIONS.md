# Predictions — WEIL-RESTRICTION-JACOBIAN-CLASS-20261222

Frozen before measurement: 2026-12-22.
All predictions and interpretations below are `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## P1 — Control ($n = 2$): High Realization Fraction
By Howe–Nart–Ritzenthaler (2009), almost every ordinary isogeny class of abelian surfaces over $\mathbb{F}_q$ contains a smooth genus-2 Jacobian, with known sparse obstructions (in particular certain split/non-split Weil-restriction shapes at small $q$). We predict that for $n = 2$ and $q \in \{2, 3, 5, 7\}$, a substantial fraction of ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^2}/\mathbb{F}_q}(E)$ $L$-polynomials are realized by smooth genus-2 curves over $\mathbb{F}_q$ `[pcc:unverified]`.

## P2 — Target ($n = 3$): Sparse $(a_1 = 0, a_2 = 0)$ Constraint
For a general smooth genus-3 curve over $\mathbb{F}_q$, $(a_1, a_2, a_3)$ spans a 3-dimensional Weil polytope of volume $\sim q^{3}$. Requiring $a_1 = 0$ and $a_2 = 0$ already forces both $\#C(\mathbb{F}_q) = q + 1$ and $\#C(\mathbb{F}_{q^2}) = q^2 + 1$, restricting to a thin slice of fraction $\sim q^{-3/2}$ to $q^{-2}$ `[pcc:unverified]`.
Within the slice $a_1 = a_2 = 0$, the middle coefficient $a_3$ spans $\sim 2 q^{3/2}$ values; only $t_E \in \mathcal{T}(q, 3)$ ($a_3 = -t_E$) match a Weil restriction.

## P3 — Target ($n = 3$): Plane Quartics vs Hyperelliptic
For $q = 2$, exhaustive enumeration will test whether any of the small number of ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_8/\mathbb{F}_2}(E)$ classes is realized by a hyperelliptic curve or a plane quartic `[pcc:unverified]`.
As $q$ increases ($q = 3, 5, 7$), the moduli space of smooth plane quartics ($\dim 6$) is larger than hyperelliptic curves ($\dim 5$), and our exhaustive $q = 3$ census will directly compare how many distinct $(a_1 = 0, a_2 = 0, a_3 = -t_E)$ classes each family realizes `[pcc:unverified]`.

## P4 — Pre-registered Falsifier
Threshold: `>= 10%` of distinct ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ $L$-polynomials realized by a smooth genus-3 hyperelliptic or plane-quartic Jacobian over $\mathbb{F}_q$ for all $q \in \{2, 3, 5\}$ `[pcc:unverified]`.
- At $q = 2$, there are only a handful of ordinary non-subfield traces $t_E$ over $\mathbb{F}_8$, so even 1 match exceeds 10%! Thus $q = 2$ and $q = 3$ are the sharpest discrete tests, while $q = 5$ tests whether the seeded plane-quartic + exhaustive hyperelliptic union reaches 10% `[pcc:unverified]`.
- Note: we freeze the exact falsifier rule before running any code so that whatever the outcome is (triggered or not triggered), we report it honestly without post-hoc threshold edits.

## P5 — Controls
- Planted positive control passes with exact $P_H(T) = P_E(T^2)$ and $\#\mathrm{Jac}(H)(\mathbb{F}_q) = \#E(\mathbb{F}_{q^2})$ `[pcc:unverified]`.
- A/A replay on identical seed produces byte-identical output; independent replicate seed agrees on qualitative hit/miss classification `[pcc:unverified]`.
