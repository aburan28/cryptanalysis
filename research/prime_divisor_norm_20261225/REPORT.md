# Divisor-norm six-summand microgate

**Outcome:** scoped negative for materializing the three-sum effective divisor or its affine-x norm. Picard reduction loses the support needed for membership; retaining the expanded norm requires $\Theta(r^{1/2})$ cold coefficients at the proposed $B=\Theta(r^{1/6})$ base size. This is a toy component screen, not a classical cube-root ECDLP algorithm or a lower bound on every compressed algebraic circuit. [pcc:unverified]

## Mechanism and exact algebra

For $B$ distinct full points $F=\{P_1,\ldots,P_B\}$, form the effective three-sum divisor
\[
D_3=\sum_{i<j<k}[P_i+P_j+P_k],\qquad M=\deg D_3=\binom B3.
\]
Its class in $\operatorname{Pic}^M(E)\simeq E$ is $[\binom{B-1}{2}\sum_iP_i]$: every $P_i$ occurs in exactly $\binom{B-1}{2}$ triples. Thus the class is computable from the aggregate base sum, but it does not encode which points occur in $D_3$. Replacing $P_1,P_2$ by $P_1+T,P_2-T$ preserves the class. The frozen first-valid-$T$ experiment found full three-sum support symmetric differences of 214, 356, 603 and 827 points on the four curves, independently replayed. A target in such a difference has different membership despite the same Picard class. [pcc:unverified]

The explicit norm representation is
\[
F_3(X)=\prod_{i<j<k,\;P_i+P_j+P_k\ne O}(X-x(P_i+P_j+P_k)),
\]
with projective infinity multiplicity recorded separately. For each pair $(i,j)$ there is at most one $k$ with $P_i+P_j+P_k=O$; every infinity triple accounts for three pairs. Hence its infinity multiplicity is at most $\binom B2/3$, and the **expanded affine degree is $\binom B3-O(B^2)=\Theta(B^3)=\Theta(r^{1/2})$** regardless of collisions among finite roots. Writing the expanded coefficient vector alone costs $\Omega(r^{1/2})$ field elements and operations. The x-only polynomial also forgets signs, so exact full-point membership needs recovery or a stronger full-point representation. This bound applies to the expanded norm, not to an unexpanded straight-line circuit with a new membership algorithm. [pcc:unverified]

The measured exact selector uses the stronger full-point three-sum hash: for a coordinate-only target $Q$, scan each triple $T$, look up $Q-T$ in the hash, reject overlapping labels, and verify any six-point witness. This is the direct 3+3 comparator. The norm arm pays its polynomial build in addition to that selector; the hash-only arm removes that cost. Neither obtains a new sublinear membership routine from Picard reduction. [pcc:unverified]

## Frozen microgate and full cost boundary

The public seed, curve/base/target laws, stopping rules and strict below-$\sqrt r$ gate were committed in `freeze.json` before curve selection or outcomes. Four distinct $p,a,b,r$ families are in `curves.json`; the last two were untouched family-disjoint final holdouts. FactorDB reported P for every $p$ and $r$, fid equal to the number, before selection and again **2026-12-25 11:48:38 UTC**. Independent integer arithmetic recounted all curve orders and checked $[r]G=O$; these prime-order, nonanomalous prime-field curves are ordinary. [pcc:unverified]

| Stage | $p/r$ | $B$ | $M$, distinct x roots | Exact target-law $p_{\rm rel}$ | Norm gate $\mathbb F_p$ ops | Hash-only gate $\mathbb F_p$ ops | Cold plain rho mean $\mathbb F_p$ ops |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | 5003 / 4889 | 13 | 286, 276 | 0.285949 | 380,948 | 293,904 | — |
| Development | 20011 / 20233 | 16 | 560, 537 | 0.300000 | 1,105,833 | 781,929 | — |
| Final | 80021 / 80407 | 20 | 1140, 1111 | 0.388232 | 2,753,704 | 1,428,598 | 45,737 |
| Final | 160001 / 160789 | 23 | 1771, 1707 | 0.471135 | 5,456,778 | 2,280,106 | 64,831 |

The gate charges cold generator and factor-base construction, rejected rational roots, all full-point triple sums, the polynomial product tree, failed and successful residual probes, target root selection, and full-point witness verification. Every inversion and square root expands once into counted $\mathbb F_p$ additions, multiplications and squares; separate call counters remain in the raw records. The gate grants every hit a new independent useful row and projects $B/p_{\rm rel}$ relation queries, though the measured coordinate-only targets do not themselves supply known-mask relation coefficients. Sparse linear algebra, actual masked relation collection, descent, and final log verification were not implemented after this component failed; their nonnegative costs would make a cold solver slower. The exact support and eligible-target censuses are validation work and were not supplied to the selector. [pcc:unverified]

The two final families yielded 25/64 and 32/64 natural six-distinct-point witnesses. Both plain and negation-aware rho independently recovered **128/128** final coordinate-only logs from cold start; independent arithmetic replay checked every $[d]G=Q$, all 57 final witnesses, the Picard collisions, the norm roots and exact support counts. Plain rho was the faster applicable control on both final curves. No candidate end-to-end discrete log was recovered or claimed. This is not a growing-size exponent or security result. [pcc:unverified]

The final run's maximum resident set size was **46,006,272 bytes**, including Python and validation censuses. Retained points, triple hash and polynomial objects measured 455,172 and 719,740 Python bytes on the final curves; the mathematical expanded norm and hash each need $\Theta(M)$ words. The final micro run replayed byte-identically. Raw operation counters, all failed queries and GCS download hashes are in `ARTIFACTS.md`. [pcc:unverified]

## Scope of the negative

The exact failure term for the expanded norm is its $\Omega(B^3)=\Omega(r^{1/2})$ cold coefficient output and space. The stronger full-point 3+3 hash has the same $\Theta(B^3)$ cold table; at constant relation probability its straightforward $B$ useful-row query work is $\Theta(B^4)=\Theta(r^{2/3})$ under uniform-source heuristics, consistent with the measured gate. No assertion is made that a compressed resultant, tensor contraction or other non-indexed algebraic query cannot beat this routine. The unresolved task remains an explicit classical membership/decomposition algorithm that avoids materializing the three-sum support and still returns verified full-point six-summand witnesses at total cold $O(r^{1/3+o(1)})$. [pcc:unverified]
