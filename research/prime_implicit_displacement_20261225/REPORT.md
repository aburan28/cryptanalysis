# Implicit elliptic displacement moments: scoped negative

Status: toy component measurement and scoped negative; no ECDLP speedup or end-to-end candidate recovery is claimed. [pcc:unverified]

## Mechanism and exact semantics

Let (S_i) be all unordered sums of two **distinct** factor-base points, (M=\binom{B}{2}), (A_i=-S_i), and (C_j=Q-S_j). For finite points (A=(u,v)), (C=(x,y)) with (u\ne x), the full-point addition law gives

\[
 x(A+C)=\frac{(y-v)^2}{(x-u)^2}-u-x.
\]

For public weights (w_j\), write (R_k(T)=\sum_j w_j y_j^k/(T-x_j)) for (k=0,1,2). Since (R_k'(u)=-\sum_j w_j y_j^k/(u-x_j)^2), a row moment is

\[
 h_i= v_i^2[-R_0'(u_i)]-2v_i[-R_1'(u_i)]+[-R_2'(u_i)]
      -u_i\sum_jw_j-\sum_jw_jx_j.
\]

The implementation constructs each rational numerator with a subproduct tree, uses Karatsuba products and Newton division for multipoint evaluation, and directly handles infinity and equal-abscissa rows. All arithmetic, including inversion exponentiation, roots, rejected target coordinates, and exceptional fallback, passes through counted (\mathbb F_p\) operations. The resulting (h_i) is a linear sketch of row abscissae. It has no proven inverse mapping from (h_i) to an exact six-point witness. [pcc:unverified]

An exact witness consists of six distinct factor-base labels, canonicalized as a sorted six-element vector. A matching x-coordinate alone does not count; the full point (Q) and all six labels are rechecked. The moment only orders row visits. On a miss, the complete (\binom{M}{2}) pair grid is checked. [pcc:unverified]

## Cost gate

With Karatsuba exponent \(\alpha=\log_2 3\), the three rational moments admit \(O(M^\alpha\operatorname{polylog}M+M\log p)\) field-operation cost and \(O(M\log M)\) field-element space on generic disjoint-abscissa inputs under the implemented product-tree scheme. Exceptional rows can add \(O(M^2)\) direct work. Candidate generation and exact witness extraction still include \(\Theta(M^2)=\Theta(B^4)\) cells on every miss. Root recovery and factor-base construction, pair setup, rejected draws, all failed trials, and target verification add nonnegative costs. Sparse linear algebra, rank deficiency, and descent were **not** run, so the recorded \(N_{\rm relations}=B\) is only an optimistic lower bound. [pcc:unverified]

For \(B=c r^{1/6}\) with fixed \(c<720^{1/6}\), \(p_{\rm rel}\leq\binom{B}{6}/(r-1-2B)\to c^6/720<1\). Thus a positive fraction of uniform out-of-base targets miss. This complete-scan selector has expected relation-stage cost \(\Omega(B\cdot B^4)=\Omega(r^{5/6})\), even if its moment computation were free, before rank and descent. The bound is scoped to this exact fallback architecture; it does not rule out an unconstructed subquadratic exact selector. The finite screens use the frozen integer rule \(B=\min\{b:b^6\geq 3^6r\}\), so they are toy measurements, not evidence for the asymptotic constant in the preceding bound. [pcc:unverified]

## Frozen measurements

The development families are \((p,a,b,r)=(5003,19,689,5011)\) and \((10009,20,583,10093)\). The untouched final families are \((20011,21,1717,19979)\) and \((40009,22,267,40111)\). Each point group has the stated prime order by exhaustive curve point count; FactorDB marked all eight \(p,r\) numbers `P`, with fid equal to the number, fetched 2026-12-25 00:35 UTC. No anomalous or supersingular construction, extension field, transfer, or shared-target amortization is used. Final targets are independent coordinate-only draws, distinct and outside the factor base and its negatives. [pcc:unverified]

| Final subgroup \(r\) | \(B\) | Exact \(p_{\rm rel}\) | Hits / 8 | Mean moment Fp ops | Mean full trial Fp ops | Direct 4+2 setup / mean query Fp ops | Optimistic \(B/p_{\rm rel}\) total Fp ops |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 19,979 | 16 | 0.3532 | 2 | 821,645 | 992,060 | 54,600 / 2,955 | 44,951,318 |
| 40,111 | 18 | 0.3719 | 5 | 1,537,603 | 1,710,088 | 97,920 / 2,264 | 82,787,246 |

The mean direct moment sums cost 460,798 and 795,885 Fp operations respectively, so the implemented fast-polynomial moment loses at these sizes. Full trial counts include target root recovery, shifted pair points, moment construction, exact scan, and witness verification; cold pair/base setup adds 4,995 and 10,357 Fp operations respectively and is included in the optimistic totals. Every miss scanned 7,140 or 11,628 exact cells respectively. Peak Python allocations *within* the moment call were 221,808 and 255,760 bytes; pair tables and interpreter memory are additional. A full two-curve final replay had a maximum resident set of 28,966,912 bytes and reproduced the JSON byte for byte. Asymptotic retained space is \(O(B^2\log B)\). [pcc:unverified]

Sixteen matched coordinate-only final targets had cold plain and negation-aware Pollard-rho logs independently recovered and verified. Mean Fp costs for plain rho were 16,950 and 32,794; the tested negation-aware walk cost 66,843 and 413,558. The latter is a measured walk, not a claimed optimal rho implementation. Seven target six-sum witnesses and all sixteen logs passed independent arithmetic replay; exceptional tests cover equal abscissae, repeated points, opposites, infinity, 2-torsion, and wrong weights. No matrix rank, relation independence, or target descent result exists for the moment method. [pcc:unverified]

## Limits and disposition

The exact support was exhaustively enumerated only to measure \(p_{\rm rel}\); it was never supplied to the candidate. The final sample is small and its rows are clustered by curve, so no confidence interval, exponent fit, or general-curve performance inference is made. The mechanism fails the pre-solver cost gate; full candidate DLP plumbing was therefore not built. See [NEGATIVE_RESULTS.md](NEGATIVE_RESULTS.md) for the reusable failure term and [ARTIFACTS.md](ARTIFACTS.md) for raw GCS evidence. [pcc:unverified]
