# Partially pinned Riemann–Roch functions for six-summand decomposition

**Classification:** exact incidence identity, toy-only natural-source component check, and a scoped negative for *uniform* partial pinning. No end-to-end ECDLP gain or security claim. The [frozen protocol](PROTOCOL.md), [Python Fp-counter harness](harness.py), [raw rows](results.jsonl), [independent Sage replay](sage_audit.jsonl), [graph](yield_gate.svg), [PDF](REPORT.pdf), and [negative ledger](NEGATIVE_RESULTS.md) pin the result. [pcc:unverified]

## Incidence law and exact failure term

On a short-Weierstrass prime-field curve, `L(7O)` has basis `1,x,y,x²,xy,x³,x²y`. Let `R=-Q` be distinct from every base point. Pin `k` distinct base points with `1<=k<=5`. By genus-one Riemann–Roch, the subspace of functions vanishing at `R` and the pins has vector dimension `6-k`: its number of projective nonzero functions is `T_k=1+p+...+p^(5-k)`. The evaluation matrix therefore has rank `k+1`. Sage checked every k-subset of a natural witness in each rung. [Milne, *Elliptic Curves*, Riemann–Roch](https://www.jmilne.org/math/Books/EC2.pdf#page=40) gives the underlying dimension and divisor facts. [pcc:unverified]

For eligible coordinate-only Q, each six-distinct base word summing to Q gives one projective `f` with zeros at those six base points and `-Q`, and each of its `C(6,k)` pin subsets yields one successful sampler outcome. Conversely, degree seven permits no additional zero. With `W_Q` such words, `Pr(success|Q)=W_Q*C(6,k)/(C(N,k)*T_k)` **exactly**. Under the frozen uniform full-group source law, `Q=O` and `-Q` in the base are counted as failures. With `M_eligible` words on remaining sources, `p_rel=M_eligible*C(6,k)/(r*C(N,k)*T_k)`. Sage independently recounted `M_eligible`, `W_Q`, curve orders, and every 20 exact formula rows. [pcc:unverified]

Since `M_eligible<=C(N,6)`, `p_rel<=C(N-k,6-k)/(r*T_k)`. For `N=Theta(r^(1/6))` and `p=Theta(r)`, this is `O(r^(-5+5k/6))`. Even one Fp operation per trial and `N` relation rows thus cost `Omega(r^(31/6-5k/6))`; the best exponent in this family is **1 at k=5**. More concretely, `p_rel<= (N-5)/r` for `k=5`, so the optimistic N-row trial count is at least `Nr/(N-5)=Omega(r)`, beyond the `r^(1/2)` rho-scale gate. Every actual interpolation, rejected pin/function draw, base evaluation, root/sign recovery, matching, linear algebra, descent and verification is nonnegative. This proves failure of this **uniform sampler family** for the required cold exponent; it does not preclude a target-dependent pin selector or an implicit incidence index. [pcc:unverified]

## Frozen component run

The four reused public toy curves are ordinary prime-order curves over Fp; `p` and `r` have FactorDB status `P`, fetched 2026-12-22 UTC: p fids [4099](https://factordb.com/index.php?id=4099), [65519](https://factordb.com/index.php?id=65519), [131071](https://factordb.com/index.php?id=131071), [524287](https://factordb.com/index.php?id=524287); r fids [4073](https://factordb.com/index.php?id=4073), [65831](https://factordb.com/index.php?id=65831), [131009](https://factordb.com/index.php?id=131009), [524497](https://factordb.com/index.php?id=524497). The fixed component Q is selected by coordinates from the upper half; the base is selected from low-third x coordinates. The exact full-group source law is evaluated by census, not by fitting the four toy rungs. [pcc:unverified]

| r | N | eligible six-words | k=5 exact p_rel | k=5 optimistic N/p_rel / sqrt(r) | measured k=5 Fp M+S+A / trial | k=5 six-zero hits / 1,024 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 20 | 38,556 | 0.0036634 | 85.5 | 693 | 7 |
| 65,831 | 24 | 134,546 | 0.00028851 | 324 | 839 | 0 |
| 131,009 | 28 | 376,639 | 0.00017551 | 441 | 913 | 0 |
| 524,497 | 30 | 593,766 | 0.000047664 | 869 | 965 | 0 |

All `k=1..4` arms fail the optimistic gate by still larger factors; [all 20 rows](results.jsonl) and the [graph](yield_gate.svg) retain them. The harness drew 1,024 independent deterministic trials per curve/k with SHA-256-derived Python Mersenne Twister streams. It counted RREF inversions via Fermat M/S once, field M/S/A in construction and all base evaluations, RNG rejections, zero-vector redraws, setup Legendre/square-root work, and verification field operations. A seven-point sum was checked for each of the seven captures on the smallest fixed-Q toy. Peak Python RSS was 21,086,208 bytes on macOS. The measured costs are for one selected Q and include redundant constraint checks; they are descriptive component costs. The exact full-group p_rel and optimistic bound decide the gate. [pcc:unverified]

The prior [uniform function-sampling census](https://github.com/isogeny-labs/cryptanalysis/pull/3265) supplied the frozen inputs; its raw result SHA-256 is `e8c19e3ceaa95fe99fa0e3c0e484d6a90ffa3cbc1de39688d4bce165c2dbe2b1`. This PR's [Sage replay](independent_sage.py) independently recomputes all 20 rows from the curves and performs the natural-witness evaluation-rank checks. The final harness SHA-256 is `f0d246e252e919a4d9eaecbd70bb2b5563fba5b636594381bf6e8fa7092ece6f`; [run details](reports/run-20261222T0615Z/RUN.md) pin the output hashes and platform. [pcc:unverified]

## Scope and next discriminator

No arbitrary-target logarithm was recovered from cold start, and no matched Fp-counted rho, quotient-Horner, best IC, rank, sparse-LA or descent performance comparison was run. The exact sampler lower bound already fails before those stages, so it would be misleading to report a toy attack speedup. The next distinct question is whether a coordinate-computable **target-dependent pin selector** can concentrate on the `W_Q` witness subsets in `o(r^(1/2))` cold Fp work and sub-rho memory; it must first beat direct six-sum search at the same target. [pcc:unverified]
