# Target-dependent polynomial graph six-sum screen

**Decision: scoped negative for the explicit dictionary; the cube-root oracle remains uninstantiated.** The degree-1, -2 and -3 graph bases generated genuine target-bearing six-sum identities and recovered all four natural coordinate-only target logs, including the family-disjoint holdout. The complete explicit-table mechanism cannot yield the requested cold (O(r^{1/3+o(1)})) bound: with (S) useful stored full points, setup and memory need Ω(S), while uniform independent source probes hit with exact probability (S/r), so its optimistic field/group-work gate has Ω(S+r/S)≥Ω(√r). The implemented multiset enumeration adds Θ(B^6)=Θ(r) integer work at (B=Θ(r^{1/6})). These are architecture-scoped statements; an implicit point-membership circuit has not been ruled out. [pcc:unverified]

## Semantics and cold boundary

For (P_i=[i]G+[i^d]Q), a canonical six-multiset maps to ((A,C)=(Σi,Σi^d)\bmod r) and the full point ([A]G+[C]Q). A hit by ([u]G) with (C\ne0) gives (k=(u-A)C^{-1}\bmod r), verified by ([k]G=Q). A collision of distinct coefficient pairs with distinct (C) gives the same verification route. Equal coefficient pairs, tuple permutations, duplicate labels, full-point collisions, zero (C), infinity and informative collisions are counted separately. This is one direct log equation, so (N_{\rm relations}=1); matrix rank, sparse linear algebra and target descent cost zero for this particular direct-recovery mechanism. It creates no logarithm of an independent factor base. [pcc:unverified]

The experimental fixture records curve/target selection, rejected coordinates and order checks separately in `curve-selection.json`; those steps are not needed to attack a given `(E,G,Q)`. The candidate implementation charges a square-root table and full curve scan, graph-base construction, canonical multiset enumeration, shared-addition `(A G+C Q)` table, cold walk, scalar inversion for recovery and verification. Sixteen diagnostic source probes per arm are measured separately and excluded from the actual cold solve. The primary gate uses `table_setup_ops + mean(source_query_ops/16) * r/S`, with M/S/A/I listed separately in the raw JSON. Each inverse is one I primitive, not also charged as an exponentiation. `summary.csv` gives both measured scanned cost and the stronger derived no-scan version; the latter subtracts exactly `curve_setup_ops` and is an optimistic code-path cost, not a separate run. Host tuple/hash/sort work and process peak RSS are recorded, so field-op scalar sums alone understate total work. The implementation uses shared additions to build the coefficient-pair dictionary, rather than six scalar multiplications per tuple. [pcc:unverified]

## Frozen micro-benchmark

Development curves were frozen before execution; `p=80021` was the untouched family-disjoint holdout. FactorDB was consulted before selection and rechecked at **2026-12-22 18:06:22 UTC**: `(p,r)=(1237,1231),(5003,5081),(20011,19927),(80021,80309)` all had status `P`, with fid equal to each displayed integer. The directed 2-torsion control field modulus 17 likewise had fid 17/status `P`. These statuses apply to the listed integers only. Curves have `(a,b)=(1,15),(1,15),(1,36),(1,16)` respectively, full prime order (r\ne p), and no special-field transfer. `curve-selection.json` includes every rejected order/status and SHA-selected Q-coordinate. No target scalar was provided to the candidate. [pcc:unverified]

Primary (B=\lceil r^{1/6}\rceil) rows below; stress (2B) rows are in `summary.csv` and the frozen raw JSON. The gate is the scalar sum of counted M/S/A/I, with I kept as a distinct primitive; compare vector entries for a different cost model. The no-scan gate is deliberately favorable to the candidate. [pcc:unverified]

| (p) | (d) | (B) | useful (S) | exact (p_{rel}=S/r) | mean query Fp ops | full gate | no-scan gate | cold steps |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1237 | 1 | 4 | 19 | 19/1231 | 165 | 19,018 | 11,596 | 81 |
| 1237 | 2 | 4 | 74 | 74/1231 | 168 | 12,457 | 5,035 | 18 |
| 1237 | 3 | 4 | 84 | 84/1231 | 166 | 15,135 | 7,713 | 6 |
| 5003 | 1 | 5 | 25 | 25/5081 | 188 | 69,441 | 39,423 | 531 |
| 5003 | 2 | 5 | 151 | 151/5081 | 193 | 40,460 | 10,442 | 0 |
| 5003 | 3 | 5 | 205 | 205/5081 | 205 | 45,494 | 15,476 | 1 |
| 20011 | 1 | 6 | 31 | 31/19927 | 224 | 265,444 | 145,378 | 710 |
| 20011 | 2 | 6 | 285 | 285/19927 | 230 | 142,063 | 21,997 | 247 |
| 20011 | 3 | 6 | 398 | 398/19927 | 218 | 149,017 | 28,951 | 20 |
| **80021** | 1 | 7 | 37 | 37/80309 | 259 | 1,043,518 | 563,392 | 1485 |
| **80021** | 2 | 7 | 474 | 474/80309 | 244 | 530,273 | 50,147 | 1021 |
| **80021** | 3 | 7 | 805 | 805/80309 | 266 | 536,660 | 56,534 | 39 |

The actual cold walk starts at one frozen SHA-derived (u), walks by (G), and may hit much earlier or later than the uniform-probe expectation; its step count is not an estimator of (r/S). On the holdout its verified log was (k=64637) in all six arms. The other logs were 460, 2011 and 4171. The holdout peak process RSS ranged from 38,748,160 to 45,776,896 bytes across arms; the exact per-arm bytes are in the raw JSON. There was no censoring. [pcc:unverified]

## Matched controls and verification

Two same-Q cold rho walks, with jump setup, starts, failed retries and independent ([k]G=Q) checks, recovered every log. The 32-jump walk uses negation; a dated correction added a three-partition classical walk after the candidate output freezes. The operation columns are M/S/A/I, without pretending that one I equals one M. [pcc:unverified]

| (p) | 32-jump negation rho M/S/A/I | retries | classical rho M/S/A/I | retries |
|---:|---:|---:|---:|---:|
| 1237 | 28604/14302/47074/8768 | 8 | 502/251/1310/223 | 0 |
| 5003 | 8082/4041/13515/2508 | 1 | 1488/744/4219/709 | 0 |
| 20011 | 5080/2540/8863/1629 | 0 | 3492/1746/10182/1704 | 0 |
| 80021 | 15908/7954/26136/4870 | 2 | 18874/9437/56286/9389 | 0 |

`audit.py` independently rebuilds each selected curve, generator, target, graph base, canonical multiset coefficients, support, source shifts, informative collisions, cold hit and log for all 24 arms. It reproduced the candidate output hashes frozen in `candidate-dev-freeze.json` and `candidate-holdout-freeze.json`; the development decision was committed before the holdout run. Directed controls cover all-equal labels, tuple permutations, inverse pairs/infinity, doubling, wrong log/sign, and a rational 2-torsion fixed-sign point. Projective roots, singular systems, multimap and orbit/torsion columns are not used by this affine full-point mechanism, and it makes no solver-regularity claim. [pcc:unverified]

The strongest direct resultant/quotient-Horner and existing IC solvers are relevant baselines for any improvement claim; this screen has no improvement claim, and did not run those solvers. The finite panel is **toy-only** and provides no growing-size exponent evidence. The measured wins/losses between methods on one target per curve are descriptive, not population speedups, equivalence, or security claims. The explicit (S+r/S) boundary is the reason to stop before full solver plumbing. [pcc:unverified]

## Reproduction and evidence status

`PROTOCOL.md` and both freeze manifests give the prospective choices and SHA-256 output pins. `screen.py dev|holdout`, `audit.py`, `rho_classic.py`, `exceptions.py` and `summarize.py` generate the raw JSON/CSV. Benchrec records `20261222T1758Z-polynomial-graph-dev-20261222` and `20261222T1759Z-polynomial-graph-holdout-20261222` carry run receipts, raw hashes and this PDF. Claims here are producer assertions **[pcc:unverified]**; independent replay is a check, not a signed PCC verdict. [pcc:unverified]
