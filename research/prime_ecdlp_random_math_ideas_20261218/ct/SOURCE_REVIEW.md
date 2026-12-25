# Independent source review — CT

## Decision

**No CT card survives as a sub-rho ECDLP mechanism.** CT-1 and CT-3 are explicit finite-field algorithms, but their charged costs are dominated by matched rho and their categorical vocabulary adds no complexity advantage. CT-2 is a potentially useful **restricted-model proof obligation**, not yet the “rigorous lower bound” claimed in the report. Retain only (1) a corrected CDO theorem program, (2) the algebraic resultant/Lucas identities in CT-3, and (3) CT-1's collision-to-relation identity as a small audit object. All unproved statements and unexecuted predictions are **[pcc:unverified]**.

This review did not run experiments, browse sources, edit `MYTHOS_REPORT.md`, or create PCC claims.

## Coverage, sources, and categorical-content check

- Only **three** full idea cards are present, whereas `prompts/COMMON.md` requires at least five with all seven elements. Items rejected in the SOTA map do not fill that requirement. [pcc:unverified]
- `RANDOM_MATH_PRIOR_ART_20261218.md` says categorical language is useful only through explicit maps and costs. CT-1's “coend” label is just resultant composition; CT-2's Grothendieck construction is not needed for monotonic cost addition; CT-3's norm transitivity is a real algebraic identity but does not itself reduce cost.
- CT-1 belongs to naive Semaev/birthday relation harvesting and `LEAD-ICE-decomposition-probability-audit` (`KR-IC-401ebf` is also relevant). CT-3 belongs squarely to `LEAD-ICP-pkm-tower-algebraic-oracle`; a norm presentation is not a new lead family without a solver/cost advance. CT-2 is a new *proposed* oracle model but overlaps the atlas's generic-oracle bounds and must not be marketed as applying to coordinate algorithms generally.
- The baseline “PKM/APS … no asymptotic win recorded” is an outdated literature summary against the supplied prior-art pack. December 2026 tensor/counting claims must be named with their conditional, externally dependent, incompletely reviewed, and practically unreachable status. They are not validated practical baselines, but omitting them is not source-faithful.
- The SOTA rejection of degree-one Weil restriction is appropriate and is not another idea. The statement that **all** isogenies are isomorphisms on r-torsion is false when `r | deg(φ)`; even in the coprime-degree case, a transport proposal needs explicit maps, source/target subgroup actions, reverse transport, and full costs. Pairing, isogeny, and higher-genus repetitions receive no credit.
- PKM/APS failure records do not prove every non-Gröbner method impossible. Conversely, a resultant identity is not evidence of escaping their measured degree growth.

| Card | Review disposition |
|---|---|
| CT-1 | **Reject as an attack; retain only exact collision/audit identities after correcting the online algorithm** |
| CT-2 | **Retain as a corrected proof obligation; no rigorous bound yet and no categorical novelty claim** |
| CT-3 | **Reject as an attack; retain resultant/Lucas lemmas and a scoped tree-cost diagnostic only** |

## CT-1 — pushforward sumset polynomials

### Sound finite-field core

For enumerated signed k-sums, two distinct factors with the same x-coordinate give points `R,S` with `R=±S`; hence a signed relation among at most 2k base points. Conversely, a relation with two groups of k signed terms produces such a collision. This is a valid collision-detection identity.

It does **not** automatically harvest a useful full-rank relation system. Repeated/permuted tuples, `P_i=±P_j`, disappearing terms, and sign-identical collisions can yield trivial or duplicate relations. The squarefree product must be paired with a nontriviality filter, exact relation verification, duplicate handling, and a final rank check.

### The online construction is wrong as written

For `H_2(Z)=∏_R(Z−x(R))`, where R ranges over 2-sums,
\[
\operatorname{Res}_Z(H_2(Z),S_3(x_Q,Z,X))
\]
has roots arising from `X=x(±Q±R)`. Intersecting its roots with roots of `H_2(X)` therefore seeks a relation between **two 2-sums and Q**, i.e. a four-base-point decomposition (up to signs), not an arbitrary two-base-point decomposition. This is consistent with the later `N^4/r` birthday accounting only if the two summed objects are explicitly understood as 2-sums; step 7's wording must be corrected.

The stated evaluation method is also invalid: `S_3(x_Q,z,X)` is quadratic in z, not a polynomial with `2·deg(H_2)` roots in `F_{p^2}`. The resultant can instead be computed directly by Euclidean/subresultant methods, or by a correctly derived root/product algorithm, but the supplied multipoint-evaluation instruction cannot be executed as claimed. Root extraction from `D=gcd(H_2,H_2′)` and from the target gcd, plus storage of **all** tuples sharing an x-coordinate, must be included in the algorithm and cost.

### Costs and disposition

Even after repair, the report's own accounting gives setup/online exponents `r^(k/(2k−1))`, approaching `√r` only from above, with comparable memory. The polynomial representation is asymptotically the same birthday mechanism as the hash-table control and has larger dense-polynomial memory. There is no attack reason to prioritize it.

The relation-count expectation also does not prove that N harvested rows have rank N. Linear algebra cannot be charged merely as `Õ(N²)` while assuming rank; the actual number of distinct, nontrivial, independent rows and all failures must appear. The online success probability `≫1` is an expected-collision heuristic, not a guarantee for every Q. [pcc:unverified]

**Retained audit gate only:** on tiny frozen instances, enumerate every signed sum and every collision with a hash table, compute the polynomial gcd/roots independently, and require an exact bijection after classifying trivial collisions. Every emitted relation must be checked on E, and any target decomposition must use only `(x(Q),y(Q))` and finish with `[k]P=Q`. **Kill:** any root/collision mismatch, an uncharged root/extraction cost, dependence on fixture logs, or failure to reproduce the hash-table relation set. The attack route is already killed by its exponent even if all identities pass; a `10×` timing threshold is an implementation choice, not a mathematical kill theorem.

The original `N=2^14` polynomial experiment also needs a memory preflight: `H_2` has degree on the order of `2^28`, before target/resultant/gcd/workspace allocations. Its 64-GB/1-CPU-day support gate cannot be assumed.

## CT-2 — charged decomposition-oracle model

### Useful question, but not yet a theorem

A model that charges both sampling unknown-log base points and each decomposition response could provide a useful audit inequality. The rank intuition is real: equations involving fresh sampled scalars generally must determine enough of those scalars before x is pinned. But the displayed statement contains an unresolved `[rank condition]`, and the proof sketch is not enough to establish the advertised adaptive bound.

Required corrections include:

1. Replace `N_j^m/(m!·r)` by a rigorous count/upper bound for **multisets with repetition**, or explicitly restrict to distinct summands. The factorial is an asymptotic symmetry correction, not an exact generic-game union bound in all regimes. [pcc:unverified]
2. Separate total calls, successful responses, **novel independent** responses, and repeated responses. Uniformly returned decompositions do not imply `N′≥min(N,mq_succ)(1−o(1))` without hypotheses: a target can have a unique decomposition that is returned repeatedly, and an adaptive adversary can concentrate on a small sub-base.
3. Prove the exact rank statement in the transcript game. In general x may be determined without individually recovering every sampled scalar; the correct condition is membership of the x-coordinate functional in the row space, with the actual x nonzero ruling out degenerate solution lines. “Needs N′+1 equations” must be proved in that formulation.
4. Handle adaptivity, target labels that are known combinations of x, known-log labels, zero/identity labels, and collisions between formal linear forms. The simulator rule that DEC answers only on formal equality is a game construction, not by itself the adaptive probability proof.
5. Restrict the corollary to bases of unknown-log samples. The assertion that known-log labels “cannot be structured” is false in actual coordinate IC: known-log structured bases, including APS-style designs, exist. If one decomposition into known-log points solves Q, this model does not cover it.
6. Present the threshold as **necessary, not sufficient**. At `N=r^(1/m)`, sampling and `LA(N)` must also fit below `N^(m/2)`. In particular, the `m=3` threshold `c<√N/2` does not rescue the already dominant `N²=r^(2/3)` dense/Wiedemann-style linear-algebra term. Optimize over N and include sparse-LA assumptions explicitly.

With those qualifications, the algebra behind the necessary per-call threshold is worth checking: at `N=r^(1/m)`, roughly `N(m−1)!` successful equations are needed in the simplified full-base case, so beating `√r=N^(m/2)` requires the displayed scale of per-decomposition cost. This is not a bound on tensor/counting, resultant, or other coordinate-exploiting algorithms outside CDO.

### Exact proof/model-checking gates

The proof comes first; simulations cannot verify a universal probability theorem. Freeze a formal game, transcript distribution, cost tuple, success event, and theorem with exact constants before model checking.

A feasible model checker must use small exact games (for example prime `r≤103`, `N≤5`, `m≤4`, with exhaustive decomposition enumeration), not an unspecified brute-force search at `r≈2^20`. Include standard IC, repeated-target/duplicate-response, adaptive sub-base, known-log pollution as an **out-of-model counterexample control**, and random strategies. Record ranks and novel equations, not only q and success.

- **Support gate for the model implementation:** independently computed response distributions and linear ranks agree on every frozen trace. [pcc:unverified]
- **Theorem kill gate:** any valid in-model trace violating the exact probability/rank inequality; publish the trace and weaken or repair the statement rather than discarding the counterexample.
- **Promotion gate:** a complete adaptive proof, with known-log/coordinate methods explicitly outside scope. Fifty satisfying simulations would not supply that proof.
- **Attack gate:** none—CDO is an audit model, and the Grothendieck/functor language should be dropped unless it proves a theorem not already expressed by monotone costs.

## CT-3 — norm functionals and Lucas peeling

### Algebraic content to retain

For `N | p−1`, the product-ring norm of the restricted summation polynomial is a legitimate zero test: a zero component gives a Semaev relation for some choice of curve signs, subject to degenerate/boundary cases. The target can enter through `x_Q`, with sign resolution and exact point/scalar verification afterward.

The binomial-resultant formula and the two Lucas recurrences are consistent for a **formal quadratic** `aζ²+bζ+c` with the report's sign conventions. They give a genuine way to eliminate one binomial variable in `O(log N)` multiplications in the coefficient ring. This is the strongest elementary identity in the CT report.

The proof must handle `a=0`, zero divisors, and the distinction between a formal-degree resultant and the resultant after degree drop. Since `F_p[ζ]/(ζ^N−1)` is a product of fields rather than a domain, the norm/product and Semaev-converse arguments must be made componentwise. “APS towers analogous” is not automatic: the Lucas peel uses the binomial `ζ^N−1` and does not apply unchanged to arbitrary tower polynomials h.

### No cost advance and no general obstruction theorem

The stated `k=2` membership cost `Õ(N)` has the same exponent as building/querying the pair table. For larger k, the report charges relation collection at `r^((1+ceil(k/2))/k)` on `N=r^(1/k)`—for example `r^(3/4)`, `r^(2/3)`, and `r^(5/8)` for `k=4,6,8`—before all missing rank/LA/decomposition costs are considered. These are worse than rho. Memory approaching `√r` is also not competitive with rho's distinguished-point memory.

Thus CT-3 is **dominated as an attack**, regardless of whether the norm zero test is elegant. The coend/norm language supplies no lower asymptotic exponent. Its novelty over PKM/APS and classical resultant evaluation remains unverified and must not be claimed as “first” from the supplied sources.

The tree exponent `ceil(k/2)` is a property of the declared dense-resultant cost model, not a lower bound on sparse evaluation, straight-line programs, hashing, SAT/Gröbner methods, or future tensor algorithms. H_0 therefore cannot be called a general rigorous obstruction. Likewise, a numerical tree exponent below the CT-2 gate would only create a candidate; it would not establish relation rank, decomposition recovery, or an end-to-end win.

### Exact validation and kill gates

- Validate the Lucas/resultant identity in Rust against direct products and an independent resultant implementation, including formal-degree drop and degenerate Semaev cases. Use actual arbitrary target coordinates, not unrelated random field elements, for the curve-membership comparisons. [pcc:unverified]
- The proposed brute-force `μ_N²` comparison through `N=2^14` entails `2^28` products per seed and is incompatible with the 2-hour cap. Restrict direct `O(N²)` cross-checks to small frozen N; larger N requires an independent subresultant/norm implementation and cannot be called brute-force validation.
- **Identity support gate:** exact zero/nonzero agreement, exact recovery of a decomposition where one exists, and exact `[k]P=Q` after sign resolution. Include nondecomposable Q and extraneous/degenerate zeros.
- **Tree diagnostic support gate:** enumerate a precisely defined tree class and publish its degree/dimension recurrence. **Kill H_1 within that class:** no tree beats the frozen threshold. This does not kill other algorithms.
- **Attack kill gate:** already triggered by the fully charged exponents above; do not run a large attack benchmark merely to rediscover them. Retain only the algebraic lemmas and a bounded correctness/tree diagnostic.

## Common mandatory gates for any revived CT mechanism

1. **Coordinate-only arbitrary target:** accept public `E,P,(x(Q),y(Q))`; no fixture scalar, planted decomposition, known-log target, or scalar-dependent selector. Known-log base points are permitted only when their construction and different information model are explicit. Verify every relation on E and every result by `[k]P=Q`. [pcc:unverified]
2. **Complete algorithm before costs:** specify resultant/root finding, degenerate cases, sign recovery, nontrivial relation filtering, rank, linear algebra, and target descent. A norm zero, repeated root, or oracle answer is not yet scalar recovery.
3. **Fully charged matched comparison:** charge setup, polynomial/ring memory, root extraction, all failed trials, decomposition recovery, relation verification, rank/LA, target descent, and final replay. Compare on the same Q with one-target rho and the best relevant IC claimant in a common cost model. All current CT-1/CT-3 exponents fail this gate.
4. **Frozen feasible diagnostics:** predeclare seeds, curve and base records, tiny exact controls, support/censoring rules, resource caps, and raw artifacts. Do not claim a 1-hour/1-day support gate when the stated brute-force or polynomial sizes exceed it.
5. **Dedup and proof status:** advance the existing decomposition-audit or PKM/APS lead rather than opening a categorical alias. Keep CDO model-relative and unproved until its adaptive theorem is actually proved. Weil restriction, pairing, isogeny transport, and higher-genus embeddings are not new CT cards.

**Outcome:** zero attack survivors; one restricted lower-bound proof program, two elementary algebraic audit objects, and no verified performance claim. [pcc:unverified]
