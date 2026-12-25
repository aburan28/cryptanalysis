# Cover-DLP and genus-2 index-calculus screens for quartic-CM/Igusa ideas

## Which geometric transitions could carry a target ECDLP into a genus-2 Jacobian?

### Takeaway

The 2010 Igusa paper studies a primitive quartic-CM abelian surface that is simple in characteristic zero and becomes a product at selected bad-reduction primes. A genuine elliptic-cover DLP reduction requires an explicit homomorphism on arbitrary target points over the same computational field (or a precisely charged extension), not merely a CM embedding or a denominator prime.

### Cited Findings

- A primitive quartic CM type yields simple complex abelian surfaces; the paper restricts to non-biquadratic primitive CM fields. [Grundman et al., §2](https://arxiv.org/html/1006.0208v1).
- At relevant bad-reduction primes, the reduced CM Jacobian is a product of supersingular elliptic curves with product polarization; the paper's embedding problem detects this phenomenon. [Grundman et al., §5](https://arxiv.org/html/1006.0208v1).
- A degree-`n` maximal cover `C -> E` gives an `(n,n)`-decomposable Jacobian and an isogeny of degree `n²` to `E × E'`. [Shaska, abstract](https://arxiv.org/abs/math/0312285). The elliptic-cover locus is the square-discriminant Humbert surface `H_{n²}`. [Petersen, §1](https://arxiv.org/pdf/1004.5462).
- For a degree-2 cover, 2-torsion gluing gives an explicit genus-2 curve from `E` and `F` over a field of characteristic different from 2, subject to the stated Galois-module condition. [Howe, §2](https://arxiv.org/pdf/1505.07141). Explicit `(2,2)` and `(3,3)` split-Jacobian subcovers can be computed. [Shaska, abstract](https://arxiv.org/abs/1209.3187).
- The CM paper counts embedding orbits through quaternion orders and explicitly makes no running-time claim for its algorithm. [Grundman et al., §6](https://arxiv.org/html/1006.0208v1).

### Inferences

These are proposed *offline experiments*, not established reductions. Freeze a public `E/F_q`, a prime-order `G=<P>` of order `r`, independent `Q=sP` controls, exact curve/model and random seeds. Log every candidate, failed construction and elapsed setup. For each construction, check the maps on arbitrary points, `φ(P)`, `φ(Q)`, `φ(P+Q)=φ(P)+φ(Q)`, `[r]φ(P)=0`, `φ(P)≠0`, and recover and verify `s` on the original `E`. Keep one-target cold cost primary and reuse only as secondary amortization.

1. **Primitive-CM versus elliptic-cover locus.** On the paper's 13 public quartic-CM examples, compute exact Igusa invariants and test the known low-degree square Humbert equations `H_4`, `H_9`, `H_25` where available, before and after reduction. Compare with a known `(n,n)`-split positive control. **Falsifier:** a characteristic-zero primitive candidate has no square-Humbert membership and no nonzero map `J -> E`; retain it only as a reduction-prime filter. Distinguish `H_D` for real multiplication from `H_{n²}` for an elliptic quotient.
2. **Field-of-definition screen.** For each reported bad-reduction prime `p`, record residue degree and the actual `E_i` and decomposition-map definition fields. Compare them with the frozen target field `F_q`; explicitly compute the cost of extending scalars if needed. **Falsifier:** a decomposition only over `F_{p^k}` with no computable map from the target `E(F_q)` is not a same-target cover.
3. **Special-fiber lifting test.** For a product found modulo `p`, attempt to lift its idempotent/endormorphism or map to the target field/characteristic and verify the lifted equations exactly. Include a known split Jacobian as positive control. **Falsifier:** the map exists only on the special fiber or the lifted CM surface is simple; classify it as a degeneration, not a transferable DLP reduction.
4. **Product-polarization boundary.** Check whether the special-fiber object is a smooth genus-2 Jacobian, a stable/decomposable fiber, or `E_1×E_2` with product polarization. Test the discriminant and Igusa invariants under reduction. **Falsifier:** if the object lies on the `χ_10=0` product locus and no smooth genus-2 model with equivalent point map exists, do not feed it to a genus-2 Jacobian index-calculus implementation as if it were a smooth curve.
5. **Degree-2 torsion gluing.** For fixed public `E/F_q`, enumerate compatible `F[2]` Galois modules and admissible anti-isometries, construct `C=(E×F)/Γ`, and produce explicit `E -> J(C)` and `J(C) -> E` maps. Check composition `[2]` (or the exact known scalar) and maps on random `P,Q`. Use a known 2-glued example and equal-budget random `F` controls. **Falsifier:** only a curve equation or `j` relation is produced, without a working map on arbitrary `Q`.
6. **Degree-3 torsion gluing.** Repeat experiment 5 for 3-torsion, measuring rationality, kernel, polarizations, and construction cost separately from degree 2. **Falsifier:** Galois compatibility or map evaluation cost dominates any projected relation gain. Do not transfer degree-2 success to degree 3 by analogy.
7. **Isogenous-component search.** In a fixed split-Jacobian family, require that one elliptic component be the same-target `E` or connected by an explicit isogeny of known degree. Compute the dual map and kernel intersection with `G`. **Falsifier:** a product of two unrelated elliptic curves, even with a matching CM label, cannot carry `Q` without a map.
8. **Cover search with charged isogeny walk.** Search low-degree isogeny neighbors of the frozen target for a curve admitting a low-genus cover; record every visited vertex, edge evaluation, and failed cover. Compare with same-order random walk and prechosen weak-curve controls. **Falsifier:** the walk cost or low cover frequency erases a gain, or the discovered cover has no exact reverse map to verify the original target log.

### Gaps

- The 2010 paper gives no general algorithm that maps arbitrary prime-field elliptic points into its CM surfaces; any proposed bridge must be supplied independently. [Grundman et al., §§5–6](https://arxiv.org/html/1006.0208v1).
- A list of precise low-degree Humbert equations, supported software, and public target fixtures must be frozen before computing hit rates; the cited cover papers establish the geometry but do not supply this task's fixture list. [Shaska](https://arxiv.org/abs/1209.3187).

## When can cover and decomposition index calculus beat a direct prime-field target attack?

### Takeaway

The established cover-and-decomposition gains concern elliptic curves over composite-degree extension fields. A genus-2 Jacobian over the *same prime field* has a much larger ambient group than an elliptic target, so a cover alone gives no cost advantage; measure relation yield, linear algebra, target extraction, and setup against same-target rho.

### Cited Findings

- Joux and Vitse combine a cover with decomposition over a field tower; their concrete example is an elliptic group over a degree-6 extension field, not an arbitrary prime-field target. Their cover map and conorm-norm transfer require that the kernel avoid the discrete-log subgroup. [Joux–Vitse, §§1–3](https://www-fourier.univ-grenoble-alpes.fr/~viva/research/articles/CoverDecomp.pdf).
- Their analysis says small cover genus and small polynomial systems matter; they report that high genus and isogeny-walk setup can dominate or lose to generic methods. [Joux–Vitse, §§2, 4](https://www-fourier.univ-grenoble-alpes.fr/~viva/research/articles/CoverDecomp.pdf).
- Diem derives expected `\tilde O(q^{2-2/g})` for fixed genus `g≥2` class-group DLP under the paper's bounded-plane-model and cyclic-class-group assumptions. For `g=2`, this bound is `\tilde O(q)` for the full Jacobian setting. [Diem, abstract](https://arxiv.org/abs/math/0606607).
- A degree-`n` elliptic subcover leads to a split Jacobian, so the image of the elliptic target is a proper factor rather than a random element of the full genus-2 Jacobian. [Shaska, abstract](https://arxiv.org/abs/math/0312285).

### Inferences

Use the exact same `P,Q,r` in each arm, include a direct rho baseline under equal hardware/resource limits, and report wall, CPU, memory, censoring, and independently checked scalar recovery. For a prime-field `E(F_q)` with `r≈q`, direct rho scales like `q^{1/2}`, while the cited genus-2 full-Jacobian IC bound scales like `q` (a derived comparison, not a theorem ruling out specialized algorithms on the elliptic factor).

9. **Target-image versus ambient factor base.** With an explicit `E -> J(C)` map, sample `aP+bQ` and equal-count uniform `J(C)` elements. For each, measure probability of decomposition over identical fixed size factor bases, stratified by order and component. **Falsifier:** any apparent target yield advantage disappears at matched factor-base size or relies on a target-derived base whose setup cost is omitted.
10. **Projection leakage audit.** For a split `J≈E×F`, project every collected relation to both factors. Check whether the `E` projection yields nontrivial constraints on `s`, whether the `F` coordinates vanish or can be eliminated, and rank over `Z/rZ`. **Falsifier:** many full-Jacobian relations but zero independent target-subgroup equations, or unresolved `F` logs, imply no ECDLP solve path.
11. **Same-base direct relation comparator.** Build an elliptic factor base on `E` with the same number of points as the Jacobian base and run direct signed-sum/Semaev-style relation collection under equal arithmetic and solver budgets. Record relation yield and total system solve cost, not just decomposition count. **Falsifier:** the cover arm provides no more independent same-target relations per CPU second than direct collection.
12. **Genus-2 divisor-smoothness law.** On a fixed public curve, enumerate reduced divisor classes and exact factor-base decompositions for small `q`; compare empirical success to the formula used in the chosen index-calculus cost model. Repeat separately on the embedded elliptic subgroup. **Falsifier:** the target subgroup's yield does not follow the assumed uniform-Jacobian distribution, invalidating extrapolation.
13. **Large-prime graph accounting.** Freeze factor-base cardinality and large-prime policy, collect raw relations, build the graph, and time cycle extraction and sparse linear algebra. Compare the same parameters on direct elliptic collection and on a known full-Jacobian positive control. **Falsifier:** the cheaper-looking relation producer creates too few usable independent cycles or linear algebra dominates the charged total.
14. **Cold single-target crossover.** For growing public prime-field instances with the same target distribution, measure full construction+cover search+relations+matrix+individual logarithm+verification. State completed/censored cells and fit only where the solver completes. **Falsifier:** no measured crossover against matched rho; do not infer a prime-field gain from the extension-field Joux–Vitse example.
15. **Extension-field positive control.** Reproduce a bounded public composite-extension fixture from the cover-and-decomposition literature, with a certified `E(F_{p^d}) -> J(C)(F_{p^e})` map, then run identical instrumentation on a prime-field fixture. **Falsifier:** if the claimed advantage appears only in the extension-field arm, it is a field-tower effect rather than an Igusa/CM prime-field effect.
16. **Subgroup-kernel test.** For each candidate conorm, norm, cover, or isogeny map, compute or bound kernel order and verify `gcd(r,#ker)=1` or directly that the image of `P` retains order `r`. Test random `Q` and negative controls in kernels. **Falsifier:** loss of the `r`-subgroup invalidates log recovery even if many relations are found in the destination.

### Gaps

- Neither the CM paper nor the cover/decomposition paper establishes a prime-field advantage for a fixed arbitrary `E(F_q)` target. This requires a new explicit map plus a fully charged same-target crossover study. [Grundman et al.](https://arxiv.org/html/1006.0208v1); [Joux–Vitse](https://www-fourier.univ-grenoble-alpes.fr/~viva/research/articles/CoverDecomp.pdf).
- The `\tilde O(q)` genus-2 comparison is for a full-Jacobian algorithm under Diem's assumptions; it is not a lower bound for every specialized attack on a proper elliptic factor. [Diem](https://arxiv.org/abs/math/0606607).

## What would prevent false positives when screening CM, Igusa and cover candidates?

### Takeaway

Keep geometric screening, explicit point transport, and DLP cost as separate gates. The paper's denominator/intersection anomalies are evidence that modular-form signals need independent checks before any cryptanalytic interpretation.

### Cited Findings

- The `χ_10` divisor is the product locus; its pullback is expressed through Hirzebruch–Zagier divisors and the CM-cycle intersection. [Grundman et al., §4](https://arxiv.org/html/1006.0208v1).
- The authors report mismatches at powers of 2 from numerator/denominator cancellation and one unexplained 23 discrepancy; their embedding counts do not include intersection multiplicity. [Grundman et al., §7](https://arxiv.org/html/1006.0208v1).
- The paper distinguishes its Bruinier–Yang formula's assumptions from out-of-scope discriminant cases, including fields with even real-quadratic discriminant. [Grundman et al., §7.1](https://arxiv.org/html/1006.0208v1).

### Inferences

17. **Three-signal blinded screen.** For each of the 13 paper fields and a predeclared set of primes, compute Igusa-denominator valuations, embedding existence, and special-fiber decomposition independently, with a withheld subset for validation. Track exact confusion matrices. **Falsifier:** denominator-only hits lacking embeddings or maps are false leads for covers; keep these as arithmetic checks.
18. **Small-prime cancellation control.** Repeat the screen at `p=2,3` and at odd nonexceptional primes with full numerator and denominator valuations of each invariant. **Falsifier:** apparent missing or extra denominator primes vanish after cancellation; do not infer missing/extra elliptic covers.
19. **Hypothesis-tagged Bruinier–Yang replay.** Reproduce one proven-assumption row, one conjectural row, and one even-discriminant out-of-scope row, preserving `D`, `\tilde D`, local multiplicity and automorphism quotient. **Falsifier:** formula differences outside hypotheses cannot be used as evidence of new DLP structure.
20. **Independent point-map certification.** For every screen-positive split candidate, require a separate map certificate: equations for source/destination, field, morphism or isogeny, degree, kernel, dual/composition identity, and random-point tests. **Falsifier:** a CM embedding count or Humbert membership without such a certificate stays a moduli observation.

### Gaps

- The 2010 study does not resolve the row-11 prime-23 discrepancy; a new interpretation would need an independently checked arithmetic explanation before being used as a cover signal. [Grundman et al., §7.1](https://arxiv.org/html/1006.0208v1).
- The authors do not price their embedding enumerator. Any use as a setup stage needs measured resource use across public fields and primes. [Grundman et al., §6](https://arxiv.org/html/1006.0208v1).
