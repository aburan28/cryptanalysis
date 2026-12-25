# Fixed Riemann–Roch interpolation prior art

## Is fixed interpolation a new six-summand selector?

### Takeaway

No. For six factor-base summands of a coordinate-only target (Q), prescribe (Q) and five full factor-base points in (L(7O)). Its final zero is exactly the negated group sum of those six prescribed points. Interpolation changes the representation of group addition; it does not select an untested tuple.

### Cited Findings

- On a genus-one curve, Riemann–Roch gives (ell(D)=\deg D) for positive-degree divisors, and (P\mapsto[P]-[O]) identifies the curve group with its degree-zero Picard group. — [Milne, *Elliptic Curves*, Theorem 4.13 and equation (8)](https://www.jmilne.org/math/Books/EC2.pdf#page=40)
- The laboratory's prior L1 protocol already defined relations from (f\in L(nO)) through the target and required its norm (A(X)^2-B(X)^2(X^3+aX+b)) to split over the factor-base (x)-set. — [Cryptanalysis L1 protocol](https://github.com/isogeny-labs/cryptanalysis/blob/main/research/relation_leads_20261202/PROTOCOL.md)
- The same study records earlier direct (L(5O)) through (-R), a geometric decoder, and the (L(nO)) norm presentation experiments. Its reported `rr`/`rrsub` result concerns a solver presentation, not a new fast prime-field decomposition algorithm. — [Cryptanalysis prior-art and result summary](https://github.com/isogeny-labs/cryptanalysis/blob/main/research/relation_leads_20261202/README.md)

### Inferences

- Let (D=7(O)-(Q)-\sum_{i=1}^{5}(P_i)), counting multiplicities. Then (\deg D=1), so (L(D)) is one-dimensional. For any nonzero (f\in L(D)), (\operatorname{div}(f)+(D)) is an effective rational divisor of degree one, hence a single rational point ((R)). Thus (\operatorname{div}(f)=(Q)+\sum_i(P_i)+(R)-7(O)). The Picard isomorphism yields (R=-Q-\sum_iP_i). This identity holds through repeated abscissae, coincident points, and (R=O) when multiplicities and poles are handled correctly.
- In short Weierstrass form, the basis (1,x,y,x^2,xy,x^3,x^2y) spans (L(7O)) (pole orders (0,2,3,4,5,6,7)). Linear interpolation at six prescribed full points is a (6\times7) kernel calculation; a norm/resultant can recover the last abscissa, followed by its ordinate. Direct group addition returns the same (R) with less work. If one tests (R\in\mathcal F), the test is exactly a fixed-order five-tuple scan of a six-summand decomposition.
- This route is within the laboratory's previously tested principal-divisor family. Repeating an (L(7O)) micro-benchmark without a new selector would duplicate a dead route. The parent should pivot to a mathematically distinct mechanism under the goal's anti-stall rule.

### Gaps

- These sources do not prove a lower bound for every possible adaptive (L(7O)) coefficient search. They only identify the fixed-interpolation form as group addition and the earlier tested family. [pcc:unverified]

## What is the exact yield and cost obstruction for this fixed form?

### Takeaway

For an (r)-element prime subgroup and factor base of (B) full points, one fixed five-tuple has at most (B/r) chance of a sixth factor-base point under a uniform target. This is a support-counting statement for this selector, not a universal ECDLP lower bound.

### Cited Findings

- The laboratory's L1 protocol states the factor-base yield identity (\mathbb E[\#\text{decompositions of a uniform target}]=\#\text{multisets}/|G|), independent of a principal-divisor presentation. — [Cryptanalysis L1 protocol](https://github.com/isogeny-labs/cryptanalysis/blob/main/research/relation_leads_20261202/PROTOCOL.md)
- Semaev's original prime-field proposal makes a faster-than-rho result conditional on an algorithm that solves bounded multivariate equations efficiently; it does not provide that algorithm. — [Semaev, 2004](https://eprint.iacr.org/2004/031.pdf) [pcc:unverified]
- Diem explicitly distinguishes the known extension-field decomposition method from Semaev's prime-field bounded-coordinate proposal, for which he reports no efficient general solver. — [Diem, *On the discrete logarithm problem in elliptic curves*, pp. 3–4](https://www.math.uni-leipzig.de/~diem/preprints/ind-cal-ell-curves.pdf#page=4)

### Inferences

- For any fixed ordered five-tuple ((P_1,\ldots,P_5)), the map (Q\mapsto -Q-\sum_iP_i) is a bijection of the (r)-element group, so (\Pr_Q[R\in\mathcal F]=B/r) exactly before distinct-label restrictions, and at most (B/r) afterward. For (k) target-independent tuple tests, the union bound gives (p_{\rm rel}\le \min(1,kB/r)). Thus (k/p_{\rm rel}\ge r/B) tests per successful one-row query for this fixed-order family; charging (B) useful rows gives an optimistic (\Omega(r)) tuple-test term. This ignores rank failures, failed target descents, root recovery, and sparse linear algebra, which only increase cold cost.
- Exhausting all (\binom{B}{5}=\Theta(B^5)) distinct five-subsets can cover at most (O(B^6)) targets, so at (B=\Theta(r^{1/6})) the probability of at least one decomposition is at most (O(1)), while exhaustive work is (\Theta(r^{5/6})) tests per target. Count full-point, unordered, distinct-label witnesses separately from x-only roots and sign choices; at fixed arity the latter change constants but require sign recovery and verification.

### Gaps

- A different selector that evaluates many tuple conditions in sublinear aggregate time, or certifies several independent rows per hit, is outside this counting argument. No such explicit cold routine is established by the cited sources.

## How does this compare with the relevant literature?

### Takeaway

Riemann–Roch supplies the divisor identity, while Semaev and later polynomial presentations encode the same decomposition search. The available prime-field literature does not turn this identity into a general explicit (O(r^{1/3+o(1)})) cold single-target routine.

### Cited Findings

- Diem's factor-base decomposition proof is for (E(\mathbb F_{q^n})), with (n) summands and a degree-two map to (\mathbb P^1(\mathbb F_q)); he uses Weil restriction in the proof. Its extension-field regime does not instantiate a prime-field (n=1) six-summand oracle. — [Diem, pp. 3–4](https://www.math.uni-leipzig.de/~diem/preprints/ind-cal-ell-curves.pdf#page=4)
- Semaev summation polynomials are x-only: vanishing means there exist sign choices of points over an algebraic closure whose sum is zero. A full-point relation over (\mathbb F_p) therefore needs rational root and sign recovery plus direct verification. — [Diem, p. 4](https://www.math.uni-leipzig.de/~diem/preprints/ind-cal-ell-curves.pdf#page=4); [Semaev, 2004](https://eprint.iacr.org/2004/031.pdf)
- Petit et al. describe the ordinary factor-base relation collection (aP+bQ+\sum e_iP_i=0), then linear algebra. Their prime-field improvement discusses special smooth-(p-1) or isogeny variants and explicitly leaves preprocessing and Gröbner cost outside part of the analysis. — [Petit et al., PKC 2016, §§2–3](https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf) [pcc:unverified]

### Inferences

- The fixed (L(7O)) interpolation scan is an exact-arithmetic control for a future genuinely new selector; it is not a distinct relation-generation mechanism worth a new full solver cycle. The strongest applicable comparison must still include direct resultant/quotient-Horner evaluation, the existing IC implementation, and same-target automorphism-aware rho under one cold (\mathbb F_p)-operation boundary.

### Gaps

- I did not find a primary source proving a universal algebraic lower bound against all Riemann–Roch coefficient-search algorithms on general ordinary prime-field curves. The scoped fixed-pattern counting proof above should not be broadened into such a claim.
