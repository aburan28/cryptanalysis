# Frozen protocol: moment and Padé triple-sum locator

Frozen 2026-12-22T05:45:42Z UTC before the candidate harness or outcome. [pcc:unverified]

## Mechanism

For a factor base of N distinct full points, form each unordered three-distinct-label sum `S_t`; let `M=C(N,3)`. For finite sums define the x-multiset `X={x(S_t)}`, its distinct root count D, and multiplicities `w_x`. Test a proposed exact compressed locator based on the rational moment generating function

`R(z)=sum_x w_x/(z-x)=sum_{k>=0} s_k z^(-k-1)`, where `s_k=sum_x w_x x^k`.

If every `w_x` is nonzero in Fp, the reduced denominator `F(z)=prod_{x in supp(X)}(z-x)` has degree D. Its moments have minimal linear recurrence order D by the Vandermonde/Hankel factorization. The candidate reconstructs F by Padé/linear recurrence, evaluates F at `x(Q-S_t)` for each right triple, then recovers and verifies a **full-point**, six-distinct relation. A root alone is not a relation: sign and left-triple labels must be recovered and certified. Infinity triple sums are counted separately, and the full-point check handles x-only collisions. [pcc:unverified]

## Exact toy panel and micro-benchmark

Use PANEL.json: four reused ordinary prime-order prime-field curves, with the first N+1 even-y points from the low x third, discarding the first as generator G. Verify `[r]G=O`. Count every six-distinct full-point word and its distinct source, so uniform full-group `p_rel=|support|/r` is exact and contains no planted target. Separately enumerate all triple sums, record M, infinity count, D, maximum x multiplicity, and every multiplicity modulo p. Evaluate the denominator on one coordinate-selected out-of-base source per curve: start at `x=floor(p/2)` and take the first even-y point; scan all right triples, use `Q-S_t`, evaluate F by Horner, and record Fp M/S/A/I, x-only hits, wrong-sign hits and independently checked full-point hits. No scalar for Q enters the locator. [pcc:unverified]

The primary gate is whether this **materialized Padé denominator and explicit right-triple scan** has a per-test Fp cost which, after `N/p_rel` successful-row weighting, trends below `r^(1/2)`, while cold setup and peak memory meet `r^(1/3+o(1))`. The exact architectural floor is D stored coefficients plus M right-triple evaluations and label-recovery state per source; the measured Horner implementation is a micro-benchmark, not an optimal polynomial evaluator. Grant a fast product tree or multipoint evaluator in the asymptotic interpretation; it still must process M query points. Do not infer a lower bound on implicit circuits that avoid materializing F, streaming/randomized algorithms, or ECDLP generally. [pcc:unverified]

## Accounting and decision

Separate factor-base rejection, Legendre/sqrt, direct triple generation, moment/denominator construction, failed source trials, evaluation, full-point sign/label verification, rank/linear algebra, descent, and final target check. Count inversions through M/S once. Record peak RSS and retained points/coefficients. No full solver plumbing follows unless the gate clears. No attack-performance claim follows without cold held-out coordinate-only logarithms against direct quotient-Horner, best IC and matched Fp-counted automorphism-aware rho. Toy support and rank are not security evidence. There is no exponent fit to four bounded-size rungs. [pcc:unverified]
