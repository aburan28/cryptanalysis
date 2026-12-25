# Twist covers: review status

Read [`SOURCE_REVIEW.md`](SOURCE_REVIEW.md) before citing [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md). The original report is preserved unchanged. This directory contains an independent mathematical source review only; no experiments were run and no PCC claims were created.

## Usable conclusions

- `pi_*(div h)=div(Nh)` proves containment in the ordinary principal-divisor relation lattice on `E`, not a relation-generation lower bound. [pcc:unverified]
- Shared-`x` curve/twist points split by Frobenius. Under the odd/coprime-order hypotheses, a mixed zero sum separates into an `E` relation and a twist relation; it does not transfer logarithms.
- In the explicit bielliptic cover, split/inert fibers and the complementary elliptic/Prym map are correctly identified. A genuine cover-principal divisor must kill the Prym projection, with the finite joint kernel checked separately.
- S4 is an exact finite-group counting lemma only under uniform sampling of its group fiber. Its use for low-weight relations, deck signs, or forcing trials is an equidistribution heuristic.

## Conclusions not safe to cite

- The asserted universal `(p/B)^dim Prym` cost law and the verdict that same-field relation-generation cost is exhausted.
- `ell_2/2^(n-1)` as the reconciliation of `144.2x–653.0x`. The cited record uses six-subsets at `p=131,137,157`; the formula predicts about `4–5x`, not the observed ratios.
- The connected genus-5 `C x_E C'` construction and its `p^4` tax. That fiber product splits geometrically into two components.
- “Prym zero iff principal” without a 2-torsion/principality check.
- Claims that complementary relation supplies are independent or that coefficient-2 entries automatically give full matrix rank.
- Any statement that a small-prime cost experiment would falsify the exact algebraic lemmas S3/S4 or close all covers.

## What remains open

The cited toy records remain useful negative evidence for their particular bielliptic, twisted/stacked, quartic, and gluing harvesters. They do not exhaust structured function families, specialized decomposition solvers, or arbitrary same-field covers. A non-Galois degree-3 genus-2 cover is one plausible untested class, not the only one.

`SOURCE_REVIEW.md` section 4 fixes a coordinate-only arbitrary-target evaluator, and section 5 retains the valid shared-`x`, bielliptic, and non-Galois test ideas with matched controls and implementation-scoped kill gates. No speedup, class-wide impossibility, or cost-exhaustion claim should be based on the original report. [pcc:unverified]
