# Ambiguous Wagner merges: the exponent criterion

Let `N` be the order of the prime Jacobian component and write
`n = log2(N)`. An exact depth-`a` Wagner tree uses balanced lists and buckets
of approximate size

`L = B = N^(1/(a+1))`

and has the familiar symbolic work `2^a L`. Suppose instead that a merge can
carry at most `A` possible states of every constraint that earlier levels must
preserve. Retaining all possible states multiplies the frontier by at most `A`
at each level. The resulting conditional ledger is

`W(N,a,A) <= 2^a N^(1/(a+1)) A^a`.

This is an accounting lemma, not an assertion that such a partition ladder
exists. It assumes that the states and compatible list entries can be indexed
within the displayed cost and that a final candidate is independently
verified.

## Consequences

The exponent in `N` is

`e(N,a,A) = 1/(a+1) + a log_N(A) + a/log2(N)`.

Therefore a sequence of depths with `a -> infinity`, `a = o(log N)`, gives
`N^o(1)` work exactly when its ambiguity budget satisfies

`a log(A) = o(log N)`.

Constant `A` passes this criterion: choosing `a` on the order of
`sqrt(log N)` keeps every displayed term sublinear in `log N`. In contrast,
if `A = B^delta` for a fixed positive `delta`, then

`a log_N(A) = delta*a/(a+1)`,

so the optimized exponent approaches `delta`, not zero. The full-ambiguity
case `A` comparable to `B` has `delta=1` and loses the Wagner saving entirely.

The exhaustive order-179 control in `wagner_partition_control.json` places
the tested Mumford-coordinate labels close to this full-ambiguity regime:
with 16 buckets their weighted ambiguity is 14.708--15.868. The observation
is finite and is not used as an asymptotic lower bound. It does sharpen the
positive target: a useful construction must provide a nested, efficiently
indexable partition ladder with `A = N^o(1/a)`, not merely a mildly biased
coordinate hash. [pcc:unverified]

## Frozen ledger protocol

`wagner_ambiguity_ledger.py` evaluates the displayed model at subgroup sizes
of 128, 256, 512, 1024, and 2048 bits. The positive controls use constant
ambiguity `A` in `{1,2,4,16}`. The negative family uses `A=B^delta` for
`delta` in `{0,1/4,1/2,3/4,1}`. The prediction is that every constant row has
an exponent decreasing toward zero, whereas every fixed positive `delta` row
approaches `delta`. The ledger is falsified by disagreement with the explicit
formula. It records no timings and makes no empirical scaling claim.
