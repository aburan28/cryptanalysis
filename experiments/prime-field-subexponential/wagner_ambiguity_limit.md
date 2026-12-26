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
verified. [pcc:unverified]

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

## Additive-energy companion

The [frozen eight-bucket energy control](wagner_bucket_energy_protocol.md)
reuses three public genus-two prime-order subgroups. It measures each
bucket's `|A+A|/|A|` and `E(A)/|A|^3` exactly, then takes the median
over eight buckets. The hidden-scalar interval is an oracle positive
control; five Mumford-coordinate families are computable candidates;
the balanced hash is a deterministic negative control. The table
gives the range across the five Mumford families. [pcc:unverified]

| Field / subgroup order | Hidden interval doubling / energy | Balanced hash doubling / energy | Mumford doubling range / energy range |
| --- | --- | --- | --- |
| `11 / 233` | `1.966 / 0.667` | `7.103 / 0.176` | `6.199–6.700 / 0.180–0.224` |
| `31 / 179` | `1.955 / 0.667` | `6.500 / 0.192` | `5.959–6.348 / 0.197–0.236` |
| `53 / 2719` | `1.997 / 0.667` | `7.997 / 0.129` | `7.653–8.169 / 0.129–0.135` |

All predeclared thresholds on the largest fixture hold: the hidden
interval has doubling below `2.1` and energy above `0.55`; every
Mumford family and the hash have doubling above `7` and energy below
`0.25`. The five natural coordinate families have near-full
sumsets and energy close to the hash control on that fixture. The
[raw JSON](wagner_bucket_energy.json),
[stage log](wagner_bucket_energy.stderr), and exit status `0` replayed
byte-for-byte. JSON SHA-256 is
`f91d2f8f5bc30295e800b43ece554944aea18e7fc05751c357ed4e09d266a5cd`;
stderr SHA-256 is
`9c6ffa04bc2e0557b066ae9a7bf9bf45067b1e43ee79f22a592ea81b6f2e097f`.
This reinforces the earlier ambiguity control for these finite
families; it does not rule out a different computable filter or
prove an asymptotic lower bound. [pcc:unverified]

## Frozen ledger protocol

`wagner_ambiguity_ledger.py` evaluates the displayed model at subgroup sizes
of 128, 256, 512, 1024, and 2048 bits. The positive controls use constant
ambiguity `A` in `{1,2,4,16}`. The negative family uses `A=B^delta` for
`delta` in `{0,1/4,1/2,3/4,1}`. The prediction is that every constant row has
an exponent decreasing toward zero, whereas every fixed positive `delta` row
approaches `delta`. The ledger is falsified by disagreement with the explicit
formula. It records no timings and makes no empirical scaling claim.
