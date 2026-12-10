# Kernel dithering does not change projected relation success

## Statement

Let `pi : J -> E` be a surjective homomorphism of finite abelian groups and
`K = ker(pi)`.  Fix a set `S` of "supported" elements of `J` (the elements the
atom base and reducer can reach).  For `R in E` choose any lift `X_R` with
`pi(X_R) = R`.  Then

```
{ R : exists k in K with X_R + k in S }  =  pi(S).
```

Proof.  If `X_R + k = s in S`, applying `pi` gives `R = pi(s) in pi(S)`.
Conversely, if `R = pi(s)` for some `s in S`, then `k = s - X_R` lies in `K`
and `X_R + k = s`.  QED.

Moreover, the number of successful kernel elements for a given `R` is exactly
the number of distinct `S`-elements over `R`:

```
#{ k in K : X_R + k in S } = #( S ∩ pi^{-1}(R) ).
```

So the **set** of projected successes is unchanged by dithering, for every
atom base and every lift.  Exhaustive dithering is a relabelling of the same
projected relations; sampled dithering succeeds with probability
`#(S ∩ pi^{-1}(R)) / #K`, which can only be smaller than the direct control
that succeeds whenever `R in pi(S)`.

## Toy verification

`dither_collapse.py` builds the normalized `J_m[O](F_5)` of `gj_section.py`
for `m = 2,3,4` (kernel orders `5,25,125`), chooses atom bases of size
`B = 2,3,4` from 20 deterministic seeds, forms `S` as the subset sums of the
base, and compares, for every `R in E(F_5)`:

- projected success: `R in pi(S)`;
- dithered success: `exists k in K` with `X_R + k in S`, where `X_R = (R,1)`.

Results: **1,440 cells, 0 mismatches**.  The two indicators agree everywhere,
and `#successful k` equals the distinct `S`-fiber size in every cell.

| m | kernel order | projected successes (of 480) | max successful k | max S-fiber |
|---:|---:|---:|---:|---:|
| 2 | 5 | 320 | 4 | 4 |
| 3 | 25 | 310 | 7 | 7 |
| 4 | 125 | 300 | 6 | 6 |

For `m=4`, a uniform kernel sample succeeds for a target with probability at
most `6/125 = 4.8%`, while the projected control is the deterministic check
`R in pi(S)`.  The fiber therefore makes sampled search worse, not better.

## Consequence

The generalized-Jacobian fiber cannot increase the **projected** relation
success set.  Any gain must come from finding the same projected decomposition
more cheaply, which is the original `E` supported-reduction problem, not a new
smoothness density.  This is exactly the "likely fatal obstruction" recorded in
`ECDLP-IDEA-037`: the fiber factors into the `E` problem and an independent
kernel coordinate.  The toy census confirms the statistical half of that
obstruction.

## Limits

- The theorem is model-independent; the toy check validates the implementation
  on one curve and subset-sum atom bases.
- The cost of solving for `k` is not modelled.  A reducer that computes `k`
  without searching could be an algorithmic improvement in representation
  search, but it does not change the projected success set or its density.
- No complete index-calculus algorithm, timing or scalar-recovery claim is
  made. [pcc:unverified]

## Reproduce

```
python3 dither_collapse.py dither_collapse_results.json
```
