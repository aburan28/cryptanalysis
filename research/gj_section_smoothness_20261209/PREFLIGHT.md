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

## The kernel coordinate is not an independent constraint

One might hope that a `J`-reducer could use the kernel equations to prune the
projected subset search.  It cannot, because the kernel coordinate is a
function of the coefficient vector, not an extra condition on it.  For a
coefficient vector `e`, the `J`-sum `S(e) = sum_i e_i A_i` has projection
`sum_i e_i F_i` and some kernel coordinate `kappa(e)`.  If the projection equals
`R`, then `k = S(e) - X_R` is a kernel element and `X_R + k = S(e)`; the kernel
equation `kappa(e) = k` is satisfied by construction.  Every projected solution
therefore already has a matching dither, and no kernel equation prunes the
coefficient search.

Restricting the dither to a subset `K'` of the kernel only multiplies the
success probability by `|K'|/|K|`; it never adds a projected solution.  So the
algebraic-pruning variant collapses for the same reason as the statistical one.

## Why this fails the lead's own promotion gate

The lab's statement of the mechanism is
`crypto-autoresearcher-notes-goals/ideas/rejected/ECDLP-IDEA-037_generalized_jacobian_kernel_dither_descent_hypothesis.md`
(state `proposed_unapproved`, evidence scale `toy`).  Its promotion gate
requires

> a projected-success exponent advantage of at least `0.15` over the direct
> quotient control with a 95 percent interval excluding zero.

The quotient-collapse identity gives that advantage exactly zero for exhaustive
dithering: the projected success set *is* the control's success set.  For
sampled dithering the probability is `|S ∩ pi^{-1}(R)| / |K|`, which is
strictly smaller than the control's indicator whenever the fiber has fewer than
`|K|` successful elements (the toy case has at most 6 of 125 at `m=4`).
The density correction `2^{-d}` is a separate constant-factor effect; it is
not the deciding obstruction.

So the statistical half of the lead is closed: kernel dithering cannot change
the projected smoothness density or the projected relation set.  A surviving
claim would have to be that the `J`-reducer finds the *same* projected
decomposition more cheaply than the `E`-reducer.  That is a computational
search claim, not a smoothness-density claim, and it must be measured against
the direct control on identical inputs.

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
