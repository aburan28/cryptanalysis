# Four-pin section pencils: exact natural yield and field-cost screen

**Decision:** scoped negative for uniform sampling of target-conditioned four-pin Semaev section pencils. The explicit cold single-target six-summand oracle in workspace PR #354 remains uninstantiated. No attack or security claim is made. [pcc:unverified]

## Mechanism and frozen test

The [protocol](PROTOCOL.md) was pushed in commit `231495c112` before the measured run. For each target `Q`, the six-dimensional space `L(5O+Q)` consists of rational functions `(A(x)+yB(x))/(x-x_Q)`, with `deg A<=3`, `deg B<=2`, and numerator zero at `-Q`. Four distinct base-point zero constraints leave a projective pencil. The candidate samples a pencil parameter, computes its norm, strips the target and four pinned factors, solves the residual quadratic, recovers full-point signs, and tests two remaining points against the base. This is the search step absent from the row-degree result of [crypto PR #7886](https://github.com/isogeny-labs/crypto/pull/7886). [pcc:unverified]

For an arbitrary uniform target, every unordered distinct six-word determines `Q`; each has 15 four-pin choices and one section in each chosen pencil. Thus the exact natural event probability per uniformly sampled `(Q,pins,parameter)` is `C(N-4,2)/(r(p+1))`. This is a full-point, unordered-set count; the harness checks signs and distinctness. It is not matrix rank or a verified logarithm. The four toy rows use base sizes deliberately favorable to hits; their `N` values exceed the asymptotic `r^(1/6)` scale. [pcc:unverified]

| `p`, `r`, `N` | Exact `p_rel` | Mean `Fp` M+S+A per actual section evaluation | Observed hits / 129 | Optimistic `N * mean_ops / p_rel` | Ratio to `sqrt(r)` |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4,099; 4,073; 20 | 7.186e-6 | 227.27 | 0 | 6.325e8 | 9.911e6 |
| 65,519; 65,831; 24 | 4.405e-8 | 262.07 | 0 | 1.428e11 | 5.565e8 |
| 131,071; 131,009; 28 | 1.607e-8 | 286.84 | 0 | 4.997e11 | 1.381e9 |
| 524,287; 524,497; 30 | 1.182e-9 | 266.55 | 0 | 6.766e12 | 9.342e9 |

The last two columns are diagnostic products of measured fixed-input cost and the exact global incidence rate, not an end-to-end performance estimator. The rigorous asymptotic lower bound needs only one field operation per trial: with `p=Theta(r)`, `N=Theta(r^(1/6))`, and `Theta(N)` required relations, uniform sampling takes `Omega(r^(11/6))` field operations. This exceeds the target `r^(1/3+o(1))`, the `r^(1/2)` relation budget in the user protocol, and matched rho's `r^(1/2)` exponent. Direct five-point completion takes `Theta(N^5)=Theta(r^(5/6))`; explicit 3+3 meet-in-the-middle takes `Theta(N^3)=Theta(r^(1/2))` memory/time; the current best IC and rho remain stronger controls. No toy exponent is fitted. [pcc:unverified]

## Cost boundary and validation

`harness.py` counts base and target coordinate scans (including Legendre and square roots), five-equation row elimination, every trial's polynomial construction, six exact linear divisions, quadratic discriminant, Legendre/square root, inverse and full-point sign recovery. Inversion and square-root exponentiations contribute their actual M/S operations; the `I`, `leg`, and `sqrt` columns are event counters and are **not** added again to M+S+A. Failed trials and the projective infinity/leading-degree-drop branch remain in `results.jsonl`. Setup counts are separate in each row. The candidate can stream with `O(N)` base storage; relation storage and sparse linear algebra are nonnegative additions not implemented here. Target descent and verification are likewise nonnegative; this density lower bound rules out the uniform candidate before those phases. Peak memory of a full solver was not measured. [pcc:unverified]

Independent Sage 10.9 replay (`independent_sage.sage`) verified all four exact curve orders and ordinary traces, independently selected the coordinate base and target, verified each two-dimensional kernel and all 516 projective sections, residual degrees, roots, full-point signs, and base hits. It also constructed one planted six-root section per rung solely as a correctness control. Each rung had one leading-degree drop. The test does not cover a general six-variable Gröbner solver, repeated-abscissa/all-equal triples outside these controls, 2-torsion (absent in these prime-order groups), or final holdout logs. [pcc:unverified]

The [negative-results ledger](NEGATIVE_RESULTS.md) records the exact failure term and an exit criterion for a nonuniform selector. Source checks: [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354), [crypto PR #7886](https://github.com/isogeny-labs/crypto/pull/7886), [cryptanalysis PR #3255](https://github.com/isogeny-labs/cryptanalysis/pull/3255), [PR #3268](https://github.com/isogeny-labs/cryptanalysis/pull/3268), and [PR #3295](https://github.com/isogeny-labs/cryptanalysis/pull/3295). The shared `research-kb` executable and local lead-atlas checkout were unavailable; those prior-art checks remain incomplete. No canonical curve/isogeny graph edge changed, so the existing graph sources remain current. [pcc:unverified]

![Cold relation cost gap for uniform section pencils](cost_gap.svg)

Reproduce: `python3 research/prime_m6_pencil_sampling_20261222/harness.py`; `sage research/prime_m6_pencil_sampling_20261222/independent_sage.sage`. The frozen input and all observed trials are in `PROTOCOL.md` and `results.jsonl`. FactorDB prime-status rechecks and benchmark record are documented in the session log. [pcc:unverified]
