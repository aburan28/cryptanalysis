# P-224 weight-four shared-denominator rational protocol

Frozen 2026-12-07 after both lower rungs were rejected and before generating
or evaluating any new destination fixture. Standing: producer-unverified.

## Model

Use the thirteen source monomials of elliptic weight at most four. Fit six
numerators, one for each of `s1,s2,s3,v0,v1,v2`, and one denominator shared by
all six coordinates. The 91 coefficients are projective, so this model has 90
degrees of freedom. Each signed divisor fixture supplies six homogeneous
equations

```text
N_i(source) - target_i * D(source) = 0.
```

Fifteen generic training fixtures supply 90 equations. Acceptance requires
the combined 90-by-91 matrix to have rank 90 and nullity one. The shared
denominator is the natural single-chart candidate; it is a stricter model than
six independent weight-four denominators, which would require 25 training
fixtures per coordinate.

## Frozen new fixtures

Retain the thirteen prior training fixtures. The four prior held-out fixtures
have now been observed under two rejected models and are excluded from both
training and acceptance for this rung. Add these two training fixtures:

```text
three_Q       (9,15,21) = two_Q + Q
four_P        (4,8,16)  = three_P + P
```

Use four fresh held-out fixtures:

```text
three_R                     (33,39,51) = two_R + R
P_plus_three_R              (34,41,55) = P_plus_R + two_R
Q_plus_two_R                (25,31,41) = Q + two_R
two_P_plus_two_Q_plus_R     (19,27,39) = two_P_plus_Q + Q_plus_R
```

Every scalar relation is only a source-side preflight. Each destination sign
must be selected by exactly one equality under the accepted quartic's exact
Khuri--Makdisi group law. No sign may be inferred from scalar metadata.

## Acquisition and acceptance

Each of the six new Tian systems must yield exactly twelve ordered roots in
two six-permutation divisor orbits. Every root must pass the eleven original
equations, curve incidence, descent, good-image replay, destination Kummer
replay, and the current affine-chart nonvanishing checks.

Fit the shared-denominator model only to the fifteen frozen training fixtures.
Accept only if:

- the combined coefficient matrix has rank 90 and nullity one;
- the shared denominator is nonzero on every training and fresh held-out input;
- all 90 training coordinates replay exactly; and
- all 24 fresh held-out coordinates replay exactly.

Any failure rejects the rung. Do not move a held-out fixture into training,
change the signs, add monomials, split the denominator, or reuse the four
previously exposed held-out fixtures as acceptance evidence.

This finite-fixture rung cannot establish a symbolic global map, exceptional
chart coverage, the polarized transpose, `pi^dagger*pi=[3]`, a DLP reduction,
or a speedup.
