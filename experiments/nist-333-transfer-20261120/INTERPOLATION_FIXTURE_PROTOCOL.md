# P-224 signed interpolation-fixture protocol

Frozen 2026-12-07 before generating or solving any new Tian system. This
continues the first sign-sensitive rational rung preregistered in
`artifacts/p224_interpolation_status.json`. All results remain
producer-unverified. [pcc:unverified]

## Fixed source fixtures

The existing signed training fixtures are `P`, `Q`, `P_plus_Q`, and `two_P`,
with scalar vectors `(1,2,4)`, `(3,5,7)`, `(4,7,11)`, and `(2,4,8)` against
the retained P-224 generator. Introduce the third source direction

```text
R = (11,13,17).
```

The determinant of the three rows `P,Q,R` must be nonzero modulo the declared
prime subgroup order. The nine additional training fixtures, in orientation
order, are

```text
R                  (11,13,17)
P_plus_R           (12,15,21)
Q_plus_R           (14,18,24)
two_R              (22,26,34)
P_plus_Q_plus_R     (15,20,28)
two_Q               (6,10,14)
P_plus_two_Q        (7,12,18)
two_P_plus_Q        (5,9,15)
three_P             (3,6,12)
```

The four independent held-out fixtures are

```text
two_P_plus_R             (13,17,25)
P_plus_two_R             (23,28,38)
two_Q_plus_R             (17,23,31)
P_plus_Q_plus_two_R      (26,33,45).
```

Every coordinate must be a nonidentity point on its declared source factor,
be killed by the declared subgroup order, and every retained triple must be
distinct. The 13 training triples must have full rank seven in the frozen
weight-three source feature basis. Held-out fixtures never participate in
coefficient fitting or degree selection.

## Tian solves and sign orientation

For each of the 13 new fixtures, emit the same hash-bound eleven-polynomial
system used for the merged additive ladder. An accepted solve has exactly 12
ordered roots, two six-permutation divisor orbits, exact vanishing of all
eleven equations, coefficient-field descent, good-image replay, Kummer replay,
and nonzero `disc(U)*v2*good_pivot` in the current chart.

The first joint relation `P + R = P_plus_R` must select exactly one pair among
the four sign combinations, thereby fixing `R` relative to the retained `P`
orientation. Then orient each remaining fixture by the following exact
destination group relation, in order:

```text
Q + R = Q_plus_R
R + R = two_R
P_plus_Q + R = P_plus_Q_plus_R
Q + Q = two_Q
P_plus_Q + Q = P_plus_two_Q
two_P + Q = two_P_plus_Q
two_P + P = three_P
two_P + R = two_P_plus_R
P + two_R = P_plus_two_R
two_Q + R = two_Q_plus_R
P_plus_Q + two_R = P_plus_Q_plus_two_R.
```

Each relation must match exactly one destination sign. A zero or multiple
match rejects the fixture set; no sign may be chosen from scalar metadata.

## Frozen interpolation decision

Fit each of `(s1,s2,s3,v0,v1,v2)` as
`N(source)/D(source)` using the seven weight-three features and only the 13
training fixtures. Accept this rung only if each `14`-column homogeneous
constraint matrix has rank `13`, hence a one-dimensional coefficient
nullspace, every training denominator is nonzero, and all four held-out
divisors reproduce exactly with nonzero denominators.

Rank deficiency, a zero denominator, or any held-out mismatch rejects the
weight-three model. The next action is then a newly frozen weight-four rung;
held-out fixtures are not moved into training and the acceptance rule is not
relaxed.

This protocol covers generic fixtures in the current affine chart only. It
does not establish a global map, cover `disc(U)*v2*good_pivot=0`, construct the
polarized transpose, verify `pi^dagger*pi=[3]`, reduce an ECDLP, or establish a
speedup.
