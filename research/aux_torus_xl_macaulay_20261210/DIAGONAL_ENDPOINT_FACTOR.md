# Diagonal mechanism for leading-`xR` cancellation

- **Date:** 2026-12-16
- **Status:** structural explanation at toy-quotient level; independent replay required
- **Scope:** public toy parameters only

Restrict the short-Weierstrass Semaev polynomial to the diagonal `u1=u2=u`:

```text
S3(u,u,x) = A(u)*x + B(u),
A(u) = -4*( u*(u^2+a) + b ),
B(u) = (u^2-a)^2 - 8*b*u.
```

For large target coordinate `x`, every diagonal root `u` of `T_N(u)=1` with
`A(u)=0` stops contributing an `x`-linear diagonal pole: the local value becomes
the constant `B(u)`. The corresponding curve-exceptional line is

```text
L_u:  b + u*(u^2+a) = 0.
```

If `B(u) ≠ 0`, the diagonal point is still a unit; only the growth in `x` is
lost. If `B(u)=0` as well, the point lies on the Semaev zero set and is already
excluded by the unit/unsuccessful-target hypothesis.

The rational `F_p`-roots for the tested `N=8` modulus are exactly `u ∈ {0,±1}`:

```text
u= 1:  a+b+1 = 0,
u=-1:  a-b+1 = 0,
u= 0:  b = 0.
```

Dense `N=8` rational-reconstruction sampling over `F_1000003` matched this
family. Generic off-line controls had `x`-degree 55. Every sampled nonsingular
point on `b=a+1` or `b=-a-1` dropped to degree 51:

```text
b=a+1:   a=0,1,2,3,10,100      -> degree 51
b=-a-1:  a=0,1,2,3,10,100      -> degree 51
controls: (2,4),(10,12),(3,3),(7,9),(123,456),(0,100) -> degree 55
```

The `u=0` line `b=0` also drops, with a different lower-order pattern:

```text
(a,b)=(1,0) -> degree 50
(a,b)=(2,0),(5,0),(10,0),(100,0) -> degree 52
```

Thus the endpoint lines `(a-b+1)(a+b+1)=0` explain the uniform four-degree
drop `55 -> 51`, while `b=0` is the independent `u=0` member of the same
diagonal family. Over a modulus where `T_N-1` has more `F_p`-roots, the same
formula predicts additional exceptional lines `b+u(u^2+a)=0` parameterized by
those roots; over a modulus where the other roots are not rational, they should
appear only after passing to the splitting field or as higher-degree rational
factors.

For P-256, `a=-3` and `b ≠ 0`. The `u=±1` lines intersect at `b=±2`, both
singular (`4a^3+27b^2=0`), and `b=0` is false. So the explicit rational
`N=8` diagonal factors do not certify a nonsingular P-256 exceptional curve by
themselves; a deployed curve still needs only a one-point nonzero evaluation to
certify fixed-curve nondegeneracy.
