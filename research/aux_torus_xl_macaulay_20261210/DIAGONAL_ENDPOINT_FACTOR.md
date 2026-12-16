# Diagonal endpoint mechanism for leading-`xR` cancellation

- **Date:** 2026-12-16
- **Status:** candidate structural explanation; independent replay required
- **Scope:** public toy parameters only

Restrict the short-Weierstrass Semaev polynomial to the diagonal `u1=u2=u`:

```text
S3(u,u,x) = -4*( u*(u^2+a) + b )*x + (u^2-a)^2 - 8*b*u.
```

At the two simple Chebyshev endpoints this becomes

```text
S3( 1, 1,x) = -4*(a+b+1)*x + (a-1)^2 - 8*b,
S3(-1,-1,x) =  4*(a-b+1)*x + (a-1)^2 + 8*b,
```

so on either line `a±b+1=0` one endpoint diagonal value loses its `x`-linear
term. Away from the singular point `(a,b)=(-3,±2)` on that line, the remaining
constant is `(a+3)^2 ≠ 0`; the endpoint is still a unit, but its local inverse
no longer grows linearly with `x`. This is a plausible source of the observed
leading-`xR` cancellation.

Dense `N=8` rational-reconstruction sampling over `F_1000003` confirmed the
picture. Generic off-line controls had `x`-degree 55. Every sampled nonsingular
point on `b=a+1` or `b=-a-1` dropped to degree 51:

```text
b=a+1:   a=0,1,2,3,10,100      -> degree 51
b=-a-1:  a=0,1,2,3,10,100      -> degree 51
controls: (2,4),(10,12),(3,3),(7,9),(123,456),(0,100) -> degree 55
```

The line `b=0` also drops, but to a different pattern:

```text
(a,b)=(1,0) -> degree 50
(a,b)=(2,0),(5,0),(10,0),(100,0) -> degree 52
```

Thus `(a-b+1)(a+b+1)` explains the uniform four-degree drop from 55 to 51,
while `b=0` is an independent lower-order exceptional factor. For P-256,
`a=-3`; the endpoint-line intersections `b=±2` are singular
(`4a^3+27b^2=0`), so the endpoint-line mechanism does not give a nonsingular
P-256 exceptional curve by itself. The `b=0` factor is not applicable to
P-256 either (`b != 0`), but it must be included in a complete explicit
curve-exceptional set.
