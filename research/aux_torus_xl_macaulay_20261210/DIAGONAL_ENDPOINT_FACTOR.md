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
S3( 1, 1,x) = -4*(a+b+1)*x + (a+3)^2   when a+b+1=0,
S3(-1,-1,x) =  4*(a-b+1)*x + (a+3)^2   when a-b+1=0.
```

More explicitly,

```text
S3( 1, 1,x) = -4*(a+b+1)*x + (a-1)^2 - 8*b,
S3(-1,-1,x) =  4*(a-b+1)*x + (a-1)^2 + 8*b,
```

so on either line `a±b+1=0` one endpoint diagonal value loses its `x`-linear
term. Away from the singular point `(a,b)=(-3,±2)` on that line, the remaining
constant is `(a+3)^2 ≠ 0`; the endpoint is still a unit, but its local inverse
no longer grows linearly with `x`. This is a plausible source of the observed
leading-`xR` cancellation.

This matches the 2026-12-15 `N=8` rational reconstructions: both degree-drop
examples `(a,b)=(2,3)` and `(a,b)=(10,11)` satisfy `a-b+1=0`. The candidate
explicit leading-factor set is therefore

```text
(a-b+1)*(a+b+1) = 0,
```

with possible additional lower-order factors from interior diagonal roots and
from `b=0`. For P-256, `a=-3`; the intersecting points `b=±2` on these lines
are singular (`4a^3+27b^2=0`), so the endpoint-line mechanism does not give a
nonsingular P-256 exceptional curve by itself.

Next check: sample `N=8` reconstructions densely on `b=a+1`, `b=-a-1`, and
`b=0`, and test whether every nonsingular point on the first two lines drops
below the generic `x`-degree 55 while off-line controls do not.
