# Generic top-socle nonvanishing for the weighted Chebyshev quotient

- **Date:** 2026-12-13
- **Status:** proof sketch at toy-quotient level; independent replay required
- **Scope:** public toy parameters only; no production-key or third-party target

## Statement

Let `N` be even and let

```text
B_N = F[u]/(H_N(u)),   H_N(u) = T_N(u) - 1 monic,   deg H_N = N,
A_N = B_N ⊗ B_N = F[u1,u2]/(H_N(u1),H_N(u2)).
```

Write `lambda_N` for the coefficient of `u^(N-1)` in the canonical normal form
of an element of `B_N`, and `Lambda_N = lambda_N ⊗ lambda_N` on `A_N`. For the
short-Weierstrass Semaev polynomial `S3(u1,u2,xR;a,b)`, the top coefficient of
`S3^-1` is nonzero for generic `(a,b,xR)` whenever `S3` is a unit.

Equivalently, the adjugate minor giving the `u1^(N-1)*u2^(N-1)` coefficient of
`S3^-1` is not the zero polynomial on the Semaev parameter space.

## Proof idea

Expand `S3` by descending powers of the curve coefficient `a`:

```text
S3 = a^2 + a*L + M,
L = -2*( u1*u2 + xR*(u1+u2) ),
```

where `M` is independent of `a`. Put `t = 1/a` and work in `A_N((t))`:

```text
S3 = t^-2 * (1 + L*t + M*t^2),
S3^-1 = t^2 * sum_{k>=0} (-1)^k * (L*t + M*t^2)^k.
```

Because canonical powers `u^e` with `e < N` are already reduced in `B_N`,
`lambda_N(u^e)=0` for `e < N-1` and `lambda_N(u^(N-1))=1`.

Every monomial in `L^k` has coordinate exponents `e1,e2 <= k`. Hence for
`k < N-1`, every summand has `e1 < N-1` or `e2 < N-1`, so
`Lambda_N(L^k)=0`. Terms containing `M` only increase the `t`-order.

For `k = N-1`, the only way to reach `(e1,e2)=(N-1,N-1)` is to choose the
`u1*u2` part of `L` in all `N-1` factors. Any choice containing `xR*u1` or
`xR*u2` lowers one coordinate below `N-1` and cannot raise it above `N-1`, so
its `Lambda_N` value is zero. Therefore

```text
Lambda_N(L^(N-1)) = (-2)^(N-1).
```

For even `N`, the coefficient of `t^(N+1)` in `Lambda_N(S3^-1)` is

```text
(-1)^(N-1) * Lambda_N(L^(N-1)) = 2^(N-1)  != 0
```

in characteristic different from `2`. Thus `Lambda_N(S3^-1)` is a nonzero
formal Laurent series, so the corresponding adjugate minor is not identically
zero on the Semaev parameter space.

## Degree and exceptional-locus consequence

The multiplication-by-`S3` matrix on `A_N` has size `N^2` and entries linear in
`(a,b,xR)`. By adjugate inversion, every inverse coefficient has numerator of
degree at most `N^2-1` and denominator dividing the determinant/resultant of
degree at most `N^2` in `(a,b,xR)`. The zero locus of the top coefficient is
therefore a proper algebraic hypersurface of degree `O(N^2)`.

Over `F_p`, Schwartz--Zippel bounds the exceptional triples by `O(N^2 p^2)`.
At the intended scale `N ~ r^(1/3) << p ~ r`, this is `o(p^3)`. Rare
exceptional targets can be screened or handled by the generic baseline; for
all remaining unsuccessful targets the canonical inverse retains the
`2N-2` top degree, forcing certificate degree at least `2N+2`.

## Checks reproduced in-session

For `N = 2,4,8,16`, direct quotient computations gave

```text
Lambda_N(L^k) = 0            for k < N-1,
Lambda_N(L^(N-1)) = (-2)^(N-1).
```

The `N = 4` residue numerator previously computed is consistent with this
generic statement: top-coefficient zeros occur only on a codimension-one
exceptional locus, not universally.

## Boundary

This does not prove a cube-root algorithm and does not prove a full
impossibility theorem for all auxiliary-torus solvers. It sharpens the
natural weighted-tower XL obstruction to a generic `2N+2` certificate-degree
lower bound outside an asymptotically negligible exceptional hypersurface.
