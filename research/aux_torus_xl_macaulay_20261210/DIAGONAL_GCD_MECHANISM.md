# Diagonal gcd mechanism and even-`N` replacement rule

- **Date:** 2026-12-22; local valuation argument added 2026-12-23; replacement derivation added 2026-12-24; endpoint-residue collision added 2026-12-25; general-even-`N` rule, `N=16` replay, secondary-collision layer, collision-relation identification, and collision census/taxonomy added 2026-12-26; four-type taxonomy, full census extra-factor content, and the `a=28`/`a=32` closures added 2026-12-27; determinant blindness and the pole-order law added 2026-12-27; explicit collision loci with degree bounds and the complete locus-driven census added 2026-12-28; `O(N^2)` group-law certificate scan and the zero-gain duplicate classes added 2026-12-29; certificate role reduction and the full endpoint-line loss census added 2026-12-30
- **Status:** generic exponent template, the `N=8` replacement factors, and the general even-`N` replacement-degree rule have local derivations; the full template and degree rule are replayed at `N=16`; secondary collisions are identified as summation-relation loci with a four-type taxonomy (rectangle, triangle, torsion shift, tripling); every census case has its complete extra-factor content and generating relations replayed natively; the determinant is replay-verified to be a unit times the plain block product at every collision root, and the cofactor gain obeys the pole-order law `gain = (pole-order sum) - (max pole order)` with the pole table derived from the local algebra; the full collision census is reproduced by an `O(N^2)` group-law certificate scan over `F_{p^2}`, the zero-gain duplicates are classified (square-pair degeneracy, structural both-2-torsion pair, 4-torsion diagonal-torsion coincidence), and the certificate is role-reduced to an `O(N)` structural baseline plus an `O(1)` post-hoc degree readout with retry on excess loss, validated by the full endpoint-line loss census
- **Scope:** determinant/top-cofactor gcd of toy Chebyshev quotients; no PCC, deployed-curve, or cube-root claim
- **Source:** `suite/examples/aux_torus_diagonal_gcd_replay.rs`
- **Source SHA-256:** `8b81644b6d323bf6fe06d22d9e2a127a152e185c0be28d95f3b6ecc43b1a010c`
- **Replay-output SHA-256:** `0cf839a7286a60ea72f79a1fe6d084c1189cc0614666dba84cf620a9beb2ae8a`

## Setup

Let `F_rs(x)=S3(r,s,x)` for roots `r,s` of the monic `H_N=T_N-1`, with root
multiplicity `m_r`.  For `N=8`, over the split toy moduli `p=191` and `p=239`,
the radical roots are

```text
p=191:  0, ±1, ±67       with m_0=m_{±67}=2, m_{±1}=1
p=239:  0, ±1, ±70       with m_0=m_{±70}=2, m_{±1}=1
```

For a curve `(a,b)`, the multiplication-by-`S3` matrix has determinant
`Delta(x)` and top adjugate cofactor `C(x)`.  Write

```text
G(x) = gcd(Delta(x), C(x)),
q_top(x) = C(x)/Delta(x) = (C/G)/(Delta/G).
```

## Local valuation argument for the generic template

Work one local root at a time.  Put `t=u-r` and write

```text
H_N(r+t) = t^{m_r} * q_r(t),        q_r(0) != 0.
```

The coefficient functional `lambda_N` on `F[u]/(H_N)` has the local component

```text
lambda_r(f) = [t^{m_r-1}]  f(r+t)/q_r(t),
```

so on the tensor product the top functional picks the local monomial
`t^{m_r-1} * s^{m_s-1}` in a block indexed by `(r,s)`.

Let `S=S3` and expand in that block:

```text
S = S_00 + L + O((t,s)^2),
S_00 = F_rs(x),
L = t*S_t(r,s) + s*S_s(r,s).
```

Then

```text
S^-1 = sum_{k>=0} (-1)^k * (L+O((t,s)^2))^k / S_00^{k+1}.
```

The top functional has total local degree
`d=(m_r-1)+(m_s-1)=m_r+m_s-2`.  The first term of the inverse that can
contain the required monomial is the `k=d` term, so generically the local
partial-fraction pole order is `d+1=m_r+m_s-1`, not the full local algebra
dimension `m_r*m_s`.  This is the key cancellation.

For a diagonal pair, the determinant contributes `F_rr^(m_r^2)`, while the
local pole order is `2*m_r-1`; therefore

```text
v_{F_rr}(Delta) = m_r^2,
v_{F_rr}(C)     = m_r^2 - (2*m_r-1) = (m_r-1)^2.
```

For an unordered off-diagonal pair, symmetry of `S3` gives determinant
exponent `2*m_r*m_s`, while the local pole order is `m_r+m_s-1`; therefore

```text
v_{F_rs}(Delta) = 2*m_r*m_s,
v_{F_rs}(C)     = 2*m_r*m_s - (m_r+m_s-1)
                 = m_r*m_s + (m_r-1)*(m_s-1).
```

Consequently the generic gcd template is

```text
G_N(x) =
  prod_r F_rr(x)^((m_r-1)^2)
  prod_{r<s} F_rs(x)^(m_r*m_s + (m_r-1)*(m_s-1)),
```

with the usual caveat that additional cancellations occur on exceptional
curve/target loci where the leading local-linear coefficient vanishes.

### `N=4` control

For `H_4=u^2*(u-1)*(u+1)`, multiplicities are `m_0=2` and `m_{±1}=1`.  The
formula gives

```text
G_4 = F_00 * F_01^2 * F_0,-1^2 * F_1,-1,
```

of total degree `1+4+4+2=11`.  The determinant and top cofactor both have
degree 26, so the reduced fraction is `15/15`, matching the explicit `N=4`
replay and the `1/(8*b^2)` leading-ratio computation.

### `N=8` consequence

For `m_0=m_{±r}=2` and `m_{±1}=1`, the template has degree 59.  Both
`Delta` and `C` have degree 114, so the generic reduced fraction is `55/55`.

## Root-line replacements

On a diagonal root line

```text
L_u:  b + u*(u^2+a) = 0,
```

the diagonal factor `F_uu(x)=A(u)x+B(u)` becomes the constant `B(u)`.  The gcd
does not merely lose that factor; it gains a small replacement factor.  These
factors are the exceptional higher-order layer of the local expansion above.

### Split-factor lemma

Write

```text
Q(u) = u^3 + a*u + b.
```

For arbitrary roots `u,v`, the `x`-discriminant of the off-diagonal value is

```text
disc_x(F_uv) = 16*Q(u)*Q(v).
```

Consequently, on the line `L_u`, every off-diagonal value `F_uv` is a square:

```text
F_uv(x) = c_uv * ell_uv(x)^2.
```

More explicitly, write

```text
F_uv = (u-v)^2*x^2 - 2*E*x + C,
E = (u+v)*(u*v+a)+2*b,
rho = E/(u-v)^2.
```

On `L_u` one has `F_uv=(u-v)^2*(x-rho)^2`, and direct substitution gives

```text
(d/dv S3)(u,v,rho) = 0.
```

Thus

```text
S_v := (d/dv S3)(u,v,x) = kappa_uv * ell_uv(x)
```

is divisible by the same split factor.

Only double roots contribute to the replacement.  If `m_v=1` and `u` is the
double root on the line, the relevant derivative is instead

```text
(d/du S3)(u,v,rho)
  = 4*(a+3*u^2)*(a+u^2+u*v+v^2)/(u-v),
```

which is generically nonzero, so it is not divisible by `ell_uv`.  If both
roots are simple, the top local functional has no derivative coefficient to
amplify.

### Higher-order pole change

For a simple-double pair `(u,v)`, with `m_u=1` and `m_v=2`, the top local
coefficient is

```text
[s] S^-1 = -S_v/F_uv^2 + O(F_uv^-1).
```

Generically, after splitting `F_uv=c_uv*ell_uv^2`, this would have pole order
4 in `ell_uv`.  On `L_u`, the divisibility `S_v=kappa_uv*ell_uv` lowers it to
order 3.  The determinant has `ell_uv`-valuation
`2*(2*m_u*m_v)=8`, so the cofactor valuation rises from 4 to 5, and the gcd
gains one factor `ell_uv`.

For a double-double pair `(u,v)`, the top local coefficient is

```text
[t*s] S^-1 =
    S_t*S_v/F_uv^3 - S_tv/F_uv^2 + O(F_uv^-2).
```

Generically after splitting, the first pole would have order 6 in `ell_uv`.
On `L_u`, `S_v` contributes one factor `ell_uv`, so the leading pole has
order 5.  The determinant has `ell_uv`-valuation 16, so the cofactor
valuation rises from 10 to 11, and the gcd again gains one factor `ell_uv`.

Therefore, away from secondary exceptional intersections and assuming the
split factors are pairwise coprime, the replacement on `L_u` is

```text
R_u(x) = prod_{v in D_8, v != u} ell_uv(x),
D_8 = {0, r, -r},   2*r^2 = 1,
```

up to a nonzero scalar.  This is the local inverse-coefficient derivation of
the replayed replacement polynomials.

### General even-`N` replacement rule

The preceding coefficient argument is independent of `N`; only the double-root
count changes.  In odd characteristic not dividing `N`, the roots `±1` of
`H_N=T_N-1` are simple, while every distinct interior root is double.  Hence
the double-root set

```text
D_N = {v : H_N(v)=0, v != ±1}
```

has cardinality `N/2-1`.

Assume the generic single-line case: `Q(u)=0`, no second diagonal root line
holds, `B(u)!=0`, the split factors are pairwise coprime, and no secondary
residue collision occurs.  Then the same pole calculations give

```text
R_u(x) = prod_{v in D_N, v != u} ell_uv,
```

up to a nonzero scalar.  In particular,

```text
deg R_u = N/2-1    if u=±1 is an endpoint,
deg R_u = N/2-2    if u is an interior double root.
```

For `N=4`, `D_4={0}`: endpoint lines should gain one linear replacement
factor, while the zero double root gains none.  The updated Rust replay checks
the endpoint prediction over `p=191`:

```text
N=4 generic:   det=26 cofactor=26 gcd=11 reduced=15/15
N=4 endpoint:  det=25 cofactor=25 gcd=12 reduced=13/13
```

For `N=8`, `|D_8|=3`, recovering endpoint degree 3 and interior/zero degree 2.

### `N=16` replay and the secondary-collision layer

The full determinant/gcd replay extends to `N=16`.  Since `deg Delta=482`,
interpolation needs more than 482 sample points, so `p=191,239,431,479`
cannot host the replay; the smallest usable split modulus is `p=991`
(`16 | p+1`, roots `0, ±1, ±58, ±210, ±357`, endpoints simple, the other
seven roots double).  The generic template holds exactly:

```text
N=16 generic:   det=482 cofactor=482 gcd=275 reduced=207/207
N=16 endpoint:  det=481 cofactor=481 gcd=282 reduced=199/199   (a=3)
N=16 interior:  det=478 cofactor=480 gcd=280 reduced=200/198   (u=58)
N=16 zero root: det=478 cofactor=480 gcd=280 reduced=200/198   (b=0)
```

The endpoint gcd degree `282=275+7` and the interior/zero degree
`280=275-1+6` confirm the degree rule `N/2-1=7` and `N/2-2=6`, with the
replacement built directly as `prod_{v in D_16, v != u} ell_uv`.

However, `N=16` also exhibits a new secondary-collision layer that the
hypothesis list above does not exclude.  On the endpoint line at `a=1`
(and likewise `a=2,4`, but not `a=3`) over `p=991`, the gcd gains extra
degrees beyond the rule:

```text
N=16 endpoint a=1: det=481 cofactor=481 gcd=288 = 282+6
```

The extra factor is the square of a cubic, `((x-90)(x-234)(x-297))^2`.  Each
of its three roots is shared by two off-diagonal quadratics: `F_{-1,58}` and
`F_{0,634}` share `x=90`, `F_{-1,634}` and `F_{0,58}` share `x=234`, and
`F_{-1,0}` and `F_{58,634}` share `x=297`.  Thus the collision set is the
"rectangle" `{-1} x {0,58,634}`: each shared root enters the gcd once from
each of the two overlapping quadratics, hence the square.

### Secondary collisions are summation-relation loci

The rectangle structure has an exact group-law meaning.  Write `P_u` for a
point on `E: y^2=Q(u)` with x-coordinate `u` (over an algebraic closure).
The two roots of `F_rs` are `x(P_r + P_s)` and `x(P_r - P_s)`, so two
off-diagonal quadratics share a root if and only if a signed sum relation

```text
±P_r ± P_s ± P_{r'} ± P_{s'} = O
```

holds.  Consequently, for disjoint pairs, `Res_x(F_rs, F_{r's'})` is the
fourth Semaev polynomial `S4(r,s,r',s')` up to leading factors: the
rectangle-collision locus is exactly the 4-summation-relation locus on root
quadruples.  For adjacent pairs `F_{r,s}, F_{r,t}` sharing the root
`x(2*P_r)` instead, the condition is the weighted relation

```text
2*P_r = ∓P_s ± P_t,
```

a "doubling hits a pair-sum" locus.  Both types appear in the `N=16`
endpoint anomalies over `p=991`, with explicit relations verified by group
law in `F_991^2` (delta=3) inside the Rust replay:

```text
a=1 (b=-2):  P_0 + P_58 + P_634 - P_{-1} = O     rectangle {0,58,634,-1}
a=2 (b=-3):  P_58 - 2*P_781 + P_933 = O          triangle {58,781,933}
a=4 (b=-5):  P_0 - 2*P_357 + P_634 = O           triangle {0,357,634}
a=4 (b=-5):  P_210 + P_357 - 2*P_933 = O         triangle {210,357,933}
```

One 4-term relation forces all three complementary partitions simultaneously
(`F_{0,58}`∩`F_{634,-1}`, `F_{0,634}`∩`F_{58,-1}`, `F_{0,-1}`∩`F_{58,634}`),
which is why the `a=1` extra factor is a *square* of the cubic of shared
roots: each relation contributes its three shared roots twice.  The torus
indices of the roots are `u_k` with `k=0..8` (`1,933,781,634,0,357,210,58,-1`);
the `a=1` relation has the index analog `4+7-3 ≡ 8 (mod 16)`, but the
weighted triangle relations have no index analog, so this is recorded as a
curiosity, not a mechanism.

### Factor dictionary: every gcd factor is a group-law factor

The diagonal factor is a doubling factor.  Direct comparison with the
duplication formula gives

```text
F_rr(x) = A(r) * (x - x(2*P_r)),
x(2*P_r) = (3*r^2+a)^2 / (4*Q(r)) - 2*r = B(r) / (4*Q(r)),
```

verified symbolically: `B(r) = (r^2-a)^2 - 8*b*r` equals
`(3*r^2+a)^2 - 8*r*Q(r)`.  Hence the complete dictionary:

```text
F_rr (linear):     root  x(2*P_r)                    doubling
F_rs (quadratic):  roots x(P_r + P_s), x(P_r - P_s)  sum / difference
```

so every factor of the generic gcd template, and every secondary collision,
is a low-weight summation condition among the torus-root points `{P_u}`.

### Collision taxonomy, census, and additivity

A census over the `N=16` endpoint line at `p=991` (all `C(45,2)` pairs of
the 9 diagonal linears and 36 off-diagonal quadratics, curves `a=1..40`,
`b=-(a+1)`) shows that every secondary collision is generated by low-weight
summation relations of four types, with measured gcd-degree costs:

```text
rectangle (S4):    +-P_r +-P_s +-P_t +-P_u = O    -> 3 QQ roots, +2 each, +6
triangle:          2*P_r = ∓P_s +- P_t            -> LQ root +3, adjacent-QQ
                                                     root +3,          +6
torsion shift:     P_r + P_s = T in E[2]          -> LL root +3, root x(T)
                                                     of Q +1,          +4
tripling:          3*P_r = ∓P_s                   -> one adjacent-LQ root, +3
```

The tripling type (added 2026-12-27) is the adjacent line-quadratic event:
the line root `x(2*P_r)` equals a root of `F_rs` for a pair containing `r`,
so `x(2*P_r) = x(P_r +- P_s)`, which forces `3*P_r = ∓P_s` (the alternative
`P_r = ∓P_s` is excluded since the roots are distinct).  It is the boundary
case `t = r` of the triangle family, and its condition
`phi_3(r) - s*psi_3(r)^2 = 0` from the 3-division polynomial has `O(1)`
degree in `(a,b)`.

The torsion-shift gain splits into two roots (added 2026-12-27): the
line-line root `x(2*P_r) = x(2*P_s)` contributes `+3`, and the 2-torsion
x-coordinate `x(T)`, a root of `Q` where `F_rs` has the root
`x(P_r + P_s) = x(T)`, contributes `+1`.  Verified by group law: at `a=9`,
`P_0 + P_210 = T` with `x(T) = 891` a root of `Q`; at `a=11`,
`P_58 + P_210 = T` with `x(T) = 288`; at `a=18`,
`P_58 + P_210 = P_1` (the census endpoint `u=1`).

Every census case has its complete extra-factor content replayed natively:
the structural template (generic factors plus one replacement per 2-torsion
root) divides the measured gcd, and the quotient is an explicit product of
`(x - rho)^m` factors.  With baseline 282 (single endpoint line):

```text
a=23: rectangle {58,210,933,-1}              extra roots (67,849,857)^2   +6
a=40: rectangle {0,210,634,-1}               extra roots (622,624,635)^2   +6
a=13: rectangle {0,781,933,-1} + triangles {0,58,634}, {634,781,933}
      extra roots (91,499,608)^2 * (158,345,448,547)^3                  +18
a=18: rectangle {0,1,634,-1} (P_1 2-torsion) + torsion shift {58,210}
      extra roots (48,486,971)^2 * (984)^3 * (1)^1                      +10
a=9:  tripling 3*P_58 = -P_210 + torsion shift {0,210}
      extra roots (302,766)^3 * (891)^1                                  +7
a=11: tripling 3*P_0 = -P_781 + torsion shift {58,210}
      extra roots (142,277)^3 * (288)^1                                  +7
```

The `a=28` case is closed (added 2026-12-27): its relation lattice has rank
two, generated by a tripling `R1: 3*P_0 = P_58` and a triangle
`R2: 2*P_0 = P_634 - P_(-1)`.  The apparent rectangle `{0,58,634,-1}` is the
dependent combination `R1 - R2` (`P_0 - P_58 + P_634 - P_(-1) = O` verified),
not an independent relation.  The two generators share the line `L_0`: the
root `x(2*P_0) = 540` is carried by `L_0`, `F_{0,58}`, and `F_{634,-1}` and
gains `+5` (not `3+3+2`, since the second event on the same line adds no new
cofactor valuation), while the three remaining partition roots
`490 = x(P_0+P_{-1}) = x(P_0-P_634)`, `456 = x(P_0+P_634) = x(P_58+P_{-1})`,
`329 = x(P_0-P_{-1}) = x(P_58-P_634)` gain `+2` each:

```text
a=28: tripling {0,58} + triangle {0;634,-1} (rectangle = R1 - R2)
      extra roots (540)^5 * (329,456,490)^2                             +11
```

The `a=32` overlapping two-line case is closed (added 2026-12-27): both
`u=1` (endpoint) and `u=357` (interior double root) are 2-torsion, so the
structural template is `275 - 1 + 7 + 6 = 287` (the diagonal `F_{357,357}`
drops out and each root line carries its replacement; the determinant drops
`1+4=5`, the cofactor `1+2=3`).  The remaining `+7` is one rectangle
`{210,357,634,-1}` (`P_210 + P_357 - P_634 - P_(-1) = O` verified, with
`P_357` 2-torsion) whose partitions gain non-uniformly: the partition
`F_{210,634} cap F_{357,-1}` with the square on the exponent-2 quadratic
gains `+3` (root 28), while the two partitions with the square on the
exponent-5 quadratic — whose structural replacement split factor
`ell_{357,v}` already sits at the same root — gain `+2` each (roots
`358 = x(P_210+P_357) = x(P_634+P_{-1})` and
`911 = x(P_357+P_634) = x(P_210-P_{-1})`):

```text
a=32: structural 287 + rectangle with interior 2-torsion vertex
      extra roots (28)^3 * (358,911)^2                          +7 = 294
```

The per-root valuation picture (measured `(v_Delta, v_C)` minus the
template valuation `t` at each collision root) is:

```text
root type                                   (e_Delta, e_C)   gain = e_C
QQ partition, plain [5]+[2]                    (5,2)             2
QQ partition, square on [2]                    (7,3)             3
QQ partition, square on [5] + ell at root      (7,2)             2
QQ adjacent [5]+[5] (triangle)                 (6,3)             3
LQ (triangle or tripling)                      (6,3)             3
LL (torsion shift)                             (6,3)             3
2-torsion x-root of Q (torsion shift)          (3,1)             1
web root L+Q+Q, rank-2 lattice (a=28)          (8,5)             5
```

The gcd gain at a root is always the cofactor excess
`e_C = v_C - t < e_Delta`.  Event counts per curve (23 of the 40 sampled
curves carry 2-7 events) are consistent with a Poisson rate of about
`C(45,2)/p ~ 1` event per curve, matching the `O(N^4/p)` expectation at toy
scale.

### Determinant blindness and the pole-order law

The collision mechanism is now completely mechanized at the valuation level
(replay schema v7, added 2026-12-27).  Two structural facts hold at every
collision root.

**Determinant blindness.**  The determinant is always a unit times the
plain block product

```text
Delta(x) = unit * prod_r F_rr(x)^(m_r^2) * prod_{r<s} F_rs(x)^(2*m_r*m_s),
```

with only the factors degenerating on root lines (`Q(u)=0`) dropped.
Secondary collisions never change determinant valuations beyond the block
sum: all collision excess lives in the top cofactor.  The replay asserts
this at the generic control (quotient `[1]`, degree 482) and at all eight
census cases (constant quotient, degrees 481, and 477 at `a=32`).

**Cofactor pole law.**  At a root `xi` carried by template factors
`f_1, ..., f_k` (diagonal lines, simple-root quadratics, square quadratics
from 2-torsion vertices, replacement split factors), the cofactor valuation
is

```text
v_C(xi) = v_Delta(xi) - max_i pi(f_i),
```

with pole order `pi` read off the local algebra:

```text
factor                                        pi
diagonal F_rr (root multiplicity m)           2*m - 1
simple pair F_rs                              m_r + m_s - 1
square pair (2-torsion vertex)                2*(m_r + m_s - 1)
                                                - 1 if the structural
                                                  split factor is at xi
simple pair at 2-torsion x-root x(T)          m_r + m_s - 2
replacement split factor ell                  0
```

Consequently the gcd gain over the structural template is

```text
gain(xi) = (sum_i pi_generic(f_i)) - max_i pi(f_i),
```

where the template charges the generic pole order; the 2-torsion
x-coordinate alone has `pi_generic = m_r+m_s-1` against
`pi_actual = m_r+m_s-2`, which is exactly the singleton gain `+1` of the
torsion shift.  In Smith normal form: if `e_1 >= e_2 >= ...` are the
elementary divisors of the multiplication-matrix family `M(x)` at `xi`,
then `v_Delta(xi) = sum_i e_i` and `v_C(xi) = sum_{i>=2} e_i`, so the pole
order `pi` of a block is its largest elementary divisor.  The measured
nullities (number of divisors `>= 1`) per factor are: diagonal `2` for
`m=2` and `1` for `m=1`; simple pair `4` for `(2,2)` and `2` for `(2,1)`
and `(1,1)`; square pair `2`; simple pair at `x(T)` `6` (three divisors
per ordered block); replacement split factor `2`.  Globally, the pole
divisor of `q_top = C/Delta` is exactly

```text
D(x) = prod_xi (x - xi)^(E(xi)),   E(xi) = max pole order at xi,
```

and `G = Delta / D`: the certificate denominator is the max-pole-order
divisor.  The replay asserts the full law — determinant valuation equals
the block sum, cofactor valuation equals determinant minus the largest
pole order, gain equals the generic pole-order sum minus the largest pole
order, and nullity is additive over factors — at every census extra root,
recovering the per-relation costs: rectangle partition `(3+2)-3 = 2`,
triangle roots `(3+3)-3 = 3` twice, torsion shift `3 + 1`, tripling `3`,
the `a=28` web root `(3+3+2)-3 = 5`, and the `a=32` partitions
`(3+4)-4 = 3` and `(5+2)-5 = 2`.

### Collision loci are explicit: degree bounds and the full census (schema v8)

On any root line the curve parameter is affine, `b = b(a)`, and the monic
Semaev coefficients `F_rs = x^2 - 2 T_rs x + U_rs` are affine resp.
quadratic in `a`, while the doubling numerator `B(r)` is quadratic and the
curve cubic `Q(r)` is affine.  Every collision condition is therefore an
explicit polynomial in `a` of bounded degree (replay schema v8 builds all of
them symbolically):

```text
torsion shift {r,s}:     L = B(r) Q(s) - B(s) Q(r)             degree <= 3
rectangle partition:     L = (U-U')^2 + 4 (T-T') (T U' - T' U) degree <= 4
triangle (r; {s,t}):     L = B^2 - 8 T B Q + 16 U Q^2          degree <= 4
tripling (r, t):         same form with r in {s,t}             degree <= 4
```

At `N=16` over `p=991` the exact degree census is: all 36 torsion loci of
degree exactly 3 (leading coefficient `(s-r) a^3`), all 378 rectangle
partition loci of degree exactly 4, all 72 tripling loci of degree exactly
4, and 252 triangle loci of degree 4 except two of degree 3.  No locus is
the zero polynomial: no relation tuple holds identically on the line.  Hence
each relation holds for at most four curve parameters on the line, and the
total number of exceptional curve parameters on any root line is at most
`36*3 + 378*4 + 252*4 + 72*4 = 2916 = O(N^4)` with the constant exhibited —
upgrading the `O(1)`-degree claim from an observation to a computation.

The locus roots reproduce the entire census.  For each `a = 1..40` on the
endpoint line the replay collects the locus roots into collision events
(two events per torsion shift, two per triangle, one per tripling or
rectangle partition), merges the factor tables at shared roots, and applies
the pole-order law.  The predicted events match the measured gcd at every
curve exactly: 23 carriers with total gains

```text
a=1:+6   a=2:+6   a=4:+12  a=7:+6   a=8:+12  a=9:+7   a=11:+7
a=13:+18 a=15:+4  a=16:+6  a=18:+10 a=21:+6  a=23:+6  a=25:+6
a=27:+6  a=28:+11 a=30:+6  a=32:+7  a=33:+8  a=34:+10 a=37:+10
a=39:+6  a=40:+6
```

and 17 silent curves whose gcd is exactly the structural template.  Twelve
of these carriers (a=7,8,15,16,21,25,27,30,33,34,37,39) had not been
documented case-by-case before; their measured gcd degrees and full extra
factors are now asserted natively.  The independent factor scan (pairwise
shared roots of the structural factors plus the 2-torsion singleton roots)
finds exactly the predicted event roots and no others, and every event
carries a strictly positive pole-law gain.

One new refinement of the pole table emerged here: line-quadratic events at
a *simple* vertex (`m_r = 1`) gain `+1`, because the simple diagonal `F_rr`
is a determinant factor (exponent `m_r^2 = 1`) but not a gcd factor, while
its generic pole `2 m_r - 1 = 1` still enters the pole sum.  Measured at
`a=33` root 347 (tripling `3 P_990 = ∓ P_210`: `v_det=5, v_cof=3,
v_gcd=3` against template `2`) and at `a=37` root 414 (triangle
`2 P_990 = ± P_0 ± P_634`: `v_det=9, v_cof=6, v_gcd=6` against template
`5`).  The pole-order law is thus fully uniform over determinant factors;
no gain-zero events exist.

### `O(N^2)` group-law certificate scan (schema v9)

The locus census exhibits the collision conditions as `O(N^4)`
bounded-degree polynomials, but evaluating all of them is itself an
`O(N^4)`-evaluation certificate.  The group-law structure supports an
`O(N^2)` scan instead: every collision event is a duplicate value in

```text
V = { x(P_r + P_s), x(P_r - P_s) : r < s }
    ∪ { x(2 P_r) : r not 2-torsion }
    ∪ { x in F_p : Q(x) = 0 }
```

with `|V| = K^2 + |Q(F_p)|`, `K = N/2 + 1`; building `V` costs `K^2`
point operations over `F_{p^2}` (point lifts by Tonelli-Shanks square
roots, the torus-twist component carrying the nonresidue `y` values).
Duplicates classify by tag:

```text
diag + diag                   torsion shift LL   (2 P_r = ±2 P_s)
diag_r + pair(s,t), r in      tripling           (3 P_r = ∓ P_t)
diag_r + pair(s,t), r not in  triangle           (2 P_r = ±P_s ± P_t)
pair + pair, disjoint         rectangle          (S4 relation)
pair + pair, adjacent         triangle
plain pair + Q-root           torsion singleton  (P_r + P_s = ±T)
```

The scan reproduces the full census at `a=1..40` with identical per-root
pole-law gains: every predicted event is a duplicate group with at least
two non-degenerate tags, and the factor table (`Diag` / `PairSimple` /
`PairDouble{ell}` / `PairAt2Torsion`) is read off the tags.

The zero-gain duplicates are exactly classified and never enter the gcd:
(i) the square-pair degeneracy `x(P_r+P_s) = x(P_r-P_s)`, which holds
iff a pair member is 2-torsion — one tag is discarded, so it is not a
collision; (ii) the structural coincidence of a both-endpoints-2-torsion
pair with the third torsion root — automatic, since the three 2-torsion
points sum to `O` (observed at `a=32`, root 633); and (iii) the
4-torsion coincidence `x(2 P_r) = x(T)` of a single diagonal with a
`Q`-root (observed at `a=1`, root 1, i.e. `2 P_990 = ±P_1` and
`4 P_990 = O`): the `Q`-root value is not a determinant factor, so the
cluster carries a single det-only simple diagonal whose generic pole
equals its actual pole, gain 0.  A plain pair meeting a `Q`-root with at
least one non-2-torsion endpoint is instead a genuine torsion-singleton
event (pole `m_r + m_s - 2`), e.g. at `a=9`.

Deterministic per-curve relation bounds follow from the group law alone:
rectangles are `O(K^3)` (three members determine the fourth up to sign),
triangles `O(K^2)` (`2 P_r = ±P_s ± P_t` determines `t` from `(r,s)` up
to sign), torsion shifts `O(K)` (`P_r + P_s` in `E[2]`, at most four
targets per `r`), and triplings `O(K)` (`3 P_r = ±P_s`).  Hence a fixed
curve has `O(K^3)` relations in the worst case, all detected by the
`Õ(K^2) = Õ(N^2)` scan; at the certificate scale `N ~ r^{1/3}` this is
`Õ(r^{2/3})` — a two-order improvement over locus evaluation, but still
above the `r^{1/3}` target, so a subquadratic (or batched, amortized)
certificate remains the open gap.

### Collision accounting

The counting is favorable to the certificate program.  With `K=N/2+1`
roots, the number of rectangle conditions is `C(K,4)=O(N^4)` (each 4-term
relation kills its three partitions at once), the number of adjacent
triangle conditions is `K*C(K-1,2)=O(N^3)`, the number of torsion-shift
conditions is `C(K,2)=O(N^2)` (bounded-degree condition that `P_r+P_s` is
2-torsion), and the number of tripling conditions is `O(K^2)=O(N^2)`
(`phi_3(r) - s*psi_3(r)^2 = 0`).  Every condition is a polynomial of `O(1)`
degree in `(a,b)`, now exhibited explicitly (schema v8): on any root line
the torsion locus has degree exactly 3 and the rectangle, triangle, and
tripling loci have degree at most 4 in `a` (degree census above), and none
is identically zero.  At the target
scale `N~r^(1/3)`, `p~r`, a random curve therefore satisfies
`O(N^4/p)=O(N)` rectangle conditions and `O(N^3/p)=O(1)` triangle, torsion,
and tripling conditions in expectation.  Each relation costs at most a
small constant of gcd degrees (the largest observed is `+7`, a rectangle
with an interior 2-torsion vertex; dependent webs such as the rank-2 `a=28`
lattice only merge roots and lower the total), so the expected total degree
loss is `O(N)` against the `Theta(N^2)` template degree — a lower-order
perturbation of the certificate degrees.  Markov's inequality gives
collision count `<=N^(1+epsilon)` on all but an `o(1)` fraction of curves.
What remained open after schema v9 was cheap certification for a *fixed*
deployed curve: verifying zero (or few) collisions directly costs `O(N^4)`
`S4` evaluations or `Õ(N^2)` group-law operations, with the deterministic
`O(K^3)` per-curve relation bound in hand.  Schema v10 below closes this
gap at the level of the cost analysis: the exact scan is stronger than
necessary and leaves the critical path.

The replay verifies the square structure directly: `extra` divides the
actual gcd, `deg extra=6`, and `extra = gcd(extra, extra')^2`.

### Certificate role reduction: baseline plus readout (schema v10)

The exact `Õ(N^2)` scan is stronger than what the complexity argument
needs.  The key observation is that gcd reduction never changes the
rational function: `q_top = C/D = (C/G)/(D/G)` is the same function
whether or not collisions occur; a collision only shrinks the reduced
representation (the degree drops by the pole-law gain).  Downstream
stages consume the function, and the catastrophic failure — collapse
toward the top-socle vanishing locus — is controlled independently by
the nonvanishing theorem and the target randomization.  The
certificate's sole remaining job is therefore to bound the loss

```text
L(curve) = baseline_gcd_degree - actual_gcd_degree
```

away from the `Theta(N^2)` template scale, not to enumerate the events.

Boundedness comes from the proven multiplicity bound.  At even `N` with
the characteristic not dividing `N`, every root has `m <= 2`, so the
pole table is bounded: diagonal `<= 3`, simple pair `<= 3`, square pair
`<= 5`, pair at a 2-torsion root `<= 2`, split factor 0.  The pole-law
gain at a root with `k` incident factors is at most `6(k-1)`.  Under the
equidistribution heuristic H2 (the values `x(P_r ± P_s)` behave as
independent uniform `F_p` points under the instance randomization),
duplicate pairs are Poisson with mean `Theta(N^4/p) = Theta(N)` at scale
`p = Theta(N^3)`; a value has multiplicity `>= 4` with total probability
`O(N^8/p^3) = O(1/N)`, so `k = O(1)` at every root w.h.p., and Markov
gives at most `N^{1+epsilon}` collision roots with probability
`>= 1 - O(N^{-epsilon})`.  Hence `L = O(N^{1+epsilon}) = o(N^2)` w.h.p.:
the reduced degree is `(1 - o(1))` of the template, certified a priori.

The critical-path certificate is then three cheap pieces:

```text
(i)   O(N) structural baseline: test Q(r) = 0 for the K torus roots and
      apply the proven replacement-degree rules -> expected degree;
(ii)  O(1) post-hoc readout: the computation itself reports the reduced
      degrees, so L = baseline - actual is free;
(iii) retry on excess: re-randomized instance iff L > tau = N^{1+eps};
      per-trial failure probability N^{-eps} -> expected trials 1 + o(1).
```

Total certificate cost `O(N)(1+o(1)) = O(r^{1/3})`, within the
cube-root budget; the `Õ(N^2)` scan is demoted to a diagnostic and a
validation harness.  Note the honest shift in what is tolerated: at
scale `P(no collision) -> 0`, so the algorithm must absorb a `Theta(N)`
loss on essentially every run; the template has `Theta(N^2)` slack, and
retry only triggers on the tail event `L > N^{1+eps}`.

Toy validation (schema v10 census, full endpoint line `a=1..990` at
`N=16`, `p=991`; 988 nonsingular curves, 2 singular skipped):

```text
carriers              550/988 (55.7%); 438 silent
event roots           1798 total, mean 1.820 per curve
mean loss             4.61 gcd degrees (1.63% of the 282 template)
max loss              58 at a=243 (20.6%): a 20-root web with a gain-10
                      root (148) and a gain-5 root (869)
zero-gain             structural 9 curves, 4-torsion 16 curves
nonrational events    0 (every event root on the line is F_p-rational)
P(0 event roots)      0.443  vs  P(0 locus hits) 0.442  (agreement)
mean locus hits       1.432  vs  degree-sum/p = 2.942
P(L>tau)              tau=6: 0.254, 12: 0.091, 18: 0.025,
                      24: 0.010, 30: 0.005
```

Two structural readings.  First, the scan and the independent locus
model agree on the silent fraction (0.443 vs 0.442), while the naive
Poisson guess `exp(-1.82) = 0.162` fails badly: events clump because one
relation forces several event roots at once (complementary partitions,
the torsion-shift singleton pair, webs such as `a=28`), and the same
clumping is visible on the locus side — the natural Poisson variable is
the relation, not the root.  Second, the tail is thin: the loss exceeds
30 degrees on only 0.5% of curves, and the single heavy outlier `a=243`
(loss 58, one root of gain 10) is exactly the boundedness stress case
for the `k = O(1)` claim; classifying its relation lattice is the
analogue of the `a=28`/`a=32` closures and is the next case study.  The
measured mean locus hits 1.432 against the degree-sum prediction 2.942
quantifies the clustering: loci vanish together, so per-curve hit counts
are overdispersed relative to independence.

Caveats: H2 is a heuristic input, validated here only at `N=16`; the
retry architecture assumes the instance randomization re-rolls the
census (the same H2); and root multiplicities above 2 are excluded only
by the characteristic-not-dividing-`N` hypothesis.

### Endpoint roots `u=±1`

Let `epsilon=u=±1`, so `b=-epsilon*(a+1)`.  The three contributing split
factors come from the double roots `0,r,-r`:

```text
F_epsilon,0 = (x + epsilon*(a+2))^2,
prod_{delta=±1} ell_epsilon,delta*r
  = x^2 + epsilon*(4a+10)*x + (2*a^2+8*a+7),
```

where the second equality is up to a nonzero scalar and follows by expanding
the square factorizations of `F_epsilon,±r`.  Hence

```text
R_u(x) = (x-(b-u)) * (x^2 + u*(4a+10)*x + (2*a^2+8*a+7)),
```

because `x-(b-u)=x+u*(a+2)`.  Thus the generic gcd gains net degree 3, while
determinant and cofactor each
drop one degree:

```text
Delta: 114 -> 113,
C:      114 -> 113,
G:       59 -> 62,
q_top:   55/55 -> 51/51.
```

### Interior double roots `u=±r`

Let `v=-u` be the other double interior root.  Here `u^2=1/2` and
`b=-u*(a+1/2)`.  The two contributing factorizations are

```text
F_u,0  = (1/2)*(x + 2*u*(a+1))^2,
F_u,-u = 2*(x + u*(a+1/2))^2.
```

Therefore

```text
R_u(x) = (x-b) * (v*x - (a+1))
       = -u*(x + u*(a+1/2))*(x + 2*u*(a+1)),
```

up to the displayed nonzero scalar, because `1/u=2*u`.  The degree-1 diagonal
factor is replaced by this degree-2 factor.  The root
multiplicity also gives different determinant and cofactor drops:

```text
Delta: 114 -> 110,      (drop m_u^2 = 4)
C:      114 -> 112,     (drop 2)
G:       59 -> 60,      (replace degree 1 by degree 2)
q_top:   55/55 -> 52/50.
```

This is the source of the unequal reduced numerator/denominator degrees found
in the previous quotient-inverse replay.

### Zero double root `u=0`

Here the line is `b=0`, and `F_00(x)=a^2` is already constant.  The two
contributing factorizations are

```text
F_0,r  = (1/2)*(x - 2*a*r)^2,
F_0,-r = (1/2)*(x + 2*a*r)^2.
```

The replacement is therefore

```text
R_0(x) = (x-2*a*r)*(x+2*a*r) = x^2 - 2*a^2,
```

for the nonspecial single-line case, giving

```text
Delta: 114 -> 110,
C:      114 -> 112,
G:       59 -> 60,
q_top:   55/55 -> 52/50.
```

For the special case `a=1`, the replay finds the enlarged replacement
`x^2*(x^2-2)`, giving `G`-degree 62 and the reduced fraction `50/48`.  The
extra `x^2` is an endpoint-diagonal residue collision:

```text
F_1,1(x) = -8*x,
F_-1,-1(x) = 8*x
```

at `(a,b)=(1,0)`.  For the monic

```text
H_8(u) = u^2*(u^2-1)*(u^2-1/2)^2,
```

the endpoint normalizers in the local functional are

```text
q_1(0)  = H_8(u)/(u-1)  |_{u=1}  =  1/2,
q_-1(0) = H_8(u)/(u+1)  |_{u=-1} = -1/2.
```

Each simple endpoint block contributes `1/(q_epsilon(0)^2*F_epsilon,epsilon)`
to `q_top`.  The coefficient of `x^-1` is therefore

```text
-1/(8*q_1(0)^2) + 1/(8*q_-1(0)^2) = 0,
```

so the two endpoint poles cancel.  No other `F_rs` acquires an `x=0` root,
because `F_rs(0)=(r*s-1)^2` at `(a,b)=(1,0)`, and among the `N=8` roots only
`(1,1)` and `(-1,-1)` have `r*s=1`.  Thus `q_top` is analytic at `x=0`.

The determinant has exactly the two endpoint factors `x^2`.  Since
`C=Delta*q_top`, the top cofactor also has `x^2`; consequently the gcd gains
`x^2`, giving the enlarged replacement `x^2*(x^2-2)`.  Overlapping-line cases
still need separate treatment.

## Verification record

The dependency-free Rust replay was formatted with `rustfmt`, compiled with
`rustc 1.87.0 -O`, and exited with `replay_status=pass`.  Package-level
checking also passed:

```text
cargo +1.88.0 check --example aux_torus_diagonal_gcd_replay
```

The replay checks the generic template and all stable replacement cases over
`p=191`; it rechecks the interior and endpoint replacements over `p=239`.  The
2026-12-26 replay schema `aux-torus-diagonal-gcd-replay/v5` added the `N=4`
generic and endpoint controls for the general even-`N` degree rule, the full
`N=16` replay over `p=991` (generic, endpoint, interior, and zero-root
profiles), the square-structure check of the `N=16` endpoint `a=1` secondary
collision, the `F_991^2` group-law verification of the four collision
relations above (one rectangle, three triangles), and the eight-case
endpoint-line collision census.  The 2026-12-27 schema
`aux-torus-diagonal-gcd-replay/v6` extended the census from degree profiles
to the complete extra-factor content: for each of
`a=9,11,13,18,23,28,32,40` the structural template (generic factors plus one
replacement per 2-torsion root) is divided out of the measured gcd and the
quotient is asserted root-by-root as an explicit product of `(x-rho)^m`
factors; the group-law verification covers all nineteen relations
(six independent rectangles, six triangles, three torsion shifts, three
triplings, and the dependent `a=28` rectangle), with
`y`-coordinates over `F_991^2` on either the real or the torus-twist
component as the quadratic character of `Q(u)` dictates.  The same-day
schema `aux-torus-diagonal-gcd-replay/v7` adds determinant blindness and the
pole-order law: the determinant is asserted to be a unit times the plain
block product at the generic control and at every census case, and at each
of the 25 census extra roots the replay checks the determinant valuation
against the block sum, the cofactor valuation against determinant minus
largest pole order, the gcd gain against the generic pole-order sum minus
largest pole order, and the multiplication-matrix nullity against the
additive per-factor table.  The 2026-12-28 schema
`aux-torus-diagonal-gcd-replay/v8` adds the collision locus census: all 738
torsion, rectangle, triangle, and tripling condition polynomials are built
symbolically in the curve parameter on the endpoint line, the exact degree
census and properness are asserted, and the locus roots are shown to
reproduce the full measured census at `a=1..40` — 23 carriers and 17 silent
curves, with the complete extra-factor content, per-root pole law, and
nullity checked natively at every curve, plus an independent factor scan
confirming that no unpredicted event occurs anywhere.  The census degrees
were first measured by an independent numpy replay calibrated against the
Rust harness on `a=1,2,3,4`, then re-verified natively in the Rust replay.
The discriminant, derivative-vanishing, endpoint-product,
interior-product, and zero-root-product identities added on 2026-12-24 were
rechecked symbolically.  The endpoint normalizers and residue cancellation
added on 2026-12-25 were also rechecked symbolically.  Known small-modulus
extra cancellations, such as the previously noted off-line degree drops, are
excluded rather than promoted to a stable family.  The 2026-12-29 schema
`aux-torus-diagonal-gcd-replay/v9` adds the group-law certificate scan: the
replay lifts every `N=16` root to an `F_{991}^2` point by Tonelli-Shanks,
builds the value set `V`, groups duplicate values, discards the square-pair
degeneracy, and asserts that the scan events equal the locus-census events
with identical per-root pole-law gains at every `a=1..40`; the zero-gain
duplicates are asserted to be exactly the structural class (observed at
`a=32`, root 633) and the 4-torsion class (observed at `a=1`, root 1), each
checked to carry pole-law gain 0.  The v9 source also repairs a single-token
transcription error introduced in the 2026-12-28 push of schema v8 (commit
`0e23e4b9`): the elimination update in `determinant_and_solution` read
`a[row * dim + k]` where the pivot row `a[col * dim + k]` was intended, so
every determinant computed by the committed v8 file was wrong.  The error
surfaced on replay after a clean re-clone, was isolated by an independent
numpy reimplementation plus a pivot trace, and is fixed in the v9 source;
the previously recorded v8 hash fields described the intended (uncorrupted)
v8 source, and the fields above now record the repaired v9 source and its
passing output.  The 2026-12-30 schema `aux-torus-diagonal-gcd-replay/v10`
refactors the scan to `F_{p^2}`-keyed events (non-rational groups would be
reported rather than asserted; none occur) and adds the full endpoint-line
loss census over all 988 nonsingular curves `a=1..990`: per-curve loss and
event-root histograms, the max-loss profile (`a=243`, loss 58, 20 roots
including a gain-10 root), the structural and 4-torsion zero-gain totals
(9 and 16 curves), the silent-fraction agreement between the scan and the
locus model (0.443 vs 0.442), the mean locus-hit count (1.432 against the
degree-sum prediction 2.942), and the retry table `P(L>tau)` for
`tau=0..30`; the `a<=40` entries are asserted against the verified v9
table.  The v10 gate is `rustc 1.88.0 --edition 2021 -O` with zero
warnings and `replay_status=pass` (the package-level cargo check was not
re-run this turn; the example remains dependency-free and is compiled
standalone, so the rustc gate is equivalent for this file).

## Consequence

The generic gcd exponent template now follows from a local Gorenstein/CRT
valuation argument, not only from interpolation.  The main `N=8` replacement
polynomials also follow from the next layer of the same local expansion: the
root line makes each contributing off-diagonal `F_uv` a square, while the
relevant first derivative is divisible by its split factor, raising the top
cofactor valuation by exactly one for each contributing double root.

The unequal `52/50` degrees are explained by the determinant dropping four
degrees, the cofactor dropping two, and the gcd gaining one degree on interior
double-root lines.  The endpoint, interior, nonspecial zero-root, and special
`a=1` zero-root replacements now have local derivations matching the Rust
replay.  The double-root count also gives a general even-`N` replacement-degree
rule, replayed at `N=4`, `N=8`, and now in full at `N=16` over `p=991`.

The `N=16` replay also shows that the degree rule's genericity hypotheses must
include pairwise coprimality of the whole off-diagonal `F_rs` family, and it
identifies the failure modes explicitly: rectangle collisions are 4-summation
relations (`Res_x(F_rs, F_r's')=S4(r,s,r',s')`), adjacent-triangle collisions
are weighted `2*P_r = ∓P_s ± P_t` relations, linear-linear collisions are
2-torsion shifts `P_r + P_s in E[2]`, and adjacent line-quadratic collisions
are tripling relations `3*P_r = ∓P_s`.  Every census case now has its
complete extra-factor content and its generating relations replayed
natively, including the two rank-2 webs: the `a=28` lattice (tripling plus
triangle, the rectangle being their dependent combination) and the `a=32`
overlapping two-line template (interior 2-torsion vertex raising one
rectangle partition by `+1`).  Mechanistically, the determinant is blind to
all of this — it is a unit times the plain block product — and the whole
secondary layer is a cofactor phenomenon governed by the pole-order law:
the gcd gain at a collision root is the generic pole-order sum of the
coincident factors minus the largest pole order, the pole divisor of
`q_top` is exactly the max-pole-order divisor, and the multiplication
matrix's largest elementary divisor at a root equals its block's pole
order.  The collision count is `O(N^4)` conditions of
exhibited bounded degree (torsion exactly 3, the rest at most 4 on any root
line, none identically zero) with `O(1)` gain per relation (largest observed
`+7`), so collisions are an `O(N)` expected degree perturbation against the
`Theta(N^2)` template at scale `N~r^(1/3)`, not a threat to the certificate
degree asymptotics; and the certificate itself is now role-reduced (schema
v10): an `O(N)` structural baseline plus an `O(1)` post-hoc degree readout
with retry on excess loss, expected cost `O(N)(1+o(1)) = O(r^{1/3})` under
the equidistribution heuristic H2, with the `Õ(N^2)` group-law scan
demoted to a diagnostic that validates H2 and the gain accounting.

This still does not establish an `O(r^(1/3))` single-target algorithm or an
auxiliary-torus impossibility result.  The explicit collision-locus degree
formulas are now in place (torsion degree 3, rectangle/triangle/tripling
degree at most 4 per condition on any root line, with properness verified),
so the exceptional-set count has an exhibited constant; the per-curve
relation count is deterministically `O(K^3)`; and schema v10 removes the
`Õ(r^{2/3})` exact certificate from the critical path in favour of an
`O(N)` baseline plus `O(1)` readout with retry, validated by the full
endpoint-line loss census.  The next discriminating obligations are
(a) classifying the `a=243` maximal-loss web (20 roots, one root of gain
10) as the boundedness stress case for the `k = O(1)` lemma,
(b) formalizing the equidistribution input H2 (or replacing it by a
proved substitute) at general even `N`, including gain additivity over
co-located events beyond the verified rank-2 examples, and
(c) repository-native rank-profile generator replay.
