# Diagonal gcd mechanism and even-`N` replacement rule

- **Date:** 2026-12-22; local valuation argument added 2026-12-23; replacement derivation added 2026-12-24; endpoint-residue collision added 2026-12-25; general-even-`N` rule added 2026-12-26
- **Status:** generic exponent template, the `N=8` replacement factors, and the general even-`N` replacement-degree rule have local derivations
- **Scope:** determinant/top-cofactor gcd of toy Chebyshev quotients; no PCC, deployed-curve, or cube-root claim
- **Source:** `suite/examples/aux_torus_diagonal_gcd_replay.rs`
- **Source SHA-256:** `abafd6f3500d5f3e8d53410e7797ccc1a022224670701c0724dfad3b4ba381a7`
- **Replay-output SHA-256:** `45db349cad2d547519540416d9babe74967274347053acaf73d41bb2fcfaaa60`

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
R_u(x) = prod_{v in D_N, v != u} ell_uv(x),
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
Full determinant replay at `N>=16` remains open; the general rule is proved at
the local coefficient/valuation level, not by a large-instance replay.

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
2026-12-26 replay schema `aux-torus-diagonal-gcd-replay/v2` adds the `N=4`
generic and endpoint controls for the general even-`N` degree rule.  The
discriminant, derivative-vanishing, endpoint-product, interior-product, and
zero-root-product identities added on 2026-12-24 were rechecked symbolically.
The endpoint normalizers and residue cancellation added on 2026-12-25 were also
rechecked symbolically.  Known small-modulus extra cancellations, such as the
previously noted off-line degree drops, are excluded rather than promoted to a
stable family.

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
rule, with the `N=4` endpoint control replayed in Rust.

This still does not establish full determinant/gcd templates for `N>=16`, an
`O(r^(1/3))` single-target algorithm, or an auxiliary-torus impossibility
result.  The next discriminating test is a determinant replay at `N=16` on a
split modulus, followed by repository-native rank-profile generator replay;
overlapping-line cases remain separate.
