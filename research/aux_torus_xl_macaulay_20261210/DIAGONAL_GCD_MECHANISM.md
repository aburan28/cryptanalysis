# Diagonal gcd mechanism for the unequal-degree `N=8` fractions

- **Date:** 2026-12-22
- **Status:** split-modulus mechanism replayed in repository Rust; toy parameters only
- **Scope:** determinant/top-cofactor gcd of the `N=8` Chebyshev quotient; no PCC, deployed-curve, or cube-root claim
- **Source:** `suite/examples/aux_torus_diagonal_gcd_replay.rs`
- **Source SHA-256:** `15a02fc3ceb84cd718896628fb37178eafc4d8731a4723c9c9f1ced5e59d9a84`
- **Replay-output SHA-256:** `2d42eca59adab1888d12dba666507925f8537270eee8929dca96289c600cbd40`

## Setup

Let `F_rs(x)=S3(r,s,x)` for roots `r,s` of the monic `H_8=T_8-1`, with root
multiplicity `m_r`.  Over the split toy moduli `p=191` and `p=239`, the radical
roots are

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

## Generic gcd template

The split-modulus replay validates, up to scalar normalization, the generic
template

```text
G_8(x) =
  prod_{r: m_r=2} F_rr(x)
  prod_{r<s} F_rs(x)^(m_r*m_s + 1_{m_r=m_s=2}).
```

For the above root multiplicities this has degree 59.  Both `Delta` and `C`
have degree 114, so the generic reduced fraction is `55/55`.

## Root-line replacements

On a diagonal root line

```text
L_u:  b + u*(u^2+a) = 0,
```

the diagonal factor `F_uu(x)=A(u)x+B(u)` becomes the constant `B(u)`.  The gcd
does not merely lose that factor; it gains a small replacement factor.

### Endpoint roots `u=±1`

The replay validates

```text
R_u(x) = (x-(b-u)) * (x^2 + u*(4a+10)*x + (2*a^2+8*a+7)).
```

Thus the generic gcd gains net degree 3, while determinant and cofactor each
drop one degree:

```text
Delta: 114 -> 113,
C:      114 -> 113,
G:       59 -> 62,
q_top:   55/55 -> 51/51.
```

### Interior double roots `u=±r`

Let `v=-u` be the other double interior root.  The replay validates

```text
R_u(x) = (x-b) * (v*x - (a+1)).
```

The degree-1 diagonal factor is replaced by this degree-2 factor.  The root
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

Here the line is `b=0`, and `F_00(x)=a^2` is already constant.  The replay
validates the replacement

```text
R_0(x) = x^2 - 2*a^2
```

for the tested nonspecial values of `a`, giving

```text
Delta: 114 -> 110,
C:      114 -> 112,
G:       59 -> 60,
q_top:   55/55 -> 52/50.
```

For the special case `a=1`, the replay finds the enlarged replacement
`x^2*(x^2-2)`, giving `G`-degree 62 and the reduced fraction `50/48`.

## Verification record

The dependency-free Rust replay was formatted with `rustfmt`, compiled with
`rustc 1.87.0 -O`, and exited with `replay_status=pass`.  Package-level
checking also passed:

```text
cargo +1.88.0 check --example aux_torus_diagonal_gcd_replay
```

The replay checks the generic template and all stable replacement cases over
`p=191`; it rechecks the interior and endpoint replacements over `p=239`.
Known small-modulus extra cancellations, such as the previously noted off-line
degree drops, are excluded rather than promoted to a stable family.

## Consequence

The unequal `52/50` degrees are no longer an unexplained reconstruction
artifact: they follow from the determinant dropping four degrees, the cofactor
dropping two, and the gcd gaining one degree on interior double-root lines.
The endpoint and zero-root replacements give a complete local explanation for
all stable `N=8` degree tables tested so far.  This strengthens the diagonal
exceptional-locus account but does not prove a general-`N` theorem, an
`O(r^(1/3))` single-target algorithm, or an auxiliary-torus impossibility
result.
