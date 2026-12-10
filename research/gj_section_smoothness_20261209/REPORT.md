# Explicit generalized-Jacobian r-torsion sections on a toy curve

## Question

An earlier assessment (`runs/ecdlp_smoothness_lead_assessment_20261209`, not in
this repository) of the generalized-Jacobian lead stated that the standard
generalized Jacobian
`J_{m[O]}` has order `#E(F_q) q^{m-1}`, that projection gives a canonical
isomorphism `J_{m[O]}(F_q)[r] ~= E(F_q)[r]` for `r` coprime to `p`, and that the
resulting section has not been instantiated. This run asks the concrete
follow-up: **can the section and a divisor representative be built explicitly
on the curve the earlier census used, and what closed-point degrees does the
representative have?**

This is a toy measurement. It does not evaluate the missing source's sampling
law, and it makes no smoothness-density, timing or scalar-recovery claim.

## Model

`E/F_5 : y^2 = x^3 - x`, identity `O`. There are eight rational points,
`E(F_5) ~= Z/2 x Z/4`: `O`, the three 2-torsion points `Z=(0,0)`, `T1=(1,0)`,
`T2=(4,0)`, and four points of order 4. Consequently `#E[2] = 4`,
`#E[3] = 1`, `#E[4] = 8` (all of `E(F_5)` is 4-torsion).

Two group models are built from divisor classes:

| model | unit group | kernel order | total order |
|---|---|---|---|
| normalized `J_m/k^*` | `(1+t F_5[[t]])/(1+t^m F_5[[t]])` | `5^(m-1)` | `8 * 5^(m-1)` |
| extended `J_m` | `(F_5[[t]])^*/(1+t^m F_5[[t]])` | `4 * 5^(m-1)` | `32 * 5^(m-1)` |

The extended model is the line-bundle-with-trivialization description: the
constant units are a `k^*` factor. The normalized model is the quotient by that
factor, and is the model in which the kernel is a `p`-group.

**Group law.** Write `t = x/y`, so `div(t) = O + Z - T1 - T2`, and let

```
D_P = P + Z - T1 - T2 = P - O + div(t).
```

The class of `D_P` is `(P, 1)`. Adding `D_P` and `D_Q` and re-extracting gives

```
(P,u) + (Q,v) = (P+Q, u*v*h(P,Q)),
```

with `h` of constant term 1. For `P,Q,P+Q != O`,

```
h = (W - s t W - c t^3) / (W - x_R t^2),    W = x t^2 = y t^3,
```

where `y = s x + c` is the line through `P,Q`, `R = P+Q`, and
`W^2 - W = t^4`. For `P+Q = O` the multiplier is `h = W - x_P t^2`. Series are
truncated modulo `t^m`. The identity is `(O, 1)`.

**Canonical representative.** For `x = (P,u)` with
`u = 1 + u_1 t + ... + u_{m-1} t^{m-1}`, fix

```
U_u = sum_{k=0}^{m-1} u_k (x/y)^k,      D(x) = P + Z - T1 - T2 + div(U_u).
```

`D(x)` is a degree-0 divisor supported away from `O` and represents the class
`x`. The lift `U_u` is a deterministic rule chosen for this run; it is not read
from the unavailable source. A different lift of the same class, differing by a
function `1 + t^m g`, is a different representative and can have different
support.

**Zero divisor.** Write `U_u = N / y^{m-1}` with `N = A(x) + y B(x)`. A zero
with `y != 0` satisfies

```
R(x) = A(x)^2 - (x^3 - x) B(x)^2 = 0.
```

Each distinct irreducible factor `g` of `R` contributes a closed point of degree
`deg g` exactly when `x^3 - x` is a nonzero square modulo `g`; the sign of `y`
is then fixed by `N = 0`. The 2-torsion factors are rational and are already in
the fixed part `P + Z - T1 - T2`.

## Group structure (exhaustive)

The program enumerates every element and checks closure, identity, inverses,
commutativity on a deterministic sample, and associativity on 150 deterministic
random triples per `(m, model)`. Orders and torsion counts:

| m | normalized order | J[2], J[3], J[4] | extended order | J[2], J[3], J[4] |
|---:|---:|---|---:|---|
| 1 | 8 | 4, 1, 8 | 32 | 8, 1, 32 |
| 2 | 40 | 4, 1, 8 | 160 | 8, 1, 32 |
| 3 | 200 | 4, 1, 8 | 800 | 8, 1, 32 |
| 4 | 1,000 | 4, 1, 8 | 4,000 | 8, 1, 32 |

Reference: `E[2], E[3], E[4] = 4, 1, 8` and `mu_2, mu_3, mu_4 = 2, 1, 4`.
The normalized counts equal `E[r]` for every `m`; the extended counts equal
`#E[r] * #mu_r(F_5)`. This is the exact-split form of the argument in the
assessment: the normalized kernel is a `p`-group, so `[r]` is a bijection on it
and the `r`-torsion lift of `P` is unique. In the extended model the constant
`k^*` factor contributes its own `r`-torsion `mu_r(F_5)`, so
`J_m[r] ~= E[r] x mu_r(F_5)` rather than `E[r]`. [pcc:unverified]

## Section representatives

The unique `r`-torsion lift of each `P in E(F_5)[r]` was found by exhaustive
search over the kernel coset, then its canonical representative was factored.
The table gives the number of lifts whose representative attains each
closed-point degree (`0` means the zero divisor, i.e. `P = O`, `u = 1`).
The `r = 3` row contributes only the identity lift, so there are three
degree-0 entries per `m`.

| m | degree 0 | degree 1 | degree 2 | degree 4 | degree 10 |
|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 10 | 0 | 0 | 0 |
| 3 | 3 | 6 | 4 | 0 | 0 |
| 4 | 3 | 6 | 4 | 0 | 0 |
| 5 | 3 | 0 | 6 | 4 | 0 |
| 6 | 3 | 6 | 0 | 0 | 4 |

The four degree-2 cases at `m = 3, 4` are the 2-torsion lifts of `(1,0)` and
`(4,0)`. At `m = 5` the four order-4 lifts reach degree 4, and at `m = 6`
they reach degree 10 (`u = [1,4,4,0,0,4]` and its conjugates). The low-degree
behaviour is therefore **not uniform in `m`**: `degree <= 2` holds only for
`m <= 4`. [pcc:unverified]

## Full kernel census under the same rule

The rule `u -> U_u` can also be applied to every kernel element, not only the
`r`-torsion lifts. This shows what the rule itself does on the toy curve.

| m | units | max-degree histogram | 1-smooth | 2-smooth | 3-smooth | 4-smooth |
|---:|---:|---|---:|---:|---:|---:|
| 2 | 5 | 0:1, 1:4 | 5/5 | 5/5 | 5/5 | 5/5 |
| 3 | 25 | 0:1, 1:14, 2:6, 4:4 | 15/25 | 21/25 | 21/25 | 25/25 |
| 4 | 125 | 0:1, 1:34, 2:30, 3:16, 4:20, 6:24 | 35/125 | 65/125 | 81/125 | 101/125 |

At `m = 4` the rule reaches closed-point degree 6; at least one quarter of the
kernel elements have a representative that is not 4-smooth. This is a property
of the chosen representative rule, not a distribution of generalized-Jacobian
classes under any source sampling law. [pcc:unverified]

## Checks

- Group orders match `8 * 5^(m-1)` (normalized) and `32 * 5^(m-1)` (extended)
  for `m = 1..4`.
- `r`-torsion counts match `E[r]` and `E[r] x mu_r` exactly (table above).
- Associativity, commutativity, identity and inverse checks passed for all
  `(m, model)`; every element passed the unit-domain check.
- Independent degree identity: for all 155 enumerated units,
  `deg(div_0(U_u)) = 2 * deg(P_u)`, where `P_u(t) = sum u_k t^k`. This ties the
  factor-degree computation to the degree-2 map `t : E -> P^1`.
- Two runs produced byte-identical `results.json`.

## Reproduction

```
python3 gj_section.py results.json
python3 gj_section.py --check results.json
cmp results.json <second run>
```

No third-party packages. Script SHA-256
`ae7263dc7fc520affe7d6bfdc6790abd433bfdfb75c93c4e6013337c1c9bb649`;
`results.json` SHA-256
`2317bbc2fea5ab57379c9bbc44ca26f462b611486bca668df4e9bb2c25ee6d3`.

## Limits

- One toy curve and one deterministic representative rule. The source's precise
  section and sampling law were not available, so this is not that construction.
- "Smooth" here means that every closed point in the support of the chosen
  divisor representative has degree at most `B`. It is not existential
  smoothness of the class, not a density over a class distribution, and not a
  Dickman or `1/d!` statement.
- The elliptic group law, the generalized-Jacobian group law and the polynomial
  factorization are small custom implementations. They are checked by the group
  axioms, the exact order/torsion counts and the degree identity, not by a
  formal-verification library.
- No timing, relation-generation or scalar-recovery claim is made.

## Decision

The group-theoretic section is explicitly instantiable. On this curve the
normalized model satisfies `J_m[r] ~= E[r]`; the standard `k^*`-extended model
does not, and carries an extra `mu_r(F_5)`. Any statement of the lead that uses
`J_m[r] ~= E[r]` must specify the normalized quotient or a chosen splitting.

The canonical representatives of the `r`-torsion sections have degree at most 2
only for `m <= 4`; at `m = 5` they reach degree 4 and at `m = 6` degree 10. The
same rule applied to the whole kernel already reaches degree 6 at `m = 4`.
That is not evidence for a `1/d!` or Dickman density for the source's
construction, and it also shows that the finite torsion piece is not uniformly
low-degree.

The density question is answered for the explicit rule in
[DENSITY.md](DENSITY.md): the 1-smooth density is exactly
`C(|G|+d,d)/q^d`, asymptotic to `(1/2)^d/d!`, not `1/d!`, and it is not a
class invariant. The remaining source-side input is the missing sampling rule;
without it no representative-independent density exists.

The separate mechanism question is settled in [PREFLIGHT.md](PREFLIGHT.md):
for any atom base, exhaustive kernel dithering has exactly the same projected
success set as the pushed-forward control, so the fiber cannot add a projected
relation. [pcc:unverified]
