# `ic hec`: hyperelliptic and plane-quartic index calculus from the command line

Owner goal, 2026-12-01: *improve hyperelliptic-curve and plane-quartic index
calculus support for genus 2–32, with full support in the CLI*. `ca-ic hec`
(also `crax ic hec`) runs index calculus on Jacobians of hyperelliptic curves
of genus 1–64 (2–32 is the tested range), on the plane quartics with a
one-point model (Picard `y³ = f₄(x)` and `y⁴ = f₃(x)`, genus 3), and on the
other one-point superelliptic models of the ideal engine. Every run plants a
known-answer instance `D₂ = k·D₁` in a subgroup of prime order `N < 2^63`, or
takes a supplied one, and verifies the logarithm by a scalar multiplication.
Engine: [`suite/src/highgenus/pipeline.rs`](../../src/highgenus/pipeline.rs);
arguments and output: [`suite/src/cli/tools/ic/hec.rs`](../../src/cli/tools/ic/hec.rs).

Everything here is `[pcc:unverified]`: functional verification and counted
costs on toy parameters (odd `p < 2^32`), no speed claim.

## Commands

```sh
ca-ic hec models                                  # models, genera, sources
ca-ic hec inspect --genus 32                      # line shape, order route, bound plan
ca-ic hec instance --model picard                 # plant and print D1, D2, N, k
ca-ic hec run --genus 8 --rho                     # index calculus + the matched rho
ca-ic hec run --model picard --rho                # plane quartic, line relations
ca-ic hec run --model quartic-y4
ca-ic hec run --genus 32                          # random curve over F_3, lattice order
ca-ic hec run --genus 3 --n-bits 30,48 --bound 1 --fb-limit 400 --large-primes 2
ca-ic hec run --p 1009 --f 1,1,2,3,0,1            # custom curve, order counted
ca-ic hec run --p 1009 --f 1,1,2,3,0,1 --d1 490,581,1:904,736 --d2 705,949,1:905,943
ca-ic hec rho --genus 4                           # rho alone on the same instance
ca-ic hec sweep --models hyperelliptic --genera 2..32
ca-ic hec sweep --models picard,quartic-y4,trigonal --genera 3..12 --rho
```

`--json` prints the report, `--out FILE` writes it (never overwriting), as for
every `ic` subcommand; the report carries the binary hash and source commit.
A run that does not verify exits 1; a usage error exits 2.

## Models

| model | curve | genera | instance sources | relations (auto) |
|:--|:--|:--|:--|:--|
| `hyperelliptic` | `y² = f(x)`, `deg f = 2g+1` | 1–64 | jacobi, random, custom | walk (lines leave `g` points, as a reduced divisor) |
| `picard` | `y³ = f(x)`, `deg f = 4`: smooth plane quartic | 3 | jacobi, random, custom | lines through 2 places leave **2 = g − 1** (walk over very small fields) |
| `quartic-y4` | `y⁴ = f(x)`, `deg f = 3`: smooth plane quartic | 3 | jacobi, random, custom | lines leave 2 |
| `superelliptic` | `y^m = f(x)`, `deg f = n`, `gcd(m, n) = 1`, `g = (m−1)(n−1)/2` | from `--m/--deg-f` or `--genus` | jacobi, random, custom | lines when `max(mℓ, n) − ℓ − 1 < g` and the family is large enough |
| `trigonal` | `y³ = f₁ f₂²`, every genus | 1–64 | random | as above |
| `three-point` | `y^(2g+1) = x(1−x)^b` | where `m = 2g+1` admits `b` (prime `m ≥ 7`; not 2, 4); slow beyond 5 | jacobi | walk |

`superelliptic --genus g` takes the smallest `m ≥ 3` with a coprime
`(m − 1)(n − 1) = 2g`; for some genera that is large (`g = 8`: `y¹⁷ = x² + a`,
`g = 11`: `y²³ = x² + a`), and the ideal engine's cost grows like `m³` per
operation, so such runs take minutes. Give `--m 3 --deg-f n` (when
`gcd(3, n) = 1`) or use `trigonal`, which has `m = 3` at every genus.

Plane quartics without a one-point Kummer model are not covered yet; see
"Not yet covered" below.

## Instance sources and where the group order comes from

| source | curve | order (`report.group.order_source`) |
|:--|:--|:--|
| `jacobi` (default for `g ≤ 8`) | `y^m = x^n + a`, `p ≡ 1 mod mn` (Jacobi-sum family) | exact `#Jac` from Jacobi sums |
| `random` (default for `g ≥ 9`, trigonal) | random curve over a small `p` (`p^g ≥ 2^(lo+4)`) | exact `#Jac = L(1)` from point counts over `F_{p^d}`, `d ≤ g` ([`zeta.rs`](../../src/highgenus/zeta.rs)) when the count is estimated under `3·10^8` field multiplications; otherwise the gcd of three maximal minors of the relation lattice, **checked to kill every factor-base place**: a certified multiple of the exponent of `⟨FB⟩`, not `#Jac` ([audit](ORDER_CERTIFICATION_AUDIT.md)); `D₁` is then drawn inside `⟨FB⟩` |
| `custom` (`--p --f`) | the given monic squarefree `f` (constant term first) | `--order` (checked by `h·R = 0`), else as for `random` |

The Jacobi-sum family forces `p ≡ 1 (mod 2(2g+1))` on hyperelliptic curves,
so its `p` grows with the genus and Enge–Gaudry with places of bounded
degree stops being practical beyond genus 8 or so; the default then switches
to random curves over `F_3`, `F_5`, `F_7`. Random curves are redrawn
(seed + 1, + 2, …; `curve_draws` in the report) until the largest usable
prime factor has at least `lo` bits (`--n-bits lo,hi`); the last of six draws
accepts any subgroup of at least 8 bits.

A supplied target (`--d1 u:v --d2 u:v`, Mumford coefficients constant first,
hyperelliptic only) needs a known order; the order of `D₁` is computed from
it and must be prime. `planted_k` is then `null` and only the scalar
multiplication verifies the answer.

## Relations

- **Vertical**, free: `div(π(x))`; for a hyperelliptic place `[P̄] = −[P]`.
- **Lines** ([`lines.rs`](../../src/highgenus/lines.rs)): `y − L(x)` with `L`
  interpolating factor-base places of total degree `ℓ + 1` (CRT for places of
  degree `> 1`); its norm is `L^m − F`, and the residual of degree
  `r(ℓ) = max(mℓ, n) − ℓ − 1` must split over the base. On plane quartics a
  line through two points leaves two (Diem): split probability about `1/2`
  against about `1/6` for a reduced divisor of degree 3. Homogeneous rows; a
  few walk relations (`--anchors`) tie in `D₁` and `D₂`. When the family of
  lines is used up (a streak of duplicate smooth lines), the walk fills the
  rest.
- **Walk**: the Enge–Gaudry `r`-adding walk of [`ic.rs`](../../src/highgenus/ic.rs);
  a walk is restarted after `≈ sqrt(p^g)/16` steps, so it cannot circle a rho
  cycle longer than the 64-step window on a small Jacobian.
- **Large primes** (`--fb-limit N --large-primes 1|2`): places of degree `≤ B`
  left out of a reduced base become extra columns of the sparse system;
  singleton filtering removes unmatched partial relations and the
  elimination combines the rest — the single and double large-prime
  variations without a cycle search. `inspect` suggests a Gaudry–Thomé–
  Thériault–Diem base of about `p^(1−1/g)` places for `g ≤ 4`.

Every run replays a sample of its relations in the group (`--replay`).

## Factor-base bound

Unless `--bound` is given, `B` minimizes `predicted trials + places²/256` (a
proxy for the sparse solve) among the bounds whose estimated base fits the
cap (`--fb-cap`, or `--lattice-fb-cap` when the order must come from the
lattice). With `--relations auto`, lines are used at that bound only when
their residual is below `g`, their family is large enough — about
`p^(ℓ+1)` functions times the probability that the whole zero divisor of
degree `max(mℓ, n)` splits, at least twice the relations needed — and they
need fewer trials than the walk (a Picard curve over `F_37` has about 57 lines
through four rational points, so it takes the walk; over `F_313` lines). The
predicted smoothness counts divisors, not polynomials: a monic irreducible of degree `k`
carries `g_k = gcd(m, p^k − 1)` places with probability `1/g_k`, so

- walk (canonical representative of a random class, no full fibre `div(π)`):
  `∏_k [(1 − [g_k = m] t^{mk}) / (1 − t^k)^{g_k}]^{P_k/g_k}`,
- line residual (at most one place above each `π`):
  `∏_k (1 + g_k t^k/(1 − t^k))^{P_k/g_k}`,

and the probability is the coefficient of `t^d` over degrees `≤ B` divided by
the one over all degrees. `P_k ≈` (monic irreducibles of degree `k`) for the
plan; the report re-evaluates it on the counted places
(`*_predicted_from_places`). If the counted base is smaller than `2(g + 2)`
places, `B` is raised (the curve `y² = x¹¹ + a` over `F_23` has two rational
places).

## Report (`ic.hec.run/v1`)

`shape` (model, genus, `p`, `m`, `deg f`, curve, line degree and residual),
`group` (order, source, `N`), `instance` (`D₁`, `D₂`, planted `k`), `plan`
(relation source, bound, candidates), `factor_base` (size, by degree),
`relations` (vertical, homogeneous, anchored, line and walk counters,
measured and predicted smooth rates, replay), `large_primes`,
`linear_algebra` (rows, columns, sparse eliminations, dense core),
`index_calculus` (recovered `k`, verified, matches planted, group operations,
trials), `rho` (when asked), `notes`, `curve_draws`, `status`.

## Local development checks

Functional matrix on a 4-core cloud container, `ca-ic hec sweep`, default
options, seed 1, 2026-12-01, source commit `c723779b8` (clean), binary
BLAKE3 `7962114f942e451c…`. Not benchmark records: no isolation, single
runs, timings for orientation only. `[pcc:unverified]`. Reports and logs of
this run and of every earlier attempt (failures included):
[`evidence/ic-hec-20261201/`](evidence/ic-hec-20261201/).

| sweep | cells verified | s |
|:--|--:|--:|
| hyperelliptic, genus 2–32 | 31 / 31 | 104.0 |
| Picard and `y⁴ = f₃` (genus 3), with rho | 2 / 2 | 1.9 |
| superelliptic, genus 3–7, 9, 10, 12 | 8 / 8 | 94.4 |
| trigonal, genus 3–12 | 10 / 10 | 87.8 |
| three-point, genus 5 | 1 / 1 | 128.8 |

Hyperelliptic rows (sample; `trials` counts relation trials, the lattice
order phase included):

| g | p | source | B | places | relation trials | N bits | s |
|--:|--:|:--|--:|--:|--:|--:|--:|
| 2 | 641 | jacobi | 1 | 600 | 682 | 19 | 0.16 |
| 3 | 281 | jacobi | 1 | 294 | 879 | 17 | 0.20 |
| 4 | 127 | jacobi | 1 | 110 | 2,610 | 19 | 0.14 |
| 5 | 23 | jacobi | 2 | 200 | 4,893 | 18 | 0.09 |
| 8 | 103 | jacobi | 2 | 5,508 | 218,496 | 34 | 4.70 |
| 9 | 5 | random | 4 | 223 | 740 | 17 | 0.22 |
| 12 | 5 | random | 4 | 192 | 3,257 | 26 | 0.22 |
| 16 | 3 | random | 6 | 170 | 974 | 18 | 0.44 |
| 20 | 3 | random | 6 | 186 | 6,419 | 21 | 1.36 |
| 24 | 3 | random | 7 | 469 | 13,817 | 16 | 2.55 |
| 28 | 3 | random | 7 | 499 | 89,502 | 25 | 7.90 |
| 32 | 3 | random | 7 | 535 | 406,107 | 42 | 27.73 |

On the genus-32 instance (a separate `run --genus 32 --rho`, earlier binary), rho
on the same 42-bit subgroup took 3.57 million walk group operations and
279 s; index calculus about 27 s (single run).

Plane quartics (`--models picard,quartic-y4 --genera 3 --rho`): both verified
with line relations at `p = 313`, `N` 17 bits, 324 places, 490 and 568 line
trials; measured line split rates 0.51 and 0.52, against a predicted 0.17
for walk divisors of degree 3 (the few anchor walks measured 0.25 and 0.15
over 24 and 41 trials).

Large primes (`run --genus 3 --n-bits 30,48 --bound 1 --fb-limit 400`, `p = 2143`,
400 of 2,228 places): 218,734 walk trials without large primes, 61,710 with
one, 18,680 with two (2.96 s, 0.87 s, 0.51 s).

## Limits

- Odd `p < 2^32` not dividing `m`; `N < 2^63` prime for index calculus (no
  Pohlig–Hellman step); dense-core linear algebra after structured
  elimination.
- The relation-lattice order is a certified multiple of the exponent of
  `⟨FB⟩`, not `#Jac`; `--lattice-fb-cap` (600) bounds the minors.
- Exact point counting is capped at an estimated `3·10^8` field multiplications
  (`Σ_{d ≤ g} p^d d² (deg f + d log₂ p)`), about a second on four cores.

## Not yet covered: general smooth plane quartics

Picard curves and `y⁴ = f₃` are the plane quartics with a one-point Kummer
model, which the ideal engine ([`kummer.rs`](../../src/highgenus/kummer.rs))
handles. A general smooth quartic `F(x, y) = 0` needs divisor-class
arithmetic the lab does not have yet:

1. **With a rational hyperflex** the tangent there can be sent to infinity,
   giving the one-point C₃,₄ model `y³ + a₁(x)y² + a₂(x)y + a₃(x) = 0`
   (`deg a_i ≤ i+1`, `deg a₃ = 4`). Its smooth affine part is monogenic,
   `O = F_p[x, y]/(F)`, with different `(F_y)`, so the ideal engine
   generalizes: a full multiplication table for `{1, y, y²}` (pole orders
   0, 4, 8), the trace dual against `F_y` instead of the diagonal Kummer
   different, the same weighted-Popov reduction. The line relations and the
   pipeline apply unchanged (`LineModel` would give the norm of `y − L(x)`
   as the resultant with `F`).
2. **Without one**, the divisor at infinity is not a single rational point:
   `Cl(O)` is then a quotient of `Pic⁰` (or `Pic⁰` has index 4 in it when
   infinity is one place of degree 4), so reduction must be redone, or
   genus-3 addition formulas (Flon–Oyono–Ritzenthaler) implemented.

Diem's `Õ(q)` double-large-prime bound for non-hyperelliptic genus 3 holds
for all smooth plane quartics; on the covered families it is the line
relations plus `--large-primes 2` above.
