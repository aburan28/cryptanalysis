# `ic hec`: hyperelliptic and plane-quartic index calculus from the command line

Owner goal, 2026-12-01: *improve hyperelliptic-curve and plane-quartic index
calculus support for genus 2–32, with full support in the CLI*. `ca-ic hec`
(also `crax ic hec`) runs index calculus on Jacobians of hyperelliptic curves
of genus 1–64 (2–32 is the tested range), on smooth plane quartics (genus 3:
Picard `y³ = f₄(x)`, `y⁴ = f₃(x)`, the `c34` model of a quartic with a
rational hyperflex, and **any** smooth quartic `F(X, Y, Z) = 0` through the
`plane-quartic` model), and on the other one-point superelliptic models of
the ideal engine. Every run plants a
known-answer instance `D₂ = k·D₁` in a subgroup of prime order
`5 ≤ N < 2^256`, or takes a supplied one, and verifies the logarithm by a scalar multiplication.
Engine: [`suite/src/highgenus/pipeline.rs`](../../src/highgenus/pipeline.rs);
arguments and output: [`suite/src/cli/tools/ic/hec.rs`](../../src/cli/tools/ic/hec.rs).

Everything here is `[pcc:unverified]`: functional verification and counted
costs on toy and synthetic parameters (fields `F_q`, `q < 2^256`: odd
primes, binary fields `F_{2^k}` and odd extensions `F_{p^k}`), no speed
claim.

## Commands

```sh
ca-ic hec models                                  # models, genera, sources
ca-ic hec inspect --genus 32                      # line shape, order route, bound plan
ca-ic hec instance --model picard                 # plant and print D1, D2, N, k
ca-ic hec run --genus 8 --rho                     # index calculus + the matched rho
ca-ic hec run --model picard --rho                # plane quartic, line relations
ca-ic hec run --model quartic-y4
ca-ic hec run --model plane-quartic --rho         # any smooth quartic F(X,Y,Z) = 0
ca-ic hec run --model plane-quartic --field 23 --quartic 0,1,0,0,0,0,0,0,0,1,0,1,0,0,0 --subgroup full  # Klein quartic
ca-ic hec instance --model plane-quartic --field 31 --n-bits 8,20   # prints --base-point, --d1, --d2
ca-ic hec rho --model plane-quartic --source subfield --field 5^29 --n-bits 16,24
ca-ic hec rho --model plane-quartic --source supersingular --p-bits 256 --n-bits 16,20
ca-ic hec run --genus 32                          # random curve over F_3, lattice order
ca-ic hec run --genus 3 --n-bits 30,48 --bound 1 --fb-limit 400 --large-primes 2
ca-ic hec run --p 1009 --f 1,1,2,3,0,1            # custom curve, order counted
ca-ic hec run --p 1009 --f 1,1,2,3,0,1 --d1 490,581,1:904,736 --d2 705,949,1:905,943
ca-ic hec run --p 211 --f 1,1,2,3,0,1 --order-from lattice --d1 35,201,1:19,156 --d2 134,35,1:11,12
ca-ic hec rho --genus 4                           # rho alone on the same instance
ca-ic hec run --genus 6 --n-bits 64,160           # index calculus modulo a 65-bit N
ca-ic hec rho --source supersingular --genus 5 --p-bits 256 --n-bits 20,22
ca-ic hec inspect --source supersingular --model picard --p-bits 256 --n-bits 200,240
ca-ic hec run --rho --source random --genus 2 --field 2^7   # y^2 + h y = f over F_2^7
ca-ic hec run --rho --field 2^7 --f 1,0,0,1,0,1 --h 0,1,1  # custom curve, characteristic 2
ca-ic hec rho --source subfield --genus 2 --field 2^127 --n-bits 20,32
ca-ic hec run --genus 3 --n-bits 30,40 --subgroup full --rho  # composite order: Pohlig-Hellman
ca-ic hec run --model picard --field 103 --order-from lattice --subgroup full  # full order after the lattice
ca-ic hec sweep --models hyperelliptic --genera 2..32
ca-ic hec sweep --models picard,quartic-y4,trigonal --genera 3..12 --rho
ca-ic hec sweep --genera 12,16 --p 5 --subgroup full --rho   # Pohlig-Hellman rows, priced on the §5a band
ca-ic hec verify --genus 3 --d1 157,44,201,1:236,29,23 --d2 214,94,190,1:258,127,83 --k 68650
```

`--json` prints the report, `--out FILE` writes it (never overwriting), as for
every `ic` subcommand; the report carries the binary hash and source commit.
A run that does not verify exits 1, and so does a run refused for its
predicted cost (the message starts `refused:`); a usage error exits 2.

`verify` checks a logarithm without solving: with the curve arguments and
`--d1/--d2` (and `--base-point` on a plane quartic) of the problem, it
reports whether `[k]D₁ = D₂` for `--k` (decimal or `0x` hex), with `N` and
`k mod N` when the order of `D₁` is known before relations (`n: null` on a
relation-lattice curve, where the check is the equation alone). It exits 0
when the equation holds and 1 when it does not (status `failed`, with
`[k]D₁` printed as `k_d1`). It is the check a runner applies to another
solver's answer; its report is `ic.hec.verify/v1`.

A sweep runs every (model, genus) cell. A cell is skipped, with the reason
in its row and not counted as failed, when:

- the model does not take it (`usage:` or `unsupported:`);
- it is refused for its predicted cost;
- the Jacobian has no prime subgroup of 8 bits in any curve draw (no
  instance exists).

`--p` and `--field` apply as in `run`: random cells use the field, and
cells that stay Jacobi-sum choose their own prime. `--subgroup`,
`--order-from` and `--min-p` apply to every cell as in `run` (item 30).
`--m` sets the exponent of the superelliptic cells, whose `deg f` then
follows from the genus; a genus with no such shape is skipped. Other models
fix their own shape, and `run` refuses `--m` and `--deg-f` on them.

Each row has the field, the source, the order source and bits, and the
group operations of both methods. From `field_ops` it has `c_j_add_mul`,
`ic_in_additions` and (with `--rho`) `rho_in_additions`. It also has:

- `solver`: `direct` or `pohlig-hellman`. A Pohlig–Hellman row has
  `ph_ic_digits`, `ph_ic_sub_runs` and `ph_largest_q_bits`. Its
  `factor_base` and `reused_relations` are those of the sub-run with the
  largest prime.
- `order_phase_seconds`, `order_phase_group_ops` and `order_phase_mulmods`
  on a relation-lattice curve.
- `ic_native_mulmods`: the index calculus's linear algebra
  (`ic_linear_algebra_mulmods`) plus its order phase
  (`ic_order_phase_mulmods`).
- With `--rho`, `ic_over_rho_at_0_01_1_gae` and `band_order`: the index
  calculus in additions plus its native multiplications at 0, 0.1 and 1
  GAE each, over rho in additions. The row is ranked (`IC above rho`, `IC
  below rho`) only where the order holds across the band (AGENTS.md §5a).
  The sweep's `band` counts the rows of each kind. The order phase is
  charged to the index calculus only: rho is given its `N`.
- `seconds_total`, `lattice_fallbacks` (see "Factor-base bound") and `m`.
- `seconds_prepare`: the reported draw's preparation (the curve, its order
  by counting or BSGS, the instance), which `seconds_total` leaves out.
- `discarded_draws` and `seconds_with_draws` on a random curve: the draws
  refused before the reported one, and the wall time with them
  (`seconds_total` is the reported draw's run alone; `seconds` is the
  cell's wall time).

## Models

| model | curve | genera | instance sources | relations (auto) |
|:--|:--|:--|:--|:--|
| `hyperelliptic` | `y² + h(x)y = f(x)`, `deg f = 2g+1`, `deg h ≤ g` (`h = 0` in odd characteristic unless given, `h ≠ 0` in characteristic 2) | 1–64 | jacobi, random, custom | walk (lines leave `g` points, as a reduced divisor) |
| `picard` | `y³ = f(x)`, `deg f = 4`: smooth plane quartic | 3 | jacobi, random, custom | lines through 2 places leave **2 = g − 1** (walk over very small fields) |
| `quartic-y4` | `y⁴ = f(x)`, `deg f = 3`: smooth plane quartic | 3 | jacobi, random, custom | lines leave 2 |
| `plane-quartic` (`quartic`, `general-quartic`) | any smooth `F(X, Y, Z) = 0` (15 coefficients, `--quartic`), any characteristic | 3 | random, custom, subfield, supersingular | lines leave 2, plus one column for the hyperplane class |
| `c34` (`hyperflex`) | `y³ + a₁y² + a₂y + a₃ = 0`: a smooth quartic with a rational hyperflex | 3 | random, custom, subfield, supersingular | lines leave 2 |
| `superelliptic` | `y^m = f(x)`, `deg f = n`, `gcd(m, n) = 1`, `g = (m−1)(n−1)/2` | from `--m/--deg-f` or `--genus` | jacobi, random, custom | lines when `max(mℓ, n) − ℓ − 1 < g` and the family is large enough |
| `trigonal` | `y³ = f₁ f₂²`, every genus | 1–64 | random | as above |
| `three-point` | `y^(2g+1) = x(1−x)^b` | where `m = 2g+1` admits `b` (prime `m ≥ 7`; not 2, 4); slow beyond 5. Genus 3 is the Klein quartic `y⁷ = x(1−x)²`, whose Jacobian is isogenous to `E³`: `N` divides `#E ≈ p`, so `p` is searched from `2^(lo+5)` and index calculus is refused at all but the smallest sizes; rho runs | jacobi | walk |

`superelliptic --genus g` takes the smallest `m ≥ 3` with a coprime
`(m − 1)(n − 1) = 2g`. At genus 2, 5, 8, 11, 17, 23 and 29 the only one is
`n = 2`, `y^(2g+1) = x² + bx + c`, and that curve is hyperelliptic with the
roles of `x` and `y` exchanged: `X² = Y^(2g+1) − c′` with `X = x + b/2`,
`Y = y`, `c′ = c − b²/4`. In odd characteristic it runs on the hyperelliptic
engine (every source: jacobi, random, custom); the report keeps `m = 2g + 1`
and `deg_f = 2`, `shape.engine` says so, the curve description gives the
hyperelliptic model, and targets (`instance`, `--d1/--d2`, `verify`) are
Mumford pairs `(u(Y), v(Y))` on it. The ideal engine's cost grows like `m³`
per operation: at genus 8 it took about 74 ms per addition (`c_J` about 11.6
million products) and index calculus was refused with its predicted time
(7.6 days; a forced run did not finish in 15 minutes), and at genus 11
(`m = 23`) 0.19 s per addition. On the hyperelliptic engine, on the same
curves and subgroups (default options, seed 1, single runs,
`[pcc:unverified]`;
[`route.md`](evidence/ic-hec-matrix-20261203/route.md)): genus 2 over
`F_641` 3.97 s to 0.34 s, genus 5 over `F_23` 60.1 s to 0.20 s, genus 8
over `F_239` refused at 8.3 days to solved in 692 s, and genus 11, 17, 23
and 29 over `F_5` and `F_3` solved in 1.3–7.5 s. In characteristic 2 the `n = 2`
shape stays on the ideal engine. For other shapes give `--m 3 --deg-f n`
(when `gcd(3, n) = 1`) or use `trigonal`, which has `m = 3` at every genus.

Plane quartics without a one-point model (no rational hyperflex) run through
`plane-quartic`; see "General smooth plane quartics" below.

## Instance sources and where the group order comes from

| source | curve | order (`report.group.order_source`) |
|:--|:--|:--|
| `jacobi` (default for `g ≤ 8` when no field is given) | `y^m = x^n + a`, `p ≡ 1 mod mn` (Jacobi-sum family); chooses its own prime, so `--p`/`--field` with `--source jacobi` is a usage error, and without `--source` they select `random` | exact `#Jac` from Jacobi sums |
| `random` (default for `g ≥ 9`, trigonal) | random curve over a small `p` (`p^g ≥ 2^(lo+4)`) | exact `#Jac = L(1)` from point counts over `F_{p^d}`, `d ≤ g` ([`zeta.rs`](../../src/highgenus/zeta.rs)) when the count is estimated under `3·10^8` field multiplications; else exact `#Jac` by baby-step giant-step in the Hasse–Weil interval narrowed by the counts over `F_{p^d}`, `d < g`, that fit the cap, when the search is predicted under `2^21` group operations (below); otherwise the gcd of three maximal minors of the relation lattice, **checked to kill every factor-base place**: a certified multiple of the exponent of `⟨FB⟩`, not `#Jac` ([audit](ORDER_CERTIFICATION_AUDIT.md)); `D₁` is then drawn inside `⟨FB⟩` |
| `custom` (`--p --f`) | the given monic squarefree `f` (constant term first) | `--order` (checked by `h·R = 0`), else as for `random` |
| `subfield` (`--field p^n`, `n ≥ 2`, `p < 2^16`) | a random curve over `F_p` (hyperelliptic, Picard, `y⁴ = f₃`, `c34` or `plane-quartic`; the last needs `4 ∤ n`), taken over `F_{p^n}` | exact: the L-polynomial over `F_p` by point counting, lifted to `F_{p^n}` (`α_i ↦ α_i^n`, [`zeta.rs`](../../src/highgenus/zeta.rs) `lift_l_poly`) |
| `supersingular` (`--p-bits`, or `--p`; prime fields only) | `y² = x^(2g+1) + a` with `2g + 1` prime and `p` a primitive root mod `2g + 1`; `y³ = x⁴ + a` and `y⁴ = x³ + a` with `p ≡ 11 (mod 12)`; the first of these is also `c34` (`y³ + x⁴ + a = 0`, the same curve under `y ↦ −y`) and `plane-quartic` (`Y³Z = X⁴ + aZ⁴`) | closed form `#Jac = p^g + 1`, resp. `(p + 1)³` ([`supersingular.rs`](../../src/highgenus/supersingular.rs)), checked by `h·R = 0` on four random classes |

**The Jacobi-sum search.** It tries 64 primes `p ≡ 1 (mod mn)` from
`--min-p` (default `2^((lo + 2)/g)`, with `lo` the bottom of `--n-bits`)
for a prime subgroup in range. The Jacobian of `y^m = x^n + a` is isogenous
to a product whose largest factor has dimension `φ(m)φ(n)/2`:

- `y³ = x⁴ + a` and `y⁴ = x³ + a`: 2 of 3, with an elliptic quotient
  (`u = x²`, resp. `v = y²`);
- `y² = x⁹ + a`: 3 of 4.

Their prime factors grow like `p` to that dimension, so a start sized by the
genus can stay below the range: Picard curves at `--n-bits 24,32` found
nothing. When the first 64 primes fail and that dimension is below the
genus, the search tries 64 more from `2^((lo + 2)/dim)` (item 30). Instances
the first 64 primes find are unchanged.

**Baby-step giant-step orders** ([`order_bsgs.rs`](../../src/highgenus/order_bsgs.rs)).
When full counting is over the cap, the run counts over `F_{q^d}` for the
largest `j < g` whose cumulative estimate still fits, which fixes
`a_1, …, a_j` of `L(T)`. The other coefficients are bounded by
`|a_i| ≤ C(2g, i) q^{i/2}` (and `a_{2g−i} = q^{g−i} a_i`), so
`#Jac = L(1)` lies in an interval inside the Hasse–Weil bound
`[(√q − 1)^{2g}, (√q + 1)^{2g}]`. For random classes the run finds by BSGS
the smallest `m ≡ 0 (mod L)` in the interval with `m·D = 0` (`L` the lcm of the
orders found so far), takes the exact order of `D` from the factored `m`, and
stops as soon as one multiple of `L` remains in the interval: that multiple
is `#Jac`. Each class costs about `2·√(width / L)` group operations; the run
predicts the width before counting and skips BSGS above `2^21` operations
(and for `q ≥ 2^64`). With a non-cyclic `Jac` of small exponent the lcm may
stay below the width, and the run then falls back to the lattice with a note
in the curve description (the counts used, the width, the group operations
and the seconds spent).

A unique order needs a class order above half the width, and every class
order divides `#Jac`, which is near `q^g`. So `--order-from auto` also skips
BSGS, before counting, when the predicted width is above `2·q^g`; the note
says `BSGS skipped` and the order comes from the lattice. That is the usual
case at small `q` and large `g`: over `F_3` at genus 13 the width is about
`10^5·q^g`, and the search spent 3 to 7 s per curve before it ended
ambiguous (28 s over the seven draws of one random run; 1.1 s with the gate).
`--order-from bsgs` still runs the search.

Both sources also skip BSGS above `2^31` predicted field products: the
predicted group operations times `c_J` (products per addition, measured on
64 additions of the curve before the search; see "Field operations"). A
group operation costs about 100 products on a genus-2 hyperelliptic curve
and about 47 000 on a genus-5 trigonal one, so the cap of `2^21` operations
alone let a trigonal search over `F_211` run 68 s and one over `F_409` more
than 300 s before ending ambiguous. `2^31` products is about 20 s at 10 ns
a product and keeps every order of the reach table above (the plane
quartic over `F_30011`, `1.5·10^9` products, is the largest). The
superelliptic `y³ = f₅` curve over `F_1009` now takes its order from the
lattice (`4.0·10^9` products predicted): 20.9 s for the run against 29.4 s
with BSGS, both verified with a 24-bit subgroup.

The gate's threshold was checked by running `inspect` with
`--order-from bsgs` and with `auto` on 584 random curves of all eight
models (`F_3` to `F_100003`, two seeds each; item 31, single local runs,
[evidence](evidence/ic-hec-matrix-20261203/), `[pcc:unverified]`). The 100
searches that ended with a unique order had predicted widths of at most
`1.42·q^g` (median `0.031·q^g`), so the gate skips none of them. It skips
41 searches that ended ambiguous (widths from `1.74·q^g`), and the product
cap 8 more. 27 ambiguous searches still run, mostly on curves with an
automorphism of order 3 or 4, whose groups are often not cyclic, at widths
down to `0.0013·q^g`; the slowest `inspect` took 29 s (a `y⁴ = f₃` quartic
over `F_1009`, mostly point counting).

BSGS orders were checked against point counting (genus 2 and 3 over
`F_101`), against the lattice on the same plane quartic over `F_103`, and on
the Klein quartic (`#Jac = 2⁴·7·109`) in the CLI tests.

Reach of `ic hec instance` with BSGS orders. These are single local runs
(2026-12-03, commit `68ac6e9b0`), not benchmark records;
[evidence](evidence/ic-hec-bsgs-wiedemann-20261203/). `[pcc:unverified]`

| curve | largest field with an exact order | counts used | BSGS group operations | wall |
|:--|:--|:--|--:|--:|
| hyperelliptic genus 2 | `p = 10^7 + 19` (`10^8 + 7` stops: the count is over the cap and the full interval over `2^21`) | `F_p` | 25 336 | 2.6 s |
| hyperelliptic genus 3 | `p = 100003` | `F_p` | 1 117 176 | 3.0 s |
| hyperelliptic genus 4 | `p = 1009` (`3001` stops) | `F_p`, `F_{p²}` | 124 629 | 1.2 s |
| plane quartic | `q = 30011` | `F_q` (`F_{q²}` too up to about `q = 300`) | 342 157 | 27 s |
| C3,4 quartic | `p = 307` (rho run) | `F_p` | 3 804 | 0.7 s |

`--order-from auto|count|bsgs|lattice` (`random` and `custom` without
`--order`) forces one source: `count` and `bsgs` fall back to the lattice
when they do not apply, and `lattice` skips both.

The supersingular source gives exact orders at any `p < 2^256`, where the
Jacobi-sum families (`p ≡ 1 mod 2(2g+1)`, a sum over `F_p`) and point
counting do not reach. Its genera are those with `2g + 1` prime: 2, 3, 5, 6,
8, 9, 11, 14, 15, 18, 20, 21, 23, 26, 29, 30 up to 32. The closed forms were
checked against exact L-polynomials at small `p` (genus 2, 3, 5, 6, 8, 9 and
both quartics, several `a` each; unit tests in `supersingular.rs`), and the
plane-quartic engine's own point count of `Y³Z = X⁴ + aZ⁴` agrees at
`p = 11, 23, 47` (CLI test `supersingular_plane_quartics_in_the_forms_and_c34_engines`).
`--model c34` and `--model plane-quartic` take the Picard curve into the C3,4
and forms engines, so both have known-order instances up to `2^256`. The
source works over a prime field: `--field p^n` is a usage error (it was read
as `F_p` before). When the
top of `--n-bits` is at least 12 below `--p-bits`, `N` is built first: a
prime `N ≡ 1 (mod 2g)`, a residue `r` with `r^g ≡ −1 (mod N)`, then a prime
`p ≡ r (mod N)` that is a primitive root mod `2g + 1`, so `N ‖ p^g + 1`
(quartics: `p ≡ −1 mod 12N`, `N ‖ p + 1`). A larger `N` is the prime part of
a cyclotomic factor `Φ_d(p)` of `p^g + 1` (`d | 2g`, `d ∤ g`) left after
trial division below `2^16`, about `φ(d)·log₂ p` bits (genus 2:
`N ≈ (p² + 1)/2`). The quartics' `N`-part is `(Z/N)³`, not cyclic; index
calculus still pins `x = log D₂`, which is the same in every solution of the
relation system (the factor-base logarithms are not). A supersingular
Jacobian has embedding degree at most `2g` (a pairing moves the logarithm to
`F_{p^{2g}}^*`), so these are known-answer test instances, not hard ones.
Ordinary Jacobi-sum (CM) Jacobians at large `p`: `--source jacobi --p-bits P`
(`8 ≤ P ≤ 256`) draws `y^m = x^n + a` over a random `P`-bit prime
`p ≡ 1 (mod mn)` and computes `#Jac` without summing characters
([`cm_jacobi.rs`](../../src/highgenus/cm_jacobi.rs)): each Jacobi sum is a
generator of its Stickelberger ideal `∏_{t ∈ T} (p, ζ_M − r_M^t)`,
`T = {t : (t c₁ mod M) + (t c₂ mod M) < M}` (convention checked against
2202 brute-force sums), found as a vector of trace norm `φ(M)·p` by LLL
under the trace form (enumeration as a fallback), its root of unity fixed by
congruences modulo the primes above each `ℓ | M` and modulo `(1 − ζ)²`. For
`y^m = x^n + a` this leaves one candidate per orbit (the lattice sums
equal the brute-force sums in all 6424 pinned cases at small `p`); every
candidate order is still checked by `h·R = 0` on four random classes. `N`
is the largest prime in `--n-bits` found in the Galois-orbit norms by trial
division below `2^22` and a short rho (on norms up to 100 bits): a small
`N` is reachable when an orbit norm has a small factor, a large one when an
orbit norm is (nearly) prime; genus 8 at 256-bit `p`, with one orbit norm of
about `2^2048`, has neither. LLL reached `φ(M) = 60` (`y² = x^61 + 1`) in
30 s at 256-bit `p`; genus 2 takes about a second.

The Jacobi-sum family forces `p ≡ 1 (mod 2(2g+1))` on hyperelliptic curves,
so its `p` grows with the genus and Enge–Gaudry with places of bounded
degree stops being practical beyond genus 8 or so; the default then switches
to random curves over `F_3`, `F_5`, `F_7`. When the order is known before relations
(counted or by BSGS), a random curve is drawn again, up to 32 times, until
the order has a prime factor of at least `lo` bits; each draw pays for its
order, and from item 31 the curve description says how many draws there
were and how long they took (`[the last of 16 curve draws: … 18.36s for all
of them]` for genus 3 over `F_101`, seed 2). When the order comes from the
relation lattice, random curves are redrawn by the run instead
(seed + 1, + 2, …; `curve_draws` in the report) until the largest usable
prime factor has at least `lo` bits (`--n-bits lo,hi`); when none of six
draws reaches it, the draw with the largest subgroup is run again accepting
it, with a note. The report lists each refused draw in `discarded_draws`
(seed, reason, seconds), gives the wall time with them as
`seconds_with_draws` and the reported draw's preparation (curve, order,
instance) as `seconds_prepare`, neither of which `seconds_total` includes;
the text output prints them on `Prepared in` and `Discarded draws:` lines
(item 31).

A supplied target (`--d1 u:v --d2 u:v`, coefficients constant first) is
taken on every source and replaces the planted instance. It is checked
against a multiple `h` of the order of `D₁`: `h·D₁ = 0`, `N` the exact
order of `D₁`, and `N·D₂ = 0` (a composite `N` goes through Pohlig–Hellman,
below). `planted_k` is then `null` and only the scalar multiplication
verifies the answer. `h` is the group order when one is known before the run
(given, counted, BSGS or a closed form). On the Jacobi-sum, supersingular and
subfield sources, the source's prime `N` is tried first: when it kills `D₁`
it is the order, with no factoring of `#Jac` (which has up to thousands of
bits there). A subfield curve keeps its Frobenius classes when `σ(D₁) = λ·D₁`
still holds. (Before 2026-12-03 the Jacobi-sum source ignored `--d1/--d2`
and solved its own instance; the other three refused them.) When the order can
only come from the relation lattice (`--order-from lattice`, or counting and
BSGS above their caps), the targets are held: `instance` checks that they are
on the curve and prints them with `n: null` and status `stopped`, and `run`
checks them against the lattice's multiple of the exponent of `⟨FB⟩` once it
has it. A `D₁` that `h` does not kill lies outside `⟨FB⟩` and is refused
(give `--order` or a larger `--bound`). On such a curve only `run` plants an
instance, so its text output prints a `Targets:` line with the `--d1`/`--d2`
(and `--base-point`) a later run can take. On a random curve it also prints
`--seed`: while the subgroup is below `--n-bits`, `run` redraws the curve at
`seed + 1, seed + 2, …` (reported as `seed` and `curve_draws`), so the curve
the targets lie on can have another seed than the one given. Each pair is the class
`[D − deg u·∞]` of the effective divisor `D = {u(x) = 0, y = v(x)}`:

- hyperelliptic: the Mumford pair (`u | v² + hv − f`, `deg u ≤ g`);
- superelliptic, Picard, `quartic-y4`, trigonal and three-point (the ideal
  engine): the ideal `(u, y − v)`, with `u` monic, prime to `F` and
  `u | v^m − F`; any degree, reduced to the canonical representative;
- `c34`: the ideal `(u, y − v)` with `u | F(x, v)` and `F_y(x, v)` prime to
  `u`;
- `plane-quartic`: the class `[D − deg u·P₀]`, where `D` is the divisor of
  `(u, y − v)` in the chart `Z = 1` of the curve as given (`--quartic`),
  `u` monic with `u | F(x, v(x), 1)`, and `P₀` is the base point. A plane
  quartic has no canonical point at infinity, so `P₀` is part of the target:
  `--base-point x:y` (or `X:Y:Z`) sets it to a rational point of the curve as
  given, and by default the engine picks one. Every report prints it as
  `shape.base_point` (`arg` is the `--base-point` form). The engine's choice
  depends on the seed and on the working coordinates it picks, so a run
  that should reuse `instance` targets passes the printed `--base-point`.
  Pieces of `D` up to degree 6 are taken directly; a place of degree above 6
  is refused. On a random curve the base point must lie on the drawn curve:
  draws it is not on are skipped. Each of the up to 32 draws of a random
  curve has its own random stream, so a run given an `instance`'s targets
  meets the same curves as the instance did.

`instance` (and `run`) print each target's pair under `mumford` (and the
text output of `instance` prints `--d1 u:v` and `--d2 u:v` lines, and
`--base-point` for a plane quartic) when the target has one, else `null`:

- on the ideal engines, when its canonical ideal has the form `(u, y − v)`
  (no ramified place, at most one place above each factor of the norm); the
  ideal HNF is printed in either case;
- on a plane quartic, with `deg u ≤ 3`: `D` is the effective divisor in
  `x + 3P₀`, or `B − 2P₀` when that system is a pencil, with `B` the residual
  pair of the line through `P₀`. When `D` meets the input line `Z = 0` or
  two of its points share an `x`-coordinate, the target is written as
  `y + [P − P₀]` for an affine rational point `P` (the first few by
  `x`-coordinate), giving `deg u = 4`; `null` if that fails too. The
  canonical conics (or exceptional point) are printed in either case.

Each printed pair is checked by rebuilding the class from it. Computing it
is not charged to the run's group-operation or field-operation counts.

## Field and subgroup sizes up to 2^256

- Field elements are four 64-bit limbs
  ([`fp.rs`](../../src/highgenus/fp.rs)): `p < 2^32` keeps Barrett reduction
  on `u64` products, `2^32 ≤ p < 2^64` uses `u128` products, and
  `p ≥ 2^64` four-limb Montgomery multiplication. `--p`, `--f`, `--d1`,
  `--d2` take decimal or `0x` hex below `2^256`; reports print values of
  `2^64` and above as decimal strings.
- The sparse solve ([`sparse.rs`](../../src/highgenus/sparse.rs)) runs the
  same structured elimination on `u64` residues for `N < 2^64` and on the
  256-bit field above; any prime `5 ≤ N < 2^256` is accepted (`--n-bits` up
  to 256) and `linear_algebra.stats.modulus_bits` records it.
- What finishes is set by cost, not by these limits. Index calculus needs a
  factor base of about `p` places at `B = 1`, so it runs for `p` up to about
  `2^13`–`2^16` (genus and `--fb-cap` decide); rho needs about `sqrt(πN/2)`
  group operations, divided by `√2` with the negation map. Larger instances
  are generated, checked, planted and inspected (`inspect` prints the
  predicted rho cost from a measured group operation), and runs refuse up
  front:
  - index calculus when the smallest factor base (`B = 1`) is above the cap,
    with its predicted size and relation trials;
  - a given `--bound` that would enumerate more than `10^9` monic
    polynomials;
  - rho when the expected operations times the measured cost of one exceed
    `--max-seconds` (default 3600);
  - index calculus when its automatic bound is predicted above
    `--max-seconds` (see "Factor-base bound"; a given `--bound` is not
    refused).

  `--force` overrides the last three.
- Exact point counting stays limited to small `p` (cap under "Limits");
  baby-step giant-step extends exact orders further (genus 2 to about
  `p ≈ 10^7`, genus 3 to about `10^5`, genus 4 to about `10^3`; table
  under "Instance sources"). Beyond that the order comes from `--order`,
  the relation lattice or the supersingular closed forms.
- The wider element type costs small fields some speed: genus 8 went from
  4.7 s to 5.5 s and genus 32 from 27.7 s to 34.8 s in single local runs of
  the sweep rows below (commit `75d888df3` against the commit of the table).

## Pohlig–Hellman

A planted `D₁` of composite order (`--subgroup full`: `D₁` a random class,
`N` its exact order from a factorable group order) and a supplied target
whose `D₁` has composite order are solved prime power by prime power: for
`q^e ‖ N`, `x mod q^e` digit by digit in the subgroup of order `q`
(`t = q^{e−1−k}·(N/q^e)(D₂ − x·D₁)`), each digit by baby-step giant-step
when `q < 2^24` (`--bsgs-below-bits b` moves the threshold to `2^b`,
3 ≤ b ≤ 40; primes below 5 always take baby-step giant-step), otherwise by
a sub-run of index calculus and/or rho on that subgroup with the usual plan
and refusals; then CRT and the check
`x·D₁ = D₂`. With `--rho` both methods solve every large digit
independently. The report lists every subproblem (`pohlig_hellman`), the
factorization (`group.factorization`) and the combined logarithm under
`index_calculus` / `rho` (`"via": "pohlig-hellman"`). `N` must factor by
trial division and Brent rho; an unfactored order is an error.

On a curve whose order comes from the relation lattice (item 26),
`--subgroup full` used to be refused. The run now collects the lattice's
relations first and gets `h`, a multiple of the exponent of the subgroup
the factor base generates. It then:

- draws `D₁` inside that subgroup;
- takes `N`, the exact order of `D₁`, from the factored `h`;
- plants `D₂ = k·D₁`, and solves by Pohlig–Hellman (directly when `N` is
  prime).

The lattice phase is reported in `group.order_phase`, as for supplied
targets. `instance` stops there (status `stopped`).

The run's `Targets:` line is the only hand-off of such an instance. So on
these curves, a plant whose `D₁` or `D₂` has no `(u, y − v)` pair is
redrawn, up to 16 times. A first plant that prints is kept, so seeds that
printed before give the same instance.

Group operations of a Pohlig–Hellman report:

- `group_ops_here` of a subproblem counts its digit's solve: BSGS on the
  curve, or the sub-run's `group_ops` (factor base and relations for index
  calculus; set-up and walk for rho).
- The method totals (`index_calculus.group_ops`, `rho.group_ops`) are sums
  of `group_ops_here`. On a relation-lattice curve, the index calculus also
  charges the factor base and the order phase
  (`index_calculus.order_phase_group_ops`) when a sub-run started from
  their relations, as a direct run on such a curve does.
- `group_ops_total` adds the projections `(N/q^e)·D` and digit shifts, and
  on a relation-lattice curve the factor base and the order phase.

Sub-runs work on a copy of the curve. Before item 25 their group
operations were missing from all three counts: a genus-3 run reported 5
operations for the index calculus, where its 31-bit sub-run did 22 005
([evidence](evidence/ic-hec-cj-calibration-20261203/)). `[pcc:unverified]`

Index-calculus sub-runs reuse the relations already collected (item 27).
Each one starts from the factor base and relations kept so far, and
collects only what its prime still needs, usually the walk relations that
tie in its targets (`--anchors`, 6 by default):

- On a relation-lattice curve, the first sub-run starts from the order
  phase's factor base and relations. They are relations among factor-base
  places alone, which hold whatever the target.
- After a sub-run for a prime `q`, the next sub-run also gets that
  sub-run's homogeneous relations, and its rows
  `Σ c_i P_i = α·D₁ + β·D₂` with targets of order `q`. For another prime
  `q'` those targets have no `q'`-part, so the row is homogeneous modulo
  `q'`. Such rows are replayed against the targets they were found with.
  The digits of one prime power share `D₁`, so they do not take each
  other's rows with targets.

A sub-run's report gives `factor_base.reused_from` and `relations.reused`
(rows and origin). Each Pohlig–Hellman subproblem gives
`sub_run.reused_relations`. Before, every sub-run built its own factor
base and collected its own relations.

## Characteristic 2 and extension fields

- `--field p^k` (or a prime) selects `F_q`: binary fields `F_{2^k}` for
  `k ≤ 256` and odd extensions `F_{p^k}` for `p < 2^64` with
  `k·⌈log₂ p⌉ ≤ 256` ([`fpext.rs`](../../src/highgenus/fpext.rs)). An
  element is written as an integer whose base-`2^w` digits are its
  coefficients `c_0, c_1, …` in the polynomial basis (`w` = bits of `p`;
  for `F_{2^k}` this is the usual bit string, so `0x…` hex works). The
  modulus is the sparsest irreducible found: for `F_{2^k}` the trinomial
  `t^k + t^a + 1` with the smallest `a ≤ k/2`, else the pentanomial with the
  smallest taps (`t^163 + t^7 + t^6 + t^3 + 1`, `t^233 + t^74 + 1`, the NIST
  ones); for `F_{p^k}` a binomial `t^k − c`, else a trinomial. Reports give
  `shape.field`, `q`, `ext_degree` and `modulus`.
- Arithmetic: carry-less multiplication in `F_{2^k}` (`pclmulqdq` when the
  CPU has it) with reduction by folding, Itoh–Tsujii inversion; schoolbook
  products over `F_p` in `F_{p^k}`, Euclidean inversion. Polynomial
  factoring, roots and Frobenius run over `F_q` (`x^q`, a trace split in
  characteristic 2, `p`-th roots `a^{q/p}` in square-free decomposition).
- Hyperelliptic curves in characteristic 2 are `y² + h(x)y = f(x)` with
  `h ≠ 0` (`--h`, constant first); Cantor's algorithm is Koblitz's form,
  `d = gcd(u₁, u₂, v₁ + v₂ + h)`, reduction `u ← (f − hv − v²)/u`,
  `v ← (−h − v) mod u`, negation `(u, −h − v)`. A curve is accepted when it
  is nonsingular: `gcd(h, f'² + h'²f) = 1` in characteristic 2,
  `4f + h²` squarefree otherwise. Line relations use the norm
  `L² + hL − f` of `y − L`. The Kummer models (Picard, `y⁴ = f₃`,
  superelliptic) need the characteristic not to divide `m`, so `y⁴ = f₃` has
  no characteristic-2 version and Picard curves have none in
  characteristic 3.
- Orders: point counting over `F_{q^d}`, `d ≤ g`, works over any `F_q`
  with `q < 2^64` (a trace test for `y² + hy = f` in characteristic 2), under
  the same work cap. At large extension degree the `subfield` source gives
  exact orders: a curve over `F_p`, `#Jac(F_{p^n}) = ∏(1 − α_i^n)` from the
  L-polynomial over `F_p`. `N` is the largest prime in `--n-bits` found in
  the part of the order that is new over `F_{p^n}`,
  `∏_{e | n} #Jac(F_{p^e})^{μ(n/e)}`, after trial division and a short rho;
  up to 64 curves are drawn.
- Rho on subfield curves walks on Frobenius classes: the `p`-power
  Frobenius `σ` (coefficient-wise `c ↦ c^p`) is an automorphism of order `n`
  of `Jac(F_{p^n})` acting on the planted subgroup as `λ`, the root of
  `T^{2g} L(1/T)` mod `N` with `σ(D₁) = λD₁` (`rho.automorphism`). Every
  point of the walk is replaced by the member of `{±σ^i(x)}` with the
  smallest hash and its coefficients are multiplied by `±λ^i`, so the
  expected group operations drop by `sqrt(n)`. Each step applies `σ` `n`
  times to pick the representative (`rho.frobenius_applications`), so wall
  time drops less: genus 2 over `F_{2^127}` (31-bit `N`) 1.7–5.7 thousand
  walk operations against 50–75 thousand plain, 0.9–3.0 s against 2.8–3.5 s;
  genus 3 over `F_{2^41}` (40-bit `N`) 87–139 thousand against 1.5–2.7
  million, 17–29 s against 54–93 s (three run seeds each, single local
  runs). `--no-frobenius` runs the plain negation walk for comparison.
- Index calculus over `F_{2^k}` or `F_{p^k}` runs like over a prime field
  when `q` is small (factor base of about `q` places at `B = 1`); at large `q`
  it is refused as before. The `jacobi` and `supersingular` sources stay
  prime-field only.
- Speed: binary fields are fast (genus 2 over `F_{2^127}`: rho on a 31-bit
  `N` in about 2 s). `F_{3^k}` has its own packed path: additions on all
  two-bit coefficients at once with a GF(3) bit formula, products by
  shifted word additions with the sparse modulus folded in, inverses by the
  extended Euclidean algorithm on whole words. Other odd extensions reduce
  with the modulus's nonzero taps only and Barrett reduction. Measured on
  the same walks as the evidence below (single local runs): `y⁴ = x³ + a`
  over `F_{3^40}` 20.0 → 3.1 ms per group operation (rho 8.1 → 1.6 s, the
  whole run 118 → 26 s); genus 2 over `F_{3^101}` 1.07 → 0.14 ms (rho
  8.3 → 1.4 s). Field operations over `F_{3^40}`: product 1.98 → 0.90 µs,
  sum 324 → 6 ns, inverse 21.6 → 2.2 µs.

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
lattice). When the order must come from the relation lattice, the score is
its order phase instead (item 29; `plan.candidates[].lattice`):

- relations for the rows besides the vertical ones
  (`places·(1 − 1/m) + --extra`): lines first, as the run takes them
  whatever the DLP's relations (the draws of the line family below), then
  the walk for what the lines leave, at `2g²(B·log₂q + 2)` products per
  smoothness test plus `40g²` per walk step;
- the annihilation checks, `1.5·(g·log₂q + 8)` additions of `40g²` products
  for every place (every other one when `m = 2`, see below);
- the minors, `(primes + 1.5)·places³` multiplications modulo the CRT
  primes, with `primes = 2 + ⌈(g·log₂q + 0.35·places)/61⌉` per minor;

all in walk trials, plus the anchors' walk trials and `places²/256`. The
probabilities use the curve's own places: the run counts them by degree up
to the largest bound the cap admits (`plan.lattice.places_by_degree`, on a
separate random stream; their field operations are in the factor base's).
Few places of small degree make relations much rarer than one place per
monic irreducible predicts. `--lattice-fb-cap` (default 2000, was 600)
bounds the minors' memory and worst case. The constants are fitted to the
item-29 runs, a heuristic for choosing `B`, not a cost model. `inspect`
plans the same way on such a curve (item 30): its `plan_walk` and
`plan_lines` then score the order phase under the lattice cap, and
`plan_lattice` shows the counted places. Before, it showed the plan of a
known order, which could choose another bound. With `--relations auto`, lines are used at that bound only when
their residual is below `g`, the relations they must supply are at most
80% of their family — about `c = p^(ℓ+1)` functions times the probability
that the whole zero divisor of degree `max(mℓ, n)` splits — and they need
fewer trials than the walk (a Picard curve over `F_37` has about 57 lines
through four rational points, so it takes the walk; over `F_313` lines).
Smooth lines repeat as the family is used up: at `lp` smooth lines per
trial, `k` distinct ones take `(c/lp)·ln(c/(c − k))` trials (a coupon
collector over equally likely lines), `k/lp` while `k ≪ c`; a run leaves
the lines after 200 000 trials without a new one, and the walk fills the
rest (item 31; `line_family_trials`). Before, lines needed a family of
twice the relations, counted at `k/lp` trials: the trigonal genus-30 cell over `F_5` (`B = 5`, 833 places, lines, order from the relation lattice) was refused at a predicted 13.6 h because its 1154 expected smooth lines were under twice its 589 relations, so the plan priced the order phase on the walk; it now takes lines and is solved (about 890 s in a standalone run; the matrix's figure is in the evidence directory). The
predicted smoothness counts divisors, not polynomials: a monic irreducible of degree `k`
carries `g_k = gcd(m, p^k − 1)` places with probability `1/g_k`, so

- walk (canonical representative of a random class, no full fibre `div(π)`):
  `∏_k [(1 − [g_k = m] t^{mk}) / (1 − t^k)^{g_k}]^{P_k/g_k}`,
- line residual (at most one place above each `π`):
  `∏_k (1 + g_k t^k/(1 − t^k))^{P_k/g_k}`,

and the probability is the coefficient of `t^d` over degrees `≤ B` divided by
the one over all degrees. `P_k` is the curve's count of places of degree
`k` where the plan has counted them, and above that the number of monic
irreducibles of degree `k`; the report re-evaluates the probabilities on
the factor base it built (`*_predicted_from_places`).
With the order known, the plan counted no places before item 31 and took
`P_k ≈` the monic irreducibles: on `X² = Y¹⁷ + 182` over `F_239` (the
genus-8 `n = 2` superelliptic shape from Jacobi sums, `17 | p − 1`) there
are 172 places of degree 1, not about 239, and a walk divisor splits ten
times less often than that predicted (`2.4·10⁻⁶` counted and `2.65·10⁻⁶`
measured, against `2.5·10⁻⁵`). The run took `B = 1` at a predicted 86 s
and spent its 20 million trials on 53 of the 110 relations. Now `run` and
`inspect` count the places with a known order too, up to the bound the
plan on the estimate chooses (`plan.places_by_degree`; `inspect`'s
`plan_places_by_degree`): fewer places there move the choice down, to
counted degrees, or up, to estimated ones, and the places of larger
degree, which the run would not use, are not counted (a plane quartic
over `F_103` has 5383 of degree 2, and counting them took longer than its
run at `B = 1`). The relation search's budget follows the plan: unless `--max-trials` is
given, it is three times the predicted relation trials when that is above
20 million (`plan.trial_budget`, with a note). If the counted base is
smaller than `2(g + 2)` places, `B` is raised (the curve `y² = x¹¹ + a`
over `F_23` has two rational places).

**Predicted time and refusal** (item 31; `plan.predicted` in `run`,
`ic_prediction` in `inspect`). The plan's `40g²` products per addition is
the hyperelliptic engines' cost; on the ideal engine (trigonal and
superelliptic curves) an addition costs about `1650g²` (650 000 products at
genus 20), so the plan's products are about 40 times too few there. For
the automatic bound the run prices the plan on the curve itself: its relation
trials (lines where the run takes them; with the order from the lattice,
relations on every place, the checks and the minors' multiplications),
with group operations at the measured time per addition and the
smoothness tests and minors at that time over `c_J` per product. The
linear algebra modulo `N` is left out. Above `--max-seconds` (default
3600) the run refuses, with the numbers, unless `--force`; a sweep skips
the cell with that reason. On the 156 verified cells of the matrix's
first pass and its run on `b1e77865a`
([`prediction.md`](evidence/ic-hec-matrix-20261203/prediction.md);
single local runs, `[pcc:unverified]`), the prediction was 0 to 1.6
times the run on the 67 cells under a second (median 0.43; overheads it
leaves out) and 0.35 to 7.2 times on the 42 cells of at least 10 s
(median 1.9): trigonal genus 20 over `F_5` 293 s predicted and 41 s
measured, trigonal genus 32 over `F_5` 550 s predicted and 1572 s
measured (three sweeps side by side on four cores). It is a guard against
cells of hours, not a cost model. Without it, a
trigonal sweep over genus 23–32 ran for hours: genus 30 over `F_5` (walk at
`B = 5`, about `1.1·10⁷` trials of `1.5·10⁶` products) is predicted at
13 h.

**Fallback** (item 30). The relation lattice can fail at an automatic
bound: it never reaches full rank within the trial budget. Genus 5 over
`F_13` at bound 1 (14 places) is an example. Its walk finds only sums of
the vertical relations (`P + P̄`, `2W`) near its starting points, and its
lines stall. The run then retries at the next bound, at most twice. The
failed attempts are charged to the index calculus:

- its `group_ops` and its field operations;
- `index_calculus_in_additions`;
- `order_phase_mulmods`;
- the run's `seconds_total`.

They are listed in `index_calculus.lattice_fallbacks`, with a note. The
plan reports `bound_source: "fallback"` and the failed `automatic_bound`;
its candidates are the retry's, scored without the order phase. A given
`--bound` does not fall back. The error message names the bound, the
places, the relations, and the attempt's group operations and
multiplications.

## Report (`ic.hec.run/v1`)

`shape` (model, genus, `p`, `m`, `deg f`, curve, line degree and residual),
`group` (order, source, `N`), `instance` (`D₁`, `D₂`, planted `k`), `plan`
(relation source, bound, candidates, and `predicted` for an automatic
bound), `factor_base` (size, by degree),
`relations` (vertical, homogeneous, anchored, line and walk counters,
measured and predicted smooth rates, replay), `large_primes`,
`linear_algebra` (rows, columns, sparse eliminations, dense core or
Wiedemann, multiplications mod `N`), `index_calculus` (recovered `k`,
verified, matches planted, group operations, trials), `rho` (when asked;
with its `field_ops`), `field_ops`, `notes`, `curve_draws`,
`seconds_prepare`, `discarded_draws` and `seconds_with_draws` (from
`run_spec`), `status`.

**Field operations** (`field_ops`, [`fp.rs`](../../src/highgenus/fp.rs)
`FieldOps`). Every product in `F_q` is counted on the calling thread, and
so is every inversion:

- `Fp::mul`, squarings, `mul_add`;
- each term of a lazily reduced schoolbook product;
- each step of an exponentiation;
- squarings in `F_{2^k}`.

The section gives:

- the counts by phase: `factor_base` (built and ordered), `relations`
  (with the descent and the check of the solution), `replay`, and rho;
- `c_j`: products and inversions of one addition and of one doubling,
  averaged over 64 classes: two random classes drawn from their own seeded
  stream (the run's other streams are unchanged) and the chain
  `x_{i+2} = x_{i+1} + x_i`. `c_j.seconds` is the calibration's wall time
  and `c_j.seconds_per_add` the time of its 64 additions over 64; both are
  left out of the run's group-operation and field-operation counts.
  - Before item 25 the sample was 65 random classes. Drawing one means
    finding places by root finding over extension fields, which at 256
    bits took most of a rho command (47.0 of 48.0 s on the forms engine;
    now 2.2 s).
  - At large fields `c_J` is unchanged. At small fields it moved by at most
    1% on most curves, but by +33% on genus 12 over a small field and
    −7.6% on the `F_103` quartic.
  - On the genus-12 curve the new value is within 1% of the products per
    operation of rho's walk; the old one was 24% low
    ([evidence](evidence/ic-hec-cj-calibration-20261203/)). `[pcc:unverified]`
- `index_calculus_in_additions` and `rho_in_additions`: products divided by
  `c_j.add_mul`. These put relation search, descent and rho on one scale,
  in the unit of a Jacobian addition (what ecbench §7a calls one GAE on a
  Jacobian).

A rho-only report (`ca-ic hec rho`) has the same section with the
index-calculus phases `null`.

A Pohlig–Hellman report (item 28) has a `field_ops` section too. Sub-runs
run on the calling thread, so a digit's count covers its whole sub-run:

- each subproblem's `field_ops_here`: baby-step giant-step on the curve, or
  the whole sub-run (factor base, relations, replay; rho's set-up and
  walk). Its `sub_run` also gives the sub-run's own `field_ops` for its
  method and its `linear_algebra_mulmods`.
- `index_calculus` and `rho`: the sum over the method's digits. On a
  relation-lattice curve whose sub-runs used the order phase's relations,
  the index calculus also includes `order_phase` (the factor base and the
  order phase).
- `total`: everything above plus the projections and digit shifts.
- `c_j` and `*_in_additions` as in a direct run.

`index_calculus.linear_algebra_mulmods` sums the sub-runs'
multiplications mod `q`. The order phase's minors are integer work modulo
its CRT primes, in `index_calculus.order_phase_mulmods` when its relations
were used (below).

The linear algebra works in `Z/N` and stays in
`linear_algebra.stats.mulmods`; inversions are not converted to products.
**Rank deficits** (item 31). A lattice call needs as many independent
relations as core places. Line relations can span a sublattice of lower
rank: on trigonal and superelliptic `m = 3` curves over `F_5` they stay one
to eight short whatever their number (superelliptic `m = 3` genus 21: rank
728 of 736 core places over 825 relations, 786 of 787 over 1241). Before,
each failed call added a quarter of the base (`|FB|/4 + 8` relations), lines
first and the walk once they stalled: on that curve the lines stalled at
about 1010 relations and the walk filled 816, in 448 s of a 569 s run. Now
a call reports its deficit `d`; once the lines have stalled, or more lines
did not halve `d`, the next rounds take `d + 8` walk relations each (random
classes are generic) and no more lines; and stalled lines leave the walk to
fill a round only up to `|FB| + --extra` rows, the call telling what is
missing. Superelliptic `m = 3` genus 21 over `F_5` (`B = 5`, 801 places) used to fill 816 walk relations after the lines stalled, 448 s of a 569 s run; the deficit there is 8 and then 1–2, so it now closes with about 30 walk relations, the order phase 162 s of a 183 s run (genus 25: 384 s, deficit 6 then 1–4).

The counts are deterministic: identical with one and four rayon threads.
Point counting and BSGS orders are outside the phases.

**The relation-lattice order phase** (item 29) reports in
`group.order_phase`:

- `seconds_by_part`: `relations`, `minors`, `annihilation_checks`, `plant`
  and `other`;
- `group_ops_by_part`, which adds up to its `group_ops`;
- `annihilation_check_field_ops`;
- `mulmods`: multiplications modulo the CRT primes (just below `2^61`),
  pivot inverses included, over every lattice call. They split into
  `rank_checks` (row selection modulo the first prime) and `determinants`
  (each minor modulo each prime until the CRT is stable), with the number
  of `residues`;
- `minor_bits`;
- `lattice_calls`, `rank_deficits` (for each call, the core places minus
  the rank of the core relations modulo the first prime, where the call had
  at least as many relations as core places; `null` otherwise and on
  success) and `deficit_walk_relations` (item 31, below).

`index_calculus.order_phase_mulmods` repeats the total in a direct run, and
in a Pohlig–Hellman run whose sub-runs used the order phase. These are not
field products, so they are not in `field_ops`: AGENTS.md §5a prices them
separately, like `linear_algebra_mulmods`.

The three minors of a call are reconstructed in parallel, one per rayon
worker. Their row orders are drawn one after the other as before, so `h`,
the counts and every instance are unchanged.

On a hyperelliptic curve (`m = 2`), the places above a split `π` are `P` and
`P̄ = −P`, so `h·P̄ = −(h·P)`. A place whose negation was already checked is
certified without a multiplication. `annihilation_checks` counts the
multiplications and `annihilation_by_negation` the rest. That halves the
checks on these curves. On the development container, no overhead
showed above the noise: median-of-five ratios with and without counting
were 0.89–1.05 on four workloads. `[pcc:unverified]`

Example (genus 3, `run --genus 3 --n-bits 30,40 --rho`): `c_J` = 234
products and 11 inversions per addition. The index calculus did 21 543
group operations and 8.8·10⁶ products, which is 37 701 additions'
worth: relation testing costs about as much again as the group operations.
Rho did 63 104 operations, 64 338 additions' worth. On a plane quartic over
`F_31`, `c_J` is about 4 300 products (dense linear algebra).

With `--relations lines` on the same instance, the index calculus did only
3 050 group operations, but 38 757 additions' worth of products. The line
search's residual norms and their smoothness tests are invisible to the
group-operation count. Rows for every model, and the linear algebra priced
on the §5a band, are in
[`evidence/ic-hec-fieldops-20261203/`](evidence/ic-hec-fieldops-20261203/).
No row there ranks the index calculus below rho. `[pcc:unverified]`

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

Field and subgroup sizes (2026-12-02, commit `d9d0f0cb2`, one binary; reports
in [`evidence/ic-hec-wide-20261202/`](evidence/ic-hec-wide-20261202/)):

| run | p bits | N bits | outcome | s |
|:--|--:|--:|:--|--:|
| rho, supersingular genus 2 | 64 / 128 | 28 | verified | 0.15 / 1.28 |
| rho, supersingular genus 5 | 256 | 22 | verified | 6.47 |
| rho, supersingular Picard / `y⁴ = x³ + a` | 256 / 96 | 20 | verified | 40.3 / 25.2 |
| inspect (check `h·R = 0`, plant), genus 8 / 30 | 256 | 240 | planted; rho predicted 2^119.5 operations | 12.1 / 281.0 |
| inspect, Picard | 128 | 112 | planted; rho predicted 2^56.0 operations | 8.2 |
| index calculus, Jacobi genus 6, `p = 3433` | 12 | 65 | verified, solve modulo the 65-bit N | 16.7 |
| index calculus + rho, supersingular genus 2 / Picard | 13 / 12 | 19 / 9 | verified | 0.78 / 1.81 |
| refusals: IC at 128-bit p, rho on a 100-bit N, `--bound 1` at 64-bit p | | | exit 1 with the predicted cost | ≤ 1.2 |

Characteristic 2 and extension fields (2026-12-02, commit `9b0156bb9`, one
binary; reports in [`evidence/ic-hec-fq-20261202/`](evidence/ic-hec-fq-20261202/)):
index calculus and rho verified on random curves over `F_{2^7}`, `F_{2^5}`
(genus 3), `F_{2^4}` (genus 8), `F_{3^4}`, a Picard curve over `F_{2^6}` and
a custom `y² + (x² + x)y = x⁵ + x³ + 1` over `F_{2^7}`; rho verified on
subfield curves over `F_{2^127}` (genus 2, 31-bit `N`, 3.1 s), `F_{2^89}`
(genus 3), `F_{2^61}` (Picard), `F_{3^40}` (`y⁴ = f₃`, 118 s) and
`F_{3^101}` (genus 2); a 237-bit `N` planted over `F_{2^127}`; index calculus
over `F_{2^127}` and a characteristic-2 curve without `h` refused.

## Limits

- Fields `F_q`, `q < 2^256` (odd primes, `F_{2^k}` with `k ≤ 256`, odd
  `F_{p^k}` with `p < 2^64` and `k·⌈log₂ p⌉ ≤ 256`); the characteristic must
  not divide `m`, except for `y² + hy = f` in characteristic 2; prime
  `5 ≤ N < 2^256` for one index-calculus solve (composite orders through
  Pohlig–Hellman, above). Linear algebra is structured Gaussian
  elimination, then a dense core, or Wiedemann (symmetric preconditioner,
  Berlekamp–Massey, every outcome checked on the core rows) when the core
  has at least 1000 columns and Wiedemann is the cheaper estimate
  ([`sparse.rs`](../../src/highgenus/sparse.rs); `report.linear_algebra`
  names the finish). Runs beyond the predicted-cost limits are refused (see
  "Field and subgroup sizes").
- The relation-lattice order is a certified multiple of the exponent of
  `⟨FB⟩`, not `#Jac`; `--lattice-fb-cap` (2000) bounds the minors.
- Exact point counting is capped at an estimated `3·10^8` field multiplications
  (`Σ_{d ≤ g} p^d d² (deg f + d log₂ p)`, which prices each power test as an
  exponentiation). Over a prime field the one-point models count on
  coefficient slices of `F_{p^d}` with the test by a norm and a table
  (item 31), well under the estimate: near the cap a curve's count takes a
  few seconds on four cores (a `y⁴ = f₃` quartic over `F_103`: 6.5 s of
  `inspect`, 71.7 s before). The C3,4 and plane-quartic engines count by
  Frobenius orbits in parallel, under the same cap with their own work
  estimates. Baby-step giant-step orders are capped at `2^21` predicted
  group operations and `q < 2^64`.

## General smooth plane quartics

**With a rational hyperflex** (`--model c34`, [`c34.rs`](../../src/highgenus/c34.rs)):
the tangent at the hyperflex sent to infinity gives the one-point model
`y³ + a₁(x)y² + a₂(x)y + a₃(x) = 0`, `deg a₁ ≤ 1`, `deg a₂ ≤ 2`,
`deg a₃ = 4` (pole orders `3, 4` for `x, y`). The engine is the ideal engine
with the Kummer structure removed: `O = F_q[x][y]/(F)` with basis `1, y, y²`
(the affine curve is checked smooth: no common zero of `F`, `F_x`, `F_y`,
through resultants in `y` and a gcd over each common factor), products by
the structure constants of `y³ = −a₁y² − a₂y − a₃`, inverses from the trace
form and the different `(F_y)`, the same weighted reduction and canonical
form. Places are the simple roots of `F(x̄, Y)` over each `π`; places above
`π | disc_y F` are kept out of factor bases. Lines `y − L(x)` through two
factor-base places have norm `F(x, L(x))` of degree 4 and leave a residual
of degree `2 = g − 1` (Diem): measured split rates 0.43–0.53 over `F_101`,
`F_307`, `F_1009` and `F_{3^5}` against about 1/6 for walk divisors.
Sources: `random`, `custom` (`--c34 a1:a2:a3`, each comma-separated,
constant term first), `subfield` and `supersingular` (`y³ + x⁴ + a = 0`,
`p ≡ 11 mod 12`, `#Jac = (p + 1)³`, any `p < 2^256`); orders by point counting up to
`q ≈ 40` (calibrated cost), then by baby-step giant-step (e.g. over
`F_307`), otherwise from the relation lattice (`--lattice-fb-cap`, 2000 places
by default). Any characteristic, 2 and 3 included.

**Any smooth plane quartic** (`--model plane-quartic`, aliases `quartic`,
`general-quartic`; [`quartic.rs`](../../src/highgenus/quartic.rs)): no
hyperflex, no flex, no special model needed. `--quartic c0,...,c14` gives
`F` by its coefficients in the order `X⁴, X³Y, X³Z, X²Y², X²YZ, X²Z², XY³,
XY²Z, XYZ², XZ³, Y⁴, Y³Z, Y²Z², YZ³, Z⁴`; smoothness is certified in every
characteristic (`F, F_X, F_Y, F_Z` generate all forms of degree 10).

- *Group law*: the canonical-curve `Pic⁰` arithmetic of the
  quadratic-Picard engine (`experiments/chained-transfer-public-target/beta-rational-lift/quadratic-picard-engine`,
  odd primes below `2^31`), ported to every field of this engine. With `K`
  the line section, `P₀` a rational base point and `D_∞ ~ K − P₀`, a class
  `x` is stored through `x + D_∞` (degree 3): the reduced echelon basis of
  the conics through its unique effective divisor, or the point `P` when
  `x + D_∞ = K − P` (zero is `P₀`). Divisors are carried by spaces of forms
  in `F_q[X,Y,Z]/(F)`; sums are products, residuals ideal quotients, so
  every step is `F_q`-linear algebra. Checked against `#Jac` from point
  counts (`h·a = 0`, associativity, inverses) over `F_13`, `F_31`, `F_5`,
  `F_{2^4}`, `F_{3^2}`.
- *Places*: the curve is first moved so that the line `Z = 0` has no
  rational point (kept as given when it already has none); every rational
  point is then affine, `(0:1:0)` is off the curve, and places are keyed as
  in the other engines by `(π(x), y mod π)`. The class of a place is
  `[P − deg P·P₀]`.
- *Relations*: a line `y = ax + b` meets `C` in four affine points and its
  polar divisor is a line section, so `Σ [P_i − P₀] + κ = 0` with
  `κ = [4P₀ − K]`; `κ` is one extra factor-base column (key `(0, 0)`).
  Through two prescribed places the residual has degree `2 = g − 1`
  (Diem). Verticals with four places give `Σ [P − d·P₀] + d·κ = 0`, the
  base point the one-term relation `[P₀ − P₀] = 0` (without it the relation
  lattice stays one short of full rank). A walk point decomposes as the
  places of its degree-3 divisor plus `κ`.
- *Orders*: point counts over `F_{q^d}`, `d ≤ 3` (one root count per
  Frobenius orbit, threaded; `q ≈ 50` at the cap), else baby-step
  giant-step after the counts over `F_q` (and `F_{q^2}` up to about
  `q = 300`): about 600 group operations over `F_103`, 3.4·10⁵ over
  `F_30011`. Else the relation lattice. `--source supersingular` gives
  `Y³Z = X⁴ + aZ⁴`, `p ≡ 11 mod 12`, with the closed form
  `#Jac = (p + 1)³` at any `p < 2^256` (the engine's own count agrees at
  `p = 11, 23, 47`). Subfield curves are counted over `F_p` and moved to `F_{p^n}`
  with an `F_p`-rational working line and base point, so Frobenius acts on
  classes coefficientwise (rho on Frobenius classes). With `4 | n` every
  `F_p`-line meets the curve over `F_{p^n}` and the source refuses.
- *Cost*: each group operation is dense linear algebra on spaces of
  dimension at most 30; about 1 ms over a small prime field and several ms
  over `F_{3^61}` on the development container. No speed claim.
- *Targets*: `--d1/--d2 u:v` is `[D − deg u·P₀]` for the divisor of
  `(u, y − v)` on the curve as given: the cubics `G` with
  `G(x, v(x), 1) ≡ 0 mod u` cut out `D` (pieces of degree at most 6), and
  are moved to the working model. The reverse map takes the degree-3
  divisor in `x + 3P₀`, finds the `Y`-free form and the form
  `Y Z^{e−1} − v_h(X, Z)` through it in the input coordinates, and checks
  the pair by rebuilding the class. `--base-point` re-bases the engine
  (`κ` and the tables at `P₀` are rebuilt); a subfield curve's base point
  must be defined over the prime field.

The Klein quartic `X³Y + Y³Z + Z³X` (24 flexes, no hyperflex) over `F_23`
(`#Jac = 2⁴·7·109`) is solved by Pohlig–Hellman in the CLI test.

Local development checks (2026-12-03, commit `8bbdff8bb`, one binary; not
benchmark records; reports in
[`evidence/ic-hec-quartic-20261203/`](evidence/ic-hec-quartic-20261203/)):
index calculus verified over `F_13`, `F_31`, `F_47`, `F_{2^5}`, `F_{3^3}`
(counted orders), `F_103` and `F_307` (relation-lattice orders at that
commit, line split rates 0.39 and 0.52; BSGS orders since), the Klein quartic over `F_23` by Pohlig–Hellman; rho
verified on subfield curves over `F_{2^61}`, `F_{5^29}`, `F_{7^31}`;
`F_{3^8}` refused. `[pcc:unverified]`
