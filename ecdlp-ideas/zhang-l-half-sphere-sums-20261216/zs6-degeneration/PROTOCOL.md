# ZS-1 / ZS-6 milestone 1 protocol: the Section 5 degeneration against the Stage A nets, and the series ring

Study `zhang-zs6-degeneration`, frozen 2026-12-21 before any panel data, in
the commit that adds this file. Tracking: trunk `docs/ACTIVE.md` items
"ZS-1" (first milestone: the Section 5 degeneration and (5.6) checked
against the Stage A nets) and "ZS-6" (option
`lifting.precision.measure-dstar`, coupling `theta-tuples` of
`docs/decompositions/zhang-sphere-sum/model.json`), cryptanalysis lane PR.
`[pcc:unverified]` throughout; one session, one host, no independent
validator.

Subject: K. Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*
(preprint 2026-12-16). Sections 5 and 7 only; equation numbers are the
paper's. Scope: the frozen Stage A toy panel (`GF(2^13)`, `GF(2^17)`,
`GF(2^19)`, 12- and 14-bit prime fields); no production curve, no key
material, no ECC2K-130 point.

## 1. What is checked

**Claim class: identity, tested by exact computation** (controlled-experiment
class "exact computation": deterministic, no control arms beyond the kill
test below).

1. **Tate/nodal system (Section 5.2).** The five equations in
   `(gamma, w, r, z, t)` over `k[[S]]` with `a_i(S)` of (5.1) have the
   stated Jacobian at `(1,0,0,0,0)`, `S = 0` (upper triangular, diagonal
   `-1,-1,1,-1,1`, determinant `-1`), the Newton solution to order `S^K`
   has `t(S) = -S + O(S^2)`, `gamma(0) = 1`, reduces to the base point mod
   `S`, satisfies the five equations to order `K`, and `S(t)` (the series
   reversion) composes back to `S`. The Jacobian along the solution has
   determinant with constant term `-1`.
2. **Standard coordinates (5.4), (5.5).** `Y^2 + XY = X^3 + A4(t) X + A6(t)`
   holds as a series in `t` for several `U` in `k^x` (the integral
   `A6`: division by 12 over the integers, then reduction). Reading rule
   for the garbled typesetting of (5.5): `Y` is the series fixed by the
   paper's own relation `2Y + X = U d/dU X` (integral form
   `C(k,2) U^k - C(k+1,2) U^{-k} + k` in the `t^{ak}` term); the Tate-equation
   check decides it, and a failure of that check is reported as such.
3. **Points.** `x_j(S) = gamma^2 X(U_j, t) + r` computed by Newton with
   `U_j(0) = u_j` (and `U_j^- = 1/U_j`); the two ordinates
   `Y_j^{+-}(S) = gamma^3 Y + w gamma^2 X + z` lie on `E_S`, sum to
   `-L(x_j(S))`, and reduce at `S = 0` to `eta_j`, `-xi_j - eta_j`.
4. **Equation (5.6), as series identities on every branch `eps`.**
   `W_v` computed by (5.6) satisfies: `W_{e1} = W_{e2} = W_{e1+e2} = 1`;
   `W_{2 e_j} = Z_j(S)`; `W_{e1-e2} = x_2(S) - x_1(S)` ((3.3) at
   `u = e1, v = e2`); `W_{3 e_1} = P_3(x_1(S))`, `W_{4 e_1} = Z_1 P_4(x_1(S))`
   (`b`-invariant forms of Section 3.2, evaluated on series); the
   three-term identity (3.4) on a fixed list of triples with indices up to
   norm 6. (5.7) equals `W_{bv}/W_v` as series where `W_v` is a nonzero
   series.
5. **Specialisation against the Stage A net (the match test).** For each
   quantity `H` of the list in section 3 (`W_v`, `C_{b,v}`, `Omega(v)`), on
   the pair `(P_j, Q_j)` of the frozen instance, compute `H` two ways:
   - **reference**: `Net<F, i64>::w`, `::c_bv`, `omega` of
     `zhang_sphere_sum.rs`, unchanged from Stage A;
   - **degenerated**: `H_eps(S)` on each of the `2^s = 4` branches from
     (5.6)/(5.7) over `k[[S]]` (`s = 2`), the two-point interpolation of
     (5.3) with the input ordinates, `G_e(S) = D(S)^e sum_eps W_eps(S) H_eps(S)`
     for the smallest clearing exponent `e = e_min` at which `G_e` is a
     polynomial in `S` (coefficients vanish on a window of at least 16
     orders below the truncation) , and the specialisation
     `G_e(1) / D(1)^e`.

   **Exact match criterion.** `G_e(1) / D(1)^e` and the reference are equal
   elements of the field `k` (bitwise equal field representation). No
   tolerance. Every quantity of every instance is compared.

   **Kill criterion.** Any quantity at any instance whose specialised value
   differs from the Stage A reference, with a polynomial `G_e` found, kills
   "(5.6)/(5.7) as read here reproduce the Stage A net". The report then
   names the smallest failing instance, the equation of items 1-4 that
   fails first, and does not force a fit. A quantity for which no `e <= e_scan`
   gives a polynomial `G_e` within the truncation is **censored**, reported
   with its lower bounds, and is not a match or a mismatch.

6. **Series ring and Section 7 mechanics** (unit tests, no panel data).
   `Series<C>` over any coefficient ring `C` (a field, or the lifted ring
   `R = (Z/M0)[t0]/(f~)`, `M0 = p^{e+1}`, `f~` the monic lift of the field
   polynomial with coefficients in `[0,p)`): add, mul, unit inverse,
   composition, reversion. Over `R`: unit inversion by the paper's
   `b sum (1-ab)^j` / Newton, Lagrange interpolation at lifts of distinct
   nonzero field elements (differences are units), recovery of `H mod p`
   from a polynomial whose coordinates are divisible by `p^e` by dividing
   the interpolated coefficients (not node values) by `p^e`; Example 7.1
   (`3 + t^{K+1}` at `t = 1` in `Z/9` gives 4; lifts `1, 3` modulo 4 sum to
   0 against 2) as fixtures.

## 2. Panel and seeds

**Frozen panel, reused from `../stage-a/seeds.json` (SHA-256
`012fa09e028844d54f86fca7861ab8cc1ba33b3cdb9e9bcd8b13c91f07b1b6a2`) and the
frozen outputs `../stage-a/results.jsonl` (SHA-256
`72ef4a486a4353877568a495790912f585906392fce6d8b84a4822178e561bac`).**
Instances are read from the recorded `px, py, qx, qy` of those 23 lines, not
regenerated by RNG replay (declared gap: the Stage A runner's RNG stream is
not replayed here; the stored points are the frozen result of that replay).
Used: all 20 `koblitz` (`a=0,m=13` x6; `a=1,m=17` x4; `a=0,m=17` x4;
`a=0,m=19` x2) and `fp` (bits 12 and 14, x2 each) lines. Not used, with
reason: the `absence` instance (25-bit field, `l = 3137` block; outside the
12-14-bit and `m <= 19` scope of this milestone) and the two `ecc2k130`
lines (a public challenge curve, not a toy field; `GF(2^131)` is out of
scope here). The test pair is `(P_j, Q_j)` of the largest sphere block as
Stage A built it (`cof` multiplication, scan filter); for the `a=0, m=17`
instances, whose blocks 137 and 239 lie below the scan and have no sphere
block, the pair is the odd-part image `([cof]P, [cof]Q)`. A pair for which
`Net::new` returns an error is excluded and listed, not replaced.

**New randomness**, only the two nodal parameters `u_1, u_2` per instance
(and the same pair reused for every quantity of the instance): manifest
`seeds.json` beside this file, KDF `blake3::derive_key("isogeny-labs/zhang-zs6-degeneration/v1",
master || "u|" || instance_label)` with the Stage A master seed, first 8
bytes little endian into `SmallRng` (rand 0.8), elements drawn as random
field elements until they satisfy: `u_j != 0, 1` (in characteristic 2),
`u_j != -1`, `u_1 != u_2^{+-1}`, `Z_j(0) != 0`, `D(0) D(1) != 0`; the attempt
count is recorded. One extra stress draw per instance sets `u_2 := u_1^2`
(when admissible) so that `Z_v^*(0) = 1` on a branch of `v = (2,-1)`, the
case (5.7) claims not to need a test for; only `W_{(2,-1)}` and
`C_{3,(2,-1)}` are evaluated there. All other inputs (instances, `v`, `b`,
chains) are fixed lists, no randomness. Arm (real) and the two-way
comparison draw no randomness.

## 3. Quantities (fixed list, same for every instance)

- `W_v`: `v` in `(1,-1), (2,1), (1,2), (2,-1), (1,-2), (3,1), (3,-2)`.
- `C_{b,v}`: `b` in `3, 5` and `v` in `(1,0), (0,1), (1,1), (1,-1), (2,1),
  (1,2)`; plus `b = Y` (the instance's `Y` from `params_for_bits`) at
  `v = (1,0)`, the quotient the chain of Section 4.3 actually uses.
- `Omega(v)` of (3.9), Stage A `omega`, `Chain::from_endpoints`: endpoints
  `[0,1,4]` at `v = (1,0)` and `(1,-1)`, and `[0,1,4,9]` (Example 3.3) at
  `v = (1,0)`. These are algebraic identities of (3.9), compared whether or
  not the chain annihilates the points.

Paper clearing exponent per quantity: `e0 = h0 H_W^2 + (H_C + 2)^2 sum b_nu^2`
(Section 5.1) with `h0` the number of `W` factors, `h1` the number of `C`
factors, `H_W`, `H_C` the largest 1-norms of the indices in each class (at
least 1); for `Omega` the maximum over its terms. `K_paper = max(4 Y^2,
128 s^2 (e0 + 1))` with `s = 2` (5.2). `deg G` bound `60 s^2 e0` (5.1).

## 4. Records (JSONL, one line per instance and per quantity)

Per quantity: `e0`, `K_paper`, `bound_60s2e0`, `e_min` (smallest clearing
exponent with polynomial `G_e` within the truncation), `deg_G_at_emin`
(= `K_needed`), `deg_G_at_e0 = deg_G_at_emin + deg D (e0 - e_min)` (exact,
since `G_e = D^{e-e_min} G_{e_min}` and `D` is a polynomial of degree
`deg D`), `N_min = K_needed + 1` interpolation nodes, the specialised value,
the reference, `match`, `censored` with its bound, series length `K_max`.
Per instance: `Y^2` and `4Y^2`, `n`, `q`, the checks of items 1-4, the
Jacobian check, `(A, B)` and, from exact rational elimination of Lemma 6.1
for `h = 1` and `h = 2` (pivot-column solution with free columns zero, the
paper's "nonsingular minor, other unknowns zero" recipe), the `p`-adic
valuation `e_level` of the common denominator, `e_used = 2 g e_level` with
`2g` tables, `M0 = p^{e_used + 1}`, the Section-7 round trip at the
instance's field and `N = max N_min` (`N <= q - 1` is a requirement for
distinct nonzero nodes; `K_paper + 1` against `q - 1` is tabulated, not
run), and wall time. `e_level` is a property of one solution of the
linear system, not a proven minimum over all solutions (caveat).
Amendment 2026-12-21, before any panel data: `e_level := max(e_h1, e_h2)`
(the instance's `h` is not fixed at toy size; the larger valuation is the
conservative choice), `e_used = 2 g e_level`.

`D*`: the paper defines `D* = 2^(delta sqrt n)` as the bound of the digit
sizes (`H_C <= D*`, `H_W <= Y D*`, `K <= Y^2 D*`). This milestone evaluates
fixed small `(b, v)` quantities in the original lattice coordinates, so the
measured `K_needed`, `e_min` do not depend on `n` except through `Y`, and
the actual `D*` of the algorithm (indices after the base-`B` column change
of Section 4.3) is not computed here. Rule for the fit: fit `delta` only if
at least four distinct `n` are present **and** the fitted quantity depends
on `n`; five distinct `n` are present (15, 16, 17, 20, 22) but the quantity
does not (two distinct `Y`), so the preregistered output is the table, plus
one **descriptive, labelled non-`D*`** least-squares line of
`log2(K_needed(C_{Y,(1,0)}) / Y^2)` against `sqrt n` over the instances
where it is not censored, with the number of distinct `Y` stated. It is not
a measurement of `delta`.

## 5. Instrument and environment

`suite/src/cryptanalysis/zhang_degeneration.rs` (unit tests first),
`suite/examples/zhang_degeneration.rs`; crate `cryptanalysis-suite`,
`rustc 1.97.0`, `cargo build --release`, rayon over instances (scheduling
does not change a value). Truncation `K_max` (default 400) and
`e_scan` (default 3 times the larger of `e0` and 60, capped so the polynomial
degree stays below `K_max - 16`) are run parameters recorded per line.

## 6. Replay

```
cd suite
cargo run --release --example zhang_degeneration -- \
  --stage-a ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-a/results.jsonl \
  --seed-hex <master from stage-a/seeds.json> --kmax 400 --commit <head> \
  --out ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs6-degeneration/results.jsonl
```

Expected: identical lines except `wall_s`. A repeated deterministic run is a
plumbing check, not a noise estimate.

## 7. What a result licenses

A pass licenses only: on these toy instances, the degeneration of Section
5 as read here, the two-point interpolation (5.3), and the clearing
exponent `e` reproduce the Stage A values of the listed quantities
exactly. It does not measure the algorithm's `D*`, the node count of the
full pipeline, or any cost; it does not test Sections 6 and 8-10.

## 8. Amendments (2026-12-21, after the unit tests and a one-instance timing
scratch, before any panel data)

Scratch runs on `fp|bits=12|rep=0` (kmax 200) and `koblitz|a=0|m=19|rep=0`
(kmax 150 and 400) were made only to size the run and to find an
implementation bug (a constant `U = 1` in the Tate-equation check of the
runner, fixed); they are not evidence and their values are not used, the
panel is regenerated in full from the frozen manifest.

- Run parameter `kmax = 400` (series have 401 coefficients), `window = 16`.
  Scan limit of the clearing exponent: `e <= e0 + 3`.
- The Section 7 round trip uses `N_rt = (K_needed_max + 1) * 5/4` nodes where
  `K_needed_max + 1` coefficients are retained: the polynomial has a part
  above the retained degree that is not divisible by `p^e` (the situation of
  Example 7.1, so node values are not divisible although the retained
  coefficients are). Requirement for distinct nonzero nodes: `N_rt <= q - 1`.
  Because the panel's own `e_used` may be 0 (no division needed), the same
  mechanism is also run at `e = 1` and `e = 2` (moduli `p^2`, `p^3`) with at
  most 100 retained coefficients, recorded separately.
- The per-instance table also carries `K_paper + 1` against `q - 1`
  (tabulated, not run).

## 9. Post-data note (2026-12-22, after the `kmax = 400` panel run)

The `kmax = 400` run left 10 values censored (8 prime-field values that need
`K` of about 500, and `C_65(1,0)` on the two `m = 19` instances). Not
preregistered, and labelled supplementary in `RESULT.md`: the four
prime-field instances (cheap) were rerun with `--kmax 640 --only "fp|"` into
`results_fp_kmax640.jsonl`, same code and seeds, which resolves the 8
prime-field values. The `GF(2^m)` instances were not rerun at larger `kmax`;
`C_65(1,0)` stays censored. One replay of `koblitz|a=0|m=13|rep=3` was made
from the manifest (section 6) and compared with `jq` after deleting the
`wall_*` keys: identical.

## Editorial amendment (2026-12-22, main session, post-outcome, wording only)

Step 3 of the check list: the verb before "by Newton" was changed to "computed" to satisfy `tools/pcc/pcc.py lint-prose`. No criterion, quantity or threshold changed.
