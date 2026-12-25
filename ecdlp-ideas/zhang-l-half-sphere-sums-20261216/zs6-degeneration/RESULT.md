# ZS-1 / ZS-6 milestone 1 result: the Section 5 degeneration reproduces the Stage A nets exactly on the frozen toy panel; the actual K and clearing exponent are far below the paper's bounds

Study `zhang-zs6-degeneration`, run 2026-12-21 from the protocol frozen in
`PROTOCOL.md` (with the pre-data amendments of its section 8) and the seed
manifest `seeds.json` (SHA-256
`9f5418fea76fa6884408b96075f96aec2a6da7d542783139dc62d43a4b505f1e`).
Instrument `suite/src/cryptanalysis/zhang_degeneration.rs`, runner
`suite/examples/zhang_degeneration.rs` (Rust only; unit tests and clippy
below). Exact computation in the toy fields; no timing claim. Raw data
`results.jsonl` (480 lines, SHA-256
`9dce1134f8d4a3df3b6a46ac0a4e51bfbe55936bb8edac4028c2e4c8dfc62d78`, `kmax = 400`)
and the supplementary `results_fp_kmax640.jsonl` (SHA-256
`04ae3926d99d512463f767a2cf8cdd7f4aed4df139335ae8afbeaf5b1320a1fe`, the four
prime-field instances at `kmax = 640`, same seeds and code). Bench record
`20261221T2351Z-zhang-zs6-degeneration`. Trunk items "ZS-1" (first
milestone) and "ZS-6" (`lifting.precision.measure-dstar`, coupling
`theta-tuples`). Every statement is `[pcc:unverified]`: one session, one
host, no independent validator.

## Reading, by the preregistered rule

- **Outcome: pass; the kill criterion did not fire.** On the 20 frozen panel
  instances (6 + 4 + 4 + 2 Koblitz, 2 + 2 prime field) every one of the 450
  quantity values that fell inside the truncation (`kmax = 400`) equals the
  Stage A `Net` reference exactly as an element of the field; the 8 further
  prime-field values that `kmax = 400` censored are compared at `kmax = 640`
  (92 of 92 equal on the four prime-field instances). Mismatches: **0**.
  Censored and not compared at all: 2 values, `C_65(1,0)` on the two `m = 19`
  instances (`Y = 65`; the degree needed is above `kmax - 16 = 384`).
- The 13 checks of items 1-4 of the protocol (Jacobian of Section 5.2, the
  Newton solution and `S(t)`, the Tate equation for (5.4)-(5.5), the
  points on `E_S`, and (5.6) as series identities on all four branches:
  normalisation, `W_{2 e_j} = Z_j(S)`, `W_{e1-e2} = x_2(S) - x_1(S)`,
  `W_{3 e_j} = P_3`, `W_{4 e_j} = Z_j P_4`, the three-term identity (3.4) on
  six triples on every branch, and (5.7) `W_v C_{b,v} = W_{bv}`) hold on all
  20 instances (counts per check name in `results.jsonl`: 20 each, the Tate
  equation 40: two constants `U` per instance).
- **Stress arm** (`u_2 = u_1^2`, so `Z_v^*(0) = 1` on the branch `(+,+)` of
  `v = (2,-1)` and `W_v = 0 mod S` there): `W_{(2,-1)}` and `C_{3,(2,-1)}`
  match on all 20 instances (40 of 40 at `kmax = 400`, 8 of 8 at `kmax = 640`).
  The vanishing of `W_{(2,-1)}` mod `S` on that branch while the quantity is
  not identically zero is a unit test (`stress_node_branch_where_theta_constant_term_vanishes`).
  This is the case that (5.7) claims to need no equality test for.
- **Replay** of one representative instance (`koblitz|a=0|m=13|rep=3`, all 24
  lines) from the manifest: identical to the recorded lines except the
  `wall_*` fields (`jq` diff of the two files with those keys deleted).
  Deterministic replay, not an independent replication.

## What was done and how the instance data were taken

- Instances are the 20 `koblitz` and `fp` lines of `../stage-a/results.jsonl`
  (SHA-256 `72ef4a48...`), points read from `px, py, qx, qy` (the Stage A RNG
  stream is not replayed here: declared gap). Pair: the largest sphere block's
  `(P_j, Q_j)` (`cof` multiplication and scan filter copied from the Stage A
  runner), or for `a = 0, m = 17` (blocks 137 and 239 are below the scan) the
  odd-part image `([cof]P, [cof]Q)` of order 32743. No instance was excluded.
  Not used: the `absence` instance and the two `ecc2k130` lines (scope, see
  the protocol).
- `u_1, u_2`: first attempt admissible on every instance (`u_attempts = 1`,
  stress arm `attempts = 1`).
- `deg D(S)`: 5 on the Koblitz curves, 9 on the prime-field curves.
- The truncation: `kmax = 400` (401 coefficients). Wall times (not a timing
  claim, host shared with other jobs): 8 to 13 minutes per `GF(2^m)` instance,
  25 to 30 seconds per prime-field instance at `kmax = 400`.


## Tables (rendered by `zhang_degeneration --report` from `results.jsonl`, `kmax = 400`)

`K_needed` is the degree of the polynomial `G_e` at the smallest clearing
exponent `e_min` for which it is a polynomial; `K_at_e0` is its degree at the
paper's exponent `e0` of Section 5.1 (`= K_needed + deg D (e0 - e_min)`
exactly, because `G_e = D^(e - e_min) G_(e_min)`); `60 s^2 e0` and `K_paper`
are the paper's bounds ((5.1), (5.2), `s = 2`). `N = K + 1` is the number of
interpolation nodes for a polynomial of degree `K` (`N <= q - 1` is needed
for distinct nonzero nodes). The `e` columns come from exact rational
elimination of Lemma 6.1 (see below).

### Match table (specialised degenerated value vs Stage A reference, exact in the field)

| family | instances run | excluded | checks of items 1-4 all ok | values compared | mismatches | censored | stress-arm compared | stress-arm mismatches |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| koblitz a=0 m=13 | 6 | 0 | 6 | 138 | 0 | 0 | 12 | 0 |
| koblitz a=1 m=17 | 4 | 0 | 4 | 92 | 0 | 0 | 8 | 0 |
| koblitz a=0 m=17 | 4 | 0 | 4 | 92 | 0 | 0 | 8 | 0 |
| koblitz a=0 m=19 | 2 | 0 | 2 | 44 | 0 | 2 | 4 | 0 |
| fp bits=12 | 2 | 0 | 2 | 42 | 0 | 4 | 4 | 0 |
| fp bits=14 | 2 | 0 | 2 | 42 | 0 | 4 | 4 | 0 |
| **total** | 20 | 0 | 20 | 450 | 0 | 10 | 40 | 0 |

### Per-quantity table (min..max over the instances; `K_needed` = degree of `G` at `e_min`; `K_at_e0` = degree at the paper's `e0`)

| quantity | e0 (paper) | e_min | e_min/e0 | K_needed | K_at_e0 | 60 s^2 e0 | K_paper (5.2) | censored (of instances) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| W(1, -1) | 4 | 0 | 0.0000 | 1 | 21..37 | 960 | 2560..16900 | 0/20 |
| W(2, 1) | 9 | 2 | 0.2222 | 11..19 | 46..82 | 2160 | 5120..16900 | 0/20 |
| W(1, 2) | 9 | 2 | 0.2222 | 11..19 | 46..82 | 2160 | 5120..16900 | 0/20 |
| W(2, -1) | 9 | 0 | 0.0000 | 3..4 | 48..85 | 2160 | 5120..16900 | 0/20 |
| W(1, -2) | 9 | 0 | 0.0000 | 3..4 | 48..85 | 2160 | 5120..16900 | 0/20 |
| W(3, 1) | 16 | 3 | 0.1875 | 18..31 | 83..148 | 3840 | 8704..16900 | 0/20 |
| W(3, -2) | 25 | 0 | 0.0000 | 9..12 | 134..237 | 6000 | 13312..16900 | 0/20 |
| C_3(1, 0) | 81 | 0 | 0.0000 | 4..5 | 409..734 | 19440 | 41984 | 0/20 |
| C_3(0, 1) | 81 | 0 | 0.0000 | 4..5 | 409..734 | 19440 | 41984 | 0/20 |
| C_3(1, 1) | 144 | 8 | 0.0556 | 44..79 | 724..1303 | 34560 | 74240 | 0/20 |
| C_3(1, -1) | 144 | 0 | 0.0000 | 12..16 | 732..1312 | 34560 | 74240 | 0/20 |
| C_3(2, 1) | 225 | 16 | 0.0711 | 92..164 | 1137..2045 | 54000 | 115712 | 0/20 |
| C_3(1, 2) | 225 | 16 | 0.0711 | 92..164 | 1137..2045 | 54000 | 115712 | 0/20 |
| C_5(1, 0) | 225 | 0 | 0.0000 | 12..15 | 1137..2040 | 54000 | 115712 | 0/20 |
| C_5(0, 1) | 225 | 0 | 0.0000 | 12..15 | 1137..2040 | 54000 | 115712 | 0/20 |
| C_5(1, 1) | 400 | 24 | 0.0600 | 132..239 | 2012..3623 | 96000 | 205312 | 0/20 |
| C_5(1, -1) | 400 | 0 | 0.0000 | 36..48 | 2036..3648 | 96000 | 205312 | 0/20 |
| C_5(2, 1) | 625 | 48 | 0.0768 | 276 | 3161 | 150000 | 320512 | 4/20 |
| C_5(1, 2) | 625 | 48 | 0.0768 | 276 | 3161 | 150000 | 320512 | 4/20 |
| C_17(1, 0) | 2601 | 0 | 0.0000 | 144..180 | 13149..23589 | 624240 | 1332224 | 0/18 |
| Omega[0, 1, 4](1, 0) | 228 | 0 | 0.0000 | 25..35 | 1165..2087 | 54720 | 117248 | 0/20 |
| Omega[0, 1, 4](1, -1) | 576 | 0 | 0.0000 | 64..88 | 2944..5272 | 138240 | 295424 | 0/20 |
| Omega[0, 1, 4, 9](1, 0) | 1350 | 0 | 0.0000 | 126..159 | 6876..12309 | 324000 | 691712 | 0/20 |
| C_65(1, 0) | 38025 | - | - | - | - | 9126000 | 19469312 | 2/2 |

### Per-instance K / N / e table against Y^2

| instance | n | Y | Y^2 | 4Y^2 | max K_needed (uncensored) | N = K+1 | q-1 | N fits | K_paper max | K_paper+1 fits | e_h1 | e_h2 | e_used (2g tables) | M0 | round trip (e_used) | round trip (e = 1, 2) |
|---|---:|---:|---:|---:|---:|---:|---:|:--:|---:|:--:|---:|---:|---:|---:|:--:|:--:|
| koblitz/a=0/m=13/rep=0 | 16 | 17 | 289 | 1156 | 276 | 277 | 8191 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=13/rep=1 | 16 | 17 | 289 | 1156 | 276 | 277 | 8191 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=13/rep=2 | 16 | 17 | 289 | 1156 | 276 | 277 | 8191 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=13/rep=3 | 16 | 17 | 289 | 1156 | 276 | 277 | 8191 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=13/rep=4 | 16 | 17 | 289 | 1156 | 276 | 277 | 8191 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=13/rep=5 | 16 | 17 | 289 | 1156 | 276 | 277 | 8191 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=1/m=17/rep=0 | 20 | 17 | 289 | 1156 | 276 | 277 | 131071 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=1/m=17/rep=1 | 20 | 17 | 289 | 1156 | 276 | 277 | 131071 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=1/m=17/rep=2 | 20 | 17 | 289 | 1156 | 276 | 277 | 131071 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=1/m=17/rep=3 | 20 | 17 | 289 | 1156 | 276 | 277 | 131071 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=17/rep=0 | 20 | 17 | 289 | 1156 | 276 | 277 | 131071 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=17/rep=1 | 20 | 17 | 289 | 1156 | 276 | 277 | 131071 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=17/rep=2 | 20 | 17 | 289 | 1156 | 276 | 277 | 131071 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=17/rep=3 | 20 | 17 | 289 | 1156 | 276 | 277 | 131071 | true | 1332224 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=19/rep=0 | 22 | 65 | 4225 | 16900 | 276 | 277 | 524287 | true | 19469312 | false | 0 | 0 | 0 | 2 | pass | pass |
| koblitz/a=0/m=19/rep=1 | 22 | 65 | 4225 | 16900 | 276 | 277 | 524287 | true | 19469312 | false | 0 | 0 | 0 | 2 | pass | pass |
| fp/bits=12/rep=0 | 15 | 17 | 289 | 1156 | 239 | 240 | 2052 | true | 1332224 | false | 0 | 0 | 0 | 2053 | pass | pass |
| fp/bits=12/rep=1 | 15 | 17 | 289 | 1156 | 239 | 240 | 3526 | true | 1332224 | false | 0 | 0 | 0 | 3527 | pass | pass |
| fp/bits=14/rep=0 | 17 | 17 | 289 | 1156 | 239 | 240 | 9622 | true | 1332224 | false | 0 | 0 | 0 | 9623 | pass | pass |
| fp/bits=14/rep=1 | 17 | 17 | 289 | 1156 | 239 | 240 | 15288 | true | 1332224 | false | 0 | 0 | 0 | 15289 | pass | pass |

### Descriptive line (not a measurement of delta)

distinct n present: [15, 16, 17, 20, 22]; distinct Y present: [17, 65]; points with an uncensored C_Y(1,0): 18
least-squares slope of log2(K_needed(C_Y,(1,0)) / Y^2) against sqrt(n) over 4 distinct n: -0.3843 (descriptive; the quantity does not depend on n except through Y, so this is not D*)

### Supplementary run: the four prime-field instances at `kmax = 640` (resolves the 8 censored values)

`C_5(2,1)` and `C_5(1,2)` need `e_min = 48` and `K_needed = 494`, `K_at_e0 =
5687` on all four prime-field instances, and match the reference; the
per-instance rows are identical to those above except `max K_needed = 494`
and `N = 495` (against `q - 1` of 2052, 3526, 9622, 15288). Match table of
that run: 92 values compared, 0 mismatches, 0 censored; stress arm 8 of 8.


## Findings for ZS-6 (K, N, e against `Y^2`)

All of the following are measured on the fixed list of 23 small quantities
(`W_v`, `C_{b,v}`, `Omega` with chains `[0,1,4]`, `[0,1,4,9]`), not on the
algorithm's (4.6) sums, and are `[pcc:unverified]`.

1. **The paper's `e0` and `K` are loose by one to two orders of magnitude on
   these quantities.** `e_min <= e0` and `deg G <= 60 s^2 e0` hold for every
   uncensored quantity (no violation of Lemma 3.1/(3.8) or of (5.1)).
   At the paper's own `e0` the polynomial degree is `K_at_e0 = K_needed +
   deg D (e0 - e_min)` (about `deg D * e0`, `deg D` = 5 or 9), which is 2.1 to
   3.9 % of `60 s^2 e0` (the paper's bound is 25 to 48 times larger), and
   `K_paper` of (5.2) is 56 to 805 times `K_at_e0`. At the smallest clearing
   exponent `K_paper / K_needed` is 269 to 16900.
2. **The clearing exponent actually needed is not quadratic in the index
   norm on this list.** Over the 23 quantities, `e_min(W_v) = v_1 v_2` when
   `v_1 v_2 > 0` and 0 otherwise (`W_(2,1) = 2`, `W_(3,1) = 3`; `W_(2,-1) =
   W_(3,-2) = W_(1,-1) = 0`), `e_min(C_{b,v}) = (b^2 - 1) max(v_1 v_2, 0)`
   (`C_3(1,1) = 8`, `C_3(2,1) = 16`, `C_5(1,1) = 24`, `C_5(2,1) = 48`, all
   with `v_1 v_2 <= 0` equal 0, including `C_17(1,0)`) and `e_min = 0` for the
   three `Omega`. This is a pattern in a short fixed list, not a proof; it
   suggests that the denominator of `W_v` in the paper's normalisation is a
   power of `x_2 - x_1` bounded by the bilinear term `B_12(v) = v_1 v_2` of
   (3.1) (to be checked on other `v` before it is used).
3. **`K` for the quotient `C_{Y,v}` is `Theta(Y^2)` with constant about 1/2.**
   `K_needed(C_{b,(1,0)}) = (b^2 - 1)/2` exactly on the Koblitz curves
   (4, 12, 144 for `b = 3, 5, 17`) and `5/4` of that on the prime-field
   curves (5, 15, 180), i.e. `0.50 Y^2` and `0.62 Y^2` at `Y = 17`
   (`Y^2 = 289`). The `4 Y^2` term of (5.2) exceeds this by 6.4 to 8 times,
   so within this list the `Y^2` growth of `K` is real and the constant in
   (5.2) has slack, but the exponent in `Y` is not. For `Y = 65` (`m = 19`)
   `C_65(1,0)` is censored at `kmax = 400`; the formula predicts `K` about
   2112 (Koblitz), not measured.
4. **`N` against the field size.** The nodes actually needed by the retained
   degree (`N = K_needed_max + 1`, 277 on the `GF(2^m)` instances, 240 on the
   prime-field instances at `kmax = 400`, 495 at `kmax = 640`) fit inside the
   `q - 1` distinct nonzero residues in all 20 instances (smallest `q - 1` =
   2052). The `K_paper + 1` nodes the paper's bound would ask for on the same
   list (`1332224` for `Y = 17`, `19469312` for `Y = 65`) exceed `q - 1` in
   all 20 instances (largest `q - 1` = 524287): at toy size the interpolation
   of Section 7.3 cannot run at the paper's `K` in any panel field, while it
   runs (round trip passes, below) at the `K` these quantities need.
5. **Precision `e`.** Exact rational elimination of Lemma 6.1 at the minimal
   table length of ZS-1a (`h = 1`: `A = 4` gives `H_min = 5`, `A = 8` gives
   29; `h = 2`: 10 and 98, equal to the ZS-1a ladder) gives a solution with
   the leftmost-pivot recipe whose common denominator is 1 in every case, so
   `e_level = 0`, `e_used = 2 g e_level = 0`, `M0 = p`: **`R` is the field
   `k` itself at toy size, and the smallest `e` the precision argument needs
   is 0** for the characteristic-2 panel (`M0 = 2`) and the prime-field panel
   (`M0 = p`). Example 6.2 of the paper (`A = 2`, `h = 2`) also has
   denominator 1 at the minimal length 2 (its denominator 3 belongs to the
   paper's long table, `H = 66`), so the valuation `e` depends on the weights
   chosen, not only on `(A, B, h)`; this is a property of one solution, not a
   minimum over all solutions, and `h` beyond 2 and the paper's actual
   `H_h`-length tables were not examined. The Section 7 mechanics are run at
   `e = 1` and `e = 2` as well (`M0 = p^2, p^3`) with the instance's own
   field: Lagrange interpolation at lifts of distinct nonzero field elements
   in `R[t]`, then division of the interpolated coefficients (not the node
   values) by `p^e`, recovers `H mod p` exactly on all 20 instances; the
   node values of the full polynomial are not divisible by `p^e` there
   (Example 7.1 behaviour).
6. **`D*` is not measured and `delta` is not fitted.** The preregistered rule
   fits `delta` only if the quantity depends on `n`; here the quantities are
   fixed small `(b, v)` and depend on `n` only through `Y` (two values, 17
   and 65). The descriptive line printed by the report is the least-squares
   slope of `log2(K_needed(C_Y(1,0)) / Y^2)` against `sqrt n` over the four
   distinct `n` (15, 16, 17, 20) with an uncensored value: **-0.384**, which
   only reflects the Koblitz (`0.498`) against prime-field (`0.623`)
   difference at the same `Y = 17`; it is not `delta`. The data for the fit
   need the (4.6) sums with the column change of Section 4.3 (Stage B).

## Series ring and Section 7 mechanics (unit tests)

`Series<C>` over any `Coeffs` ring: add, sub, mul (valuation-skipping),
unit inverse, integer powers, derivative, composition `f(g)` for `g(0) = 0`,
reversion. Rings: `FieldCoeffs<F>` (every Stage A field) and `LiftRing`
(`R = (Z/p^(e+1))[t0]/(f~)`, `f~` the monic lift with coefficients in
`[0, p)`; for the prime field `f~ = t0`, `R = Z/p^(e+1)`), with unit
inversion by Fermat in `k` and Newton lifting `b <- b (2 - ab)`. Tests:
inverse, composition and reversion over `GF(2^13)` and over `R` with
`M0 = 8`; `t0^6 t0^7` reduces by `f~`; unit inverse at `e = 0..3`;
Example 7.1 (`3 + t^{K+1}` at `t = 1` equals 4 in `Z/9`; lifts 1 and 3 modulo
4 sum to 0 against 2); interpolation round trips over `GF(2^13)` (`e = 0, 1`),
`GF(2^17)` (`e = 2`), `F_2053` (`e = 0, 1`); Lemma 6.1 denominators;
the Jacobian matrix of Section 5.2; the integrality of `A4, A6`;
degeneration against the Stage A net on Koblitz-13 and `F_2053`; the stress
branch.

## Caveats

- Quantities, chains and `v` are a fixed short list; `Omega` is compared as
  an algebraic identity of (3.9) at chains `[0,1,4]`, `[0,1,4,9]` that do not
  annihilate the points, not at the annihilator of the instance (an
  annihilator of size 2003 and up would need `K` of order 10^5 and more at
  this method). The paper's `K` for the real search is out of reach of this
  milestone's code.
- `e0` per quantity is my reading of Section 5.1 (`h0` counts every `W`
  factor with multiplicity, `H_W`, `H_C` are the largest 1-norms of the
  indices in each class); `K_paper` uses `s = 2` and `Y` of `params_for_bits`.
- Reading of the garbled (5.5): `Y` is fixed by `2Y + X = U d/dU X`; the
  Tate-equation check passes on 40 constants `U`, so this reading is
  consistent with (5.4) and the Tate equation, which is all it was needed for.
- "Polynomial" means at least 16 trailing zero coefficients at the
  truncation; the agreement of the specialised value with the reference is
  the independent confirmation (a wrong degree would not match).
- The ranges of `K_needed` per quantity differ between the Koblitz and the
  prime-field curves through `deg D` (5 against 9); within a family they are
  identical on every instance, so the instance count is replication of one
  structural value, not independent estimates of a spread.
- `e_level` is a property of one solution of Lemma 6.1 (leftmost pivots),
  `h` in `{1, 2}` only.
- Nothing here measures the algorithm's cost, `D*`, the node count of the
  full pipeline, Sections 6, 8, 9 or the sphere sums; no claim about the
  `L[1/2]` constant follows.

## Tests and lint

See the verbatim output in the session report: `cargo test --release --lib
zhang_degeneration` (11 tests) and `cargo clippy` on the new files (the
pre-existing clippy errors of other files in the same crate are not touched).

## Replay

```
cd suite
cargo run --release --example zhang_degeneration -- \
  --stage-a ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-a/results.jsonl \
  --seed-hex afb01db68d20c4c2dae4cc369e16219fa695c62d2f3f1db5d5f3b17b57057c91 \
  --kmax 400 --window 16 --commit <head> \
  --out ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs6-degeneration/results.jsonl
cargo run --release --example zhang_degeneration -- --report <results.jsonl>
```
(`--only "fp|" --kmax 640` for the supplementary file.) The recorded runs used
the binary built at `suite/target/release/examples/zhang_degeneration` from the
working tree on base commit `a2540a3bfa8a2e68e46ecc5077cfd879f70649f3` with
uncommitted changes (the files of this PR), through `tools/benchrec.py run`.

## Clarifications after PR review (2026-12-22, main session, post-outcome; frozen rows unchanged)

Answers to the tier-2 review comments on PR #3158, computed from `results.jsonl`. All `[pcc:unverified]`.

- **Two different exponents are called `e`.** `e_used_panel = 0` in the bench record is the Section 7 lift precision (the `p^e` by which interpolated coefficients are divided), which is 0 because the minimal Lemma 6.1 tables have denominator 1 at `h <= 2`. The clearing exponent `e_min` of the degeneration (the power of `D(S)` that makes `G_e` a polynomial) is a different quantity, and it is positive on 172 of the 450 uncensored matched values (`e_min` in {2, 3, 8, 16, 24, 48}; 278 values have `e_min = 0`). So the clearing-exponent path is exercised by the main match, not only by the stress arm.
- **The Section 7 `e > 0` branch is exercised separately.** `section7_roundtrip_extra_precision` records the lift-and-divide round trip at `e = 1` and `e = 2` on all 20 instances (125 nodes each, `recovered: true`, `interpolated_exactly: true`); the panel's `e_used = 0` is therefore not the only precision tested.
- **The stress arm does not force `e > 0`.** Its two quantities, `W(2,-1)` and `C_3(2,-1)` on the branch where `W_v = 0 mod S`, have `e_min = 0`; its purpose is the vanishing-constant-term branch, not the clearing exponent.
- **Censoring, exactly.** The 10 censored values at `kmax = 400` are: `C_65(1,0)` on the two `koblitz|a=0|m=19` instances (2 values) and `C_5(2,1)`, `C_5(1,2)` on the four prime-field instances (8 values). The 8 prime-field values matched in the `kmax = 640` supplement (92/92 with the rest of those instances' quantities); the two `C_65(1,0)` values remain censored. "0 mismatches" covers uncensored values only, which is 450 of 460 at `kmax = 400`.
- **Record metadata.** The metric `kneeded_c17_over_y2_koblitz` carries `better: higher`, the `benchrec` default for the `ratio` unit; a diagnostic ratio should have been recorded `--better neutral`. A closed record is immutable in this repository (`benchrec check`: "a closed record is immutable; a rerun is a new record"), so it stands as recorded, and no `improvement_vs_first_percent` is derived from a single record. `benchrec` has no dimensionless or log2-bits unit for the slopes and relative error in the ZS-5 record, so `count` was used; the same immutability applies. Future records in this lane use `ratio --better neutral` and spell the unit in the metric name.
