# `ic hec` functional matrix on the final binary; local development checks, 2026-12-03–04

Workspace goal item 31: every model across the genera it takes in 2–32,
each cell verified or skipped with its reason, and a fix for what failed or
was unreasonably slow. These are not benchmark records. They are single
runs on one 4-core x86_64 cloud container, with no isolation; timings are
for orientation only, and some of the study's ran beside builds.
`[pcc:unverified]`

> **Source regression (blocker).** The matrix below ran on binary
> `ca-ic-Z`, built from the `ic hec` CLI source as it stood at commit
> `ff0efbcb6`. A later bad merge (`a8633ee79`, shipped to `main` via PR
> #2252) dropped most of that source — `--order-from`, the item-1..10
> behaviours and the deficit walk — while keeping the tests that need it,
> so `main` (and this branch) can no longer rebuild `ca-ic-Z` and the
> `ic hec` test suite is red. Fixing it needs an owner decision on the
> solver architecture. See [`REGRESSION.md`](REGRESSION.md). The evidence
> and the "What changed" history below describe `ca-ic-Z` as it was built
> and run; they are not claims about the current committed source.

## What changed

Commit `370ced6ca`:

1. **`--order-from auto` skips hopeless BSGS order searches.** BSGS in the
   interval `[lo, hi]` that the cheap point counts leave ends with one
   candidate only if the lcm `L` of the class orders it samples is above
   half the width, and `L` divides `#Jac`, which is near `q^g`. At small
   `q` and large `g` the width is far above that (`10^5·q^g` over `F_3` at
   genus 13), and every random draw spent 3–7 s before ending ambiguous.
   `auto` now skips the search, before counting, when the predicted width
   is above `2·q^g`; `--order-from bsgs` still runs it.
2. **BSGS is capped by field products as well as group operations.** A
   group operation costs `c_J` field products: about 100 on a genus-2
   hyperelliptic curve, 47 000 on a genus-5 trigonal one. The `2^21`
   operations cap alone let trigonal searches run 68 s (`F_211`) and more
   than 300 s (`F_409`). Both sources now skip the search above `2^31`
   predicted products (operations times `c_J`, measured on 64 additions).
3. **The time a report left out is reported.**
   - `run` (and sweep rows): `seconds_prepare` (the curve, its order by
     counting or BSGS, the instance), `discarded_draws` (each refused
     random draw: seed, reason, seconds) and `seconds_with_draws`. The text
     output prints them. `seconds_total` covers only the reported draw's
     run, so the 189 s of the superelliptic `m = 4` genus-9 cell did not
     show.
   - A random curve whose counted order lacks a large prime factor is drawn
     again before the run, up to 32 times; its description now says how
     many draws there were and how long they took.
   - The ambiguous-BSGS note gives the counts used, the width, the
     operations and the seconds.

Commit `b1e77865a`, after the first pass of the matrix on `370ced6ca`
(`out-pass1/`), whose trigonal genus 23–32 sweep ran out its 20-minute
limit after two cells:

4. **Index calculus refuses a bound predicted above `--max-seconds`**, as
   rho already did. The plan priced a group addition at `40g²` products,
   the hyperelliptic engines' cost; on the ideal engine (trigonal and
   superelliptic curves) it is about `1650g²`. `run` now prices the
   automatic bound's plan with the curve's measured `c_J` and time per
   addition (`plan.predicted`; `inspect` reports it as `ic_prediction`)
   and refuses above `--max-seconds` (3600 s by default) unless `--force`;
   a sweep skips the cell with the reason. `prediction.py` checks the
   prediction against the measured cells (`prediction.md`).

Commit `50d91a85e`, after the matrix, which showed small cells spending
most of their time counting points (trigonal genus 3 over `F_103`: 15.4 s
of preparation, nine curve draws, before a 0.7 s run):

5. **Points over `F_{p^d}` are counted on coefficient slices, with the
   power test by a norm.** Each `x` of `F_{q^d}` cost a Horner evaluation
   and an exponentiation of `d·log₂ q` bits on allocated polynomials. Over
   a prime field the count now works on coefficient slices of `F_{p^d}`
   with per-task scratch and tests `y^m = c` by the norm to `F_{p^k}` (`k`
   the order of `p` modulo `gcd(m, p^d − 1)`, usually 1, where a table of
   powers in `F_p` decides). The work estimate and the cap are unchanged,
   so the same curves are counted. `counting.py` compares the two binaries
   on every curve the gate study counted (`counting.md`), one after the
   other on each curve, with three sweeps running beside them. All 114
   curves (the gate's 106 and eight hyperelliptic curves over `F_2`, the
   characteristic-2 path) have the same order and order source on both.
   The 112 counted ones took 680.5 s before and 198.4 s after; without the
   C3,4 and plane-quartic curves, whose engines count with their own code
   and serve as controls (83.1 s and 83.9 s), 597.4 s and 114.5 s. The
   largest gains are on the curves that dominated: `y⁴ = f₃` over `F_103`
   71.7 s to 6.5 s, trigonal genus 3 over `F_103` 19.9 s to 2.1 s,
   hyperelliptic genus 3 over `F_101` 38.7 s to 3.9 s.

Commit `d33811905`:

6. **C3,4 points are counted by Frobenius orbits, in parallel.** The C3,4
   engine counted `#C(F_{q^d})` by solving the cubic in `y` at every `x`
   of `F_{q^d}`. For `d ≤ 3` it now counts the rational `x` and, once per
   Frobenius orbit, the monic irreducibles of degree `d` over `F_q` (each
   orbit stands for `d` values of `x`), both in parallel; the work
   estimate and the cap are unchanged. On `hec inspect --model c34
   --order-from auto`, two runs per binary one after the other
   (`c34-counting.txt`, the matrix sweeps running beside them): `F_13`
   3.37 s and 3.37 s before, 1.14 s and 1.06 s after; `F_37` 59.0 s and
   59.0 s before, 12.3 s and 13.3 s after; the same orders. The test
   `orbit_counts_match_the_count_by_x` compares the two counts over
   `F_13`, `F_17` and `F_4` for `d = 1, 2, 3`.

Commit `a140355f4`, after the superelliptic `m = 4` genus-30 cell had run
for 75 minutes (4473 s): its first curve draw (seed 1), predicted at about
a minute, ran for 3330 s before it was refused (`discarded_draws`), and the
second (seed 2) for 1143 s:

7. **Random classes are drawn from enough places.** A random class was a
   sum of places over irreducibles of degree at most 2 (3 on the
   hyperelliptic engine). Over `F_3` those are six irreducibles and a
   handful of places, and they can generate a small subgroup: on the
   seed-1 curve (`y⁴ = f₂₁` over `F_3`) the drawn classes reduced to
   degree 2 and their chain `x_{i+2} = x_{i+1} + x_i` cycled through
   degrees 2, 2, 4. So the `c_J` calibration timed additions of 179 µs,
   where a relation-walk step on classes of mean degree 29 takes 4.0 ms
   (`class-draws.txt`: `examples/hec_class_draws.rs` on that curve; with
   places of degree `≤ 6` the drawn classes have degree 25 and 28 and the
   chain 6.9 ms per addition). The same draws feed the BSGS order search
   and the planting checks. The place degree is now the smallest `d ≥ base`
   with at least `2g + 32` monic irreducibles of degree `≤ d`, at most
   `max(base, g)`; large fields keep the base. On that curve
   (`g30-seed1/`: `hec inspect --model superelliptic --m 4 --genus 30
   --seed 1`, one run per binary on the loaded container) `c_J` went from
   29 364 to 2.78 million products and the prediction from 75.9 s to
   34.0 min. On the 156 verified cells of `out-pass1/` and `out/`
   (`prediction.py ca-ic-Q --after ca-ic-R`, `prediction.md`) no `c_J`
   moved by more than a factor of 2 and no order source changed: their
   classes were generic already. The test
   `random_classes_over_small_fields_are_generic` draws on
   `y⁴ = F(x)`, `deg F = 11` over `F_3` (genus 15), with the degree-2 draw
   as its control (mean chain degree below 6 against at least 12).

Commit `430d91943`, after the superelliptic genus-11 cell ran for 75 minutes
without finishing:

8. **The `n = 2` superelliptic shapes run on the hyperelliptic engine.**
   `superelliptic --genus g` takes the smallest `m ≥ 3` with a coprime
   `(m − 1)(n − 1) = 2g`, and at genus 2, 5, 8, 11, 17, 23 and 29 that is
   `n = 2`: `y^(2g+1) = x² + bx + c`. The ideal engine works on it with
   `(2g+1) × (2g+1)` Hermite forms over `F_q[x]` (`c_J` 11.6 million
   products at genus 8, 51.7 million at genus 11: 0.19 s per addition), so
   genus 8 was refused at a predicted 7.6 days and genus 11 spent 75
   minutes in curve draws whose relation lattices gave too small a
   subgroup. The curve is `X² = Y^(2g+1) − c′` (`X = x + b/2`, `Y = y`,
   `c′ = c − b²/4`), hyperelliptic of the same genus, and in odd
   characteristic the random, custom and Jacobi-sum sources now build that
   model on the hyperelliptic engine; the report keeps `m` and `deg_f`,
   adds `shape.engine`, and targets are `(u(Y), v(Y))` on the hyperelliptic
   model. Tests: the two models count the same points over `F_{q^d}`,
   `d ≤ g` (`F_11`, `F_13`, `F_7`, with `b ≠ 0`); genus 5 is solved on the
   new engine; genus 8 is solved; `instance` → `run --d1 --d2` recovers
   the planted logarithm. `route.py` (`route.md`, `route/`; default
   options, seed 1, one run after another beside the matrix) ran the
   default shape on `ca-ic-R` and on the final binary `ca-ic-U`, on the
   same curves and subgroups: genus 2, `y⁵ = x² + 444` over `F_641`, 3.97 s
   on the ideal engine (`c_J` 34 837) and 0.34 s on the hyperelliptic one
   (`c_J` 95); genus 5 over `F_23`, 60.1 s and 0.20 s (`c_J` 1.5 million and
   667); genus 8 over `F_239` refused at a predicted 8.3 days on the ideal
   engine and solved in 691.6 s (item 9). Genus 11, 17, 23 and 29 (random
   curves over `F_5` and `F_3`, orders from the relation lattice) are
   solved in 1.3 s, 1.6 s, 1.7 s and 7.5 s; before, the matrix's genus-11
   cell ran for 75 minutes without finishing.

Commits `dc9ba3ec4` and `a1a94fc0e`, after the route's genus-8 run failed
on `ca-ic-S` (`route/after-g8-ca-ic-S-failed.json`, `route-ca-ic-S.md`):

9. **The plan counts the places of every curve, and the trial budget
   follows the plan.** With a known order the plan took one place per
   monic irreducible. The genus-8 `n = 2` shape from Jacobi sums,
   `X² = Y¹⁷ + 182` over `F_239` (`17 | p − 1`), has 172 places of degree
   1, and a walk divisor splits into them ten times less often than
   planned (`2.4·10⁻⁶` on the counted places, `2.65·10⁻⁶` measured,
   `2.5·10⁻⁵` planned). The run took `B = 1` (`B = 2` has 28 680 places,
   above `--fb-cap` 12 000) at a predicted 86 s and spent its 20 million
   trials on 53 of the 110 relations, in 304 s. `run` and `inspect` now
   count the places with a known order too, as the relation-lattice plan
   did, up to the bound the plan on the estimate chooses
   (`plan.places_by_degree`, `inspect`'s `plan_places_by_degree`), and
   unless `--max-trials` is given the relation search's budget is three
   times the plan's predicted relation trials when that is above 20
   million (`plan.trial_budget`, with a note). On that curve the plan
   predicts 4.6·10⁷ trials and 11.0 min, and the run is verified after
   4.5·10⁷ trials in 691.6 s (`route/after-g8.json`). A first version
   (`dc9ba3ec4`, `ca-ic-T`) counted up to the largest bound the cap admits;
   on the plane-quartic and C3,4 cells over `F_103` the 5383 places of
   degree 2, which their runs at `B = 1` do not use, took longer than the
   runs (0.37 s and 0.46 s on `ca-ic-S`, 1.70 s and 1.20 s on `ca-ic-T`,
   in the matrix's quartic sweep; `place-count/`). The test `known_order_plans_count_places_and_size_the_trial_budget`
   checks the count and the prediction on that curve, and the budget on a
   genus-3 run held to 100 trials (it fails) and raised by the plan (it is
   solved).

Commits `0ea64b285` and `613a16fd7`, after the trigonal genus-30 cell of
the matrix was refused at a predicted 13.6 h:

10. **The line family is drawn as a coupon collector, and a rank-deficient
    relation lattice is closed with walk relations.** The plan chose line
    relations only when their family held at least twice the relations
    needed, and priced them at `relations / lines-per-trial`. The trigonal
    genus-30 cell over `F_5` (`B = 5`, 833 places, order from the relation
    lattice) has about 1154 expected smooth lines against 589 relations, so
    it fell below twice and the plan priced its order phase on the walk,
    4.4 ms per addition: predicted 13.6 h, refused. The run takes lines
    there whatever the DLP's relations. Now the plan draws the family as a
    coupon collector — `k` distinct lines from a family of about `c` smooth
    ones at `lp` per trial take `(c/lp)·ln(c/(c − k))` trials — and uses
    lines when the relations needed are at most 80% of the family
    (`line_family_trials`, `plan-UV/`, 30 of 161 cells change, the 7 that
    were refused predicted at 6–24 min). Even so the lines of a curve can
    span a sublattice of lower rank: on trigonal and superelliptic `m = 3`
    curves over `F_5` they stay one to eight relations short of full rank
    whatever their number (superelliptic `m = 3` genus 21: rank 728 of 736
    core places over 825 relations, 786 of 787 over 1241). The order phase
    used to fill a quarter of the base each round, lines first and the walk
    once they stalled, filling hundreds of walk relations; genus 21 filled
    816 in 448 s of a 569 s run. The row selection now reports the rank it
    reached, and once the lines have stalled, or more did not halve the
    deficit `d`, each round takes `d + 8` walk relations and no further
    lines; genus 21 closes with about 30, the order phase 162 s of a 183 s
    run, and superelliptic `m = 3` genus 25 solves in 384 s; the trigonal
    genus-30 cell of the matrix, refused at a predicted 13.6 h before, is
    verified in 877 s (`lattice-rank/`, `out-final/trigonal-28-32.stderr`).
    This also repaired what the old fallback papered over: genus 5 over
    `F_13` seed 5 at bound 1 (14 places) was declared a lattice failure and
    retried at a larger bound; the one-place deficit is walked, so
    `--bound 1` now solves, and a plan counting the places prefers bound 2
    outright. `group.order_phase` reports `rank_deficits` and
    `deficit_walk_relations`; the fallback stays for a budget too small to
    close the deficit. Tests:
    `line_family_draws_repeat_and_the_walk_fills_the_rest`,
    `independent_rows_report_the_rank_reached`,
    `a_rank_deficient_relation_lattice_is_closed_with_walk_relations`.

## The matrix

`matrix.sh FINAL=1` ran the sweep over every model and the genera it takes
in 2–32 on the final binary (`ca-ic-Z`, item 10), in three lanes with a
four-hour `timeout` per sweep; `python3 matrix_table.py out-final
out-before --previous out-U` writes the full per-cell table to `matrix.md`
and `matrix.json`. Across the fifteen sweeps **132 cells verify, 39 skip
with their reason, and none fail**; the one gap is the superelliptic
default shape at genus 28, below.

| sweep: command | exit | wall s | cells | ok | skip | fail |
|:--|--:|--:|--:|--:|--:|--:|
| `sweep --models hyperelliptic --genera 2..32` | 0 | 162.3 | 31 | 31 | 0 | 0 |
| `sweep --models hyperelliptic --genera 2..12 --rho` | 0 | 19.1 | 11 | 11 | 0 | 0 |
| `sweep --models picard,quartic-y4,plane-quartic,c34 --genera 3 --rho` | 0 | 8.2 | 4 | 4 | 0 | 0 |
| `sweep --models trigonal --genera 2..12` | 0 | 193.3 | 11 | 11 | 0 | 0 |
| `sweep --models superelliptic --m 3 --genera 2..20` | 0 | 495.9 | 19 | 12 | 7 | 0 |
| `sweep --models trigonal --genera 13..22` | 0 | 837.8 | 10 | 10 | 0 | 0 |
| `sweep --models superelliptic --m 4 --genera 2..29` | 0 | 1614.3 | 28 | 9 | 19 | 0 |
| `sweep --models trigonal --genera 23..27` | 0 | 1374.5 | 5 | 5 | 0 | 0 |
| `sweep --models superelliptic --m 4 --genera 30..32` | 0 | 2809.8 | 3 | 1 | 2 | 0 |
| `sweep --models superelliptic --genera 2..20` | 0 | 1516.1 | 19 | 19 | 0 | 0 |
| `sweep --models trigonal --genera 28..32` | 0 | 4459.7 | 5 | 5 | 0 | 0 |
| `sweep --models three-point --genera 3,5` | 0 | 203.2 | 2 | 1 | 1 | 0 |
| `sweep --models superelliptic --m 3 --genera 21..32 --max-seconds 600` | 0 | 1727.8 | 12 | 5 | 7 | 0 |
| `sweep --models superelliptic --genera 29..32 --max-seconds 600` | 0 | 16.7 | 4 | 1 | 3 | 0 |
| `sweep --models superelliptic --genera 21..28 --max-seconds 600` | 124 | 3000.0 | 7 | 7 | 0 | 0 |

The 39 skips are of two kinds. **Thirty-two are shape-impossible**: a
superelliptic `m = 3` genus needs `gcd(3, n) = 1`, so one genus in three
has no curve (`need m, n >= 2 with gcd(m, n) = 1`), and `m = 4` reaches
only a sparse set of genera, so most of 2–32 has no `m = 4` curve (`no n
gives genus g with m = 4`); each engine reports the reason and moves on.
**Seven are refused with a predicted cost over the ten-minute budget**
(`--max-seconds 600`): three-point genus 3, whose smallest factor base
needs about 2^23.7 relation trials while Pollard rho on the planted order
needs about 2^8.6 group operations (the field is too small for index
calculus to pay), and the high-genus relation-lattice cells the plan now
prices honestly — superelliptic `m = 3` genus 28 (11.0 min), 30 (15.1 min)
and 31 (21.6 min), and the superelliptic default shape genus 30 (18.0 min),
31 (22.5 min) and 32 (43.3 min). Each refusal names its places, its
group-operation count and `c_J`, and the field products behind it; the full
list is in `matrix.md`.

Those refusals are the slow region item 10 made visible. Before it, the
order phase of a rank-deficient relation lattice was priced on the
deficit-closing walk alone, and the trigonal genus-30 cell over `F_5` was
refused at a predicted 13.6 h (`out-pass1/` timed out on it). With the line
family drawn as a coupon collector and the deficit closed in `d + 8` walk
relations, that cell verifies in 877 s in the `trigonal-28-32` sweep, and
trigonal genera 28–32 all solve (412–1332 s); the superelliptic default
shape solves genera 21–27 (1.5–533 s) and `m = 3` genus 25 in 374 s. The
cells still over budget are refused with a predicted cost in minutes, not
run for hours in silence.

**The superelliptic default genus-28 gap.** `super-default-21-28` verified
genera 21–27 and then hit the four-hour (here 3000 s) `timeout` on genus 28
(exit 124; `out-final/super-default-21-28.stderr` holds the seven solved
cells). This cell is the one the plan under-predicts the worst: it predicts
genus 28 cheap enough that no `--max-seconds` cap refuses it while keeping
21–27, yet the run does not finish in the budget — the prediction is
anti-correlated with the cost there. Superelliptic genus 28 is still
exercised: `super-m3-21-32` refuses `m = 3` genus 28 at a predicted
11.0 min, and `m = 4` has no genus-28 curve, so only the default auto-`m`
shape's own genus-28 run is left as a timeout rather than a verified cell
or a priced refusal. It is recorded as the matrix's one open cell; pricing
the default-shape order phase so the plan refuses it cleanly is left open.

## The BSGS gate and the product cap

`gate.sh` ran `hec inspect` twice on 584 random curves (two seeds per model, genus and field), all eight models and
fields from `F_3` to `F_100003`: once with `--order-from bsgs` (the
search runs, whatever its width) and once with `--order-from auto`.

- Part 1 (`gate/`) ran on the binary with the gate but not the product cap
  (`ca-ic-I`). Its `bsgs` arm is the evidence on which searches can end
  unique, since no cap stopped them.
- Part 2 (`gate-final/`) ran the cells part 1 had not reached, on the
  binary with both (`ca-ic-K`).
- `gate-rerun/` ran part 1's `auto` arm again on the final binary where it
  had run a search (86 cells): the product cap changes only those.
- `gate_table.py gate gate-final gate-rerun` merges them into `table.md`
  and `table.json`.

Of the 584 curves (`table.md`; 390 hyperelliptic, 96 trigonal, 35 each
superelliptic `m = 3` and `m = 4`, 7 each Picard, `C_{3,4}`, plane quartic
and `y^4` quartic):

- **No unique order is lost.** `--order-from bsgs` found a unique order on
  100 curves. Their predicted width was at most `1.42·q^g` (hyperelliptic,
  genus 6, `F_31`, seed 2; the median was `0.031·q^g`), below the gate's
  `2·q^g`, so `auto` skips none of them: it counted 23 of them (the counts
  were under their cap) and found the other 77 by BSGS, as before.
- **The gate skips hopeless searches.** 171 searches ended ambiguous. Under
  `auto` the gate skips 41 of them (the smallest width it skipped was
  `1.74·q^g`) and the product cap 8; 83 have their orders by counting; 12
  curves are refused (no prime subgroup of at least 8 bits). Together the
  skipped searches had cost 86.8 s of `inspect`.
- **27 ambiguous searches still run** (16 trigonal, 5 hyperelliptic, 3
  `y^4` quartic, 3 superelliptic), at widths from `0.0013·q^g`. On curves
  with an automorphism of order 3 or 4 over `F_p` the group is often not
  cyclic, and a narrow interval does not single out the order. The
  slowest `inspect` was 29 s (`y^4` quartic over `F_1009`), most of it in
  the point counts; the others took under 20 s each.
- **The product cap** stopped 31 searches in the `bsgs` arm (16 trigonal,
  12 superelliptic, one each Picard, `C_{3,4}` and `y^4` quartic, at
  `c_J` up to about 47 000 products per addition); under `auto` the gate
  skips 18 of them first. These 31 ran only on `ca-ic-K`, so how their
  searches would have ended is not known; among them are trigonal genus 5
  over `F_409`, whose searches ran past the 5-minute limit on `ca-ic-I`.
  Under `auto` the cap also skips 8 searches that ended ambiguous on
  `ca-ic-I` (trigonal genus 5 over `F_211`: 68 s and 72 s), and none of
  the 100 unique orders.
- 268 curves had no search in either arm (predicted operations above
  `2^21`, the existing cap), and 14 asked for a genus the superelliptic
  `m = 4` model does not take.

## Files

- `matrix.sh`: the matrix; `out-before/` on the binary before item 31
  (`ca-ic-H`, the hyperelliptic, rho, quartic and trigonal 2–12 sweeps,
  one after another with a 20-minute limit each), `out-pass1/` on
  `370ced6ca` (`ca-ic-final`, the same way, stopped after the trigonal
  23–32 sweep timed out), `out/` on the final binary (`ca-ic-final2`,
  three lanes side by side, a 4-hour limit per sweep).
- `prediction.py`, `prediction.md`, `prediction.json`: the index-calculus
  time prediction against the measured cells.
- `cells-before/`, `cells-after/`: the superelliptic `m = 4` genus-9 cell
  on `ca-ic-H` and on `ca-ic-J` (the gate, without the product cap; that
  cell's curves have orders from the lattice, so the cap does not apply).
- `gate.sh`, `rerun.sh`, `rerun-cells.txt`, `gate_table.py`, `gate/`,
  `gate-final/`, `gate-rerun/` (2 524 reports and logs), `table.md`,
  `table.json`: the gate study. `python3 gate_table.py gate gate-final
  gate-rerun` writes `table.md` and `table.json`.
- `matrix_resume.sh`: the genera the matrix had not reached when a
  container restart killed three of its sweeps (19:30 UTC), and the
  three-point sweep.
- `matrix_table.py`, `matrix.md`, `matrix.json`: the matrix table, every
  cell. `python3 matrix_table.py out-final out-before --previous out-U`.
- `counting.py`, `counting.md`, `counting.json`: the point counter before
  and after `50d91a85e` on the curves the gate study counted.
- `c34-counting.txt`: the C3,4 counter before and after `d33811905`.
- `class-draws.txt`: `examples/hec_class_draws.rs` on the superelliptic
  `m = 4` genus-30 curve (item 7).
- `place-count/`: the quartic runs on `ca-ic-S`, `ca-ic-T` and
  `ca-ic-U`, and the genus-8 run on `ca-ic-T` (item 9).
- `g30-seed1/`: `hec inspect` on the first draw of the superelliptic
  `m = 4` genus-30 cell, on `ca-ic-final2` and `ca-ic-R` (item 7).
- `route.py`, `route.md`, `route.json`, `route/`: the superelliptic
  default shape at genus 2, 5 and 8 on `ca-ic-R` and at genus 2, 5, 8, 11,
  17, 23 and 29 on `ca-ic-U` (item 8); `route-ca-ic-S.md`,
  `route-ca-ic-S.json` and `route/after-g8-ca-ic-S-failed.json`: the same
  with `ca-ic-S` after, where genus 8 failed (item 9).
- `out-final/`: the final matrix (item 31, "The matrix" above) on the final
  binary `ca-ic-Z`, fifteen sweeps in three lanes with a four-hour `timeout`
  each; `summary.tsv` has one line per sweep (exit, wall, model), and each
  `<sweep>.json`/`.stderr` its cells. The lattice-order sweeps
  (`super-m3-21-32`, `super-default-*`, `trigonal-28-32`) were re-run on
  `ca-ic-Z` after the deficit walk (item 10) landed; `super-default-21-28`
  verifies genera 21–27 and times out on genus 28 (exit 124).

Binaries (SHA-256 prefix):

- `ca-ic-H` (before item 31) `829ac3397aa9b399`
- `ca-ic-I` (the gate) `83171c82ab94a5f5`
- `ca-ic-J` (the gate and the draw reports) `750b5e0244e1a858`
- `ca-ic-K` (with the product cap) `c5fca7b8a5d4c534`
- `ca-ic-final` (commit 370ced6ca) `8b89b1f66d663464`
- `ca-ic-final2` (commit b1e77865a, the matrix's binary) `7a630f89ef84328c`
- `ca-ic-P` (commit 50d91a85e, the point counter) `3c70f3c643208c65`
- `ca-ic-Q` (commit d33811905, the C3,4 counter) `b788060875485b98`
- `ca-ic-R` (commit a140355f4, the class draws) `953a79c77147016a`
- `ca-ic-S` (commit 430d91943, the `n = 2` route) `9b1306e55472cc66`
- `ca-ic-T` (commit dc9ba3ec4, the counted places and the trial budget)
  `0e0072653d2074c3`
- `ca-ic-U` (commit a1a94fc0e, places counted up to the estimated plan's
  bound) `b05e6113c884127e`
- `ca-ic-V` (the line family drawn as a coupon collector, item 10, before
  the deficit walk) `0df9d6391fbfb66b`
- `ca-ic-Z` (commits 0ea64b285, 613a16fd7, the deficit walk; the final
  matrix's binary) `aedf20b1ea87e1be`
