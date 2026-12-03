# `ic hec` functional matrix on the final binary; local development checks, 2026-12-03

Workspace goal item 31: every model across the genera it takes in 2–32,
each cell verified or skipped with its reason, and a fix for what failed or
was unreasonably slow. These are not benchmark records. They are single
runs on one 4-core x86_64 cloud container, with no isolation; timings are
for orientation only, and some of the study's ran beside builds.
`[pcc:unverified]`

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

MATRIX_SECTION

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
  cell. `python3 matrix_table.py out out-before`.
- `counting.py`, `counting.md`, `counting.json`: the point counter before
  and after `50d91a85e` on the curves the gate study counted.
- `c34-counting.txt`: the C3,4 counter before and after `d33811905`.

Binaries (SHA-256 prefix):

- `ca-ic-H` (before item 31) `829ac3397aa9b399`
- `ca-ic-I` (the gate) `83171c82ab94a5f5`
- `ca-ic-J` (the gate and the draw reports) `750b5e0244e1a858`
- `ca-ic-K` (with the product cap) `c5fca7b8a5d4c534`
- `ca-ic-final` (commit 370ced6ca) `8b89b1f66d663464`
- `ca-ic-final2` (commit b1e77865a, the matrix's binary) `7a630f89ef84328c`
- `ca-ic-P` (commit 50d91a85e, the point counter) `3c70f3c643208c65`
- `ca-ic-Q` (commit d33811905, the C3,4 counter) `b788060875485b98`
