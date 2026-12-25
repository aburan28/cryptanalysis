# `ic hec sweep`: the run options and priced rows; local development checks, 2026-12-03

Workspace goal item 30. These are not benchmark records. They are single
runs on one 4-core x86_64 cloud container, with no isolation, and timings
are for orientation only. `[pcc:unverified]`

## What changed

Commits `72729a89f`, `3212b1b46`, `290322e66` and `82da8a7fe`:

1. **A sweep takes the options that apply to a whole sweep.**
   - `--subgroup prime|full`, `--order-from auto|count|bsgs|lattice` and
     `--min-p` apply to every cell, as in `run`.
   - `--m` sets the exponent of the superelliptic cells. Their `deg f`
     follows from the genus, and a genus with no such shape is skipped.
   - `run` (and `inspect`, `instance`, `verify`) refuse `--m` and `--deg-f`
     on models that fix their own shape. Before, these were ignored.
   - A cell whose Jacobian has no prime subgroup in any draw is skipped:
     no instance exists.
2. **Each row is priced like a run report.**
   - `solver` is `direct` or `pohlig-hellman`. A Pohlig–Hellman row has
     `ph_ic_digits` (the digits of the index-calculus method's pass),
     `ph_ic_sub_runs` (those solved by an index-calculus sub-run; the others
     take baby-step giant-step, as in the rho pass) and `ph_largest_q_bits`.
     Its `factor_base` and `reused_relations` are the sub-run's with the
     largest prime.
   - On a relation-lattice curve: `order_phase_seconds`,
     `order_phase_group_ops` and `order_phase_mulmods`.
   - `ic_native_mulmods`: the index calculus's linear algebra
     (`ic_linear_algebra_mulmods`) plus the order phase it was charged
     (`ic_order_phase_mulmods`).
   - With `--rho`: `ic_over_rho_at_0_01_1_gae` and `band_order`. The index
     calculus in additions plus its native multiplications at 0, 0.1 and 1
     GAE each, over rho in additions; ranked only where the order holds
     across the band (AGENTS.md §5a). The sweep's `band` counts the rows of
     each kind.
   - Also `group_ops_total`, `seconds_total`, `order_bits`, `m` and
     `lattice_fallbacks`.
3. **A lattice that fails at the automatic bound falls back.** When the
   bound was planned (no `--bound`) and the relation lattice gives no
   certified multiple of `#⟨FB⟩` within its trial budget, the run retries
   at the next bound, twice at most.
   - The failed attempts are charged to the index calculus: their group
     operations, field products and multiplications modulo the CRT primes,
     and their time. `index_calculus.lattice_fallbacks` lists them.
   - The plan says `bound_source: "fallback"` and names the failed
     `automatic_bound` (`290322e66`; before, the retry's bound read as
     given).
   - A given `--bound` does not fall back: it fails with the counts.
   - The cause on the genus-5 `F_13` curve below: at `B = 1` the walk
     finds almost only sums of verticals (`P + P̄`, `2W`) and the lines
     stall, so the relations never span the lattice.
4. **The Jacobi-sum search restarts higher where the new part is small.**
   The Jacobian of `y^m = x^n + a` has a new part of dimension
   `φ(m)φ(n)/2`. The Picard curve `y³ = x⁴ + a` and `y⁴ = x³ + a` have a
   new part of dimension 2 (the rest is an elliptic curve), and
   `y² = x⁹ + a` has 3 of 4.
   - At 24–32 bits the search's first 64 primes could not reach the range
     with the new part's prime, and it failed ("budget exhausted").
   - Now, after 64 failed primes, a family whose new part is smaller than
     the genus tries 64 more from `2^((lo + 2)/dim)`.
   - Instances the first 64 primes found are unchanged.
5. **`inspect` plans like `run` on relation-lattice curves.** It scored
   the candidates as for a known order, under `--fb-cap`, and so could show
   another bound than the run took: bound 2 on the fallback curve below,
   where `run` plans bound 1. It now adds the order phase under
   `--lattice-fb-cap` and prints `plan_lattice` (the counted places).
   See "`inspect` against `run`" below.

## Arms

| arm | commit | binary BLAKE3 | outputs |
|:--|:--|:--|:--|
| before | `aa7a6a1af` (item 29) | `4a674279458b6e385124f91b7ad54aa735d188370412d1f9dd6e20fc2d8ddaae` | `out-before/` (the default sweep only) |
| after | `82da8a7fe` | `76e86beac8528a2ec9a382241b8917e2fe1c762bb9235755de838fe11f3cd21e` | `out-after/`, `out-item29/`, `out-restart-after/`, `out-inspect-after/` |
| before the `inspect` fix | `290322e66` | `f23fb922cf9c81f0209b1f2961b4344f4c8385b2d99af0aa88a1aaf55ed64d24` | `out-inspect-before/` |
| without the restart | `72729a89f` | `32a39da11740815342070b11c5c5edfa9fff6c0a33a1c03a3b19806a6e841a14` | `out-restart-before/` |

- `git_commit` in a report is observational: the HEAD of the checkout when
  the process started, so the binary's BLAKE3 names the arm. The before
  arm ran with HEAD at `72729a89f` and is item 29's after binary
  (`aa7a6a1af`). `out-restart-before/` ran with HEAD at `290322e66` and is
  the `72729a89f` binary; `out-inspect-before/` ran with HEAD at
  `82da8a7fe` and is the `290322e66` binary. Every report says
  `git_dirty: false`.
- [`sweeps.sh`](sweeps.sh): 14 commands. The default sweep on both
  binaries, one sweep per option, and three fallback commands.
- `out-item29/`: item 29's [`run.sh`](../ic-hec-lattice-cost-20261203/run.sh)
  (27 commands on 16 curves across five engines) on the after binary,
  compared with item 29's after arm.
- [`restart.sh`](restart.sh): seven Jacobi-sum runs on the binary
  without the restart and on the after binary: the three families at
  24–32 bits and at their default sizes, and the Picard curve with
  `--subgroup full`.
- [`inspect.sh`](inspect.sh): `inspect` and `run` on seven curves whose
  order comes from the relation lattice and one with a known order, on the
  binaries before and after the `inspect` fix.
- [`table.py`](table.py) makes [`table.md`](table.md).

## What the runs show

These are single runs, so each line is an observation, not a claim.

- **The default sweep is unchanged.** Five models, genus 2 to 5, with
  `--rho`: 20 rows in each arm (11 run, 9 skipped). The 300 row values the
  arms share are equal (the time of each cell left out), and the rows gain
  20 fields.
- **Item 29's 27 commands replay exactly** on the after binary: 297 values
  equal to item 29's after arm, 0 different. The values compared are the
  instance (`planted_k`, order, `N`), the recovered logarithm, the group
  operations and field products of the index calculus, the order phase's
  group operations and multiplications, the bound and `group_ops_total`.
  The sum of `seconds_total` was 213.9 s there and 197.5 s here.
- **Every option sweep verified every cell it ran** (35 rows). Skipped
  cells name the reason: Picard, C3,4, `quartic-y4` and plane quartics
  take genus 3 only; `m = 3` has no `deg f` coprime to 3 at genus 5 and 8;
  `m = 4` has no shape at genus 4 and 5.
- **`--subgroup full` on relation-lattice curves** (Pohlig–Hellman):
  - Genus 12 and 16 over `F_5`: one 26- and one 30-bit digit each took an
    index-calculus sub-run, which reused the order phase's relations (216
    and 236 rows). In additions the index calculus is 0.41 and 0.51 of rho.
    The order phase's 10.0·10⁶ and 15.1·10⁶ multiplications modulo the CRT
    primes put it at 43.4 and 33.4 times rho at 0.1 GAE. **Not ranked.**
  - Genus 8 over `F_5` and genus 20 and 24 over `F_3`: every digit was
    below `--bsgs-below-bits` 24 (the largest 14–16 bits). Both methods
    took baby-step giant-step on every digit, so the ratio is 1.00 at
    every price: a tie, not ranked. The order phase is charged to neither:
    no index-calculus sub-run used it.
- **`--subgroup full` on Jacobi-sum curves at 24–32 bits**:
  - Index calculus above rho at every price on hyperelliptic genus 4 and
    the Picard curve.
  - Not ranked on genus 3 and 5 (below rho in additions, 0.45 and 0.28)
    and on `y⁴ = x³ + a` (0.75).
  - On the two quartics the linear algebra over about 9 000 columns does
    4.7·10⁸ and 6.1·10⁸ multiplications modulo `N`. At 0.1 GAE that is
    about 10⁴ times rho.
- **Order sources over `F_31`, genus 3 to 6**:
  - All 12 hyperelliptic rows are above rho at every price, whatever the
    source.
  - `--order-from lattice`: 2.2–79 times rho in additions. With the
    order phase's 0.07–0.14·10⁶ multiplications at 1 GAE each, 36–114
    times.
  - `--order-from bsgs`: 1.3–4.1 times rho. Its native work is only the
    linear algebra.
  - `--order-from count` counted genus 3. Genus 4 to 6 exceed the
    counting cap (genus 4: about `4.3·10⁸` work units against `3·10⁸`).
    They fell back to the lattice, as documented, and their rows equal the
    lattice sweep's: the same curve and instance.
- **The four lattice-order quartic engines over `F_103`** (Picard, C3,4,
  plane quartic, trigonal genus 3 and 4) are above rho at every price:
  3.8–11.3 times in additions.
- **`--m`**:
  - `m = 3` at genus 3, 4, 6 and 7, and `m = 4` at genus 3 and 6, are
    Jacobi-sum cells, all verified.
  - The `m = 4` genus-9 cell (a random curve over `F_5`) was dropped from
    the sweep. In a first run its row reported 6.3 s, but the cell took
    189 s. The rest went to curve draws that `run` discards when their
    subgroup is below `--n-bits`, and they are not in the row. That run's
    output was not kept. This is open: charge those draws, or make them
    cheaper.
- **The fallback** (genus 5 over `F_13`, seed 5): bound 1 failed after 93
  relations on 14 places (2 179 group operations, 85.4·10⁶ field
  products, 19 182 multiplications modulo the CRT primes, 1.6 s). Bound 2
  solved, with the planted logarithm. The index calculus's 4 091 group
  operations include the failed attempt. With `--bound 1` the run fails
  and names the counts.
  - The automatic plan (`inspect` on the after binary) scored bound 1 at
    3 658 walk trials and bound 2 at 4 314. Bound 2's minors (3.6·10⁶
    multiplications) made the difference.
  - It predicted bound 1's order phase at 2 963 trials and 4.1·10⁶
    products. The failed attempt used 85.4·10⁶ products, 21 times that,
    and never reached full rank: the walk stalls at that bound. Fitting
    the plan's constants is open. Item 29 found its minors 2–4 times
    pessimistic; here its relations are optimistic.
- **The restarted Jacobi-sum search** (`out-restart-*`):
  - Picard and `y⁴ = x³ + a` at 24–32 bits, and the Picard curve with
    `--subgroup full`, exited 1 with "budget exhausted" before. They now
    solve at `p = 9001` and `8677`.
  - `y² = x⁹ + a` (genus 4, a 3-dimensional new part) at 24–32 bits was
    already found by the first 64 primes (`p = 397`) and is the same
    instance.
  - So are the three families at their default sizes.
- **`inspect` against `run`** (`out-inspect-*`), on seven curves whose
  order comes from the relation lattice and one with a known order:
  - Before the fix, `inspect` showed another bound than `run` planned on
    two of the seven: 2 instead of 1 on genus 5 over `F_13` (seed 5) and
    genus 6 over `F_31`.
  - After it, `inspect` shows the bound `run` plans on all eight, the
    fallback curve's automatic bound 1 included. It prints the counted
    places on the seven lattice curves and none on the known-order curve.
- **CodeQL** still reports its "cleartext logging" alert on
  `hec::display`, now at 13 lines. It is the same flow as before: another
  `ic` subcommand's public DLP certificate through the shared display
  dispatcher.

## Commands

```sh
bash sweeps.sh <before binary> out-before default-only
bash sweeps.sh <after binary> out-after
bash ../ic-hec-lattice-cost-20261203/run.sh <after binary> out-item29
bash restart.sh <72729a89f binary> out-restart-before
bash restart.sh <after binary> out-restart-after
bash inspect.sh <290322e66 binary> out-inspect-before
bash inspect.sh <after binary> out-inspect-after
python3 table.py out-before out-after out-item29 ../ic-hec-lattice-cost-20261203/out-after \
  out-restart-before out-restart-after out-inspect-before out-inspect-after > table.md
```
