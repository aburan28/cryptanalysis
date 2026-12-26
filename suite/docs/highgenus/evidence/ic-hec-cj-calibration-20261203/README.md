# `ic hec`: the cost of the `c_J` calibration; matched before/after, local development checks, 2026-12-03

Workspace goal item 25. These are not benchmark records. They are single
runs on one 4-core x86_64 cloud container, with no isolation, and timings
are for orientation only. `[pcc:unverified]`

## What changed

`c_J` is the number of `F_q` products and inversions in one Jacobian
addition and one doubling. It is measured in every run with field-operation
counts, and it is the unit of `index_calculus_in_additions` and
`rho_in_additions`.

- **Before** (commit `42bba87cb`): the sample was 65 random classes. A
  random class is a sum of random places, and finding a place means root
  finding over extension fields. Item 24's evidence found it was most of a
  256-bit rho command; `42bba87cb` added `field_ops.c_j.seconds` to show it.
- **After** (commit `41b9214ba`): the sample is two random classes and the
  chain `x_{i+2} = x_{i+1} + x_i`, which takes 63 additions. The
  calibration is also left out of the curve's group-operation count (new
  `JacobianGroup::set_group_ops`) and of the thread's field-operation
  count (`fp::uncounted`).
- **Fix** (commit `7a54bd9d9`): the group operations of Pohlig–Hellman
  sub-runs were missing from the report (below). `41b9214ba`'s commit
  message says the calibration of each sub-run had been charged to
  `group_ops_total`. That was wrong: sub-runs work on a copy of the curve,
  so neither their calibration nor their own work reached the parent's
  count.

## Arms

| arm | binary BLAKE3 | reports observe | command list | outputs |
|:--|:--|:--|:--|:--|
| before | `9ba4ac0cc1bef0b47d4d905b0b251e9cd34afa4bc839017724fb5961c3ce2570` (built at `42bba87cb`) | `61c5dfbe5` (adds `run.sh`; same code), clean | [`run.sh`](run.sh) | `out-before/` |
| after | `c16cdd8de8231fe42eeb6152302b662f380443a533e5e988ca8778e11c0bc3fe` (built at `41b9214ba`) | `41b9214ba`, clean | [`run.sh`](run.sh) | `out-after/` |
| fix | `709c350236fb9e74592c1699cd7cef676d28769ac86470a8e7321106bd7f5f0e` (built at `7a54bd9d9`) | `7a54bd9d9`, clean | [`ph.sh`](ph.sh) | `ph-fix/` |

Both arms ran the same 18 commands with the same seeds: every model, small
and large fields, and one Pohlig–Hellman run. All 36 exited 0 with empty
stderr.

The walk diagnostic ([`walk.sh`](walk.sh), outputs in `walk-before/` and
`walk-after/`) ran both binaries afterwards. Its reports observe
`942b8051e`, which adds that script, so each binary is identified by its
BLAKE3. In the reports, `software.git_commit` is the checkout's HEAD when
the process started, not a build stamp.

## Before/after

From [`table.py`](table.py) ([`table.md`](table.md)). "Method agrees"
compares, per run, the exit code and these values of the index calculus and
rho: recovered logarithm, verification, group operations, field products,
and the factor-base, relation and replay products.

| run | c_J add (before → after) | c_J double | add inv | calibration s | run s | method agrees | group_ops_total |
|:--|:--|:--|:--|:--|:--|:--|:--|
| `hec-g2-jacobi` | 95 (same) | 128 → 127 (-0.5%) | 8.0 (same) | 0.01 → 0.00 | 0.06 → 0.03 | yes | — |
| `hec-g3-random` | 234 → 234 (-0.0%) | 292 → 292 (+0.0%) | 11.0 (same) | 0.02 → 0.00 | 0.34 → 0.31 | yes | — |
| `hec-g6-jacobi` | 1032 → 1039 (+0.6%) | 1217 (same) | 17.5 → 17.7 (+0.8%) | 0.01 → 0.00 | 0.20 → 0.22 | yes | — |
| `hec-g12-random` | 3607 → 4796 (+33.0%) | 4136 → 5139 (+24.3%) | 20.8 → 25.5 (+22.7%) | 0.02 → 0.00 | 0.29 → 0.28 | yes | — |
| `hec-g2-char2` | 107 → 106 (-0.7%) | 154 → 153 (-0.5%) | 8.1 → 8.0 (-1.0%) | 0.02 → 0.00 | 0.05 → 0.04 | yes | — |
| `picard-jacobi` | 19663 → 19693 (+0.2%) | 19591 → 19496 (-0.5%) | 339.0 → 340.1 (+0.3%) | 0.06 → 0.04 | 0.50 → 0.44 | yes | — |
| `quartic-y4-jacobi` | 39522 → 39511 (-0.0%) | 39171 → 39375 (+0.5%) | 672.2 → 672.8 (+0.1%) | 0.12 → 0.11 | 0.96 → 0.97 | yes | — |
| `trigonal-g4` | 34914 → 34852 (-0.2%) | 34451 → 34520 (+0.2%) | 438.3 → 436.7 (-0.4%) | 0.08 → 0.06 | 1.84 → 1.72 | yes | — |
| `c34-f307` | 19445 → 19537 (+0.5%) | 19272 → 19301 (+0.1%) | 287.1 → 287.7 (+0.2%) | 0.05 → 0.05 | 0.42 → 0.61 | yes | — |
| `pq-f103-custom` | 4651 → 4297 (-7.6%) | 7156 → 6813 (-4.8%) | 44.4 → 42.6 (-4.2%) | 0.05 → 0.02 | 0.31 → 0.37 | yes | — |
| `pq-f31-random` | 4363 → 4329 (-0.8%) | 6730 → 6721 (-0.1%) | 42.7 → 42.6 (-0.2%) | 0.05 → 0.02 | 0.30 → 0.27 | yes | — |
| `hec-g3-full-ph` | — | — | — | — | 0.68 → 0.68 | yes | 206 → 206 |
| `pq-subfield-5e29` | 4051 (same) | 6554 (same) | 42.0 (same) | 5.75 → 0.91 | 8.68 → 4.14 | yes | — |
| `hec-g2-ss-p128` | 1591 (same) | 2185 (same) | 8.0 (same) | 3.81 → 0.11 | 4.48 → 0.76 | yes | — |
| `hec-g5-ss-p256` | 6998 (same) | 8298 (same) | 16.0 (same) | 38.02 → 0.85 | 38.80 → 1.60 | yes | — |
| `picard-ss-p256` | 148946 (same) | 143500 (same) | 341.0 (same) | 22.09 → 0.94 | 33.56 → 12.23 | yes | — |
| `c34-ss-p256` | 92581 (same) | 87135 (same) | 219.0 (same) | 22.48 → 0.60 | 26.13 → 4.06 | yes | — |
| `pq-ss-p256` | 21050 (same) | 27408 (same) | 44.0 (same) | 47.32 → 2.15 | 48.41 → 3.12 | yes | — |

`c_J` against the products per group operation of rho's own walk
(`rho.field_ops.mul / rho.group_ops`), from [`walk_table.py`](walk_table.py)
([`walk.md`](walk.md)). The walk is identical on both binaries:

| curve | walk products / op | c_J add before | c_J add after | c_J double before | c_J double after | same walk |
|:--|--:|--:|--:|--:|--:|:--|
| `hec-g12-random` | 4770 | 3607 (-24%) | 4796 (+1%) | 4136 | 5139 | yes |
| `hec-g6-jacobi` | 1145 | 1032 (-10%) | 1039 (-9%) | 1217 | 1217 | yes |
| `hec-g3-random` | 239 | 234 (-2%) | 234 (-2%) | 292 | 292 | yes |
| `pq-f103-custom` | 5482 | 4651 (-15%) | 4297 (-22%) | 7156 | 6813 | yes |
| `pq-f31-random` | 5355 | 4363 (-19%) | 4329 (-19%) | 6730 | 6721 | yes |
| `trigonal-g4` | 34300 | 34914 (+2%) | 34852 (+2%) | 34451 | 34520 | yes |

## What the runs show

These are single runs, so each line is an observation, not a claim.

- **Large fields: the calibration no longer dominates.** At 128 and 256
  bits `c_J` is identical in both arms, and the calibration is 22 to 45
  times faster.
  - On the forms engine at 256 bits it went from 47.3 s to 2.2 s, and the
    rho command from 48.4 s to 3.1 s.
  - On a genus-5 hyperelliptic curve at 256 bits it went from 38.0 s to
    0.9 s.
  - On the Picard engine at 256 bits the command is still 12.2 s: that is
    the walk itself.
- **The method is untouched.** In every run the recovered logarithms, group
  operations and field products of the index calculus and rho are the same
  in both arms. Only `c_J`, its time, and the run's total time changed.
- **Small fields: `c_J` moved, and on genus 12 it now matches the walk.**
  - Products per addition changed by at most 1% on 15 of the 17 rows
    with a `c_J`.
  - Genus 12 over a small field: +33%. Rho's walk there spends 4 770
    products per operation; the new `c_J` is 4 796, the old 3 607. The old
    sample summed random places of degree at most 3, and over a small field
    those classes were cheaper to add than the walk's.
  - The `F_103` plane quartic: −7.6%. Neither value is the walk's figure.
    The plane-quartic walks spend about 5 400 products per operation
    against 4 300–4 700 for `c_J`. The walk figure includes rho's set-up
    scalar multiplications, which are doubling-heavy (6 700–7 200 products
    per doubling), so it is not a pure addition cost.
- **The calibration is outside the counts.** The lib test
  `cj_calibration_is_left_out_of_the_counts` checks that it leaves the
  curve's group-operation count and the thread's field products unchanged.
- **Pohlig–Hellman reports left out their sub-runs (fixed).**
  - The genus-3 full-order run (`hec-g3-full-ph`) solved its 31-bit digit
    by an index-calculus sub-run of 22 005 group operations and a rho
    sub-run of 112 046.
  - In both the before and after arms its report said
    `group_ops_here = 0` for those digits, 5 operations for each method,
    and `group_ops_total = 206`.
  - The sub-runs run on a copy of the curve, whose counter the parent
    never read.
  - At `7a54bd9d9` the same command reports 22 010, 112 051 and 134 257
    (206 + 22 005 + 112 046). A genus-4 run agrees in the same way. The
    CLI test `pohlig_hellman_on_composite_orders` now checks that each
    `group_ops_here` covers its sub-run and that the method totals are
    their sums.
  - Tables: [`ph_table.py`](ph_table.py) ([`ph.md`](ph.md)).

## Commands

```sh
bash run.sh <before binary> out-before
bash run.sh <after binary> out-after
python3 table.py out-before out-after > table.md
bash walk.sh <before binary> walk-before
bash walk.sh <after binary> walk-after
python3 walk_table.py walk-before walk-after > walk.md
bash ph.sh <fix binary> ph-fix
python3 ph_table.py out-after/hec-g3-full-ph.json ph-fix/hec-g3-full-ph.json ph-fix/hec-g4-full-ph.json > ph.md
```
