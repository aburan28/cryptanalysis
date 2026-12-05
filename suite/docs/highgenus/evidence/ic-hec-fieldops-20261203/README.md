# `ic hec`: field-operation accounting and supplied targets; local development checks, 2026-12-03

Workspace goal items 19 (`report.field_ops`) and 20 (`--d1/--d2` on the
ideal engines). These are not benchmark records. Each is a single run on
one 4-core x86_64 cloud container, with no isolation; timings are for
orientation only. `[pcc:unverified]`

- Source commit `d74090774` (clean: the reports say `git_dirty: false`).
  The binary's BLAKE3 is in [`BINARY_BLAKE3`](BINARY_BLAKE3), taken from the
  reports' `software.binary_blake3`.
- The command list is [`run.sh`](run.sh), and the tables below are the
  output of [`table.py`](table.py) on `out/`. The reports are in
  `out/*.json`, stderr in `out/*.stderr`, and exit codes and wall seconds
  in `out/summary.tsv`. Every command exited 0.
- An earlier run of this script, at `9fe2cf8c2`, showed `--field 2^7` and
  `--field 3^5` running over `F_71`: with the default Jacobi-sum source,
  the field was silently ignored. `1bcaa29d5` fixes that, and those rows
  below are over `F_2^7` and `F_3^5`. Its outputs were not kept.

## What is counted

`c_J` is the number of `F_q` products in one Jacobian addition, averaged
over 64 random classes in the same run. "In additions" is products divided
by `c_J`. The index calculus counts the factor base and the relations,
including the descent and the check of the solution. The linear algebra
works in `Z/N` and is counted separately as multiplications mod `N`
(`linear_algebra.stats.mulmods`). Point counting, BSGS orders and the
lattice order are outside the phases. Field-operation counts are identical
across 1 and 4 rayon threads (CLI test
`field_operations_are_counted_per_phase`).

### Field operations per run

| run | curve | status | c_J products / inversions per addition | IC group ops | IC F_q products | IC in additions | rho group ops | rho F_q products | rho in additions |
|:--|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| `hec-g2-rho` | hyperelliptic g=2 F_2351 | complete | 95.0 / 8.0 | 13 106 | 2 951 689 | 31 070 | 2 118 | 242 650 | 2 554 |
| `hec-g3-rho` | hyperelliptic g=3 F_2143 | complete | 234.0 / 11.0 | 21 543 | 8 820 790 | 37 701 | 63 104 | 15 053 151 | 64 338 |
| `hec-g3-lines-rho` | hyperelliptic g=3 F_2143 | complete | 234.0 / 11.0 | 3 050 | 9 067 844 | 38 757 | 63 104 | 15 053 151 | 64 338 |
| `hec-g5-rho` | hyperelliptic g=5 F_353 | complete | 722.8 / 16.0 | 22 042 | 24 565 779 | 33 989 | 7 808 | 5 917 000 | 8 187 |
| `hec-g8-rho` | hyperelliptic g=8 F_409 | complete | 2 172.4 / 23.0 | 1 903 643 | 6 089 701 134 | 2 803 246 | 20 531 | 45 508 138 | 20 949 |
| `picard-rho` | picard g=3 F_1033 | complete | 19 636.8 / 340.2 | 1 919 | 40 811 443 | 2 078 | 3 001 | 57 935 885 | 2 950 |
| `quartic-y4-rho` | quartic-y4 g=3 F_1033 | complete | 39 714.6 / 676.3 | 2 014 | 75 152 395 | 1 892 | 1 868 | 65 381 013 | 1 646 |
| `c34-f101-rho` | c34 g=3 F_101 | complete | 19 480.1 / 286.3 | 1 308 | 24 838 011 | 1 275 | 471 | 9 107 303 | 468 |
| `pq-f31-lines-rho` | plane-quartic g=3 F_31 | complete | 4 220.7 / 42.0 | 1 187 | 7 742 704 | 1 834 | 340 | 1 933 204 | 458 |
| `pq-f103-rho` | plane-quartic g=3 F_103 | complete | 4 403.1 / 43.1 | 1 640 | 10 878 416 | 2 471 | 1 241 | 6 497 502 | 1 476 |
| `hec-f2e7-g2-rho` | hyperelliptic g=2 F_2^7 | complete | 107.1 / 8.1 | 1 322 | 216 670 | 2 022 | 813 | 110 826 | 1 034 |
| `hec-f3e5-g2-rho` | hyperelliptic g=2 F_3^5 | complete | 94.5 / 8.0 | 1 530 | 276 363 | 2 925 | 773 | 89 903 | 952 |
| `pq-sub-2e61-rho` | plane-quartic g=3 F_2^61 | complete | 3 721.0 / 41.0 | — | — | — | 452 | 2 206 772 | 593 |
| `three-point-g3-rho` | three-point g=3 F_273617 | complete | 129 394.0 / 2 200.0 | — | — | — | 398 | 51 339 867 | 397 |

The last two rows are rho-only runs (`ca-ic hec rho`).

### Sweep `sweep-hec-g2-6-rho`

| model | g | field | source | N bits | c_J | IC group ops | IC in additions | rho group ops | rho in additions |
|:--|--:|:--|:--|--:|--:|--:|--:|--:|--:|
| hyperelliptic | 2 | F_641 | jacobi | 19 | 95.0 | 4 635 | 8 082 | 2 200 | 2 609 |
| hyperelliptic | 3 | F_281 | jacobi | 17 | 233.5 | 3 492 | 5 114 | 2 046 | 2 318 |
| hyperelliptic | 4 | F_127 | jacobi | 19 | 413.3 | 4 932 | 7 203 | 2 064 | 2 297 |
| hyperelliptic | 5 | F_23 | jacobi | 18 | 703.8 | 7 686 | 12 176 | 2 280 | 2 452 |
| hyperelliptic | 6 | F_53 | jacobi | 18 | 1 031.9 | 9 415 | 14 031 | 1 925 | 2 136 |

## What the counts show

These are single runs, so each figure is an observation, not a claim.

- **Group operations undercount line relations.** On the genus-3
  hyperelliptic instance, line relations use 3 050 group operations against
  21 543 for the walk, which is 7 times fewer. Counted in `F_q` products the
  two are level: 38 757 against 37 701 additions. The line search spends its
  work on residual norms and their smoothness tests, which the group-operation
  counter does not see.
- **Rho is almost all group operations.** Its products divided by `c_J`
  are within 1.0–1.4 times its operation count on every row, as expected.
- **The cost of one addition depends on the engine.**
  - Genus-3 plane quartics: the forms engine (`plane-quartic`) needs about
    4 200–4 400 products per addition. The ideal engine needs about
    19 600 (Picard, C3,4) and 39 700 (`y⁴ = f₃`). These are product counts,
    not wall time, and the fields differ.
  - The rank-7 ideal engine of the three-point genus-3 curve (the Klein
    quartic) needs 129 394.

## Index calculus against rho in one unit, with the linear algebra priced (§5a band)

The linear algebra is native work the additions do not include. Following
`crypto` AGENTS.md §5a, it is priced at 0, 0.1 and 1 GAE per multiplication
mod `N`. Two arms are ranked only where the order holds across that band.
Rho has no unpriced work here. The ratio is the distance remaining, not a
pass/fail result.

| run | N bits | IC in additions | LA mulmods mod N | IC at 0 / 0.1 / 1 GAE per mulmod | rho in additions | IC / rho at 0 / 0.1 / 1 | order holds across band |
|:--|--:|--:|--:|:--|--:|:--|:--|
| `hec-g2-rho` | 21 | 31 070 | 1 227 932 | 31 070 / 153 864 / 1 259 002 | 2 554 | 12.16 / 60.24 / 492.91 | yes: IC above rho |
| `hec-g3-rho` | 31 | 37 701 | 4 294 161 | 37 701 / 467 117 / 4 331 862 | 64 338 | 0.59 / 7.26 / 67.33 | no |
| `hec-g3-lines-rho` | 31 | 38 757 | 17 456 195 | 38 757 / 1 784 376 / 17 494 952 | 64 338 | 0.60 / 27.73 / 271.92 | no |
| `hec-g5-rho` | 24 | 33 989 | 505 914 | 33 989 / 84 581 / 539 903 | 8 187 | 4.15 / 10.33 / 65.95 | yes: IC above rho |
| `hec-g8-rho` | 26 | 2 803 246 | 1 645 100 | 2 803 246 / 2 967 756 / 4 448 346 | 20 949 | 133.82 / 141.67 / 212.35 | yes: IC above rho |
| `picard-rho` | 21 | 2 078 | 1 142 316 | 2 078 / 116 310 / 1 144 394 | 2 950 | 0.70 / 39.42 / 387.88 | no |
| `quartic-y4-rho` | 21 | 1 892 | 1 333 541 | 1 892 / 135 246 / 1 335 433 | 1 646 | 1.15 / 82.15 / 811.19 | yes: IC above rho |
| `c34-f101-rho` | 13 | 1 275 | 6 886 | 1 275 / 1 964 / 8 161 | 468 | 2.73 / 4.20 / 17.46 | yes: IC above rho |
| `pq-f31-lines-rho` | 13 | 1 834 | 2 442 | 1 834 / 2 079 / 4 276 | 458 | 4.01 / 4.54 / 9.34 | yes: IC above rho |
| `pq-f103-rho` | 17 | 2 471 | 11 294 | 2 471 / 3 600 / 13 765 | 1 476 | 1.67 / 2.44 / 9.33 | yes: IC above rho |
| `hec-f2e7-g2-rho` | 10 | 2 022 | 16 346 | 2 022 / 3 657 / 18 368 | 1 034 | 1.96 / 3.54 / 17.76 | yes: IC above rho |
| `hec-f3e5-g2-rho` | 10 | 2 925 | 46 098 | 2 925 / 7 535 / 49 023 | 952 | 3.07 / 7.92 / 51.51 | yes: IC above rho |

On no row does IC rank below rho. Three rows (`hec-g3-rho`,
`hec-g3-lines-rho`, `picard-rho`) change order inside the band, so they are
not ranked. They are the reason the band is too wide.

A multiplication mod a 21–31-bit `N` is one word-size modular product,
the same kind of operation as an `F_q` product. That suggests pricing it at
`1/c_J` GAE, about 0.004 at genus 3. At that price:

- `hec-g3-rho`: 56 054 against 64 338 additions (0.87).
- `hec-g3-lines-rho`: 113 366 (1.76).
- `picard-rho`: 2 136 against 2 950 (0.72).

This price is outside the §5a band and is not a ranking. Each rho figure is
one walk, and a walk's length varies widely from run to run. Making a
statement here would need a preregistered comparison over many seeds,
with matched rho and a measured price for a multiplication mod `N`.

## Supplied targets (item 20)

`instance` printed each target's `(u, v)`. The run took them as
`--d1/--d2` and never saw the logarithm (`planted_k: null`).

| curve | N | planted k (instance) | recovered (run, no k) | exit | match |
|:--|--:|--:|--:|--:|:--|
| c34-f31 | 1031 | 765 | 765 | 0 | yes |
| picard | 28753 | 20353 | 20353 | 0 | yes |
| superelliptic-m3n5 | 9508669 | 5923651 | 5923651 | 0 | yes |
| trigonal-g4 | 86131 | 73800 | 73800 | 0 | yes |

The same round trip is a CLI test
(`supplied_targets_on_superelliptic_and_c34_curves`). That test also
checks that a pair off the curve and plane-quartic targets are refused as
usage errors.

Plane-quartic targets were added afterwards (workspace goal item 21), with
the base point as part of the target:
[`../ic-hec-quartic-targets-20261203/`](../ic-hec-quartic-targets-20261203/).

The `c_J` sample changed afterwards (workspace goal item 25): two random
classes and a chain of additions instead of 64 random classes. The values
above are for the old sample. At large fields the value is the same; at
small fields it moved by at most 1% on most curves, but by +33% on genus 12
over a small field:
[`../ic-hec-cj-calibration-20261203/`](../ic-hec-cj-calibration-20261203/).
