## Default sweep, before and after

Default sweep: 20 rows in each arm (11 run, 9 skipped); 300 shared row values, 0 differ (the time of each cell left out). All verified: True → True.
New row fields: `band_order`, `group_ops_total`, `ic_linear_algebra_mulmods`, `ic_matches_planted`, `ic_native_mulmods`, `ic_order_phase_group_ops`, `ic_order_phase_mulmods`, `ic_over_rho_at_0_01_1_gae`, `lattice_fallbacks`, `m`, `order_bits`, `order_phase_group_ops`, `order_phase_mulmods`, `order_phase_seconds`, `ph_ic_digits`, `ph_ic_sub_runs`, `ph_largest_q_bits`, `reused_relations`, `seconds_total`, `solver`.

## Sweeps with the run options

| sweep | model | g | status | solver | order source | N bits | FB | IC + order phase group ops | order-phase mulmods | native mulmods | IC / rho at 0 / 0.1 / 1 GAE | band | seconds_total |
|:--|:--|--:|:--|:--|:--|--:|--:|--:|--:|--:|:--|:--|--:|
| `full-f5` | hyperelliptic | 8 | verified | pohlig-hellman (2 digits, 0 by IC) | lattice | 18 | — | 255 | 428 726 | 0 | 1.00 / 1.00 / 1.00 | not ranked | 0.08 |
| `full-f5` | hyperelliptic | 12 | verified | pohlig-hellman (3 digits, 1 by IC) | lattice | 28 | 192 | 6 729 | 10 013 981 | 10 050 007 | 0.41 / 43.41 / 430.43 | not ranked | 0.67 |
| `full-f5` | hyperelliptic | 16 | verified | pohlig-hellman (3 digits, 1 by IC) | lattice | 37 | 212 | 11 103 | 15 136 803 | 15 219 775 | 0.51 / 33.43 / 329.77 | not ranked | 2.20 |
| `full-f5` | band: 0 above, 0 below, 3 not ranked | | | | | | | | | | | | |
| `full-f3` | hyperelliptic | 20 | verified | pohlig-hellman (5 digits, 0 by IC) | lattice | 27 | — | 240 | 984 608 | 0 | 1.00 / 1.00 / 1.00 | not ranked | 0.64 |
| `full-f3` | hyperelliptic | 24 | verified | pohlig-hellman (7 digits, 0 by IC) | lattice | 35 | — | 442 | 11 771 000 | 0 | 1.00 / 1.00 / 1.00 | not ranked | 1.61 |
| `full-f3` | band: 0 above, 0 below, 2 not ranked | | | | | | | | | | | | |
| `full-known` | hyperelliptic | 3 | verified | direct | jacobi-sum | 28 | 560 | 7 847 | — | 414 697 | 0.45 / 1.99 / 15.85 | not ranked | 0.14 |
| `full-known` | hyperelliptic | 4 | verified | pohlig-hellman (2 digits, 1 by IC) | jacobi-sum | 35 | 450 | 8 836 | — | 445 082 | 3.38 / 13.87 / 108.35 | IC above rho | 0.10 |
| `full-known` | hyperelliptic | 5 | verified | pohlig-hellman (2 digits, 1 by IC) | jacobi-sum | 30 | 275 | 9 095 | — | 263 663 | 0.28 / 0.81 / 5.61 | not ranked | 0.34 |
| `full-known` | picard | 3 | verified | pohlig-hellman (2 digits, 1 by IC) | jacobi-sum | 35 | 9 072 | 2 583 | — | 468 808 404 | 1.74 / 14493.72 / 144921.59 | IC above rho | 3.09 |
| `full-known` | picard | 4 | skipped: usage: picard curves are plane quartics of genus 3 | | | | | | | | | | |
| `full-known` | picard | 5 | skipped: usage: picard curves are plane quartics of genus 3 | | | | | | | | | | |
| `full-known` | quartic-y4 | 3 | verified | pohlig-hellman (2 digits, 1 by IC) | jacobi-sum | 40 | 8 688 | 2 748 | — | 605 526 383 | 0.75 / 9507.22 / 95065.46 | not ranked | 6.15 |
| `full-known` | quartic-y4 | 4 | skipped: usage: quartic-y4 curves are plane quartics of genus 3 | | | | | | | | | | |
| `full-known` | quartic-y4 | 5 | skipped: usage: quartic-y4 curves are plane quartics of genus 3 | | | | | | | | | | |
| `full-known` | band: 2 above, 0 below, 3 not ranked | | | | | | | | | | | | |
| `lattice-hec` | hyperelliptic | 3 | verified | direct | lattice | 13 | 28 | 1 555 | 67 003 | 69 023 | 2.83 / 7.42 / 48.72 | IC above rho | 0.03 |
| `lattice-hec` | hyperelliptic | 4 | verified | direct | lattice | 19 | 35 | 2 418 | 119 943 | 123 664 | 2.23 / 8.02 / 60.16 | IC above rho | 0.04 |
| `lattice-hec` | hyperelliptic | 5 | verified | direct | lattice | 17 | 24 | 13 858 | 72 798 | 76 742 | 79.06 / 82.57 / 114.11 | IC above rho | 1.85 |
| `lattice-hec` | hyperelliptic | 6 | verified | direct | lattice | 25 | 37 | 4 943 | 143 719 | 148 569 | 7.64 / 10.45 / 35.72 | IC above rho | 0.81 |
| `lattice-hec` | band: 4 above, 0 below, 0 not ranked | | | | | | | | | | | | |
| `lattice-quartics` | picard | 3 | verified | direct | lattice | 18 | 105 | 4 577 | 597 352 | 607 835 | 4.90 / 76.62 / 722.18 | IC above rho | 1.15 |
| `lattice-quartics` | picard | 4 | skipped: usage: picard curves are plane quartics of genus 3 | | | | | | | | | | |
| `lattice-quartics` | c34 | 3 | verified | direct | lattice | 12 | 84 | 3 845 | 475 945 | 484 211 | 8.04 / 122.60 / 1153.63 | IC above rho | 0.76 |
| `lattice-quartics` | c34 | 4 | skipped: usage: c34 curves are plane quartics of genus 3 | | | | | | | | | | |
| `lattice-quartics` | plane-quartic | 3 | verified | direct | lattice | 18 | 95 | 5 011 | 858 902 | 870 596 | 3.76 / 45.46 / 420.77 | IC above rho | 0.80 |
| `lattice-quartics` | plane-quartic | 4 | skipped: usage: plane-quartic curves have genus 3 | | | | | | | | | | |
| `lattice-quartics` | trigonal | 3 | verified | direct | lattice | 15 | 121 | 6 791 | 1 133 264 | 1 153 891 | 11.26 / 227.76 / 2176.27 | IC above rho | 1.41 |
| `lattice-quartics` | trigonal | 4 | verified | direct | lattice | 17 | 94 | 7 871 | 886 169 | 905 037 | 9.96 / 138.89 / 1299.27 | IC above rho | 2.61 |
| `lattice-quartics` | band: 5 above, 0 below, 0 not ranked | | | | | | | | | | | | |
| `bsgs-hec` | hyperelliptic | 3 | verified | direct | baby-step | 15 | 30 | 1 822 | — | 3 891 | 1.39 / 1.64 / 3.96 | IC above rho | 0.01 |
| `bsgs-hec` | hyperelliptic | 4 | verified | direct | baby-step | 19 | 35 | 2 657 | — | 9 645 | 1.26 / 1.64 / 5.05 | IC above rho | 0.03 |
| `bsgs-hec` | hyperelliptic | 5 | verified | direct | baby-step | 17 | 505 | 4 792 | — | 186 994 | 4.06 / 14.60 / 109.47 | IC above rho | 0.07 |
| `bsgs-hec` | hyperelliptic | 6 | verified | direct | baby-step | 25 | 487 | 7 282 | — | 293 247 | 1.36 / 5.42 / 41.93 | IC above rho | 0.14 |
| `bsgs-hec` | band: 4 above, 0 below, 0 not ranked | | | | | | | | | | | | |
| `count-hec` | hyperelliptic | 3 | verified | direct | L-polynomial | 15 | 28 | 1 889 | — | 4 516 | 1.29 / 1.53 / 3.67 | IC above rho | 0.01 |
| `count-hec` | hyperelliptic | 4 | verified | direct | lattice | 19 | 35 | 2 418 | 119 943 | 123 664 | 2.23 / 8.02 / 60.16 | IC above rho | 0.04 |
| `count-hec` | hyperelliptic | 5 | verified | direct | lattice | 17 | 24 | 13 858 | 72 798 | 76 742 | 79.06 / 82.57 / 114.11 | IC above rho | 1.82 |
| `count-hec` | hyperelliptic | 6 | verified | direct | lattice | 25 | 37 | 4 943 | 143 719 | 148 569 | 7.64 / 10.45 / 35.72 | IC above rho | 0.61 |
| `count-hec` | band: 4 above, 0 below, 0 not ranked | | | | | | | | | | | | |
| `m3` | superelliptic m=3 | 3 | verified | direct | jacobi-sum | 15 | 120 | 1 575 | — | 11 173 | — | — | 0.55 |
| `m3` | superelliptic m=3 | 4 | verified | direct | jacobi-sum | 18 | 30 | 11 878 | — | 9 910 | — | — | 3.24 |
| `m3` | superelliptic | 5 | skipped: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=6) | | | | | | | | | | |
| `m3` | superelliptic m=3 | 6 | verified | direct | jacobi-sum | 22 | 315 | 19 349 | — | 297 934 | — | — | 10.91 |
| `m3` | superelliptic m=3 | 7 | verified | direct | jacobi-sum | 21 | 2 836 | 4 189 | — | 1 316 107 | — | — | 3.65 |
| `m3` | superelliptic | 8 | skipped: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=9) | | | | | | | | | | |
| `m3` | band: 0 above, 0 below, 0 not ranked | | | | | | | | | | | | |
| `m4` | superelliptic m=4 | 3 | verified | direct | jacobi-sum | 18 | 540 | 1 720 | — | 276 770 | — | — | 0.94 |
| `m4` | superelliptic | 4 | skipped: usage: no n gives genus 4 with m = 4 | | | | | | | | | | |
| `m4` | superelliptic | 5 | skipped: usage: no n gives genus 5 with m = 4 | | | | | | | | | | |
| `m4` | superelliptic m=4 | 6 | verified | direct | jacobi-sum | 19 | 1 980 | 21 790 | — | 2 060 693 | — | — | 18.40 |
| `m4` | band: 0 above, 0 below, 0 not ranked | | | | | | | | | | | | |
| `min-p` | hyperelliptic | 3 | verified | direct | jacobi-sum | 21 | 282 | 3 837 | — | 140 716 | — | — | 0.03 |
| `min-p` | hyperelliptic | 4 | verified | direct | jacobi-sum | 15 | 378 | 7 242 | — | 337 893 | — | — | 0.09 |
| `min-p` | band: 0 above, 0 below, 0 not ranked | | | | | | | | | | | | |

## The lattice fallback

- `fallback-run`: status complete, recovered the planted logarithm: True; bound 2 (`bound_source` fallback, `automatic_bound` 1) after bound 1 failed (14 places, 93 relations, 2 179 group operations, 85 398 699 products, 19 182 mulmods, 1.55 s). Index calculus: 4 091 group operations, of which the order phase 1 166; seconds_total 1.57.
- `fallback-given` (`--bound 1`): status error: the relation lattice did not give a certified multiple of #<FB> within the trial budget (bound 1, 14 places, 93 relations, 2179 group operations, 19182 mulmods)
- `fallback-sweep`: 1 of 1 verified; the row's `lattice_fallbacks` lists bound 1.

## Item-29 commands on the new binary

Item-29 replay: 27 commands (exit codes [0]); 297 values equal to the item-29 after arm, 0 differ, over instance.planted_k, group.order, group.n, index_calculus.recovered, index_calculus.group_ops, index_calculus.order_phase_mulmods, field_ops.index_calculus.mul, group.order_phase.group_ops, group.order_phase.mulmods.total, plan.bound, group_ops_total.
Sum of seconds_total: 213.9 (item 29) and 197.5 (replay).

## The restarted Jacobi-sum search

| run | before: exit, status | after: exit, status | p | N bits | planted k | same instance |
|:--|:--|:--|--:|--:|:--|:--|
| `picard-24-32` | 1, error: budget exhausted: no superelliptic Jacobi-sum instance with  | 0, complete | 9001 | 27 | 13202515 | no |
| `quartic-y4-24-32` | 1, error: budget exhausted: no superelliptic Jacobi-sum instance with  | 0, complete | 8677 | 27 | 27527910 | no |
| `x9-g4-24-32` | 0, complete | 0, complete | 397 | 27 | 16906469 | yes |
| `picard-default` | 0, complete | 0, complete | 313 | 17 | 103986 | yes |
| `quartic-y4-default` | 0, complete | 0, complete | 313 | 17 | 29533 | yes |
| `x9-g4-default` | 0, complete | 0, complete | 127 | 19 | 123847 | yes |
| `picard-full-24-32` | 1, error: budget exhausted: no superelliptic Jacobi-sum instance with  | 0, complete | 9001 | 35 | 28696298955 | no |

## `inspect` against `run`

| curve | order source (run) | run: bound (source) | inspect before: walk / lines | inspect after: walk / lines | agrees after | lattice plan after |
|:--|:--|:--|:--|:--|:--|:--|
| `g5-f13-s5` | lattice | 2 (fallback, automatic 1; walk) | 2 / 2 | 1 / 1 | yes | places by degree [0, 14, 79, 716] |
| `g4-f31` | lattice | 1 (auto; walk) | 1 / 1 | 1 / 1 | yes | places by degree [0, 35, 486] |
| `g6-f31` | lattice | 1 (auto; walk) | 2 / 2 | 1 / 1 | yes | places by degree [0, 30, 448] |
| `picard-f103` | lattice | 1 (auto; lines) | 1 / 1 | 1 / 1 | yes | places by degree [0, 105] |
| `trigonal-g4-f103` | lattice | 1 (auto; walk) | 1 / 1 | 1 / 1 | yes | places by degree [0, 126] |
| `g12-f5` | lattice | 4 (auto; walk) | 4 / 4 | 4 / 4 | yes | places by degree [0, 2, 14, 32, 144, 622] |
| `g8-f17` | lattice | 2 (auto; walk) | 2 / 2 | 2 / 2 | yes | places by degree [0, 8, 156, 1630] |
| `g4-f31-known` | baby-step | 1 (auto; walk) | 1 / 1 | 1 / 1 | yes | — |
