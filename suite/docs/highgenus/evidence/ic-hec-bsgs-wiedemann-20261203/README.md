# `ic hec`: BSGS orders, `--order-from`, Wiedemann; local development checks, 2026-12-03

These are not benchmark records. Each is a single run on one 4-core cloud
container with no isolation; timings are for orientation only.
`[pcc:unverified]`

- Source commit `68ac6e9b0`. The reports say `git_dirty: true` because the
  only uncommitted changes were documentation and this directory, which are
  not part of the binary. The binary's BLAKE3 is in `BINARY_BLAKE3`, taken
  from the reports' `software.binary_blake3`.
- The command list is [`run.sh`](run.sh). The reports are in `out/*.json`,
  stderr in `out/*.stderr`, and exit codes and wall seconds in
  `out/summary.tsv`.

## BSGS against the other order sources (same curve)

| runs | field | BSGS order | other source | agrees |
|:--|:--|--:|:--|:--|
| `g2-f101-bsgs` / `-count` | F_101, genus 2 | 10724 | point counts: 10724 | equal |
| `g3-f101-bsgs` / `-count` | F_101, genus 3 | 1067316 | point counts: 1067316 | equal |
| `g5-f101-bsgs` / `-lattice` | F_101, genus 5 | 9885518052 | lattice: 19771036104 (a multiple of the exponent) | lattice = 2 × BSGS |
| `pq-f103-q5-bsgs` / `-lattice` | F_103, plane quartic | 1052631 | lattice: 1052631 | equal |
| `klein-f23-bsgs` | F_23, Klein quartic | 12208 | `2⁴·7·109`, point counts (CLI test) | equal |

In every run the index calculus verified its logarithm.

## Beyond the counting cap, by default

| run | field | counts | interval width | BSGS group ops | order | s |
|:--|:--|:--|--:|--:|--:|--:|
| `pq-f103-auto` (with rho) | F_103 plane quartic | d ≤ 2 | 45 320 | 598 | 1052631 | 2.0 |
| `pq-f307-auto` | F_307 plane quartic | d ≤ 2 | 221 040 | 1 184 | 30501325 | 3.0 |
| `pq-f10007-instance` | F_10007 plane quartic | d ≤ 1 | 3.0·10⁹ | 119 880 | — | 9.6 |
| `pq-f30011-instance` | F_30011 plane quartic | d ≤ 1 | 2.7·10¹⁰ | 342 157 | 27210801431724 | 26.9 |
| `g2-p1e6-rho` | p = 10⁶ + 3, genus 2 | d ≤ 1 | 1.2·10⁷ | 8 042 | 1000445394628 | 0.4 |
| `g2-p1e7-instance` | p = 10⁷ + 19, genus 2 | d ≤ 1 | 1.2·10⁸ | 25 336 | 100018846373034 | 2.6 |
| `g2-p1e8-instance` | p = 10⁸ + 7, genus 2 | — | — | — | stopped: lattice needed | 0.1 |
| `g3-p100003-instance` | p = 100003, genus 3 | d ≤ 1 | 3.0·10¹¹ | 1 117 176 | 1000985222966936 | 3.0 |
| `g4-p1009-instance` | p = 1009, genus 4 | d ≤ 2 | 3.8·10⁹ | 124 629 | 1063639302514 | 1.2 |
| `g4-p3001-instance` | p = 3001, genus 4 | — | — | — | stopped: lattice needed | 0.1 |
| `c34-f307-rho` | F_307 C3,4 quartic | d ≤ 1 | 3.1·10⁶ | 3 804 | 27656400 | 0.7 |

The rho runs verified their logarithms. "BSGS group ops" is the search's
own count, an upper estimate: each scalar multiplication is charged
`2·bits` operations and each negation one. The additions and doublings
the engine actually performed are fewer; each report gives them in its
curve description ("counted by the engine").

## Wiedemann

| run | factor base | finish | core | outcome | IC | s |
|:--|--:|:--|:--|:--|:--|--:|
| `g3-wiedemann` (`--fb-cap 20000`) | 16 884 | Wiedemann | 2016 columns, 2356 rows, 376 655 nonzeros, 6046 matrix-vector products | certificate | verified | 4.8 |
| `g3-dense` | 7 616 | dense | 611 columns | — | verified | 2.7 |

The counters of `g3-wiedemann` (group operations, trials, recovered
logarithm and the 4 585 553 735 mulmods) were identical at
`RAYON_NUM_THREADS` = 1 and 4
([`../../ECBENCH_INTEGRATION.md`](../../ECBENCH_INTEGRATION.md)).
