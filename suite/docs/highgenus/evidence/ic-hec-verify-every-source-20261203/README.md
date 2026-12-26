# `ic hec`: supplied targets on every source and `ic hec verify`; local development checks, 2026-12-03

Workspace goal item 23. These are not benchmark records: single runs on one
4-core x86_64 cloud container, with no isolation. Timings are for orientation
only. `[pcc:unverified]`

- Source commit `125232001`. Every report says `git_dirty: false` and
  observes that commit. The binary's BLAKE3 is in
  [`BINARY_BLAKE3`](BINARY_BLAKE3), taken from the reports'
  `software.binary_blake3`.
- The command list is [`run.sh`](run.sh). The table is the output of
  [`table.py`](table.py) on `out/` ([`table.md`](table.md)). The reports are
  in `out/*.json` and stderr in `out/*.stderr` (all empty). Exit codes and
  wall seconds are in `out/summary.tsv`.
- Of the 44 commands:
  - 32 exited 0;
  - 11 exited 1: every `verify` of `k + 1`, as intended;
  - 1 exited 2: the regression check below, as intended.

## What changed

- **A bug.** The Jacobi-sum source ignored `--d1/--d2`. It is the default
  for the three-point model and, up to genus 8, for the hyperelliptic,
  Picard, `quartic-y4` and superelliptic models.
  - It solved its own planted instance and reported success ("matches planted
    true"), even for a pair that is not a divisor on the curve.
  - The supersingular, Jacobi `--p-bits` and subfield sources refused the
    targets.
- **The fix.** `prepare` now replaces the planted instance on these sources.
  - The source's prime `N` is the order of `D₁` when `N·D₁ = 0`, with no
    factoring of `#Jac`, which has hundreds of bits on the 128-bit fields
    here. Otherwise the order is the exact order of `D₁` from the group order.
  - A subfield curve keeps its Frobenius classes when `σ(D₁) = λ·D₁` still
    holds.
- **`ca-ic hec verify --k K`.** It checks `[K]D₁ = D₂` for the supplied
  targets without solving.
  - It reports `N` and `K mod N` when the order of `D₁` is known before
    relations. On a relation-lattice curve it checks the equation alone and
    reports `n: null`.
  - It exits 0 when the equation holds, and 1 when it does not (status
    `failed`, with `[K]D₁` printed as `k_d1` for a diagnosis).

## Runs

For each curve, `instance` planted and printed its targets. A solve took
them back without the logarithm: index calculus, or rho where index calculus
is refused for its predicted cost (fields of 22 bits and more). `verify`
then checked the planted `k` and `k + 1`.

Regression `jacobi-g2-off-curve` (`run --genus 2 --d1 1,1:5 --d2 1,1:5`): exit 2, message `usage: invalid divisor: u does not divide v² + hv − f`.

| curve | source | field | N bits | planted k | solve | recovered | exit | s | verify k | verify k+1 |
|:--|:--|:--|--:|--:|:--|--:|--:|--:|:--|:--|
| `jacobi-hec-g2` | jacobi | F_641 | 19 | 292765 | run | 292765 | 0 | 0.2 | holds (exit 0) | fails (exit 1) |
| `jacobi-hec-g3` | jacobi | F_281 | 17 | 68650 | run | 68650 | 0 | 0.3 | holds (exit 0) | fails (exit 1) |
| `jacobi-hec-g6` | jacobi | F_53 | 18 | 71165 | run | 71165 | 0 | 0.3 | holds (exit 0) | fails (exit 1) |
| `jacobi-picard` | jacobi | F_313 | 17 | 103986 | run | 103986 | 0 | 0.8 | holds (exit 0) | fails (exit 1) |
| `jacobi-three-point` | jacobi | F_2676997 | 17 | 68650 | rho | 68650 | 0 | 4.6 | holds (exit 0) | fails (exit 1) |
| `jacobi-picard-p128` | jacobi | F_1809206053262137825543 | 21 | 407266 | rho | 407266 | 0 | 33.5 | holds (exit 0) | fails (exit 1) |
| `supersingular-hec-g3-p128` | supersingular | F_2446801671252801817133 | 22 | 1457396 | rho | 1457396 | 0 | 8.7 | holds (exit 0) | fails (exit 1) |
| `subfield-hec-f3e61` | subfield | F_3^61 | 21 | 1125386 | rho | 1125386 | 0 | 4.6 | holds (exit 0) | fails (exit 1) |
| `subfield-pq-f5e29` | subfield | F_5^29 | 19 | 216414 | rho | 216414 | 0 | 18.4 | holds (exit 0) | fails (exit 1) |
| `custom-pq-f103` | custom | F_103 | 17 | 98267 | run | 98267 | 0 | 0.6 | holds (exit 0) | fails (exit 1) |
| `lattice-g2` | custom | F_211 | 8 | 3 | run (planted) | 3 | 0 | 0.2 | holds (exit 0) | fails (exit 1) |

## What the runs show

These are single runs, so each line is an observation, not a claim.

- **Regression.** The pair `1,1:5`, off the curve, on the default
  Jacobi-sum source is now a usage error. Before the fix the same command
  solved the planted instance and exited 0.
- **Round trips.** Every solve recovered the planted logarithm from the
  supplied targets. This covers:
  - the Jacobi-sum source at genus 2, 3 and 6, the Picard model, and the
    three-point (Klein) curve;
  - the Jacobi-sum source over a 128-bit field;
  - a supersingular genus-3 curve over a 128-bit field, where the source's
    `N` (22 bits) was taken without factoring `#Jac = p³ + 1`;
  - subfield curves over `F_{3^61}` and `F_{5^29}`;
  - a custom plane quartic at its base point.
- **Frobenius.** The subfield rho runs kept their Frobenius classes for the
  supplied targets: class size 122 over `F_{3^61}` (λ = 916290) and 29 over
  `F_{5^29}` (λ = 118309), as for the planted instances.
- **`verify`.**
  - It held for every planted `k` and failed (exit 1) for every `k + 1`.
  - Each check is one scalar multiplication. For example, 22 group
    operations for the 17-bit `N` of `jacobi-hec-g3`.
  - On the relation-lattice curve it reported `n: null` with a note that the
    check is the equation alone.

## Commands

```sh
bash run.sh <path to ca-ic> out
python3 table.py out > table.md
```
