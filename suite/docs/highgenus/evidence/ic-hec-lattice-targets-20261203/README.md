# `ic hec`: supplied targets on curves whose order comes from the relation lattice; local development checks, 2026-12-03

Workspace goal item 22. These are not benchmark records: single runs on one
4-core x86_64 cloud container, with no isolation. Timings are for orientation
only. `[pcc:unverified]`

- Source commit `8b88ba2ea`. Every report says `git_dirty: false` and
  observes that commit. The binary's BLAKE3 is in
  [`BINARY_BLAKE3`](BINARY_BLAKE3), taken from the reports'
  `software.binary_blake3`.
- The command list is [`run.sh`](run.sh). The table is the output of
  [`table.py`](table.py) on `out/` ([`table.md`](table.md)). The reports are
  in `out/*.json` and stderr in `out/*.stderr` (all empty). Exit codes and
  wall seconds are in `out/summary.tsv`. Every command exited 0.

## What changed

Before this item, a supplied target (`--d1/--d2`) needed a group order known
before the run, and a curve whose order comes only from the relation lattice
refused it ("a supplied target needs the group order"). Now the targets are
parsed and checked on the curve, then held. Once the run has the lattice's
multiple `h` of the exponent of `⟨FB⟩` (every factor-base place checked to be
killed by it), it checks `h·D₁ = 0`. `N` is the exact order of `D₁`, and the
run checks `N·D₂ = 0`. A prime `N` is solved in the same run, by index
calculus and/or rho. A composite `N` goes through Pohlig–Hellman, with the
lattice phase reported in `group.order_phase`.

On such a curve `instance` cannot plant. It checks the pairs and prints them
with `n: null` (status `stopped`). A run plants after the lattice, and its
text output prints a `Targets:` line with the `--d1`/`--d2` (and
`--base-point`, and `--seed` on a random curve) that a later run can take.

## Runs

Each `<name>-planted` run plants its own target after the lattice. The
`<name>-supplied` run takes the pairs back without the logarithm
(`planted_k: null`):

- at the planted run's seed with another relation stream (`--run-seed 7`);
- the plane quartic at seed 9, which gives another working model, with the
  printed `--base-point`.

`h` is the multiple the run's lattice found, `N` the order of `D₁`.

| run | curve | command | order source | h | N | planted k | recovered | via | exit | s | match |
|:--|:--|:--|:--|--:|--:|--:|--:|:--|--:|--:|:--|
| `g2-f211-planted` | hyperelliptic g=2 F_211 | run | lattice | 40144 | 193 | 3 | 3 | index calculus | 0 | 0.2 | status complete |
| `g2-f211-supplied` | hyperelliptic g=2 F_211 | run | lattice | 40144 | 193 | 3 | 3 | index calculus | 0 | 0.1 | yes |
| `g32-f3-auto-planted` | hyperelliptic g=32 F_3 | run | lattice | 666691482001168 | 3205247509621 | 2947301256772 | 2947301256772 | index calculus | 0 | 36.3 | status complete |
| `g32-f3-auto-supplied` | hyperelliptic g=32 F_3 | run | lattice | 666691482001168 | 3205247509621 | 2947301256772 | 2947301256772 | index calculus | 0 | 36.6 | yes |
| `trigonal-g4-planted` | trigonal g=4 F_37 | run | lattice | 1949292 | 18049 | 13754 | 13754 | index calculus | 0 | 9.3 | status complete |
| `trigonal-g4-supplied` | trigonal g=4 F_37 | run | lattice | 3898584 | 18049 | 13754 | 13754 | index calculus | 0 | 2.0 | yes |
| `picard-planted` | picard g=3 F_103 | run | lattice | 1108513 | 158359 | 37648 | 37648 | index calculus | 0 | 1.6 | status complete |
| `picard-supplied` | picard g=3 F_103 | run | lattice | 1108513 | 158359 | 37648 | 37648 | index calculus | 0 | 1.5 | yes |
| `c34-planted` | c34 g=3 F_103 | run | lattice | 1825204 | 2521 | 678 | 678 | index calculus | 0 | 3.6 | status complete |
| `c34-supplied` | c34 g=3 F_103 | run | lattice | 912602 | 2521 | 678 | 678 | index calculus | 0 | 0.8 | yes |
| `pq-f103-planted` | plane-quartic g=3 F_103 | run | lattice | 1052631 | 116959 | 40658 | 40658 | index calculus | 0 | 0.7 | status complete |
| `pq-f103-supplied` | plane-quartic g=3 F_103 | run | lattice | 3157893 | 116959 | 40658 | 40658 | index calculus | 0 | 0.8 | yes |
| `g2-f211-held-instance` | hyperelliptic g=2 F_211 | instance | — | — | — | — | — | — | 0 | 0.1 | status stopped |
| `g2-f211-rho-supplied` | hyperelliptic g=2 F_211 | rho | lattice | 40144 | 193 | 3 | 3 | rho | 0 | 0.1 | yes |
| `g2-f211-full-planted` | hyperelliptic g=2 F_211 | instance | counted | 40144 | 40144 | 4648 | — | — | 0 | 0.1 | status complete |
| `g2-f211-full-supplied` | hyperelliptic g=2 F_211 | run | lattice | 40144 | 40144 | 4648 | 4648 | pohlig-hellman | 0 | 0.2 | yes |
| `pq-f103-other-base-control` | plane-quartic g=3 F_103 | run | lattice | 3157893 | 350877 | 40658 | 312540 | pohlig-hellman | 0 | 0.6 | no (verified True) |

## What the runs show

These are single runs, so each line is an observation, not a claim.

- **Round trips.** Every supplied run recovered the planted logarithm. This
  covers six curves and four engines: hyperelliptic genus 2 and 32, the
  trigonal genus-4 and Picard ideal engines, C3,4, and the forms engine of a
  general plane quartic.
  - The genus-32 curve over `F_3` takes its order from the lattice by
    default: counting and BSGS are over their caps. The other runs force it
    with `--order-from lattice`.
- **Rho and Pohlig–Hellman.**
  - Rho alone solves the held targets after the lattice
    (`g2-f211-rho-supplied`).
  - A `D₁` of composite order went through Pohlig–Hellman with only the
    lattice's `h`. `D₁` was planted at its full order against the counted
    `#Jac = 40144 = 2⁴·13·193`, and the run recovered its planted 4648.
  - The lattice phase of that run (213 relations, 3948 group operations) is
    in `group.order_phase` and outside `group_ops_total`. Its relations are
    not reused by the sub-runs.
- **`h` is a multiple, not an order.** The lattice's `h` differs between
  runs of the same curve with another relation stream:
  - trigonal: 1949292 and 3898584;
  - C3,4: 1825204 and 912602;
  - plane quartic: 1052631 and 3157893.

  Each is checked to kill every factor-base place, and `N`, the exact order
  of `D₁`, is the same in both runs. On the plane quartic, `#Jac = 1052631`
  by BSGS and the lattice ([`../ic-hec-quartic-20261203/`](../ic-hec-quartic-20261203/)).
- **A random curve is fixed by its seed, and a run can redraw it.** While
  the subgroup is below `--n-bits` (16 bits by default), `run` redraws at
  `seed + 1, seed + 2, …`.
  - The first evidence run fed the C3,4 targets back at the default seed and
    was refused: "u does not divide F(x, v)". The planted run had redrawn to
    seed 5 (`curve_draws: 7`).
  - The `Targets:` line now prints `--seed` for random curves (commit
    `8b88ba2ea`), `run.sh` reads the report's `seed`, and the CLI test
    `supplied_targets_with_a_relation_lattice_order` covers it.
  - The trigonal curve was also redrawn, but back to seed 1, so it met the
    same curve.
- **Control.** The plane-quartic pairs read at another rational point
  (`--base-point 0:28`) are a different problem. That run solved its own
  instance (`N = 350877`, by Pohlig–Hellman, verified) and recovered 312540,
  not 40658.

## Commands

```sh
bash run.sh <path to ca-ic> out
python3 table.py out > table.md
```

Supplied targets on the Jacobi-sum, supersingular and subfield sources, and
`ca-ic hec verify`, were added afterwards (workspace goal item 23):
[`../ic-hec-verify-every-source-20261203/`](../ic-hec-verify-every-source-20261203/).
