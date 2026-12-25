# `ic hec`: `--subgroup full` on curves whose order comes from the relation lattice; local development checks, 2026-12-03

Workspace goal item 26. These are not benchmark records. They are single
runs on one 4-core x86_64 cloud container, with no isolation, and timings
are for orientation only. `[pcc:unverified]`

- **Source.** Commit `d1b74f521`. Every report says `git_dirty: false`
  and observes that commit. The binary's BLAKE3 is in
  [`BINARY_BLAKE3`](BINARY_BLAKE3).
- **Files.** The command list is [`run.sh`](run.sh), and the table is the
  output of [`table.py`](table.py) on `out/` ([`table.md`](table.md)).
  Reports are in `out/*.json`, stderr in `out/*.stderr` (all empty), and
  exit codes and wall seconds in `out/summary.tsv`.
- **Exit codes.** Every command exited 0, except `verify` of `k + 1`,
  which exited 1 as expected.

## What changed

`--subgroup full` plants `D₁` at its full, usually composite, order and
solves it by Pohlig–Hellman. It needed a group order known before
relations, so it was refused on random and custom curves whose order comes
only from the relation lattice. Those are curves where counting and BSGS
are over their caps, or where `--order-from lattice` is given.

Now the run holds the request, as item 22 holds supplied targets, and:

1. collects the lattice's relations, which gives `h`, a multiple of the
   exponent of the subgroup the factor base generates, checked to kill
   every factor-base place;
2. draws `D₁` inside that subgroup;
3. takes `N`, the exact order of `D₁`, from the factored `h`;
4. plants `D₂ = k·D₁`;
5. solves by Pohlig–Hellman, or directly when `N` is prime.

`instance` stops there (status `stopped`).

The run's `Targets:` line is the only hand-off of such an instance. A plant
whose `D₁` or `D₂` has no `(u, y − v)` pair is therefore redrawn, up to 16
times. A first plant that prints is kept, so item 22's seeds give the same
instances as before: planted `k` 37648, 13754, 678 and 40658 on its
Picard, trigonal, C3,4 and plane-quartic curves, checked by hand at this
commit.

## Runs

The curves are item 22's six
([`../ic-hec-lattice-targets-20261203/`](../ic-hec-lattice-targets-20261203/)),
plus the C3,4 curve `y³ + x⁴ + 5 = 0` over `F_47`, where `--order-from
count` is over the engine's counting cap and falls back to the lattice.
For each curve:

- `<curve>-full`: plants and solves at the full order;
- `<curve>-supplied`: takes the printed targets back at the report's seed
  with another relation stream (`--run-seed 7`), without the logarithm;
- `verify`: checks the planted `k` and `k + 1`.

"Method group ops" are the index calculus's, Pohlig–Hellman sub-runs
included (item 25). The lattice phase is reported separately in
`group.order_phase`.

| curve | model g / field | h | N | N factored | planted k | solved by | method group ops | lattice-phase group ops | s | supplied run: recovered | verify k | verify k+1 |
|:--|:--|--:|--:|:--|--:|:--|--:|--:|--:|:--|:--|:--|
| `g2-f211` | hyperelliptic g=2 / F_211 | 40144 | 10036 | 2^2 · 13 · 193 | 6901 | index_calculus (pohlig-hellman) | 43 | 3966 | 0.1 | 6901 (= planted, 0.1 s) | holds (exit 0) | fails (exit 1) |
| `g32-f3-auto` | hyperelliptic g=32 / F_3 | 666691482001168 | 166672870500292 | 2^2 · 13 · 3205247509621 | 77714091945540 | index_calculus (pohlig-hellman) | 180584 | 39388 | 59.4 | 77714091945540 (= planted, 57.4 s) | holds (exit 0) | fails (exit 1) |
| `trigonal-g4` | trigonal g=4 / F_37 | 1949292 | 108294 | 2 · 3 · 18049 | 91115 | index_calculus (pohlig-hellman) | 158 | 2009 | 0.9 | 91115 (= planted, 1.0 s) | holds (exit 0) | fails (exit 1) |
| `picard` | picard g=3 / F_103 | 1108513 | 1108513 | 7 · 158359 | 1034333 | index_calculus (pohlig-hellman) | 628 | 3019 | 0.8 | 1034333 (= planted, 0.7 s) | holds (exit 0) | fails (exit 1) |
| `c34` | c34 g=3 / F_103 | 2085524 | 74483 | 211 · 353 | 62589 | index_calculus (pohlig-hellman) | 59 | 3286 | 0.6 | 62589 (= planted, 0.6 s) | holds (exit 0) | fails (exit 1) |
| `pq-f103` | plane-quartic g=3 / F_103 | 1052631 | 350877 | 3 · 116959 | 171730 | index_calculus (pohlig-hellman) | 517 | 3057 | 0.5 | 171730 (= planted, 0.5 s) | holds (exit 0) | fails (exit 1) |
| `c34-p47-count` | c34 g=3 / F_47 | 442368 | 48 | 2^4 · 3 | 42 | index_calculus (pohlig-hellman) | 15 | 1305 | 0.1 | 42 (= planted, 0.1 s) | holds (exit 0) | fails (exit 1) |

- `g2-f211-full-rho` (`rho --p 211 --f 1,1,2,3,0,1 --order-from lattice
  --subgroup full`): exit 0. Rho recovered 6901 (Pohlig–Hellman), the
  planted value.
- `g2-f211-full-instance` (the same with `instance`): exit 0, status
  `stopped`, with the note that `ic hec run --subgroup full` draws `D₁`
  after the lattice.

## What the runs show

These are single runs, so each line is an observation, not a claim.

- **Every engine solved its full-order instance.** That covers five
  engines: hyperelliptic (genus 2 and 32), trigonal, Picard, C3,4 and the
  forms engine. Every supplied run recovered the planted logarithm from
  the printed targets alone, and every `verify` held for `k` and failed
  for `k + 1`.
- **`N` is the order of `D₁`, which `h` only bounds.**
  - On the Picard curve, `N = h = 7·158359`.
  - On genus 2, `N = 10036 = h/4`.
  - On the `F_47` C3,4 curve, `#Jac = 48³` and the exponent is 48: the
    lattice's `h` is 442368 = 4·48³, and `N = 48`.
- **Genus 32 pays twice for relations.**
  - `N` has a 42-bit prime factor, solved by an index-calculus sub-run of
    180 584 group operations.
  - That came after a lattice phase of 39 388.
  - The sub-run does not reuse the lattice phase's relations (a note in
    every such report). Reusing them is an open improvement, not done
    here.

## Commands

```sh
bash run.sh <path to ca-ic> out
python3 table.py out > table.md
```
