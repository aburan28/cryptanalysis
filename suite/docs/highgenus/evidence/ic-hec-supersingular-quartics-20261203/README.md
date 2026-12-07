# `ic hec`: the supersingular source on the plane-quartic and C3,4 engines; local development checks, 2026-12-03

Workspace goal item 24. These are not benchmark records. They are single
runs on one 4-core x86_64 cloud container, with no isolation, and timings
are for orientation only. `[pcc:unverified]`

- **Source.** Commit `347b8570f`. Every report says `git_dirty: false` and
  observes that commit. The binary's BLAKE3 is in
  [`BINARY_BLAKE3`](BINARY_BLAKE3), taken from the reports'
  `software.binary_blake3`.
- **Files.** The command list is [`run.sh`](run.sh). The tables are the
  output of [`table.py`](table.py) on `out/` ([`table.md`](table.md)).
  Reports are in `out/*.json` and stderr in `out/*.stderr` (all empty).
  Exit codes and wall seconds are in `out/summary.tsv`.
- **Exit codes.** Every command exited as expected: 0 for solves and
  holding checks, 1 for the `verify` of `k + 1`, and 2 for the usage rows.

## What changed

The supersingular source covered the hyperelliptic, Picard and
`y⁴ = x³ + a` models. It now also builds the Picard curve
`y³ = x⁴ + a`, `p ≡ 11 (mod 12)`, `#Jac = (p + 1)³`, in two more engines:

- **The general plane-quartic (forms) engine**, as `Y³Z = X⁴ + aZ⁴`
  (`--model plane-quartic --source supersingular`).
- **The C3,4 engine**, as `y³ + x⁴ + a = 0`, the same curve under
  `y ↦ −y` (`--model c34`).

So the general plane-quartic model has known-order instances over prime
fields up to `2^256`, given by `--p-bits` or `--p`. For a large `N` it uses
the source's `N`-first construction (`p ≡ −1 mod 12N`).

Two fixes came with it:

- `--source supersingular --field p^n` used to drop the extension degree
  and run over `F_p`. It is now a usage error.
- `--subgroup full` on a curve whose order would come from the relation
  lattice now says why it has no order.

## Runs

Counted orders (`--order-from count --subgroup full`) against `(p + 1)^3`:

| run | model | p | counted #Jac | (p + 1)^3 | equal | exit | s |
|:--|:--|--:|--:|--:|:--|--:|--:|
| `count-pq-p11` | plane-quartic | 11 | 1728 | 1728 | yes | 0 | 0.1 |
| `count-c34-p11` | c34 | 11 | 1728 | 1728 | yes | 0 | 0.1 |
| `count-picard-p11` | picard | 11 | 1728 | 1728 | yes | 0 | 0.1 |
| `count-pq-p23` | plane-quartic | 23 | 13824 | 13824 | yes | 0 | 0.2 |
| `count-c34-p23` | c34 | 23 | 13824 | 13824 | yes | 0 | 0.3 |
| `count-picard-p23` | picard | 23 | 13824 | 13824 | yes | 0 | 0.1 |
| `count-pq-p47` | plane-quartic | 47 | 110592 | 110592 | yes | 0 | 1.1 |
| `count-picard-p47` | picard | 47 | 110592 | 110592 | yes | 0 | 0.2 |

The supersingular-source runs, the target round trips and the usage rows
are in [`table.md`](table.md) (35 solve, instance and verify commands, five
usage rows).

## What the runs show

These are single runs, so each line is an observation, not a claim.

- **The closed form agrees with each engine's own count.**
  - The forms engine counts the custom quartic `Y³Z = X⁴ + aZ⁴`
    (15 coefficients); the C3,4 and Picard engines count the same curve in
    their own models.
  - All three agree with `(p + 1)³` at `p = 11` and `23`. The forms and
    Picard engines also agree at `p = 47`.
  - At `p = 47` the C3,4 count is over that engine's calibrated cap (about
    `q = 40`). `--order-from count` falls back to the lattice there, and
    `--subgroup full` is refused with the new message (row
    `usage-c34-count-p47-full`).
- **One curve, three engines.** Index calculus at `p = 563, 1031, 2063`
  with `--n-bits 4,12` solved the planted `N` (47, then 43 and 43) in the
  Picard, C3,4 and forms engines.
  - All nine runs verified.
  - They used 465 to 567 group operations and took under 1.2 s each.
  - On the full order at `p = 1031` (`N = p + 1 = 1032 = 2³·3·43`),
    Pohlig–Hellman verified.
- **Large fields.** Every rho run verified, on both engines at 64, 128
  and 256 bits with a 20-bit `N`.
  - Instances take 0.3 s at 64 bits; at 256 bits, 7.8 s (forms) and
    16.6 s (C3,4).
  - The instance check `h·R = 0` on four random classes multiplies by
    `h = (p + 1)³`, about `3·log₂ p` bits.
  - A 128-bit instance with a 112-bit `N` was built by the `N`-first
    construction (2.9 s).
- **Where a 256-bit rho command spends its time.** On the forms engine the
  walk took 0.94 s (`rho.seconds`) of 46.6 s, and the instance 7.8 s.
  - By subtraction, about 38 s is the `c_J` calibration. It draws 65
    random classes from places of degree up to 3, which needs root finding
    over `F_{q³}` at a 256-bit `q`.
  - This is an inference, not a measurement. The next item measures it and
    removes it.
- **Target round trips.** The planted logarithm was recovered from the
  instance's `--base-point`/`--d1`/`--d2` in three cases:
  - a 64-bit forms-engine rho;
  - index calculus at `p = 563` on the C3,4 engine;
  - index calculus at `p = 563` on the forms engine.

  `verify` held for each planted `k` and failed (exit 1) for `k + 1`.

## Commands

```sh
bash run.sh <path to ca-ic> out
python3 table.py out > table.md
```
