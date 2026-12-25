# `ic hec`: the cost of the relation-lattice order phase; local development checks, 2026-12-03

Workspace goal item 29. These are not benchmark records. They are single
runs on one 4-core x86_64 cloud container, with no isolation, and timings
are for orientation only. `[pcc:unverified]`

## What changed

When the group order is unknown (random curves over small fields, or
`--order-from lattice`), the run first collects relations over the factor
base. It then takes `h`, the gcd of three maximal minors' determinants
(CRT over primes just below `2^61`), and checks `h·P = 0` for every
place. This phase was the largest part of these runs. Its integer work was
not counted, so the §5a band could not price lattice rows (item 28).
Commit `aa7a6a1af`:

1. **Counts the minors.** Multiplications modulo the CRT primes (row
   selection modulo the first prime, every determinant modulo every prime
   until the CRT is stable, pivot inverses included) are reported in
   `group.order_phase.mulmods` and in `index_calculus.order_phase_mulmods`.
   That covers direct runs and Pohlig–Hellman runs whose sub-runs used the
   order phase.
2. **Reports where the time goes.** `seconds_by_part` (relations, minors,
   annihilation checks, plant) and `group_ops_by_part`, which adds up to
   the phase's `group_ops`. Also each minor's bits.
3. **Runs a call's three minors in parallel**, one per rayon worker. The
   row orders are drawn from the seed one after the other, as before, so
   `h`, the counts and every instance are unchanged.
4. **Checks half the places on hyperelliptic curves.** Above a split `π`
   the places are `P` and `P̄ = −P`, and `h·(−P) = −(h·P)`. A place whose
   negation was checked is certified without a multiplication
   (`annihilation_by_negation`).
5. **Plans the bound with the order phase in the score.**
   - With the order from the lattice, each candidate bound is scored on
     its predicted relations on every place, minors and checks (in
     products, one multiplication modulo a 61-bit prime counted as one
     product), in walk trials.
   - The smoothness probabilities use the curve's own places, counted by
     degree up to the largest bound the cap admits.
   - `--lattice-fb-cap` rises from 600 to 2000 places.
   - The model is in `IC_HEC_CLI.md`, "Factor-base bound".

## Arms

| arm | commit | binary BLAKE3 | outputs |
|:--|:--|:--|:--|
| before | `e532d8fe8` (the code of `865f844af`) | `6df23cb154e210900c55b95648a8bee0cfb42753687bb877c872f342a2c5ce13` | `out-before/` |
| after | `aa7a6a1af` | `4a674279458b6e385124f91b7ad54aa735d188370412d1f9dd6e20fc2d8ddaae` | `out-after/`, `out-band/`, `out-oldbound/` |

- Both arms ran [`run.sh`](run.sh): 27 commands, with the same seeds, on
  16 curves across five engines (hyperelliptic genus 4 to 32 over `F_3`
  to `F_211`, trigonal genus 4, Picard, C3,4, and a plane quartic over
  `F_103`).
  - Eleven curves run twice: at full order (`--subgroup full`,
    Pohlig–Hellman) and on the prime subgroup.
  - Five more run on the prime subgroup only.
- Every report observes its arm's commit with `git_dirty: false` and its
  binary's BLAKE3. All commands exited 0 with empty stderr.
- Every run verified its logarithm against the planted one, in both arms.
- [`band.sh`](band.sh): 14 prime-subgroup runs with `--rho`.
- [`oldbound.sh`](oldbound.sh): the after binary at the before arm's
  bounds for the four rows whose bound changed.
- `out-noise/` ([`aa.sh`](out-noise/aa.sh)): both binaries interleaved,
  three times each, on two rows whose bound did not change.
  `binary_blake3` names the arm; the checkout was at `aa7a6a1af`.
- `out-design/` ([`design.sh`](design.sh)): the runs that set the model's
  constants, on the before binary, at forced bounds with
  `--lattice-fb-cap 2000`. Two of them, `g20-f7-B4` and `g24-f5-B5`, say
  `git_dirty: true`: the source was being edited while they ran. Their
  binary is still the before arm's, BLAKE3 `6df23cb1…`.

## Before/after

From [`table.py`](table.py) ([`table.md`](table.md)). Selected rows:

| run | B | places | order phase s | IC + order phase group ops | IC field products | seconds_total |
|:--|:--|:--|:--|:--|:--|:--|
| `g24-f5` | 4 → 5 | 190 → 791 | 286.7 → 62.1 | 5 688 946 → 45 515 | 108.6·10⁹ → 16.5·10⁹ | 303.5 → 63.6 |
| `g20-f7` | 3 → 4 | 148 → 740 | 94.5 → 15.3 | 74 979 → 39 248 | 20.9·10⁹ → 3.05·10⁹ | 98.7 → 16.0 |
| `g20-f7-full` | 3 → 4 | 148 → 740 | 94.8 → 15.0 | 182 014 → 39 028 | 23.6·10⁹ → 3.09·10⁹ | 106.4 → 15.9 |
| `g24-f3` | 7 → 6 | 450 → 180 | 2.5 → 1.4 | 24 578 → 6 797 | 0.55·10⁹ → 0.40·10⁹ | 2.6 → 1.7 |
| `g10-f11` | 3 → 2 | 501 → 58 | 1.6 → 1.1 | 28 092 → 5 310 | 0.11·10⁹ → 0.15·10⁹ | 1.7 → 1.2 |
| `g28-f3` | 7 | 494 | 8.2 → 7.0 | 40 044 → 22 791 | 2.25·10⁹ → 1.92·10⁹ | 8.9 → 7.9 |
| `g32-f3` | 7 | 526 | 30.7 → 30.6 | 50 159 → 31 067 | 9.76·10⁹ → 9.19·10⁹ | 32.6 → 32.9 |
| `g12-f5` | 4 | 186 | 0.2 → 0.1 | 10 302 → 6 612 | 0.05·10⁹ → 0.04·10⁹ | 0.3 → 0.3 |

The sum of `seconds_total` over the 27 runs fell from 627.7 to 213.9 s.

## What the runs show

These are single runs, so each line is an observation, not a claim.

- **Where the bound did not change** (22 of 27 runs), the instance is the
  same: planted `k`, `h` and `N`.
  - **Hyperelliptic curves.** The order phase's group operations fell by
    46–49%: half the places are now certified by negation. The index
    calculus with the order phase fell by 21–43% (`g28-f3` 40 044 →
    22 791), and its field products by 2–25%. The exception is
    `g4-f211-full`, whose digits were all solved by baby-step giant-step,
    so the order phase is not charged to the index calculus; it is
    unchanged.
  - **The other engines** (trigonal, Picard, C3,4, plane quartic) have
    unchanged group operations. Their products rose 0.5–6.6%: the plan
    now counts the places up to a larger bound than it uses (trigonal:
    640 places at `B = 2`, to use 39 at `B = 1`). That count is charged to
    the factor base.
- **Time.** `g20-f5` (10.2 → 11.5 s) and `g16-f7` (5.4 → 6.1 s) look
  slower, with the same relations and fewer products. Interleaved,
  three runs each (`out-noise/aa.tsv`):

  | run | before | after |
  |:--|:--|:--|
  | `g16-f7` | 5.6–6.5 s | 5.9–6.4 s |
  | `g20-f5` | 10.5–12.0 s | 9.8–10.5 s |

  That is noise on this container, not a change.
- **Where the time goes now** (`seconds_by_part`):
  - Relations are the largest part of the order phase on every
    hyperelliptic curve from genus 8: 28.0 of 30.6 s on `g32-f3`, 56.0 of
    62.1 s on `g24-f5`.
  - The minors take the most on the new, larger bases: 3.6 of 15.3 s on
    `g20-f7` and 4.4 s on `g24-f5`. Elsewhere they take 1.1–1.2 s on
    `g32-f3` and 0.75 s or less.
  - On the genus-3 Picard, C3,4 and plane-quartic curves, the checks are
    the whole order phase (0.3–0.5 s); on the trigonal curve, about half.
    These engines' additions cost about 20 000 products, and no negation
    pairing applies.
- **Multiplications modulo the CRT primes** run from 0.17·10⁶ (trigonal)
  to 1.67·10⁹ (`g24-f5`, 791 places).
- **The bound model is pessimistic.** On the hyperelliptic rows its
  predictions against the counts:
  - minors: 2.0–3.9 times the counted multiplications (the rows are sparse
    and zeros are skipped);
  - relation trials: 0.8–1.9 times the trials made.

  It errs toward smaller factor bases. Fitting it is open.

## The bound change against the old bound (§5a band)

Each changed row was rerun on the after binary at its old bound
([`bound_band.py`](bound_band.py), [`bound_band.md`](bound_band.md)). Every
rerun reproduced the before arm's instance and logarithm.

The index calculus in additions is its products divided by `c_J`. The
native work outside the additions is the linear algebra's multiplications
mod `N` plus the order phase's multiplications modulo its CRT primes,
priced at 0, 0.1 and 1 GAE each:

| curve | B old → new | IC in additions | native mulmods | new / old at 0 / 0.1 / 1 GAE | order holds | seconds_total |
|:--|:--|:--|:--|:--|:--|:--|
| `g10-f11` | 3 → 2 | 20 762 → 42 796 | 198 862 588 → 448 747 | 2.06 / 0.00 / 0.00 | no | 1.0 → 1.2 |
| `g24-f3` | 7 → 6 | 17 771 → 18 534 | 180 137 912 → 11 833 146 | 1.04 / 0.07 / 0.07 | no | 2.0 → 1.7 |
| `g20-f7` | 3 → 4 | 1 058 629 → 154 851 | 8 118 331 → 1 356 124 544 | 0.15 / 72.58 / 147.79 | no | 101.5 → 16.0 |
| `g24-f5` | 4 → 5 | 4 031 640 → 613 042 | 29 166 206 → 1 674 540 024 | 0.15 / 24.19 / 50.46 | no | 315.2 → 63.6 |

**The band does not rank any of the four bound changes.**

- On `g20-f7` and `g24-f5`:
  - The new bound needs 6.6–6.8 times fewer additions, and ran 5.0 and
    6.3 times faster.
  - It also does 57 and 167 times more multiplications modulo 61-bit
    primes. At 0.1 GAE each, those outweigh the additions.
- On `g10-f11` and `g24-f3`, it is the other way round: more additions,
  far fewer multiplications.
- The plan prices one such multiplication as one field product, about
  `1/c_J` GAE (0.00004–0.0003 here). That is inside the band but far below
  its 0.1.
- On `g10-f11` the old bound was also faster on the new code (1.0 s
  against 1.2 s). The parallel minors and halved checks made `B = 3`
  cheaper than the plan assumed.
- `--lattice-fb-cap 600` makes their larger bases inadmissible (728 and
  829 estimated places), so those two rows plan their old bounds again.

What did improve at every price is the work at a fixed bound. Same-bound
rows have equal multiplications in both arms (the same minors), fewer
group operations and fewer products on every hyperelliptic curve.

## Index calculus against rho (§5a band)

From [`band_table.py`](band_table.py) ([`band.md`](band.md)): 14
prime-subgroup runs with `--rho`, of 12 to 30 bits. The order phase is
charged to the index calculus only: rho is given `N` from it.

- **Index calculus above rho at every price** on 12 rows. At 0 GAE the
  ratio runs from 2.36 (`g8-f17`) to 41.5 (`g20-f5`).
- **Not ranked** on `g12-f5` (0.48 / 57.1 / 567) and `g16-f5`
  (0.80 / 57.5 / 567). The index calculus needs fewer additions than rho
  (8 471 against 17 761, and 21 597 against 26 866), but its minors'
  10–15·10⁶ multiplications outweigh that at 0.1 GAE.

The ratios are the distance remaining, not a pass/fail result.

## Commands

```sh
bash run.sh <before binary> out-before
bash run.sh <after binary> out-after
python3 table.py out-before out-after > table.md
bash band.sh <after binary> out-band
python3 band_table.py out-band > band.md
bash oldbound.sh <after binary> out-oldbound
python3 bound_band.py out-oldbound out-after > bound_band.md
```
