# `ic hec`: Pohlig–Hellman sub-runs reuse the relations already collected, and report field operations; local development checks, 2026-12-03

Workspace goal items 27 and 28. These are not benchmark records. They are single
runs on one 4-core x86_64 cloud container, with no isolation, and timings
are for orientation only. `[pcc:unverified]`

## What changed

A planted `D₁` of composite order is solved by Pohlig–Hellman, digit by
digit. A digit modulo a prime above the baby-step giant-step threshold is
solved by a sub-run of index calculus. Before, every sub-run built its own
factor base and collected its own relations. Now each one starts from the
factor base and relations kept so far, and collects only what its prime
still needs, usually the 6 walk relations that tie in its targets
(`--anchors`):

- **Relation-lattice curves.** The order phase collects relations over a
  factor base to find `h`. They are relations among factor-base places
  alone, which hold whatever the target, so the first sub-run starts from
  them.
- **Several sub-runs on one curve.** The next sub-run also gets the earlier
  sub-run's homogeneous relations and its rows `Σ c_i P_i = α·D₁ + β·D₂`.
  Those rows' targets have order `q`, so for another prime `q'` they have
  no `q'`-part and the row is homogeneous modulo `q'`. Such rows are
  replayed against the targets they were found with.

**Accounting.** On a relation-lattice curve the index calculus now charges
the factor base and the order phase when a sub-run used their relations
(`index_calculus.order_phase_group_ops`). A direct run on such a curve
already did. `group_ops_total` includes them.

## Arms

| arm | commit | binary BLAKE3 | outputs |
|:--|:--|:--|:--|
| before | `850597e2a` (adds `--bsgs-below-bits`, otherwise the code before) | `bec6082a75cab339172c73496f4eb53d979b22db755fd54be8861f9744d5043c` | `out-before/` |
| after | `1fda74109` | `1f9f6a18e85b529b8c61f0e8cbf9c73468ba9dbefe88810fc4a1f7e2bb13d7f2` | `out-after/` |

- Both arms ran [`run.sh`](run.sh), the same 14 commands with the same
  seeds. Every report observes its arm's commit with `git_dirty: false`.
  All 28 commands exited 0 with empty stderr.
- `--bsgs-below-bits` was committed alone first, so that the before arm
  could give known-order curves several sub-runs. At its default (24),
  reports are identical to the commit before it, apart from timings
  (checked on `g12-f5`).
- The curves:
  - **Relation-lattice curves:** random hyperelliptic curves of genus 12
    to 32 over `F_3`, `F_5` and `F_7`, whose full order has a prime above
    `2^24`, plus `g4-f211-b4`, a genus-4 curve over `F_211` with three
    sub-runs.
  - **Known orders:** Jacobi-sum curves of genus 3 to 5 with two sub-runs
    each.
  - **Supplied targets:** two runs that take a lattice run's printed
    targets back as `--d1/--d2` (item 22's held-targets path).

## Before/after

From [`table.py`](table.py) ([`table.md`](table.md)). For each
index-calculus sub-run: the prime's bits, the factor-base places, the rows
reused plus the rows collected, its group operations, and its seconds.

The last two columns are the index calculus's group operations with the
order phase, compared on the same footing:

- before: the method total plus `group.order_phase.group_ops`;
- after: the method total, less the factor base's share.

| run | sub-runs before | sub-runs after | IC + order phase, group ops | seconds_total |
|:--|:--|:--|:--|:--|
| `g12-f5` | 26 bits: 192 places; 0 + 216 rows; 5417 ops | 192; 216 + 6; 2657 | 13 179 → 10 419 | 0.4 → 0.3 |
| `g16-f5` | 30 bits: 832; 0 + 856; 18 018 | 212; 236 + 6; 3806 | 32 140 → 17 928 | 1.9 → 1.2 |
| `g16-f7` | 27 bits: 683; 0 + 707; 43 103 | 135; 159 + 6; 9790 | 52 410 → 19 097 | 7.2 → 6.5 |
| `g28-f3` | 25 bits: 1307; 0 + 1331; 54 141 | 499; 523 + 6; 4429 | 89 995 → 40 283 | 15.2 → 9.9 |
| `g32-f3` | 42 bits: 1333; 0 + 1357; 180 570 | 535; 559 + 6; 13 431 | 219 972 → 52 833 | 61.3 → 36.8 |
| `g20-f7` | 44 bits: 4101; 0 + 4125; 206 806 | 148; 172 + 6; 167 940 | 220 880 → 182 014 | 111.3 → 112.0 |
| `g4-f211-b4` | three: 3202, 3885, 5281 ops | three: 463, 660, 1939 | 22 712 → 13 406 | 0.3 → 0.2 |
| `g3-j1-b7` | 1978, 3644 | 1978, then 318 + 6 rows: 1657 | 5622 → 3635 | 0.1 → 0.0 |
| `g4-j4-b6` | 1605, 2930 | 1605, then 204 + 6: 1639 | 4543 → 3252 | 0.0 → 0.0 |
| `g4-j6-b7` | 4152, 6519 | 4152, then 168 + 6: 2342 | 10 671 → 6494 | 0.1 → 0.1 |
| `g5-j2-b9` | 15 107, 19 290 | 15 107, then 222 + 6: 3308 | 34 397 → 18 415 | 0.4 → 0.2 |
| `g16-f5-supplied` | 18 038 | 3578 | 31 382 → 16 922 | 1.7 → 1.2 |
| `g32-f3-supplied` | 173 810 | 7506 | 213 333 → 47 029 | 57.7 → 31.6 |

`g16-f5-rho` adds rho. Its index-calculus rows equal `g16-f5`'s, and rho
recovered the planted logarithm in both arms.

## What the runs show

These are single runs, so each line is an observation, not a claim.

- **Every logarithm is unchanged.** Every run recovered the planted
  logarithm in both arms, and both supplied runs recovered the same value.
- **Group operations fell on every row.** The index calculus with the order
  phase did 52 833 group operations instead of 219 972 on genus 32 over
  `F_3` (−76%). The other lattice curves fell by 18% to 64% (`g20-f7`
  −18%, `g12-f5` −21%, `g16-f7` −64%), the known-order curves by 28% to
  47%, and the supplied runs by 46% and 78%.
- **A second sub-run on a known-order curve needs only its anchors.** It
  reused all of the first sub-run's rows: 318, 204, 168 and 222. Those
  include the first sub-run's walk rows with targets, which are
  homogeneous modulo the second prime.
- **The reused factor base can be small, and then anchors are dear.**
  - The order phase builds its factor base under the relation-lattice cap
    (600 places).
  - On `g20-f7` that gave 148 places, where the sub-run alone would have
    taken 4101. Each of the 6 anchors then cost about 28 000 group
    operations, and the sub-run did 167 940 instead of 206 806.
  - Its wall time did not move: the order phase takes 95–101 s of the
    112 s, for 172 relations. That cost is the next thing to look at, not
    addressed here.
- **Wall time** fell where the sub-run dominated: 61.3 → 36.8 s on genus
  32, 15.2 → 9.9 s on genus 28. On genus 32 the order phase (32–34 s) is
  now most of the run.

## Field operations in Pohlig–Hellman reports (item 28)

A Pohlig–Hellman report had no `field_ops` section. Commit `865f844af`
adds one:

- each digit's `field_ops_here`: its baby-step giant-step, or its whole
  sub-run, which runs on the calling thread;
- the method totals, summed over their digits;
- for the index calculus on a relation-lattice curve, the factor base and
  the order phase (`field_ops.order_phase`);
- `c_J`, and both methods in additions.

Each sub-run also reports its own `field_ops` and its multiplications mod
`q` (`linear_algebra_mulmods`).

**Arm.** `out-fieldops/` holds [`run.sh`](run.sh)'s 14 commands plus
[`fieldops.sh`](fieldops.sh)'s 5 with `--rho`, at `865f844af` (clean),
binary BLAKE3
`6df23cb154e210900c55b95648a8bee0cfb42753687bb877c872f342a2c5ce13`. All 19
exited 0 with empty stderr.

On the 14 shared commands every recovered logarithm, every method's group
operations and every `group_ops_total` equal the `out-after/` arm's: item
28 adds counts and changes nothing else.

From [`fieldops_table.py`](fieldops_table.py) ([`fieldops.md`](fieldops.md)):

- **The counts add up on every report.** Each method's products equal the
  sum of its digits' (plus the order phase for the index calculus on
  lattice curves). Each digit's count covers its sub-run's own, and the
  total covers both methods.
- **The order phase is most of the index calculus's field work on lattice
  curves.** In products:

  | run | order phase | index calculus |
  |:--|--:|--:|
  | genus 32 / F_3 | 9.1·10⁹ | 10.1·10⁹ |
  | genus 20 / F_7 | 19.5·10⁹ | 23.6·10⁹ |
  | genus 16 / F_5 | 0.20·10⁹ | 0.26·10⁹ |

  The order phase's factor base is capped at 600 places for the relation
  lattice, so its relations are hard to find. On genus 20 over `F_7`,
  bound 3 leaves 148 places and degree-20 divisors that are rarely
  3-smooth.

**Index calculus against rho (§5a band).** The linear algebra is native
work the additions do not include. It is priced at 0, 0.1 and 1 GAE per
multiplication mod `q`, and two arms are ranked only where the order holds
across that band. Only the known-order curves are priced:

| run | N bits | IC in additions | LA mulmods | IC at 0 / 0.1 / 1 GAE per mulmod | rho in additions | IC / rho at 0 / 0.1 / 1 | order holds across band |
|:--|--:|--:|--:|:--|--:|:--|:--|
| `g3-j1-b7-rho` | 25 | 5 921 | 321 253 | 5 921 / 38 047 / 327 174 | 3 411 | 1.74 / 11.15 / 95.91 | yes: IC above rho |
| `g4-j6-b7-rho` | 30 | 10 807 | 206 561 | 10 807 / 31 464 / 217 368 | 5 819 | 1.86 / 5.41 / 37.35 | yes: IC above rho |
| `g5-j2-b9-rho` | 39 | 31 962 | 432 324 | 31 962 / 75 194 / 464 286 | 29 404 | 1.09 / 2.56 / 15.79 | yes: IC above rho |

On these three rows, index calculus is above rho at every price. The ratio
is the distance remaining, not a pass/fail result.

The relation-lattice rows (`g12-f5-rho`, `g16-f5-rho`, `g4-f211-b4-rho`)
are not priced here. Their index calculus includes the order phase, whose
determinants of sampled minors (multiplications mod 61-bit primes) are not
counted yet, so the band would leave out native work of the
index-calculus arm. `fieldops.md` lists their ratios without that work,
for orientation only. Counting those multiplications is item 29.

## Commands

```sh
bash run.sh <before binary> out-before
bash run.sh <after binary> out-after
python3 table.py out-before out-after > table.md
bash run.sh <item-28 binary> out-fieldops
bash fieldops.sh <item-28 binary> out-fieldops
python3 fieldops_table.py out-fieldops > fieldops.md
```
