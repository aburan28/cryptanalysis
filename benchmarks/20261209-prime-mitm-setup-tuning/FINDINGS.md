# Prime-field MITM index-calculus setup: wall-time tuning

Task: pure-speed (wall-time) tuning of the prime-field MITM index-calculus
pipeline (`ca-icx run <curve> --oracle mitm`, prime-abscissa factor base). No
mathematical/algorithmic change. Branch
`claude/ic-prime-mitm-setup-perf-20261209`, PR #2560.

**Outcome: null result for the safe optimizations tried. The engine is left
unchanged.** This directory lands the reusable A/B measurement harness and the
baseline so a future, carefully-scoped iteration starts measured.

## What was measured

Reproducible instance (the CLI's old `bench` subcommand is now `run`):

```
ca-icx run secp256k1 --bits 20 --factor-base prime-abscissa:size=256 \
        --oracle mitm --repeats <R> --rho-runs 0 --seed 20260922 --json
```

`--bits 20` selects a 20-bit prime analogue (the max analogue size). Metric:
`decomposition.setup.wall_ns` per report (the pair-table build), which is
~87 % of `wall_seconds` for this config and the single dominant wall cost.

Correctness gate (the invariant a pure-speed change must preserve): the
integer-count fingerprint — a SHA-256 over every non-wall integer/bool/string
leaf of `result.reports` (`total_gae`, `setup` `gae`/`adds`, `relations`,
`rows`, `rank`, factor-base counts, …) — must stay **byte-identical**, and
`verified` must stay true. Only wall fields may move. This mirrors the integer
fingerprint parity check in `benchmarks/20261120-ic-parallel/scaling.py`.

## Cost model vs. wall time

`decomposition.setup.gae = 65792 = a·(a+1)` for `a = 256` folded abscissae is a
**deterministic cost MODEL** (`scalar_adds` = the group additions the scalar
build would charge), not wall time. It must not change — changing it would be
an accounting/relabelling change, which the success criterion excludes.

Setup wall scales as the pair count (~`a²`), confirmed on the baseline binary:

| size | setup gae | setup_ns median | ns / gae-unit |
|-----:|----------:|----------------:|--------------:|
|   64 |     4 160 |         102 730 |         24.7  |
|  128 |    16 512 |         454 791 |         27.5  |
|  256 |    65 792 |       2 027 802 |         30.8  |
|  512 |   262 656 |       9 515 997 |         36.2  |

The per-pair cost rises with size (24.7 → 36.2 ns), consistent with the growing
cache footprint of the pair-witness map during inserts/probes.

## Hypothesis tried and rejected

**H1 — remove the per-pair temporary round-trip in `flush_pairs`.** The build
computed each abscissa, pushed `Some(x)` into a `Vec<Option<u64>>` plus a
witness `Vec`, then `insert_abscissae` re-iterated and matched the map enum.
Replaced with a single matched-once `insert_one` inserting straight from the
compute loop (buffers removed).

- Correctness: fingerprint **byte-identical** (`34e44f9b61d5778f`), verified.
- Interleaved A/B (40 rounds × 20 repeats, alternating arms to cancel load
  drift): min ratio tuned/baseline **1.009**, median **1.006** — i.e. ~1 %
  *slower*, inside the ~3 % run-to-run noise floor. **Neutral; rejected.**

Why: at the default build chunk (1024) the temp buffers (~24 KB) are
L1/L2-resident, so eliminating them saves no memory traffic; the real cost is
the intrinsic O(a²) field multiplications plus hash-map inserts, neither of
which this change touches.

## Why no safe win was landed

The build is already near-optimal for its algorithm: Montgomery batch inversion
(one field inversion per chunk), a tight single-word Montgomery REDC, an
exactly-sized pair-witness map (`a·a+1` ≈ the `a²` inserts), and the storage
enum already hoisted out of the per-pair loop. The per-cross-pair field work
(2 mul + 2 sqr + 2 from_mont) is minimal — the shared-`inv²` refactor would use
*more* multiplications, not fewer.

Remaining avenues were judged poor risk/reward under the byte-identical-count /
"sabotage is assumed" discipline:

- **Montgomery-form map keys** (skip ~`a²` `from_mont` at build; `to_mont` the
  ~5× fewer probe queries): a plausible ≤ ~5 % build win, near the noise floor,
  but it changes the key representation across the build, every probe `get()`
  site, `same_entries`, and the binary-family Wide path — shared cross-family
  code. Not worth the correctness risk for a sub-noise gain without exhaustive
  verification of every lookup site.
- **Direct-addressed table for the Compact (small-p) path**: at the `--bits 20`
  analogue `p ≈ 2²⁰`, a `p`-sized array (~4 MB) has *worse* random-access cache
  behaviour than the ~256 KB hash map, and only ever helps the small-prime
  path (real large-curve runs use the u64 `Wide` map, where direct addressing
  is impossible).

## Reproduce

```
cargo build --release --bin ca-icx          # from suite/
# single-binary stats (invocations × repeats):
python3 benchmarks/20261209-prime-mitm-setup-tuning/measure.py <bin> 30 20 20260922
# interleaved A/B (rounds × repeats), min/median ratios:
python3 benchmarks/20261209-prime-mitm-setup-tuning/ab.py <binA> <binB> 40 20 20260922
```

Both scripts print the integer-count fingerprint set; a landed speed change is
valid only when both binaries report the **same single fingerprint** and
`verified` is true.

## Next iteration (if continued)

Carefully-scoped Montgomery-key experiment with an audit of every `get()` site;
or retarget to a cost that matters at the scaled/real-curve regime (the
decomposition walk `trials`, the linear-algebra stage, or the `Wide` large-`p`
map path) rather than the toy-analogue setup build.
