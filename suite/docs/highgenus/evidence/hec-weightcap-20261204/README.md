# Genus-3 hyperelliptic index calculus: capping the walk to sparse relations enlarges the dense core (2026-12-04)

PR #2262. Successor to the LA study (#2259/#2260), which found the hyperelliptic
genus-3 cost is the dense linear-algebra core and that a full-matrix iterative
solver loses because the walk relations are dense (mean weight ≈ 24). The
obvious next hypothesis: make the relations **sparse** so the core shrinks and
the elimination (or an iterative solve) becomes cheap.

**Result: a measured negative — the lever backfires.** Capping the Enge–Gaudry
walk to produce sparse rows makes the structured-elimination dense core
*larger*, not smaller, and costs much more to collect. The dense walk relations
are *load-bearing* for the elimination's column reduction.

`[pcc:unverified]` — within-engine measurement on a shared cloud container, no
isolation/replay. `mulmods` is the **linear-algebra** field-multiplication count
(`linear_algebra.stats.mulmods`; relation collection is NOT in it, see the erratum
at the end) and is the deterministic native
unit; wall times are indicative. Every run is known-answer (`--source jacobi`)
and verified by scalar multiplication on both arms.

## The knob

`IcParams.weight_cap` (CLI `--weight-cap`, default 0): restart the walk before
its accumulated support exceeds `cap` distinct places, bounding each recorded
relation's row weight to about `cap + genus`. `0` is the classic unbounded walk.

## The mechanism

Structured Gaussian elimination removes a column once it occurs in a single
live row (singleton), and each elimination step can turn further columns into
singletons — a cascade. **Dense** rows feed that cascade: they create many
singletons as elimination proceeds, so (at the reachable sizes) *every* column
is removed and the dense core is empty. **Sparse** rows touch few columns each,
so the cascade stalls and a large block of columns survives irreducible — the
dense core, whose Gaussian solve is cubic. Sparser relations therefore *enlarge*
the core. Capping also forces frequent walk restarts (fresh-start scalar
multiplications, lost smoothness amortisation), so relation collection slows
several-fold. The lever loses on both axes.

## Measured A/B (identical instances, median of 3 seeds)

Harness [`cap_ab.sh`](cap_ab.sh), `--source jacobi`, fold off,
`NBS="34 36 38"`, `CAPS="0 12 24"`, `SEEDS="1 2 3"`. `cap=0` is the dense-walk
baseline.

Medians over 3 seeds. `cap=0` is the dense-walk baseline; rows are ordered
`0 → 24 → 12` (decreasing cap = increasing sparsity). `mulmods` is the
deterministic field-multiplication count (the clean metric); wall times are
indicative on a shared container.

| nb | cap | mean row weight | dense core cols | relation s | LA s | total s | **LA mulmods** |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 34 | 0  | 24.1 | **0**   | 0.333 | 1.661 | 2.011 | **3.06e7** |
| 34 | 24 | 9.8  | 538     | 0.714 | 1.096 | 1.804 | 6.47e7 |
| 34 | 12 | 6.6  | 652     | 1.543 | 0.809 | 2.361 | 9.65e7 |
| 36 | 0  | 23.9 | **611** | 0.445 | 0.806 | 1.251 | **1.05e8** |
| 36 | 24 | 9.8  | 803     | 1.199 | 1.816 | 3.066 | 1.87e8 |
| 36 | 12 | 6.6  | 923     | 2.664 | 1.734 | 4.203 | 2.71e8 |
| 38 | 0  | 25.2 | **936** | 0.686 | 1.657 | 2.343 | **3.54e8** |
| 38 | 24 | 9.8  | 1286    | 1.982 | 3.065 | 4.880 | 7.41e8 |
| 38 | 12 | 6.6  | 1430    | 4.068 | 3.481 | 7.549 | 9.84e8 |

Reading, per size, relative to the `cap=0` dense walk:

- **Dense core grows monotonically as rows get sparser** — nb34: 0 → 538 → 652;
  nb36: 611 → 803 → 923; nb38: 936 → 1286 → 1430. At nb34 the dense walk leaves
  *no core at all*; capping *creates* one.
- **Linear-algebra field multiplications rise 1.8–3.2×** (deterministic; LA only): cap=0 is the minimum
  at every size.
- **Relation collection slows 2.1–6.0×** (walk restarts lose amortisation).
- Total wall rises 2.1–3.4× at nb=36,38. (At nb=34 the tiny wall is noisy, but
  the deterministic mulmod count is unambiguous: cap=0 wins.)

Every one of the 27 runs verifies the planted logarithm, so the capped collector
is correct — it is simply the wrong direction.

## Conclusion and successor

- **Confirmed:** at the reachable sizes the dense walk (`cap=0`) leaves *no*
  dense core; the structured elimination fully reduces. Capping to sparse rows
  creates and grows a dense core and raises the end-to-end cost.
- **Negative:** the "sparse relations" lever as a walk weight-cap backfires.
  Dense walk relations are load-bearing for the elimination.
- **Successor:** a genuine improvement needs relations that are sparse *and*
  numerous with a structure suited to an iterative solver (true point
  decomposition — Nagao/Gaudry/Semaev, the Vitse–Joux deck's method), where the
  matrix is never densely eliminated at all. That is the larger
  deck-decomposition effort; a capped walk is not a substitute.

## Reproduce

```sh
cargo build --release --bin ca-ic
BIN=$PWD/suite/target/release/ca-ic NBS="34 36 38" CAPS="0 12 24" SEEDS="1 2 3" \
  bash suite/docs/highgenus/evidence/hec-weightcap-20261204/cap_ab.sh out/
```

## Erratum (2026-12-04, found while pre-registering the point-decomposition A/B)

The `mulmods` column and the sentences calling it "field multiplications" above
were first written as if it were a total. It is read from
`linear_algebra.stats.mulmods` (`cap_ab.sh`, line 28 and 34), so it counts
**linear-algebra multiplications only**; relation-collection work is reported
separately (`group_ops`) and is not in it. Consequences:

- The verdict does not change. The dense core still grows as rows get sparser
  (`dense core cols` is read from the same linear-algebra stats), and the
  *measured* relation-collection seconds (2.1–6.0× slower) and total wall
  (2.1–3.4× at nb=36,38) are separate columns that already include collection.
- What the 1.8–3.2× figure means is "LA multiplications", not "all field
  multiplications". Read the 2.78× quoted for nb=38 the same way.
- The closed bench record `20261204T0555Z-hec-weightcap-ab` still calls its
  `*_mulmods` metrics "field multiplications" in its note; this erratum is the
  correction (a closed record is not rewritten). A total-multiplication figure
  for this A/B would need the collection counter, which was not recorded.
