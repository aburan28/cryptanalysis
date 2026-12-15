# Superelliptic-quartic automorphism fold: pre-registered ablation measurement (study `pq-fold-20261209`)

Successor (a) to the `../pq-diem-20261208/` NULL study (lever 5 of 8 of the owner's parallel "All in parallel" programme; orchestrator GO 2026-12-09).
Pre-registration: [`PREREG.md`](PREREG.md) (frozen before any pilot or measured run) with a dated **Amendment 1** fixing the reporting frame. Runner
[`fold_ab.sh`](fold_ab.sh); summarizer [`fold_summary.py`](fold_summary.py) (recomputes every table below from the raw run JSONs). Everything here is
`[pcc:unverified]` — a within-engine A/B on one shared cloud container with seven sibling lever sessions contending for CPU; counted units are primary,
wall is secondary.

## What this measures (and what it does NOT claim)

The automorphism fold `y -> zeta_m*y` (`m = 3` Picard `y^3 = F4`, `m = 4` quartic-y4 `y^4 = F3`) groups the factor-base places into `sigma`-orbits,
one linear-algebra column per orbit instead of one per place. **The fold is DEFAULT-ON in the shipped quartic engine** (`--no-fold` *de-optimizes* it).
So this is an **ablation of an existing default-on feature** — a mechanism measurement of *what the fold buys, and where it is inert* — **not** an
improvement over the baseline of record. The **baseline of record is the default (folded) configuration**; `--no-fold` is the ablation reference. The
improvement-over-baseline-of-record comparison (the default/folded arm vs the null study's `base` arm on the same instances) is **out of scope and not
made**: the null study ran random plane quartics, which have no nontrivial automorphism (fold inert) — different curves and groups (Amendment 1).
`[pcc:unverified]`

## Provenance

- Binary `ca-ic`, `software.binary_blake3` `9d2045e272d7ede37e52d51fe19e81993f8cd142efd119667dd498bf790d614e` (the same executable as the null study;
  no engine change — the fold was already implemented). `RAYON_NUM_THREADS=1`; per-cell host loadavg in `out/fold_measured/host.log` (contention
  matters — wall is secondary). PREREG + runner + summarizer frozen at commit `966bfecb1`; Amendment 1 at `5c3fbd1b03d3`.
- Bench record `benchmarks/records/20261209T0145Z-pq-fold-line-ic.json` (problem `ic:pq-fold-e2e`). Raw run JSONs in `out/fold_measured/` (archived
  with the record; see "Raw data").

## Headline

Medians over the three frozen seeds. Picard ladder P ∈ {1009, 2011, 4021, 6007, 8011} (`p = 1 mod 3`); quartic-y4 p=1009 is a single-point check
(`p = 1 mod 4`), outside the scaling fit. Full tables: [`tables_as_frozen.md`](tables_as_frozen.md). `[pcc:unverified]`

| item | measured result |
|---|---|
| end-to-end path | verified at all 18 cells (fold and nofold recover the same logarithm; E0 holds) |
| **E0 identity gate** | **PASS** at all 18 cells (fold/nofold agree on recovered log, `group.n`, `factor_base.size`, lines smooth, LA **rows**; the fold changes only columns, mulmods, group_ops, field_ops, timings) |
| **fold column cut** | LA columns **≈÷3** (picard, ratio 0.333–0.335) and **exactly ÷4** (quartic-y4, 3/3 seeds). Not exactly ÷m on picard: `fold_cols × m ≠ nofold_cols` in **10 of 18** cells, per-seed ratio 0.3328–0.3347 (orbit sizes are uneven where a place is fixed by the automorphism) |
| **fold LA-mulmods cut** | ratio falls **0.45 → 0.32 → 0.27 → 0.27 → 0.23** along the picard ladder (÷2.2 up to ÷4.3) |
| **fold `total` cut** | ratio falls **1.00 → 0.96 → 0.81 → 0.63 → 0.43** — the fold buys more as p grows; **robust** (S_8, S_32) at p ≥ 2011 |
| **mechanism (H4), confirmed** | LA share of `total` rises **0.018 → 0.088 → 0.327 → 0.518 → 0.758**; relation-collection share falls **0.983 → 0.242**; **crossover at p ≈ 6007** — this is why the fold's `total` cut grows with p |
| **scaling (H3)** | fold `total` slope **0.74 [0.53, 0.79]** vs nofold **1.11 [0.90, 1.18]** — disjoint CIs: the fold lowers the `total` scaling exponent in p **over the measured range** (nb ~16–31; no extrapolation) |
| distance to rho | **not comparable across cells, and carries no usable signal** (see H2): each cell has its own `(p, nb)`; IC cost tracks p, rho tracks nb; per-curve realized nb spans **16–33** non-monotonically, and the per-seed ratio spans over an order of magnitude *within* a single cell (0.24–8.21 at p=1009). The rho model used is also **weaker than the PREREG describes** (no negation map, ~1.41× favourable to IC). **No beats-rho claim at any cell, including the three reading below 1** |
| A/A replay | every counted unit identical pass-1 ↔ pass-2 (24/24); seconds swing ±~20 % (container contention) |
| framing | **ablation of a default-on feature** — the fold robustly reduces the counted units, growing with p; this is what the shipped default buys, not a new improvement over the baseline of record |

## Identity gate E0

Per (model, P, seed), over `fold` and `nofold`: `index_calculus.recovered`, `group.n`, `factor_base.size`, `relations.lines.smooth` and
`linear_algebra.stats.rows_in` are equal — the fold changes only the column count and the accounting, never the recovered math. **PASS at all 18
cells; 0 FAILED.** (Unlike the null study, E0 excludes `columns_in`, which the fold is designed to cut.) `[pcc:unverified]`

## The fold, as an ablation (H1)

**Statistical convention (needed to reproduce these digits).** Every ratio in this README and in `tables_as_frozen.md` is a **ratio of medians**
(median over the three seeds of the numerator, divided by the median of the denominator), as the frozen summarizer computes it — *not* a median of
per-seed ratios. The two differ by up to ~6 %: the largest divergences are the LA-mulmods ratio at p=4021 (0.267 vs 0.284, 6.4 %) and p=2011 (0.316 vs
0.334, 5.8 %) and the H4 LA share at p=4021 (0.327 vs 0.308, 5.9 %); also e.g. the p=6007 `total` ratio 0.626 vs 0.620 and the p=8011 folded rho
distance 11.5 vs 10.9. Every verdict below (the column cut, the crossover size, the slope ordering, E0, A/A determinism) is unchanged under either
convention. One presentational artifact of the convention: because numerator and denominator medians can come from different seeds, the H4 LA and
relation shares need not sum to 1 (they sum to 1.042 at p=4021 and 0.989 at p=6007; per-seed they sum to exactly 1 by construction).
`[pcc:unverified]`

<!-- from tables_as_frozen.md; medians over 3 seeds -->

| model:P | m | nb | fold/nofold cols | fold/nofold mulmods | fold/nofold total | counted-unit robust (S8,S32)? | seconds-incl. verdict |
|---|--:|--:|--:|--:|--:|:--|:--|
| picard:1009 | 3 | 17 | 0.335 | 0.451 | 1.00 | no (inert at tiny nb) | no reduction |
| picard:2011 | 3 | 27 | 0.333 | 0.316 | 0.962 | yes | reduces (3/3 seeds) |
| picard:4021 | 3 | 26 | 0.333 | 0.267 | 0.805 | yes | reduces (3/3 seeds) |
| picard:6007 | 3 | 31 | 0.333 | 0.265 | 0.626 | yes | **False** (frozen rule) — fold *slower*: 3.497 s vs 3.486 s, faster in 1/3 seeds* |
| picard:8011 | 3 | 19 | 0.333 | 0.234 | 0.430 | yes | **False** (frozen rule) — fold *slower*: 5.509 s vs 4.328 s, faster in 0/3 seeds* |
| quartic-y4:1009 | 4 | 20 | 0.25 | 0.218 | 1.03 | no (inert/slightly worse at tiny nb) | no reduction |

The fold **robustly reduces the counted units** (`total`, S_8, S_32) at every picard size p ≥ 2011, and the reduction **grows with p** (to ÷2.3 in
`total` at p = 8011). At the smallest sizes (p=1009, quartic-y4 p=1009) it is inert-to-slightly-negative on `total` — the orbit bookkeeping is not
repaid when the linear algebra is a tiny share of the cost.

`*` **At p = 6007 and p = 8011 the frozen "reduces" verdict is `False`, and the median end-to-end seconds are actually *higher* for the folded arm**
(3.497 s vs 3.486 s, and 5.509 s vs 4.328 s), with the fold faster in only 1/3 and 0/3 seeds. So at the two largest sizes the fold cuts the counted
units substantially while **not** making the run faster in wall-clock terms here. Part of that is the ±~20 % A/A contention floor from the seven
sibling lever sessions sharing the container, and part may be real orbit bookkeeping cost; **this measurement cannot separate the two**, so no
wall-clock benefit is claimed at any size, and the frozen `False` stands. Counted units are primary exactly for this reason. This is the **ablation
effect** (what the default-on fold buys in counted units), not an improvement over the baseline of record. `[pcc:unverified]`

## Where the cost is, and the LA-overtakes-relation-collection crossover (H4)

The mechanism behind the size-growing `total` cut, tested directly (Amendment 1) rather than asserted: along the picard ladder the **linear-algebra
share of `total` rises** (nofold: 0.018, 0.088, 0.327, 0.518, 0.758) while the **relation-collection share falls** (0.983, 0.912, 0.715, 0.471,
0.242). The two cross near **p ≈ 6007**. Because the fold cuts only the linear algebra (`/m` columns), its effect on `total` is proportional to the LA
share — negligible at small p (LA is ~2–9 % of `total`), substantial once LA dominates (~76 % at p = 8011).

**The crossover is indexed by `p` (the factor-base / matrix size), not by nb.** This distinction matters because nb is non-monotonic in p here
(17, 27, 26, 31, 19): the crossover cell p = 6007 has nb 31 while the largest-p cell p = 8011 has nb 19, so describing the crossover as happening "by
nb ≈ 27" would be wrong. The linear-algebra cost depends on the number of factor-base places (`~p`), not on the size of the planted subgroup.
`[pcc:unverified]` Full per-arm breakdown (rel/LA seconds,
mulmods, ic_mul, shares, cols, rows, total) in [`tables_as_frozen.md`](tables_as_frozen.md). `[pcc:unverified]`

## Scaling (H3)

OLS slope on `log(p)` over the picard ladder, seed bootstrap 95 % CI (B = 2000, master `0xad32900a3440df82`). **Reported over the measured range only
(p = 1009–8011, per-curve realized nb 16–33, one instance family, one container); not extrapolated.** `[pcc:unverified]`

| series | slope | 95 % bootstrap CI |
|---|--:|---|
| nofold `total` | 1.11 | [0.90, 1.18] |
| fold `total` | 0.74 | [0.53, 0.79] |

The intervals are **disjoint** (fold upper 0.79 < nofold lower 0.90), so over the measured range the fold **lowers the scaling exponent of `total` in
p**. (The nofold exponent is below 2 here because the ladder sits in the transition where relation collection still contributes; the full-base LA alone
is `Theta~(p^2)`, per the null study.) No claim is made beyond p = 8011. `[pcc:unverified]`

## Distance to matched rho (H2) — the distance remaining, and why it is nb-confounded

**These numbers are NOT comparable across cells.** The index-calculus cost is essentially independent of the subgroup size and tracks `p` (the field /
factor-base / matrix size), while matched rho tracks `nb` (the planted largest-prime subgroup, `~sqrt(N)` work). Each cell therefore has its own
`(p, nb)` pair, and the ratio confounds the two. The table is ordered **by nb**, not by p, to keep that visible:

| nb | model:P | fold total/rho-model | fold S_8/rho | fold S_32/rho | fold sec/model-s |
|--:|---|--:|--:|--:|--:|
| 17 | picard:1009 | 4.66 | 5.87 | 9.48 | 8.9 |
| 19 | picard:8011 | 11.5 | 15.6 | 27.9 | 33.8 |
| 20 | quartic-y4:1009 | 1.67 | 2.05 | 3.20 | 3.13 |
| 26 | picard:4021 | 0.492 | 0.681 | 1.25 | 1.01 |
| 27 | picard:2011 | 0.346 | 0.454 | 0.777 | 0.606 |
| 31 | picard:6007 | 0.163 | 0.225 | 0.409 | 0.383 |

**The rho model actually used is weaker than this PREREG describes — quantified.** The PREREG's Arms section and `fold_ab.sh`'s header both describe
`rhop` as the matched rho cost model "negation map". The runs do **not** apply it: all 18 predictions carry `automorphism: "none"` and
`class_size: 1.0`, and `expected_group_ops` equals plain `sqrt(pi*N/2)` to full precision at every cell (p=1009: 232.107, the negation-map value
would be 164.124). The denominator is therefore `sqrt(2) ≈ 1.41×` **larger** than the design states, so **every ratio in the table above is ~1.41×
more favourable to the index calculus than the pre-registered comparison would have been**. Further, a rho exploiting both the negation map and the
order-`m` automorphism — available in principle on these curves, though the engine's `--rho-automorphism` is hyperelliptic-only and unused here —
would be `sqrt(2m) = 2.449×` cheaper on picard; applied to the sub-1 cells that would, **as a back-of-envelope estimate and not a recomputed result**,
move p=4021 from 0.492 to ≈1.21 and p=2011 from 0.346 to ≈0.85. This weakness cuts **against** the index calculus's apparent standing, never for it,
and it is one more reason nothing is concluded from this column. `[pcc:unverified]`

**This is a finding about *this* path, not about `--rho-predict-only` in general.** The hyperelliptic `F_{p^2}` path was checked directly against its
committed raw data (`../hec-fq2-20261208/fq2-runs.tar.gz` on `main`): all 12 of its `rhop` runs report `class_size: 2.0` and
`expected_group_ops / sqrt(pi*N/2) = 0.70711` — exactly `1/sqrt(2)` — so **that path does apply the class walk and its distance-to-rho figures already
carry the negation-map factor**. No `sqrt(2)` correction should be propagated to it. Note also that the deciding field is **`class_size`**, not
`automorphism`: both paths report `automorphism: "none"`, yet this study's superelliptic line path reports `class_size: 1.0` while the hyperelliptic
path reports `2.0`. **Practical consequence for anyone comparing against matched rho on this engine: read `rho.prediction.class_size` out of the run
JSON rather than assuming, and check `expected_group_ops / sqrt(pi*N/2)` (1.0 = no class walk, 0.70711 = negation map). Do not infer it from
`automorphism`, which reads `"none"` either way.** `[pcc:unverified]`

**The per-seed spread inside a single cell exceeds the spread between cells.** The table's medians hide it. Per-seed realized nb and per-seed
`fold total/rho`: p=1009 nb [16,17,27] ratio 0.236–8.21; p=2011 nb [25,27,33] ratio 0.039–0.640; p=4021 nb [19,26,29] ratio 0.253–6.49; p=6007
nb [26,31,33] ratio 0.071–0.874; p=8011 nb [19,19,22] ratio 5.69–11.60. A single cell therefore ranges over more than an order of magnitude, and the
"nb = 31 at p = 6007 → 0.163" style of statement below is a *median-cell label*, not a per-seed fact. `[pcc:unverified]`

**No "the fold beats rho" claim is made at any cell, including the three that read below 1.** The realized nb is a property of each random curve's
`#Jac` factorization, not something this study targets. **Per-curve realized nb spans 16–33 across the 18 cells**; the figures 17, 27, 26, 31, 19
quoted per size are per-cell *medians*, and they vary non-monotonically with p. A cell whose planted subgroup
happened to come out small makes rho cheap and the index calculus look bad (nb=19 at p=8011 → 11.5); a cell that drew a near-full-size subgroup makes
rho expensive and the index calculus look good (nb=31 at p=6007 → 0.163). **Any cell reading below 1 is an artifact of the instance drawn, not a
result of the fold or of the index calculus.** Sorting by nb does not repair this either — nb=17 at p=1009 reads 4.66 while nb=19 at p=8011 reads
11.5, because the larger p also makes the index calculus itself more expensive. A fair IC-vs-rho comparison needs instances drawn at comparable nb;
that is an instance-generation change, deliberately **not** made here (it would alter the frozen design), and it is a programme-level issue — the same
shape appears in the sibling `F_{p^2}` lever at one fixed p across three seeds. The distance remaining is reported per cell with its nb and nothing is
concluded from the spread. `[pcc:unverified]`

## A/A replay (repeatability)

Pass 2 vs pass 1 for measured seed 1: every counted unit (`total`, `index_calculus.group_ops`, `linear_algebra.stats.mulmods`) is **identical** across
all 24 arm-cells; end-to-end seconds vary by ratio 0.87–1.41 (±~20 %), the container-contention noise floor that makes wall secondary. `[pcc:unverified]`

## Verdicts (PREREG wording, as amended)

1. **E0 holds** at every cell: the fold changes only the column count and the accounting, never the recovered logarithm or the relation set.
2. **The ablation (H1):** the default-on fold **robustly reduces the counted units** (`total`, S_8, S_32) at p ≥ 2011, and the reduction **grows with
   p** (÷1.04 at p=2011 to ÷2.3 at p=8011), driven by the ≈`/m` column cut; it is inert at the smallest sizes. **No wall-clock benefit is claimed at
   any size** — at the two largest the frozen seconds verdict is `False` and the folded arm was in fact slower in median seconds. This is **what the
   shipped fold buys in counted units**, reported as a mechanism measurement — **not** an improvement over the baseline of record (the default is
   already folded). `[pcc:unverified]`
3. **Mechanism (H4) confirmed:** the LA share of `total` overtakes the relation-collection share at p ≈ 6007, explaining the size-growing effect.
4. **Scaling (H3):** over the measured range the fold lowers the `total` scaling exponent in p (0.74 [0.53,0.79] vs 1.11 [0.90,1.18], disjoint); no
   extrapolation beyond p = 8011. `[pcc:unverified]`
5. **Distance to rho (H2):** reported per cell against its nb as the distance remaining. The column is **not comparable across cells** (IC cost
   tracks p, matched rho tracks nb, and nb is a random property of each curve). **No beats-rho claim is made at any cell, including the three that
   read below 1** — a sub-1 reading is an artifact of the subgroup that instance happened to draw. `[pcc:unverified]`
6. **Overall:** a faithful **mechanism/ablation** result — the engine's default fold measurably and robustly shrinks the linear-algebra phase of the
   superelliptic line IC (by `/m` columns, growing to ÷2.3 of `total` at the top measured size), with the crossover that drives it confirmed and the
   scaling bounded to the measured range. No improvement over the baseline of record is claimed (the fold is the shipped default). `[pcc:unverified]`

## Next lever

**Reduced-base double-large-prime (Diem/GTTD) on the line path** (successor (b)) is **held** by the orchestrator pending the push status and its own
pre-registration; it needs new Rust behind a default-off flag. It remains the route to `Theta~(q^{4/3})` that could actually narrow the asymptotic gap
to rho. `[pcc:unverified]`

## Disclosures

1. Feasibility scratch (fold ÷m confirmation, planting ceiling, congruence) informed the PREREG and is excluded from every measured cell; it is
   `[pcc:unverified]` exploratory context, **not evidence** (Amendment 1).
2. **Process blocker — RESOLVED 2026-12-15, and the earlier diagnosis was wrong.** For about a week this branch could not be pushed and the
   mandated draft PR could not be opened: the `benchrec` pre-push hook refuses every push while `tools/benchrec.py gate` fails, and on this branch it
   failed with **706 problems across 110 records**. Two successive explanations given for that were both wrong, and both are withdrawn:
   - *"An invalid `ARTIFACTS_AWS_*` S3 token."* An inherited inference. The gate's output names no credential and no storage service; grepping it for
     `aws|s3|token|credential|denied|forbidden|expired` returns zero credential errors. Withdrawn.
   - *"~706 pre-existing problems on `main`."* Also wrong: those records were never broken **on main**. They were the state of records at this
     branch's ~2026-12-08 fork point. **Current `origin/main` (`8f2b375f`) gates clean: `OK, 158 record(s), progress report current`, exit 0**,
     measured directly in a fresh worktree. The branch was simply stale, and a problem count is a property of the tree it is measured on, so each
     figure below is given with its commit rather than only a date.
   **The fix needed no `BENCHREC_SKIP` and no workaround**: merging current `main` into the branch cleared the gate, which now reports
   `OK, 160 record(s)`, exit 0 (main's 158 plus this work's 2 closed records). Measured figures: `83da7148` (this branch, pre-merge) 706 problems /
   110 records; `8f2b375f` (origin/main) 0 problems / 158 records; `86fa68e7` (post-merge) 0 problems / 160 records. Neither of this work's records
   was ever among the failures. `[pcc:unverified]`

   **A third wrong diagnosis, and the generalisable lesson.** After the merge, the programme orchestrator reported that current `main` still failed
   with 2077 problems across 158 records and warned that any passing gate was an artifact of leftover run outputs. That was also wrong, and it was
   traced: its container is a **sparse checkout** (13,090 of 144,556 tracked files on disk), and `git worktree add` **inherits the sparse
   configuration**, so every "clean worktree" it measured in was equally sparse and simply lacked the files the gate looks for. With
   `git sparse-checkout disable` it reproduces `OK, 158 record(s)`, exit 0. The checkout used for the figures in this study is complete (not sparse,
   not a partial clone; 150,485 of 150,485 tracked files present). So the lesson that generalises past this study: **a gate problem count is a
   property of a commit AND of how completely that commit is checked out** — a partial or sparse checkout inflates it arbitrarily, and such a count
   is not reproducible by anyone else. Quote counts as "N problems across M records, measured on `<sha>` in a complete checkout", and verify
   completeness before drawing a conclusion from a failure. `[pcc:unverified]`

3. **Container contention.** Seven sibling lever sessions shared the host; the A/A replay shows the ±~20 % wall noise this induces, which is why
   counted units are primary and wall is secondary and never quoted as an improvement on its own.
4. `research-kb` MCP was unreachable and `ecdb` rejected its auth header, so **no novelty claim** is made; the fold is an existing engine feature and a
   published technique.
5. The quartic-y4 p=1009 row is a single-point check that the `/m` column cut generalizes to m=4; it is outside the scaling fit and carries no
   ladder-slope verdict.
6. **Independent fact-check: done, and it changed this document.** A separate agent recomputed every published figure from the 96 raw JSONs with its
   own loader (never importing `fold_summary.py`). Verdict: **all 8 checked items PASS** — E0 18/18, A/A 24/24 identical, the column cut, the H4
   crossover, the H3 slopes, the nb non-monotonicity, the distance-to-rho behaviour and all three framing checks — and **every published digit in the
   README and `tables_as_frozen.md` reproduces to its printed precision** under the stated ratio-of-medians convention, with no verdict flipping under
   medians-of-ratios. It also raised six findings, **all of which have been folded into this document**: the over-rounded/"exact" column-cut claim
   (now corrected — ≈÷3, not exact in 10/18 cells), the wrong realized-nb range (now 16–33), the rho model's missing negation map (now quantified at
   ~1.41×, plus the `sqrt(2m)` figure), the softened seconds verdict (now shows the frozen `False` and that the folded arm was slower), the
   unpublished within-cell nb/ratio spread (now published), and the share-sum artifact (now noted). The one thing it could not reproduce exactly is
   the bootstrap CI digits, since it did not reimplement the frozen RNG; its own 2000-resample bootstrap gave [0.928, 1.169] and [0.541, 0.778]
   against the published [0.902, 1.180] and [0.525, 0.785] — same point estimates, same disjointness. An earlier fact-check attempt was cut off by a
   rate limit and its unreviewed output was **not** relied on. `[pcc:unverified]`
7. **Verification provenance.** All 96 raw JSONs carry `binary_blake3 9d2045e2…0d614e` and `git_commit 5c3fbd1b03d3…` (the Amendment 1 commit),
   independently confirmed. The author's own recomputation of the headline figures is recorded in the session but is **not** independent and is not
   offered as the fact-check. `[pcc:unverified]`
8. **One stale note in the sealed bench record.** `benchmarks/records/20261209T0145Z-pq-fold-line-ic.json` was closed before the fact-check, and its
   `fold_column_ratio_picard` metric carries the note "fold cuts LA columns to 1/m **exactly** (m=3 picard), all sizes". Per finding D-1 that word is
   wrong: the cut is not exact in 10 of 18 cells (per-seed 0.3328–0.3347). The recorded **value** (0.333) is unaffected to its stated precision. The
   record is sealed and `benchrec` offers no amend path, so it is **not** hand-edited — the correction lives here and in PREREG Amendment 2 §3.
   `[pcc:unverified]`

9. **Limitation: the engine's own unit tests were not known to be passing while these grids ran — and what a later run does and does not settle.**
   A repository audit (2026-12-12) reported that `cargo test --release` could not build the suite's examples, so `make suite-test` compiled **zero**
   suite tests for roughly three weeks spanning the period in which this lever's measured grids ran. **"The engine's unit tests were passing" is
   therefore NOT among this study's claims**, and nothing below promotes it to one.

   What has since been established, each checked here rather than taken on report:
   - **The build premise no longer holds.** On current `main`, `cargo check --release --example ic_affine_pipeline_probe` and
     `cargo test --release -p cryptanalysis-suite --no-run` both exit 0, producing 45 test binaries. So the targets build; the defect that actually
     stops the suite is that **running** it does not terminate, which a sibling session bounded to exactly two non-`highgenus` tests
     (`sym_techniques::trails::tests::{milp_present_bit_level_reaches_2_rounds_shortfall_vs_published_5, sat_agrees_with_value_engine_on_toyspn}`).
     Those are different defects with different fixes.
   - **The failure set is 28 distinct tests** (a sibling's completed run; 4,517 of 4,519 reported, the 2 missing being exactly those hangs), of which
     11 are in `highgenus`.
   - **Of those 11, only 1 reproduces in this container at the same commit.** Running the lib binary's `highgenus::` subset here: **169 passed, 1
     failed, 5 ignored, terminating in 148.56 s**. The sole failure is
     `plane_trigonal::tests::genus_four_plane_line_rows_feed_a_verified_dlp` (`Option::unwrap()` on `None` at `plane_trigonal.rs:1613`). Confirmed
     targeted: `quartic` 8 passed / 0 failed, `cm_jacobi` 12 passed / 0 failed / 1 ignored, `fpext` 6 passed / 0 failed. `tests/ic_hec.rs` passes
     38 / 38.
   - **The two failures that were on this path both pass here**: `quartic::tests::exceptional_classes_decompose` and
     `quartic::tests::places_decompose_and_lines_hold` — `quartic.rs` being the plane-quartic model these studies measured on, not a neighbouring
     module. The one failure that does reproduce, `plane_trigonal`, is a leaf: crate-wide it appears only in its own `pub mod` declaration in
     `highgenus/mod.rs`.
   - **`cm_jacobi` and `fpext` are off the executed path independently of their test status.** `cm_jacobi` has one call site, on the
     `--source jacobi` path, and all **176** run JSONs here that built an instance record `shape.source = "random"` (the other 35 are refused cells
     that never built one). `fpext` **is** reachable — a direct-reference search misses it, because every `--source random` run calls
     `Fp::new_ext(&p, spec.ext_degree)`, which routes to `fpext::odd_modulus` and the `OddExt` dispatch — but `new_ext` short-circuits with
     `if k == 1 { return Self::new_big(p); }` before `odd_modulus`, and **all 176 built runs report `ext_degree == 1`**, so `Kind::Ext` was never set.

   **What this does not establish, stated so it is not over-read:**
   - These are results for **this commit, in this container, today**. They say nothing about the commits the grids actually ran on.
   - A second container agreeing or disagreeing **narrows** the cause of the other ten failures toward environment- or invocation-dependence; it does
     **not** close it, since both containers share an image and toolchain.
   - The results that carry this study are structurally insulated regardless: E0 is an equality on one engine, and every verdict is a ratio between
     two arms on the **same** instance, so a defect common to both arms cancels. The A/A replay was bit-identical and the independent fact-check
     reproduced every published figure from raw. **Absolute** statements about the curves themselves are not insulated by that argument; none is
     load-bearing here. `[pcc:unverified]`

## Raw data

`out/fold_measured/*.json` (per (model, P, seed, arm, pass)); `out/fold_measured/runs.tsv`; `out/fold_measured/host.log`. Summaries `summary.json` /
`summary_as_frozen.json` and `tables.md` / `tables_as_frozen.md` regenerate from the raw via
`python3 fold_summary.py measured out/fold_measured [--as-frozen]`.

## Run report

- **Models.** Configured `claude-fable-5-2`. Served `claude-opus-4-8` for the frozen scaffold, the pilot and the **whole measured grid** (through
  2026-12-09); the session owner switched it to `claude-opus-5` on 2026-12-15, which served the verification, the nb-confound reporting change and
  this write-up. No measured cell was produced after the switch — the raw JSONs are unchanged since 2026-12-09, and the binary is identical throughout
  (`binary_blake3 9d2045e2…0d614e`).
- **Canonical run hash ID** (`tools/run_hash.py`; covers model name, version and thinking level over the fixed canonical text — nothing session- or
  branch-specific, so no session/branch value is mixed in). **Effort level: unresolved — no row is selected.**

  | thinking | claude-opus-4-8 (measured grid) | claude-opus-5 (verification / write-up) |
  |---|---|---|
  | low | `rh1-8c1593bb4d9fb52f` | `rh1-a88a294688661856` |
  | medium | `rh1-45ae416ff2e21b41` | `rh1-f33478c69ab0e9c4` |
  | high | `rh1-ec4120ac149c78c3` | `rh1-db6e950f2343ae0b` |
  | xhigh | `rh1-8536ebcedccb3112` | `rh1-6057df903b09c044` |
  | max | `rh1-8003eac661b9b5df` | `rh1-5043716fb97b7056` |

- Session `session_01QejjB277YZJkLbzs3AvaS2`; head commit filled at PR time.
