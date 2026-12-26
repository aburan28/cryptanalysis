# Pre-registration: superelliptic-quartic automorphism fold vs the unfolded line index calculus, measured with its matched-rho distance (study `pq-fold-20261209`)

Frozen 2026-12-09, **before any pilot or measured run of this study**. Successor (a) to the `../pq-diem-20261208/` NULL study (orchestrator GO,
2026-12-09; lever 5 of 8 of the owner's parallel "All in parallel" programme, 2026-12-08). Engine under measurement: `ca-ic hec run --model picard`
and `--model quartic-y4` (superelliptic genus-3 curves `y^3 = F4(x)` and `y^4 = F3(x)`; the Diem line relations and the generic `run_with` pipeline
in `suite/src/highgenus/`; CLI `suite/src/cli/tools/ic/hec.rs`). The automorphism fold `y -> zeta*y` is **already implemented** in the engine and is
**on by default**; `--no-fold` is the unfolded baseline arm. This study **adds no engine code**; it measures the fold against its own unfolded
baseline. Binary `suite/target/release/ca-ic` built from this tree, `binary_blake3` recorded in the bench record. Template, metrics and wording follow
the merged `../pq-diem-20261208/` and `../hec-profile-20261208/` studies. Nothing below may be edited after the first run; a change needs a dated
amendment stating what it replaces and why, made before the outcome it affects. Everything is `[pcc:unverified]` until a bench record says otherwise;
none of it is a result.

## What is being measured, and why

On a superelliptic quartic the group has a nontrivial order-`m` automorphism `sigma: y -> zeta_m * y` (`m = 3` for a Picard curve `y^3 = F4`,
`m = 4` for `y^4 = F3`), with `zeta_m` a primitive `m`-th root of unity in `F_p` (so the fold is defined over `F_p` **iff `p = 1 mod m`**). Folding
`sigma` into the index calculus groups the factor-base places into `sigma`-orbits: one column per orbit instead of one per place, with
`class(sigma^k P) = mu^k class(P) mod N`. This divides the linear-algebra **column count** by about `m` while leaving the relations (rows) unchanged.
Because the full-base superelliptic line IC does its linear algebra over `~q` columns and that phase is `Theta~(q^2)` (the `../pq-diem-20261208/`
result), a `/m` cut in columns attacks exactly this path's dominant cost. This study freezes the measurement of that fold against the unfolded
baseline (`--no-fold`): (1) whether, and by how much, the fold lowers the **counted units** (`total`, `S_8`, `S_32`, linear-algebra column and row
counts) and the end-to-end seconds, with robustness; and (2) the distance of both arms to their **own matched Pollard rho** on the same group order,
reported as the distance remaining (owner's success criterion). The improvement, if any, is an **algorithmic** reduction of the matrix, not a
relabelling or an accounting change. `[pcc:unverified]`

The method (Diem line relations on a superelliptic quartic): the factor base is every degree-1 place; a line `y - L(x)` gives a relation when its norm
factors over the base; the fold replaces each place by its `sigma`-orbit column. Residual structure and the planted-target recovery are the engine's,
unchanged from the null study. `[pcc:unverified]`

Scope, stated before the data: random superelliptic quartics over a prime field `F_p` with `p = 1 mod m` (the engine's default `--source random`),
`--order-from auto`, one planted target per instance, recovered and checked by a real scalar multiplication in `Pic^0`. Toy / synthetic public
benchmark instances only. No asymptotic claim beyond the reported OLS slopes; no novelty claim (prior art below).

## Prior art and its status

The automorphism / Frobenius fold in index calculus for curves with extra automorphisms (Duursma-Gaudry-Morain; Diem; the `/sqrt m` rho analogue) is
published, and the engine already implements it (`--no-fold` toggles it; the `--decomp-fold`/`--decomp-fold14` hyperelliptic analogues are separate).
The `research-kb` MCP server is unreachable from this session and `ecdb` rejected its auth header, so **no novelty claim is made**: the contribution
under test is the measured characterization of this fold on this engine, against the unfolded baseline and the matched rho. `[pcc:unverified]`

## Disclosure of exploratory work that informed this design (excluded from every measured cell)

All single thread (`RAYON_NUM_THREADS=1`); scratch seed `5` and one study-seed spot check (`269372172`); never used as a measured datum.

1. **Fold is active and `/m` on columns** (`--seed 5`, `--order-from auto`, folded vs `--no-fold`): picard LA `columns_in` 345 vs 1034 (p=1009),
   681 vs 2043 (p=2011), 1329 vs 3983 (p=4021) -> ratio ~1/3; quartic-y4 256 vs 1024 (p=1009) -> 1/4. E0 held (same recovered log and `n`). `[pcc:unverified]`
2. **The improvement grows with size** (picard, folded vs `--no-fold`): LA `mulmods` /2.9 (p=2011), /3.5 (p=4021), /4.0 (p=8011); end-to-end `total`
   /1.06, /1.26, /2.13; `S_8` /1.04, /1.19, /1.84; `S_32` /1.02, /1.10, /1.47. At small sizes `total` barely moves (the fold-invariant
   relation-collection field-multiplications dominate); as size grows the `Theta~(q^2)` linear algebra overtakes them and the fold's `/m` on the
   matrix shows in `total`. `[pcc:unverified]`
3. **Fold-invariant vs fold-changed fields** (picard p=4021): equal across arms -- `index_calculus.recovered`, `group.n`, `factor_base.size`,
   `relations.lines.smooth`, `relations.lines.trials`, `relations.total`, `linear_algebra.stats.rows_in`; changed by the fold -- only
   `linear_algebra.stats.columns_in`, the `mulmods`, `index_calculus.group_ops`, the `field_ops` and the timings. This fixes the identity gate E0 below
   (which, unlike the null study, **excludes `columns_in`** -- the fold is meant to change it). `[pcc:unverified]`
4. **Planting ceiling and congruence** force the ladder (below): the null study's ladder cannot be reused -- its primes are mostly `p != 1 mod m`
   (fold inert) or do not plant for these models (auto-order -> relation-lattice path, `LATTICE_FB_CAP = 2000` < places, refused, as the null study's
   dropped 80021). Picard plants at `{1009, 2011, 4021, 6007, 8011}` (`p = 1 mod 3`); quartic-y4 (`p = 1 mod 4`) plants only at `1009` in probing
   (2017/4001/8009 refused). `[pcc:unverified]`

So the predictions below are **not blind** for the direction of the fold effect and the `/m` column cut; they are blind for the exact magnitudes at
every study seed, the robustness verdicts, the rho distances and the scaling slopes.

## Predictions written before the data (reported; none is a decision rule unless named as one)

- **P1.** For every (model, p, seed) cell, `fold` and `nofold` recover the same logarithm and report the same `group.n`, `factor_base.size`,
  `relations.lines.smooth` and `linear_algebra.stats.rows_in` (identity gate E0 below). `[pcc:unverified]`
- **P2.** `fold`/`nofold` `linear_algebra.stats.columns_in` is within `1/m +/- 0.05` at every size (`m = 3` picard, `m = 4` quartic-y4).
- **P3.** `fold` `total` is <= `nofold` `total` at every size, and the ratio `fold/nofold total` is **non-increasing** along the picard ladder (more
  improvement as size grows).
- **P4.** `fold` **improves on** `nofold` (decision rule below) at the largest picard size, and is robust (`S_8`, `S_32`) there; at the smallest size
  it may be equal/within noise.
- **P5.** Both arms' `total` / matched-rho-model `total` is > 1 at every size (IC above rho even with the fold); `fold` is closer to rho than `nofold`
  (`fold total / rho-model` < `nofold total / rho-model`). Distance reported as the distance remaining.
- **P6.** OLS slope of `log(nofold total)` on `log(q)` over the picard ladder is in `[1.6, 2.4]`; `fold`'s slope is <= `nofold`'s point estimate.

## Instances and the ladders

`ca-ic hec <arm> --model <MODEL> --field P --seed SEED --order-from auto --force --fb-cap 500000 --max-seconds 3600 --json`,
`RAYON_NUM_THREADS=1`. `--fb-cap 500000` exceeds the degree-1 place count at every ladder size, so the factor base is always the full rational-point
set (it never binds; it only lifts the default refusal cap). The instance is generated from `--field` and `--seed` and is shared by the `fold`,
`nofold`, `rhop` and `rho` arms of a cell (same curve, same planted target). Frozen ladders:

| MODEL | m | congruence | P (prime) ladder | expected realized nb |
|---|--:|---|---|---|
| picard (`y^3 = F4`) | 3 | `p = 1 mod 3` | 1009, 2011, 4021, 6007, 8011 | ~16-29 (reported per cell) |
| quartic-y4 (`y^4 = F3`) | 4 | `p = 1 mod 4` | 1009 (single-point check only) | ~20 |

The quartic-y4 row is a **single-point confirmation** that the fold generalizes to `m = 4`; it is **not** in any scaling fit and carries no
ladder-slope verdict. The realized nb is a property of each random curve's `#Jac` factorization and is **reported per cell**, not targeted; the
within-instance A/B (`fold` on/off on the same curve and target) is clean regardless of nb. Runner: `fold_ab.sh`; summarizer and rules:
`fold_summary.py`, both in this directory.

## Arms (per (model, P, SEED) cell)

- **nofold**: `run ... --no-fold` (Diem lines, full base, automorphism NOT folded) -- the baseline the fold is measured against (the path's current
  index-calculus cost on this family, the owner-criterion baseline). `[pcc:unverified]`
- **fold**: `run ...` (automorphism folded into the columns; the engine default) -- the treatment.
- **rhop**: `rho --rho-predict-only ...` (matched rho cost model, negation-map; no walk). `--rho-automorphism` is hyperelliptic-only and NOT used.
- **rho**: `rho ...` (matched rho, measured walk on the same planted target), where it finishes within the cell timeout.

Arm order inside a cell is the stable hash order of `sha256("pq-fold-20261209/order/v1|<master>|<model>|<P>|<seed>|<arm>")`, reproducible and
independent of outcomes. Single thread throughout. Per-cell timeout 1800 s; a run over it is **not measured** (never a positive or negative result).

## Measured cells

Measured seeds i=1..3: `269372172`, `3450205160`, `3905605652`. Every (model, P, SEED) cell runs `nofold`, `fold`, `rhop`, `rho` in the hash order
above. Replay (pass 2): every cell of measured seed 1 again (repeatability and A/A timing control; not an independent replicate). A container restart
mid-cell sets that cell aside; the runner skips cells already recorded with exit 0 and reruns the unfinished one whole.

## Metrics (as in the predecessor studies; `group_ops_total` is absent on a direct run, so computed from the per-phase fields)

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (includes the factor base, the relations and their checks). **Primary.**
- **S_w** = `total` + `w * field_ops.index_calculus.inv`, w in {8, 32}. **Primary.** A verdict is **robust** only if it also holds for S_8 and S_32
  (the fold is counted as helping only when the larger inversion weights agree). `[pcc:unverified]`
- **linear-algebra shape** = `linear_algebra.stats.{columns_in, rows_in}`. **Primary** (the fold's `/m` is a column cut).
- **end-to-end seconds** = the run JSON's `seconds_total` (`seconds_prepare` excluded). **Secondary** -- seven other lever sessions share this
  container's CPU, so wall is reported with the per-cell host load (`host.log` records loadavg per cell) and is never quoted as an improvement without
  clearing the A/A noise floor. **wall** = `factor_base + relations + linear_algebra` seconds; **outside** = end-to-end - wall.
- **counted group operations** = `index_calculus.group_ops` (= `factor_base.group_ops` + `relations.group_ops`); reported (the fold moves it).
- **matched rho model total** = `rho.prediction.expected_group_ops * field_ops.c_j.add_mul`; **model seconds** = `rho.prediction.predicted_seconds`;
  **measured rho** = `rho.group_ops`, `rho.seconds` (where the walk finished). The `c_j` is taken from the cell's `nofold` arm.
- **realized nb** = `group.n`.bit_length(), per cell.

## Gate

1. **Run gate.** A run is reported only if `index_calculus.verified == true` and `matches_planted` (for `fold`/`nofold`), or, for `rhop`,
   `status == "predicted"` with positive `expected_group_ops` and `c_j.add_mul`, or, for `rho`, `rho.verified == true`. `relations.walk_threads == 1`.
   A run over the cell timeout is **not measured**. `[pcc:unverified]`
2. **Identity gate E0 (per (model, P, SEED), over `fold` and `nofold`).** `index_calculus.recovered`, `group.n`, `factor_base.size`,
   `relations.lines.smooth` and `linear_algebra.stats.rows_in` are equal across the two arms. The fold may change only `linear_algebra.stats.columns_in`,
   the `mulmods`, `index_calculus.group_ops`, the `field_ops` and the timings. A cell that fails E0 is **FAILED**, named with the differing fields, and
   contributes nothing to any improvement verdict. (Note: unlike the null study, E0 **excludes `columns_in`**, which the fold is designed to change.)
   `[pcc:unverified]`

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size P iff its `total` **and** its end-to-end seconds are both lower in the median **and** in at least 2 of 3 seeds.
A **relabelling or accounting change does not count**: the improvement must be a real reduction of the counted units with E0 holding. `[pcc:unverified]`

- **H1, the fold (headline).** Does `fold` improve on `nofold`? For each picard size, with robustness (`S_8`, `S_32`) and the column ratio
  `fold/nofold columns_in` (expected ~`1/m`). A fold that improves is reported as a **measured improvement over the path's own unfolded baseline** only
  where E0 holds, it improves and it is robust; otherwise the measured direction is stated exactly (equal / worse / mixed). The quartic-y4 single point
  is reported the same way but marked single-point. `[pcc:unverified]`
- **H2, distance to rho (the distance remaining).** For `fold` and `nofold` at each size: `total`/model-total, `S_8`/model, `S_32`/model, end-to-end
  seconds/model-seconds and /measured-rho-seconds, ratios of medians with per-seed ratios, and the outcome (below / above / mixed), plus whether the
  fold narrows the distance (`fold/rho` vs `nofold/rho`). Reported, never a gate. `[pcc:unverified]`
- **H3, scaling.** OLS slope of `log(nofold total)`, `log(fold total)` and `log(nofold seconds_total)` on `log(q)` over the picard ladder, with a seed
  bootstrap 95% interval (B=2000, seeded from the master), and the matched-rho model slope. "Grows more slowly" is stated only if the upper end of one
  interval is below the lower end of the other. `[pcc:unverified]`
- **H4, where the cost is (descriptive).** Per size and arm: `factor_base.{seconds,group_ops}`, `relations.{seconds,group_ops,lines.smooth,
  line_smooth_rate}`, `linear_algebra.{seconds,stats.mulmods,stats.columns_in,stats.rows_in}`, wall, outside, end-to-end seconds and `total`, median
  over seeds, so the fold's effect is localized to the linear algebra.

| outcome | wording |
|---|---|
| E0 holds, `fold` improves on `nofold` and robust at P | measured improvement of the path's end-to-end cost by the automorphism fold at P (output identical; rho gap stated) `[pcc:unverified]` |
| `fold` equal/worse/mixed | stated exactly (no improvement worded) |
| E0 fails at (model, P, seed) | the fold changed the math: reported as a defect, no improvement worded |
| a cell FAILED / not measured | reported as such; no verdict on that cell |
| both arms total/rho > 1 | distance to rho reported as the distance remaining; whether the fold narrows it stated |

## Seed manifest (`docs/experiment-seeds.md`)

Study `pq-fold-20261209`; master `0xad32900a3440df82` = first 8 bytes of `sha256("pq-fold-20261209/master/v1")`. Child seeds
`sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a big-endian u32:

| role | i | decimal |
|---|---|---|
| measured | 1 | 269372172 |
| measured | 2 | 3450205160 |
| measured | 3 | 3905605652 |
| measured (replacement) | 1 | 2111776756 |
| measured (replacement) | 2 | 894713461 |
| measured (replacement) | 3 | 3429565054 |
| pilot | 1 | 3530196161 |
| pilot | 2 | 3314252725 |
| pilot | 3 | 50053821 |

**No-instance / no-recovery rule.** If every arm of a (model, P, seed) cell reports no instance or no verified recovery (point counting and BSGS and
the lattice all fail, or a timeout), that cell is replaced, at that (model, P) only and in pass 1 only, by the next unused replacement seed (i=1, then
2, then 3 of the replacement role). The seeds in use per cell and every dropped cell are listed in the summary. A cell that fails for any other reason
is not replaced. `[pcc:unverified]`

Streams: `--seed SEED` seeds the engine's instance construction and relation draws; the instance is shared across the arms of a cell by construction
(same curve, same planted target), which E0 checks. Different seeds are independent instances.

## Execution rules

One executable for the whole study, rebuilt from this tree with no source change after it, `binary_blake3` in the bench record; runs are **serial** and
the container runs nothing else from this session while a stage runs (seven sibling lever sessions may share the host CPU -- `host.log` records the
per-cell loadavg so wall can be read against contention). Resume checkpoint (`scripts/checkpoint.sh`) and a benchmark record (`tools/benchrec.py`)
before the first pilot run; raw JSONs archived in the record and the PR (an archive over 64 KiB is kept under the limit or declared with the
`large-file-ok` label). Pilot and measured stage are separate invocations of the same runner. The push block from the null study still applies
(no `BENCHREC_SKIP`, no workaround); the ACTIVE line and the draft PR are queued for when pushing is enabled.

## Not in scope

The reduced-base double-large-prime (Diem/GTTD) line-path implementation (successor (b), held by the orchestrator pending push status and its own
pre-registration); non-superelliptic quartics (random plane quartics have no nontrivial automorphism -- the null study); the null study's
`--restart-comb`, `--large-primes` and `--fast-places` levers (already measured null); hyperelliptic `--decomp-fold`/`--decomp-fold14` and
`--rho-automorphism`; the supersingular source; any claim about the algorithm's exponent beyond the reported OLS slopes; any hyperelliptic-vs-quartic
or picard-vs-quartic-y4 comparison (different curves/groups -- each arm is compared only to its own unfolded baseline and its own matched rho).
`[pcc:unverified]`

## Amendments

Each amendment is dated and states what it changes and why. The seed manifest, the ladders, the arms, the run gate, the E0 field set, the metric
formulas and the ablation (fold-vs-nofold) definition are **unchanged** by the amendments below, except exactly as stated. `[pcc:unverified]`

- **Amendment 1 -- 2026-12-09 (editorial; the reporting frame; before any measured cell).** Fixes a mis-framing in the frozen body, at the
  orchestrator's direction. **The automorphism fold is DEFAULT-ON in the shipped quartic engine** (`--no-fold` *de-optimizes* it; a run without the flag
  folds). Therefore:
  1. **Baseline of record = the default (folded) configuration.** The frozen body's Arms section called `--no-fold` "the baseline the fold is measured
     against ... the owner-criterion baseline"; that is **withdrawn**. `--no-fold` is the **ablation arm** (an existing feature switched off), not the
     baseline of record.
  2. **This study is a MECHANISM / ABLATION measurement, not an improvement over the baseline of record.** H1 is read as "what does the existing
     default-on fold buy (column cut, counted-unit and end-to-end reduction), and where is it inert", **not** as a new improvement. Relabelling an
     existing shipped default as a new win is not allowed (owner's criterion). The folded<nofold direction and the "improves on" machinery in the
     Decision rules are retained **only** as the ablation measurement (how much the fold buys); the word "improvement" in the frozen body's H1/outcome
     table is to be read as "fold ablation effect". No "improvement over the baseline of record" is worded anywhere in the final report.
  3. **The improvement-over-baseline-of-record comparison is out of scope here** and is not made: it would be the default (folded) arm against the null
     study's `base` arm *on the same instances*, but the null study ran random plane quartics (no nontrivial automorphism, fold inert) -- different
     curves and groups. No such comparison is claimed.
  4. **The folded (default) arm's ABSOLUTE distance to matched rho is reported at every ladder size** (`total`/model, `S_8`/model, `S_32`/model,
     seconds/model-s, seconds/measured-rho-s) as the distance remaining -- not only the ratio against `--no-fold`. (H2 already computes both arms'
     distance to rho; this makes the folded arm's absolute distance the headline, the `--no-fold` arm the ablation reference.)
  5. **Scaling claims are bounded to the measured range.** Any "grows with size" statement is reported as a slope/ratio trend over the picard ladder
     (nb ~16-27, one instance family, one shared container) **with its bootstrap interval, and is not extrapolated** beyond that range. The hypothesis
     that the linear algebra overtakes relation collection as `q` grows is **tested directly**: H4 additionally reports, per size and arm, the LA share
     and the relation-collection share of `total` (`linear_algebra.stats.mulmods / total` and `field_ops.index_calculus.mul / total`) and the analogous
     second shares, rather than asserting the crossover.
  6. **Scratch numbers stay `[pcc:unverified]` and are exploratory context, not evidence**: the "Disclosure of exploratory work" section discloses what
     informed the design (as `docs/experiment-seeds.md` requires) and is explicitly not a result; it is not cited as evidence in the final report.

  The summarizer `fold_summary.py` presentation is updated to this frame (ablation wording; folded-arm absolute rho distance; H4 cost shares); no metric
  formula, gate, seed, ladder or the E0 field set changes. `[pcc:unverified]`

- **Amendment 2 -- 2026-12-15 (post-measurement factual corrections; no rule, metric, gate, seed, ladder or raw datum changes).** The independent
  fact-check found two statements in the frozen text above that do not match what was run or measured. The runner ran verbatim and the raw JSONs are
  untouched; these corrections are recorded here rather than edited into the frozen body.
  1. **The matched rho model does NOT apply the negation map, contrary to the Arms section** (and to `fold_ab.sh`'s header comment, which repeats the
     same wording). The Arms section describes `rhop` as "matched rho cost model, negation-map; no walk". In every one of the 18 predictions the run
     JSON reports `automorphism: "none"` and `class_size: 1.0`, and `rho.prediction.expected_group_ops` equals plain `sqrt(pi*N/2)` to full precision
     (p=1009: 232.107; the negation-map value would be 164.124). The flag `--rho-predict-only` does not enable a negation-map class walk **on this
     path**; it is **not** a general property of the flag — the hyperelliptic `F_{p^2}` path was checked against its committed raw and reports
     `class_size: 2.0` with `expected_group_ops / sqrt(pi*N/2) = 0.70711` on all 12 of its `rhop` runs, i.e. it does apply the class walk. The
     deciding field is `class_size` (1.0 here, 2.0 there), not `automorphism`, which reads `"none"` on both.
     **Consequence:** the matched-rho denominator is `sqrt(2) ~ 1.41x` larger than the design states, so every distance-to-rho ratio reported by this
     study is ~1.41x **more favourable to the index calculus** than the pre-registered comparison. A rho also exploiting the order-`m` automorphism
     would be `sqrt(2m) = 2.449x` cheaper on picard. This changes **no verdict**, because H2 is explicitly not a gate and the study draws no
     fold-vs-rho conclusion; it is recorded, and quantified in the README, because it is the one place a reader could over-read the rho column. The
     design is **not** changed to fix it (that would alter a frozen arm after the outcome); a negation-map/automorphism-aware matched rho is left to a
     future pre-registration. `[pcc:unverified]`
  2. **The realized-nb range stated in Amendment 1 section 5 ("nb ~16-27") is wrong.** The per-curve realized nb across the 18 measured cells is
     **16 to 33** (min 16 at picard:1009; max 33 at picard:2011 and picard:6007). The figures 17, 27, 26, 31, 19 are per-cell *medians*, not the range
     of realized nb. Scaling claims remain bounded to the measured range, now stated correctly as p = 1009-8011 with per-curve nb 16-33.
     `[pcc:unverified]`
  3. For the record, prediction **P2 (fold/nofold `columns_in` within `1/m +/- 0.05`) HOLDS at all 18 cells**, but the cut is **not exact** on picard:
     `fold_cols * m != nofold_cols` in 10 of 18 cells (per-seed ratio 0.3328-0.3347); quartic-y4 is exactly `/4` in 3/3. The README's headline wording
     ("0.333 at every size -- exact") was an overstatement and has been corrected there. `[pcc:unverified]`
