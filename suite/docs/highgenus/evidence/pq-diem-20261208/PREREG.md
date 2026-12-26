# Pre-registration: end-to-end plane-quartic Diem line-relation index calculus, measured with its matched-rho gap and lever carry-over (study `pq-diem-20261208`)

Frozen 2026-12-08, **before any pilot or measured run of this study**. Engine under measurement: `ca-ic hec run --model plane-quartic`
(`QuarticCurve` in `suite/src/highgenus/quartic.rs`, which implements the `LineModel` trait; Diem line relations collected by
`collect_line_relations` in `suite/src/highgenus/lines.rs:308`; the generic `run_with` pipeline in `suite/src/highgenus/pipeline.rs`; CLI
`suite/src/cli/tools/ic/hec.rs`). Binary `suite/target/release/ca-ic` built from this tree, sha256 recorded in the bench record. This study
**adds no engine code** (it measures the merged path, lever 5 of 8 of the owner's parallel programme); a separate pre-registration covers any
reduced-base double-large-prime implementation. Template, metrics and wording follow the merged `../hec-profile-20261208/` and
`../hec-restart-20261207/` studies. Nothing below may be edited after the first run; a change needs a dated amendment stating what it replaces and
why, made before the outcome it affects. Everything is `[pcc:unverified]` until a bench record says otherwise; none of it is a result.

## What is being measured, and why

The plane-quartic (genus-3, non-hyperelliptic) Diem index calculus already runs end to end on this engine and recovers a verified logarithm
(`../ic-hec-plane-quartic-reland-20261205/`, `../ic-hec-quartic-20261203/`: F_103 recovered 155 line relations of 393; F_307 421 of 804; all
`[pcc:unverified]`, single-run, shared-container). No **isolated, pre-registered** measurement of it exists. This study freezes that measurement:
the full end-to-end path (factor base of rational points -> Diem line relations -> sparse solve -> logarithm recovered and checked) through the
**same counted units and end-to-end seconds as the hyperelliptic engine**, over a frozen `p`-ladder, with (1) its distance to its OWN matched
Pollard rho on the same plane-quartic group order, and (2) whether the `restart-comb`, `fast-places` and double-large-prime levers carry over.

The method (Diem): the factor base is **every degree-1 rational place** (the polar pseudo-place plus the affine rational points); a line
`y - L(x)` of the plane model has norm `+/-(L^4 - F)` of degree 4, and when that norm factors over factor-base places it gives a relation in
`Pic^0`. Residual degree is `g - 1 = 2` (`best_line_degree`, `lines.rs`). The factor base is NOT reducible on this path: the smallest base
(`B = 1`, degree-1 only) already contains all ~`q` rational points, and `--fb-cap` below that place count is refused, because a line's four
intersections must all lie in the base. Hence the linear algebra runs over ~`q` columns and the dominant cost is **Theta~(q^2) = Theta~(n^{2/3})**
field operations for a group of order `n ~ q^3`, against matched rho's **Theta~(q^{3/2}) = Theta~(n^{1/2})**. So with the full base the quartic IC is
expected to sit **above** matched rho, the gap widening with size; the distance to rho is reported as the distance remaining, never a pass/fail
gate (owner's success criterion). `[pcc:unverified]`

Scope, stated before the data: random smooth plane quartics over a prime field `F_p` (the engine's default `--source random` for `--model
plane-quartic`), `--order-from auto` (point counting, then BSGS in the Hasse-Weil interval, then the relation lattice), one planted target per
instance, recovered and checked by a real scalar multiplication in `Pic^0`. Toy / synthetic public benchmark instances only. No asymptotic claim
beyond the reported OLS slopes; no novelty claim (prior art below).

## Prior art and its status

Diem's plane-curve index calculus for genus >= 3 non-hyperelliptic curves and the double-large-prime variant of Gaudry-Theriault-Thome-Diem are
published; the Vitse-Joux cover-and-decomposition deck is the owner's programme framing. The `research-kb` MCP server is unreachable from this
session and `ecdb` rejected its auth header (both blockers recorded in the PR), so **no novelty claim is made**: the contribution under test is the
measured characterization of this engine and the carry-over result for its levers. `[pcc:unverified]`

## Disclosure of exploratory work that informed this design (excluded from every measured cell)

All single thread (`RAYON_NUM_THREADS=1`), never a study seed; raw kept in `suite/{feas_ladder.tsv, probe_*.json, rho.json}` (scratch).

1. **Size ladder** (`--seed 5`, `--order-from auto`): p=1009 -> n~2^27 (0.8-12 s); p=10007 -> n~2^26, fb 9999 (~10 s); p=20011 `--fb-cap 25000`
   -> n~2^37, fb 20057, linear_algebra mulmods 4.43e9, `seconds_total` 37.2 s (`seconds_prepare` 17.3 s). Observed `linear_algebra` mulmods ~ 11*fb^2,
   so nb ~44 (p~70k) ~ 450 s and nb >= 48 (p >= 160k) exceeds a 1800 s single-run budget. Read for the reachable ceiling, not for a ratio. `[pcc:unverified]`
2. **Lever carry-over probe** (p=1009, `--seed 5`, `--order-from auto`): base / `--restart-comb 8` / `--large-primes 2` / `--no-fold` all recover
   the same log (33149), same `n` (59779), verified and `matches_planted`. `--large-primes 2` formed **0** large-prime columns
   (`accepted_by_count [987,0,0]`) and left `total` and the linear algebra identical (the full base leaves no place "large"). `--restart-comb 8`
   RAISED counted group operations (1513 -> 2492). `--no-fold` was identical (a random quartic has no automorphism). Matched rho verified
   (`expected_group_ops` 306 vs IC group_ops 1513 at this nb~16; IC above rho).
3. The reachable factor base is the full rational-point set; `--fb-cap` below the degree-1 place count is refused on this path (so there is no
   reduced-base / GTTD double-large-prime regime here to measure; it is named as the next lever, its own pre-registration).

So the predictions below are **not blind** at p=1009/10007/20011 for the direction of the lever effects and the rho gap; they are blind at the
larger ladder sizes and for every study seed. Not run anywhere: any study seed, p >= 40009, or the measured rho walk beyond nb ~16.

## Predictions written before the data (reported; none is a decision rule unless named as one)

- **P1.** For every (p, seed) cell, `base`, `comb` and `lp` recover the same logarithm and report the same `group.n`, `factor_base.size`,
  `relations.lines.smooth` and `linear_algebra.stats.{columns_in,rows_in}` (identity gate E0 below). `[pcc:unverified]`
- **P2.** `lp` (`--large-primes 2`) leaves `total` within 1.00 +/- 0.01 of `base` at every size (inert: 0 large-prime columns).
- **P3.** `comb` (`--restart-comb 8`) has `total` strictly greater than `base` at every size (the comb adds unamortized group operations).
- **P4.** `base` `total` / matched-rho-model `total` is > 1 at every measured size and non-decreasing along the ladder (IC above rho, gap widening).
- **P5.** OLS slope of `log(base total)` on `log(q)` over the ladder is in [1.6, 2.4]; the matched-rho-model slope is in [1.3, 1.7].
- **P6.** `base` recovers a verified logarithm (`index_calculus.verified` and `matches_planted`) at p <= 40009 for at least 2 of 3 seeds; p = 80021
  may time out and be reported "not measured".

## Instances and the p-ladder

`ca-ic hec <arm> --model plane-quartic --field P --seed SEED --order-from auto --force --fb-cap 500000 --max-seconds 3600 --json`,
`RAYON_NUM_THREADS=1`. `--fb-cap 500000` exceeds the degree-1 place count at every ladder size, so the factor base is always the full
rational-point set (it never binds; it only lifts the default refusal cap). The instance is generated from `--field` and `--seed` and is shared by
every arm of a (P, SEED) cell (same curve, same planted target). Frozen ladder:

| P (prime) | ~log2 q | expected realized nb (largest prime subgroup; reported, not targeted) |
|--:|--:|--:|
| 2003 | 11.0 | ~17-28 |
| 8009 | 13.0 | ~24-33 |
| 20011 | 14.3 | ~33-39 |
| 40009 | 15.3 | ~36-42 |
| 80021 | 16.3 | ~40-46 (may time out) |

The realized nb is a property of each random curve's `#Jac` factorization and is **reported per cell**, not targeted; the within-instance A/B
pairing (lever on/off on the same curve and target) is clean regardless of nb. Runner: `pq_ab.sh`; summarizer and rules: `pq_summary.py`, both in
this directory.

## Arms (per (P, SEED) cell)

- **base**: `run ... ` (Diem lines, full rational-point factor base) -- the current index-calculus baseline for this path, the owner-criterion baseline.
- **comb**: `base` + `--restart-comb 8`.
- **lp**: `base` + `--large-primes 2`.
- **rhop**: `rho --rho-predict-only ...` (matched rho cost model, negation-map; no walk). `--rho-automorphism` is hyperelliptic-only and NOT used.
- **rho**: `rho ...` (matched rho, measured walk on the same planted target), where it finishes within the cell timeout.

Arm order inside a cell is the stable hash order of `sha256("pq-diem-20261208/order/v1|<master>|<P>|<seed>|<arm>")`, reproducible and independent of
outcomes. Single thread throughout. Per-cell timeout 1800 s; a run over it is **not measured** (never a positive or negative result).

## Pilot (harness check; selects nothing)

Pilot seed `1358957281` (pilot i=1), P in {2003, 20011, 40009}, every arm, per-run timeout 1800 s: confirms the runner, the identity gate and
`pq_summary.py measured --test-seeds 1358957281` work on real output. If a (P, seed) pilot cell has no instance or no verified recovery, pilot i=2
(`1638567041`) then i=3 (`2638818304`) is used for that P only. Pilot values never enter a verdict. There is no tunable parameter, so the pilot
selects nothing. `[pcc:unverified]`

## Measured cells

Measured seeds i=1..3: `3432585016`, `1601178811`, `2774610071`. Every (P, SEED) cell runs `base`, `comb`, `lp`, `rhop`, `rho` in the hash order
above. Replay (pass 2): every cell of measured seed 1 again (repeatability and A/A timing control; not an independent replicate). A container
restart mid-cell sets that cell aside; the runner skips cells already recorded with exit 0 and reruns the unfinished one whole.

## Metrics (as in the predecessor studies; `group_ops_total` is absent on a direct run, so computed from the per-phase fields)

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (includes the factor base, the relations and their checks).
- **end-to-end seconds** = the run JSON's `seconds_total` (instance preparation `seconds_prepare` excluded; everything the run does after it included:
  the plan, the factor base, the relations, the linear algebra, the check of the logarithm). The predecessor's "registered wall" (`factor_base +
  relations + linear_algebra` seconds) is reported beside it as **wall**; **outside** = end-to-end - wall.
- **counted group operations** = `index_calculus.group_ops` (= `factor_base.group_ops` + `relations.group_ops`); reported (the comb moves it).
- **S_w** = `total` + `w * field_ops.index_calculus.inv`, w in {8, 32}. A carry-over verdict is **robust** only if it also holds for S_8 and S_32.
- **matched rho model total** = `rho.prediction.expected_group_ops * field_ops.c_j.add_mul`; **model seconds** = `rho.prediction.predicted_seconds`
  (noisy; a 64-addition timing). **measured rho** = `rho.group_ops`, `rho.seconds` (where the walk finished). A model has no setup stage, so an arm's
  end-to-end seconds are compared with it.
- **realized nb** = `group.n`.bit_length(), per cell.

## Gate

1. **Run gate.** A run is reported only if `index_calculus.verified == true` and `matches_planted` (for `base`/`comb`/`lp`), or, for `rhop`,
   `status == "predicted"` with positive `expected_group_ops` and `c_j.add_mul`, or, for `rho`, `rho.verified == true`. `relations.walk_threads == 1`.
   `relations.restart_comb` equals the arm's comb (0 for `base`/`lp`, 8 for `comb`). A run over the cell timeout is **not measured**. `[pcc:unverified]`
2. **Identity gate E0 (per (P, SEED), over the arms that solve: `base`, `comb`, `lp`).** `index_calculus.recovered`, `group.n`, `factor_base.size`,
   `relations.lines.smooth` and `linear_algebra.stats.{columns_in,rows_in}` are equal across the three arms. (The levers may change only
   `index_calculus.group_ops`, the `field_ops`, the `large_primes` block, `relations.restart_comb` and the timings.) A cell that fails E0 is
   **FAILED**, named with the differing fields, and contributes nothing to any carry-over verdict. `[pcc:unverified]`

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size P iff its `total` **and** its end-to-end seconds are both lower in the median **and** in at least 2 of 3 seeds. `[pcc:unverified]`

- **H1, lever carry-over (headline).** Does `comb` improve on `base`? Does `lp` improve on `base`? For each size, with robustness (S_8, S_32). The
  prediction is NO for both (P2, P3). A carry-over that improves is reported as a **measured improvement over the path's own baseline** only where E0
  holds, it improves and it is robust; otherwise the measured direction is stated exactly (equal / worse / mixed). `[pcc:unverified]`
- **H2, distance to rho (the distance remaining).** For `base` at each size: `total`/model-total, `S_8`/model, `S_32`/model, end-to-end
  seconds/model-seconds and end-to-end seconds/measured-rho-seconds (for `rhop` and the measured `rho`), ratios of medians with per-seed ratios, and
  the outcome (below / above / mixed). Reported, never a gate. `[pcc:unverified]`
- **H3, scaling.** OLS slope of `log(base total)` and of `log(base seconds_total)` on `log(q)` (realized q) over the ladder, seed bootstrap 95%
  interval (B=2000, seeded from the master), and the same for the matched-rho model. "Grows more slowly" is stated only if the upper end of one
  interval is below the lower end of the other. `[pcc:unverified]`
- **H4, where the cost is (descriptive).** For each size: `factor_base.{seconds,group_ops}`, `relations.{seconds,group_ops,lines.smooth,
  line_smooth_rate}`, `linear_algebra.{seconds,stats.mulmods,stats.columns_in}`, wall, outside, end-to-end seconds and `total`, median over seeds.

| outcome | wording |
|---|---|
| E0 holds, a lever improves on `base` and robust at P | measured improvement of the path's end-to-end cost by that lever at P (output identical; rho gap stated) |
| a lever equal/worse/mixed | stated exactly (no improvement worded) |
| E0 fails at (P, seed) | the lever changed the math: reported as a defect, no improvement worded |
| a cell FAILED / not measured | reported as such; no verdict on that cell |
| base total/rho > 1 and non-decreasing | distance to rho reported as the distance remaining; the reduced-base double-large-prime named as the next lever |

## Seed manifest (`docs/experiment-seeds.md`)

Study `pq-diem-20261208`; master `0x84d43085c1157a6e` = first 8 bytes of `sha256("pq-diem-20261208/master/v1")`. Child seeds
`sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a big-endian u32:

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0xcc991738 | 3432585016 |
| measured | 2 | 0x5f700cbb | 1601178811 |
| measured | 3 | 0xa5613097 | 2774610071 |
| measured (replacement) | 4 | 0x863d3aa5 | 2252159653 |
| measured (replacement) | 5 | 0x6bc1f4a3 | 1807873187 |
| measured (replacement) | 6 | 0xe9485e85 | 3913834117 |
| pilot | 1 | 0x51000ae1 | 1358957281 |
| pilot | 2 | 0x61aa8c81 | 1638567041 |
| pilot | 3 | 0x9d492c00 | 2638818304 |

**No-instance / no-recovery rule.** If every arm of a (P, seed) cell reports no instance or no verified recovery (e.g. point counting and BSGS and the
lattice all fail, or a timeout at a large P), that cell is replaced, at that P only and in pass 1 only, by the next unused replacement seed (i=4, then
5, then 6). The seeds in use per P and every dropped cell are listed in the summary. A cell that fails for any other reason is not replaced. `[pcc:unverified]`

Streams: `--seed SEED` seeds the engine's instance construction and relation draws with its fixed per-stream constants; the instance is shared across
the arms of a cell by construction (same curve, same planted target), which E0 checks. Different seeds are independent instances.

## Execution rules

One executable for the whole study, rebuilt from this tree with no source change after it, sha256 in the bench record; runs are **serial** and the
container runs nothing else while a stage runs; `host.log` gets a line per cell (CPU model, cores, load). Resume checkpoint (`scripts/checkpoint.sh`)
and a benchmark record (`tools/benchrec.py`) before the first pilot run; raw JSONs archived in the record and the PR (an archive over 64 KiB is kept
under the limit or declared with the `large-file-ok` label). Pilot and measured stage are separate invocations of the same runner.

## Not in scope

The reduced-base double-large-prime (Diem/GTTD) implementation and its measurement (its own pre-registration -- the actual improvement lever);
`--fast-places` on the quartic (a no-op off the Cantor engine); the automorphism fold on special quartic families (Picard/superelliptic/Klein);
multi-threaded or `F_{2^k}` fast-walk collection (hyperelliptic-only); `--relations decomposition` on plane quartics; the supersingular `(p+1)^3`
source (smooth order, no large prime subgroup); hyperelliptic-vs-quartic comparison (different curves and groups -- each is compared only to its own
matched rho); any claim about the algorithm's exponent beyond the reported OLS slopes. `[pcc:unverified]`

## Amendments

Each amendment is dated and states what it changes and why. The frozen body above, the runner `pq_ab.sh`, the instance command, the seed manifest,
the run gate, the identity gate E0, every metric formula and the H1-H4 decision-rule definitions are **unchanged** by every amendment below.

- **2026-12-09 (post-run, presentation only).** `pq_summary.py` was extended to *emit* three outputs that the frozen decision rules already call
  for but the first version of the script did not print: (a) the **H4 "where the cost is" descriptive table** (per-phase `factor_base`,
  `relations`, `linear_algebra` seconds/group-ops, `line_smooth_rate`, wall, outside, end-to-end seconds, total -- all read straight from the run
  JSON fields the "Metrics" and "H4" sections name); (b) the **A/A replay comparison** of pass 2 against pass 1 for measured seed 1 (counted-unit
  identity and the seconds ratio -- the "Replay (pass 2)" the "Measured cells" section prescribes); (c) the **H3 seed bootstrap 95% interval**
  (B=2000, RNG seeded from the study master `0x84d43085c1157a6e`) and the "grows more slowly only if the intervals are disjoint" verdict the H3 rule
  defines. It also prints the **seeds-in-use / dropped-size note** demanded by the no-instance/no-recovery rule. No counted metric, gate threshold,
  seed, arm or decision rule was added or changed; the per-cell raw JSONs are untouched; the headline verdicts (E0, H1 null, H2 ratios, H3 point
  slopes) are identical to those the first version computed. This edit is recorded here because it was made after the runs existed, and it changes
  only how the frozen rules are *displayed*, not what they decide. `[pcc:unverified]`
- **2026-12-09 (outcome record, not a rule change).** At **P = 80021** every arm of all three measured seeds (i=1,2,3) refused at ~0.1 s with
  "the smallest factor base (B = 1) has about 2^16.3 places (cap 2000)...": `--order-from auto` does not plant a target at a ~49-bit group (the
  point-count/BSGS work cap), so the run takes the relation-lattice path, whose factor-base cap `LATTICE_FB_CAP = 2000` is below the ~2^16.3
  rational places the full base needs. Per the frozen **no-instance/no-recovery rule** the three cells were replaced, pass 1 only, by replacement
  seeds i=4,5,6 (`2252159653, 1807873187, 3913834117`); all three replacements refused identically (the cause is field-size-structural, not
  seed-dependent). The size is therefore **dropped and reported "not measured"**, as prediction P6 and the ladder note ("may time out") anticipated.
  The feasible measured ladder is {2003, 8009, 20011, 40009}. This records what happened; it changes no rule. `[pcc:unverified]`
