# Pre-registration: fixed-base comb for walk restarts in genus-3 relation collection, paired A/B (nb 40-52)

Frozen 2026-12-07, **before any pilot or measured run of this study**. Code under test: `--restart-comb W` (`FixedBase` and `RestartComb` in
`suite/src/highgenus/ic.rs`, used by `collect_relations_decomp` and by `collect_relations_lp` in DLP mode; plumbing in `pipeline.rs` and
`suite/src/cli/tools/ic/hec.rs`), commits `334b6c71` and `c21c3678` of PR #2363. Predecessor: the order-14 study `../hec-decomp-fold14-20261207/`
(PR #2362), whose template, metrics and wording this follows. Nothing below may be edited after the first run of this study; a change needs a
dated amendment that says what it replaces and why, made before the outcome it affects. Everything is `[pcc:unverified]` until a bench record
says otherwise, and none of it is a result: the comb is a hypothesis under test.

## What is being tested, and why

Every relation walk of the decomposition arms and of the walk arm restarts after `restart_every = 8` smooth hits, from a fresh uniform
`αD₁ + βD₂`, computed with two double-and-add scalar multiplications (about `1.5 · bits` group operations each, `1.5 · 2 · 52 = 156` at nb 52).
At a smooth rate of 0.17 a walk lasts about 48 trials of one addition each, so the restart costs about three times the walk. Read off the order-14
study's own run JSONs (not a new run): at nb 52 the headline `arm2f14` run has `relations.walk` trials 852,759, walks 17,705 and
`walk_group_ops` 3,613,823, and 852,759 + 17,705 × 156 = 3.61M, so about 77 % of the relation-phase group operations are restarts. At the
calibrated cost of one addition (4.3 µs) the group operations are most of the relation wall, and relation collection is about two thirds of
the order-14 wall at nb 52.

The change: a fixed-base windowed comb. For each of `D₁` and `D₂` the multiples `d · 2^{wi} · D` (`1 ≤ d < 2^w`, `i < ⌈bits(N)/w⌉`) are built once per
collector call (their additions are counted, as setup operations), and `αD₁ + βD₂` is the sum of at most `2⌈bits/w⌉ − 1` table entries (about 26 additions
at nb 52, w = 4). The group element is the same for the same `(α, β)` (elements are canonical), the RNG stream is unchanged, so **the walks, the
trial count, the relations, the matrix and the recovered logarithm are bit-identical** with and without the comb; only the group operations, the
field operations they cost and the time change. That identity is a gate of this study (below), not an assumption.

The matched rho models carry no restart overhead (a rho walk is one long walk), so the comb should narrow the gap to them, not widen it.
This is not an accounting change: operations that were executed are no longer executed (counted by the group's own operation counter and by the
field-operation counters), and wall time is measured.

Scope, stated before the data: this changes the cost of one stage of the engine for the `jacobi` family it was measured on and, in the
code, for every curve that goes through `collect_relations_decomp` or `collect_relations_lp` in DLP mode; the measured claim is limited to
`y² = c(x⁷ + a)` at the registered sizes. No asymptotic claim: the restart share falls as the walk length grows, and the exponent of the
algorithm is untouched. Parameters are toy / synthetic public benchmark instances (the registered generator, N ≈ 2⁴⁰..2⁵⁵).

## Prior art and its status

Fixed-base windowed (comb) scalar multiplication is textbook (Brickell-Gordon-McCurley-Wilson; Lim-Lee), seen here only as a recollection; the
research-kb MCP server is unreachable from this session (blocker recorded in the PR). No novelty claim is made: the contribution under test is
the measured effect on this engine. `[pcc:unverified]`.

## Disclosure of exploratory work that informed this design (excluded from every cell)

All single thread (`RAYON_NUM_THREADS=1`), instance flags as below, never a study seed.

1. Reading the order-14 study's archived run JSONs (nb 52 headline arm; the archive is in that study's `ab14-runs.tar.gz`). The numbers above come from there.
2. Scratch run, seed `7`, nb 40, `arm2f14` (α 0.75, L2), comb off then `--restart-comb 4`: trials 34,095, smooth 5,741, walks 722, relations 1,354 and the linear
   algebra (142,497 mulmods) identical; `relations.group_ops` 144,469 → 72,577; `field_ops.relations.mul` 55.28M → 35.10M, `.inv` 2.40M → 1.44M;
   `relations.seconds` 0.714 → 0.526. Every non-timing field outside the operation counters is equal in the two JSONs.
3. Regression check, seed `3698599408` (a measured seed of the *predecessor*, not of this study), nb 40, `arm2f14`: the new binary with the comb off reproduces
   **every** non-timing field of the predecessor's archived JSON, operation counters included; with `--restart-comb 6`: `relations.group_ops` 157,302 → 86,577.
4. Walk arm, seed `1`, nb 36, `--restart-comb 4`: verified, `walk_threads` 1, 480 walks, 21,491 trials, `walk_group_ops` 31,332.
5. Unit tests: `fixed_base_comb_equals_scalar_mul_in_fewer_ops` (windows 1..6, edge and random scalars, two-base start) and
   `restart_comb_gives_identical_relations_in_fewer_group_ops` (both collectors, windows 0, 2, 4, 6) pass; `cargo clippy` reports the same 26 findings
   with and without the change, none in a touched file.

So the predictions below are **not blind**. Not run anywhere: the `f2` arm and the walk with the comb at the registered sizes, nb 44, 48, 52 with the comb,
the window pilot, every measured seed.

## Predictions written before the data (reported, none is a decision rule)

- **P1.** `relations.group_ops` with the comb over without, headline `f14` arm, at nb 52: in [0.30, 0.45].
- **P2.** `field_ops.relations.mul` with over without, `f14`, nb 52: in [0.55, 0.75].
- **P3.** Wall (`factor_base + relations + linear_algebra` seconds) with over without, `f14`, nb 52: in [0.55, 0.80].
- **P4.** The `f14` total over the `rhopa` model total at nb 52 falls with the comb by a factor of at most 0.85 (it was 0.120 for the predecessor's headline arm).
- **P5.** Every pair passes the identity gate E0.

## Instances

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed SEED --no-fold --fb-cap 400000 --force --max-seconds 3600 --json`,
`RAYON_NUM_THREADS=1`, NB = 40, 44, 48, 52 (the walk only at 40 and 44). The instance is generated from `--seed` and `--n-bits` and shared by every arm
of a (NB, seed) cell. Runner: `restart_comb_ab.sh`; summarizer and rules: `restart_comb_summary.py`, both in this directory.

## Arms

Three families, each run twice per (NB, seed): `w0` (comb off, the engine as merged) and `wW` (`--restart-comb W`, W chosen by the pilot below):

- **f14**: `hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 --large-primes 2` (the order-14 fold, fixed α, no selection);
- **f2**: `hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2` (the ± fold, fixed α);
- **walk** (NB ≤ 44): `hec run --relations walk` (the engine's baseline, the "current index-calculus baseline" of the owner's criterion);
- **rhop**: `hec rho --rho-predict-only` and **rhopa**: `hec rho --rho-predict-only --rho-automorphism`, the matched rho cost models. They do not restart and
  do not take the flag; they are re-measured here so that model and arms share the host and the binary. The measured rho walks of the predecessor are not run.

## Window pilot (chooses W; the measured seeds never do)

Pilot seed `964465301` (pilot i = 1), NB = 40, 48, 52, arm `f14` with `--restart-comb` w ∈ {0, 2, 3, 4, 5, 6, 8}, per-run timeout 900 s. **W = the w ≥ 2 that
minimises the sum over the three NB of `relations.group_ops`** (a deterministic count; ties by the smaller w). Wall is reported, never used. If the pilot seed has
no instance at some NB, pilot i = 2 (`965511587`), then i = 3 (`1742937189`), is used for that NB only. `restart_comb_summary.py pilot` prints W.

## Measured cells

Measured seeds i = 1..3: `1481574727`, `3853519789`, `2939532753`. Every (NB, seed) cell runs `f14_w0`, `f14_wW`, `f2_w0`, `f2_wW`, `walk_w0`, `walk_wW` (NB ≤ 44),
`rhop`, `rhopa`, in the order of `sha256("<study>/order/v1|<master>|nb|seed|arm")`. Replay (pass 2): every cell of measured seed 1 again, same order rule (repeatability and
A/A timing control; not an independent replicate). Per-run timeout 1800 s ("not measured" beyond it, never a negative or a positive result).

## Metrics (as in the predecessor)

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (includes the factor base, the relations and their checks, and the comb tables);
- **wall** = `factor_base.seconds + relations.seconds + linear_algebra.seconds` (single thread);
- **S_w** = `total + w · field_ops.index_calculus.inv + 200 · relations.total` for decomposition arms (the walk: without the relation term), w ∈ {8, 32}; for a model
  `expected_group_ops × (c_j.add_mul + w · c_j.add_inv)`. A verdict is **robust** only if it also holds, in median, for S_8 and S_32;
- **rho model total** = `rho.prediction.expected_group_ops × field_ops.c_j.add_mul`; **model wall** = `rho.prediction.predicted_seconds` (noisy: a 64-addition timing);
- **stage metrics, descriptive:** `relations.group_ops`, `field_ops.relations.mul`, `field_ops.relations.inv`, `relations.seconds`, `relations.walk.setup_group_ops`.
- The predecessor's accounting disclosures (a)-(d) carry over unchanged. New: **(e)** the comb's table additions are inside every count above; **(f)** the models are not
  changed by the comb, so any change in the ratio to a model is the arm's.

## Gate

1. **Run gate.** A run is reported only if `index_calculus.verified == true` and `matches_planted`, `relations.walk_threads == 1`, `relations.restart_comb` equals the
   flag (0 for `w0`), and the fold fields are right (`f14`: `decomposition.fold_order == 14` with a `fold14` block of order 14; `f2`: `fold_order == 2`, no `fold14` block);
   for `rhop` and `rhopa`: `status == "predicted"` with positive `c_j.add_mul` and `expected_group_ops` (and `class_size == 14` for `rhopa`). A run over its timeout is
   **not measured**.
2. **Identity gate E0 (per pair `w0`/`wW` of one family at one (NB, seed)).** After removing exactly these fields, every other field of the two JSONs is equal:
   any key `seconds`, `seconds_*`, `*_seconds`, `restart_comb`, `group_ops`, `walk_group_ops`, `setup_group_ops`, `collection_group_ops`, `replay_group_ops`,
   `index_calculus_in_additions`, and the whole `field_ops` object and `software`. In particular `relations.total`, `relations.walk.{trials,smooth,walks,duplicates}`,
   the whole `linear_algebra` block (matrix and mulmods), `index_calculus.{recovered,trials}`, `group` and `instance`. A pair that fails E0 is **FAILED** with the
   differing keys named and contributes nothing to any improvement verdict; a failing pair anywhere means the comb changed the output and no improvement is worded
   for that family and size.
3. A cell is also FAILED if `group.n` or `instance.planted_k` differ between arms of one (NB, seed).

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size NB iff its total **and** its wall are both lower in the median **and** in at least 2 of 3 seeds (a seed counts when both are lower in it).

- **H1, comb vs the old restart, same family** (the headline of this study). `f14_wW` improves on `f14_w0`, `f2_wW` on `f2_w0`, `walk_wW` on `walk_w0` (NB ≤ 44), at each NB, with
  robustness. The claim "measured improvement of the engine's relation collection" is made only for the family-size pairs where E0 holds, H1 holds and it is robust.
  Registered headline sizes: nb 48 and nb 52 for `f14`.
- **H2, against the current index-calculus baseline.** `f14_wW` improves on `walk_w0` (the engine as merged) at NB ≤ 44, reported beside `f14_wW` against `walk_wW` (the
  matched baseline). Only the matched comparison supports "faster than the walk for this reason"; H2 is stated both ways.
- **H3, distance to rho.** For `f14_w0`, `f14_wW`, `f2_w0`, `f2_wW` at each NB: total/model total and wall/model wall for `rhop` and `rhopa`, ratios of medians with per-seed ratios beside,
  and the outcome in the predecessor's wording (**both lower**, **mixed** named, **neither**; both lower is "robust" only if S_8 and S_32 agree). Reported, not a gate: the distance remaining.
- **H4, scaling.** OLS slope of log(total) and of log(wall) on log(q) (realized q) over NB 40-52, seed bootstrap 95 % interval (B = 2000, seeded from the master), for `f14_w0`, `f14_wW`,
  `f2_w0`, `f2_wW`, `rhop`, `rhopa`. "Grows more slowly" is stated only if the upper end of the arm's interval is below the lower end of the comparator's.
- **H5, where the saving comes from (descriptive).** For each family and NB: `relations.group_ops`, `field_ops.relations.mul`, `field_ops.relations.inv`, `relations.seconds`,
  `setup_group_ops` with over without (median of per-seed ratios), and the share of the relation wall that the group operations were (`seconds_per_add × relations.group_ops / relations.seconds`).

| outcome | wording |
|---|---|
| E0 holds, H1 holds and robust at NB | measured improvement of the relation collection by the comb at NB (output identical; rho gap stated) |
| H1 holds, not robust | holds on the registered total only; not worded as an improvement |
| H1 mixed or neither | named exactly (total only, wall only, neither) |
| E0 fails at (NB, seed, family) | the comb changed the output: reported as a defect, no improvement worded |
| a cell FAILED / not measured | reported as such; no verdict on that cell |

## Seed manifest (`docs/experiment-seeds.md`)

Study `hec-restart-20261207`; master `0xd968d16d50670682` = first 8 bytes of `sha256("hec-restart-20261207/master/v1")`. Child seeds
`sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a big-endian u32:

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0x584f0947 | 1481574727 |
| measured | 2 | 0xe5b00bad | 3853519789 |
| measured | 3 | 0xaf35b5d1 | 2939532753 |
| measured (replacement) | 4 | 0x9521c8c4 | 2502019268 |
| measured (replacement) | 5 | 0xcf5703f4 | 3478586356 |
| measured (replacement) | 6 | 0x5869922b | 1483313707 |
| pilot | 1 | 0x397c9295 | 964465301 |
| pilot | 2 | 0x398c89a3 | 965511587 |
| pilot | 3 | 0x67e31c65 | 1742937189 |

**No-instance rule.** If every run of a (NB, seed) pair reports `no hyperelliptic Jacobi-sum instance`, that pair has no instance at that NB, and at that NB only it is
replaced by the next unused replacement seed (i = 4, then 5, then 6), pass 1 only. Every rule then applies unchanged to the three seeds in use at that NB. The seeds in use
per NB and every dropped pair are listed in the summary; `--as-frozen` applies the Gate literally to the three manifest seeds as well, and both are reported.
A pair that fails for any other reason is not replaced.

Streams: `StdRng` seeded from `--seed` with the engine's fixed per-stream constants. The instance is shared across arms; **the relation stream of `w0` and `wW` is the same stream by
construction** (the comb consumes no randomness), which E0 checks; the streams of different families are independent.

## Execution rules

- One executable for the whole study (built from the commit that carries this file's parent code, `c21c3678`), its sha256 recorded in the bench record; runs are **serial** and the
  container runs nothing else while a stage runs (no builds, no other experiment); `host.log` gets a line per cell (CPU model, cores, load). A stage whose cells ran on two different hosts is rerun whole.
- A container restart during a cell sets that cell aside; the runner skips cells already recorded with exit 0 and reruns the unfinished one whole. Set-aside runs stay in the archive and are disclosed.
- Resume checkpoint (`scripts/checkpoint.sh`) and a benchmark record (`tools/benchrec.py`) before the first run of the pilot; raw JSONs archived in the record and the PR.
- The pilot and the measured stage are separate invocations of the same runner.

## Not in scope

Explicit genus-3 addition formulas (a Cantor addition costs 234 products and 11 inversions in this engine and is one per trial, the other large cost), batching of inversions across
walks, a pooled-restart variant (a different relation stream, which would need its own equivalence argument), a faster smoothness test, plane quartics (Diem line relations), GHS covers,
cover-and-decomposition over F_(q⁶), an Õ(q) analysis (each its own pre-registration); multi-threaded collection; any curve other than `y² = c(x⁷ + a)`; the measured rho walks.

## Amendment 1 (2026-12-07, before any pilot or measured run of this study)

A dry run of `restart_comb_ab.sh` and `restart_comb_summary.py measured` on **non-study** seeds 11, 12, 13 at nb 40 with W = 4 (scratch directory, not a cell of this study,
no result drawn from it) found one field the Gate's E0 list did not name: `plan.predicted.predicted`, a formatted seconds string (`human_seconds` of the run's own timing
calibration). It was the only differing field in 2 of 3 walk pairs; every count (`relations.total`, trials, smooth, walks, duplicates, the matrix) was equal. **Replaces:** the removal list
of the identity gate E0 gains "every key `predicted` whose value is a string". Nothing else changes; the dry run's other outputs (E0 holding in the 3 `f14` and 3 `f2` pairs, with
`relations.group_ops` ratios about 0.51 and 0.42) are not used. The summarizer implements the amendment (`strip`).
