# Pre-registration: fast degree-1 factor-base enumeration (`--fast-places`) in genus-3 index calculus, paired A/B (nb 40-52)

Frozen 2026-12-08, **before any pilot or measured run of this study**. Code under test: `--fast-places` (`HyperellipticCurve::fast_degree_one_places` and
`fast_places_applies` in `suite/src/highgenus/cantor.rs`, used by `enumerate_places` in `suite/src/highgenus/ic.rs`; plumbing in `pipeline.rs` and
`suite/src/cli/tools/ic/hec.rs`), commit `940bd475` of PR #2435. Predecessor: the comb study `../hec-restart-20261207/` (PR #2373, merged), whose template, metrics and
wording this follows. Nothing below may be edited after the first run of this study; a change needs a dated amendment that says what it replaces and why, made before the
outcome it affects. Everything is `[pcc:unverified]` until a bench record says otherwise, and none of it is a result: the lever is a hypothesis under test.

## What is being tested, and why

A CPU profile (callgrind, scratch, never a study seed; one order-14 comb run at nb 40) found that **68 % of the instructions are spent building the factor base and 29 % in the
relation path**. The factor base is enumerated twice per run: once by the plan (`counted_places` in `pipeline.rs`, which builds a whole factor base on a random stream of its
own only to count the places by degree) and once by the run. Both call `HyperellipticCurve::places_above` for every monic irreducible `π = x − a`, which forms
`F_p[x]/(π)`, reduces `f`, and finds the roots of `t² − f(a)` with the generic extension-polynomial root finder (`gcd(t² − c, t^q − t)` by `powmod`, then random equal-degree
splitting): about 25 µs and about 4·10⁵ instructions per `x` (7.1 G instructions over the 16,884 places of the nb 40 profile run), with heavy allocation. Both enumerations run before the timer that `factor_base.seconds` reads, so the **registered
wall of the predecessor studies (`factor_base + relations + linear_algebra` seconds) does not contain them**, while `seconds_total` (end to end) does and
`field_ops.index_calculus` (hence `total`) does too.

Read off the predecessor's archived comb-on `f14` runs (not a new run): at nb 52 the factor base is 177-230 M of `total`'s 0.96-1.08 G products (18-23 %) and 129-168 M of the 156-195 M
inversions (83-86 %), and `seconds_total` is 24.5-28.6 s against a registered wall of 11.2-11.8 s, so 13-17 s per run are outside the registered wall (Disclosure 13 of that study).

The change: for `y² = f(x)` over a prime field of odd characteristic that fits a word, the degree-1 places are produced by Euler's criterion (`c = f(a)`: no place when `c` is a
non-square, one place `(a, 0)` when `c = 0`, two places `(a, ±r)` with `r = √c` otherwise) and, **to keep the random stream identical**, the draws that the generic splitter would
make are made on the same stream with the same call (`Fp::random`) and tested by Legendre symbols: for roots `±r` of `t² − c` and a draw `u`, the split `gcd(t² − c, (t+u)^((p−1)/2) − 1)`
is proper iff exactly one of `u + r`, `u − r` is a nonzero square, i.e. iff `u² − c` is a non-square when `u² ≠ c`, and iff `2u` is a square when `u² = c`. The places, their order,
their `Divisor`s and the state of the random stream after the enumeration are then the generic path's, so **the relation walks, the trial count, the relations, the matrix and the
recovered logarithm are bit-identical** with and without the flag; the counted group operations are identical; only the field operations of the factor base and the time change.
Degree ≥ 2 places, `h ≠ 0`, characteristic 2 and extension base fields keep the generic path. That identity is a gate of this study (below), and a unit test
(`fast_places_match_the_generic_enumeration_and_stream`, 11 primes from 3 to 1009, genus 1-3, three curves each, bounds 1 and 2 where p ≤ 103: at most 180 cases, at least 60 asserted to have run, at least one place with y = 0 asserted; places, their order and the next 8 draws of the stream compared) passes.

Not an accounting change: operations that were executed are no longer executed (counted by the field-operation counters and visible in the instruction profile), and time is
measured end to end. **What it is not:** an algorithmic improvement of the index calculus. The enumeration of `p` degree-1 places costs `O(p)` field operations either way; the
change replaces a polynomial-arithmetic root finder by two Legendre symbols and a square root per `x`, a constant factor on a stage that costs `O(p) = O(N^(1/3))` for a group of order `N ≈ p³`. The relation stage, which
is what the exponent comes from, is untouched. Because the stage's cost is **in** `total`, `S_8` and `S_32` (and in `seconds_total`) and **not** in the registered wall, the lever
should move those and leave the registered wall within noise; the decision rules below are worded for that (H1 uses `total` and end-to-end seconds, and reports the wall). `[pcc:unverified]`

Scope, stated before the data: the measured claim is limited to `y² = c(x⁷ + a)` at the registered sizes (the `jacobi` family of the predecessor studies); in the code the flag
applies to every `y² = f(x)` over a word-size prime field of odd characteristic that goes through `enumerate_places` or the plan's count of places. Parameters are toy /
synthetic public benchmark instances (the registered generator, N ≈ 2⁴⁰..2⁵⁵). No asymptotic claim.

## Prior art and its status

Computing square roots and quadratic characters by Euler's criterion and Tonelli-Shanks, and enumerating the `x` with `f(x)` a square for the affine points, is textbook. The
research-kb MCP server is unreachable from this session (blocker recorded in the PR). No novelty claim is made: the contribution under test is the measured effect on this engine
and the identity of its output. `[pcc:unverified]`.

## Disclosure of exploratory work that informed this design (excluded from every cell)

All single thread (`RAYON_NUM_THREADS=1`), never a study seed.

1. Callgrind profile (seed `4242`, nb 40, order-14 fold, `--restart-comb 8`): 20.81 G instructions; `build_factor_base` 67.9 % (the plan's count about 7.1 G and the run's own build about 7 G);
   `collect_relations_decomp` 28.9 %. Scratch, not evidence; read for the cause, not for a ratio.
2. The archived comb-study run JSONs (`../hec-restart-20261207/restart-runs.tar.gz`) read for the factor-base shares quoted above.
3. Scratch pair, seed `7`, nb 40, `f14` with `--restart-comb 8`, flag off then on: `relations.group_ops` 82,594 and `factor_base.group_ops` 240 in both; every field outside timings and
   the two factor-base field-operation blocks equal (the gate below, applied by hand); `field_ops.factor_base` products 12.39 M → 2.52 M, inversions 8.91 M → 3,123;
   `field_ops.index_calculus` products 49.84 M → 39.97 M; `seconds_total` 1.42 → 0.56 s; the registered wall 0.465 → 0.499 s (the second run overlapped a compilation job; not a measurement).
4. The unit test above passes (7 s). `cargo clippy --release --lib --tests` reports 26 findings in 17 files, the same count as the predecessor's baseline, none in a file this change touches.

So the predictions below are **not blind** at nb 40 for `f14`; they are blind at nb 44, 48, 52, for `f2` and for the walk. Not run anywhere: any other seed, size or family.

## Predictions written before the data (reported, none is a decision rule)

- **P1.** `field_ops.factor_base.inv` with over without, `f14`, at every NB: at most 0.01 (the maximum over NB is tested).
- **P2.** `field_ops.factor_base.mul` with over without, `f14`, nb 52: in [0.10, 0.30].
- **P3.** `total` with over without, `f14`, nb 52: in [0.78, 0.92] (from the archived factor-base share and P2).
- **P4.** `S_32` with over without, `f14`, nb 52: in [0.15, 0.40] (the factor base was 83-86 % of the inversions).
- **P5.** `seconds_total` with over without, `f14`, nb 52: in [0.40, 0.60].
- **P6.** Registered wall with over without, `f14`, nb 52: in [0.95, 1.05] (not changed by the lever; the predecessor's A/A spread was 0.88-1.11, so this may miss on noise alone).
- **P7.** Every pair passes the identity gate E0.

## Instances

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed SEED --no-fold --fb-cap 400000 --force --max-seconds 3600 --json`,
`RAYON_NUM_THREADS=1`, NB = 40, 44, 48, 52 (the walk only at 40 and 44). The instance is generated from `--seed` and `--n-bits` and shared by every arm of a (NB, seed) cell.
Runner: `profile_ab.sh`; summarizer and rules: `profile_summary.py`, both in this directory.

## Arms

Three families, each run twice per (NB, seed): `fb0` (the engine as merged, with the comb: `--restart-comb 8`, the window of the predecessor study) and `fb1` (the same plus `--fast-places`):

- **f14**: `hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8` (the order-14 fold, fixed α, no selection);
- **f2**: `hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8` (the ± fold, fixed α);
- **walk** (NB ≤ 44): `hec run --relations walk --restart-comb 8` (the engine's baseline, the "current index-calculus baseline" of the owner's criterion);
- **rhop** and **rhopa**: `hec rho --rho-predict-only` and `--rho-predict-only --rho-automorphism`, the matched rho cost models, re-measured here so that model and arms share the host and the binary.
  They take no flag.

There is no tunable parameter, so there is no pilot that chooses anything: the pilot below is a harness check on a pilot seed (the gate and the summarizer run on real output), not a selection.

## Pilot (harness check; selects nothing)

Pilot seed `236871456` (pilot i = 1), NB = 40, 48, 52, every arm of the families above, per-run timeout 900 s: confirms that the runner, the gate and `profile_summary.py measured --test-seeds 236871456`
work on real output. If the pilot seed has no instance at some NB, pilot i = 2 (`2177768467`), then i = 3 (`182309521`), is used for that NB only. Pilot values are never in a verdict.

## Measured cells

Measured seeds i = 1..3: `2182053666`, `2128788016`, `3194921706`. Every (NB, seed) cell runs `f14_fb0`, `f14_fb1`, `f2_fb0`, `f2_fb1`, `walk_fb0`, `walk_fb1` (NB ≤ 44), `rhop`, `rhopa`, in the order of
`sha256("<study>/order/v1|<master>|nb|seed|arm")`. Replay (pass 2): every cell of measured seed 1 again, same order rule (repeatability and A/A timing control; not an independent replicate).
Per-run timeout 1800 s ("not measured" beyond it, never a negative or a positive result).

## Metrics (as in the predecessor, plus the end-to-end time)

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (includes the factor base, the relations and their checks, and the comb tables);
- **end-to-end seconds** = the run JSON's `seconds_total` (instance preparation excluded, everything the run does after it included: the plan, the factor base, the relations, the linear algebra,
  the check of the logarithm); **wall** (registered, as in the predecessor) = `factor_base.seconds + relations.seconds + linear_algebra.seconds`; **outside** = end-to-end − wall;
- **S_w** = `total + w · field_ops.index_calculus.inv + 200 · relations.total` for decomposition arms (the walk: without the relation term), w ∈ {8, 32}; for a model
  `expected_group_ops × (c_j.add_mul + w · c_j.add_inv)`. A verdict is **robust** only if it also holds, in median, for S_8 and S_32;
- **rho model total** = `rho.prediction.expected_group_ops × field_ops.c_j.add_mul`; **model time** = `rho.prediction.predicted_seconds` (noisy: a 64-addition timing). A model has no
  setup stage, so an arm's end-to-end seconds are compared with it (the registered wall is reported beside);
- **stage metrics, descriptive:** `field_ops.factor_base.{mul,inv}`, `field_ops.relations.{mul,inv}`, `relations.seconds`, outside seconds and its share of the end-to-end time.
- The predecessor's accounting disclosures carry over. New: **(g)** the registered wall excludes the factor-base enumeration and the plan's count of places (they run before its timer),
  `total` and `seconds_total` include them: the lever acts where only those two see it; **(h)** the models are not changed by the lever, so any change in the ratio to a model is the arm's.

## Gate

1. **Run gate.** A run is reported only if `index_calculus.verified == true` and `matches_planted`, `relations.walk_threads == 1`, `relations.restart_comb == 8`,
   `relations.fast_places` equals the arm's flag (false for `fb0`, true for `fb1`), and the fold fields are right (`f14`: `decomposition.fold_order == 14` with a `fold14` block of order 14;
   `f2`: `fold_order == 2`, no `fold14` block); for `rhop` and `rhopa`: `status == "predicted"` with positive `c_j.add_mul` and `expected_group_ops` (and `class_size == 14` for `rhopa`).
   A run over its timeout is **not measured**. `[pcc:unverified]`
2. **Identity gate E0 (per pair `fb0`/`fb1` of one family at one (NB, seed)).** After removing exactly these fields, every other field of the two JSONs is equal: any key `seconds`,
   `seconds_*`, `*_seconds`, `index_calculus_in_additions`, `software`, `fast_places`, every key `predicted` whose value is a string (as Amendment 1 of the predecessor), and the two blocks
   `field_ops.factor_base` and `field_ops.index_calculus`. **Stricter than the predecessor's:** every `group_ops` (`factor_base.group_ops`, `relations.group_ops`, `walk_group_ops`,
   `setup_group_ops`), `field_ops.relations`, `field_ops.replay` and `field_ops.c_j` (the counts) stay in the comparison and must be equal, besides `relations.total`, the walk counters,
   the whole `linear_algebra` block, `index_calculus.{recovered,trials}`, `group` and `instance`. A pair that fails E0 is **FAILED** with the differing keys named and contributes nothing to any
   improvement verdict; a failing pair anywhere means the lever changed the output and no improvement is worded for that family and size.
3. A cell is also FAILED if `group.n` or `instance.planted_k` differ between arms of one (NB, seed).

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size NB iff its `total` **and** its end-to-end seconds are both lower in the median **and** in at least 2 of 3 seeds (a seed counts when both are lower in it). `[pcc:unverified]`

- **H1, lever on vs off, same family** (the headline of this study). `f14_fb1` improves on `f14_fb0`, `f2_fb1` on `f2_fb0`, `walk_fb1` on `walk_fb0` (NB ≤ 44), at each NB, with
  robustness (S_8 and S_32 medians lower too). The registered wall is reported, never part of the rule (the lever does not act inside it). The claim "measured improvement of the engine's
  end-to-end cost" is made only for the family-size pairs where E0 holds, H1 holds and it is robust. Registered headline sizes: nb 48 and nb 52 for `f14`. `[pcc:unverified]`
- **H2, against the current index-calculus baseline.** `f14_fb1` improves on `walk_fb0` (the engine as merged) at NB ≤ 44, reported beside `f14_fb1` against `walk_fb1` (the matched baseline)
  and `f14_fb0` against `walk_fb0` (the predecessor's state). Only the matched comparison supports "faster than the walk for this reason"; H2 is stated all three ways.
- **H3, distance to rho.** For `f14_fb0`, `f14_fb1`, `f2_fb0`, `f2_fb1` at each NB: `total`/model total, `S_8`/model and `S_32`/model, and end-to-end seconds/model time, for `rhop` and `rhopa`
  (the registered wall beside), ratios of medians with per-seed ratios, and the outcome (**both lower** = total and end-to-end seconds below the model, **mixed** named, **neither**;
  both lower is "robust" only if S_8 and S_32 agree). Reported, not a gate: the distance remaining. A change in these ratios between `fb0` and `fb1` is the lever's.
- **H4, scaling.** OLS slope of log(total) and of log(end-to-end seconds) on log(q) (realized q) over NB 40-52, seed bootstrap 95 % interval (B = 2000, seeded from the master), for
  `f14_fb0`, `f14_fb1`, `f2_fb0`, `f2_fb1`, and the models. "Grows more slowly" is stated only if the upper end of the arm's interval is below the lower end of the comparator's.
- **H5, where the saving comes from (descriptive).** For each family and NB: `field_ops.factor_base.{mul,inv}`, `field_ops.relations.{mul,inv}`, `relations.seconds`, outside seconds, wall, end-to-end
  seconds and `total` with over without (median of per-seed ratios), and the outside share of the end-to-end time with and without.

| outcome | wording |
|---|---|
| E0 holds, H1 holds and robust at NB | measured improvement of the end-to-end cost by the lever at NB (output identical; the registered wall unchanged; rho gap stated) |
| H1 holds, not robust | holds on the registered total only; not worded as an improvement |
| H1 mixed or neither | named exactly (total only, end-to-end only, neither) |
| E0 fails at (NB, seed, family) | the lever changed the output: reported as a defect, no improvement worded |
| a cell FAILED / not measured | reported as such; no verdict on that cell |

## Seed manifest (`docs/experiment-seeds.md`)

Study `hec-profile-20261208`; master `0x399a6169c8c51166` = first 8 bytes of `sha256("hec-profile-20261208/master/v1")`. Child seeds
`sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a big-endian u32 (the same derivation reproduces the predecessor's manifest):

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0x820f7f22 | 2182053666 |
| measured | 2 | 0x7ee2ba30 | 2128788016 |
| measured | 3 | 0xbe6ea2ea | 3194921706 |
| measured (replacement) | 4 | 0xc3436cec | 3275975916 |
| measured (replacement) | 5 | 0x9f0a51f2 | 2668253682 |
| measured (replacement) | 6 | 0xb51df2a0 | 3038638752 |
| pilot | 1 | 0x0e1e5f20 | 236871456 |
| pilot | 2 | 0x81ce1c13 | 2177768467 |
| pilot | 3 | 0x0addd291 | 182309521 |

**No-instance rule.** If every run of a (NB, seed) pair reports `no hyperelliptic Jacobi-sum instance`, that pair has no instance at that NB, and at that NB only it is replaced by the next unused
replacement seed (i = 4, then 5, then 6), pass 1 only. Every rule then applies unchanged to the three seeds in use at that NB. The seeds in use per NB and every dropped pair are listed in the
summary; `--as-frozen` applies the Gate literally to the three manifest seeds as well, and both are reported. A pair that fails for any other reason is not replaced.

Streams: `StdRng` seeded from `--seed` with the engine's fixed per-stream constants, the plan's count of places on `seed ^ 0x91a5c0de`. The instance is shared across arms; **the relation stream of
`fb0` and `fb1` is the same stream by construction** (the fast enumeration makes the generic path's draws on the same stream), which E0 and the unit test check; the streams of different families are independent.

## Execution rules

- One executable for the whole study, rebuilt from the tree of commit `940bd475` with no source change after it, its sha256 recorded in the bench record; runs are **serial** and the container runs
  nothing else while a stage runs (no builds, no other experiment); `host.log` gets a line per cell (CPU model, cores, load). A stage whose cells ran on two different hosts is rerun whole.
- A container restart during a cell sets that cell aside; the runner skips cells already recorded with exit 0 and reruns the unfinished one whole. Set-aside runs stay in the archive and are disclosed.
- Resume checkpoint (`scripts/checkpoint.sh`) and a benchmark record (`tools/benchrec.py`) before the first run of the pilot; raw JSONs archived in the record and the PR.
- The pilot and the measured stage are separate invocations of the same runner.

## Not in scope

The plan's duplicate enumeration itself (kept; only made cheap), a degree ≥ 2 fast path, building the comb tables once per run, a cheaper smoothness test, explicit genus-3 addition formulas, batching of
inversions, a pooled-restart variant, plane quartics (Diem line relations), GHS covers, cover-and-decomposition over F_(q⁶), an Õ(q) analysis (each its own pre-registration); multi-threaded collection;
any curve other than `y² = c(x⁷ + a)`; the measured rho walks; any claim about the exponent of the algorithm.


## Amendment 1 (2026-12-08, editorial, made after the measured stage and before any summary was committed)

The repository's prose lint (`tools/pcc/pcc.py lint-prose`, run by the `pcc-gate` check) flagged four lines of this file that use rule vocabulary without a citation tag. **Replaces:** the file's text at the four places (the end of the
paragraph beginning "Not an accounting change", of Gate item 1, of the sentence beginning "An arm **improves on**", and of the H1 bullet) gains a trailing `[pcc:unverified]`. A `diff` against commit `6434c7cb` shows these four appended
tags and this amendment, and no other difference; no rule, threshold, seed, arm, metric or prediction changes. It could not affect an outcome and is disclosed in the README (Disclosure 14).


## Amendment 2 (2026-12-08, erratum, made after the measured stage and after an independent fact-check; no frozen line edited)

An independent agent re-computed this directory from the raw runs. It found four statements in the text above that are wrong or looser than the code; this appended erratum states the corrections. No rule, threshold, seed, arm, metric, prediction or outcome wording changes, and none of them could affect an outcome. Disclosed in the README (Disclosure 14).

1. **Line 19**, the predecessor's factor-base share of `total` at nb 52 in its comb-on `f14` runs: "18-23 %" should read 18.4-21.3 % of `total` (19.5-22.4 % of `field_ops.index_calculus.mul`). The other quoted numbers on that line are unchanged.
2. **Lines 32-33**, "an enumeration costing `O(p)` field operations": each degree-1 place is found by an Euler test, about 1.5 · log₂ p field products, so the stage costs Θ(p log p) field operations (`N ≈ p³`, so p log p = Θ(N^(1/3) log N)). The statement "a constant factor on this stage, not an exponent change" stands. `[pcc:unverified]`
3. **Line 57**, "reports 26 findings in 17 files, the same count as the predecessor's baseline": the count could not be reproduced and is withdrawn. A re-run of `cargo clippy --release --lib --tests --message-format=json` after the measured stage reports 35 distinct warnings in 15 files from the library targets, none in the four files this change touches, and stops with exit 101 on two errors in `tests/affine_registry_oracle.rs` (a missing `experiments/ic-affine-native-20261115/instances.json`, not touched by this change), so the other test targets were not checked.
4. **Summarizer against this text** (inactive here: 0 of 132 runs failed Gate 1 and 0 pairs failed E0): `profile_summary.py` accepts a missing `walk_threads` (this text: equal to 1), counts a missing `fast_places` as false, logs a `group.n` or `planted_k` mismatch without dropping the cell (this text: FAILED), and gates only the H1 `claim` on E0, not `improves`, `robust`, H2 or H3 (this text: a failed pair contributes nothing to any improvement verdict). Prediction P2 is not defined here as a median of per-seed ratios or a ratio of medians; the summarizer computes the former (0.271; the ratio of medians is 0.304).
