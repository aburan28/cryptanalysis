# Pre-registration: order-14 automorphism fold of genus-3 point decomposition on y² = x⁷ + a, fresh-seed A/B (nb 40-52)

Frozen 2026-12-07, **before any pilot or measured run of this study**. Code under test: `--decomp-fold14` and
`--rho-automorphism` (`suite/src/highgenus/orbit.rs`, `ic.rs`, `pipeline.rs`, `suite/src/cli/tools/ic/hec.rs`; PR #2356 and its
follow-up #2357). Predecessor: the merged order-2 fold study `../hec-decomp-fold-20261207/` (PRs #2352, #2355), whose template this
follows. Nothing below may be edited after the first run of this study; a change needs a dated amendment that says what it replaces and
why, made before the outcome it affects. Everything is `[pcc:unverified]` until a bench record says otherwise, and none of it is a result:
the order-14 fold is a hypothesis under test.

## What is being tested, and why

On the family `y² = c(x⁷ + a)` (genus 3, `--source jacobi`, `JacobiSumCurve::PowerSum{m:2,n:7,a}`) the map
`σ = ι∘ρ, (x, y) → (ζ₇x, −y)` has order 14 (`σ⁷ = ι`, the hyperelliptic involution). Every instance of the registered generator has
`q ≡ 1 (mod 14)` and a prime Jacobian order `N ≡ 1 (mod 14)`, so σ acts on the cyclic group ⟨D₁⟩ as multiplication by a primitive 14th root
of unity `μ` mod N, and `class(σᵏP) = μᵏ·class(P)`. The fold keeps **one column and one large-prime column per σ-orbit of degree-1
places** (14 places per orbit, none with a stabiliser: a place fixed by σᵏ, 0 < k < 14, would have (μᵏ − 1)·class = 0, so class 0, that is P ~ ∞,
which is impossible in genus ≥ 1; the code drops such places and the unit test checks that none occurs). Relations are `Σ cᵢ·[orbit i] = αD₁ + βD₂` with coefficients `cᵢ·μᵏ mod N`, rows normalised to a
first coefficient 1. Prediction from the algebra, not a result: about 14× fewer columns and relations than the unfolded base, 7× fewer than
the merged ± fold (order 2), and, for a linear algebra whose cost is quadratic in the number of columns, about 49× less than the ± fold's.

The matched Pollard rho gains from the same automorphism: classes of size 14 instead of 2 divide the group operations by a further
√7, and each step costs 7 more applications of ρ (a scaling of the x-coordinates of a Mumford divisor). Both models are therefore reported,
and the **automorphism-matched model (`rhopa`) is the comparator for the headline claim**; the negation-map model (`rhop`, the
comparator of the predecessor) is reported beside it.

Scope, stated before the data: the order-14 automorphism group exists only for `y² = c(x⁷ + a)`. Nothing here is a claim about generic
genus-3 hyperelliptic curves, plane quartics, or any curve without this automorphism group. Parameters are toy / synthetic public
benchmark instances (the registered generator, N ≈ 2⁴⁰..2⁵⁵).

## Prior art and its status

Orbit-reduced factor bases under automorphisms for Weil-descent / Diem-type decomposition are in the literature (Faugère-Gaudry-Huot-Renault
2014 on automorphisms in decomposition; Tsakou-Ionica 2021 on symmetries in factor bases), seen here **only as search snippets and not
read**; the research-kb MCP server is unreachable from this session (blocker recorded in the PR). No novelty claim is made for the idea;
the contribution under test is this implementation's measured cost against the stated baselines. `[pcc:unverified]`.

## Disclosure of exploratory runs that informed this design (excluded from every cell)

One non-study seed, `--seed 1`, never reused, `RAYON_NUM_THREADS=1`, instance flags as below, binary
`target/release/ca-ic` sha256 `f03976c2b0b1df72d6ac5b515e52b2e885332487641934c9845f41b32a38f6c5`, built at commit `c71c56c0` with a cargo-updated
`suite/Cargo.lock` (`sha2` 0.11.1 → 0.11.3, not committed). Every run verified (`index_calculus.verified` or `rho.verified`, group `n` and
planted `k` equal across arms of one size).

| nb | arm | total | wall (s) | note |
|---|---|---|---|---|
| 40 | arm2f14 α0.75 L2 | 6.72e7 | 0.73 | orbit base 105 places (the ± fold at α0.75: 733, ratio 6.98) |
| 40 | arm2f α0.75 L2 | 3.58e8 | 5.21 | |
| 40 | rhop / rhopa (model) | 4.48e8 / 1.69e8 | 5.46 / 4.19 | |
| 40 | rho / rhoa (measured walk) | 1.35e9 / 1.82e8 | 16.97 / 3.16 | 5.74e6 / 6.59e5 group operations; model 1.92e6 / 7.24e5 |
| 44 | arm2f14 α0.75 L2 | 1.83e8 | 1.87 | rhop / rhopa model 1.70e9 / 6.42e8 total, 32.4 / 17.2 s |
| 48 | arm2f14 α0.75 L2 | 5.65e8 | 6.27 | rhop / rhopa model 6.96e9 / 2.63e9 total, 82.4 / 53.7 s |
| 52 | arm2f14 α0.75 L2 | 1.71e9 | 20.76 | rhop / rhopa model 2.80e10 / 1.06e10 total, 333.7 / 296.7 s |

So the predictions below are **not blind**. Not run on seed 1: the walk, the unfolded arm, any other alpha, nb 42, 46, 50. The pilot
seeds, the measured seeds and every other size are untouched. Also run before this file: the Rust unit and integration tests of the fold
(`orbit::tests` ×3 and `decomposition_orbit_fold_divides_the_columns_by_14_and_recovers_the_log`), which check that σ is a group
automorphism acting as μ, that orbit relations hold in the group, that the system is 14× smaller than the unfolded one and recovers the
planted logarithm.

## Predictions written before the data (reported, none is a decision rule)

- **P1.** Columns (`decomposition.factor_base_reduced`) of the ± fold over the order-14 fold at α 0.75 lie in [6.0, 8.0] at every size.
- **P2.** Total counted products of `arm2f14_a0.75` over `arm2f_a0.75` lie in [0.08, 0.30] at every size.
- **P3.** The headline `arm2f14` total over the `rhopa` model total is at most 0.5 at nb 48 and at nb 52.
- **P4.** Linear algebra is at most 15% of the headline `arm2f14` total at every size (the ± fold's was 68% at nb 48).
- **P5.** The point estimate of the headline `arm2f14` total's log-log slope against log q is below the `rhopa` model's.

## Instances

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed SEED --no-fold --fb-cap 400000 --force
--max-seconds 3600 --json`, `RAYON_NUM_THREADS=1` (**linear algebra included**), NB = 40, 42, 44, 46, 48, 50, 52. The instance is generated
from `--seed` and `--n-bits` and is shared by every arm of a (NB, seed) cell (the group's own bit length can exceed NB by a few bits; every
rule compares arms on the same instance). Runner: `decomp_fold14_ab.sh` in this directory; summarizer and rules: `decomp_fold14_summary.py`.

## Arms

- **walk**: `hec run --relations walk`, the engine's baseline. **Not run above nb 48** (single-thread budget: 1261 s at nb 48 on the
  predecessor's single-thread control).
- **arm2f_a<A>_L2**: `hec run --relations decomposition --decomp-fold --decomp-fb-alpha A --large-primes 2`, the merged ± fold (order 2).
- **arm2f14_a<A>_L2**: the same with `--decomp-fold14` (order 14).
- **rhop**: `hec rho --rho-predict-only`, the cost model with the negation map (√(πN/2)/√2 group operations).
- **rhopa**: `hec rho --rho-predict-only --rho-automorphism` (a further /√7; 7 ρ-applications per step in the model wall).
- **rho** (secondary, nb ≤ 48) and **rhoa** (secondary, nb ≤ 52): the measured single-thread walks with the same flags and without
  `--rho-predict-only`. A walk is a heavy-tailed random variable and three seeds give a wide interval; these arms are never used for a
  headline.

The unfolded arm is not in this study (the predecessor measured it).

## Pilot (chooses the α of the two headline families; the measured seeds never do)

Pilot seed `502902440` (pilot i = 1), per-run timeout 900 s. For each NB: `arm2f` with α ∈ {0.65, 0.70, 0.75, 0.80, 0.85} and `arm2f14` with
α ∈ {0.65, …, 0.90}, L = 2 (a configuration that times out or fails is dropped at that NB). The headline configuration of each family at each NB is the
**argmin of wall** (ties by total) over the verified runs that ran. **Edge rule, fixed in advance:** if the argmin of a family is the smallest or largest α
of its original grid at some NB, the grid of that family is extended by one step (0.05) in that direction at that NB and that one new point is run, once; the
argmin over all points that ran is then the headline. If the pilot seed has no instance at some NB, pilot i = 2 (`1174646961`), then i = 3
(`530361176`), is used for that NB only. `decomp_fold14_summary.py pilot` writes the extension runs and the measured plans.

## Measured cells

Measured seeds i = 1..3: `3698599408`, `386856133`, `1747962035`. **Stage A** (every size, three seeds, then the replay): the two headline
arms, `arm2f_a0.75_L2` and `arm2f14_a0.75_L2` (fixed α, no selection), `rhop`, `rhopa`, `rhoa`. **Stage B** (after stage A has finished, three seeds):
`walk` (nb ≤ 48) and `rho` (nb ≤ 48). Arm order inside a (NB, seed) cell is the order of `sha256("<study>/order/v1|<master>|nb|seed|arm")`.
Replay: every cell of measured seed 1 is run a second time (pass 2, replay and A/A timing control; not an independent replicate), skipping the walk
and the measured rho arms at nb ≥ 46. Per-run timeout 1800 s ("not measured" beyond it, never a negative or a positive result).

## Metrics

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (the predecessor's definition; this field includes the factor base,
  the plan's count of places, the relations and their checks);
- **wall** = `factor_base.seconds + relations.seconds + linear_algebra.seconds` (single thread);
- **rho model total** = `rho.prediction.expected_group_ops × field_ops.c_j.add_mul` of the `rhop` / `rhopa` run; **rho model wall** = the run's
  `rho.prediction.predicted_seconds` (per-operation time measured from 64 additions, about ±25% run to run; the medians over three seeds and the
  replay spread are reported);
- **secondary, never a verdict:** the measured `rho` / `rhoa` `rho.field_ops.mul` and `rho.seconds`;
- **Accounting disclosures, fixed before the data.** (a) The registered total does not convert inversions to products. (b) The order-14 relation
  collection does integer work mod N that no counter sees (one inverse mod N and about `#coefficients + 2` modular products per relation; the
  walk-step bookkeeping of every arm is likewise uncounted). (c) The `rhopa` model total counts group operations only and omits the 7 ρ applications
  per step (about 6 field products per divisor coefficient), which favours the model. (d) The registered `factor_base` counters include the plan's place
  count for every arm.
- **Sensitivity S_w, reported beside every F3/F4 verdict:** `S_w = total + w·field_ops.index_calculus.inv + 200·relations.total` for decomposition
  arms (the walk: without the relation term) and `expected_group_ops × (c_j.add_mul + w·c_j.add_inv)` for a model, with w ∈ {8, 32}. A
  "both lower" verdict is called **robust** only if it also holds, in median, for S_8 and S_32; otherwise it is reported as "holds on the registered
  total only". Accounting changes are not improvements: only a robust verdict is worded as an improvement over a rho model.

## Gate

A cell is reported only if every run in it has `index_calculus.verified == true` (`rho.verified` for `rho`, `rhoa`; for `rhop` and `rhopa`, which
verify nothing, `status == "predicted"` with a positive `c_j.add_mul` and `expected_group_ops`), `decomposition.fold_order == 14` with a `fold14`
block of order 14 for every `arm2f14` run and `fold_order == 2` without a `fold14` block for every `arm2f` run, `rho.prediction.class_size == 14`
for `rhopa` and `rho.automorphism.class_size == 14` for `rhoa`. Otherwise the cell is **FAILED** with the number of failed seeds and contributes
no timing to any comparison, table, fit or chart. A cell is also FAILED if `group.n` or `instance.planted_k` differ between arms of one
(NB, seed), or `relations.walk_threads != 1`. A run over its timeout is **not measured**.

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size NB iff its total **and** its wall are both lower in the median **and** in at least 2 of 3 seeds.
Against a rho model the outcome is stated exactly: **both lower** (median total and median wall below the model's), **mixed** (named: total only or
wall only) or **neither**.

- **F1, fold-14 vs fold-2.** Headline `arm2f14` improves on headline `arm2f`, at each NB.
- **F2, fold-14 vs the walk baseline.** Headline `arm2f14` improves on the walk, at each NB ≤ 48.
- **F3, vs the negation-map model.** Headline `arm2f14` against `rhop`, at each NB (reported; the predecessor's comparator).
- **F4, vs the automorphism-matched model (the headline claim).** Headline `arm2f14` against `rhopa`, at each NB, with robustness. The claim
  "measured improvement over matched rho" is made only for the sizes where F4 is "both lower" **and robust**, and is worded with those sizes.
  Nb 48 (the size of the predecessor's E3) and nb 52 (the largest size) are the two registered headline sizes; every other size is reported
  with the same wording.
- **F3m / F4m, secondary:** the same comparison of the headline arm's total with the measured walks' `field_ops.mul` and wall with `rho.seconds`,
  per size, with the per-seed ratios of the walk's group operations to the model's. Described, never a verdict.
- **F5, scaling.** OLS slope of log(total) and of log(wall) on log(q) over NB 40-52 (realized q, seed bootstrap 95% interval, B = 2000, seeded
  from the master) for the headline `arm2f14`, headline `arm2f`, fixed `arm2f14_a0.75`, fixed `arm2f_a0.75`, the walk, `rhop` and `rhopa`.
  "Grows more slowly than a rho model" is stated only if the upper end of the arm's interval is below the lower end of the model's.
- **F6, gap to rho.** For every arm and size, total / model total and wall / model wall for both models: ratios of medians, per-seed ratios beside.
- **C, confirmatory test of a post hoc observation of the predecessor.** Fixed `arm2f_a0.75_L2` (the ± fold) against `rhop` at nb 40-48 (the
  predecessor saw it below the model in total and in wall at all five sizes, with multi-threaded linear algebra; selected after the data). Stated
  with the F3 wording at each size; nb 50 and 52 reported.

| outcome | wording |
|---|---|
| F1 holds at NB | measured improvement of the order-14 fold over the ± fold at NB |
| F2 holds at NB | measured improvement over the walk baseline at NB (rho gap stated) |
| F4 both lower and robust | measured improvement over the automorphism-matched rho model at the sizes named |
| F4 both lower, not robust | holds on the registered total only; not worded as an improvement |
| F4 mixed or neither | named exactly; no "just beyond reach", "constant-limited" or "would win at larger q" in the verdict |
| a cell FAILED / not measured | reported as such; no verdict on that cell |

## Seed manifest (`docs/experiment-seeds.md`)

Study `hec-decomp-fold14-20261207`; master `0x405b7aa8ba647aa3` = first 8 bytes of `sha256("hec-decomp-fold14-20261207/master/v1")`. Child
seeds `sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a big-endian u32:

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0xdc7425f0 | 3698599408 |
| measured | 2 | 0x170ef4c5 | 386856133 |
| measured | 3 | 0x682fc8b3 | 1747962035 |
| measured (replacement) | 4 | 0xd8bd5e31 | 3636289073 |
| measured (replacement) | 5 | 0xdf7a4e6b | 3749334635 |
| measured (replacement) | 6 | 0x0d4b3877 | 223033463 |
| pilot | 1 | 0x1df9aea8 | 502902440 |
| pilot | 2 | 0x4603b0b1 | 1174646961 |
| pilot | 3 | 0x1f9cab58 | 530361176 |

**No-instance rule, fixed now (the predecessor needed an amendment for it).** If every run of a (NB, seed) pair reports `no hyperelliptic Jacobi-sum
instance`, that pair has no instance at that NB, and at that NB only it is replaced by the next unused replacement seed (i = 4, then 5, then 6),
pass 1 only. Every rule then applies unchanged to the three seeds in use at that NB. The seeds in use per NB and every dropped pair are listed in the
summary; `--as-frozen` applies the Gate literally to the three manifest seeds as well, and both are reported. A pair that fails for any other reason is
not replaced.

Engine streams: `StdRng` seeded from `--seed` with the engine's fixed per-stream constants (as in the predecessor). The instance is shared across
arms; relation streams are independent between arms.

## Execution rules

- One executable for the whole study, its sha256 recorded in the bench record; runs are **serial** and the container runs nothing else while a
  stage runs (no builds, no other experiment); `host.log` gets a line per cell (CPU model, cores, load). A stage whose cells ran on two different
  hosts is rerun whole.
- A container restart during a cell sets that cell aside; the runner skips cells already recorded with exit 0 and reruns the unfinished one whole.
  Set-aside runs stay in the archive and are disclosed.
- The pilot, stage A and stage B are separate invocations of the same runner into the same measured directory (stage A and B) or the pilot directory.
- The runner was extended with the measured rho arms, restart safety and `host.log` before this file was committed; no run of any arm of this
  study preceded the edit.

## Not in scope

Plane quartics (Diem line relations), GHS covers, cover-and-decomposition over F_(q⁶), an Õ(q) analysis (each its own pre-registration); the
unfolded arm; folding the walk baseline; multi-threaded collection; any curve other than `y² = c(x⁷ + a)`; the factor-base-construction cost
(the plan's place count is charged as before and reported separately, not optimised here).
