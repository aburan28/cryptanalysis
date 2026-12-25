# Pre-registration: explicit genus-3 addition and doubling formulas (`--explicit-add`) in genus-3 index calculus, paired A/B (nb 40-52)

Frozen 2026-12-09, **before any pilot or measured run of this study**. Code under test: `--explicit-add`
(`suite/src/highgenus/explicit_add.rs`, routed from `HyperellipticCurve::add_divisors` /
`double_divisor` in `suite/src/highgenus/cantor.rs`; trait hooks `set_explicit_add` /
`explicit_fallbacks` in `suite/src/highgenus/ic.rs`; plumbing in `pipeline.rs` `RunParams` and the
CLI in `suite/src/cli/tools/ic/hec.rs`), branch `claude/hec-explicit-add-20261208`. Predecessors whose
template, metrics and wording this follows: the fast-places study `../hec-profile-20261208/` (PR #2435)
and the comb study `../hec-restart-20261207/` (PR #2373). Nothing below may be edited after the first
run of this study; a change needs a dated amendment that says what it replaces and why, made before the
outcome it affects. Everything is `[pcc:unverified]` until a bench record says otherwise, and none of it
is a result: the lever is a hypothesis under test.

Lever 3 of 8 of the parallel genus-3 index-calculus programme (owner "All in parallel", 2026-12-08).

## What is being tested, and why

The genus-3 Jacobian group law (`y² = f(x)`, `deg f = 7`, `h = 0`) is computed, for every addition and
doubling, by **generic Cantor composition and reduction** over `F_p[x]`: an extended-Euclid `xgcd`, a
`mulmod`, a `rem`, and two reduction steps, each a polynomial division and a monic normalisation
(`suite/src/highgenus/cantor.rs::add_divisors`). Measured exactly for the generic weight-3 case at
`p = 1\,000\,003` (the differential test `explicit_op_counts_calibration`, seed `0xca11b`, scratch, not a
study seed): one **Cantor addition** costs **234 F_p multiplications and 11 inversions**, one **Cantor
doubling** **292 multiplications and 14 inversions**. Those inversions are the many field inversions a
chain of polynomial divisions carries (the `xgcd` remainder sequence and the two monic normalisations,
plus the inversions of a monic leading coefficient that `divrem`/`mulmod`/`rem` charge).

The relation path spends most of the end-to-end time: measured on main (predecessor's briefing; 3 seeds,
single thread) the order-14 fold at nb 52 spends 9.54 s of 12.95 s end-to-end (74 %) in relation
collection, almost all of it in these Jacobian additions and doublings (the walk's restart comb plus the
decomposition's per-trial path). So a cheaper group law should move `total`, `S_8`, `S_32` and the
end-to-end seconds, and leave the factor base and the linear algebra alone.

The change: for the generic weight-3 case of `y² = f(x)`, `deg f = 7`, `h = 0`, the explicit formulas of
Pelzl–Wollinger–Guajardo–Paar / Kuroki–Gonda–Matsuo–Chao–Tsujii / Fan–Gong specialise this to a fixed,
branch-free sequence of `F_p` operations: one inversion to invert a residue modulo the cubic `u` (built
from the 3×3 multiplication matrix, so `O(1)` field operations and no polynomial `xgcd`), the composition
and the two reduction steps as explicit coefficient arithmetic, with division by the monic `u`, `U`, and
the normalised quotients done **without** a field inversion, and one inversion per reduction step to
re-normalise. Measured exactly for the same generic pair: one **explicit addition** costs **199
multiplications and 3 inversions**, one **explicit doubling** **242 multiplications and 3 inversions**.
Non-generic configurations (either input of weight below 3, non-coprime `u`'s — equal, opposite, or a
shared root — or a sum that does not reduce to weight 3) return `None` and **fall back to Cantor**; the
run reports how many times (`relations.explicit_fallbacks`).

**Identity.** The explicit path is deterministic, touches no RNG, and returns the same reduced Mumford
divisor as Cantor (the reduced representative is unique). It charges exactly one counted group operation
per call, as Cantor does. So the **places, the random stream, the relation walks, the trial count, the
relations, the matrix and the recovered logarithm are bit-identical** with and without the flag; the
counted group operations are identical; **only the field operations of the group law and the time
change**. That identity is a gate of this study (E0, below) and a differential unit test
(`explicit_add_matches_cantor_over_1e5_pairs_and_special_cases`: ≥10⁵ random pairs over seven primes,
plus the enumerable special cases — identity, opposite, equal/doubling, weight below 3, non-coprime — all
giving the same reduced divisor, the same `group_ops`, and never more inversions than Cantor; and
`explicit_add_leaves_random_stream_and_logarithm_unchanged`: a scalar multiplication identical with the
flag on or off). Both pass.

**Not an accounting change:** field operations that were executed are no longer executed (counted by the
field-operation counters), and time is measured end to end. `[pcc:unverified]` **What it is not:** an
algorithmic improvement of the index calculus. The number of group operations is unchanged; the per-group-
operation cost drops by a constant factor (multiplications `234→199` / `292→242`, inversions `11→3` /
`14→3` for the generic case). The exponent of the algorithm is untouched. Because the group-law cost is
**in** `total`'s multiplication term, in `S_8` and `S_32` through their inversion term, and in the
end-to-end seconds, the lever should move those; the registered wall (factor base + relations + linear
algebra seconds) contains the relation seconds, so it too should move (unlike the fast-places study, whose
lever sat outside the wall). `[pcc:unverified]`

Scope, stated before the data: the measured claim is limited to `y² = c(x⁷ + a)` at the registered sizes
(the `jacobi` family of the predecessor studies); in the code the flag applies to every genus-3
`y² = f(x)` with `h = 0` over a field, for the generic weight-3 case, and is a no-op elsewhere. Parameters
are toy / synthetic public benchmark instances (the registered generator, `N ≈ 2⁴⁰..2⁵⁵`). No asymptotic
claim.

## Prior art and its status

Explicit genus-3 addition and doubling formulae with a single field inversion are published:
Pelzl–Wollinger–Guajardo–Paar (CHES 2003, ePrint 2003/026), Kuroki–Gonda–Matsuo–Chao–Tsujii (SCIS 2002),
Fan–Gong (CACR 2006-38), and the automated generators surveyed by the University of Calgary thesis on
explicit-formula generation; reported odd-characteristic genus-3 counts are about `1I + 70M` for addition
and `1I + 61M + 9S` for doubling. This module reimplements the generic cases as a Cantor specialisation
and **verifies them against Cantor** rather than transcribing a table, so its multiplication count (199 /
242) is higher than a fully hand-optimised flat formula; the inversion count (3, not 1) reflects that the
two reduction-step normalisations are done with separate inversions rather than folded into the composition
inversion by fraction-free bookkeeping. The research-kb MCP server is unreachable from this session
(blocker recorded in the PR); **no novelty claim is made** — the contribution under test is the measured
effect on this engine and the identity of its output. `[pcc:unverified]`

## Disclosure of exploratory work that informed this design (excluded from every cell)

All single thread, never a study seed.

1. Op-count calibration (differential test `explicit_op_counts_calibration`, seed `0xca11b`, `p = 1\,000\,003`,
   generic weight-3): Cantor addition `234M + 11I`, explicit `199M + 3I`; Cantor doubling `292M + 14I`,
   explicit `242M + 3I`. Scratch, read for the mechanism and to bound the lever, not for a study ratio.
2. Literature op counts (above) read for the one-inversion idea and the specialisation to degree 3.
3. The differential tests above pass (≥10⁵ pairs; special cases; scalar-multiplication identity), and
   `cargo clippy --release --lib` reports no warning in any file this change touches (`explicit_add.rs`,
   `cantor.rs`, `ic.rs`, `pipeline.rs`, `cli/tools/ic/hec.rs`; the library's other ~30 pre-existing
   warnings are unchanged).

So the predictions below are **not blind** at the per-group-operation level (the op counts are measured);
they are blind at the run level — no full run has been made with the flag at any size or family.

## Predictions written before the data (reported, none is a decision rule), derived from the op counts

- **P1.** Every pair passes the identity gate E0 (the flag changes only the field-operation blocks, the
  timings, and the `explicit_add` / `explicit_fallbacks` report fields).
- **P2.** `field_ops.index_calculus.inv` with over without, `f14`, at nb 52: in `[0.20, 0.45]` (per-op
  inversions `11→3` / `14→3`, diluted by the small factor-base inversion share after `--fast-places`).
- **P3.** `field_ops.relations.mul` with over without, `f14`, nb 52: in `[0.80, 0.95]` (per-op
  multiplications `234→199` / `292→242`, about `0.83`–`0.85`, plus the relation products that are
  unchanged).
- **P4.** `total` with over without, `f14`, nb 52: in `[0.88, 0.99]` (`total` carries only the
  multiplication term; the inversion saving is not in it).
- **P5.** `S_32` with over without, `f14`, nb 52: in `[0.55, 0.90]` (`S_32` weights inversions ×32, so the
  inversion saving shows there).
- **P6.** end-to-end `seconds_total` with over without, `f14`, nb 52: in `[0.70, 0.95]` (a field inversion
  costs several multiplications, so the wall saving exceeds the multiplication-count saving).
- **P7.** `relations.explicit_fallbacks` / counted relation group operations, `f14`, nb 52: below `0.05`
  (the walk and the decomposition draw generic weight-3 divisors almost always at these field sizes).

## Instances

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed SEED --no-fold
--fb-cap 400000 --force --max-seconds 3600 --json`, `RAYON_NUM_THREADS=1`, NB = 40, 44, 48, 52 (the walk
only at 40 and 44). The instance is generated from `--seed` and `--n-bits` and shared by every arm of a
(NB, seed) cell. Runner: `explicitadd_ab.sh`; summarizer and rules: `explicitadd_summary.py`, both in this
directory. The baseline arm carries `--fast-places` (the current best relation path per the programme
briefing), so this A/B isolates the group-law change on top of it.

## Arms

Three families, each run twice per (NB, seed): `ea0` (the engine's current best relation path:
`--restart-comb 8 --fast-places`) and `ea1` (the same plus `--explicit-add`):

- **f14**: `hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 --fast-places` (the order-14 fold, fixed α, no selection);
- **f2**: `hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 --fast-places` (the ± fold, fixed α);
- **walk** (NB ≤ 44): `hec run --relations walk --restart-comb 8 --fast-places` (the engine's walk baseline);
- **rhop** and **rhopa**: `hec rho --rho-predict-only` and `--rho-predict-only --rho-automorphism`, the
  matched rho cost models, re-measured here so model and arms share the host and the binary. They take no
  flag and are **prediction-only** (their `c_J` calibration uses the Cantor group law, flag off), so the
  distance-to-rho below is against a Cantor-`c_J` rho — the same convention as the predecessors, disclosed
  as accounting note (h).

There is no tunable parameter, so the pilot selects nothing: it is a harness check.

## Pilot (harness check; selects nothing)

Pilot seed `91964091` (pilot i = 1), NB = 40, 48, 52, every arm, per-run timeout 900 s: confirms that the
runner, the gate and `explicitadd_summary.py measured --test-seeds 91964091` work on real output. If the
pilot seed has no instance at some NB, pilot i = 2 (`820884747`), then i = 3 (`2062821381`), is used for
that NB only. Pilot values are never in a verdict.

## Measured cells

Measured seeds i = 1..3: `1643126333`, `1602744998`, `1116207130`. Every (NB, seed) cell runs
`f14_ea0`, `f14_ea1`, `f2_ea0`, `f2_ea1`, `walk_ea0`, `walk_ea1` (NB ≤ 44), `rhop`, `rhopa`, in the order
of `sha256("<study>/order/v1|<master>|nb|seed|arm")`. Replay (pass 2): every cell of measured seed 1
again, same order rule (repeatability and A/A timing control; not an independent replicate). Per-run
timeout 1800 s ("not measured" beyond it, never a negative or a positive result).

## Metrics (as in the predecessors, plus the end-to-end time)

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (includes the factor base,
  the relations and their checks, the comb tables and the group-law multiplications);
- **end-to-end seconds** = the run JSON's `seconds_total`; **wall** (registered) =
  `factor_base.seconds + relations.seconds + linear_algebra.seconds`; **outside** = end-to-end − wall;
- **S_w** = `total + w · field_ops.index_calculus.inv + 200 · relations.total` for decomposition arms (the
  walk: without the relation term), w ∈ {8, 32}; for a model `expected_group_ops × (c_j.add_mul + w ·
  c_j.add_inv)`. A verdict is **robust** only if it also holds, in median, for S_8 and S_32;
- **rho model total** = `rho.prediction.expected_group_ops × field_ops.c_j.add_mul`; **model time** =
  `rho.prediction.predicted_seconds`. An arm's end-to-end seconds are compared with it (the registered
  wall is reported beside);
- **stage metrics, descriptive:** `field_ops.relations.{mul,inv}`, `field_ops.index_calculus.{mul,inv}`,
  `relations.seconds`, `relations.group_ops`, `relations.explicit_fallbacks`, wall, outside seconds.
- Accounting notes carry over, plus: **(g')** the lever acts inside the relation seconds, so unlike the
  fast-places study the registered wall is expected to move; **(h)** the rho models are prediction-only and
  not changed by the lever (their `c_J` uses Cantor), so the ratio change between `ea0` and `ea1` is the
  arm's; **(i)** `total` carries only multiplications, so the inversion saving appears in `S_8`/`S_32` and
  the seconds, not in `total`.

## Gate

1. **Run gate.** A run is reported only if `index_calculus.verified == true` and `matches_planted`,
   `relations.walk_threads == 1`, `relations.restart_comb == 8`, `relations.fast_places == true` (both
   arms carry `--fast-places`), `relations.explicit_add` equals the arm's flag (false for `ea0`, true for
   `ea1`), and the fold fields are right (`f14`: `decomposition.fold_order == 14` with a `fold14` block of
   order 14; `f2`: `fold_order == 2`, no `fold14` block); for `rhop`/`rhopa`: `status == "predicted"` with
   positive `c_j.add_mul` and `expected_group_ops` (and `class_size == 14` for `rhopa`). A run over its
   timeout is **not measured**. `[pcc:unverified]`
2. **Identity gate E0 (per pair `ea0`/`ea1` of one family at one (NB, seed)).** After removing exactly
   these fields, every other field of the two JSONs is equal: any key `seconds`, `seconds_*`,
   `*_seconds`, `index_calculus_in_additions`, `software`, `explicit_add`, `explicit_fallbacks`,
   `fast_places`, every key `predicted` whose value is a string, and the two blocks
   `field_ops.factor_base` and `field_ops.index_calculus`, and `field_ops.relations` and `field_ops.replay`
   and `field_ops.c_j` (the field-operation counts the lever changes). **Kept in the comparison and
   required equal** (stricter): every `group_ops` (`factor_base.group_ops`, `relations.group_ops`,
   `walk_group_ops`, `setup_group_ops`), `relations.total`, the walk counters, the whole `linear_algebra`
   block except its `seconds`, `index_calculus.{recovered,trials}`, `group` and `instance`. A pair that
   fails E0 is **FAILED** with the differing keys named and contributes nothing to any improvement verdict;
   a failing pair anywhere means the lever changed the output and no improvement is worded for that family
   and size.
3. A cell is also FAILED if `group.n` or `instance.planted_k` differ between arms of one (NB, seed).

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size NB iff its `total` **and** its end-to-end seconds are both lower in
the median **and** in at least 2 of 3 seeds. `[pcc:unverified]`

- **H1, lever on vs off, same family** (the headline). `f14_ea1` improves on `f14_ea0`, `f2_ea1` on
  `f2_ea0`, `walk_ea1` on `walk_ea0` (NB ≤ 44), at each NB, with robustness (S_8 and S_32 medians lower
  too). The claim "measured improvement of the engine's end-to-end cost by the explicit group law" is made
  only for the family-size pairs where E0 holds, H1 holds and it is robust. Registered headline sizes: nb
  48 and nb 52 for `f14`. `[pcc:unverified]`
- **H2, against the current index-calculus baseline.** `f14_ea1` vs `walk_ea0` (the walk as the baseline of
  the owner's criterion) at NB ≤ 44, reported beside `f14_ea1` vs `walk_ea1`.
- **H3, distance to rho.** For `f14_ea0`, `f14_ea1`, `f2_ea0`, `f2_ea1` at each NB: `total`/model total,
  `S_8`/model, `S_32`/model, and end-to-end seconds/model time, for `rhop` and `rhopa`, ratios of medians
  with per-seed ratios, and the outcome (both lower / mixed / neither; both lower is robust only if S_8 and
  S_32 agree). Reported, not a gate: the distance remaining. A change in these ratios between `ea0` and
  `ea1` is the lever's.
- **H4, scaling.** OLS slope of log(total) and of log(end-to-end seconds) on log(q) over NB 40-52, seed
  bootstrap 95 % interval (B = 2000, seeded from the master), for the four decomposition arms and the
  models. "Grows more slowly" only if the arm's interval upper end is below the comparator's lower end.
- **H5, where the saving comes from (descriptive).** For each family and NB: `field_ops.relations.{mul,inv}`,
  `field_ops.index_calculus.{mul,inv}`, `relations.seconds`, wall, end-to-end seconds, `total`, S_8, S_32
  with over without (median of per-seed ratios), and `relations.explicit_fallbacks`.

| outcome | wording |
|---|---|
| E0 holds, H1 holds and robust at NB | measured improvement of the end-to-end cost by the explicit group law at NB (output identical; rho gap stated) |
| H1 holds, not robust | holds on the registered total only; not worded as an improvement |
| H1 mixed or neither | named exactly (total only, end-to-end only, neither) |
| E0 fails at (NB, seed, family) | the lever changed the output: reported as a defect, no improvement worded |
| a cell FAILED / not measured | reported as such; no verdict on that cell |

## Seed manifest (`docs/experiment-seeds.md`)

Study `hec-explicitadd-20261208`; master `0x50102f6b9eefe1ed` = first 8 bytes of
`sha256("hec-explicitadd-20261208/master/v1")`. Child seeds
`sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a big-endian u32:

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0x61f01e3d | 1643126333 |
| measured | 2 | 0x5f87f2a6 | 1602744998 |
| measured | 3 | 0x4287f81a | 1116207130 |
| measured (replacement) | 4 | 0xf975a97d | 4185237885 |
| measured (replacement) | 5 | 0x72debe06 | 1927200262 |
| measured (replacement) | 6 | 0xcb884bae | 3414707118 |
| pilot | 1 | 0x057b42bb | 91964091 |
| pilot | 2 | 0x30edb50b | 820884747 |
| pilot | 3 | 0x7af42805 | 2062821381 |

**No-instance rule.** If every run of a (NB, seed) pair reports `no hyperelliptic Jacobi-sum instance`,
that pair has no instance at that NB, and at that NB only it is replaced by the next unused replacement
seed (i = 4, then 5, then 6), pass 1 only. The seeds in use per NB and every dropped pair are listed in
the summary; `--as-frozen` applies the Gate literally to the three manifest seeds and both are reported. A
pair that fails for any other reason is not replaced.

Streams: `StdRng` seeded from `--seed` with the engine's fixed per-stream constants, the plan's count of
places on `seed ^ 0x91a5c0de`. The instance is shared across arms; the group law does not touch the RNG,
so **the relation stream of `ea0` and `ea1` is the same stream by construction**, which E0 and the unit
tests check; the streams of different families are independent.

## Execution rules

- One executable for the whole study, rebuilt from the branch tree with no source change after it, its
  sha256 recorded in the bench record; runs are **serial** and the container runs nothing else while a
  stage runs; `host.log` gets a line per cell (CPU model, cores, load). A stage whose cells ran on two
  different hosts is rerun whole.
- A container restart during a cell sets that cell aside; the runner skips cells already recorded with exit
  0 and reruns the unfinished one whole. Set-aside runs stay in the archive and are disclosed.
- Resume checkpoint (`scripts/checkpoint.sh`) and a benchmark record (`tools/benchrec.py`) before the first
  run of the pilot; raw JSONs archived in the record and the PR.
- The pilot and the measured stage are separate invocations of the same runner.

## Not in scope

A hand-optimised flat formula reaching the literature's `~1I + 70M` (this study measures the
Cantor-specialised reimplementation as built), a single-inversion variant via fraction-free reduction,
degree ≥ 2 or extension-field group laws, characteristic 2 (`h ≠ 0`), the other levers of the programme
(building the comb tables once per run, a cheaper smoothness test, batched inversions across group
operations, plane-quartic Diem line relations, GHS covers, cover-and-decomposition over `F_{q⁶}`, an Õ(q)
analysis), multi-threaded collection, any curve other than `y² = c(x⁷ + a)`, the measured rho walks, and
any claim about the exponent of the algorithm.
