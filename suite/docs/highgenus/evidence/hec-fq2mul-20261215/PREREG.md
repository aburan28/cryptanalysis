# Pre-registration: specialised `k = 2` product for odd extension base fields (`--fast-fq-mul`), genus-3 index calculus over F_(p²), paired A/B

Frozen 2026-12-15, **before any pilot or measured run of this study**. Code under test: `--fast-fq-mul`
(`OddExt::mul_k2`, the guard in `OddExt::mul`, and `set_fast_small_k`/`fast_small_k` in
`suite/src/highgenus/fpext.rs`; plumbing in `pipeline.rs` and `suite/src/cli/tools/ic/hec.rs`), commit
`a0cab890aa9c1550fbf8a0b4801a664165acb3e6` of branch `claude/hec-fq2-mul-20261215` (tracking draft PR #2941).
Binary `suite/target/release/ca-ic`, sha256 `2f34e1d88d9966da34fa97689ff0133e47b0f39c1a3ca2b21b93138bf36a14fe`.
Predecessor: the merged fast-places study `../hec-fq2-20261208/` (PR #2544), whose template and metric
vocabulary this follows and whose `--fast-places` is **on in every arm here** (it is the merged baseline).
Nothing below may be edited after the first run of this study; a change needs a dated amendment that says what
it replaces and why, made before the outcome it affects. Everything is `[pcc:unverified]` until a bench record
says otherwise, and none of it is a result: the lever is a hypothesis under test. Study `hec-fq2mul-20261215`.

## What is being tested, and why

The predecessor moved the F_(p²) bottleneck off the factor base: with `--fast-places` the degree-1 enumeration's
inversions go to zero and its products to ≈0.27×, leaving the **relation stage** dominant (at p = 101 it held
73.4 M of the 81.1 M counted index-calculus products, each one an F_(p²) multiplication). `Fp::mul` for an odd
extension field dispatches to `OddExt::mul`, and that path zero-initialises scratch sized for `MAX_K = 128` on
**every** product — `taps()` builds `[(usize, u64); 128]` (2 KB) and re-derives the fixed modulus taps, the lazy
path builds `[0u64; 256]` (2 KB), and `OddExt::mul` three `[0u64; 128]` arrays — all to carry two coefficients.

The change: a specialised `k = 2` product. With `a = a0 + a1 t`, `b = b0 + b1 t` and the reduction rule
`t² = r0 + r1 t`, the product is `(a0 b0 + r0 a1 b1) + (a0 b1 + a1 b0 + r1 a1 b1) t`, with the coefficient sums
accumulated raw and reduced once each — **the same schoolbook product and the same reduction rule the generic
lazy path already computes**, without the `MAX_K` scratch and without re-deriving the taps. It is guarded on
`k = 2` and odd `p < 2^31`, which keeps every accumulator at most `3 (p − 1)² < 2^64` and keeps `red` on its
Barrett path; characteristic 2 and 3 and `k ≠ 2` keep the generic path. The flag is off by default.

**Hypothesis correction, recorded before any run.** The `docs/ACTIVE.md` line that opened this task named
"Karatsuba and/or lazy reduction". The scratch feasibility step falsified both specifics: lazy reduction is
**already** implemented (`mul_slices` takes its lazy path whenever `(p − 1)² · 2k < 2^63`, which holds for every
size here), and Karatsuba buys ≈3 % (18.2 vs 18.8 ns), inside the noise of the specialisation. The lever under
test is therefore the small-`k` specialisation, not Karatsuba. `[pcc:unverified]`

**What this means for the measurement, stated before any data.** The fast path returns the *same field element*
as the generic one. It therefore changes **no counted quantity**: the same number of F_q products and inversions,
the same places, relations, matrix, trial count and recovered logarithm. Two consequences, both binding below:
(i) the identity gate is **total output identity including every counter** — strictly stronger than the
predecessor's, which permitted `field_ops.factor_base` and `field_ops.index_calculus` to differ; here only
timings and the flag's own field may differ; (ii) the only metric that can move is **time**, so `total`, `S_8`
and `S_32` are identity checks here, never improvement metrics, and the verdict rests on wall time against an
A/A control. **This is not an accounting change:** work that was executed (kilobytes of scratch zeroed and taps
re-derived per product) is no longer executed; it was never counted by the operation counters, which is exactly
why only the clock can see it. **What it is not:** an algorithmic improvement of the index calculus. The number
of F_q operations is unchanged, so this is a constant factor on the cost of one field multiplication and no
change to any exponent. `[pcc:unverified]`

Scope, stated before the data: `random`-source genus-3 `y² = f(x)` over F_(p²) at the registered sizes; in the
code the fast path applies to every odd `F_{p²}` with `p < 2^31` reached through `Fp::mul`. Toy / synthetic
public parameters. No asymptotic claim; no novelty claim (the method is an ordinary specialisation of a
schoolbook product; research-kb reachability is recorded in the README).

## Disclosure of exploratory work that informed this design (excluded from every cell)

All single thread (`RAYON_NUM_THREADS=1`), never a study seed.

1. Scratch microbench (cargo test `suite/tests/scratch_fq2mul_feas.rs`, removed), 8 M products each, serial
   dependency chain: current `OddExt::mul` 93.30 / 92.05 / 92.03 ns at p = 101 / 163 / 197; a specialised k = 2
   schoolbook 18.78 / 18.80 / 18.82 ns (0.201 / 0.204 / 0.205×); a Karatsuba variant 18.21 / 18.26 / 18.21 ns
   (0.195 / 0.198 / 0.198×). Both prototypes agreed with `OddExt::mul` on 20 000 random pairs per p.
2. Arithmetic on the predecessor's committed counters (not a run): at p = 101, 81.1 M counted products × 92 ns
   ≈ 7.5 s of a 14.56 s `seconds_total`, so the bound on the end-to-end saving was ≈0.59×.
3. Scratch A/B pair, seed `777`, p = 101, `--fast-places` in both arms, flag off then on: every counter equal
   (counted total 116 280 022 both; `ic.mul`, `ic.inv`, `relations.total` equal), both verified, recovered
   logarithm equal; `seconds_total` 13.707 → 5.228 (0.381×), `relations.seconds` 13.264 → 4.960 (0.374×).
   Scratch, not evidence. `[pcc:unverified]`
4. Unit test `fast_small_k_product_matches_the_generic_product` passes; `cargo clippy --release --lib --tests`
   clean in the four touched files.

So the predictions below are **not blind** at p = 101 for `d2`; they are blind at p = 163 and 197 and for the
walk. Not run anywhere: any other seed, size or source.

## Predictions written before the data (reported, none is a decision rule)

- **P1.** Every pair passes the identity gate E0′ (total output identity including every counter). `[pcc:unverified]`
- **P2.** `seconds_total` with over without, `d2`, p = 101: in [0.33, 0.45].
- **P3.** `seconds_total` with over without, `d2`, at p = 163 and p = 197: each in [0.30, 0.55].
- **P4.** `relations.seconds` with over without, `d2`, every size: in [0.30, 0.50].
- **P5.** The registered wall with over without, `d2`, every size: in [0.30, 0.55] (unlike the predecessor's
  lever, this one acts *inside* the wall, because the relation stage is inside it).
- **P6.** Micro-benchmark per-product ratio (registered component M below), k = 2, every p: in [0.15, 0.30].
- **P7.** `walk` behaves like `d2` in direction at p ≤ 163, ratio in [0.30, 0.60].

## Instances

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source random --field P^2 --seed SEED --no-fold --fb-cap 400000
--force --max-seconds 3600 --json`, `RAYON_NUM_THREADS=1`. Sizes P ∈ {101, 163, 197} (orders ≈ q³ = p⁶ ≈ 2⁴⁰·⁰,
2⁴⁴·², 2⁴⁵·⁷; the walk arm only at P ≤ 163). The curve, its order #Jac(F_(p²)) by BSGS point-counting, the large
prime subgroup N and the planted target are generated from `--seed` and `--field` in the prepare stage and shared
by both arms of a cell. Runner `mul_ab.sh`; summarizer and rules `mul_summary.py`, both in this directory.

## Arms

Each family runs twice per (P, seed). **`--fast-places` is on in every arm** (the merged baseline); `m0` is that
baseline and `m1` adds `--fast-fq-mul`:

- **d2**: `hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2
  --restart-comb 8 --fast-places [--fast-fq-mul]` (the ± fold, the only fold that applies to a generic genus-3
  curve over F_(p²));
- **walk** (P ≤ 163): `hec run --relations walk --restart-comb 8 --fast-places [--fast-fq-mul]`;
- **rhop**: `hec rho --rho-predict-only --fast-places`, the matched negation-map rho cost model, re-measured
  here so model and arms share host and binary. It takes no `--fast-fq-mul`.

**M, registered micro-benchmark component.** `mul_bench.rs` (an `#[ignore]`d test in the suite, run explicitly)
times `Fp::mul` over F_(p²) for p ∈ {101, 163, 197}, 8 M products on a serial dependency chain, flag off then on,
in one process, and asserts the two chains end on the same element. Reported as ns/product and a ratio. It is a
deterministic companion to the wall-time A/B, not a substitute for it.

There is no tunable parameter, so no pilot selection: the pilot is a harness check.

## Pilot (harness check; selects nothing)

Pilot seed `1463638704` (pilot i = 1), P = 101 and 163, every arm, per-run timeout 900 s: confirms the runner,
the gate and `mul_summary.py measured --test-seeds 1463638704` work on real output. If that seed has no usable
instance at some P (no curve, or N below 24 bits so rho is degenerate), pilot i = 2 (`3624255955`), then i = 3
(`785624351`), is used for that P only. Pilot values are never in a verdict.

## Measured cells

Measured seeds i = 1..3: `1176289754`, `2168167822`, `3652630401`. Every (P, seed) cell runs `d2_m0`, `d2_m1`,
`walk_m0`, `walk_m1` (P ≤ 163), `rhop`, in the order of
`sha256("<study>/order/v1|<master>|P|seed|arm")`. **Replay (pass 2): every cell of every measured seed is run a
second time** — more than the predecessor's single replayed seed, because wall time is the only metric here, so
the A/A control carries the verdict's uncertainty. Per-run timeout 1800 s ("not measured" beyond it, never a
negative or a positive result).

## Metrics

- **Primary: end-to-end seconds** = the run JSON's `seconds_total`. **`relations.seconds`** and the **registered
  wall** = `factor_base.seconds + relations.seconds + linear_algebra.seconds`; **outside** = end-to-end − wall.
- **Identity checks, not improvement metrics (identical by construction):** `total` =
  `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul`; `S_w` = `total + w · field_ops.index_calculus.inv
  + 200 · relations.total` for decomposition arms, w ∈ {8, 32}; `relations.total`; `index_calculus.{recovered,trials}`.
  Any difference in these is a **defect**, reported as one (gate E0′). `[pcc:unverified]`
- **rho model total** = `rho.prediction.expected_group_ops × field_ops.c_j.add_mul`; **model time** =
  `rho.prediction.predicted_seconds`. Reported as distance remaining, per seed (the predecessor showed this ratio
  is dominated by the seed-to-seed variation of N; a median across seeds is not representative).
- **A/A control** = pass-1 vs pass-2 `seconds_total` per (P, seed, arm), both arms, all three seeds. The lever's
  ratio is read against this band.

## Gate

1. **Run gate.** A run is reported only if `index_calculus.verified == true` and `matches_planted`,
   `shape.ext_degree == 2`, `relations.fast_places == true` (both arms), and `relations.fast_fq_mul` equals the
   arm's flag (false for `m0`, true for `m1`); `d2` additionally `decomposition.fold_order == 2`. For `rhop`:
   `status == "predicted"` with positive `c_j.add_mul` and `expected_group_ops`. A run over its timeout is
   **not measured**. `[pcc:unverified]`
2. **Identity gate E0′ (per pair `m0`/`m1` of one family at one (P, seed)) — stricter than the predecessor's.**
   After removing exactly these fields, every other field of the two JSONs must be equal: any key `seconds`,
   `seconds_*`, `*_seconds`, `software`, `fast_fq_mul`, every key `predicted` whose value is a string, and
   string values that differ only in an embedded decimal-second token (`\d+\.\d+\s*s`, the predecessor's
   Amendment 1, which arose from `shape.curve` carrying an order-computation timing). **Everything else stays in
   the comparison**, `field_ops.factor_base` and `field_ops.index_calculus` included — this lever must not move
   them. A pair that fails E0′ is **FAILED**, with the differing keys named, and contributes nothing to any
   verdict; a failing pair anywhere means the fast product is not the generic product and the change is reported
   as a defect, not an improvement.
3. A cell is also FAILED if `group.n` or `instance.planted_k` differ between arms of one (P, seed).

## Decision rules (per size)

An arm **improves on** another at size P iff its median `seconds_total` over the three measured seeds is lower
**and** it is lower in at least 2 of 3 seeds **and** the improvement is outside the A/A band (defined as: the
median ratio is below the minimum pass-1/pass-2 ratio observed for that family and size, i.e. the lever's effect
exceeds the largest same-configuration timing swing measured here). `[pcc:unverified]`

- **H1, lever on vs off, same family** (the headline). `d2_m1` improves on `d2_m0`, and `walk_m1` on `walk_m0`
  (P ≤ 163), at each P, with E0′ holding in every pair. `relations.seconds` and the registered wall are reported
  beside and are expected to move with it (this lever acts inside the wall). The claim "measured improvement of
  the F_(p²) engine's end-to-end cost by the lever" is made only for the family-size pairs where E0′ holds, H1
  holds, and the effect clears the A/A band. `[pcc:unverified]`
- **H2, where the saving is.** For each family and P: `relations.seconds`, `factor_base.seconds`,
  `linear_algebra.seconds`, wall, outside and end-to-end with over without (median of per-seed ratios). The
  expectation on record is that the saving sits almost entirely in `relations.seconds`.
- **H3, distance to rho.** For `d2_m0` and `d2_m1` at each P: `total`/model total and end-to-end seconds/model
  time against `rhop`, **per seed with its N_bits**, never as a cross-seed median. `total`/model is identical
  between the arms by construction (E0′), so only the seconds ratio moves. Reported, not a gate.
- **H4, scaling.** OLS slope of log(end-to-end seconds) on log(q) over the three sizes for `d2_m0` and `d2_m1`,
  seed bootstrap 95 % interval (B = 2000, seeded from the master). A constant-factor lever should lower the
  intercept and leave the slope inside the comparator's interval; that is the prediction and it is reported,
  not a gate.
- **M, micro-benchmark.** ns/product and ratio per p, with the same-element assertion. Reported beside H1.

| outcome | wording |
|---|---|
| E0′ holds, H1 holds and clears the A/A band at P | measured improvement of the end-to-end cost by the lever at P (output identical, every counter identical; rho gap stated) |
| H1 holds but inside the A/A band | reported as not separated from timing noise; not worded as an improvement |
| H1 mixed or neither | named exactly |
| E0′ fails at (P, seed, family) | the fast product is not the generic product: reported as a defect, no improvement worded |
| a cell FAILED / not measured | reported as such; no verdict on that cell |

## Seed manifest (`docs/experiment-seeds.md`)

Study `hec-fq2mul-20261215`; master `0x6a2b345e2e492aa8` = first 8 bytes of
`sha256("hec-fq2mul-20261215/master/v1")`. Child seeds
`sha256("<study>/seed/v1|0x6a2b345e2e492aa8|<role>|<i>")[:4]` as a big-endian u32:

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0x461cc1da | 1176289754 |
| measured | 2 | 0x813b9d8e | 2168167822 |
| measured | 3 | 0xd9b6b781 | 3652630401 |
| measured (replacement) | 4 | 0x5ab089a4 | 1521519012 |
| measured (replacement) | 5 | 0x2fd15609 | 802248201 |
| measured (replacement) | 6 | 0x0ec82754 | 247998292 |
| pilot | 1 | 0x573d5ab0 | 1463638704 |
| pilot | 2 | 0xd805c1d3 | 3624255955 |
| pilot | 3 | 0x2ed3ad1f | 785624351 |

**No/degenerate-instance rule.** If every run of a (P, seed) pair reports no curve, or the planted subgroup N is
below 24 bits (rho degenerate), that pair is replaced at that P only by the next unused replacement seed
(i = 4, then 5, then 6), pass 1 only. The seeds in use per P and every dropped pair are listed in the summary;
`--as-frozen` applies the Gate to the three manifest seeds as well, and both are reported. A pair that fails for
any other reason is not replaced.

Streams: `StdRng` seeded from `--seed` with the engine's fixed per-stream constants. The instance is shared
across arms and drawn before the flag is read; the flag changes no draw, which E0′ checks.

## Execution rules

- One executable for the whole study, rebuilt from commit `a0cab890aa9c1550fbf8a0b4801a664165acb3e6` with no
  source change after it, its sha256 recorded above and in the bench record; runs are **serial** and the
  container runs nothing else while a stage runs; `host.log` gets a line per cell (CPU model, cores, load). **A
  stage whose cells ran on two different hosts is re-run whole** (the predecessor hit this on a container
  restart; the host string is checked in the summary).
- A container restart during a cell sets that cell aside; the runner skips cells already recorded with exit 0
  and reruns the unfinished one whole.
- Resume checkpoint (`scripts/checkpoint.sh`) and a benchmark record (`tools/benchrec.py`) before the first run
  of the pilot; raw JSONs archived in the record and the PR (kept under the 64 KiB `size` cap, else the
  `large-file-ok` label).
- The pilot, the measured stage and M are separate invocations.

## Not in scope

A specialised path for `k ≥ 3` or for characteristic 2 and 3; removing the `MAX_K` scratch from the generic path
or from `OddExt::inv` (the inverse has the same fixed-size arrays and is a named follow-up, not this lever);
Karatsuba (measured at ≈3 % and dropped); Montgomery or Shoup multiplication; SIMD; multi-threaded collection;
the order-14 fold / `y² = c(x⁷+a)` family; plane quartics, GHS covers, cover-and-decomposition over F_(q⁶); any
claim about the exponent of the algorithm; the measured rho walks. `[pcc:unverified]`
