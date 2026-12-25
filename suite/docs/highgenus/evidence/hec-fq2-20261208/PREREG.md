# Pre-registration: fast degree-1 factor-base enumeration (`--fast-places`) over the extension base field F_{p²}, genus-3 index calculus, paired A/B

Frozen 2026-12-08, **before any pilot or measured run of this study**. Code under test: `--fast-places` extended to odd extension base fields
(`HyperellipticCurve::fast_places_applies` and `fast_degree_one_places` in `suite/src/highgenus/cantor.rs`, used by `enumerate_places` in
`suite/src/highgenus/ic.rs`; plumbing in `pipeline.rs` and `suite/src/cli/tools/ic/hec.rs`), commit `28adcba9e6d54604cfc4fc44a240909346ee5237` of
branch `claude/hec-fq2-extension-20261208` (tracking draft PR #2536). Predecessor: the prime-field fast-places study `../hec-profile-20261208/`
(PR #2435), whose template, metrics and wording this follows; the lever here is the **same flag, now enabled over F_{p²}** (the predecessor's
code was gated to prime fields). Nothing below may be edited after the first run of this study; a change needs a dated amendment that says what it
replaces and why, made before the outcome it affects. Everything is `[pcc:unverified]` until a bench record says otherwise, and none of it is a
result: the lever is a hypothesis under test. Study `hec-fq2-20261208`. Lever 7 of 8 of the parallel cover-and-decomposition programme.

## What is being tested, and why

The Vitse–Joux genus-3 construction lives over F_q with q = p² (odd p). On `main`, `--fast-places` (the degree-1 place enumeration by Euler's
criterion and one square root, replaying the generic splitter's draws by Legendre tests) was **gated to prime fields** (`k.is_prime_field()` in
`fast_places_applies`); over an extension field the degree-1 places kept the generic extension-polynomial root finder (`places_above` builds
`F_q[x]/(π)`, reduces `f`, and finds the roots of `t² − f(a)` by `gcd(t² − c, t^q − t)` via `powmod` and random equal-degree splitting). A scratch
timing of that generic path over F_{p²} (scratch cargo test, removed; genus-3) measured **~115–155 µs per x-value**, scaling with q = p²: 1.17 s
over q = 10 201 (p = 101), 7.72 s over q = 63 001 (p = 251), 18.9 s over q = 160 801 (p = 401). In a full `hec run` over F_{101²} (`random` source,
decomposition + ± fold) the generic enumeration's field operations are **5.65 M inversions and 7.78 M products** of the factor base. No study has
measured `hec run` over F_{p²}.

The change: the body of `fast_degree_one_places` is already written in terms of the field API (`q_u64`, `element`, `neg`, `sqrt`, `is_square`,
`legendre`, `random`), and `Fp::sqrt`/`is_square`/`legendre` already work over F_{p^k} (Tonelli–Shanks; even-degree non-square handling). Relaxing
the guard to **odd characteristic, `q_u64()` Some, `h = 0`** (prime or extension) enables it over F_{p²}. For degree-1 places over F_q the generic
path reduces to `mth_roots(c, 2)` → `ExtPoly::roots` → `split_linear` on `t² − c` (`c = f(a)`): `c = 0` gives the single root `0`, a non-square gives
none, neither drawing; a nonzero square draws `a = Fq::random` (= one base-field `k.random` on the degree-1 modulus) until
`gcd(t² − c, (t+a)^((q−1)/2) − 1)` is proper. For roots `±r` that is proper iff exactly one of `a + r`, `a − r` is a nonzero square, i.e. iff
`a² − c` is a non-square when `a² ≠ c`, and iff `2a` is a square when `a² = c` (the drawn `a = ±r` carries its sign, so this holds for **any odd q**;
`legendre(−1)` never enters). The fast path makes the same draw on the same stream (`self.field.random`) and tests it by Legendre symbols, with
one square root per split place; no arithmetic over `F_q[x]/(π)`. The places, their order, their `Divisor`s and the state of the random stream after
the enumeration are the generic path's, so **the relations, the matrix, the recovered logarithm and the counted group operations are identical**;
only the field operations of the factor base and the time change. Characteristic 2 (trace split in the generic path) and `h ≠ 0` keep the generic
path. That identity is proven by a unit test over F_{p²} (several p) and F_{p³} (p ≡ 1 and 3 mod 4), bound 1, genus 1–3
(`fast_places_match_over_extension_fields` in `ic.rs`: places, keys, degrees, divisors and the next 8 stream draws compared; passes), and is a
gate of this study (E0 below). `[pcc:unverified]`

Not an accounting change: operations that were executed are no longer executed (counted by the field-operation counters), and time is measured
end to end. **What it is not:** an algorithmic improvement of the index calculus. The enumeration of the ~q degree-1 places costs Θ(q log q) field
operations either way (each place an Euler test, ≈1.5·log₂q products); the change replaces a polynomial-arithmetic root finder by two Legendre
symbols and a square root per x, a **constant factor** on a stage that costs Θ(q log q) = Θ(N^{1/3} log N) for a group of order N ≈ q³. The relation
stage, which is where the exponent comes from, is untouched. `[pcc:unverified]`

Scope, stated before the data: the measured claim is limited to `random`-source genus-3 `y² = f(x)` over F_{p²} at the registered sizes; in the
code the flag applies to every `y² = f(x)` over a word-size field of odd characteristic (prime or extension). Parameters are toy / synthetic public
benchmark instances (p from ~2⁶·⁷ up, N a large prime factor of #Jac ≈ q³ = p⁶ ≈ 2⁴⁰..2⁴⁸). No asymptotic claim; no novelty claim (research-kb was
unreachable from this session — blocker recorded in the PR — and the method, Euler's criterion plus a finite-field square root, is textbook).

## Disclosure of exploratory work that informed this design (excluded from every cell)

All single thread (`RAYON_NUM_THREADS=1`), never a study seed.

1. Scratch cargo test timing the generic degree-1 enumeration over F_{p²} (p = 101, 251, 401, 1009), removed; the per-x figures above. Scratch, not
   evidence; read for the cause, not a ratio.
2. Scratch A/B pairs, seed `777`, p = 101, flag off then on, for three order sources: `random` (seconds_total 14.56 → 12.48, ratio 0.857; counted
   total 0.952; `field_ops.factor_base` inv 5.65 M → 0, mul 7.78 M → 2.08 M; N 37-bit, both verified, recovered equal) `[pcc:unverified]` and `subfield` (seconds_total
   6.22 → 4.39, ratio 0.707; counted total 0.855; inv → 0, mul 0.268; N 21-bit). `random --order-from lattice` failed (rc 1) and is not used.
   Scratch, not evidence; this is why `random` (large N, matched-rho meaningful) is the source and the predictions below are not blind at p = 101.
3. The unit test above passes (both fast-places tests: 2 passed, 7.4 s). `cargo clippy --release --lib --tests` clean in the four touched files.

So the predictions are **not blind** at p = 101; they are blind at the larger sizes and for the walk arm. Not run anywhere: any other seed, size or
order source.

## Predictions written before the data (reported, none is a decision rule)

- **P1.** `field_ops.factor_base.inv` with over without, `d2`, every size: exactly 0 (the fast path performs no factor-base inversions). `[pcc:unverified]`
- **P2.** `field_ops.factor_base.mul` with over without, `d2`, every size: in [0.20, 0.35].
- **P3.** `total` (= `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul`) with over without, `d2`, p = 101: in [0.90, 0.98].
- **P4.** `S_8` with over without, `d2`, p = 101: in [0.50, 0.90] (the factor base dominates the inversions).
- **P5.** `seconds_total` with over without, `d2`, p = 101: in [0.80, 0.92] (point-counting prepare is a large common term).
- **P6.** Registered wall (`factor_base.seconds + relations.seconds + linear_algebra.seconds`) with over without, `d2`, p = 101: in [0.90, 1.05].
- **P7.** Every pair passes the identity gate E0.

## Instances

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source random --field P^2 --seed SEED --no-fold --fb-cap 400000 --force --max-seconds 3600
--json`, `RAYON_NUM_THREADS=1`. Sizes P ∈ {101, 163, 251} (orders ≈ 2⁴⁰, 2⁴⁴, 2⁴⁸; the walk arm only at P ≤ 163). The curve, its order #Jac(F_{p²})
≈ q³ by BSGS point-counting, the large prime subgroup N and the planted target D2 = k·D1 are generated from `--seed` and `--field` in the prepare
stage, **before** `set_fast_places`, and are shared by both arms of a cell. Runner: `profile_ab.sh`; summarizer and rules: `profile_summary.py`,
both in this directory (adapted from the predecessor).

## Arms

Each family is run twice per (P, seed): `fb0` (the engine as merged, over F_{p²}) and `fb1` (the same plus `--fast-places`, the lever):

- **d2**: `hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8` (the ± / hyperelliptic-involution
  fold — the only fold that applies to a generic genus-3 curve over F_{p²}; the order-14 fold of the predecessor needs the `y² = c(x⁷+a)` family and
  is out of scope here);
- **walk** (P ≤ 163): `hec run --relations walk --restart-comb 8` (the engine's baseline, the "current index-calculus baseline" of the owner's criterion);
- **rhop**: `hec rho --rho-predict-only` (the matched Pollard-rho cost model, negation map — the symmetry the ± fold uses), re-measured here so model
  and arms share host and binary. It takes no flag. (`--rho-automorphism`/`rhopa` is **not** run: a generic `random` curve has no order-7 automorphism;
  if an arm errors on it, it is omitted, not forced.)

There is no tunable parameter, so no pilot selection: the pilot is a harness check.

## Pilot (harness check; selects nothing)

Pilot seed `691202852` (pilot i = 1), P = 101 and 163, every arm, per-run timeout 900 s: confirms the runner, the gate and
`profile_summary.py measured --test-seeds 691202852` work on real output. If the pilot seed has no usable instance at some P (no curve, or N below
24 bits so rho is degenerate), pilot i = 2 (`165445696`), then i = 3 (`1956707159`), is used for that P only. Pilot values are never in a verdict.

## Measured cells

Measured seeds i = 1..3: `562978288`, `2456364950`, `728974102`. Every (P, seed) cell runs `d2_fb0`, `d2_fb1`, `walk_fb0`, `walk_fb1` (P ≤ 163),
`rhop`, in the order of `sha256("<study>/order/v1|<master>|P|seed|arm")`. Replay (pass 2): every cell of measured seed 1 again, same order rule
(repeatability and A/A timing control; not an independent replicate). Per-run timeout 1800 s ("not measured" beyond it, never a negative or positive
result).

## Metrics (as in the predecessor)

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (includes the factor base, the relations and their checks, the comb);
- **end-to-end seconds** = `seconds_total` (instance preparation excluded; the plan, factor base, relations, linear algebra and the logarithm check
  included); **wall** (registered) = `factor_base.seconds + relations.seconds + linear_algebra.seconds`; **outside** = end-to-end − wall;
- **S_w** = `total + w · field_ops.index_calculus.inv + 200 · relations.total` for decomposition arms (the walk: without the relation term),
  w ∈ {8, 32}. A verdict is **robust** only if it also holds, in median, for S_8 and S_32;
- **rho model total** = `rho.prediction.expected_group_ops × field_ops.c_j.add_mul`; **model time** = `rho.prediction.predicted_seconds` (noisy).
  A model has no setup stage, so an arm's end-to-end seconds are compared with it (the registered wall reported beside);
- **stage metrics, descriptive:** `field_ops.factor_base.{mul,inv}`, `field_ops.relations.{mul,inv}`, `relations.seconds`, outside seconds and its
  share of end-to-end. **The registered wall excludes the factor-base enumeration and the plan's place count (they run before its timer); `total`
  and `seconds_total` include them: the lever acts where only those two see it.** The models are not changed by the lever.

## Gate

1. **Run gate.** A run is reported only if `index_calculus.verified == true` and `matches_planted`, `relations.restart_comb == 8` (decomposition arms),
   `relations.fast_places` equals the arm's flag (false for `fb0`, true for `fb1`), the fold fields are right (`d2`: `decomposition.fold_order == 2`,
   no `fold14` block), and `shape.ext_degree == 2`; for `rhop`: `status == "predicted"` with positive `c_j.add_mul` and `expected_group_ops`. A run
   over its timeout is **not measured**. `[pcc:unverified]`
2. **Identity gate E0 (per pair `fb0`/`fb1` of one family at one (P, seed)).** After removing exactly these fields, every other field of the two
   JSONs is equal: any key `seconds`, `seconds_*`, `*_seconds`, `index_calculus_in_additions`, `software`, `fast_places`, every key `predicted`
   whose value is a string, and the two blocks `field_ops.factor_base` and `field_ops.index_calculus`. **Stricter than that:** every `group_ops`
   (`factor_base.group_ops`, `relations.group_ops`, `walk_group_ops`, `setup_group_ops`), `field_ops.relations`, `field_ops.replay` and
   `field_ops.c_j` (the counts) stay in the comparison and must be equal, besides `relations.total`, the walk counters, the whole `linear_algebra`
   block, `index_calculus.{recovered,trials}`, `group` and `instance`. A pair that fails E0 is **FAILED** with the differing keys named and
   contributes nothing to any improvement verdict; a failing pair anywhere means the lever changed the output and no improvement is worded for that
   family and size.
3. A cell is also FAILED if `group.n` or `instance.planted_k` differ between arms of one (P, seed).

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size P iff its `total` **and** its end-to-end seconds are both lower in the median **and** in at least 2 of 3 seeds
(a seed counts when both are lower in it). `[pcc:unverified]`

- **H1, lever on vs off, same family** (the headline). `d2_fb1` improves on `d2_fb0`, and `walk_fb1` on `walk_fb0` (P ≤ 163), at each P, with
  robustness (S_8 and S_32 medians lower too). The registered wall is reported, never part of the rule. The claim "measured improvement of the
  F_{p²} engine's end-to-end cost by the lever" is made only for the family-size pairs where E0 holds, H1 holds and it is robust. `[pcc:unverified]`
- **H2, against the current index-calculus baseline.** `d2_fb1` vs `walk_fb0` (the engine as merged) at P ≤ 163, reported beside `d2_fb1` vs
  `walk_fb1` and `d2_fb0` vs `walk_fb0`. Only the matched comparison supports "faster than the walk for this reason". `[pcc:unverified]`
- **H3, distance to rho.** For `d2_fb0`, `d2_fb1` at each P: `total`/model total, `S_8`/model, `S_32`/model, and end-to-end seconds/model time, for
  `rhop` (registered wall beside), ratios of medians with per-seed ratios, and the outcome (**both lower**, **mixed**, **neither**; both lower is
  "robust" only if S_8 and S_32 agree). Reported, not a gate: the distance remaining. A change in these ratios between `fb0` and `fb1` is the lever's.
- **H4, scaling.** OLS slope of log(total) and of log(end-to-end seconds) on log(q) (realized q) over the sizes, seed bootstrap 95 % interval
  (B = 2000, seeded from the master), for `d2_fb0`, `d2_fb1`, and the model. "Grows more slowly" is stated only if the upper end of the arm's
  interval is below the lower end of the comparator's.
- **H5, where the saving comes from (descriptive).** For each family and P: `field_ops.factor_base.{mul,inv}`, `field_ops.relations.{mul,inv}`,
  `relations.seconds`, outside seconds, wall, end-to-end seconds and `total` with over without (median of per-seed ratios), and the outside share of
  end-to-end with and without.

| outcome | wording |
|---|---|
| E0 holds, H1 holds and robust at P | measured improvement of the end-to-end cost by the lever at P (output identical; registered wall unchanged; rho gap stated) |
| H1 holds, not robust | holds on the registered total only; not worded as an improvement |
| H1 mixed or neither | named exactly (total only, end-to-end only, neither) |
| E0 fails at (P, seed, family) | the lever changed the output: reported as a defect, no improvement worded |
| a cell FAILED / not measured | reported as such; no verdict on that cell |

## Seed manifest (`docs/experiment-seeds.md`)

Study `hec-fq2-20261208`; master `0x410abd0eb28c5650` = first 8 bytes of `sha256("hec-fq2-20261208/master/v1")`. Child seeds
`sha256("<study>/seed/v1|0x410abd0eb28c5650|<role>|<i>")[:4]` as a big-endian u32:

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0x218e5df0 | 562978288 |
| measured | 2 | 0x92692796 | 2456364950 |
| measured | 3 | 0x2b734316 | 728974102 |
| measured (replacement) | 4 | 0xb8c31fe7 | 3099795431 |
| measured (replacement) | 5 | 0xe27b9e43 | 3799752259 |
| measured (replacement) | 6 | 0xbf402792 | 3208652690 |
| pilot | 1 | 0x2932eb24 | 691202852 |
| pilot | 2 | 0x09dc8040 | 165445696 |
| pilot | 3 | 0x74a0fb57 | 1956707159 |

**No/degenerate-instance rule.** If every run of a (P, seed) pair reports no curve, or the planted subgroup N is below 24 bits (rho degenerate),
that pair is replaced at that P only by the next unused replacement seed (i = 4, then 5, then 6), pass 1 only. The seeds in use per P and every
dropped pair are listed in the summary; `--as-frozen` applies the Gate to the three manifest seeds as well, and both are reported. A pair that fails
for any other reason is not replaced.

Streams: `StdRng` seeded from `--seed` with the engine's fixed per-stream constants. The instance (curve, order, N, target) is shared across arms and
drawn before `set_fast_places`; **the relation stream of `fb0` and `fb1` is the same stream by construction** (the fast enumeration makes the generic
path's draws on the same stream), which E0 and the unit test check; the walk and decomposition families have independent streams.

## Execution rules

- One executable for the whole study, rebuilt from commit `28adcba9e6d54604cfc4fc44a240909346ee5237` with no source change after it, its sha256
  recorded in the bench record; runs are **serial** and the container runs nothing else while a stage runs; `host.log` gets a line per cell (CPU
  model, cores, load). A stage whose cells ran on two different hosts is rerun whole.
- A container restart during a cell sets that cell aside; the runner skips cells already recorded with exit 0 and reruns the unfinished one whole.
- Resume checkpoint (`scripts/checkpoint.sh`) and a benchmark record (`tools/benchrec.py`) before the first run of the pilot; raw JSONs archived in
  the record and the PR (a data file over 64 KiB goes to the artifact store or is kept under the cap; the `large-file-ok` label otherwise).
- The pilot and the measured stage are separate invocations of the same runner.

## Not in scope

The plan's duplicate enumeration (kept; only made cheap if it enumerates), a degree ≥ 2 fast path, the order-14 fold / `y² = c(x⁷+a)` family, a
faster F_{p²} multiplication, building the comb tables once per run, a cheaper smoothness test, plane quartics (Diem line relations), GHS covers,
cover-and-decomposition over F_{q⁶}, an Õ(q) analysis (each its own pre-registration); multi-threaded collection; the subfield source (small N);
characteristic 2; the measured rho walks; any claim about the exponent of the algorithm. `[pcc:unverified]`


## Amendment 1 (2026-12-09, made after the pilot and before any measured run; refines E0, changes no rule, threshold, seed, arm, metric or prediction)

The pilot (seed 691202852, harness check, selects nothing) showed that the
only field that ever differs between an `fb0`/`fb1` pair is the human-readable
description string `shape.curve`, and it differs **only** in an embedded
order-computation wall-time token (e.g. `"... 2.63s]"` vs `"... 2.76s]"`); the
curve equation, field, interval width and group-operation counts in that same
string are identical. That embedded elapsed time is a timing, not part of the
mathematical object, and is exactly the class this study's E0 already excludes
for `seconds`/`seconds_*`/`*_seconds` keys and string-valued `predicted` keys.
**Refinement:** in the E0 comparison, string values are compared after
replacing decimal-second tokens matching `\d+\.\d+\s*s\b` with a placeholder,
so a description that differs only in such a timing is equal, while any
substantive difference still fails E0. This is implemented in
`profile_summary.py` (`_diff`). It relaxes E0 only for an embedded wall-time;
it could not mask a change to the curve, order, places, relations or
logarithm, and is disclosed in the README. `[pcc:unverified]`


## Amendment 2 (2026-12-09, made after a mid-stage container restart and before the whole stage was re-run; execution-only, changes one size)

The cloud container restarted during the measured stage (after the P = 101 and
P = 163 cells of pass 1 had completed on an "Intel Xeon @ 2.30GHz" host). The
container came back on a different host ("Intel Xeon @ 2.80GHz"). The execution
rules of this PREREG require that **a stage whose cells ran on two different
hosts is re-run whole**, so the partial measured data from the 2.30GHz host is
discarded and the entire measured stage is re-run on the current single host.
No rule, gate, metric, prediction, seed or decision rule changes.

One size changes, for feasibility, disclosed here before the re-run: **P = 251
is replaced by P = 197**. At P = 251 the order determination counts points over
F_{q²} = F_{p⁴} (p⁴ ≈ 3.97·10⁹), which took over 11 minutes of wall per run —
beyond the "seconds to minutes" the study set, and long enough that a cell is
likely to be interrupted by another restart (the stage must then be re-run
whole again). P = 197 (prime; order ≈ q³ = p⁶ ≈ 2⁴⁵·⁷ ≈ 46 bits; p⁴ ≈ 1.5·10⁹)
keeps a third size for the scaling rule (H4) while completing in a few minutes
per run. The measured sizes are therefore P ∈ {101, 163, 197}; the runner is
invoked with `SIZES="101 163 197"`. The lever's counted metrics are
host-independent; only the wall/seconds comparisons needed the single-host
re-run. `[pcc:unverified]`
