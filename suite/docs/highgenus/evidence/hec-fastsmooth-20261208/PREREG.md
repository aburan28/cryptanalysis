# Pre-registration: a cheaper per-trial smoothness test (`--fast-smooth`) in genus-3 index calculus, paired A/B (nb 40-52)

Frozen 2026-12-08, **before any pilot or measured run of this study**. Code under test: `--fast-smooth`
(`Poly::is_1_smooth_fast` in `suite/src/highgenus/poly.rs`, used by `HyperellipticCurve::decompose` in
`suite/src/highgenus/ic.rs`; the applicability guard `fast_smooth_applies` in `suite/src/highgenus/cantor.rs`;
plumbing in `pipeline.rs` and `suite/src/cli/tools/ic/hec.rs`), commit `d2c69e3d6` on branch
`claude/hec-fast-smooth-20261208`. Predecessor and sibling: the `--fast-places` study
[`../hec-profile-20261208/`](../hec-profile-20261208/README.md) (PR #2435), whose template, metrics, seed rule and
wording this follows. This is **lever 2 of 8** of the parallel Vitse-Joux programme (parent session
`session_01QejjAy9AkPZSfCDyU8LyWR`, owner "All in parallel", 2026-12-08). Nothing below may be edited after the
first run of this study; a change needs a dated amendment that says what it replaces and why, made before the
outcome it affects. Everything is `[pcc:unverified]` until a bench record says otherwise, and none of it is a
result: the lever is a hypothesis under test.

## What is being tested, and why

With `--fast-places` on (the current baseline arm of the relation path, from the sibling study), an
instruction-level profile of one order-14 comb run (callgrind, scratch, seed `4242`, nb 40, 7.0 G instructions;
never a study seed) attributes the relation phase (`collect_relations_decomp`, 85.8 %) as: the Cantor group law
(`add_divisors`, 51.8 %) and **the decomposition test (`decompose`, 33.0 %)**. `decompose` is the per-trial
1-smoothness oracle and factorization: **`is_smooth` 21.9 %** (dominated by one Frobenius `x^p mod u`,
`frobenius_mod` 14.8 %, plus `squarefree_decomposition` 6.6 %) and `factor` 10.8 %. So the per-trial smoothness
**test** is about a fifth of all instructions, almost all of it the single `x^p mod u` run on **every** trial
(most trials are not smooth).

For a reduced genus-3 divisor the Mumford `u(x)` is monic of degree `<= 3`. `is_smooth(1, .)` returns whether
every irreducible factor of `u` is linear, i.e. whether `u` splits completely over `F_p`; the generic path
decides this with a squarefree decomposition and a distinct-degree factorization whose cost is the Frobenius
`x^p mod u` (about `2 log_2 p` polynomial multiplications mod `u`). The change computes the **same boolean** more
cheaply where a theorem allows, drawing no randomness:

- degree `0` or `1`: linear by inspection;
- degree `2`, monic `x^2 + b x + c`: two linear factors iff the discriminant `b^2 - 4c` is a square in `F_p`
  (a double root when it is `0`) - one Legendre symbol, no Frobenius;
- degree `3`, monic `x^3 + a x^2 + b x + c`: if the cubic discriminant is `0` the polynomial is not squarefree and
  the generic path decides (fall-through); otherwise, by Stickelberger's theorem, a **non-square** discriminant
  forces the `linear x irreducible-quadratic` type (not 1-smooth: rejected with one Legendre symbol and **no**
  Frobenius), and a **square** discriminant admits only the fully-split and the irreducible-cubic types, told apart
  by the single Frobenius test `x^p == x (mod u)` (valid because `u` is squarefree).

Because a random cubic is `linear x irreducible-quadratic` about half the time (Frobenius a transposition),
roughly half of the degree-3 trials - the common case at genus 3 - are rejected with one Legendre symbol
(`~1.5 log_2 p` products) in place of the Frobenius (`~2 (deg) log_2 p` products plus the squarefree gcd); the
square-discriminant cubics still pay the Frobenius, and the all-important `factor` call on a smooth divisor is
**unchanged**. **`factor` is the only consumer of randomness in `decompose`, and it runs on exactly the divisors
the boolean accepts, exactly as before**, so the relation walk's random stream, and therefore every relation, the
matrix, the recovered logarithm and every counted group operation, are **bit-identical** with and without the
flag; only the field operations and time of the per-trial test change. That identity is a gate of this study (E0,
below), and a unit test (`is_1_smooth_fast_matches_is_smooth`, five primes from 5 to 2^31-1, degrees 0-4, >500
asserted decided cases, plus constructed fully-split / `1+2` / irreducible / repeated-root / split-quadratic cases)
passes.

Not an accounting change: operations that were executed (counted by the field-operation counters and visible in the
instruction profile) are no longer executed, and time is measured end to end. **What it is not:** an algorithmic
improvement of the index calculus. The exponent comes from the number of trials and the linear algebra, which are
untouched; this is a constant-factor reduction of the per-trial smoothness **test**, which costs
`O(log p)` field operations per trial either way. Because this stage is **inside** the relation phase, the lever
moves `total`, `S_8`, `S_32`, the registered wall **and** `seconds_total` together (unlike the factor-base
`--fast-places`, which left the registered wall untouched); the decision rules below are worded for that.
`[pcc:unverified]`

Scope, stated before the data: the measured claim is limited to `y^2 = c(x^7 + a)` at the registered sizes (the
`jacobi` family of the predecessor studies); in the code the flag applies to every `y^2 = f(x)` over a prime field
of odd characteristic with `p >= 5` whose decomposition uses a degree-1 factor base (`bound == 1`). Parameters are
toy / synthetic public benchmark instances (`N approx 2^40 .. 2^55`). No asymptotic claim.

## Prior art and its status

The discriminant/Legendre classification of quadratic and cubic polynomials over a finite field (Stickelberger's
parity theorem: the Frobenius permutation of the roots lies in the alternating group iff the discriminant is a
square) is textbook. The research-kb MCP server was unreachable from this session (blocker recorded in the PR), so
**no novelty claim is made**: the contribution under test is the measured effect on this engine and the identity of
its output. `[pcc:unverified]`

## Disclosure of exploratory work that informed this design (excluded from every cell)

All single thread (`RAYON_NUM_THREADS=1`), never a study seed.

1. Callgrind profile (seed `4242`, nb 40, order-14 fold, `--restart-comb 8`, `--fast-places`): 7.02 G instructions;
   `collect_relations_decomp` 85.8 %, `decompose` 33.0 % (`is_smooth` 21.9 % incl. `frobenius_mod` 14.8 %, `factor`
   10.8 %), `add_divisors` 51.8 %. Scratch, not evidence; read for the cause, not for a ratio.
2. Data-driven feasibility bound from the sibling's archived nb52 `f14_fb1` runs: `relations.mul` minus
   `group_ops x c_j.add_mul` approx 513 M of 885 M `total` products (approx 58 %) lie outside the Cantor group law,
   i.e. in the per-trial poly path. Read for the cause, not for a ratio.
3. Scratch off/on pairs, seed `7`, `f14 --restart-comb 8 --fast-places`, fast-smooth off then on, at nb 40 and 48:
   **E0 held by hand in both pairs** (every `group_ops`, `relations.total`, trials, successes, `linear_algebra`,
   `c_j` counts, `field_ops.factor_base` and the recovered logarithm equal; only `field_ops.index_calculus`,
   `field_ops.relations`, `index_calculus_in_additions` and timings differed). `total` with/without
   `0.8665` (nb 40) and `0.8272` (nb 48); `field_ops.relations.mul` `0.857` / `0.812`; `seconds_total`
   `0.823` / `0.911`.
4. The unit test above passes. `cargo clippy --release --lib --tests` reports no new warnings in the five touched
   files (`poly.rs`, `cantor.rs`, `ic.rs`, `pipeline.rs`, `hec.rs`).

So the predictions below are **not blind** at nb 40 and nb 48 for `f14` (scratch seed 7); they are blind at nb 44,
52, for `f2` and for the walk, and for every measured seed. Not run anywhere: any measured seed, and nb 44 and 52.

## Predictions written before the data (reported, none is a decision rule)

- **P1.** E0 holds in every measured pair (every pair passes the identity gate).
- **P2.** `total` with over without, `f14`, nb 52: in `[0.74, 0.86]` (the scratch ratio falls with nb: 0.867 at
  nb 40, 0.827 at nb 48, so a continued fall is expected but not guaranteed).
- **P3.** `total` with over without, `f14`, nb 40: in `[0.84, 0.90]` (scratch 0.8665).
- **P4.** `field_ops.relations.mul` with over without, `f14`, nb 52: in `[0.75, 0.85]`.
- **P5.** `seconds_total` with over without, `f14`, nb 52: in `[0.80, 0.98]` (noisier than `total`; the relation
  stage is a large share of the end-to-end time at nb 52).
- **P6.** Registered wall with over without, `f14`, nb 52: in `[0.80, 0.98]` (the test is inside the relation
  seconds, so the wall moves, unlike `--fast-places`).
- **P7.** `total` with over without, the walk arm, nb 40: in `[0.80, 0.95]` (the walk spends a larger share in the
  Cantor law per relation, so the smoothness-test saving is a smaller fraction of its larger `total`).

## Instances

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed SEED --no-fold --fb-cap 400000 --force --max-seconds 3600 --json`,
`RAYON_NUM_THREADS=1`, NB = 40, 44, 48, 52 (the walk only at 40 and 44). The instance is generated from `--seed`
and `--n-bits` and shared by every arm of a (NB, seed) cell. Runner: `fastsmooth_ab.sh`; summarizer and rules:
`fastsmooth_summary.py`, both in this directory.

## Arms

Three families, each run twice per (NB, seed). **Both passes carry `--fast-places`** (the current baseline of the
relation path, from the sibling study); `fs0` is fast-smooth **off** and `fs1` adds `--fast-smooth`:

- **f14**: `hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 --fast-places [--fast-smooth]` (the order-14 fold, fixed alpha);
- **f2**: `hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 --fast-places [--fast-smooth]` (the +/- fold, fixed alpha);
- **walk** (NB <= 44): `hec run --relations walk --restart-comb 8 --fast-places [--fast-smooth]` (the engine's baseline collector);
- **rhop** and **rhopa**: `hec rho --rho-predict-only` and `--rho-predict-only --rho-automorphism`, the matched rho
  cost models, re-measured here so model and arms share host and binary. They take neither flag.

There is no tunable parameter, so there is no pilot that chooses anything: the pilot is a harness check on a pilot
seed, not a selection.

## Pilot (harness check; selects nothing)

Pilot seed `3391574776` (pilot i = 1), NB = 40, 48, 52, every arm of the families above, per-run timeout 900 s:
confirms that the runner, the gate and `fastsmooth_summary.py measured --test-seeds 3391574776` work on real output.
If the pilot seed has no instance at some NB, pilot i = 2 (`2495363210`), then i = 3 (`488815667`), is used for that
NB only. Pilot values are never in a verdict.

## Measured cells

Measured seeds i = 1..3: `2194512143`, `4148150676`, `4202293286`. Every (NB, seed) cell runs `f14_fs0`, `f14_fs1`,
`f2_fs0`, `f2_fs1`, `walk_fs0`, `walk_fs1` (NB <= 44), `rhop`, `rhopa`, in the order of
`sha256("<study>/order/v1|<master>|nb|seed|arm")`. Replay (pass 2): every cell of measured seed 1 again, same order
rule (repeatability and A/A timing control; not an independent replicate). Per-run timeout 1800 s ("not measured"
beyond it, never a negative or a positive result).

## Metrics (as in the predecessor, plus the end-to-end time)

- **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul` (includes the factor base, the
  relations and their checks, and the comb tables);
- **end-to-end seconds** = the run JSON's `seconds_total`; **wall** (registered) =
  `factor_base.seconds + relations.seconds + linear_algebra.seconds`; **outside** = end-to-end - wall;
- **S_w** = `total + w * field_ops.index_calculus.inv + 200 * relations.total` for decomposition arms (the walk:
  without the relation term), w in {8, 32}; for a model `expected_group_ops x (c_j.add_mul + w * c_j.add_inv)`. A
  verdict is **robust** only if it also holds, in median, for S_8 and S_32;
- **rho model total** = `rho.prediction.expected_group_ops x field_ops.c_j.add_mul`; **model time** =
  `rho.prediction.predicted_seconds` (noisy: a 64-addition timing).
- **stage metrics, descriptive:** `field_ops.relations.{mul,inv}`, `relations.seconds`, the share of the relation
  seconds in the end-to-end time.

## Gate

1. **Run gate.** A run is reported only if `index_calculus.verified == true` and `matches_planted`,
   `relations.walk_threads == 1`, `relations.restart_comb == 8`, `relations.fast_places == true` (both passes),
   `relations.fast_smooth` equals the arm's flag (false for `fs0`, true for `fs1`), and the fold fields are right
   (`f14`: `decomposition.fold_order == 14` with a `fold14` block; `f2`: `fold_order == 2`, no `fold14`); for `rhop`
   and `rhopa`: `status == "predicted"` with positive `c_j.add_mul` and `expected_group_ops` (and `class_size == 14`
   for `rhopa`). A run over its timeout is **not measured**. `[pcc:unverified]`
2. **Identity gate E0 (per pair `fs0`/`fs1` of one family at one (NB, seed)).** After removing exactly these fields,
   every other field of the two JSONs must be equal: any key `seconds`, `seconds_*`, `*_seconds`,
   `index_calculus_in_additions`, `software`, `fast_smooth`, every key `predicted` whose value is a string, and the
   two blocks `field_ops.index_calculus` and `field_ops.relations`. **Kept in the comparison and required equal:**
   every `group_ops` (`relations.group_ops`, `replay_group_ops`, `decomposition.{collection,setup}_group_ops`),
   `relations.total`, `decomposition.{trials, successes, duplicates, relations_collected, ...}`, the `c_j` counts
   (`add_mul`, `add_inv`, `double_mul`, `double_inv`), `field_ops.factor_base`, the whole `linear_algebra` block,
   `index_calculus.{recovered, verified, matches_planted, trials}`, `group` and `instance`. A pair that fails E0 is
   **FAILED** with the differing keys named and contributes nothing to any improvement verdict; a failing pair
   anywhere means the lever changed the output and no improvement is worded for that family and size.
3. A cell is also FAILED if `group.n` or `instance.planted_k` differ between arms of one (NB, seed).

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size NB iff its `total` **and** its end-to-end seconds are both lower in the
median **and** in at least 2 of 3 seeds (a seed counts when both are lower in it). `[pcc:unverified]`

- **H1, lever on vs off, same family** (the headline). `f14_fs1` improves on `f14_fs0`, `f2_fs1` on `f2_fs0`,
  `walk_fs1` on `walk_fs0` (NB <= 44), at each NB, with robustness (S_8 and S_32 medians lower too). The registered
  wall is reported and, unlike the predecessor study, is expected to move with the lever. The claim "measured
  improvement of the engine's end-to-end cost" is made only for family-size pairs where E0 holds, H1 holds and it is
  robust. Registered headline sizes: nb 48 and nb 52 for `f14`. `[pcc:unverified]`
- **H2, against the current index-calculus baseline.** `f14_fs1` vs `walk_fs0` and `walk_fs1` at NB <= 44, reported
  three ways (`f14_fs1` vs `walk_fs0`, vs `walk_fs1`, and `f14_fs0` vs `walk_fs0` for the predecessor's state).
- **H3, distance to rho.** For `f14_fs0`, `f14_fs1`, `f2_fs0`, `f2_fs1` at each NB: `total`/model total, `S_8`/model,
  `S_32`/model, and end-to-end seconds/model time, for `rhop` and `rhopa` (the registered wall beside), ratios of
  medians with per-seed ratios, and the outcome (**both lower**, **mixed** named, **neither**; both lower is
  "robust" only if S_8 and S_32 agree). Reported, not a gate: the distance remaining. A change in these ratios
  between `fs0` and `fs1` is the lever's.
- **H4, scaling.** OLS slope of log(total) and of log(end-to-end seconds) on log(q) over NB 40-52, seed-bootstrap
  95 % interval (B = 2000, seeded from the master), for `f14_fs0`, `f14_fs1`, `f2_fs0`, `f2_fs1`, and the models.
  "Grows more slowly" is stated only if the upper end of the arm's interval is below the lower end of the
  comparator's.
- **H5, where the saving comes from (descriptive).** For each family and NB: `field_ops.relations.{mul,inv}`,
  `relations.seconds`, the wall, end-to-end seconds and `total` with over without (median of per-seed ratios), and
  the relation-seconds share of the end-to-end time.

| outcome | wording |
|---|---|
| E0 holds, H1 holds and robust at NB | measured improvement of the end-to-end cost by the lever at NB (output identical; rho gap stated) `[pcc:unverified]` |
| H1 holds, not robust | holds on the registered total only; not worded as an improvement |
| H1 mixed or neither | named exactly (total only, end-to-end only, neither) |
| E0 fails at (NB, seed, family) | the lever changed the output: reported as a defect, no improvement worded |
| a cell FAILED / not measured | reported as such; no verdict on that cell |

## Seed manifest (`docs/experiment-seeds.md`)

Study `hec-fastsmooth-20261208`; master `0xa32b0fc081db261c` = first 8 bytes of
`sha256("hec-fastsmooth-20261208/master/v1")`. Child seeds `sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a
big-endian u32 (the same derivation rule reproduces the sibling study's manifest, checked):

| role | i | hex | decimal |
|---|---|---|---|
| measured | 1 | 0x82cd990f | 2194512143 |
| measured | 2 | 0xf73fc194 | 4148150676 |
| measured | 3 | 0xfa79e826 | 4202293286 |
| measured (replacement) | 4 | 0xeb0d194d | 3943504205 |
| measured (replacement) | 5 | 0x681c8bd8 | 1746701272 |
| measured (replacement) | 6 | 0x47357944 | 1194686788 |
| pilot | 1 | 0xca2752f8 | 3391574776 |
| pilot | 2 | 0x94bc388a | 2495363210 |
| pilot | 3 | 0x1d22bc33 | 488815667 |

**No-instance rule.** If every run of a (NB, seed) pair reports `no hyperelliptic Jacobi-sum instance`, that pair
has no instance at that NB, and at that NB only it is replaced by the next unused replacement seed (i = 4, then 5,
then 6), pass 1 only. Every rule then applies unchanged to the three seeds in use at that NB. The seeds in use per
NB and every dropped pair are listed in the summary; `--as-frozen` applies the Gate literally to the three manifest
seeds and both are reported. A pair that fails for any other reason is not replaced.

Streams: `StdRng` seeded from `--seed` with the engine's fixed per-stream constants. The instance is shared across
arms; **the relation stream of `fs0` and `fs1` is the same stream by construction** (the fast test draws nothing,
and `factor` is unchanged), which E0 and the unit test check; the streams of different families are independent.

## Execution rules

- One executable for the whole study, rebuilt from the tree of the freeze commit with no source change after it, its
  sha256 recorded in the bench record; runs are **serial** and the container runs nothing else while a stage runs;
  `host.log` gets a line per cell.
- A container restart during a cell sets that cell aside; the runner skips cells already recorded with exit 0 and
  reruns the unfinished one whole. Set-aside runs stay in the archive and are disclosed.
- Resume checkpoint (`scripts/checkpoint.sh`) and a benchmark record (`tools/benchrec.py`) before the first run of
  the pilot; raw JSONs archived in the record and the PR.
- The pilot and the measured stage are separate invocations of the same runner.

## Not in scope

A degree >= 2 fast smoothness path; a Cipolla/root-free variant for the square-discriminant cubics; fusing the test
with `factor` (which would touch the random stream and is deferred for that reason); building the comb tables once
per run; explicit genus-3 addition formulas; batched inversions; plane quartics (Diem line relations); GHS covers;
cover-and-decomposition over `F_(q^6)`; an O~(q) analysis (each its own pre-registration); multi-threaded collection;
any curve other than `y^2 = c(x^7 + a)`; the measured rho walks; any claim about the exponent of the algorithm.
