# Pre-registration: reduced-base double-large-prime (Diem / GTTD) on the plane-quartic line path (study `pq-gttd-20261215`)

Frozen 2026-12-15, **before any implementation, pilot or measured run**. Successor (b) to the `../pq-diem-20261208/` NULL study and the
`../pq-fold-20261209/` fold ablation; lever 5 of 8 of the owner's parallel "All in parallel" programme. The orchestrator authorised
**pre-registration only**: no engine code, no pilot, no measured cell and no benchmark record are created by this document, and none may be started
from a sibling session's message. Pre-registration before implementation is the required order here.

Everything below is `[pcc:unverified]`; none of it is a result. Nothing here may be edited after the first run; a change needs a dated amendment
stating what it replaces and why, made before the outcome it affects.

## The baseline of record, and whether the lever is already on (checked from data, not from the flag name)

In the fold study the thing being varied turned out to be **already the shipped default**, found only after measuring. `[pcc:unverified]`
That made it an ablation rather than a win over the baseline of record. So the check is made **here, first, from committed data**:

- **The reduced-base double-large-prime regime is ABSENT on this path today.** In the null study's measured raw (`../pq-diem-20261208/raw/
  measured-raw.tar.gz`, 18 `lp`-arm cells with `--large-primes 2`): every cell reports `large_primes.accepted_by_count = [N, 0, 0]` and
  `large_primes.columns = 0` — no relation ever carries a large prime and no large-prime column is ever formed. Every cell also reports
  `factor_base.limit = 0` and `factor_base.size == factor_base.size_before_limit` — the base is never reduced. The `lp` arm's counted `total` is
  **identical to the `base` arm in 18 of 18 cells**. `[pcc:unverified]`
- **Mechanism:** a line `y - L(x)` meets the quartic in four points, and a relation requires *all four* to lie in the factor base; `--fb-cap` below the
  degree-1 place count is refused for exactly that reason. So with the full base there is no place that can be "large", and `--large-primes` is inert.
- **Therefore:** the **baseline of record is the current shipped full-base line index calculus** (`ca-ic hec run --model plane-quartic`, no new flag),
  and the reduced-base double-large-prime path is a **new capability** that does not exist yet. Unlike the fold, a measured win here would be a genuine
  **improvement over the baseline of record**, not an ablation of an existing default. This is stated now so the framing cannot be chosen after the
  outcome. `[pcc:unverified]`

## What would be built (specified, NOT implemented by this document)

Rust in `suite/src/highgenus/`, behind a **default-off** flag, with unit tests and the clippy gate, per the repository's "Rust first" rule:

- **Flag:** `--reduced-base <alpha>` (a fraction in `(0, 1]`), default **unset = today's full base**. With the flag unset the code path must be
  **byte-identical in behaviour** to the current engine; that is the fallback, and it is the thing the identity gate G0 below checks.
- **Semantics when set:** keep only `alpha * #(degree-1 places)` of the rational points as the factor base (a deterministic, seed-independent rule:
  the first `alpha` fraction under the engine's existing stable place ordering, so the reduced base is reproducible from `--field`, `--seed` and
  `alpha` alone). A line whose four intersection points are **not all** in the reduced base is no longer discarded outright: up to
  `--large-primes k` of the out-of-base *rational* intersection points are admitted as large primes, giving a partial relation.
- **Combination:** partial relations are combined through the existing large-prime graph machinery (`large_primes.columns`, singleton filtering, the
  elimination that already exists for the hyperelliptic path) into full relations over the reduced base.
- **Requires** `--large-primes >= 1`; `--reduced-base` with `--large-primes 0` is refused with that reason.
- **Not built here.** This section fixes the design so the measurement cannot be redefined around whatever gets implemented.

## What is being measured, and why

The null study measured the full-base quartic line index calculus at `Theta~(q^2)` (linear algebra over `~q` columns), against a matched rho at
`Theta~(q^{3/2})`, and found the index calculus **above** rho at every size with the gap widening. The Diem / Gaudry-Theriault-Thome-Diem
double-large-prime variant replaces the full base with a reduced one plus large primes and is expected to reach `Theta~(q^{4/3})` for genus 3. That is
the only route identified in this lever's programme that could narrow the asymptotic gap to rho. This study freezes the measurement of that route
against the **full-base baseline of record**, through the same counted units as both predecessor studies.

Scope, stated before the data: random smooth plane quartics over `F_p` (`--source random`), `--order-from auto`, one planted target per instance,
recovered and checked by a real scalar multiplication in `Pic^0`. Toy / synthetic public benchmark instances only.

## Prior art and its status

Diem's plane-curve index calculus and the Gaudry-Theriault-Thome-Diem double-large-prime variant are published; the reduced-base-plus-large-prime
construction is theirs, not new here. The `research-kb` MCP server is unreachable from this session and `ecdb` rejected its auth header, so **no
novelty claim is made**: the contribution under test is an implementation of a published method on this engine and its measured comparison against
this path's own baseline. `[pcc:unverified]`

## Ladder, arms and seeds

**Ladder (same as the null study, so the two compare directly):** `P in {2003, 8009, 20011, 40009}`. The null study's top rung 80021 is excluded: it
is already known to refuse (auto-order does not plant at a ~49-bit group, `LATTICE_FB_CAP = 2000` < places) for all six of its seeds.

`ca-ic hec <arm> --model plane-quartic --field P --seed SEED --order-from auto --force --fb-cap 500000 --max-seconds 3600 --json`,
`RAYON_NUM_THREADS=1`, one instance per `(P, SEED)` shared by every arm of the cell.

| arm | flags | role |
|---|---|---|
| **base** | (none added) | full-base line IC -- **the baseline of record** |
| **dlp** | `--reduced-base ALPHA --large-primes 2` | reduced base + double large primes -- the treatment |
| **dlp1** | `--reduced-base ALPHA --large-primes 1` | single large prime, to separate "reduced base" from "two large primes" |
| **rhop** | `rho --rho-predict-only` | matched rho cost model |
| **rho** | `rho` | matched rho, measured walk, where it finishes in the cell timeout |

`ALPHA` is **frozen at 0.5** for the measured grid. It is a design constant of the method, not a tuned parameter: it is fixed here, before any run,
and is **not** selected from pilot output. If the pilot shows the relation search cannot close at `alpha = 0.5` at some size, that size is reported as
**not measured** at that alpha; `alpha` is not re-chosen to rescue it, because choosing `alpha` on outcomes would make the comparison a tuned one.
A separate pre-registration may later sweep `alpha`.

Arm order inside a cell is the stable hash order of `sha256("pq-gttd-20261215/order/v1|<master>|<P>|<seed>|<arm>")`. Single thread throughout; per-cell
timeout 1800 s; a run over it is **not measured**.

**Seed manifest** (`docs/experiment-seeds.md` scheme, which reproduces the null study's published seeds). Study `pq-gttd-20261215`; master
`0x5968a5a9d200330e` = first 8 bytes of `sha256("pq-gttd-20261215/master/v1")`; child seeds `sha256("<study>/seed/v1|<master>|<role>|<i>")[:4]` as a
big-endian u32:

| role | i=1 | i=2 | i=3 |
|---|---|---|---|
| measured | 1659921965 | 3112559730 | 4244745805 |
| measured (replacement) | 2319357538 | 747315836 | 3860550977 |
| pilot | 2170582160 | 3749259195 | 3021323583 |

Replay (pass 2): every cell of measured seed 1 again, as the A/A timing control. **No-instance / no-recovery rule:** if every arm of a `(P, seed)` cell
reports no instance and no recovery that passes the run gate, that cell is replaced, at that P only and in pass 1 only, by the next unused replacement seed.

## Gates

1. **Run gate.** Reported only if `index_calculus.verified == true` and `matches_planted` (for `base`/`dlp`/`dlp1`), or `expected_group_ops > 0` with
   `c_j.add_mul > 0` (`rhop`), or `rho.verified == true` (`rho`). `relations.walk_threads == 1`. Over the cell timeout = **not measured**.
2. **G0, the fallback gate (new code must not disturb the baseline).** With `--reduced-base` **unset**, the `base` arm must reproduce the null study's
   committed results **exactly** on a shared `(P, seed)`: same `index_calculus.recovered`, `group.n`, `factor_base.size`,
   `relations.lines.smooth` and `linear_algebra.stats.{columns_in, rows_in}`. A difference means the new code changed the default path and the study
   stops until that is fixed. `[pcc:unverified]`
3. **E0, the identity gate (per cell, across `base`, `dlp`, `dlp1`).** `index_calculus.recovered` and `group.n` are equal across the arms that solve.
   These two fields only: the reduced base is **designed** to change `factor_base.size`, `relations.*`, `linear_algebra.stats.*` and the `field_ops`,
   so those are excluded from E0 exactly as `columns_in` was excluded in the fold study. A cell failing E0 is **FAILED**, named with the differing
   fields, and contributes to no verdict. `[pcc:unverified]`

## Metrics

As in both predecessor studies. **total** = `linear_algebra.stats.mulmods` + `field_ops.index_calculus.mul`; **S_w** = `total + w *
field_ops.index_calculus.inv`, `w in {8, 32}`; **end-to-end seconds** = `seconds_total`; **wall** = `factor_base + relations + linear_algebra` seconds;
**outside** = end-to-end - wall; **counted group operations** = `index_calculus.group_ops`; **realized nb** = `group.n`.bit_length().

New to this study, reported per cell and arm: `factor_base.{size, size_before_limit, limit}` (to show the base really was reduced),
`large_primes.{columns, accepted_by_count, max_per_relation}` (to show large primes really were formed and combined), the count of partial relations
discarded as singletons, and `linear_algebra.stats.{columns_in, rows_in}`.

**Counted units are primary; wall is secondary.** Sibling lever sessions share this container's CPU, so `host.log` records the per-cell loadavg, and
**no wall-clock claim is made without first clearing the A/A replay noise floor** measured in the same grid. The fold study's A/A floor was +/-20 %.

## The matched-rho denominator (applying this lever's own earlier finding in advance)

The fold study found, only after measuring, that the matched-rho model on this engine's line path does **not** apply the negation-map class walk. That
check is therefore specified in advance here:

- The denominator is read from `rho.prediction.class_size` and cross-checked as `expected_group_ops / sqrt(pi*N/2)`: **1.0 = no class walk**,
  **0.70711 = negation map**. `rho.prediction.automorphism` is **not** the deciding field -- it reads `"none"` on both the superelliptic line path
  (`class_size` 1.0) and the hyperelliptic `F_{p^2}` path (`class_size` 2.0).
- **Expected on this path: `class_size = 1.0`, no class walk**, as measured in the fold study. If that is what the runs report, the matched rho is the
  plain `sqrt(pi*N/2)` model and **every distance-to-rho figure is ~`sqrt(2)` = 1.41x more favourable to the index calculus than a negation-map rho
  would be**; this is stated in the report whatever the outcome, not discovered afterwards.
- **Distance to rho is reported per cell against its realized nb, never as a trend across cells**, because the fold study found the realized nb varies
  non-monotonically and the within-cell per-seed spread exceeds the between-cell spread. No "beats rho" claim is made from any individual cell.
  `[pcc:unverified]`

## Decision rules (medians over the three measured seeds, per size)

An arm **improves on** another at size P iff its `total` **and** its end-to-end seconds are both lower in the median **and** in at least 2 of 3 seeds. `[pcc:unverified]`
A verdict is **robust** only if it also holds for `S_8` and `S_32`. A relabelling or accounting change is not an improvement.

- **H1, the headline: does `dlp` improve on `base`?** Per size, with robustness. Because `base` is the **baseline of record**, a `dlp` win that holds
  with E0 and G0 passing and is robust is reported as a **measured improvement over the path's own index-calculus baseline** -- the owner's success
  criterion. A loss or a wash is reported exactly as measured. `[pcc:unverified]`
- **H2, which half does the work.** `dlp1` vs `dlp` vs `base`, to separate the reduced base from the second large prime.
- **H3, distance to rho.** Per cell against nb, for `base` and `dlp`, with the `class_size` disclosure above. Reported, never a gate.
- **H4, scaling.** OLS slope of `log(total)` on `log(q)` for `base` and `dlp` over the ladder, with a seed bootstrap 95 % interval (B = 2000, seeded
  from the master). "Grows more slowly" is stated only if one interval's upper end is below the other's lower end, and **only over the measured range**
  -- the predicted `q^{4/3}` vs `q^2` separation is asymptotic and the ladder is small, so no extrapolation is made.
- **H5, where the cost is.** Per size and arm: factor-base / relations / linear-algebra seconds and counts, the large-prime block, the LA and
  relation-collection **shares of `total`**, wall, outside, end-to-end seconds and `total`.

## Predictions written before the data (reported; none is a decision rule)

- **P1.** G0 holds: with the flag unset, `base` reproduces the null study's committed figures exactly on a shared `(P, seed)`.
- **P2.** E0 holds: `base`, `dlp` and `dlp1` recover the same logarithm and the same `group.n` at every cell.
- **P3.** `dlp` genuinely reduces the matrix: `factor_base.size` is about `alpha` times the `base` value, `large_primes.columns > 0`, and
  `accepted_by_count` has non-zero entries beyond index 0 -- i.e. the regime the null study could not reach is actually entered.
- **P4.** `dlp` has **more** relation-collection work and **fewer** linear-algebra columns than `base`; the two effects trade off.
- **P5.** On a ladder this small (`nb ~16-30`, `q <= 40009`) the asymptotic `q^{4/3}` advantage **may not yet appear**: the honest prediction is that
  `dlp` is **not** better than `base` in `total` at every measured size, and may be worse at the smallest. A null is a real outcome here.
- **P6.** Both `base` and `dlp` remain **above** matched rho at every measured size.

## Stop / kill conditions

- **G0 fails** -> stop; the new code disturbed the default path.
- **E0 fails** -> that cell is FAILED and contributes to nothing; systematic E0 failure means the reduced-base relations are not sound and the study
  stops and reports that.
- **The large-prime graph cannot close** (too few full relations after singleton filtering within the trial budget) at a size -> that size is reported
  **not measured at `alpha = 0.5`**, and `alpha` is **not** re-tuned to rescue it.
- A null or a loss is reported faithfully; the owner's criterion counts a verified measured improvement as success, and this design is willing to
  return "no improvement". `[pcc:unverified]`

## Execution rules (for when implementation is authorised)

Implementation first, with unit tests and clippy, behind the default-off flag; then one executable for the whole study, `binary_blake3` in the bench
record; serial runs; `host.log` per cell; resume checkpoint and a benchmark record **before the first pilot run**; raw archived in the record and the
PR; pilot and measured stage separate invocations of the same runner; an independent fact-check recomputing every table from raw before the final
report. The push block applies as for the predecessor studies: no `BENCHREC_SKIP` and no workaround without the owner's authorisation.

## Not in scope

Sweeping `alpha`; large primes of degree > 1; the superelliptic / Picard families (the fold study's path); hyperelliptic `--decomp-fold` and
`--rho-automorphism`; a negation-map or automorphism-aware matched rho (recorded as a known weakness of the denominator, not fixed here); the
supersingular source; any claim about the algorithm's exponent beyond the reported OLS slopes over the measured range. `[pcc:unverified]`

## Amendments

Each amendment is dated, states what it changes and why, and is made **before the outcome it affects**. At the time of Amendment 1 no code, no
pilot and no measured cell of this study exist, so every amendment below is pre-outcome.

- **Amendment 1 -- 2026-12-15: pin the planted subgroup size, so distance-to-rho becomes comparable across the ladder.** Made on the programme
  owner's approval, relayed by the orchestrator, before any run.

  **Why.** Both predecessor studies found the same defect. Matched rho costs `~sqrt(N)` in the planted prime subgroup order, while the index calculus
  is essentially independent of `N` and tracks `p` (the factor base is the rational-point set). With instances drawn at random, `N` is whatever the
  curve's `#Jac` factorisation yields, so a per-cell distance-to-rho ratio taken at a different `nb` is **not comparable to any other cell**, and a
  cell reading below 1 is an artifact of the instance rather than a property of the method. In the fold study the realized nb ran 16-33 and
  non-monotonically in `p`, the per-seed ratio spanned more than an order of magnitude **inside one cell** (0.24-8.21 at p=1009), and the sibling
  `F_{p^2}` lever reported the same shape. Holding the subgroup size fixed removes that confound. `[pcc:unverified]`

  **What can actually be pinned, stated honestly.** `--source random`, which this study's ladder uses, accepts **no target for `N`**: `--n-bits` sets
  the subgroup bit range only for the Jacobi-sum and supersingular families, and for a random curve its `lo` merely sizes `p`. `N` is a property of
  the curve that is drawn. Worse, a single exact `N` **cannot exist at every rung**: `#Jac ~ p^3`, so `N` is bounded above by about `p^3`, and an `N`
  attainable at `p = 40009` need not be attainable at `p = 2003` at all. **Exact `N` pinning across this ladder is therefore infeasible and is not
  claimed.** What is pinned instead is **`nb`, the bit length of the planted prime subgroup order**, to a frozen band, with the realized `N` and `nb`
  reported for every cell regardless.

  **The frozen rule.**
  1. **Target band: `nb` in [30, 33]**, inclusive, at every rung. It is chosen to sit inside the attainable range at the smallest rung (`p = 2003`,
     `#Jac ~ 2^33`, so `nb <= 33`) while remaining reachable at the largest (`p = 40009`, `#Jac ~ 2^46`, where a band-30-33 subgroup requires a
     correspondingly larger cofactor and is rarer). The band is fixed here and is **never widened or shifted to rescue a rung**.
  2. **Deterministic seed search, replacing the flat seed list for the measured grid.** For rung `p` and replicate `i` in {1,2,3}, candidate seeds are
     `s_k = u32(sha256("pq-gttd-20261215/seed/v1|0x5968a5a9d200330e|pinned|<p>|<i>|<k>")[:4])` for `k = 0, 1, 2, ...`. The instance for that cell is
     the **first** `s_k` whose realized `nb` falls in the band. The master seed is **unchanged** (`0x5968a5a9d200330e`); only the stream label changes,
     from the flat `measured|<i>` form to `pinned|<p>|<i>|<k>`, because a search needs an index and the old stream has none. The search order is fixed
     by the hash and does not depend on any outcome.
  3. **Search cap: `k < 256` per cell.** If no candidate in the first 256 lands in the band, the cell is reported **"pinned nb not attained at this
     rung"**, with the number of draws and the realized `nb` of the nearest candidate. That rung then contributes to the within-instance ablation
     (`base` vs `dlp` vs `dlp1`, which is unaffected by `nb`) but is **excluded from the pinned distance-to-rho table**, and the exclusion is stated in
     the report. The cap is **not** raised afterwards, and the band is not moved.
  4. **If the band is unattainable at two or more rungs**, the pinned comparison is reported as **not achieved** for this study, with the draw
     counts, rather than being rescued by re-tuning. A failed pinning is a reportable outcome, not a reason to edit this rule. `[pcc:unverified]`
  5. **Reporting.** Realized `N` and `nb` are reported per cell whether or not the pin succeeded, together with the number of seed draws used. The
     distance-to-rho table is reported **only across cells whose `nb` is in the band**, and it states the band in its caption.

  6. **"Pinned" is not "constant" -- the residual variation the band permits, stated so no reader over-reads it.** `nb` is
     `group.n.bit_length()`, so `nb = 30` means `N` in `[2^29, 2^30)` and the band `nb in [30, 33]` admits `N` anywhere in **`[2^29, 2^33)`** -- a
     spread of up to **16x in `N`**, hence up to **4x in the rho cost model's `sqrt(N)`** between two cells that are both "in band". That is a large
     reduction but not elimination: the fold study's uncontrolled range (`nb` 16-33) admits `N` across `[2^15, 2^33)`, a spread of about `2^18` in `N`
     and **512x in `sqrt(N)`**. So pinning cuts the rho-side confound from roughly 512x to roughly 4x. Distance-to-rho comparisons across pinned cells
     are therefore **much** more comparable than the unpinned ones, but a residual factor of up to 4 remains attributable to the instance rather than
     to the method, and no conclusion may rest on a difference smaller than that. The realized `N` per cell is reported precisely so this can be
     checked. (A narrower band would shrink the residual but is more often unattainable at the top rung; the band is not changed after the fact in
     either direction.) `[pcc:unverified]`

  **Unchanged by this amendment:** `ALPHA` stays frozen at 0.5 and is still never tuned on outcomes; gate **G0** (with the flag unset the code must
  reproduce the committed figures exactly) stands; gate **E0** stands; prediction **P5** stands, including that a null is a real outcome; the
  `class_size` rho-denominator check stands; counted units remain primary with wall secondary behind the A/A floor; the ladder stays
  `{2003, 8009, 20011, 40009}`. All arms of a cell still share one instance, now the pinned one. `[pcc:unverified]`

  **Still not authorised by this amendment:** implementation. No engine code, no pilot and no measured cell may be started until the orchestrator
  releases them. `[pcc:unverified]`

### Amendment 2 (2026-12-15, before any pilot or measured cell of this study)

**What this replaces.** The section "What would be built" (a new default-off `--reduced-base <alpha>` flag implemented in
`suite/src/highgenus/`, with unit tests and the clippy gate) and the baseline section's conclusion that "the reduced-base double-large-prime
path is a **new capability** that does not exist yet".

**Why.** That conclusion was drawn from the null study's measured raw, which does show the regime absent **in those runs**
(`factor_base.limit = 0`, `size == size_before_limit`, `large_primes.columns = 0`). The inference from "absent in those runs" to "absent from
the engine" was wrong. The capability ships today, and the two halves of it are exactly the frozen semantics:

- **The reduced base** is `--fb-limit <N>` ("Keep only this many places, degree first (a reduced factor base); 0 keeps all.",
  `suite/src/cli/tools/ic/hec.rs:134`). It is applied through `ordered_factor_base` (`suite/src/highgenus/pipeline.rs:4303`), which sorts by
  `(degree, pi.c, r.c)` and truncates -- a deterministic, seed-independent prefix of the engine's existing stable place ordering, which is what
  this pre-registration froze. Nothing restricts it to the decomposition source: `fb_limit_eff` (`pipeline.rs:4808`) falls through to
  `params.fb_limit` on the line path.
- **The large primes** are `--large-primes <k>`, already wired into the line path: `collect_line_relations`
  (`suite/src/highgenus/lines.rs:430`) resolves each line's intersection places through `resolve_places`
  (`suite/src/highgenus/ic.rs:531`), which admits up to `max_per_relation` distinct out-of-base places as large-prime columns and feeds the
  existing singleton-filtering and elimination machinery.

**Measured, before amending, rather than read off the flag names** (the fold study's lesson applied one level up). Scratch probe at the
smallest rung `P = 2003` with pilot seed `2170582160`, single-threaded, both arms on the same instance:

| | `factor_base.size` | `size_before_limit` | `limit` | `recovered` | `group.n` | `large_primes.accepted_by_count` | `large_primes.columns` | `verified` |
|---|---|---|---|---|---|---|---|---|
| `base` (no added flags) | 2004 | 2004 | 0 | 2382784 | 14727463 | (no block) | (no block) | true |
| `--fb-limit 1002 --large-primes 2` | 1002 | 2004 | 1002 | 2382784 | 14727463 | `[424, 888, 492]` | 839 | true |

So the base really is reduced to `alpha = 0.5`, large primes really are formed and combined (888 one-large-prime and 492 two-large-prime
relations, 839 large-prime columns), and the same logarithm and the same `group.n` come back. The regime the null study could not reach is
entered **with no engine change**. `[pcc:unverified]`

**What the arms become.** `dlp` = `--fb-limit <N> --large-primes 2`, `dlp1` = `--fb-limit <N> --large-primes 1`, with
`N = round(ALPHA * factor_base.by_degree[1])` taken from the `base` arm of the **same cell**, so `N` is a function of the instance and
`ALPHA` alone and is still never chosen on outcomes. `ALPHA` stays frozen at 0.5. At `P = 2003` that is `N = 1002`.

**Consequences for the gates, stated now and not after the outcome.**

- **G0 is now vacuous, and is reported as vacuous rather than as a gate that passed.** G0 asks that new code not disturb the default path;
  this amendment writes no engine code, so there is nothing that could disturb it. Reporting a vacuous gate as a pass would be exactly the
  accounting move this study's own decision rules forbid.
- **E0 stands unchanged** and is already met in the probe above (same `recovered`, same `group.n`).
- **P3 is confirmed before the measured grid**, by the probe above, and is reported that way -- as a design precondition that was verified,
  not as a prediction the grid tested. [pcc:unverified]
- **No implementation, unit tests or clippy gate are required**, so that part of the execution rules is **not applicable** for the stated
  reason, rather than silently skipped. The "Rust first" rule is satisfied: the capability is already Rust in the suite and the study drives
  the existing `ca-ic` release binary; nothing is prototyped in Sage or `python3`.

**The fold interaction, checked from data.** `params.fb_limit == 0` and `!lp_on` (`lp_on = params.large_primes > 0`) are both preconditions
of the fold plan (`suite/src/highgenus/pipeline.rs:5249-5251`), so a reduced base or any large prime disables the superelliptic fold -- which
would confound every `base`-vs-`dlp` comparison if the fold were active on this model. It is not: neither probe run above reports a `fold`
block at all, consistent with a general smooth plane quartic not being superelliptic and so having no `y -> zeta_m y` automorphism to fold.
The exclusion therefore introduces no confound **on `--model plane-quartic`**, and this is stated before the grid rather than discovered in it.
If any measured cell does report a fold block, the affected comparison is reported as confounded. `[pcc:unverified]`

**Not a result.** The probe is a feasibility check on a **pilot** seed and contributes to no verdict, no median and no table. Its `total`
figures are deliberately not quoted here as an outcome; the measured grid's three measured seeds decide H1, and prediction P5 (that `dlp`
need not beat `base` on a ladder this small, and may be worse at the smallest size) still stands untouched. `[pcc:unverified]`

**Unchanged by this amendment:** `ALPHA` frozen at 0.5 and never tuned on outcomes; E0; the `nb` pinning of Amendment 1 and its residual-spread
disclosure; the `class_size` rho-denominator check; counted units primary and wall secondary behind the A/A floor; the ladder
`{2003, 8009, 20011, 40009}`; the seed manifest; the decision rules and stop/kill conditions. All arms of a cell still share one instance.
`[pcc:unverified]`

### Amendment 3 (2026-12-15, before any pilot or measured cell; adds an arm, removes nothing)

**What prompted it.** `ca-ic hec inspect --model plane-quartic` reports a `reduced_factor_base` block that documents this study's method by
name and gives the engine's own sizing for it:

> `{"fb_limit": 159.0, "large_primes": 2, "note": "Gaudry-Thome-Theriault-Diem double large primes: a base of about p^(1-1/g) degree-1 places,
> the other degree-1 places as large primes (run with --bound 1 --fb-limit N --large-primes 2)"}`

at `P = 2003`. This is further confirmation of Amendment 2 -- the engine not only has the capability, it names the method and prints the recipe.
It also exposes a defect in what this pre-registration froze, which is recorded here rather than left to be noticed after the outcome.

**The defect in the frozen `ALPHA`.** `ALPHA` was frozen at 0.5 and described as "a design constant of the method". It is not: in the
Gaudry-Theriault-Thome-Diem construction the reduced base is `~ q^(1-1/g)` places out of the `~ q` rational points, so the base fraction
**shrinks with `q`** (`alpha ~ q^(-1/g)`, here `q^(-1/3)`; at `P = 2003` the engine's own figure is `159 / 2004 = 0.079`, not 0.5). A
**constant** `alpha` keeps the base at `Theta(q)` and the linear algebra at `Theta~(q^2)`, so the `q^(4/3)` behaviour this study exists to test
**cannot appear at any ladder size under `ALPHA = 0.5`**, however the measurement comes out. The frozen arm therefore measures a different
thing from the stated hypothesis. `[pcc:unverified]`

**What changes.** Nothing frozen is removed or re-chosen. `ALPHA` stays at 0.5 and the `dlp` and `dlp1` arms stay exactly as frozen, so every
pre-registered prediction and decision rule still has its arm. One arm is **added**:

| arm | flags | role |
|---|---|---|
| **dlpg** | `--fb-limit round(P^(1-1/g)) --large-primes 2` | the method at its **own** asymptotic sizing (`g = 3`, so `round(P^(2/3))`) |

`N` for this arm is a closed form in `P` and `g` alone -- `round(P^(2/3))`, which is 159, 400, 737 and 1170 at `P` = 2003, 8009, 20011 and
40009. It is not read from any run, any pilot or any outcome, so this is not outcome-based tuning; it is the sizing the method and this engine
both prescribe. `--bound 1` from the engine's note is already in force on this path: `plan_places_by_degree` and the runs' `factor_base.by_degree`
are `[0, <count>]`, i.e. degree-1 places only.

**Feasibility checked before amending, on a pilot seed, not assumed.** At `P = 2003`, seed `2170582160`, `--fb-limit 159 --large-primes 2`
gives `factor_base.size = 159` of `2004` (`limit = 159`), `large_primes.accepted_by_count = [4, 173, 1670]`, `large_primes.columns = 1574`, and
recovers `2382784` at the same `group.n` as `base`, `verified = true`. So the arm runs, closes and satisfies E0. `[pcc:unverified]`

**A mechanism this makes visible, stated before the grid.** With a base of 159 the run still presents `columns_in = 1733`, because the 1574
large-prime columns are added back: shrinking the base does not by itself shrink the matrix unless the elimination removes the large-prime
columns faster than they are created. **H2 is therefore extended** to report, per size and arm, `factor_base.size + large_primes.columns`
against `linear_algebra.stats.columns_in`, so the report shows whether the reduced base actually reduced the linear algebra or merely moved
columns from the base into the large-prime block. No prediction is attached to it here beyond P4, which already says the two effects trade off.
`[pcc:unverified]`

**Predictions for the added arm, written before its measured data.** **P7.** `dlpg` enters the regime more strongly than `dlp` (a far smaller
base, a much larger share of two-large-prime relations). **P8.** On this ladder `dlpg` is nonetheless **worse** than `base` in `total` at the
smallest sizes, because the asymptotic gain needs `q` far above 40009 while the large-prime elimination cost is paid immediately; as with P5, a
null or a loss is a real outcome and no `alpha` is re-chosen to rescue it. **P9.** If any arm does beat `base` robustly it is more likely
`dlpg` than `dlp`, because `dlp` cannot reach the asymptotic regime by construction (above). `[pcc:unverified]`

**Unchanged:** `ALPHA = 0.5` for `dlp`/`dlp1`; gates G0 (vacuous, per Amendment 2) and E0; Amendment 1's `nb` pinning and its residual-spread
disclosure; the `class_size` rho-denominator check; the ladder, seed manifest, metrics, decision rules and stop/kill conditions; counted units
primary, wall secondary behind the A/A floor. `[pcc:unverified]`
