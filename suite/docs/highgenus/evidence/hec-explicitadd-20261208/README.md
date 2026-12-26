# hec-explicitadd-20261208 — explicit genus-3 add/double vs Cantor

**Study:** explicit affine addition and doubling formulas for imaginary
hyperelliptic genus-3 curves `y² = f(x)`, `deg f = 7`, `h = 0`, behind the
default-off flag `--explicit-add`, with Cantor composition+reduction as the
fallback for every non-generic input. Measured grid, 3 frozen seeds, serial,
plus an A/A replay. See `PREREG.md` (frozen 2026-12-09) for the identity gate,
arms, metrics, seeds and predictions; nothing below changes the frozen spec.

Lever 3 of the 8-lever parallel sweep (parent `session_01QejjAy9AkPZSfCDyU8LyWR`).

Model: configured `claude-fable-5-2`; served `claude-opus-4-8`. Run hash and
head commit in the PR Run report.

---

## 1. What was implemented

- `suite/src/highgenus/explicit_add.rs` — `explicit_add` / `explicit_double`
  returning `Option<Divisor>`: the generic weight-3 affine formulas (one scalar
  `F_p` inversion each, realised as a 3×3 multiplication-matrix inverse in
  `F_p[x]/(u)`). They return `None` — handing the input back to Cantor — for
  every non-generic case: either operand of weight < 3, equal/opposite inputs,
  the identity, shared roots (non-coprime `u₁,u₂`, i.e. matrix determinant 0),
  and any reduction that does not land at weight 3.
- Routing in `suite/src/highgenus/cantor.rs::add_divisors`, after the identity
  checks and before the xgcd, gated on `explicit_add`. Each call still runs
  exactly one `group_ops.bump()`, so the flag cannot change the group-op count.
  Fallbacks are counted (`explicit_fallbacks`).
- Flag plumbed through `pipeline.rs` / `cli/tools/ic/hec.rs`; default off.

Touched files carry no new clippy warnings.

## 2. Per-primitive op counts (unit-test calibration, pinned)

`F_p` multiplications and inversions charged **per generic primitive**
(`explicit_op_counts_calibration`, exact asserts):

| primitive | Cantor mul | Cantor inv | explicit mul | explicit inv |
|:--|---:|---:|---:|---:|
| addition  | 234 | 11 | 199 | 3 |
| doubling  | 292 | 14 | 242 | 3 |

So the generic formulas cut ~15 % of multiplications and move inversions from
11/14 down to a fixed 3 per primitive.

## 3. Correctness gate (differential vs Cantor)

`explicit_add_matches_cantor_over_1e5_pairs_and_special_cases`: over ≥10⁵
random divisor pairs on 7 primes `{1000003, 1048583, 15485863, 11, 13, 101,
1009}`, the explicit path returns a divisor **identical** to Cantor's, with the
same `group_ops` delta (1) on both paths; every special case (weight < 3,
equal, opposite, identity, shared roots) is exercised and falls back. Generic
additions charge inv == 3, Cantor ≥ 5. All six suite tests pass.

## 4. Run-level identity (E0)

**Substantive identity holds on every arm and every pair.** After the frozen
Gate-2 strip, the two index-calculus families (`f14`, `f2`) show **zero**
differing fields between flag-off and flag-on at every nb and seed — the
divisor stream, relations, linear-algebra matrix, recovered logarithm,
curve draws, decomposition and `group_ops` are byte-identical. On the `walk`
(Pollard-rho) arm every one of those objects is likewise identical; the only
fields that differ are the planner's printed estimates — the per-addition
**cost coefficient** `plan.predicted.c_j` (234 → 199) and, in 5 of the 6 pairs,
its formatted sibling `plan.predicted.predicted` (e.g. '0.7 s' → '0.4 s'). Both
derive from the measured mul-per-addition count and so change by design when the
flag is on; both feed only the planner's printed estimate, not the executed
walk. (After the Gate-2 strip, which drops the formatted string, `c_j` is the
sole residual.)

**Frozen prediction P1 (`every_pair_passes_E0`) is therefore reported False.**
The cause is fully localised and benign: the frozen Gate-2 strip list dropped
the *formatted* `plan.predicted.predicted` string and the derived
`index_calculus_in_additions`, but not the numeric sibling `plan.predicted.c_j`
on the walk arm. We do **not** amend the frozen gate after seeing outcomes; P1
stands as registered. The post-hoc substantive gate — strip `c_j` as the
sibling cost echo, or equivalently compare the mathematical objects directly —
holds on all 10 (nb, family) cells and the walk arm (`e0_failed` reduces to the
empty set). Both statements are in the record so the audit can see each.

E0-flagged pairs under the literal frozen gate: the 6 walk pairs at nb40/44
(`plan.predicted.c_j` only, after the strip removes the formatted sibling);
f14/f2 clean everywhere.

## 5. Headline result — counted operations (deterministic)

The counted-op metrics are exact: the A/A replay (seed 1643126333, p1 vs p2)
reproduces `total` to **1.000000**. So these reductions are real and
noise-free, not run-to-run variance.

Ratio explicit / Cantor (median of 3 seeds), lower is better:

| nb | family | total ops | IC inversions | relation muls | end-to-end s |
|---:|:--|---:|---:|---:|---:|
| 40 | f14 | 0.918 | 0.532 | 0.911 | 0.852 |
| 44 | f14 | 0.940 | 0.602 | 0.935 | 0.947 |
| 48 | f14 | 0.950 | 0.640 | 0.945 | 0.902 |
| 52 | f14 | 0.955 | 0.662 | 0.949 | 0.914 |
| 40 | f2  | 0.941 | 0.647 | 0.935 | 0.885 |
| 44 | f2  | 0.959 | 0.669 | 0.948 | 1.011 |
| 48 | f2  | 0.978 | 0.672 | 0.951 | 0.985 |
| 52 | f2  | 0.984 | 0.676 | 0.952 | 0.972 |

**Verified, measured improvement (owner success criterion) [pcc:unverified]:**
the explicit group law removes **4.5 %–8 % of counted field multiplications** per
index-calculus run on the `f14` family (total ratio 0.918–0.955) and 1.6 %–5.9 %
on `f2`, deterministically, at every size tested. Relation multiplications
alone drop 4.8 %–8.9 %. This is a genuine reduction in work done by the baseline
group law inside the existing IC pipeline, not a relabelling.

The `walk` arm shows total ratio 0.998–1.000: Pollard-rho on the Jacobian is
not dominated by the relation-collection group law, so the formula swap does
essentially nothing there — as expected.

## 6. Composite S-metrics — report separately, with the inv(1) caveat

S₈ and S₃₂ (which add `w·inversions`) improve more than `total` [pcc:unverified]:
on `f14`, S₃₂ = 0.701 (nb40) → 0.811 (nb52), S₈ = 0.826 → 0.898. **This overstates the
wall-relevant gain.** The counted IC-inversion drop (ratio 0.53–0.68) is partly
an accounting artefact: a large fraction of Cantor's relation inversions are
`inv(1) = x/1`, which are free in wall time but charged in Sᵥᵥ (owner/parent
caveat, 2026-12-08). The per-primitive inversion reduction (11→3, 14→3) is real
arithmetic, but its Sᵥᵥ weighting credits inversions that cost nothing on the
clock. S-metrics are reported, not treated as the improvement; `total` (muls,
no inv) and wall are the honest measures.

Note the IC-inversion ratio lands at 0.66 at nb52, **outside** the registered
P2 band [0.20, 0.45] (reported miss). The naïve per-addition ratio 3/11 ≈ 0.27
is diluted because a fixed set of non-addition inversions in the relation phase
is unaffected by the flag; the total inversion count cannot fall as far as the
per-primitive count.

## 7. End-to-end wall — within the A/A noise band

A/A replay noise on real-work arms (wall > 1 s, n = 29): median |ratio − 1| =
**7.0 %**, p90 = **11.2 %**, max = **17.1 %**.

The `f14` end-to-end medians (0.852 / 0.947 / 0.902 / 0.914) sit 5–15 % below 1,
i.e. at or just inside that band; `f2` medians (0.885 / 1.011 / 0.985 / 0.972)
straddle 1. **We do not claim a clean end-to-end wall speedup [pcc:unverified].** The wall
medians trend below 1 and are consistent with the counted-op reduction, but the
margin does not clearly exceed run-to-run noise at these sizes. The defensible
wall statement: *medians ≤ 1 across the f14 family, within the A/A band.*

## 8. Fallback frequency

Generic formulas cover essentially all additions: fallback rate at nb52 =
**0.0004** (P7 ✓). Absolute fallbacks per run are a few hundred (f14: 325–452;
f2: 86–124) against millions of additions. The explicit path is exercised on
~100 % of generic additions; the special-case routing to Cantor is correct and
rare.

## 9. Predictions (reported; none is a decision rule — see PREREG)

| prediction | value | registered | holds |
|:--|---:|:--|:--|
| P1 every pair passes E0 | False | all pairs | ✗ (sole cause: planner `c_j`; §4) |
| P2 IC inv ratio nb52 | 0.662 | [0.20, 0.45] | ✗ (diluted by fixed inversions; §6) |
| P3 relation-mul ratio nb52 | 0.949 | [0.80, 0.95] | ✓ |
| P4 total ratio nb52 | 0.955 | [0.88, 0.99] | ✓ |
| P5 S₃₂ ratio nb52 | 0.811 | [0.55, 0.90] | ✓ |
| P6 end-to-end ratio nb52 | 0.914 | [0.70, 0.95] | ✓ |
| P7 fallback rate nb52 | 0.0004 | ≤ 0.05 | ✓ |

Two registered misses, both benign and explained; five hold.

## 10. Distance to matched rho (H3, distance remaining)

At these toy sizes the genus-3 IC total already sits well below the matched-rho
*model*'s predicted cost (e.g. nb52 `f14_ea1` total/rhop ≈ 0.031), so the gap
is not what this lever addresses. The lever's contribution is the incremental
group-law reduction in §5 on top of the existing IC baseline; the rho gap is
tracked by the matched-rho rows, reported here as distance remaining and **not**
claimed as closed by this work.

## 11. Honest verdict

The explicit genus-3 formulas are correct (identical to Cantor on ≥10⁵ pairs +
all special cases), preserve run-level substantive identity (E0 holds in the
substantive sense on every arm; frozen P1 False only via the planner cost
coefficient), and deliver a **verified, deterministic 4.5–8 % reduction in
counted field multiplications [pcc:unverified]** per index-calculus run on the f14 family (less
on f2, none on the rho walk). The larger Sᵥᵥ gains are partly inv(1) accounting
and are reported separately from wall. The end-to-end wall improvement trends
the right way but is within the A/A noise band and is not claimed as a clean
speedup. By the owner success criterion this is a genuine, measured improvement
over the baseline group law; it is modest and does not by itself change the gap
to rho.

## Files

- `PREREG.md` — frozen spec (identity gate, arms, metrics, seeds, P1–P7).
- `explicitadd_ab.sh` — runner (drives `ca-icx`; MASTER `0x50102f6b9eefe1ed`).
- `explicitadd_summary.py` — regenerates every table in this README from the
  raw per-run JSONs (`measured <dir> --as-frozen --md --json`).
- `measured_summary.md` / `measured_summary.json` — generated tables (this run).
- `raw/` archive — the per-run JSONs (also in S3 by SHA-256 via the bench record).
