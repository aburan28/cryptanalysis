# Protocol — performance of the elliptic-net implementation for ECDLP

Study `elliptic-net-performance-20261216`. Frozen 2026-12-16, before any
timed run. Seeds: `seeds.json` (policy `isogeny-labs/experiment-seeds/v1`).
Companion to `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/` (Stage A, which
confirmed the search layer but priced nothing per unit) and to
`crypto:research/elliptic_net_implementation_assessment_20261216/` (the
implementation-state assessment, which measured no cost).

**Question.** What does the lab's elliptic-net code cost to run, and how does
that cost scale with the size of the group it is run on — measured, in its own
counted units, against the matched Pollard rho reference at the same sizes.

**Not in scope.** No claim that any elliptic-net method is or could be faster
than rho; no IC leaderboard row; no new algorithm. The instruments measured
here are brute-force by construction. Every number is `[pcc:unverified]`
until a claim record says otherwise.

## 1. Instruments (used unchanged)

| Arm | Instrument | Runner |
|---|---|---|
| A | `suite/src/cryptanalysis/zhang_sphere_sum.rs` (Zhang `L[1/2]` search layer, Sections 3–4) | `suite/examples/zhang_stage_a.rs`, **verbatim**, different CLI panel and seed only |
| R | the repository's native Pollard rho ladder | `ca-ic rho` |
| B | `suite/src/cryptanalysis/eds_residue.rs` (structural EDS instrument) | `suite/examples/eds_cost.rs`, added by this study: a timing harness that calls the module's public functions and prints JSONL; it computes no research quantity of its own |

Rust only (AGENTS.md "Rust first"). Python appears after the run, to lay out
recorded values.

## 2. Panels

* **A primary** (master seed): Koblitz `a = 0`, `m ∈ {11, 13, 17, 19}` with
  replicates `3, 3, 2, 1`; prime field `bits ∈ {10, 12, 14}`, 3 replicates
  each; `--absence 0 --ecc2k130-spots 0` (both are fixed-size checks, not
  ladder points).
* **A A/A** (second seed): the cheap cells only — Koblitz `m ∈ {11, 13}`,
  prime `bits ∈ {10, 12}`, same replicate counts. This is the noise floor.
* **R**: the same ladder points `ca-ic rho` admits — Koblitz field degrees
  `{11, 13, 17, 19}` and prime subgroup bits `{10, 12, 14}` — with the same
  number of runs per instance as A has replicates, seeded from the master
  seed.
* **B**: `analyze()` and `eds_sequence()` on a prime ladder
  `p ∈ {1009, 2003, 4001, 8009, 16001, 32003}`, 3 repeats per point.

A cell the runner rejects (no admissible curve, no odd-part block, resample
limit) is reported with its reason. Nothing is dropped silently.

## 3. Metrics

| id | metric | from |
|---|---|---|
| M1 | µs per exhaustive support-weight evaluation `Ω(v)` | `p1.wall_s / p1.omega_evals` |
| M2 | µs per sphere query | `p2.wall_s / p2.queries` |
| M3 | fitted exponent `e_C` of search weight evaluations against group order | least squares on `log2(p2.omega_evals)` vs `log2(m)` |
| M4 | fitted exponent `e_W` of search wall time against group order | least squares on `log2(p2.wall_s)` vs `log2(m)` |
| M5 | matched rho: measured operations and wall at the same points, and the analytic `sqrt(pi·N/2)`; the gap in log2 | arm R, and arithmetic on the recorded orders |
| M6 | `analyze()` wall against `p`, and ns per EDS term | arm B |

Every fit is reported with its slope standard error, the number of points and
the replicate spread (min, median, max). A fit over fewer than three distinct
sizes is reported as such and not called an exponent.

## 4. Preregistered predictions and falsification

* **P1** `e_C ≥ 0.9` and `e_W ≥ 0.9`: the implemented search is at least
  linear in the group order, i.e. a verification instrument, not a competitive
  solver. *Falsified* if `e_C < 0.7`, which would mean the implementation is
  sub-linear and worth investigating on its own.
* **P2** arm R's fitted exponent lies in `[0.35, 0.65]` (rho is `Θ(√N)`).
  Outside that band the reference is mis-specified and the comparison in M5 is
  void, not reinterpreted.
* **P3** M1 grows with the field degree `m` with a fitted exponent in
  `[0.5, 3.0]` (field multiplication plus the net recursion depth).
* **P4** arm B's `analyze()` exponent in `p` is `≥ 0.9` (the module runs a
  `for j in 1..=p` loop).

## 5. Controls

* **Positive**: every timed arm-A instance must have `order_matches` and
  `log_matches` true. A cell that fails is reported and excluded from the fits,
  with its record kept.
* **Negative**: the runner's built-in shifted-table control must return no
  logarithm on every instance where it runs.
* **A/A**: the second-seed panel. The noise floor is the difference in fitted
  exponent and the spread of M1 between the two seeds. A difference in M3/M4
  smaller than the A/A difference is not read as an effect.
* **Replay**: one instance of each arm is re-run from the manifest; the JSON
  must be identical except the `wall_s` fields.

## 6. Host and conditions

One Claude Code cloud container, 4 CPUs, 15 GiB, shared tenancy; `perf` is not
installed, so no cycle or IPC counters (the `perf-ipc` route is unavailable
here and is recorded as a blocker, not worked around). Wall time is measured
by the runner itself (`std::time::Instant`). Timed runs are run one at a time
with nothing else started by this session; the host is not isolated, so wall
numbers carry the spread of a shared machine and are reported with min,
median and max over replicates.

## 7. What a run cannot establish

It cannot say what Zhang's algorithm costs: the sums are enumerated, the
evaluator of Sections 5–10 does not exist in any repository, and the hidden
`D*` is unmeasured. It cannot rank elliptic nets against rho as *methods*: it
prices one brute-force instrument against a tuned solver. Cross-method
ranking would need the §5a GAE band over every arm's unpriced native work,
which is reported but establishes no order here.

## Amendment 1 (pre-outcome, 2026-12-16, before any timed run)

A pilot of one cell per family (`--koblitz 0:11:1 --fp 10:1`, master seed,
record `20261216T2238Z-elliptic-net-perf`, output kept in the scratchpad)
showed that the Koblitz `m = 11` cell has order `529 = 23²` and takes the
runner's `enumerated` path: `p2.omega_evals = 0`, `p2.queries = 0`, no P1
block, and its shifted-table control returns a logarithm because a group that
small is solved by enumeration `[pcc:unverified]`. It therefore exercises no sphere search and is
not a ladder point for M1–M4, and its control is not the negative control of
section 5.

Panel after the amendment:

* **A primary**: Koblitz `a = 0`, `m ∈ {13, 17, 19}`, replicates `3, 2, 1`;
  prime field `bits ∈ {10, 12, 14, 16}`, 3 replicates each.
* **A A/A**: prime field `bits ∈ {10, 12}`, 3 replicates, second seed; plus
  Koblitz `m = 13`, 1 replicate.
* Every timed cell must report `path = ["sphere"]`; a cell that reports
  `enumerated` is recorded and excluded from the fits with that reason.

Nothing else changes: the instrument, the seeds, the metrics, the predictions
and the controls are as frozen above.

## Amendment 2 (2026-12-16, during the primary run, before any metric was computed)

The primary run's Koblitz `a = 0, m = 17` cells report
`path = ["enumerated", "enumerated"]` with `p2.omega_evals = 0`: that curve's
order factors into two small blocks (`137 · 239`), so the runner enumerates
instead of searching, exactly as the `m = 11` pilot cell did. Amendment 1
already rules such a cell out of the fits. Stage A's 319–328 s `m = 17`
figures were the `a = 1` curve (`r = 65587`, prime), not `a = 0`.

Repair, so the Koblitz family has three sphere points rather than two: add a
cell `--koblitz 1:17:2` (same master seed, same runner, appended to the same
results file). Everything else is unchanged.

What was known when this was written: which cells took the `enumerated` path
and the runner's per-cell stdout lines for the `m = 13` cells. No metric
(M1–M6) had been computed, no fit had been run, and no prediction had been
evaluated. The Koblitz family now mixes `a = 0` (`m = 13, 19`) with `a = 1`
(`m = 17`), which is a confound for a single exponent fit; the prime-field
ladder (four sizes, one family, three replicates each) is therefore the
primary fit for M3 and M4, and the Koblitz family is reported as a
cross-check with that caveat stated.

## Labelling note (2026-12-16, after the run, no change of substance)

One `[pcc:unverified]` tag was added to the Amendment 1 paragraph above so the
document passes `tools/pcc/pcc.py lint-prose`. Nothing else in this protocol
or its amendments was changed after the run: no panel, metric, prediction,
threshold or control. The diff is the four characters of the tag.
