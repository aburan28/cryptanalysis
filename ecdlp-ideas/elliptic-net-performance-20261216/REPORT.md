# Performance of the elliptic-net implementation for ECDLP

Study `elliptic-net-performance-20261216`. Protocol frozen before any timed
run (`PROTOCOL.md`, two dated pre-outcome amendments). Commands:
`RUN_MANIFEST.md`. Recorded values: `TABLES.md`, `metrics.json`. Bench record
`20261216T2238Z-elliptic-net-perf`. Every number below is a measurement of
this lab's own code on one shared container and is `[pcc:unverified]` until a
claim record says otherwise.

Companion to the implementation-state assessment
(`crypto:research/elliptic_net_implementation_assessment_20261216/`, crypto
PR #8513), which inventoried the code and ran its tests but measured no cost.

## Verdict

The elliptic-net code is **fast per unit and ruinous per solve**. One
support-weight evaluation `Ω(v)` costs 23–94 µs over prime fields and
248–609 µs over `GF(2^m)`; one EDS term costs 3.7 µs; one sphere query costs
1.5–46 µs. Nothing in the implementation is slow for what it is. The cost is
in how many of those units a solve needs: the sphere search enumerates, so
wall time grows **faster than linearly in the group order** `[pcc:unverified]` — fitted
`e_W = 1.10 ± 0.16` (prime, 12 cells) and `1.03 ± 0.02` (binary, 6 cells) —
against a matched Pollard rho that is `Θ(√N)`. At the one point where the two
arms solve *the same instance* — the Koblitz curve `K_1/GF(2^17)`, subgroup
order `r = 65 587` — the elliptic-net search takes **110.9 s** and the matched
rho negation walk **0.035 ms**: a factor of **3.1 × 10⁶**, and the factor
grows with size (3.7 × 10⁴ at `r ≈ 800`).

That is the distance remaining, not a pass or a fail. It is also the expected
shape: the instrument measured here is a brute-force enumerator by
construction, and the evaluator that would make the method sub-exponential
(Zhang §§5–10) does not exist in any repository in the lab. This run prices
the instrument; it does not price the algorithm, and it is not evidence
either way about whether the algorithm is sound.

## What was measured

| Arm | What | Cells | Timed wall |
|---|---|---:|---:|
| A | `zhang_sphere_sum` sphere search, through `zhang_stage_a` unchanged | 18 sphere + 2 excluded | 1 390 s |
| R | `ca-ic rho` matched reference, negation walk (A = 2) | 7 instances × 3 and × 32 runs | seconds |
| B | `eds_residue::analyze()` / `eds_sequence()`, through the new `eds_cost` harness | 18 | 3.1 s |

Host: one Claude Code cloud container, 4 CPUs, 15 GiB, shared tenancy. Wall
time is the runner's own `std::time::Instant`.

## Per-unit costs — what one elliptic-net operation costs

| unit | prime field | `GF(2^m)` |
|---|---|---|
| one exhaustive `Ω(v)` (M1) | 22.6 / 40.9 / 93.7 µs (min/median/max) | 247.8 / 344.2 / 609.0 µs |
| one sphere query (M2) | 1.54 / 2.66 / 45.69 µs | 7.72 / 17.11 / 226.05 µs |
| one EDS term (M6) | 3.69–3.79 µs, median 3 748 ns | — |

`Ω` cost grows with the field, as P3 predicted: `∝ bits^{1.95 ± 0.51}` (prime)
and `∝ bits^{2.22 ± 0.10}` (binary) — the binary field is an order of
magnitude dearer per weight at comparable sizes, which is the `F2m` tower
arithmetic, not the net recursion.

## Per-solve cost — how it scales

| fit | slope | s.e. | R² | points |
|---|---:|---:|---:|---:|
| search Ω evaluations vs order, prime (M3, `e_C`) | 0.805 | 0.143 | 0.76 | 12 |
| search wall vs order, prime (M4, `e_W`) | 1.099 | 0.158 | 0.83 | 12 |
| search Ω evaluations vs order, binary (M3, `e_C`) | 0.853 | 0.041 | 0.99 | 6 |
| search wall vs order, binary (M4, `e_W`) | 1.027 | 0.020 | 1.00 | 6 |
| `analyze()` wall vs `p` (M6) | 1.072 | 0.059 | 0.95 | 18 |
| `eds_sequence()` wall vs terms | 0.994 | 0.003 | 0.9999 | 18 |

**The cost is not a smooth power law.** It steps. Below group order ≈ 14 000
a prime-field solve takes 9 600–20 000 weight evaluations and under 1.1 s;
at the first cell above it (order 14 243) the same code takes 211 911
evaluations and 16.5 s. The jump is the `k_0` shortcut giving out: when the
search no longer finds its logarithm in the first shell it falls back to the
full sweep. That step is why the prime-field fits have the lower R² (0.76,
0.83) while the binary family — all of whose cells are above the step — fits
at R² 0.99. A single exponent over a range that contains the step is a
summary of two regimes, and is reported as such rather than extrapolated.

## The preregistered predictions, judged by the frozen rule

* **P1** (`e_C ≥ 0.9` and `e_W ≥ 0.9`; falsified below `e_C < 0.7`):
  **`e_W` holds** in both families (1.099, 1.027). **`e_C` is inconclusive**:
  0.805 and 0.853 fall in the band between the prediction and its
  falsification threshold. Not falsified, not confirmed. The honest reading
  is that the weight count grows slightly sub-linearly in the order while the
  wall time does not, because the cost of each weight itself grows with the
  field.
* **P2** (arm R's exponent in `[0.35, 0.65]`, else M5 is void, *not*
  reinterpreted): at 3 runs the measured α is 0.412 (prime, inside) and 0.254
  (binary, **outside**). A declared sensitivity run at 32 runs gives 0.344 and
  0.343 — both just below the band, at R² 0.985 and 1.000. This is a real
  small-size effect, not noise: the counted `S` includes fixed table, start
  and verify costs that dominate at `r < 10⁶`, so rho's counted work grows
  more slowly than `√N` here. **The protocol's own rule therefore applies: no
  exponent-vs-exponent ranking is claimed.** What is reported instead is the
  absolute, directly measured gap at matched orders.
* **P3** (M1 exponent in `[0.5, 3.0]`): **consistent**, 1.947 ± 0.508 and
  2.218 ± 0.102.
* **P4** (`analyze()` exponent in `p` ≥ 0.9): **consistent**, 1.072 ± 0.059 —
  as the module's `for j in 1..=p` loop requires. This is the hard ceiling on
  the structural EDS line: `analyze()` is Θ(p), so its practical reach is
  primes in the tens of thousands, which is what the assessment found by
  reading the source and what this run confirms by timing it.

## M5 — the gap at matched group order

| arm-A cell | order | rho instance | r | arm A wall | rho wall | ratio |
|---|---:|---|---:|---:|---:|---:|
| `koblitz a=1 m=17` | 65 587 | `K_1/GF(2^17)` | 65 587 | 110.895 s | 0.035 ms | 3.14 × 10⁶ |
| `koblitz a=0 m=13` | 2 003 | `K_0/GF(2^13)` | 2 003 | 2.900 s | 0.012 ms | 2.48 × 10⁵ |
| `koblitz a=0 m=19` | 130 873 | `K_1/GF(2^19)` | 262 543 | 181.657 s | 0.075 ms | 2.42 × 10⁶ |
| `fp bits=16` | 43 271 | `bench-16bit` | 65 003 | 21.648 s | 0.043 ms | 4.98 × 10⁵ |
| `fp bits=10` | 733 | `bench-10bit` | 823 | 0.295 s | 0.008 ms | 3.66 × 10⁴ |

Row 1 is the only exactly matched pair (same curve, same subgroup order); the
others are the nearest available rho instance and are labelled as such.

**The §5a GAE band establishes no order here.** Pricing arm A's unpriced
native work (its sphere queries) at 0, 0.1 and 1 group-addition equivalents
gives 0 / 49 843 / 498 434 against rho's 443.1 GAE on the matched pair. At
0 GAE arm A costs nothing and the order reverses, so the order does not hold
across the band and AGENTS.md §5a permits no ranking from it. The wall-clock
column is the direct measurement and is what the verdict rests on.

## Controls

| control | outcome |
|---|---|
| Positive: `order_matches` and `log_matches` | true on all 20 arm-A cells |
| Negative: shifted-table control returns no logarithm | held on every sphere cell; it *did* return one on the two `enumerated` cells, which is why Amendment 1 excludes them |
| A/A (second seed) | see below |
| Replay | **pass**, zero differences — `replay/REPLAY.json` |
| Arm B structural checks | `apparition_consistent` and `mult_law_holds` true on all 18 cells |

**Replay.** One instance of each arm was re-run from the manifest and compared
field by field with the primary record, every wall-clock key removed: arm A
`koblitz|a=0|m=13|rep=0` and `fp|bits=10|rep=0`, arm B `p=1009 rep=0`, and arm
R's entire `runs=3` report. All four are identical, zero differences
(`replay_check.py`, verdict in `replay/REPLAY.json`).

**A/A noise floor.** The A/A panel covers only prime-field sizes 10 and 12
bits, so the primary run was refitted over exactly those cells rather than
compared against its full-range fit. Seed to seed the exponent moves by
**0.0026** (`e_C`) and **0.0219** (`e_W`) — far below the differences this
study reports, so those are not seed noise. Two caveats: the A/A panel spans
only two sizes, so this bounds the noise floor *over that range only*, and
over that range the exponent itself is quite different (`e_C` 0.139 instead of
0.805) because the restricted range sits entirely below the `k_0` step.

## Excluded cells

`koblitz a=0 m=17 rep=0,1` (order 32 743 = 137 · 239) take the runner's
`enumerated` path with zero weight evaluations: a group whose order splits
into two small blocks is solved by enumeration and exercises no sphere search
`[pcc:unverified]`.
Amendment 1 froze the exclusion rule before the run; Amendment 2 added
`koblitz a=1 m=17` (prime order 65 587) so the binary family keeps three
sphere sizes. Both records are kept in `results/arm_a_primary.jsonl`.

## Blockers, recorded not worked around

1. **No `perf`** in this container, so no cycles, no IPC, no cache counters.
   Every cost here is wall time and the runners' own counters. The `perf-ipc`
   route is unavailable; a cycle-level account of where the 110 s goes is not
   in this run.
2. **Shared tenancy.** The host is not isolated; wall numbers carry a shared
   machine's spread and are reported min/median/max over replicates.
3. **Resume checkpoint to S3 unavailable** — no upload token in this session.
   `scripts/checkpoint.sh gate` returned 0 via its documented git fallback,
   pushing the checkpoint to the append-only ref
   `checkpoints/cryptanalysis/aburan28__loving-hypatia-n0122d` instead of S3.
   That is a ref other than this task's development branch, and it is
   disclosed here rather than left silent.
4. **`research-kb` MCP unreachable** (`TUNNEL_DOMAIN`/`RESEARCH_KB_TOKEN`
   unset; `scripts/research-kb` finds no executable) and the lead atlas lives
   in `crypto-autoresearcher`, which this task did not need cloned. Prior art
   was taken from the on-disk records listed under Sources.
5. **Only one host.** No independent replay on a second machine; the replay
   control above is same-host.

## What this does not establish

It does not price Zhang's algorithm: the sums are enumerated here, the
evaluator of §§5–10 exists nowhere in the lab, and the hidden `D* = 2^{O(√n)}`
is unmeasured. It does not rank elliptic nets against rho as *methods* — it
prices one brute-force instrument against a tuned solver, and §5a forbids the
ranking anyway. It is not an IC leaderboard row and claims no improvement over
any baseline `[pcc:unverified]`.

## What the numbers suggest doing next

The measured step at the `k_0` shortcut is the one place in this
implementation where a change would move the cost rather than relabel it
`[pcc:unverified]`: two
thirds of the arm-A cells solve in under 1.1 s and the rest in 15–180 s, and
the difference is entirely whether the first shell contains the logarithm.
Before any of that, the assessment's gap list stands: no CLI entry point, no
evaluator, no relation route. Measuring a faster enumerator would still be
measuring an enumerator.

## Sources checked

* `crypto:research/elliptic_net_implementation_assessment_20261216/ASSESSMENT.md`
  — the implementation inventory this study prices.
* `cryptanalysis:ecdlp-ideas/zhang-l-half-sphere-sums-20261216/` — Stage A,
  which confirmed the search layer's correctness and priced nothing per unit.
* `cryptanalysis:suite/src/cryptanalysis/zhang_sphere_sum.rs`,
  `eds_residue.rs`; `suite/examples/zhang_stage_a.rs`.
* Zhang, "Elliptic Curve Discrete Logarithms in L[1/2] Time", `2612.02490v1`
  (upstream-labelled primarily AI-generated), §§3–4 for the search layer
  measured here and §§5–10 for the evaluator that is absent.
* `research-kb` was unreachable (blocker 4); the `source_id`s recorded by the
  2026-12-16 import were used instead: `source:8660fc1a…`, `source:f0f0be76…`,
  `source:58e62846…`.
