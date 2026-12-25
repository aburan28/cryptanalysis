#set page(paper: "a4", margin: (x: 1.9cm, y: 2.0cm), numbering: "1 / 1")
#set text(font: ("DejaVu Sans",), size: 9.4pt)
#set par(justify: true)
#show heading.where(level: 1): it => block(above: 1.1em, below: 0.6em, text(size: 13pt, weight: "bold", it.body))
#show heading.where(level: 2): it => block(above: 0.9em, below: 0.45em, text(size: 10.6pt, weight: "bold", it.body))
#show raw: set text(font: ("DejaVu Sans Mono",), size: 8.2pt)

#align(center)[
  #text(size: 15pt, weight: "bold")[Performance of the elliptic-net implementation for ECDLP]
  #v(0.25em)
  #text(size: 9.4pt)[Study `elliptic-net-performance-20261216` · measured 2026-12-16]
  #v(0.1em)
  #text(size: 9.4pt)[`cryptanalysis` @ `278ba848c` · bench record `20261216T2238Z-elliptic-net-perf`]
  #v(0.1em)
  #text(size: 8.6pt, style: "italic")[Protocol frozen before any timed run, two dated pre-outcome amendments. One shared container, no `perf` counters, no independent host. Every number is `[pcc:unverified]`. No leaderboard row, no claimed improvement over any baseline.]
]

= 1. Verdict

The elliptic-net code is *fast per unit and ruinous per solve.* One support-weight evaluation
$Omega(v)$ costs 23–94 µs over prime fields and 248–609 µs over $"GF"(2^m)$; one
EDS term costs 3.7 µs; one sphere query costs 1.5–46 µs. Nothing in the
implementation is slow for what it is. The cost is in how many of those units one solve needs:
the sphere search enumerates, so wall time grows *faster than linearly in the group order* —
fitted $e_W = 1.10 plus.minus 0.16$ (prime, 12 cells) and $1.03 plus.minus 0.02$ (binary,
6 cells) — against a matched Pollard rho that is $Theta(sqrt(N))$.

At the one point where the two arms solve *the same instance* — the Koblitz curve
$K_1\/"GF"(2^17)$, subgroup order $r = 65 thin 587$ — the elliptic-net search takes *110.9 s*
and the matched rho negation walk *0.035 ms*: a factor of *$3.1 times 10^6$*, and the factor
grows with size ($3.7 times 10^4$ at $r approx 800$).

That is the distance remaining, not a pass or a fail. It is also the expected shape: the
instrument measured here is a brute-force enumerator by construction, and the evaluator that
would make the method sub-exponential (Zhang §§5–10) exists in no repository in this lab. This
run prices the instrument. It does not price the algorithm, and it is evidence neither way about
whether the algorithm is sound.

#figure(image("figures/measurement_map.svg", width: 100%),
  caption: [What was measured. Three arms on one host under one frozen protocol; every control
  passed, including a field-for-field replay of one instance of each arm.])

= 2. Per-unit costs — what one elliptic-net operation costs

#table(columns: (auto, 1fr, 1fr), stroke: 0.4pt + rgb("#999"), inset: 5pt,
  [*unit*], [*prime field*], [$"GF"(2^m)$],
  [one exhaustive $Omega(v)$ (M1)], [22.6 / 40.9 / 93.7 µs (min/median/max)], [247.8 / 344.2 / 609.0 µs],
  [one sphere query (M2)], [1.54 / 2.66 / 45.69 µs], [7.72 / 17.11 / 226.05 µs],
  [one EDS term (M6)], [3.69–3.79 µs, median 3 748 ns], [—],
)

$Omega$ cost grows with the field, as P3 predicted: $prop "bits"^(1.95 plus.minus 0.51)$ (prime)
and $prop "bits"^(2.22 plus.minus 0.10)$ (binary). The binary field is an order of magnitude
dearer per weight at comparable sizes — that is the `F2m` tower arithmetic, not the net
recursion.

= 3. Per-solve cost — how it scales

#table(columns: (1fr, auto, auto, auto, auto), stroke: 0.4pt + rgb("#999"), inset: 5pt,
  [*fit*], [*slope*], [*s.e.*], [*R²*], [*points*],
  [search $Omega$ evaluations vs order, prime (M3, $e_C$)], [0.805], [0.143], [0.76], [12],
  [search wall vs order, prime (M4, $e_W$)], [1.099], [0.158], [0.83], [12],
  [search $Omega$ evaluations vs order, binary (M3, $e_C$)], [0.853], [0.041], [0.99], [6],
  [search wall vs order, binary (M4, $e_W$)], [1.027], [0.020], [1.00], [6],
  [`analyze()` wall vs $p$ (M6)], [1.072], [0.059], [0.95], [18],
  [`eds_sequence()` wall vs terms], [0.994], [0.003], [0.9999], [18],
)

*The cost is not a smooth power law; it steps.* Below group order $approx 14 thin 000$ a
prime-field solve takes 9 600–20 000 weight evaluations and under 1.1 s; at the first cell above
it (order 14 243) the same code takes 211 911 evaluations and 16.5 s. The jump is the $k_0$
shortcut giving out: when the search no longer finds its logarithm in the first shell it falls
back to the full sweep. That step is why the prime-field fits have the lower R² (0.76, 0.83)
while the binary family — every cell of which is above the step — fits at R² 0.99. A single
exponent over a range that contains the step summarises two regimes, and is reported as such
rather than extrapolated.

#figure(image("figures/cost_vs_order.svg", width: 100%),
  caption: [Wall-clock seconds for one complete solve, both arms, log–log. The vertical dotted
  line is the only exactly matched pair. The two upper point clouds are the elliptic-net search;
  the lower row is the matched rho negation walk at 32 runs.])

#figure(image("figures/per_unit_costs.svg", width: 100%),
  caption: [Left: M1, the cost of one support-weight evaluation against field size, with the
  fitted exponents of P3. Right: M6, the structural EDS instrument — `analyze()` is
  $Theta(p)$ by construction and measures as $p^(1.07 plus.minus 0.06)$.])

= 4. The preregistered predictions, judged by the frozen rule

- *P1* ($e_C >= 0.9$ and $e_W >= 0.9$; falsified below $e_C < 0.7$): *$e_W$ holds* in both
  families (1.099, 1.027). *$e_C$ is inconclusive* — 0.805 and 0.853 fall between the prediction
  and its falsification threshold. Not falsified, not confirmed. The honest reading: the weight
  count grows slightly sub-linearly in the order while wall time does not, because the cost of
  each weight itself grows with the field.
- *P2* (arm R's exponent in $[0.35, 0.65]$, else M5 is void, _not_ reinterpreted): at 3 runs the
  measured $alpha$ is 0.412 (prime, inside) and 0.254 (binary, *outside*). A declared sensitivity
  run at 32 runs gives 0.344 and 0.343 — both just below the band, at R² 0.985 and 1.000. A real
  small-size effect, not noise: the counted $S$ includes fixed table, start and verify costs that
  dominate at $r < 10^6$, so rho's counted work grows more slowly than $sqrt(N)$ here.
  *The protocol's own rule therefore applies: no exponent-against-exponent ranking is claimed.*
  What is reported instead is the absolute, directly measured gap at matched orders.
- *P3* (M1 exponent in $[0.5, 3.0]$): *consistent*, $1.947 plus.minus 0.508$ and
  $2.218 plus.minus 0.102$.
- *P4* (`analyze()` exponent in $p$ at least 0.9): *consistent*, $1.072 plus.minus 0.059$, as the
  module's `for j in 1..=p` loop requires. That is the hard ceiling on the structural EDS line:
  `analyze()` is $Theta(p)$, so its practical reach is primes in the tens of thousands — what the
  companion assessment found by reading the source and this run confirms by timing it.

= 5. M5 — the gap at matched group order

#table(columns: (auto, auto, auto, auto, auto, auto, auto), stroke: 0.4pt + rgb("#999"), inset: 4.5pt,
  [*arm-A cell*], [*order*], [*rho instance*], [*r*], [*arm A wall*], [*rho wall*], [*ratio*],
  [`koblitz a=1 m=17`], [65 587], [$K_1\/"GF"(2^17)$], [65 587], [110.895 s], [0.035 ms], [$3.14 times 10^6$],
  [`koblitz a=0 m=13`], [2 003], [$K_0\/"GF"(2^13)$], [2 003], [2.900 s], [0.012 ms], [$2.48 times 10^5$],
  [`koblitz a=0 m=19`], [130 873], [$K_1\/"GF"(2^19)$], [262 543], [181.657 s], [0.075 ms], [$2.42 times 10^6$],
  [`fp bits=16`], [43 271], [`bench-16bit`], [65 003], [21.648 s], [0.043 ms], [$4.98 times 10^5$],
  [`fp bits=10`], [733], [`bench-10bit`], [823], [0.295 s], [0.008 ms], [$3.66 times 10^4$],
)

Row 1 is the only exactly matched pair (same curve, same subgroup order); the others take the
nearest available rho instance and are labelled as such.

*The §5a GAE band establishes no order here.* Pricing arm A's unpriced native work (its sphere
queries) at 0, 0.1 and 1 group-addition equivalents gives 0 / 49 843 / 498 434 against rho's
443.1 GAE on the matched pair. At 0 GAE arm A costs nothing and the order reverses, so the order
does not hold across the band and AGENTS.md §5a permits no ranking from it. The wall-clock column
is the direct measurement, and it is what the verdict rests on.

= 6. Controls

#table(columns: (auto, 1fr), stroke: 0.4pt + rgb("#999"), inset: 5pt,
  [*control*], [*outcome*],
  [positive], [`order_matches` and `log_matches` true on all 20 arm-A cells],
  [negative], [the shifted-table control returned no logarithm on every sphere cell; it _did_ return one on the two `enumerated` cells, which is why Amendment 1 excludes them],
  [A/A (second seed)], [exponent moves by 0.0026 ($e_C$) and 0.0219 ($e_W$) over the sizes the A/A panel covers],
  [replay], [*pass* — zero differences, `replay/REPLAY.json`],
  [arm B structure], [`apparition_consistent` and `mult_law_holds` true on all 18 cells],
)

*Replay.* One instance of each arm was re-run from the manifest and compared field by field with
the primary record, every wall-clock key removed: arm A `koblitz|a=0|m=13|rep=0` and
`fp|bits=10|rep=0`, arm B `p=1009 rep=0`, and arm R's entire `runs=3` report. All four identical,
zero differences.

*A/A noise floor.* The A/A panel covers only prime-field sizes 10 and 12 bits, so the primary run
was refitted over exactly those cells rather than compared against its full-range fit — otherwise
a range effect would read as seed noise. Two caveats: this bounds the noise floor over that range
only, and over that range the exponent itself is quite different ($e_C = 0.139$ instead of 0.805)
because the restricted range sits entirely below the $k_0$ step.

= 7. Blockers, recorded not worked around

+ *No `perf`* in this container: no cycles, no IPC, no cache counters. Every cost here is wall
  time and the runners' own counters; a cycle-level account of where the 110 s goes is not in this
  run.
+ *Shared tenancy.* The host is not isolated; wall numbers carry a shared machine's spread and are
  reported min/median/max over replicates.
+ *Resume checkpoint to S3 unavailable* — no upload token in this session.
  `scripts/checkpoint.sh gate` returned 0 through its documented git fallback, pushing the
  checkpoint to the append-only ref `checkpoints/cryptanalysis/aburan28__loving-hypatia-n0122d`
  instead of S3. That is a ref other than this task's development branch, and it is disclosed
  rather than left silent.
+ *`research-kb` MCP unreachable* (`TUNNEL_DOMAIN`/`RESEARCH_KB_TOKEN` unset) and the lead atlas
  lives in `crypto-autoresearcher`, which this task did not need cloned. Prior art came from the
  on-disk records listed in `REPORT.md`.
+ *One host only.* No independent replay on a second machine; the replay control above is
  same-host.

= 8. What this does not establish, and what the numbers suggest next

It does not price Zhang's algorithm: the sums are enumerated here, the evaluator of §§5–10 exists
nowhere in the lab, and the hidden $D^* = 2^(O(sqrt(n)))$ is unmeasured. It does not rank
elliptic nets against rho as _methods_ — it prices one brute-force instrument against a tuned
solver, and §5a forbids the ranking in any case. It is not an IC leaderboard row and claims no
improvement over any baseline.

The measured step at the $k_0$ shortcut is the one place in this implementation where a change
would move the cost rather than relabel it: two thirds of the arm-A cells solve in under 1.1 s
and the rest in 15–180 s, and the difference is entirely whether the first shell contains the
logarithm. Before any of that, the companion assessment's gap list stands: no CLI entry point, no
evaluator, no relation route. A faster enumerator would still be an enumerator.

#v(0.5em)
#text(size: 8.4pt, style: "italic")[Artifacts: `PROTOCOL.md` (frozen, two amendments), `RUN_MANIFEST.md` (every command), `seeds.json`, `results/*.jsonl`, `metrics.json`, `TABLES.md`, `replay/REPLAY.json`, `figures/`. Analysis scripts `analyze.py`, `tables.py`, `replay_check.py`, `figures/plot_perf.py` lay out recorded values and compute no research quantity.]
