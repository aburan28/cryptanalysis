#set page(width: 8.5in, height: 11in, margin: (x: 0.75in, y: 0.55in))
#set text(font: "Helvetica Neue", size: 9pt)
#set heading(numbering: none)

= Explicit six-summand wedge incidence
#text(size: 10pt, weight: "bold")[Scoped negative · Prime-field ordinary curves · 21 December 2026]

The $L(7O)$ determinant is an exact six-summand relation predicate on seven distinct affine points. Expanding it into 35 complementary minors produces a 3+3 incidence test, but explicitly preparing all triple features costs $Omega(N^3) = Omega(sqrt(r))$ at $N = ceil(r^(1/6))$. A full dot scan costs $Theta(N^6) = Theta(r)$ tests per target. Thus this implementation cannot supply the required cube-root cold oracle.

#image("flow.svg", width: 80%)

== Four-rung diagnostic panel

#table(
  columns: (1.0fr, .45fr, .65fr, 1fr, 1fr),
  inset: 5pt,
  align: (right, right, right, right, right),
  [*$r$*], [*$N$*], [*hits*], [*wedge prep M*], [*direct prep M*],
  [2,621], [4], [101], [40,392], [512],
  [33,547], [6], [71], [136,188], [1,728],
  [63,647], [7], [125], [216,216], [2,744],
  [999,377], [10], [63], [630,180], [8,000],
)

#image("cost-graph.svg", width: 90%)

Each curve had six disjoint N-point bases and 64 coordinate-only targets. Direct 3+3 matching enumerated every relation; independent Sage replay verified all 360 witnesses. A wedge dot takes 175 field multiplications. The full-scan curve is projected from that exact per-test count. Direct control uses affine additions with recorded inversions, so the M-only lines are a component graph, not a wall-time or end-to-end ratio.

*Limit:* 12–20-bit toy curves, one exploratory seed, no cold held-out logarithm or matched rho run. The result excludes only explicit triple-feature materialization; implicit contraction remains open. Peak process RSS: 27,967,488 bytes. Full costs, raw hashes, exceptions and the negative ledger are in the adjacent Markdown report.
