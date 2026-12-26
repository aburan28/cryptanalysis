#set page(paper: "a4", margin: 19mm)
#set text(font: "Arial", size: 10pt)
#show heading: set text(fill: rgb("24445d"))
= Dense group-algebra convolution
#text(fill: rgb("666666"))[Six-summand relation screen · 21 December 2026 · PR #3233]

*Scoped result.* The transform counts exact natural relations, but its explicit cyclic index already gives the target discrete log. It materializes r point labels and r dense coefficient slots before producing a count.

#image("flow.svg", width: 100%)

== Frozen microbenchmark
Four public ordinary prime-field toy curves, six disjoint N-point lists, 64 coordinate-only natural targets per curve. Independent Sage regenerated every point label, all integer convolution coefficients, every direct 3+3 witness and sampled hit.

#table(columns: (.95fr,.5fr,.95fr,1fr,1fr), inset: 5pt,
  [*r*], [*N*], [*Index steps*], [*FFT support*], [*Direct hits*],
  [2,621], [4], [2,621], [2,092], [103],
  [33,547], [6], [33,547], [25,277], [86],
  [63,647], [7], [63,647], [53,433], [101],
  [999,377], [10], [999,377], [632,513], [71],
)

#image("cost-bound.svg", width: 100%)

== Boundary
The explicit transform has $Omega(r)$ cold time and space; the best direct 3+3 control uses $Theta(N^3)=Theta(r^(1/2))$ group work at $N=Theta(r^(1/6))$ and returns witnessed tuples. Sampled tuple-check cost and natural yields are in the raw ledger. The FFT count supplies no source coefficients or logarithm rows. No cold held-out log recovery, matched rho, growing-size exponent or security claim is made.

#pagebreak()
== Fresh cold held-out control
Two additional coordinate-only Q per curve were solved from cold start by both the r-entry index and a same-target negation-aware rho. Sage replayed all eight answers and paths. Rho needed disclosed adaptive tuning after fruitless cycles; these counts are descriptive only.

#table(columns: (1fr,1fr,1fr), inset: 4pt,
  [*r*], [*Index Fp ops (two Q)*], [*Rho Fp ops (two Q)*],
  [2,621], [65,795 / 65,922], [26,266 / 25,933],
  [33,547], [1.107m / 1.108m], [139,606 / 138,468],
  [63,647], [2.292m / 2.292m], [166,611 / 108,704],
  [999,377], [36.978m / 36.978m], [926,090 / 578,055],
)

#image("cold-control.svg", width: 100%)

Each arm received only the same E, G, Q coordinates. Cold index operations include complete table construction and final verification. Rho counts include all rekeyed jump tables, failed starts, collision steps, and verification. The blue index produced the log before its FFT; the orange matched control is descriptive after adaptive tuning. Neither curve is an exponent estimate.
