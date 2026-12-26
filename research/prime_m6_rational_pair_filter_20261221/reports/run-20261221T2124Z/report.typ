#set page(width: 8.5in, height: 11in, margin: (x: 0.75in, y: 0.56in))
#set text(font: "Helvetica Neue", size: 9pt)
#set heading(numbering: none)

= Rational-height pair-sum filter
#text(size: 10pt, weight: "bold")[Scoped negative · Ordinary prime-field toy curves · 21 December 2026]

For each of three pair-sum lists, extended Euclid retained x coordinates with a unique rational lift $a/b$ of height at most $H=floor(sqrt(p/N))$. Filtered lists were small, but so was the six-summand relation yield. The equal-size SHA-random control shared every public input.

#image("flow.svg", width: 78%)

== Four-rung diagnostic panel

#table(
  columns: (.9fr, .4fr, .9fr, .7fr, .85fr),
  inset: 5pt,
  align: (right, right, right, right, right),
  [*$r$*], [*$N$*], [*pair sizes*], [*all hits*], [*rational / random*],
  [2,621], [4], [3,6,6], [104], [6 / 2],
  [33,547], [6], [6,4,10], [103], [1 / 0],
  [63,647], [7], [7,9,7], [124], [1 / 1],
  [999,377], [10], [9,16,12], [65], [0 / 1],
)

#image("cost-bound.svg", width: 91%)

For a two-list hash table of size $T$ and third list of size $m_3$, a uniform source has expected $T m_3/r$ relation tuples. At least $6 N$ rows require optimistic cost $T+6 N r/T >= 2sqrt(6 N r) = Omega(r^(7/12))$ at $N=Theta(r^(1/6))$. The graph grants free pair construction, full row independence and no coefficient, linear-algebra or descent costs. The table orientation can be optimized; the lower bound still exceeds $sqrt(r)$.

*Limit:* one exploratory seed, 12–20-bit toy curves, 64 coordinate-only targets per curve, independent Sage replay of 396 full relations, no cold held-out logarithm or matched rho. Peak RSS: 23,003,136 bytes. No end-to-end ECDLP claim. Full source, raw records and exact cost scope are in the adjacent Markdown report.
