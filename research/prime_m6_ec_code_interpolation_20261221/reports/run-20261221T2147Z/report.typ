#set page(paper: "a4", margin: 19mm)
#set text(font: "Arial", size: 10pt)
#show heading: set text(fill: rgb("24445d"))
= Zero-word elliptic-code interpolation
#text(fill: rgb("666666"))[Six-summand relation screen · 21 December 2026 · PR #3231]

*Scoped result.* Standard root forcing has no pole-degree window for the seven zeros of a six-summand relation. This does not rule out other list decoders or implicit relation algorithms.

#image("flow.svg", width: 100%)

== Frozen microbenchmark
Four public ordinary prime-field toy curves; six disjoint N-point lists, 64 natural coordinate-only targets per curve, 256 sampled tuples per target. Complete 3+3 full-point enumeration and independent Sage replay agreed on all relations and sampled hits.

#table(columns: (1fr, .7fr, 1fr, 1fr), inset: 5pt,
  [*r*], [*N*], [*Direct hits*], [*Sample hits*],
  [2,621], [4], [99], [8],
  [33,547], [6], [87], [1],
  [63,647], [7], [123], [0],
  [999,377], [10], [54], [0],
)

#image("cost-bound.svg", width: 100%)

== Boundary
For $A(Z)=sum_j a_j Z^j$ with $a_j in L((D-7j)O)$, a nonconstant term needs $D >= 7s$ at multiplicity $s$. Seven zeros force $A(f)=0$ only when $D < 7s$. The explicit tuple fallback needs $Omega(N r)=Omega(r^(7/6))$ tests for $6N$ hits, before rank, linear algebra and descent. The measured matrix check averages 673 Fp M/S/A/I per tuple plus inversion exponentiation. Sampled zeros are censored. No cold log recovery or matched rho was run; no end-to-end claim follows.
