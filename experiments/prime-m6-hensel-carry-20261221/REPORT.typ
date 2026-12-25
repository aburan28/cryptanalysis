#set page(paper: "us-letter", margin: (x: 0.72in, y: 0.66in))
#set text(font: "Libertinus Serif", size: 10pt)
#set par(justify: true)

#align(center)[
  #text(size: 19pt, weight: "bold")[Hensel carry filters for prime-field relations]
  #linebreak()
  A six-summand component screen · 2026-12-21 UTC
]

= Proposed selector
Lift each point of an ordinary prime-order $E(FF_p)$ to $E(ZZ/p^2 ZZ)$ and require a triple relation to match in the thicker ring. We tested a fixed-coordinate Hensel lift $L$ and the unique order-$r$ torsion lift $T$ on three toy curves. Each had 32 common coordinate-only targets outside the factor base; no planted target scalar was supplied [pcc:unverified].

= Exact result
The reduction kernel has $p$ elements. As $gcd(p,r)=1$, its order-$r$ section $T$ is a homomorphism, so $T(3F)=3T(F)$ and the exact uniform final-point probe yield remains $p_"rel"=B/r$. An arbitrary coordinate section is not a homomorphism; exact ring equality discards valid reduced relations [pcc:unverified].

#set table(stroke: 0.5pt, inset: 3pt, align: center)
#table(
  columns: (auto,auto,auto,auto,auto,auto,auto),
  [r], [B], [direct 3F], [arbitrary 3L(F)], [torsion 3T(F)], [direct hits], [L / T hits],
  [2,621], [14], [498], [560], [498], [24], [0 / 24],
  [33,547], [33], [6,012], [6,545], [6,012], [18], [0 / 18],
  [63,647], [40], [10,526], [11,480], [10,526], [52], [0 / 52],
)

The 94 direct hits were exact ordered triples, including repeats. Independent Python arithmetic reproduced the point counts, lifts, support sets, every target tuple and cost formula. The torsion lift preserved every direct hit; the coordinate lift retained none. That 0/94 observation is toy-only and is not an asymptotic estimate [pcc:unverified].

= Complete probe boundary
For any fixed pair and uniform target, $p_"rel"=B/r$. An optimistic $B$ hits need $B/(B/r)=r$ explicit probes before linear algebra, descent or final verification. This is an $Omega(r)$ obstruction to this selector, not to all non-enumerative decomposition algorithms. Measured direct B-hit proxies in $FF_p$ M+S were 53,000, 903,781 and 1,897,554; torsion-lift proxies in ring M+S were 192,182, 1,899,993 and 3,634,011. The units are distinct. The proxy charges all 32 diagnostic target scans as setup, so it overstates single-target cold setup; the setup-free $r$-probe lower bound is unaffected. Inversion arithmetic was counted once. Peak RSS was 28,344,320 bytes [pcc:unverified].

The conclusion is a proof-backed scoped negative for p-adic carry equality. It provides no cold ECDLP speed claim, certified rank or matched Pollard-rho comparison. The full receipt and limits are in `NEGATIVE_RESULTS.md` [pcc:unverified].
