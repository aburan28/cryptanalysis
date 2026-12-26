#set page(width: 8.5in, height: 11in, margin: 0.72in)
#set text(font: "New Computer Modern", size: 9pt)
#set par(justify: true)
#align(center)[
  #text(size: 17pt, weight: "bold")[Rational preimage trees in the prime subgroup]
  #linebreak()
  #text(size: 10pt)[A six-summand decomposition mechanism screen · 2026-12-21 UTC]
]

= The proposed branch source

Small-degree maps have multiple geometric preimages. A relation collector can use only rational points in the order-$r$ subgroup. We tested inverse trees of $[2]$ and $[3]$ at depths 1, 2 and 4 on three ordinary prime-order curves, with seven factor-base arms and the same 32 coordinate-only targets per curve. No planted scalar was given [pcc:unverified].

= Exact fiber and yield result

If an isogeny $phi$ has degree $d$ coprime to $r$, then $ker(phi) inter H = {O}$ for an order-$r$ subgroup $H$: the dual identity $hat(phi) phi(P) = [d] P$ forces every kernel point in $H$ to be zero. Thus each image point has one preimage in $H$. Also $phi(m F)=m phi(F)$, preserving every finite $m$-sum support cardinality. A uniform-target final-point probe still succeeds with exactly $p_("rel")=B/r$ [pcc:unverified].

#table(
  columns: (0.7fr, 0.55fr, 0.8fr, 0.95fr, 1.2fr, 1.25fr, 1.25fr),
  inset: 3pt,
  align: (right,right,right,right,right,right,right),
  table.header([r], [B], [3F support], [rational fiber], [direct B-hit M+S], [transported range], [mapped range]),
  [2621], [14], [498], [1], [51,779], [56,321–58,544], [51,917–54,200],
  [33547], [33], [6,012], [1], [902,417], [919,954–929,579], [903,060–909,679],
  [63647], [40], [10,526], [1], [1,898,691], [1,922,745–1,932,821], [1,899,928–1,906,606],
)

Each support count is identical across all seven arms on that curve. The B-hit proxy charges setup, preimage recovery, pair probes and signed checks for a single-target relation workload; it divides by the exact uniform $B/r$ yield. Its hits are optimistic because logarithm rank is unproved. The mapped-target alternative is the cheaper implementation but still adds work to direct evaluation [pcc:unverified].

= Cost and controls

For explicit pair probes, $B / (B/r)=r$ probes are needed even under optimistic independence, giving an $Omega(r)$ field-work term before linear algebra, descent and verification. Full-group fiber censuses and 3-sum support construction were charged separately as diagnostics. Peak process RSS was 22,478,848 bytes; the base itself uses at least $16B$ point bytes. On the composite-order $F_127$ control, every point in the image of $[2]$ had two rational preimages, confirming that the test detects true torsion branching [pcc:unverified].

An independent Python implementation checked all three full-group fiber maps, 21 transported supports, 21 signed-hit panels and the cost formulas. No cold discrete logarithm, common certified rank, or matched rho run was performed. The negative conclusion applies to rational prime-subgroup branching under prime-to-$r$ maps; it does not exclude another non-enumerative six-summand oracle [pcc:unverified].
