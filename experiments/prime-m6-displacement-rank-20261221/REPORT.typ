#set page(width: 8.5in, height: 11in, margin: 0.7in)
#set text(font: "New Computer Modern", size: 9pt)
#set par(justify: true)
#align(center)[
  #text(size: 17pt, weight: "bold")[Membership displacement rank on ordinary prime-field curves]
  #linebreak()
  #text(size: 10pt)[A scoped six-summand decomposition screen · 2026-12-21 UTC]
]

= Question and mechanism

The exact homogeneous membership matrix $H$ from PR #3217 has full ordinary rank on its toy panel. We tested whether it remains compact under either a diagonal Cauchy displacement $C = "diag"(u) H - H "diag"(x)$ or a one-step shift displacement $T = H - Z H Z^T$. A full-rank matrix can have low displacement rank. These two operators were frozen before outcomes; the factor base and 32 coordinate-only targets per curve match the earlier panel. This is a component test, not an ECDLP attack [pcc:unverified].

= Exact result

For every one of 192 target/base cells, both displacement ranks equal $B$. The rank-8 survival criterion failed with zero exceptions [pcc:unverified].

#table(
  columns: (0.7fr, 0.55fr, 0.85fr, 0.75fr, 0.75fr, 1.4fr, 1.3fr),
  inset: 3pt,
  align: (right, right, left, right, right, right, right),
  table.header([r], [B], [x start], [hits], [ranks H/C/T], [optimistic H-only proxy], [direct proxy]),
  [2621], [14], [0], [24], [14/14/14], [123,735], [75,595],
  [2621], [14], [p/3], [27], [14/14/14], [109,916], [67,050],
  [33547], [33], [0], [18], [33/33/33], [4,529,791], [1,779,843],
  [33547], [33], [p/3], [45], [33/33/33], [1,814,526], [713,956],
  [63647], [40], [0], [52], [40/40/40], [3,344,237], [1,215,438],
  [63647], [40], [p/3], [33], [40/40/40], [5,265,576], [1,912,124],
)

The proxy is base setup plus $B$ times charged H-query work divided by exact signed hits. It includes all failed pair probes and full-point checks, but excludes both displacement builds and diagnostic rank extraction. It optimistically treats hits as independent rows. Even this lower bound loses to same-target direct group addition on all six rows [pcc:unverified].

= Cost boundary and verification

The explicit $H$ product costs at least $(2B-1)B^2 = Omega(B^3) = Omega(r)$ field multiplications per out-of-base target. Building $C$ adds $B^2$ multiplications and $B^2$ subtractions; building $T$ adds $(B-1)^2$ subtractions. A candidate would choose one. Standard generator storage is $2 B rho = 2B^2$ field words for either full-rank displacement; the four diagnostic matrices use $32B^2$ bytes. Peak measured RSS was 2,457,600 bytes [pcc:unverified].

The independent Python replay reconstructs both displacements and their ranks from curve points; all 201 inherited output rows match the prior run under projection. The screen verifies every accepted signed relation with a new group sum and includes the prior exceptional-branch unit control. No held-out logarithm recovery, certified common rank, linear algebra, descent, or matched Pollard rho was run. The conclusion is limited to these two operators on this toy panel [pcc:unverified].
