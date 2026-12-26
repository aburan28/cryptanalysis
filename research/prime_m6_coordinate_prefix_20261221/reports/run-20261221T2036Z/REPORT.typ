#set page(paper: "a4", margin: (x: 1.35cm, y: 1.25cm))
#set text(font: "Arial", size: 9pt)
#set par(justify: true)

= Coordinate x buckets in a six-summand collision tree

#text(size: 8pt, fill: rgb("#556575"))[Run 20261221T2036Z · 21 December 2026 · component negative, toy curves only]

A frozen low-bit predicate $x(P_i+P_j) mod q = 0$ was compared with equal-length random thinning on three ordinary prime-order curves. All 17,426 candidate six-point hits were independently replayed. Exact ideal uniform-blind final-probe hit probabilities were almost identical. The implementation forms $3 B^2$ pair sums before filtering, yielding a cold $Omega(B^2) = Omega(r^(2/3))$ relation-work floor for $B = Theta(r^(1/3))$.

#image("flow.svg", width: 84%)

#image("graph.svg", width: 100%)

#table(
  columns: (1.05fr, .9fr, 1.1fr, 1.5fr),
  inset: 4pt,
  stroke: .35pt + rgb("#c9d2da"),
  [*$r$*], [*$B,q$*], [*Exact $D/r$* (x / random)], [*Cold $M+S$ proxy* (x / random)],
  [2,621], [14,16], [0.082411 / 0.081267], [65,219 / 65,792],
  [33,547], [33,32], [0.031031 / 0.032849], [423,247 / 408,490],
  [63,647], [40,32], [0.038195 / 0.039232], [545,394 / 538,085],
)

Each cell has 32 coordinate-only targets and 64 public blinds per target. The proxy charges base and target scans, rejected candidates, Legendre and square roots, pair/dictionary construction, failed lookups, blind scalar multiplication, inversion exponentiation and hit verification. It treats $6B+1$ raw hits as useful despite no rank certificate. Peak process RSS: 27,328,512 bytes. The exact probability is $D/r$ for a fixed dictionary of $D$ full points and a uniform blind; no fitted confidence interval or multi-target amortization is claimed.

#text(size: 8pt)[Frozen source commit: `615b95bd06`. Record: `benchmarks/records/20261221T2036Z-prime-m6-coordinate-prefix.json`. Raw SHA-256: `2d2ce0a56510bfd1a3ec2fe0c98b6205543de2056a74539436405617d725f12d`. The full source-linked run report and limits are in `REPORT.md`; original generalized-birthday context: #link("https://www.enseignement.polytechnique.fr/profs/informatique/Francois.Morain/Master1/Crypto/projects/Wagner02.pdf")[Wagner (2002)]. No cold logarithm, matched rho, sparse LA, descent, or end-to-end attack claim. [pcc:unverified]]
