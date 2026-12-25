#set page(paper: "a4", margin: (x: 18mm, y: 17mm))
#set text(font: "Helvetica Neue", size: 10pt)
#set par(justify: true, leading: 0.55em)

#text(size: 20pt, weight: "bold", fill: rgb("194b77"))[Local six-sum replacement walks]
#linebreak()
#text(size: 10pt, fill: rgb("555555"))[Ordinary prime-field toy component study · 22 December 2026]

#v(6mm)
#rect(fill: rgb("eaf1f6"), stroke: rgb("bfd0dc"), inset: 9pt, radius: 3pt)[
  *Scoped negative.* A fixed, target-independent start and at most three one-point replacements reach only $O(N^3)$ six-tuples. With $N = Theta(r^(1/6))$, one useful row per successful uniform source needs $Omega(r^(2/3))$ cold work even at one field operation per attempt. This does not bound deeper or implicit solvers. [pcc:unverified]
]

#v(5mm)
#image("hits.svg", width: 100%)
#text(size: 8pt, fill: rgb("555555"))[Paired full-point hits for 1,024 coordinate-only blinded sources per curve. A zero bar is censored empirical yield.]

#v(5mm)
#table(
  columns: (1fr, 0.7fr, 1.25fr, 1fr, 1.25fr),
  inset: 5pt,
  stroke: rgb("d6dee5"),
  fill: (x,y) => if y == 0 {rgb("eaf1f6")} else {white},
  [*Group order r*], [*N*], [*Reachable support*], [*Hits S / C*], [*Score cold M+S+A*],
  [4,073], [11], [374 / 381 tuples], [21 / 19], [1.57 million],
  [65,831], [17], [4,118 / 4,192], [3 / 4], [53.7 million],
  [131,009], [19], [6,771 / 6,969], [2 / 3], [112.3 million],
  [524,497], [24], [18,163 / 18,724], [0 / 0], [censored],
)

#v(5mm)
*Evidence.* A separate Rust audit using Euclidean inversion reproduced all four curve orders, all 4,096 paired source/walk rows, and the reachable supports. The score A/A replay matched exactly. Candidate and audit unit tests and standalone Clippy passed. No cold held-out logarithm or matched Pollard rho run was made, so there is no end-to-end attack claim. [pcc:unverified]

#v(3mm)
#link("https://github.com/isogeny-labs/cryptanalysis/pull/3304")[PR, frozen protocol, raw shards, audit and full report]

#pagebreak()
#text(size: 17pt, weight: "bold", fill: rgb("194b77"))[Exact scope and cost boundary]

The initial tuple is the first six distinct base points. After at most three one-point swaps, exactly $D_N = sum_(k=0)^3 binom(6,k) binom(N-6,k)$ tuples are in the radius-three ball. Their full-point sums may collide, so the support is at most $D_N$. For an independently uniform blinded source $S = Q + [u]G$, $Pr[S " is reachable"] <= D_N/r$. This remains true when the next move is chosen after inspecting target coordinates. [pcc:unverified]

At $N = Theta(r^(1/6))$, the support probability is $O(r^(-1/2))$. Obtaining $Theta(N)$ useful rows under the frozen one-row-per-source interface needs $Omega(N r / D_N) = Omega(r^(2/3))$ source attempts. The real implementation also pays base and generator scans, rejected coordinate and blind draws, public scalar multiplication, every full-point neighbor, SHA ranking for control, witness verification and memory. Sparse linear algebra, target descent and final verification were not run and would add cost. [pcc:unverified]

*Measured boundary.* The first three rungs' optimistic score cold N-row estimates are 1.57, 53.7 and 112.3 million counted Fp M+S+A. At the fourth rung neither arm hit in 1,024 sources; the empirical quotient is infinite, with a one-sided 95% Wilson upper yield about 0.00263. This is a toy component observation, not exponent fitting or equivalence. [pcc:unverified]

*Replay.* Rust candidate SHA-256 `fa0c348d...972d258a9`; independent audit SHA-256 `4465198d...681e8`. The four compressed curve shards reconstruct the 495,751-byte native CSV at SHA-256 `5cc25c3e...d4de9f450`. FactorDB status P for all four p and r was checked on 2026-12-22 UTC; the independent audit recounted group orders. The detailed operation ledger, hardware manifest, run log, and limits are in the linked full report. [pcc:unverified]

#v(5mm)
#link("https://github.com/isogeny-labs/cryptanalysis/pull/3304/files")[Browse source and evidence files]
