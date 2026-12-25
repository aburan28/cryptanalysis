#set page(paper: "us-letter", margin: 0.7in)
#set text(size: 8.5pt, font: "Helvetica")
#set par(justify: true)
= Cauchy-displacement decomposition screen
2026-12-21 UTC | scoped toy component result | PR #3217

*Question.* For a target-conditioned elliptic 3SUM query, the cleared addition numerator has separable rank at most four. Does this rank remain small after applying the exact x-coordinate factor-base membership polynomial?

#table(columns: (0.75fr, 0.8fr, 0.45fr, 0.75fr, 0.85fr, 0.8fr, 1.1fr), inset: 3pt,
  [Order], [Base], [$B$], [Rank $N$], [Rank $H$], [True hits], [Candidate / direct $B$-hit M+S],
  [2621], [0], [14], [4], [14], [24], [123735 / 75595],
  [2621], [p/3], [14], [4], [14], [27], [109916 / 67050],
  [33547], [0], [33], [4], [33], [18], [4529791 / 1779843],
  [33547], [p/3], [33], [4], [33], [45], [1814526 / 713956],
  [63647], [0], [40], [4], [40], [52], [3344237 / 1215438],
  [63647], [p/3], [40], [4], [40], [33], [5265576 / 1912124],
)

All 192 target/base cells used the same 32 coordinate-only targets per curve and every ordered base pair. The numerator rank is four throughout; the homogeneous membership matrix has full ordinary rank B throughout. The corrected run preserved all 201 pre-existing output rows and separated projective-infinity and tangent collisions. Every exact relation was checked by a fresh group sum. These are hits, not independent rank-certified logarithm rows [pcc:unverified].

*Failure term for this explicit evaluator.* Its homogeneous product computes B factors for each B-by-B cell, requiring at least $(2 B - 1) B^2$ field multiplications per target. With $B^3 >= r$, this is $Omega(r)$ work per query. The N and H payloads use $16 B^2$ bytes; corrected peak process RSS was 2,326,528 bytes. The candidate's charged B-hit M+S proxy exceeds the matched direct group-add control on every row, before any solver linear algebra, descent or final logarithm verification. No held-out cold discrete-log solve or matched rho comparison was made, so no ECDLP performance claim follows [pcc:unverified].

The result rules out constant-separable-rank compression of this explicit membership matrix on these toy cases. It does not rule out other implicit or displacement-structured methods. The frozen protocol, amendment, exact counters, raw rows and negative-results ledger are committed beside this report [pcc:unverified].

FactorDB: fids 127, 2579, 2621, 33647, 33547, 63211 and 63647, all status P, fetched before and after the run on 2026-12-21 UTC.
