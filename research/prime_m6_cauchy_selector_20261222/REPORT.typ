#set page(paper: "a4", margin: (x: 22mm, y: 18mm))
#set text(size: 10pt)
#set heading(numbering: "1.")

= Squared-Cauchy first-pin selector for six-summand relations
*2026-12-22 · rust run 20261222T0937Z-prime-m6-cauchy-rust-gate*

The target-coordinate Cauchy score selected supported first pins 22, 14, 10 and 16 times out of 256 natural targets per ordinary-prime-field toy rung. The paired SHA control selected 22, 14, 13 and 14. This is inconclusive selector evidence. The explicit five-sum completion has a scoped cold `Omega(r^(2/3))` failed-scan term at the frozen factor-base density. The cube-root ECDLP oracle in #link("https://github.com/isogeny-labs/workspace/pull/354")[workspace PR #354] remains uninstantiated. [pcc:unverified]

#image("mechanism.svg", width: 100%)

== Input and relation semantics

Each row is an ordinary full-prime-order short Weierstrass curve over `Fp`, with a base of `N` distinct even-y full points. All 256 targets per rung were generated from committed SHA-256 coordinate streams, outside the full-point base. A hit means the exact full target is a sum of six distinct positive-sign base points and the selected point belongs to one such subset. It is neither a verified logarithm nor an independent matrix row. The scorer receives no scalar labels. [pcc:unverified]

The score is `s_i(Q)=sum_(j != i) x(P_i+P_j)/(x_j-x(Q))`. A zero denominator is omitted as the dated amendment states. The four-term displacement numerator is prior work in #link("https://github.com/isogeny-labs/cryptanalysis/pull/3262")[PR #3262]. Its polynomial expansion carries evaluated certificate `IDC1h37573cc14be1b159`: 64 issuer points plus 32 extra checker-seeded points accepted by the pinned native checker. There is no formal proof or signed PCC standing. This report tests the target-aware contraction as a pin selector. [pcc:unverified]

== Measured component counts

#table(
  columns: (1.5fr, 0.7fr, 0.7fr, 0.7fr, 1fr, 1.2fr),
  inset: 4pt,
  [*r / N*], [*Any*], [*Score*], [*SHA*], [*M+S+A / target*], [*Optimistic cold floor*],
  [4,073 / 11], [38], [22], [22], [435.63], [71,582],
  [65,831 / 17], [42], [14], [14], [1,145.48], [527,466],
  [131,009 / 19], [40], [10], [13], [1,398.17], [1,070,116],
  [524,497 / 24], [67], [16], [14], [2,087.72], [1,454,179],
)

Counts are per 256 coordinate-only targets. The cold floor is a derived M+S+A diagnostic granting one field operation per failed triple probe and giving away pair-table setup, successful joins, linear algebra, descent and verification; it is not a total attack cost. The raw source is `rust_results.jsonl` and the per-target transcript is `rust_targets.csv`. [pcc:unverified]

#pagebreak()

#image("score_hits.svg", width: 100%)

== Failure term and cost boundary

For `N=c r^(1/6)+o(r^(1/6))` with fixed `c<720^(1/6)`, a uniform full-point source has six-sum support probability at most `C(N,6)/r -> c^6/720 < 1`. The selected-pin score cannot repair a source with no six-sum. On every failed source the specified explicit `2+3` join probes all `C(N-1,3)=Theta(N^3)` triples. Even if each success yields one independent row, `Theta(N)` rows therefore cost `Omega(N^4)=Omega(r^(2/3))`. An implicit five-sum algorithm or genuine multirow generator is not covered by this bound. [pcc:unverified]

The full cold boundary includes base scans and rejects, Legendre/square-root work, kernel and pair-table setup, target scans, score, every failed and successful join, full-point signs and exceptional branches, sparse linear algebra, target descent, verification and live memory. Inversions were expanded into M/S; `I` is separately reported and never charged twice. The candidate data structures use `Theta(N^2)` field elements and pair points. The exhaustive support map is only an offline labeler. The Rust run did not record process RSS. [pcc:unverified]

== Checks and limits

A separate Rust implementation with Euclidean inverses checked all four curve orders, 638 kernel entries, four six-sum support maps, 1,024 target rows, the natural pole, infinity/inverse/doubling, auxiliary 2-torsion and planted controls. Two primary unit tests and one audit test pass; standalone Clippy passes for both sources. The first pole crash and the corrected Python arithmetic run have separate *invalid* records and contribute no result evidence. The Sage launcher failed its runtime-info check; no Sage replay is claimed. No held-out cold DLP, matched Fp-counted rho, best-IC end-to-end comparison, certified rank or security result is claimed. [pcc:unverified]

Exact source and raw hashes, curve tuples, FactorDB fids, prior art, scoped negative ledger and run reports are in #link("REPORT.md")[REPORT.md]. This is toy-only component evidence plus a scoped asymptotic architecture bound. [pcc:unverified]
