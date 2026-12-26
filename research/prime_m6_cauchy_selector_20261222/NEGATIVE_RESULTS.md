# Persistent negative-results ledger

| Mechanism | Exact obstruction | Scope and next exit condition |
|:--|:--|:--|
| Target-coordinate squared-Cauchy first-pin score plus explicit `2+3` five-sum join | For `N=c r^(1/6)+o(r^(1/6))`, fixed `c<720^(1/6)`, `p_any<=C(N,6)/r<1`; every failed source scans `C(N-1,3)=Theta(N³)` triples. `Theta(N)` one-row successes therefore require `Omega(N^4)=Omega(r^(2/3))` cold relation work, before positive setup, LA, descent and verification terms. | This closes only the specified full-scan architecture. Rust toy screen: score/control selected-pin hits `22/22`, `14/14`, `10/13`, `16/14` over 256 matched coordinate-only targets per rung; ranking evidence is inconclusive. An implicit five-sum solver that avoids exhaustive failed scans, or multirow extraction with certified independent rank, must be specified and cold-costed to reopen. No held-out DLP or rho comparison was run. [pcc:unverified] |

The displaced addition-kernel identity is prior work in [PR #3262](https://github.com/isogeny-labs/cryptanalysis/pull/3262), and its validity alone is not an attack. The first pole crash and later Python arithmetic run are retained as invalid records; only the committed Rust run and separate Rust replay support the scoped decision. [pcc:unverified]
