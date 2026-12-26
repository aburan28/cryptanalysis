# Persistent negative-results ledger

## 2026-12-21: explicit L(7O) triple-wedge lists

- **Mechanism:** materialize 35 three-minors for every ordered triple in each of two N-point-list triples; contract with four-minors of the right triple and `-Q` to test six-summand relations.
- **Exact obstruction:** `2N³` feature vectors and `70N³` field elements, giving `Omega(N³)=Omega(r^(1/2))` cold time and `Omega(N³ log r)` bits at `N=Theta(r^(1/6))`. Exhaustive 35-term incidence over six lists is `Theta(N⁶)=Theta(r)` tests per target. The measured source uses `630N³+18N` M before queries and 175 M per incidence.
- **Yield:** complete direct enumeration found 101, 71, 125, 63 relations over 64 coordinate-only targets on four toy prime-order ordinary curves, respectively; empirical `p_rel` was about `1/r` and is descriptive for the frozen x-scan law.
- **Verification:** independent Sage 3+3 replay and full-point/determinant check reproduced all 360 relations. No held-out cold logarithm or matched rho was run, so there is no end-to-end performance claim.
- **Scope:** falsifies this explicit list-and-dot implementation as the missing cube-root oracle. Does not bound implicit contraction, algebraic sparse-search methods, or general curves from toy observations.
