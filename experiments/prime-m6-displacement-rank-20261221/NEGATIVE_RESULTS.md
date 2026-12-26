# Negative-results ledger: membership displacement operators

Entry `m6-membership-diagonal-and-shift-displacement`, 2026-12-21 UTC. This is a scoped toy component test following [PR #3217](https://github.com/isogeny-labs/cryptanalysis/pull/3217), not a cold ECDLP solver. The protocol was committed in `3b7780b29b`, corrected before outcomes in `5831e75301`, and the source committed in `ff23e6846c`. The one benchmark run is `raw.txt`; `baseline-corrected.txt` is the SHA-pinned prior panel. `verify_replay.py` independently recomputes all 192 pairs of displacement ranks from the published target coordinates and verifies every prior output field [pcc:unverified].

For `R_i=Q-P_i=(u_i,v_i)`, base point `P_j=(x_j,y_j)`, and the exact homogenized x-membership matrix `H_ij=∏_k(N_ij-x_kD_ij)` from PR #3217, test `C=diag(u)H-Hdiag(x)` and `T=H-ZHZᵀ`, where `Z` is the one-step lower shift in the fixed base order. An ordinary full-rank matrix can have low-rank Cauchy or Toeplitz displacement, so these are distinct compression mechanisms from ordinary separable rank. Every H zero receives a signed full-point check; every accepted three-summand equality is independently re-summed. An infinity row is dispatched by group law rather than treated as a rational formula [pcc:unverified].

| r | B | x start | exact signed hits / pair tests | rank H | rank C | rank T | optimistic H-only B-hit M+S proxy | direct B-hit M+S proxy |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 2621 | 14 | 0 | 24 / 6272 | 14 | 14 | 14 | 123735 | 75595 |
| 2621 | 14 | p/3 | 27 / 6272 | 14 | 14 | 14 | 109916 | 67050 |
| 33547 | 33 | 0 | 18 / 34848 | 33 | 33 | 33 | 4529791 | 1779843 |
| 33547 | 33 | p/3 | 45 / 34848 | 33 | 33 | 33 | 1814526 | 713956 |
| 63647 | 40 | 0 | 52 / 51200 | 40 | 40 | 40 | 3344237 | 1215438 |
| 63647 | 40 | p/3 | 33 / 51200 | 40 | 40 | 40 | 5265576 | 1912124 |

Both `rank(C)` and `rank(T)` equal B on **every** one of 192 target/base cells; no exceptions were averaged away. The original 201 raw rows were reproduced field-for-field under projection. The independent Python replay recomputed the two matrices and ranks for every target. The benchmark raw SHA-256 is `61a1bbefd27a4140b3df46d7435255ec0bddbaa1a7a6a8d4b8de76d0c5e9b867`, the prior raw SHA-256 is `cfddff51102a0b109e80df1eb004c0199c38deb5d5698fb450e259d91d9d8b7f`, and the Rust source SHA-256 is `d1bcd9aa3ff1e2696413eb2afb4f800b095a7a925ba5686278bcd05573a9e08c`. Peak process RSS was 2,457,600 bytes [pcc:unverified].

For each arm, `p_rel=hits/(32B²)` is the measured signed-hit fraction per ordered pair probe. The table's optimistic proxy is `base_setup+B*(total_H_query_M+S+verification_M+S)/hits`, equivalently `base_setup+(cost_per_probe/p_rel)*B` for the 32-target panel. It directly implements the pre-specified square-root screen; every value is far above `sqrt(r)` (about 51, 183 and 252 on the three rungs), even before displacement construction or rank certification [pcc:unverified].

**Exact implementation failure term.** The explicit H construction still performs at least `(2B-1)B² = Omega(B³) = Omega(r)` field multiplications per out-of-base target when `B³ >= r`; building C alone adds exactly `B²` multiplications and `B²` subtractions, while building T alone adds `(B-1)²` subtractions. Both builds were measured diagnostically; a candidate would choose one. A standard rank-factorization generator for either displacement uses `2Bρ=2B²=Omega(r^(2/3))` field words here, versus B² for H itself, so neither specified operator compresses this panel. Diagnostic Gaussian ranks additionally cost field arithmetic and are reported separately, never credited to the query. Even the optimistic H-only B-hit proxy loses to direct group-add on all six rows; either displacement build raises cost. Its relation-hit denominator is optimistic because hits need not be independent logarithm rows; factor-log recovery, sparse linear algebra, target descent, final verification, and matched rho are absent. Thus no end-to-end ECDLP performance claim follows [pcc:unverified].

This excludes fixed-rank generators for **these two displacement operators on these toy instances**. It does not exclude different operators, row/column transforms, implicit generators, alternative bases, or any general-curve algorithm. The next mechanism must give a subquadratic non-indexed exact membership or relation query without constructing H and must retain natural arbitrary-target yield [pcc:unverified].

FactorDB API returned status `P` for field/order fids 127, 2579, 2621, 33647, 33547, 63211 and 63647, checked before the work and again before this report on 2026-12-21 UTC.
