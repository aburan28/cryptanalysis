# Growing-depth secant-tree rank closure — negative-results ledger

Recorded 2026-12-24 UTC. Classification: **scoped negative** for the explicit depth-four fixed and closure-aware policies; toy-only component evidence. All claims remain [pcc:unverified].

## Mechanism, row semantics and exact failure term

A line through a full point `P` cuts the Weierstrass cubic in two residual full points `R,S` with `P+R+S=O`, including multiplicity on tangent branches. The harness grows a breadth-first tree from each arbitrary coordinate-only source point, using either the first rational split in a depth-rotated slope list or the best of seven slopes by existing factor-base/tree-point reuse. It stores the **actual full-point coefficient vector** for each chord, with repeated points contributing coefficients 2 or 3. No x-only row, orbit, torsion column, unit scaling, isogeny map, or unverified native-rank comparison across different column spaces is used. A target is counted useful only if its unit column lies in the exact `F_r` span of chord rows plus factor-base unit columns. Internal chord identities alone do not count as target relations. [pcc:unverified]

For any collision-free tree with `t` successful expansions and no base hit, the `t` chord rows have rank at most `t` on `1+2t` new point columns. The unresolved dimension is at least `t+1`, and the target log is not fixed by those rows. This is an exact conditional rank obstruction, not a random-curve assertion. Under this explicit one-useful-row-per-successful-uniform-source interface, a base of `B=Theta(r^(1/3))`, `t` charged expansions per source and success probability `p_rel` require at least `Omega(B t/p_rel)` primitive field operations **before** root recovery, sparse linear algebra, descent or verification. Because `p_rel≤1`, a growing `t=r^alpha` with any fixed `alpha>0` cannot give `O(r^(1/3+o(1)))` cold total; `t=Omega(r^(1/6))` already reaches the `Omega(r^(1/2))` rho scale, and `t=Theta(B)` costs `Omega(r^(2/3))` even with perfect yield. This does not rule out a polylogarithmic-depth tree with new algebraic closure, multiple independent useful rows per source, or another implicit solver. [pcc:unverified]

At depth one, a target closing through two known base points must equal the negative of their sum, so at most `B²` full target points can close by that route. For a uniform out-of-base target the coverage cap is `B²/(r-1-B)=O(r^(-1/3))` at `B=Theta(r^(1/3))`, even before restricting to seven slopes. Tangent/collision branches are tracked separately. This is a depth-one support bound, not a bound for arbitrary depth. [pcc:unverified]

## Frozen method and observed toy census

The initial protocol was pushed at `f2abda05e2`. A one-target pilot found that always retrying horizontal slope zero recycled the same fiber; the depth-rotated, incoming-slope-excluding method was frozen at `d45ba9fc17` before the full census. A first full run exceeded the 128 MiB memory cap while accumulating JSON rows (170,246,144-byte maximum RSS); it is invalid as a capped result. Streaming raw JSONL while retaining only counters was frozen at `0d57fea431`, before the valid rerun. After the valid first-policy census, the seven-slope closure-aware policy was predeclared at `1e67662ef7` as **post-result exploratory**, with no preregistered performance inference. Inputs, target population and depth limits stayed fixed. [pcc:unverified]

The first published census incorrectly included the preselected holdout in development measurements. Its holdout claim is invalid. The corrected source and both reruns exclude that point from each curve's development population; the sealed coordinates and target selection did not change. Each corrected arm censused every other nonidentity, out-of-base full point on the same three ordinary prime-order toy curves. `p_rel` is an exact finite-population fraction, not a growing-size estimate. Each source query is cold: base construction, rejected abscissae, Legendre tests and square roots (including Tonelli-Shanks for `p=5009`), every tested slope, recovered full roots/signs, point checks and exact `F_r` span arithmetic are charged. The corrected raw records retain all 31,912 target/depth observations per policy. [pcc:unverified]

| `p/r` | `B` | out-of-base targets | first depth-4 hits | greedy depth-1 hits | greedy depth-4 hits | first depth-4 mean cold `F_p` A+M+S | greedy depth-4 mean cold `F_p` A+M+S | greedy depth-4 mean `F_r` ops | greedy depth-4 mean unresolved dimension |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1019/1061 | 10 | 1,049 | 0 | 1 | 1 | 2,175 | 5,525 | 455 | 12.93 |
| 2027/1951 | 12 | 1,937 | 0 | 0 | 0 | 2,344 | 5,735 | 587 | 13.59 |
| 5009/5011 | 17 | 4,992 | 0 | 0 | 0 | 3,268 | 7,364 | 694 | 14.45 |

The greedy hit is `Q=(999,207)` on `p=1019`, already at depth one; no extra hit arises at greater depths. The exact development yield there is `p_rel=1/1049`. The optimistic `B*mean_Fp/p_rel` at that depth is 9,702,490 `F_p` operations, plus 1,899,620 projected `F_r` operations, while the other positive-yield cells only grow cost and every zero-yield cell has an undefined/infinite empirical cost-per-relation. Those projections grant one useful independent row per success and free global relation-matrix elimination; they are not actual solve costs or security-size estimates. The first and greedy arms have different native tree columns, so their mean row ranks are **not** called common rank. [pcc:unverified]

An independent affine-law audit rebuilt the one positive chord, checked `P+R+S=O`, recovered `log_G(Q)=920` after the candidate output was content-addressed, and verified `[920]G=Q`. Its explicit cold `r`-entry base-log table cost 27,538 counted `F_p` operations and 1,061 point entries; same-target plain and negation-canonical rho both recovered 920, with the cheaper plain walk costing 1,847 counted `F_p` operations. The hit is a **toy correctness control**, not an IC speedup. All three separate held-out coordinate-only targets were recovered cold by both rho arms for each policy; every secant arm used a charged rho fallback because none of those held-out target columns closed. [pcc:unverified]

## Evidence, accounting and replay

Corrected source SHA-256: `f1a92a2168fb872c0663b61401bccd5370c76681384d041c96e77d86ea336a8a`. Independent audit source SHA-256: `dfff5b8f91b38c5ba9c07423e033df40a8a0561a6094956ef78e763f1888e345`. The six corrected GCS content-addressed objects, all downloaded and byte-matched, are under `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/<first-two-hex>/<digest>`:

| Evidence | SHA-256 digest |
| --- | --- |
| first summary JSON | `19833a92d44ca56d1a86308027a03be63f0bb24508cc6ad5eb04390dd054a148` |
| greedy summary JSON | `88df364359b7a91b7df1b5f407b24927c65f1964f9dda97af9fc588d7ac49b8e` |
| first raw JSONL gzip | `0b3436ddbb2c2886a02ed0e637febab2868fd1059eebb308d74233ea431494e1` |
| greedy raw JSONL gzip | `4cd8f022101d16f89edc76958ef4cee43254259a36565a2bb9aea50c2980cf03` |
| first independent audit | `b68ee73e18040a74b6e6265a3a1ce9a47e9129f4d3bf23984fd104afc233264d` |
| greedy independent audit | `9bd0de54c733c55495948299cfadc17ab67d3b3d866e3d9102d7b85b77e554df` |

Two same-source corrected reruns reproduced both summaries and raw JSONL streams byte for byte. Independent audits reproduced the target counts and checked that neither raw stream contains a held-out coordinate. The corrected first and greedy processes peaked at 22,872,064 and 22,757,376 bytes RSS, below the 128 MiB cap. Candidate point/row storage is `O(B+t)` for tree generation; the exact toy span tester uses up to `O((B+t)^2)` dense `F_r` coefficient memory. The full-target census and 12 MiB raw file per arm are analyst measurement artifacts, not amortized attack preprocessing. The candidate does not build a production sparse relation matrix, base-log solve or general target descent. Setting their costs to zero in the optimistic collection bound favors the mechanism; the positive-hit cold toy base-log table and every fallback are separately charged. [pcc:unverified]

Directed tests cover infinity, inverse and vertical branches, repeated abscissa, tangent/discriminant zero, all-equal triple, 2-torsion, wrong sign, target coincident with base (excluded by law), full-point column multiplicity, rank-span mutation and greedily tested unused roots. No isogeny, automorphism or multimap branch exists in this evaluator. FactorDB p/r records fetched before the screen and again 2026-12-24 UTC: fids 1019, 1061, 2027, 1951, 5009, 5011 all status `P`; the harness independently counts each curve group order. The result is toy-only and does not extrapolate to cryptographic sizes. [pcc:unverified]
