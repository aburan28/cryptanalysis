# Quadratic preimage trees for prime-field six-summand factor bases

22 December 2026. **Scoped negative, toy component evidence.** We test whether a low-degree compositional factor-base map can be constructed cheaply from public data on general ordinary prime-field curves. This addresses the root-construction step of a proposed algebraic point-decomposition mechanism, not a complete discrete-log solver. [pcc:unverified]

![The composed-map factor-base and relation pipeline](diagram.svg)

## Construction and exact finite test

Starting from a public root `t0`, a level of `f_j(X)=(X-c_j)^2+d_j` doubles `k` current rational leaves precisely when all `k` values `t-d_j` are nonzero squares. The candidate scans a target-independent affine permutation of `d_j∈Fp`, charges every failed Legendre test, takes exact square roots after a success, and tests 64 final translations for curve-liftable leaves. All leaf points are replayed through the full composition and checked on the original curve. A distinct-label signed 3+3 probe tests eight natural coordinate-only target shifts. See the frozen [protocol](PROTOCOL.md), [harness](harness.py) and [candidate freeze](candidate-freeze.json). [pcc:unverified]

The [candidate output](candidate.json) was frozen at `2026-12-22T15:05:51Z`, SHA-256 `8bebb692bd9cde1ac4559eb190476804f1b0785bccf96c413af6b53e3f2f2e2a`. Afterward, the independent [affine/BSGS audit](audit.py) enumerated every good `d∈Fp` at every level and computed exact six-label signed support by a cyclic bitset DP. The separate [Sage replay](symbolic.py) verified equality between each composed degree-16/32 polynomial and the product over its recorded distinct rational leaves; it checked curve lifts, squarefreeness and wrong maps. Four same-Q cold rho controls recovered the held-out logs. [pcc:unverified]

| `r` | Built depth | Curve base `N` | Final good `d` / `p` | Final trials | Exact `p_rel` | Cold construction Fp | Projected N-row Fp | Cold rho Fp |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4,073 | 4 | 13 | 17 / 4,099 | 31 | 4,071 / 4,071 | 28,445 | 223,857 | 14,370 |
| 65,831 | 5 | 22 | 1 / 65,519 | 39,957 | 65,829 / 65,829 | 2,441,073 | 9,319,651 | 62,544 |
| 131,009 | 5 | 23 | 1 / 131,071 | 32,681 | 131,007 / 131,007 | 2,209,238 | 9,727,275 | 90,400 |
| 524,497 | 5 | 22 | 9 / 524,287 | 26,732 | 524,435 / 524,495 | 2,051,152 | 9,366,771 | 73,932 |

`Fp` is counted M+S+A; inversion exponentiation, Legendre tests and square roots already contribute to those counts, while `I` is tracked separately. The N-row figure is the frozen diagnostic `(cold Fp for all eight sources / 8 / exact p_rel)*N`, granting independent rank. It also charges table setup, source generation, failed construction and verification. The explicit signed 3+3 arm is the current relation-generation control, not a DLP solver; the rho arm solves the same Q from cold start. All eight natural sources hit on each toy rung, so relation yield did not repair the construction/query cost. Peak measured RSS was 23–28 MB. No sparse LA, target descent, family-disjoint holdout, or growing-size attack claim follows. [pcc:unverified]

For current leaves `T`, the exact eligible shift count is `M(T)=Σ_(d∈Fp) ∏_(t∈T) 1[χ(t-d)=1]`. On the three depth-five rungs, `k=16` at the final split and `M=1,1,9`, near the heuristic `p/2^16` scale. **Independence of quadratic characters is not proved here.** Conditional on that model, a final split of `k=Theta(N)` would require `2^Theta(N)` rejected shifts and break any polynomial cold bound at `N=Theta(r^(1/6))`. The direct 3+3 fallback already costs `Theta(N^3)` setup/space, matching the known square-root exponent. These terms falsify this explicit construction-plus-fallback path, not all compositional maps or a still-unbuilt algebraic solver for their constraints. See the [negative ledger](NEGATIVE_RESULTS.md). [pcc:unverified]

Exceptional controls included zero radicands, repeated preimage branches, wrong map parameters, group inverse/doubling/identity, a rational 2-torsion point, source coincidence rejection, sign flips and disjoint-label checks. Formal composition remained monic and squarefree on all four frozen panels; no projective-infinity root appeared. Multi-witness sums and proportional relation rows were not promoted to independent rank. [pcc:unverified]

A search of the sparse repository checkout found no canonical graph for this particular construction, so the explanatory diagram is local to this report. Prior art: [Petit et al., algebraic approaches to prime-field ECDLP](https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf), which proposes composed low-degree factor-base maps with special smooth or auxiliary-curve constructions; this screen tests a distinct adaptive quadratic shift construction without those assumptions. [pcc:unverified]
