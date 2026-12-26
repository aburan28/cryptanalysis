# RR Gram determinant is not a six-sum detector

## Decision and exact failure

The target-conditioned `6 x N` Riemann–Roch evaluation matrix does contain the six-summand relation in its **individual six-column minors**. Its near-linear Gram determinant does not detect whether any such minor vanishes. This is a **scoped negative for the Cauchy–Binet Gram contraction**, not a lower bound for all implicit six-sum oracles. [pcc:unverified]

For `L(7O)` with basis `(1,x,y,x^2,xy,x^3,x^2y)`, impose vanishing at `R=-T` and evaluate the remaining six-dimensional space at distinct base points. If `R=B_j`, use a local first derivative in that column; if `R=O`, use the `L(6O)` basis. Genus-one Riemann–Roch and `Pic^0(E)=E` give `det H_{R,S}=0` iff `R+sum_{j in S}B_j=O` for each six-set S, including these multiplicity and infinity branches. The proposed `g_R=det(H_R H_R^T)` takes `O(N)` Fp work, but Cauchy–Binet yields `g_R=sum_{|S|=6}(det H_{R,S})^2`. A genuine relation removes one zero summand; other nonzero minors remain. A detector that returns only when `g_R=0` is therefore incomplete. [pcc:unverified]

One exact counterexample suffices: on the first r=4,073 control, a valid six-point sum has minor determinant zero and Gram determinant nonzero. The independent audit also supplies projective-infinity and coincident 2-torsion counterexamples on the separate ordinary, nonspecial `p=101`, `#E=96` branch curve. It verifies a full Cauchy–Binet sum on the first rung. At N=6, Gram equals the square of the single minor and is exact, but the six-sum support has at most one point, so a uniform source takes `Omega(r)` attempts. For `N=Theta(r^(1/6))`, repairing this detector by explicitly testing all maximal minors costs `Theta(C(N,6))=Theta(r)` determinant tests; the existing guarded 3+3 oracle remains the stronger applicable exact baseline at `Theta(N^3)=Theta(r^(1/2))`. Neither supplies `q<=1`. [pcc:unverified]

## Frozen coordinate-input screen

The [protocol](PROTOCOL.md) and [minimal harness](harness.py) were pushed before outcomes. The candidate output root was [frozen](candidate-freeze.json) at `2026-12-22T12:15:20.749610+00:00`, uncompressed SHA-256 `732f1079b86e45958d238a9e0db2d810c1ad914d72330042ba4fb5efa116e3bc`, before rho ran. Its [raw output](candidate.json.gz) retains all 256 natural source probes per rung. Each Q was chosen from coordinates outside the factor base; no target scalar entered the candidate. The direct six-sum support census is an auditor truth set, not candidate preprocessing. [pcc:unverified]

| r | N | exact full-point support/r | natural true relations/256 | Gram detections/256 | support-derived controls with nonzero Gram/16 | setup Fp ops | mean Fp ops/probe |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 11 | 452/4,073 | 23 | 0 | 15 | 565 | 1,555.4 |
| 65,831 | 17 | 11,510/65,831 | 40 | 0 | 16 | 1,781 | 2,916.0 |
| 131,009 | 19 | 24,483/131,009 | 31 | 0 | 16 | 1,689 | 3,286.5 |
| 524,497 | 24 | 117,202/524,497 | 64 | 0 | 16 | 2,574 | 4,055.5 |

All 158 naturally encountered true relations were false negatives on this frozen panel; no Gram-zero false positive occurred. That observed recall is not an asymptotic estimate. Since the detector is not a valid complete oracle, its measured `cost_per_trial/p_useful` has no finite certified value; on this panel the useful-detection count is zero. The direct fallback's `Theta(r)` candidate visits and the guarded 3+3 baseline's `Theta(r^(1/2))` setup are the scoped asymptotic failures. The Fp ledger charges base and target selection, rejected x tests, Legendre tests, square roots, source scalar multiplications, matrix construction, Gram products, determinant pivot inversions and every failed probe; inversion exponentiation is included once in M/S. Peak RSS and exception counters are in the raw output. [pcc:unverified]

## Independent checks and limits

The [separate direct-law audit](audit.py) recomputed all four curve orders, supports and hashes, 1,024 natural source points, complete determinant values and truth labels, the 64 support-derived minor identities, a Cauchy–Binet sum, wrong-sign and duplicate-base controls, the infinity and 2-torsion/coincident branches, and four rho collision equations. Its [receipt](audit.json) passed. The [deterministic repeat](candidate-repeat.json.gz) matched every discrete support, source point, truth label and Fp counter; its [timed command receipt](repeat-command.json) is a repeatability check, not an independent replicate. [pcc:unverified]

The [cold same-target negation-aware rho control](rho.py), run only after the candidate freeze, recovered and verified the four Q logs `2,984`, `6,531`, `11,451`, `233,849`, charging 26,394; 116,913; 546,145; and 6,990,283 underlying Fp operations including setup, restarts, collisions and verification. Its [receipt](rho.json) retains all failures and counts. The candidate produced no end-to-end ECDLP solve; no certified common relation rank, sparse linear algebra or target descent followed this failed detector. These reused toy families support no growing-size performance or security claim. FactorDB returned status `P`, with fid equal to each p/r integer in the panel, on 2026-12-22 at 12:04:29 UTC; the exceptional p=101 had fid 101, status P at 12:13:31 UTC. [pcc:unverified]

A viable replacement for workspace PR #354 still needs an exact non-indexed six-summand oracle with near-linear N cost, independent useful rank, full cold accounting, family-disjoint natural held-out targets and matched strongest direct, IC and rho baselines. This negative does not establish such an oracle. [pcc:unverified]
