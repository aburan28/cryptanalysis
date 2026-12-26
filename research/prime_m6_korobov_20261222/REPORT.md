# Korobov rank-one relation-source collapse

## Decision

The origin-anchored rank-one lattice `(a_i,b_i)=(i,zi mod r)` cannot yield a target-log equation through factor-base cancellation on a nontrap ordinary prime-order curve. It changes relation-source ordering but leaves every target coefficient proportional to the generator coefficient. This is a **scoped negative for the H051-style origin-anchored prime-field adaptation**, not a negative result for affine-offset walks or adaptive two-dimensional schedules. [pcc:unverified]

Let `Q=[d]G`, `H=G+[z]Q`, and let each full-point six-distinct positive-sign row satisfy `[a_i]G+[b_i]Q=sum_j n_ij B_j`. For any dependency `c` with `sum_i c_i n_ij=0` in every common factor-base column, set `A=sum_i c_i a_i`, `B=sum_i c_i b_i`. Then `B=zA` and the replayed group equations imply `[A]H=O`. Since r is prime, `H != O` implies `A=B=0`. The dependency therefore has no nonzero Q coefficient from which to recover d. This is exact algebra; it does not rely on matrix-rank numerics or a random-row model. [pcc:unverified]

The exception `H=O` gives `d=-z^-1 mod r` immediately. For fixed nonzero Q and uniform nonzero z, it occurs with exact probability `1/(r-1)`. Looking for it by testing z values takes `Theta(r)` expected group additions even with the recurrence `H(z+1)=H(z)+Q`, above rho. The frozen z=2 was nontrap on all four toys. The independently recovered target logs are 2,984, 6,531, 11,451 and 233,849; the corresponding post-reveal trap z values are 1,137, 23,123, 63,039 and 92,869. No target log was available to the candidate before its output-root freeze. [pcc:unverified]

## Frozen cold component test

The [protocol](PROTOCOL.md) and [candidate harness](harness.py) were pushed before outcomes. It built the first N out-of-G even-y full-point base, selected Q by descending x from coordinates only, charged rejected x tests, Legendre tests, square roots, every six-subset table addition, H setup, and 1,024 walk transitions. The exact geometric source law is uniform over the r group points when the starting index is uniform and H is nonzero; thus `p_rel=|6B|/r`, independent of the fixed z. Inversion exponentiation is included once in M/S; I is an informational count. The candidate's raw root was frozen as SHA-256 `aa40e7d8af84ee686817005be9e1e8a18d86af75afbd4bb6c4ddbc10e936b322` at `2026-12-22T11:36:51Z`, before either rho control ran. [pcc:unverified]

| r | N | exact geometric `p_rel` | six-subset visits | cold table + source setup Fp ops | mean walk Fp ops/test | hits in first 1,024 | optimistic `(cost/p_rel)*N` Fp ops |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 11 | 452/4,073 | 462 | 21,705 | 22.98 | 111 | 2,277.9 |
| 65,831 | 17 | 11,510/65,831 | 12,376 | 706,536 | 37.97 | 176 | 3,691.4 |
| 131,009 | 19 | 24,483/131,009 | 27,132 | 1,590,319 | 40.96 | 181 | 4,164.7 |
| 524,497 | 24 | 117,202/524,497 | 134,596 | 7,971,270 | 44.96 | 252 | 4,828.8 |

Those quotients use **geometric hits** and optimistically grant one relation per hit. They remain 35.7, 14.4, 11.5 and 6.7 times `sqrt(r)` on this toy panel, but the empirical ratio is not an asymptotic trend estimate. The one-time explicit table setup makes the charged cold N-hit totals 23,983, 710,227, 1,594,484 and 7,976,099 Fp operations, respectively. More decisively, the probability of a *target-log-bearing dependency* from the origin-anchored rows is exactly zero for nontrap H, so its useful-relation cost quotient is infinite regardless of geometric `p_rel`. The full table has `C(N,6)=Theta(N^6)=Theta(r)` candidate visits at `N=Theta(r^(1/6))`; it cannot serve as a cube-root cold oracle even if the row algebra were repaired. [pcc:unverified]

The affine-offset repair `(a_i,b_i)=(a0+i,b0+zi)` removes the exact coefficient-line obstruction only if the offset vector is independent of `(1,z)`. Its source points obey `R_i=R0+[i]H`, exactly an ordinary affine stride walk. This identity offers no cost advantage over a matched no-replacement stride walk; no separate offset rank or end-to-end gain is claimed. [pcc:unverified]

## Held-out correctness and limits

Two independent-seed, same-target negation-aware rho controls recovered all four coordinate-only Q logs from cold start and verified `[d]G=Q`. The first control had 92 and 83 short-cycle collisions on the middle rungs; its raw [rho.json](rho.json) is retained. A [dated correction](CORRECTION_PROTOCOL.md) froze a salted 32-way partition before its outcomes; [rho-v2.json](rho-v2.json) records 177, 1,734, 59 and 80 walk steps and 133,266, 2,167,352, 67,889 and 247,052 underlying Fp operations, including setup, restarts and verification. The v1 counts are 40,621, 2,823,185, 2,934,563 and 294,327. Neither arm's one-run cost is a statistical speed estimate; both are matched correctness controls for this failed candidate. [pcc:unverified]

An [independent direct-law audit](audit.py) recomputed each curve order, ordinary trace, full six-subset support set, 1,024 walk equations, both rho collision equations and verified scalars, and the trap z after reveal. Its [receipt](audit.json) passed all four rungs. The candidate [raw output](candidate.json.gz), [freeze](candidate-freeze.json), and both rho receipts are committed. The process peak RSS in the candidate run reached 63.6 MB on the largest toy rung; no growing-size memory claim follows. FactorDB returned status P, with fid equal to the integer, for all p/r values at `2026-12-22T11:32:35Z` and again at `2026-12-22T11:42:05Z`. [pcc:unverified]

A deterministic [repeat](candidate-repeat.json.gz) matched every discrete support, operation count, walk hit and source coordinate. Its timed [command receipt](repeat-command.json) is the benchmark command record; it is a repeatability check, not an independent replicate or a performance claim. [pcc:unverified]

There is no full six-summand implicit oracle, certified common relation rank, target descent or end-to-end candidate logarithm solve. The toy panel reuses curve families and has one instance per rung; it supplies no growing-size security inference. A positive route needs noncollinear source coefficients, a sub-`r^(1/2)` complete cold decomposition cost, rank-certified rows, family-disjoint held-out logs and matched strongest rho and IC baselines. [pcc:unverified]

Prior art is the [H051 handbook lead](../../research/handbook-ff-ic-ideas-20261103/IDEAS.md) and [exact six-sum support study](https://github.com/isogeny-labs/cryptanalysis/pull/3307). H051's claimed duplicate reduction does not prove target-log recoverability. [pcc:unverified]
