# Memory-bounded 3+3 collision tree for six-summand relations

**Classification:** exact natural-source component census, toy-only Fp-counted gate, and a scoped negative for an oblivious sampled triple collision tree. The [frozen protocol](PROTOCOL.md), [seed manifest](seed_manifest.json), [harness](harness.py), [raw rows](results.jsonl), [separate Sage replay](sage_audit.jsonl), [PDF figure](REPORT.pdf), [negative ledger](NEGATIVE_RESULTS.md), [run report](reports/run-20261222T0700Z/RUN.md) and [benchmark record](../../benchmarks/records/20261222-prime-m6-streaming-tree-gate.json) pin the evidence. A Q-adaptive implicit membership circuit remains open. [pcc:unverified]

## Mechanism and exact natural yield

The left and right sides each retain K=floor(r^(1/3)) public-seed-selected unordered triples of distinct factor-base labels. A query Q is supplied by coordinates only. For each right triple T, the circuit looks up the full point Q-T in the left table and verifies disjoint labels. Multiple witnesses at one Q count as one source, not multiple independent rows. The source law is uniform over E(Fp) outside O and the N base points, so the exact yield is `p_rel=D/(r-1-N)` for D distinct eligible full-point sums of a disjoint left and right triple. No planted witness enters this law. [pcc:unverified]

For any fixed sampled sets, `D<=K^2`, even before rejected overlaps and duplicate sums. Failed queries must scan all K right triples. The optimistic N-success failed-scan floor, granting one Fp operation per candidate and free construction, is `N(1-p_rel)K/p_rel >= N((r-1-N)/K-K)`. For `N=Theta(r^(1/6))`, `K=Theta(r^(1/3))`, the term is `Omega(r^(5/6))`. This is unconditional for this oblivious full-scan architecture and uniform eligible source law. It does not cover a circuit that chooses triples algebraically from Q or evaluates an exact compressed predicate faster than the scan. [pcc:unverified]

## Frozen ordinary prime-field panel

FactorDB returned status P on 2026-12-22 UTC for p fids [4099](https://factordb.com/index.php?id=4099), [65519](https://factordb.com/index.php?id=65519), [131071](https://factordb.com/index.php?id=131071), [524287](https://factordb.com/index.php?id=524287), r fids [4073](https://factordb.com/index.php?id=4073), [65831](https://factordb.com/index.php?id=65831), [131009](https://factordb.com/index.php?id=131009), [524497](https://factordb.com/index.php?id=524497). The separate Sage replay checked each curve order equals r and each curve is ordinary. The deterministic toy N=20,24,28,30 exceeds a unit-multiplier r^(1/6); no exponent is fitted from these rows. [pcc:unverified]

| r | N | K | disjoint raw pairs | D | exact p_rel | optimistic failed Fp / sqrt(r) | build Fp M+S+A | fixed failed query Fp |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 20 | 15 | 138 | 133 | 0.03282 | 138.5 | 1,395 | 345 |
| 65,831 | 24 | 40 | 1,060 | 1,053 | 0.01600 | 230.1 | 6,120 | 1,520 |
| 131,009 | 28 | 50 | 1,782 | 1,772 | 0.01353 | 282.0 | 8,250 | 2,050 |
| 524,497 | 30 | 80 | 4,646 | 4,605 | 0.00878 | 374.1 | 14,480 | 3,600 |

All four fixed upper-half coordinate-only targets were misses and triggered the complete right scan. The measured query Fp counts include field inversion exponentiation once; 21.3-23.0 MB peak Python RSS is reported in raw rows, not claimed as minimum table memory. The lower-bound column grants free construction, base scan, relation-source generation, failed x scans, hash and memory work, sign/disjoint verification, relation rank, sparse linear algebra, descent and final DLP verification. The measured construction and query columns are component receipts, not an exact attack cost or a comparison with rho operations. [pcc:unverified]

The full-point table rejects x-only wrong-sign positives: 133, 1,037, 1,748, 4,557 eligible full-group points across the four rungs would falsely pass an x-only support predicate. The fixed first-rung Q had an x-only match but no full-point witness. The harness checks infinity, opposite-x cancellation, duplicate labels and coincident-target exclusions; Sage independently recomputed all four orders, selected triple digests, disjoint full-point support, x support, p_rel and fixed query result. This is a separate group-law implementation, not a signed PCC verification. [pcc:unverified]

## Decision and next mechanism

The favorable cost gate already exceeds the rho square-root scale on every toy rung and has an asymptotic `r^(5/6)` failure term inside the specified memory-bounded tree. Solver plumbing was therefore not built. There is no cold arbitrary-target logarithm solve or matched same-target automorphism-aware rho, best direct quotient-Horner or IC comparison, so no end-to-end attack-performance claim. The next discriminating route is a Q-adaptive implicit five-sum circuit whose setup, query and peak memory all stay within `r^(1/3+o(1))` while preserving full-point signs and independently useful rows. [pcc:unverified]
