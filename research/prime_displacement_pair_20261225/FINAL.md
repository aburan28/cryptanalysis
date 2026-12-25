# Final cold holdout: second-displacement pair matrix

This is a **toy-only scoped negative** for the explicit batch-inverted rank-four pair-residual extractor. Its second-displacement identity is exact and its generator has rank four on all four frozen 12×12 generic submatrices. The two family-disjoint final output arrays were frozen in commit `7166002c4e` before log recovery. Six full-point six-distinct witnesses occurred among 64 coordinate-only natural targets. A witness did not reveal the target logarithm because factor-base logs were unknown. [pcc:unverified]

| `(p,a,b,r)` | B, pair M | Exact support / eligible | Witnesses / 32 | Median candidate cold `F_p` ops | Median direct 4+2 cold `F_p` ops | Median plain rho `F_p` ops | Median negation rho `F_p` ops |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(20011,17,137,19979)` | 13, 78 | 1692/19952 | 3/32 | 99,401 | 43,631 | 16,295.5 | 119,137 |
| `(40009,18,501,40111)` | 14, 91 | 2945/40082 | 3/32 | 144,828 | 71,581 | 29,248 | 210,327.5 |

The candidate cold total rebuilds its base and pair map, computes every upper-triangle residual using one batch inversion per generic row plus charged exceptional fallbacks, verifies each witness, and invokes charged plain-rho fallback for the log. The direct control rebuilds its full four-sum table and uses the same rho fallback. These are separate algorithm-arm costs on identical Q, including root recovery, rejected base candidates, all inversion M/S, failed cells, collisions and rho restarts. Across the final targets the candidate processed 96,085 generic plus 11 exceptional cells at p=20011, and 131,031 generic plus nine exceptional cells at p=40009. Target generation root costs, 2,090 and 9,901 `F_p` operations for 32 targets, are separately recorded as input preparation. [pcc:unverified]

Both plain and negation-canonical rho independently recovered and verified every target log, 128 log recoveries total. Candidate medians exceeded both the matched direct 4+2 arm and plain rho on each curve. The final run took 2.26 seconds and peaked at 24,330,240 bytes RSS, below the frozen caps without censoring. Pair-map retained bytes, row scratch, direct-table bytes and scalar-field counts are in the raw records. [pcc:unverified]

An independent affine-group audit reconstructed base points, pair labels, six-sum support, natural target law and every generic matrix identity over 320 development/final rows. It matched all 256 development rows, 64 frozen rows, 64 final rows, six witnesses and 128 rho logs. Six directed tests cover generic rank-four reconstruction, root/batch inversion, infinity, inverse, doubling, 2-torsion, wrong signs, multimap collisions and out-of-base target uniqueness. Development, freeze and final JSON/JSONL replayed byte-identically. These are implementation checks, not a PCC signed verification. [pcc:unverified]

The full upper-triangle bridge has a `Theta(B^4)` per-query output term and an optimistic `Omega(r^(5/6))` B-row cost even granting free certified rank, sparse linear algebra and descent; see `NEGATIVE_RESULTS.md`. The low-displacement identity may still help an **implicit** exact sparse 3SUM solver, which was not constructed here. No advantage over direct quotient-Horner/resultant, current IC or rho is claimed. [pcc:unverified]

FactorDB p/r fids `20011,19979,40009,40111` each had status `P` on 2026-12-25 UTC. Exact counted group order and r≠p establish ordinary nonanomalous toy curves. [pcc:unverified]
