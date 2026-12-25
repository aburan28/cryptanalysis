# Final cold holdout: rational height lifts

This is a **scoped negative, toy-only** for the frozen polynomial-height rational-lift routine. The family-disjoint final panel was untouched until the development source and decision were committed. No growing-size attack exponent is inferred. [pcc:unverified]

| `(p,a,b,r)` | Base B/N | Useful / targets | Median candidate cold `F_p` + integer ops | Median plain rho `F_p` ops | Median negation rho `F_p` ops |
|---|---:|---:|---:|---:|---:|
| `(20011,42,55,19979)` | 0/11 | 0/32 | 19128.5 + 160050 | 18814.5 | 168190 |
| `(40009,51,71,40111)` | 1/13 | 0/32 | 29097.5 + 343882 | 28663.5 | 159888 |

The explicit rational-point census found B=0 and B=1, so no six-summand row or factor-base rank is possible. All 64 target lift tests failed; a failed target test is a scoped non-relation, not an ECDLP failure. Candidate cold totals include exhaustive base setup, target test, charged empty witness search and plain-rho fallback; the displayed integer operations are additional. Both rho arms independently recovered and verified all 64 natural target logs (128 recoveries). Target selection and generator-root costs are recorded separately in raw rows and summaries; adding them increases all arms and does not alter the negative decision. [pcc:unverified]

The test had zero relation yield on finals, so `cost_per_trial/p_useful · N` is infinite/undefined there. Development exact useful rates were `12/4278`, `15/8758`, `15/10072`, and its optimistic N-row floors already exceeded the cube-root target. End-to-end rank, linear algebra and descent cannot be measured when B<N; they are not assigned zero cost in an attack claim. Peak final RSS was 26,935,296 bytes (128 MiB cap); final run elapsed 2.96 s, no censoring. [pcc:unverified]

Independent audit re-enumerated bases and all 23,108 development coordinate rows, verified the final target law and 128 rho logs, and found zero final witnesses. Four directed controls cover nonintegral lifts, integer roots/gcd, collisions/inverses/infinity, 2-torsion and wrong sign. The source refactor replay matched all five frozen development/final files byte for byte. This is an independent implementation check, not a PCC signed verification. [pcc:unverified]

FactorDB rechecked 2026-12-24 UTC: final p/r fids `20011,19979,40009,40111`, status `P` each. Full group-order and nonsingularity checks establish ordinary nonanomalous toy curves. [pcc:unverified]
