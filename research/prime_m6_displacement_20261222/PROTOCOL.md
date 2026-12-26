# Frozen protocol: quadratic displacement of elliptic addition

Frozen 2026-12-22T05:32:35Z UTC, before running the candidate harness. [pcc:unverified]

## Mechanism and architecture

For ordinary short-Weierstrass `E/Fp: y²=x³+ax+b`, let `K_ij=x(P_i+P_j)` for distinct factor-base abscissae. Test the exact identity

`(x_i-x_j)² K_ij = (x_i²+a)x_j + x_i x_j² + (a x_i+2b) - 2y_i y_j`.

Its right side has four separable terms. The hypothesis is that a compressed pair kernel reduces explicit six-summand lookup. The candidate architecture materializes each unordered triple point once, indexes left triples by full point, and scans right triples per source. Its favorable floor is one curve addition and one key/probe per triple, even granting pair reuse and free matching. The diagonal is checked by tangent doubling and opposite points are excluded from the factor base. This is a full-point six-distinct relation; no x-only quotient, duplicate labels, orbit folding or torsion borrowing is allowed. [pcc:unverified]

## Panel and measurements

Use the four reused coordinate-defined ordinary prime-order toy curves in PANEL.json. For each, take the first N+1 even-y points with x in the low third; discard the first as G and use the next N as the base. Require `[r]G=O`. Enumerate all six-distinct unordered base words and their exact full-point source support `S`; uniform full-group natural source probability is `p_rel=S/r`. No planted source enters the success count. Measure rejected base x candidates, Legendre/square-root work, direct pair-kernel Fp M/S/A/I, displacement reconstruction Fp M/S/A/I, exact identity failures and triple construction Fp M/S/A/I. Report `N*C(N,3)/p_rel` as the optimistic N-row per-source scan count, separately from one-time triple-table setup `C(N,3)` and memory `C(N,3)` entries. Projective, equal-x, infinity and 2-torsion branches are unit controls. [pcc:unverified]

The primary decision is whether the four-term displacement identity is exact and whether its compressed representation gives a six-summand locator with optimistic total below `r^(1/2)` and memory within `r^(1/3+o(1))` at fixed six-summand `N=r^(1/6)`. A merely faster matvec or pair reconstruction does not count as a locator. The explicit triple-table route fails if its mandatory `C(N,3)` setup or `N*C(N,3)/p_rel` probes already exceed that threshold. This is a component and architectural diagnostic, not an end-to-end ECDLP or attack-to-rho claim. Therefore no solver plumbing or performance comparison is authorized from a failed gate. No growing-size exponent is fitted to this toy panel. [pcc:unverified]

## Cost boundary and controls

Cold cost includes symbolic factorization, base construction and rejected x candidates, root/Legendre work, Fp M/S/A/I, pair reconstruction, triple setup and misses, memory, relation rank/LA, target descent and verification. The lower-bound diagnostic grants free costs to all unimplemented downstream stages; it must not be reported as total cost. Inversion exponentiation is already charged to M/S. The strongest direct quotient-Horner, current IC and same-target automorphism-aware rho controls are mandatory before any future attack-performance claim. Planted witnesses, if used at all, are correctness controls only. [pcc:unverified]
