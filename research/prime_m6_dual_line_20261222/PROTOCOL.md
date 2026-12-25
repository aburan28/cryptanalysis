# Frozen dual-line collinearity screen for six-sum relations

## Algebraic mechanism and scope

Partition a six-distinct-label relation into three unordered base pairs.
Let their full-point sums be `A`, `B`, `C`, and target `T`. Then
`A+B+C=T` iff `A`, `B` and `C-T` are collinear on the Weierstrass cubic,
including tangent/vertical/projective exceptions with multiplicity.
The proposed target-conditioned dual-line routine iterates `C`, forms the
slopes of lines from `C-T` to every `A` and `B`, intersects the two slope
sets and verifies each hit by full-point addition and six-label disjointness.
The polynomial-GCD version forms the two degree-`K` products of linear slope
factors and computes a gcd for each `C`; the slope-hash routine is a stronger
explicit comparison for this per-`C` architecture. [pcc:unverified]

At `N=Theta(r^(1/6))`, each pair list has `K=Theta(N^2)` elements. The
literal per-`C` routine makes `Theta(K^2)=Theta(N^4)=Theta(r^(2/3))` slope
tests per source, after `Theta(K)` pair setup. Guarded 3+3 builds
`Theta(N^3)=Theta(r^(1/2))` triples and scans at most that many per source.
The microbenchmark tests whether exceptional structure or early exits change
this explicit comparison; it does not assert a lower bound for unbuilt
implicit batched-incidence algorithms. [pcc:unverified]

## Frozen public panel and source law

Reuse four previously audited ordinary full-prime-order toy curves and the
same coordinate-only `G,Q`, solely for a component screen. The tuples
`(p,a,b,r,G,Q,N)` are `(4099,3368,1303,4073,(2,1636),(4097,1434),11)`,
`(65519,35217,65113,65831,(0,23000),(65516,53336),17)`,
`(131071,35095,108302,131009,(1,58832),(131070,41498),19)`,
`(524287,45093,323012,524497,(0,415214),(524286,479292),24)`.
FactorDB returned `P` with fid equal to each p/r integer at
2026-12-22T12:48:25Z; recheck before reporting. [pcc:unverified]

Choose a **fresh factor base** of N distinct abscissae by SHA-256 domain
`prime-m6-dual/1/base/{r}/{i}/{nonce}` with full-word rejection modulo p,
charged Legendre/sqrt tests, and the even-y sign. Reject Q, G and their
negatives. The public source stream has 32 values per rung:
`T_i=Q+[u_i]G`, with `u_i` from the same domain's `source` child and
full-word rejection modulo r; resample only if T is O. The candidate sees
Q coordinates and public u, never its discrete log. Source generation is
charged identically to both arms. [pcc:unverified]

## Frozen endpoint and controls

The primary component endpoint is full-point relation hit probability
`p_rel` on the same 32 natural sources and the optimistic cold cost
`setup + (mean_source+mean_query)/p_rel * (N+1)` for N+1 requested rows.
This is **not** a rank or DLP-solve estimate. Zero hits yield undefined or
infinite measured cost; no CI containing 1 is equivalence. Count source
generation, rejected base candidates, Legendre/sqrt, pair/triple setup,
all failed slope tests, M/S/A/I (inversion exponentiation once), hash probes,
label collisions, exceptional branches, witness verification, wall time and
peak memory. Freeze raw output before independent direct-law audit. [pcc:unverified]

The direct 3+3 arm uses identical bases, sources, label semantics and full
point checks. The prior same-Q cold negation-aware rho receipt is a correctness
control, not a new held-out performance arm. No positive end-to-end ECDLP
claim is admissible without fresh family-disjoint arbitrary targets, verified
common rank, sparse linear algebra, descent, full cold cost and strongest
direct/IC/rho controls. Planted controls are correctness only. [pcc:unverified]
