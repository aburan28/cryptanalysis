# Frozen modular small-root pinning screen

## Mechanism and prior-art boundary

Try Coppersmith-style bounded roots of the prime-field Semaev equation for
six factor-base abscissae and one coordinate-only target. A five-pin
specialization has one free abscissa and a four-pin specialization has two;
the latter is a bivariate `S_3` after the signed pinned sum is evaluated.
The strongest fully explicit recovery control for the two remaining labels
is a precomputed two-sum point table. It is more useful than a lattice for
this toy screen because it returns signed full-point witnesses. Test both
orientations of the four-plus-two join: enumerate four-pin residuals against
the pair table, and enumerate pair residuals against a materialized four-sum
table. Compare a guarded three-plus-three table with identical points,
sources, label-disjointness and full-point verification. No synthetic root
oracle is inserted. [pcc:unverified]

At `N=Theta(r^(1/6))`, explicit four-pin enumeration costs `Theta(N^4)`
per source before root recovery. A four-sum table costs `Theta(N^4)` cold
setup and space even if pair queries are cheap. If `Theta(N)` independent
relations require `Theta(N)` natural sources, either explicit orientation
has an `Omega(N^4)=Omega(r^(2/3))` cold floor. Pinning two points still
costs `Omega(N^3)=Omega(r^(1/2))` across `Theta(N)` sources, so a cube-root
route must leave at least five of six base points free or use a genuinely
batched structure. The theorem is scoped to explicit pinning, not to all
multivariate Coppersmith lattices. [pcc:unverified]

## Frozen public panel and inputs

Use four previously audited ordinary full-prime-order toy curves
`(p,a,b,r,G,N)`:
`(4099,3368,1303,4073,(2,1636),11)`,
`(65519,35217,65113,65831,(0,23000),17)`,
`(131071,35095,108302,131009,(1,58832),19)`,
`(524287,45093,323012,524497,(0,415214),24)`.
FactorDB returned `P` with fid equal to each p/r integer at
`2026-12-22T13:12:17Z`; recheck before reporting. This reuses curve
families and is only a component diagnostic. [pcc:unverified]

Build the factor base from the first N distinct liftable x values in
ascending order, using the even-y root, skipping G and its negative. Charge
every rejected x and Legendre/sqrt exponentiation. Select Q by SHA-256
full-word rejection using domain `prime-m6-small-roots/1/Q/{r}/{nonce}`;
require x(Q) above every base abscissa and Q outside {G,-G}. The candidate
receives only Q coordinates. For each `i=0..15`, choose a nonzero public
`u_i` by domain `prime-m6-small-roots/1/source/{r}/{i}/{nonce}` and take
`T_i=Q+[u_i]G`, resampling only identity. The same 16 sources go to every
arm. No target logarithm is supplied to the candidate. [pcc:unverified]

## Endpoint, costs and stopping rule

Primary diagnostic: full-point relation hits per 16 sources and counted
`Fp` M+S+A per source for explicit pin-four, materialized 4+2 and guarded
3+3. Record `p_rel=hits/16`; if zero, the optimistic
`setup+(mean_source+mean_query)/p_rel*(N+1)` projection is undefined, not
zero. This projection assumes independent future rows and is not a rank or
DLP estimate. Count base selection, rejected candidates, pair/triple/quad
setup, all failed probes, M/S/A/I, Legendre and square roots, inversion
exponentiation once, label collisions, exceptional group-law branches,
verification, wall time and peak memory. Stop before solver plumbing if the
best four-plus-two cold cost and its asymptotic floor cannot beat the direct
three-plus-three control. Preserve every source, hit and witness in raw JSON;
freeze output before an independent audit. [pcc:unverified]

No ECDLP performance or security claim is admissible from this component
screen. Such a claim requires fresh family-disjoint arbitrary held-out
targets, cold recovered logs, same-target Fp-counted rho, verified common
rank, sparse linear algebra, descent and full memory accounting. A reused
curve and 16-source panel cannot establish an exponent. [pcc:unverified]
