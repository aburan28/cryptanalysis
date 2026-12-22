# Frozen symmetric CRT spectrum screen

## Mechanism and algebraic semantics

Pin the first factor-base point `P_0` with coefficient +1 and set `R=T-P_0` for a coordinate-only natural source `T`. Let `g(Z)=prod_(i=1)^(N-1)(Z-x(P_i))`. Work in the squarefree, five-distinct-coordinate symmetric sector of `Fp[x_1,...,x_5]/(g(x_1),...,g(x_5))`. By the Chinese remainder theorem this sector is `Fp^M`, `M=C(N-1,5)`, indexed by unordered five-subsets of labels other than the pin. Multiplication by specialized `f_R=S_6(x_1,...,x_5,x(R))` is diagonal there. Its minimal polynomial degree is exactly the number `D` of distinct Fp values of `f_R` on those subsets, including zero if present. This is a statement about this explicit quotient representation; it does not lower-bound all implicit algebraic circuits. [pcc:unverified]

Test whether `D` is much smaller than `M` and whether one source's exact spectrum can be assembled and queried below a square-root cold cost. Count all Fp operations in cached `S_4` construction from `S_3`, every quartic resultant, zero-test, sign/root recovery, base selection, public source generation, and verification. Charge one field word per explicit CRT coordinate and record peak process RSS. Stop before Krylov, LLL, Groebner or full ECDLP plumbing if either the explicit state or exact spectrum-building work already exceeds `O(N^(2+o(1)))` cold cost. A small `D` alone is only a possible component gain; it is not a decomposition oracle or logarithm rank certificate. [pcc:unverified]

## Frozen toy panel and source law

Reuse four previously audited ordinary full-prime-order toy curves `(p,a,b,r,G,N)`:
`(4099,3368,1303,4073,(2,1636),11)`,
`(65519,35217,65113,65831,(0,23000),17)`,
`(131071,35095,108302,131009,(1,58832),19)`,
`(524287,45093,323012,524497,(0,415214),24)`.
FactorDB returned `P`, fid equal to each p/r integer, at `2026-12-22T13:49:24Z`; recheck before reporting. These reused curves are component diagnostics, not a growing-size or family-disjoint performance panel. [pcc:unverified]

Take the first N distinct liftable low-x even-y points, skipping G. Charge rejected x, Legendre and square-root exponentiation. Draw Q from coordinates outside the base using SHA-256 full-word rejection with domain `prime-m6-crt-spectrum/1/Q/{r}/{nonce}`; the candidate receives no Q logarithm. Form 16 sources `T_i=Q+[u_i]G`, with nonzero public `u_i` from `prime-m6-crt-spectrum/1/source/{r}/{i}/{nonce}`; resample identity only. Compute each `R_i=T_i-P_0`; an infinity residual is a counted exceptional branch and is not passed to an x-only polynomial. Use the first finite `R_i` for the exact spectrum. [pcc:unverified]

All five free labels are distinct and different from the pin. Their signs are coefficients `+1/-1` on canonical factor-base columns, not separate columns or independent rows. A zero of x-only `S_6` is only a root candidate: enumerate all 32 sign patterns and verify the full-point equation `P_0+sum sigma_i P_i=T`. Count algebraic-closure roots without Fp signs, wrong signs, repeated abscissae, infinity, proportional/double matches and label collisions separately. Natural relation yield is over distinct full source points, not witness multiplicity. [pcc:unverified]

## Minimal benchmark and falsification rule

For each rung build the exact one-pin signed five-sum support by Gray-code sign enumeration as a **diagnostic only**, charge its Fp operations separately, and compute exact `p_rel` for the public-shift source law from eligible support divided by `r-2`. Run a signed 2+3 full-point lookup on the same 16 sources with all setup, failed probes, sign recovery and full-point checks charged; it is the strongest direct matched control for this pinned source relation. This direct arm is a component reference, not the best entire IC algorithm. Compute `setup+(mean_source+per_test)/p_rel*(N+1)` as an optimistic row-collection screen with no rank claim; zero yield is undefined, not mathematical failure. Record total and per-test Fp M/S/A/I, Legendre, sqrt, full-point exceptions, polynomial degree drops, resultant singularities, zero-eigenvalue count, `D`, cold memory and wall time. [pcc:unverified]

An independent Sage audit after candidate-output freeze must recompute exact Semaev values on sampled subsets, symmetric permutation invariance, zero roots and full-point witnesses; an independent affine audit must reproduce complete signed support and natural hit flags, and a same-Q cold rho control must recover logarithms with underlying Fp arithmetic charged. No candidate target log, sparse linear algebra, common certified rank, descent or end-to-end performance claim is expected from this screen. Freeze protocol and harness before outcomes, freeze output before audit, and enter a failed mechanism with its exact failure term in a persistent negative-results ledger. [pcc:unverified]
