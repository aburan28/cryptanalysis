# Frozen protocol: random Riemann–Roch function sampling

Frozen 2026-12-22T05:56:30Z UTC before the harness or any candidate output. [pcc:unverified]

## Candidate and exact yield law

For `E: y²=x³+ax+b`, use `L(7O)` with ordered basis `1,x,y,x²,xy,x³,x²y`. For a coordinate-only full-point source Q outside the factor base, put `R=-Q`. Sample six coefficients `c_1,...,c_6` uniformly in Fp, excluding the all-zero vector, and set `c_0=-sum_(j=1)^6 c_j phi_j(R)`. The resulting nonzero `f` is uniform among projective classes of functions in `L(7O)` vanishing at R. Accept only if it also vanishes at six **distinct** base points; then verify their full-point sum equals Q. Evaluate f on the base directly, granting free root finding and no search over non-base zeros. This is a favorable micro-benchmark for the sampling idea. [pcc:unverified]

The conditioned vector space has dimension six, hence `T=(p^6-1)/(p-1)=1+p+...+p^5` projective functions. The genus-one divisor criterion makes each six-distinct base word summing to Q one unique projective f with zeros at its six points and R, provided R is distinct from the base. Thus the exact fixed-Q success probability is `W_Q/T`, where `W_Q` counts such words. Under uniform full-group natural Q, `p_rel=binom(N,6)/(r T)` exactly, including source collisions. The candidate must beat the `r^(1/2)` component screen in `(cost_per_trial/p_rel)*N` before solver plumbing. A zero W_Q is mathematical impossibility for that Q/base, not a timeout or censored run. [pcc:unverified]

## Frozen panel and operations

Use PANEL.json: four reused ordinary prime-order prime-field curves; take the first N+1 even-y low-third points, discard the first as G, and verify `[r]G=O`. Select Q as the first even-y point with `x>=floor(p/2)`, using coordinates only and no scalar. Count every six-distinct full-point word and its source, W_Q, exact uniform-source support and p_rel. SEEDS.json fixes independent SplitMix64 streams for 4,096 nonzero function draws per rung; repeatability is not independent replication. Count factor-base and target rejected x candidates, Legendre and square roots, basis preparation, f construction, every base evaluation in Fp M/S/A/I, zero counts, actual accepted words, verification, peak RSS and retained state. Inversion exponentiation is charged through M/S once. Use exact projective-count arithmetic; sampled zeros are descriptive only, with no CI or equivalence claim. [pcc:unverified]

## Decision boundary and controls

Compare the exact natural `p_rel` and measured per-test Fp operations with the best direct quotient-Horner, current IC, and matched same-target automorphism-aware rho **before any attack-performance claim**. This panel is only a component gate; no full solver or performance comparison follows if the favorable sampler already exceeds `r^(1/2)`. Cold setup, failed draws, root/sign work, factor-log rank, sparse linear algebra, target descent and final verification remain nonnegative. Planted witnesses are excluded from measured yield. Exceptional controls include infinity, doubling, opposite/equal x, rational 2-torsion, coincident Q/base, zero coefficient vector, and six-label distinctness. No bounded-size exponent fit or security extrapolation is permitted. [pcc:unverified]
