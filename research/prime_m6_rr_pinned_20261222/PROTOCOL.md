# Frozen component protocol: partial pinning in L(7O)

Frozen 2026-12-22 UTC before the sampler implementation or candidate output. This is a component screen, not an ECDLP performance claim. [pcc:unverified]

## Hypothesis and exact gate

For each k in 1..5, draw a uniform k-subset S of N distinct full-point factor-base entries, then a uniform projective class f in L(7O) vanishing at -Q and S. Q enters through coordinates only. Evaluate f on all remaining base entries and accept only when its seven zeros are exactly -Q plus six distinct base points; verify their full-point sum is Q. No planted scalars enter the trial. Grant the sampler free root-finding as a favorable bound; full cold attack costs can only increase. [pcc:unverified]

For eligible Q, the vector space dimension is 6-k by genus-one Riemann–Roch, with T_k=(p^(6-k)-1)/(p-1) projective classes. Let W_Q count six-subsets summing to Q. The exact fixed-Q probability is W_Q*C(6,k)/(C(N,k)*T_k). Under uniform full-group Q, O and -B are excluded and counted as failures. With M_eligible six-subsets summing to an eligible Q, the exact natural-source probability is M_eligible*C(6,k)/(r*C(N,k)*T_k). Use the prior independent six-word census on the identical panel; report its source hash and independently replay the algebraic formula. The primary endpoint is N*(mean measured trial Fp M+S+A)/p_rel versus sqrt(r). Also report an optimistic one-Fp-op lower bound N/p_rel. No sample proportion will replace exact p_rel. [pcc:unverified]

## Frozen panel, seeds, and controls

Reuse the four ordinary prime-order prime-field toy curves and first-even-y low-third base/upper-half coordinate-only Q rule from research/prime_m6_rr_function_sampling_20261222/PANEL.json: (p,r,N)=(4099,4073,20),(65519,65831,24),(131071,131009,28),(524287,524497,30). Reuse exact M_eligible=(38556,134546,376639,593766) and W_Q=(11,1,1,2), then verify the prior source record's hash. FactorDB P statuses and fids must be rechecked before reporting. For each curve/k use 1,024 independent draws from a SHA-256-derived Python Mersenne Twister stream rooted at ASCII `prime-m6-rr-pinned-20261222/v1`. Record seed digest, random redraw/rejection, RREF field M/S/A/I (inversion M/S also charged), remaining-base evaluations, root histogram, exact candidate hits, setup root/Legendre and peak memory. Distinct-constraint rank must equal k+1. [pcc:unverified]

The exact-law gate fails if even the optimistic N/p_rel exceeds sqrt(r) with an asymptotic exponent above 1/2; run the micro-benchmark nevertheless to quantify actual trial cost. Do not write solver plumbing after failure. Exact rank/log recovery, sparse LA, descent and matched rho remain unattempted and cannot be inferred from this component screen. Test exceptional equal/opposite x, infinity, two-torsion and coincident target/base in the borrowed point constructor and reject invalid trial inputs. No exponent fit from this bounded panel. [pcc:unverified]
