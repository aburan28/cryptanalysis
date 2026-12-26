# Frozen one-pin modular-lattice screen

## Mechanism and exact certificate

For a source `T`, pin one signed factor-base point `P_b` and set `R=T-P_b`. Test a simultaneous five-variable Coppersmith/Jochemsz-May lattice on `f=S_6(x_1,...,x_5,x(R)) mod p`, with all five unknown abscissae below an integer bound `X`. The shift family is the whole modular ideal power `I^m=(p,f)^m`, so a negative for every polynomial in it covers any finite shift selection from `p^(m-k) f^k` for `0<=k<=m`. The proposed root certificate is the standard Howgrave-Graham sufficient norm bound `||h(X_1 x_1,...,X_5 x_5)||_2 < p^m/sqrt(D)` for a lattice vector with at most `D` monomials. No lattice or root solver is built before this necessary norm screen. [pcc:unverified]

Primary algebraic endpoint: check whether the degree-16 leading abscissa of the specialized `S_6` survives on the panel, and determine whether *any* `h in I^m` can satisfy the norm bound when `X^16>=p`. The proof must track coefficient p-adic valuation and cannot infer a general lower bound for other modular equations, auxiliary polynomials, or implicit five-sum circuits. Exact failure term is `X^16/p`, asymptotically `Theta(r^(5/3))` for `X=Theta(r^(1/6))` and `p=Theta(r)`. If the obstruction is proved, stop before LLL/Gröbner plumbing. [pcc:unverified]

## Frozen component panel

Reuse four previously audited ordinary full-prime-order toy curves `(p,a,b,r,G,N)`:
`(4099,3368,1303,4073,(2,1636),11)`,
`(65519,35217,65113,65831,(0,23000),17)`,
`(131071,35095,108302,131009,(1,58832),19)`,
`(524287,45093,323012,524497,(0,415214),24)`.
FactorDB returned `P`, fid equal to each p/r, at `2026-12-22T13:31:49Z`; recheck before reporting. Reused curves mean this is a toy component check, not a natural-target performance panel. [pcc:unverified]

Choose the first N liftable distinct low-x points with even y, skipping G. Count rejected x, Legendre, sqrt and inversion exponentiation. Select coordinate-only Q outside the base by SHA-256 full-word rejection under domain `prime-m6-onepin-lattice/1/Q/{r}/{nonce}`. Generate 16 public nonzero shifts u under `prime-m6-onepin-lattice/1/source/{r}/{i}/{nonce}` and set `T=Q+[u]G`, resampling identity. Candidate receives no Q log. The same 16 sources feed the explicit five-sum fallback and algebraic checks. [pcc:unverified]

## Minimal cost and yield gate

Build an explicit full-point five-sum table as a **calibration fallback**, with label masks and all rejected/exceptional group operations charged. Query each source by scanning pins and looking up `T-P_b`, returning the first six-distinct full-point witness. Record per-source Fp M/S/A/I, Legendre/sqrt, hash probes, full-point verification, 16-source hit rate, setup entries, wall time and peak RSS. Separately compute exact uniform-public-shift relation yield from complete eligible six-subset support; charge the support census as diagnostic, not as candidate runtime. Report `setup + (source+mean_query)/p_rel*(N+1)` only as an optimistic cost screen under independent-row and constant-yield assumptions. Count zero yield as undefined. Compare this explicit fallback to the strongest available direct 3+3 cost from the prior frozen panel, with no DLP performance inference. [pcc:unverified]

A secondary Sage check will construct specialized `S_4` by exact quadratic resultant and `S_6` by exact quartic resultant after fixing four of the five free abscissae; check degree 16 in the remaining abscissa on all 16 natural sources per rung, and exercise a leading-degree-drop control. A subsequent independent affine-law audit must reconstruct inputs, relation support and witnesses from frozen output, plus a cold same-Q rho correctness control with underlying Fp arithmetic charged. The candidate does not solve target logs, so no end-to-end comparison or security claim is admissible. [pcc:unverified]

Freeze protocol and harness hashes before candidate outcomes; freeze candidate output before independent audit. Log any falsified mechanism with exact failure term. [pcc:unverified]
