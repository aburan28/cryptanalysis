# Frozen protocol: target-pinned conic residual

## Mechanism and exact gate

For ordinary short-Weierstrass `E/F_p`, let `T=Q+[u]G` and choose four full-point factor-base entries `P1,...,P4`. A conic through these five points has a sixth intersection `R` (multiplicity counted) and `T+P1+...+P4+R=O`. Construct the conic by a 5-by-6 kernel, eliminate `y` with `F(x)=A(x)^2-B(x)^2(x^3+ax+b)`, divide by the five known abscissa factors, recover the residual root and sign, and verify the group identity. Count every field operation, inversions, root work, rejected branch, setup and memory. [pcc:unverified]

For a base of `B` points in a subgroup of prime order `r`, uniform independent `T` makes the residual uniform for each fixed four-tuple, so the exact full-point acceptance probability is `B/r`. The primary prospective gate is `(cost_per_trial / p_rel) * B`, the work for `B` relations before linear algebra. A hoped-for cube-root collector would require this to trend below `r^(1/2)`; the identity predicts `Theta(r * cost_per_trial)` already. Compare against the best direct `3+3` table `Theta(B^3)` setup/space and same-target negation-aware rho, then charge linear algebra and descent if any end-to-end claim survives. No solver plumbing is authorized by this screen. [pcc:unverified]

## Frozen finite panel

Use fresh `p=1019,4079,16381`, each FactorDB status `P` with fid equal to `p`, checked on `2026-12-22`. Select the first nonsingular `(a,b)` in lexicographic order `1<=a,b<=40` whose counted `#E(F_p)` has FactorDB status `P`, differs from `p` and `p+1`, and hence is ordinary and non-anomalous. Save all rejected candidate orders and FactorDB responses; never run a local primality test. Take `B=ceil(r^(1/6))`. The full-point factor base is the first `B` affine points with distinct ascending `x`, choosing the smaller `y` for each `x`. The coordinate-only target `Q` is the first SHA-256 `target/p` x-stream lift outside the base; its scalar is unavailable to the conic routine. A separate cold rho uses the first affine generator and the same `Q`, verifying the recovered logarithm independently. [pcc:unverified]

Run `5000,10000,20000` conic trials at ascending `p`, with `T=Q+[u]G` for SHA-256 derived `u` and four distinct base indices selected by hash ordering under `tuple/p/i`; reject repeated abscissae, coincident/opposite points, rank drops and infinity explicitly. Record successes, all rejects, mean underlying `F_p` operation counts and peak bytes. The exact `B/r` is the population probability for independent uniform subgroup targets before exceptional rejects; observed finite hits are diagnostic only. Check directed exceptional inputs (all-equal, repeats, degree drops, infinity, 2-torsion, wrong sign and map) and report any branch not supported. [pcc:unverified]

The primary endpoint is the algebraic charged gate; no exponent fit, equivalence claim, security claim, or ECDLP performance claim follows from this toy panel. The candidate does not recover a logarithm unless a complete rank/LA/descent pipeline is actually run. Any negative result is scoped to this conic residual collector. Keep the factor-base and curve choices fixed before outcomes. Retrospective changes require a new protocol version. [pcc:unverified]

## Sources checked

Shared `research-kb` CLI was unavailable (`no executable found`); the local lead-atlas checkout was vault-encrypted. Repository `AGENTS.md` and local prior-art search were checked; related line pencils, slope filters and Riemann–Roch residual experiments exist, but no exact target-pinned conic residual trial was found. This is not an absence claim. [pcc:unverified]
