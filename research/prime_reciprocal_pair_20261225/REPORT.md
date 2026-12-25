# Reciprocal-x paired six-summand microgate

**Result:** scoped dominated mechanism on ordinary prime-field curves. The fixed reciprocal pairing gives an explicit algebraic factor base, but it does not make a six-point relation search cheaper than the matched random-pair base or same-target rho. This is a toy component screen, not a cold ECDLP attack or a growing-size empirical exponent claim. [pcc:unverified]

## Exact mechanism and failure term

For $c=2$, pair abscissae $u$ and $v=c/u\pmod p$ when both lift to rational non-2-torsion full points. Use one deterministic sign for each and form $H_i=P(u_i)+P(v_i)$ for $K$ distinct reciprocal pairs, $K$ the least integer with $K^6\ge4^6r$. A relation $R=H_i+H_j+H_k$ with distinct pair labels is a verified six-full-point relation. The two-point atom is pre-elimination of the $x$ constraint $uv=c$, followed by group addition. A same-size control pairs $2K$ independent rational coordinate points and runs the identical evaluator. [pcc:unverified]

The explicit selector builds all $\binom K2$ atom sums, then tests at most $K$ residuals for each coordinate-only $R$. Every trial charges the pair-base search (including rejected reciprocal roots and 32-element batch inversions), rational curve roots, pair atoms, table build, failed lookups, full-point sign/witness verification and memory. The exact support has size at most $\binom K3$, so for a uniform eligible target $p_{\rm rel}\le\binom K3/(r-|F_{\rm forbidden}|)=O(K^3/r)$. This bound holds for any $K$ atom points and does not assume random sums. [pcc:unverified]

The optimistic $K$ useful atom rows require $\Omega(K/p_{\rm rel})=\Omega(r/K^2)=\Omega(r^{2/3})$ masked-target attempts. Almost all fail as $p_{\rm rel}=O(r^{-1/2})$, and this fixed $2+1$ selector makes $K$ group probes on each miss: **$\Omega(r/K)=\Omega(r^{5/6})$ query work**, beyond its $\Theta(K^2)$ table. An alternative complete triple-support hash costs $\Theta(K^3)=\Theta(r^{1/2})$ cold time and space before its $\Omega(r^{2/3})$ masked-target demand. Both variants fail the strict below-$r^{1/2}$ gate. These are bounds for the explicit selectors and one useful row per hit, not for every algebraic solver. [pcc:unverified]

Each measured relation row has identical coefficients on the two original points of every pair. Thus the row span in the $2K$ individual-point columns has rank at most $K$ regardless of collisions, torsion bookkeeping or sample count; individual point logs cannot be recovered from these rows alone. Solving only the $K$ atom logs is the optimistic boundary used above. Sparse linear algebra and target descent were not run after the microgate failed, so their nonnegative costs are omitted only from the optimistic lower bound. [pcc:unverified]

## Frozen measurements and controls

The committed seed, curve selection, source hashes, target law and admission rule are in `freeze.json`. FactorDB statuses for every $p$ and $r$ below were `P`, fid equal to the number, queried before curve selection and rechecked **2026-12-25 01:33:09 UTC**. Independent integer arithmetic recounted each group and checked $[r]G=O$; these odd prime-order, non-anomalous curves are ordinary. Development and final families have distinct $p,a,b,r$; final coordinate-only targets were untouched until the source hashes were committed. [pcc:unverified]

| Stage | $p/r$ (FDB `P`) | $K$ | Reciprocal exact $p_{\rm rel}$ | Random-pair $p_{\rm rel}$ | Reciprocal mean query $\mathbb F_p$ ops | Reciprocal optimistic $K$-row gate $\mathbb F_p$ ops | Plain cold rho mean $\mathbb F_p$ ops |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dev | 8191 / 8147 | 18 | 0.095380 | 0.096123 | 556 | 118,767 | 16,093 |
| Dev | 32771 / 32707 | 23 | 0.052740 | 0.053261 | 598 | 274,226 | 22,040 |
| Final | 65539 / 65371 | 26 | 0.038888 | 0.039209 | 670 | 464,817 | 36,755 |
| Final | 131111 / 130769 | 29 | 0.027240 | 0.027715 | 842 | 920,936 | 49,252 |

The gate includes setup and $K/p_{\rm rel}$ query costs, but grants every success an independent useful row and charges no matrix/descent work. On final curves the structured base alone needed 200 and 300 rational-root attempts, including rejected candidates, and retained 103,828 and 134,860 bytes for the pair/atom/table objects. The final micro process peak RSS was **24,690,688 bytes**; its rerun was byte-identical. Inversion exponentiation was counted once through $\mathbb F_p$ M/S/A operations, with explicit I and root-call counters retained. Integer hash/match operations are recorded by table entries and lookups and add nonnegative work. [pcc:unverified]

The same 128 family-disjoint final coordinate-only targets went to candidate and random-pair queries and both cold plain and negation-aware rho controls. Both rho arms recovered **128/128** logs; independent arithmetic replay verified each against $[d]G=Q$. The candidate produced 4 and 3 natural six-point witnesses, versus 4 and 1 for random pairs; these tiny hit counts do not establish superiority. The auditor recomputed exact full-point supports and verified every witness, sign, curve order, group identity/opposite/doubling case and label distinctness. Negation-aware rho, Fr counts and all misses are in raw GCS receipts. No candidate end-to-end log recovery or rank certificate is claimed. [pcc:unverified]

The [Petit et al. prime-field rational-map framework](https://christophe.petit.web.ulb.be/files/16PKC_primeECDLP.pdf) motivates algebraic factor-base constraints, but does not supply a sub-rho oracle for this reciprocal pairing. The result leaves open coordinate-specific methods that batch or solve many unconstrained six-summand candidates with certified rank at lower cold cost. [pcc:unverified]
