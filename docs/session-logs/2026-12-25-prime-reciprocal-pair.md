# Reciprocal-pair six-summand cycle, 2026-12-25

Goal: an explicit classical cold $O(r^{1/3+o(1)})$ single-target ECDLP routine on general ordinary $E(\mathbb F_p)$ replacing the uninstantiated six-summand oracle. [pcc:unverified]

1. Prior-art screening found no exact $x\mapsto2/x$ paired-base microgate in the available prime-field lead atlas. The algebraic-map setting is known from Petit et al.; the hypothesis was that pairing two roots could make six-point relation selection cheaper.
2. Froze four new ordinary prime-order curve families, reciprocal and same-size random-pair bases, natural coordinate-only target streams, counted field operations, exact support and the strict cold gate before outcomes. Source hashes and FactorDB statuses are frozen in `research/prime_reciprocal_pair_20261225/freeze.json`.
3. Development and final exact support of reciprocal pairs were slightly below random pairs at every rung. The explicit selector has $\Omega(r^{5/6})$ optimistic $K$-row scan work, or $\Omega(r^{2/3})$ target demand with a $\Theta(r^{1/2})$ full support hash. Pair-only row rank in $2K$ individual columns is at most $K$. This is a scoped negative, not a universal impossibility result.
4. Both cold matched rho controls recovered all 128 final target logs. Independent replay checked every curve order, target log and natural six-point witness. Raw receipts, root failures and memory replay were uploaded to GCS and freshly downloaded byte-identically. [pcc:unverified]

Next discriminating action: find a selector that exploits coordinate structure **without constraining six summands into pair atoms** or losing rank, then test exact yield/cold cost against the direct resultant/quotient-Horner implementation and same-target rho before solver plumbing. [pcc:unverified]
