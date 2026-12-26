# Predictions: SYMMETRIC-SEMAEV-RESULTANT-20261222

Frozen prior to implementation and measurement.

## P1 — Exact algebraic identities
- `S_3^{sym}(e_1, e_2, x_3) == S_3^{full}(e_1', e_2', e_3')` on `100%` of sampled triples across all curves in Streams A and A'.
- `Res_u(S_3^{sym}(e_{12}, e_{22}, u), S_3^{sym}(e_{34}, e_{44}, u))` equals the $4 \times 4$ Sylvester determinant on `100%` of sampled quadruples and vanishes on `100%` of valid 4-point zero-sum relations $P_1 + P_2 + P_3 + P_4 = \mathcal{O}$.

## P2 — Correctness on blind solves
- All benchmarked arms (`sym_resultant_s4`, `sym_s3_quad`, `m4_mitm_join`, `m3_mitm_join`, `cyclefree_pollard_rho`) achieve `100%` `[x]G == Q` verification on both Stream A and Stream A' blind targets.

## P3 — Cold cost & wall-clock ranking (falsifier expectation)
- `m4_mitm_join` will dominate `sym_resultant_s4` in both cold `ops30` and wall-clock `ns/solve` at `p = 18` bits because pair-table hash lookup is $O(P)$ in the compressed pair count $P = \binom{B+1}{2}$, whereas pairwise Sylvester resultant evaluation over $(e_{12}, e_{22})$ and $(e_{3,4'}, e_{3,4'})$ is $O(P^2)$ field multiplications even after elementary symmetric compression removes $2!$ ordering redundancy.
- `cyclefree_pollard_rho` will also outperform `sym_resultant_s4` at `p = 18` bits because $\sqrt{\pi n/2} \approx 640$ group operations scales far more favorably than $O(P^2) \approx O(n)$ resultant checks.
- Expected falsifier verdict: **FALSIFIED**.

## P4 — Stream replication
- Ratios `sym_resultant_s4 / m4_mitm_join` and `sym_resultant_s4 / cyclefree_pollard_rho` agree in direction and order of magnitude between Stream A and independent Stream A' at every bit size $p \in \{14, 16, 18\}$.
