# math_leads — batch 5 (preregistration)

Exploratory runs; single runs; Sage/PARI/Python; public synthetic
parameters; no speed claim. Verdicts per each lead's own gate.

| # | Lead | Experiment | Gate |
|---|------|------------|------|
| W1 | cross-validated prediction (K3 + distributions angles) | rho_{F_p}(Kum(E x E)): exact point counts of the singular Kummer via the Burnside/twist formula at nu = 1, 2, node-orbit corrections, then solve the Lefschetz trace identity for the NS rank | both nu = 1 and nu = 2 give the same even integer; predicted value 10 |
| W2 | `k3-surfaces-6` / genus keeps | (2,2)-gluing order identity on a small analogue: C: y^2 = f1(x)f2(x) with full rational 2-torsion curves; #Jac(C) vs #E1 * #E2 | order identity holds (isogenous surfaces have equal orders) |
| W3 | `s2-sat-smt-ii-m52-4` | low-Hamming-weight factor base S_10 = {x: weight(x) <= 10}: density, additive closure vs the random baseline, curve-point enrichment | closure enrichment > 2x = structure; density vs pair-sum tradeoff recorded |
| W4 | `w3-rh-ii-1` (Z3 follow-up) | sixth-moment ranking: 5 shifted interval bases, logs via elllog, E[reps^2], E[reps^3] over 10^4 targets; rank by moment vs coverage | moment predicts coverage ranking (Spearman > 0.6) = selection signal real |
