# Dated rho-control correction, frozen before v2 outcomes

The initial `rho.py` control recovered all four toy logs but had 92 and 83 failed short-cycle collisions on the middle rungs. Retain `rho.json` unchanged as a diagnostic. This correction changes only the matched rho control; it does not rerun or select new candidate outputs. [pcc:unverified]

Use a separate SHA-256 seed `SHA256("prime-m6-korobov/1/rho-v2/" || decimal(p))` per curve. At each restart, draw 32 nonzero random `(da,db)` steps and a 64-bit partition salt. Hash the canonical full point and salt with BLAKE2s to select one of 32 steps; count each hash call separately from underlying Fp M/S/A/I. Continue negation canonicalization and charge all setup, failed collisions, restarts, verification and memory. Cap at 30,000 group steps per curve, treating a cap as censored. Verify every recovered d by `[d]G=Q`. Use the smaller *observed* cold Fp cost of v1/v2 only as a strong-control context value, never as a candidate speedup estimate. [pcc:unverified]

The candidate output-root freeze at commit `76f0a8d9fb` predates both rho outputs. This correction does not alter the frozen p_rel or useful-row obstruction. [pcc:unverified]
