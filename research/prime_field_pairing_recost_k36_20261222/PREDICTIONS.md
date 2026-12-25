# PAIRING-RECOST-K36-20261222 — Pre-registered Predictions

All predictions are frozen prior to implementing or running the measurement harness. Any numerical claims are `[pcc:unverified]`.

- **P1 (Bilinearity & Blind Recovery Parity):** 100% of Tate-pairing evaluations satisfy `e_T(G, S) != 1`, `e_T(G, S)^r == 1`, `e_T([m]G, S) == e_T(G, S)^m`, and 100% of blind `tate_ic` and `cyclefree_pollard_rho` runs recover the exact secret scalar `s mod r` `[pcc:unverified]`.
- **P2 (A/A Control Determinism):** Identical-seed A/A replay of `cyclefree_pollard_rho` produces zero discrepancy in recovered scalar and total `F_p` mul count `[pcc:unverified]`.
- **P3 (Empirical Toy-Scale Falsifier F1):** At toy subgroup order `r >= 10^4` for `k in {3, 4, 6}`, `tate_ic` total `F_p` muls (Miller loop + final exp + relation collection + `F_r` LA) will **exceed** `cyclefree_pollard_rho` total `F_p` muls (ratio `tate_ic / rho > 1.0`), triggering falsifier F1 in the concrete small-`r` regime `[pcc:unverified]`.
- **P4 (Analytical Target-Field Security Margin F2):** Under leading-term `c = (48/9)^(1/3)`, all audited deployed curves (`BN254`, `BLS12-381`, `BLS12-377`, `BW6-761`, `MNT4-298`, `MNT6-298`, and `P-256`) will remain above `80` bits (`MNT4-298` lowest at `~84.2` bits), so falsifier F2 will **not** trigger under `c = (48/9)^(1/3)` (while noting that under the aggressive `c = (32/9)^(1/3)` sensitivity, `MNT4-298` drops below `80` bits) `[pcc:unverified]`.
- **P5 (Target-Field Shortfall Ranking):** `MNT4-298`, `MNT6-298`, `BW6-761`, and `BN254` will show `L_Q[1/3, (48/9)^{1/3}] < r_bits / 2` (target-field bottleneck), whereas `BLS12-381`, `BLS12-377`, and `P-256` will remain rho-bound `[pcc:unverified]`.
