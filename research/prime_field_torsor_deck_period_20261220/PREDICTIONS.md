# Pre-Registered Predictions (`TORSOR-DECK-20261220`)

Frozen before any measurement on branch `research/prime-torsor-deck-period-20261220` `[pcc:unverified]`.

- **P1 (Lagrange obstruction, formal proof):** Lagrange's theorem forces every additive group homomorphism `E(F_p) -> Z/kZ` to be identically zero whenever `gcd(r, k) = 1`; verified in zero-dependency core Lean 4 (`lean/TorsorDeck.lean`, `0 sorry`, standard axioms only) `[pcc:unverified]`.
- **P2 (Prime-order coordinate selectors match uniform null):** Across all 6 ordinary prime-order curves at `p in {100003, 131071}` (and the 2 auxiliary `p = 100171` curves with `p = 1 mod 210`), for all `k in {2, 3, 5, 7}` and all four rational-coordinate selectors (`chi_k(x)`, `chi_k(y)`, `chi_k(psi_k(x))`, `chi_k(x - c)`), every cell exhibits homomorphism violation rate `V_hom >= 40%` and mutual information `MI(s(P); log_G(P) mod k)` within the permutation null (`MI < 0.05` bits) `[pcc:unverified]`.
- **P3 (Planted `k`-torsion positive controls):** On the planted curves with `k | #E(F_p)` (`k in {2, 3, 5}`), the algebraic `k`-descent map (`chi_2(x - x_T)`, `chi_3(L_T(x, y))`, `chi_5(f_{5, T}(P))`) exhibits exact `0.00%` homomorphism violation (`0 / 10,000` pairs) and exact maximal mutual information `log_2(k)` bits with `log_G(P) mod k` `[pcc:unverified]`.

## Falsifier

Any coordinate selector on a prime-order curve with `gcd(r, k) = 1` achieving `< 5%` homomorphism violation rate or `MI >= 0.05` bits with `log_G(P) mod k` fires the falsifier and must be flagged immediately as an **OPEN BREAKTHROUGH LEAD** under `LEAD-EXO-torsor-deck-period` `[pcc:unverified]`.
