# Pre-Registered Predictions (`SUBEXP1-A-20261220`)

Frozen before any measurement on branch `research/prime-subexp1-aprime-20261220` `[pcc:unverified]`.

- **P1 (ordinary prime-order curves, `r != p`):** Across all primes `p in {1009, 4099, 16411}`, both A/A curves per prime, and all four non-degenerate `T <= 8` SLP families (random arithmetic+power+Frobenius, polynomial/rational, Legendre-weighted, and Frobenius-twist), every tested SLP has `mod p` additive agreement `f(P + Q) == f(P) + f(Q) mod p` within `[0, 3/p]` on `10,000` random pairs (and similarly `mod r` within `[0, 3/min(p, r)]`), with `0` non-constant exact homomorphisms (consistent with `gcd(r, p) = 1`) and `0` Frobenius-vs-identity mismatches `[pcc:unverified]`.
- **P2 (anomalous positive control, `#E(F_p) = p`):** On the anomalous curve `#E_anom(F_1009) = 1009`, Smart's `p`-adic lift map achieves `100.0%` (`10,000 / 10,000`) additive agreement `phi(P + Q) == phi(P) + phi(Q) mod 1009` in `O(log p)` ring operations over `Z/p^2 Z` with full image size `|Im(phi)| = 1009` `[pcc:unverified]`.

## Falsifier

Any non-constant, non-degenerate `T <= 8` SLP on an ordinary prime-order curve (`r != p`) achieving `>= 5%` additive agreement (`mod p` or `mod r`, with excess over independent-draw baseline) on two primes fires the falsifier and must be flagged immediately as an **OPEN BREAKTHROUGH LEAD** `[pcc:unverified]`.
