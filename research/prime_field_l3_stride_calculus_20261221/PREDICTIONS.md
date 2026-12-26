# Pre-Registered Predictions (`L3-STRIDE-CALCULUS-20261221`)

Frozen before any implementation or measurement on branch `research/prime-l3-stride-calculus-20261221` `[pcc:unverified]`.

- **P1 (100% exact DLP recovery across both Wiedemann and Markowitz Gaussian elimination):** `100%` of full-rank `B x B` relation matrices across all four stride arms (`ap`, `paley`, `random`, `hybrid`: `240 / 240` curve solves) and the planted circulant control (`60 / 60` solves) recover the exact target discrete logarithm `k`, verified on the curve by `[k] G == Q` via **both** scalar sparse Wiedemann (`Krylov + Berlekamp-Massey`) and Markowitz sparse Gaussian elimination, with `0` disagreements between the two solvers `[pcc:unverified]`.
- **P2 (planted cyclic-circulant displacement-rank calibration):** Every planted cyclic-circulant `B x B` positive-control matrix `(E)` across all `6` `(p, B)` cells (`60 / 60` instances) has exact cyclic displacement rank `rank_{F_r}(Z C - C Z) <= 2` (specifically `0` for pure cyclic circulants, and `<= 2` for non-cyclic Toeplitz matrices in unit tests), confirming the displacement-rank instrument `[pcc:unverified]`.
- **P3 (scrambling invariance across stride patterns on real `E(F_p)` `m = 3` relations):** On real `E(F_p)` `m = 3` relations (where factor-base column indices are scrambled relative to group structure by `log_G(P_i)`), cell-mean **queries-to-full-rank**, **cyclic displacement rank** `rank_{F_r}(Z M - M Z)`, and **combined `collection_ops + wiedemann_la_ops`** pooled across the `6` `(p, B)` cells for `ap`, `paley`, and `hybrid` each sit within `+-15%` (`[0.85, 1.15]x`) of the `random` stride baseline `[pcc:unverified]`.

## Falsifier (Breakthrough LA / Collection Lead Gate)

Any `ap`, `paley`, or `hybrid` stride arm beating `random` by **`>= 2.0x`** (i.e., arm / random ratio `<= 0.50`) on mean combined `collection_ops + wiedemann_la_ops` across **`>= 2` primes** (with `P1` and `P2` controls passing) refutes `P3`, fires the falsifier, and flags `L3-STRIDE-CALCULUS` as a breakthrough LA/collection lead `[pcc:unverified]`.
