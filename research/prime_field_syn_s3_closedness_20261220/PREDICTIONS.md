# Pre-Registered Predictions (`SYN-S3-20261220`)

Frozen before any measurement on branch `research/prime-syn-s3-closedness-20261220` `[pcc:unverified]`.

- **P1 (Kummer and Dickson stay non-closed through `D = 5` at `t = 5`):** For both `p = 2689` and `p = 6529` and both seeds (`seed_idx in {0, 1}`), `kummer` and `dickson` remain strictly non-closed (`is_closed = false`, `rank_gain > 0`) at all `D in {2, 3, 4, 5}` for `t = 5` (and likewise for `coset` and `map_image`) `[pcc:unverified]`.
- **P2 (`dense_t0` closes by `D <= 4` when `|V|` is small and tracks the Macaulay bound for `t in {3, 4, 5}`):** At the `t = 0` (`|V| = 1`) positive control, `dense_t0` closes at `D = 4` (`rank = 1`, `rank_gain = 0`). At `t in {3, 4, 5}` (`|V| in {8, 16, 32}`), `dense_t0` and `random` have `rank = 0` at `D in {2, 3}`, `rank = 1` at `D = 4`, `rank = 3` at `D = 5`, `kernel_dim = 0`, and stay non-closed through `D = 5` (Macaulay bound `4 + 2(|V| - 1)`) `[pcc:unverified]`.
- **P3 (Tower closing-equation kernel signature at `D >= 4`):** Because the omitted top-level closing equations `y_{i,t-1}^2 = c_top` have degree `2`, all four tower presentations (`kummer`, `coset`, `dickson`, `map_image`) exhibit `kernel_dim = 0` at `D in {2, 3}` and `kernel_dim >= 2` at `D = 4` (with strictly positive kernel growth at `D = 5`), whereas `dense_t0` and `random` exhibit `kernel_dim = 0` through `D = 5` `[pcc:unverified]`.
- **P4 (Controls and A/A invariance):** Positive controls A (`dense_t0` at `t = 0`) and B (`kummer` at `t = 1`) both close at `D = 4`; identity/evaluation violations equal `0` across all closure points; and `kummer` matches the random degree-2 null control on closedness depth across `t in {3, 4, 5}` `[pcc:unverified]`.

## Falsifier

ANY tower presentation (`kummer`, `coset`, `dickson`, `map_image`) closing at `D <= 3` at `t = 5` with all controls passing fires the falsifier and must be flagged as an **OPEN BREAKTHROUGH LEAD** (would bound its linear fall degree low) `[pcc:unverified]`.
