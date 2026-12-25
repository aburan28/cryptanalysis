# Predictions: G33-009-CP-EVALUATOR-20261222

Frozen prior to implementation and measurement. All empirical figures will carry `[pcc:unverified]`.

- **P1 (Exact Ranks):** On every cofactor-8 curve in `{1009, 4099, 16411, 65537}`, the exact flattening rank over `F_p` is `6` for `S_4` (`2|2`), `15` for `S_5` at generic and order-`2` targets, `6` for `S_5` at exact order-`4` targets, and `13` for `S_5` at exact order-`8` targets. `[pcc:unverified]`
- **P2 (Exact Parity):** `cp_rank6_s4_evaluator` matches `direct_secant_mitm_join` on `100%` of `S_4` (`R = O`) relations, and `cp_rank15_s5_evaluator` matches `direct_secant_mitm_join` on `100%` of `S_5` relations at generic, order-`4`, and order-`8` targets. `[pcc:unverified]`
- **P3 (Relation-Cost Dominance):** `direct_secant_mitm_join` uses strictly fewer charged `F_p` ops per independent relation (and per evaluated candidate batch) than both `cp_rank6_s4_evaluator` and `cp_rank15_s5_evaluator` across all `p >= 4099`, because direct pairwise MITM scales as `O(m)` curve ops while explicit CP evaluation scans `O(m^2)` inner products with rank `r in {6, 13, 15}` plus factorization/root-lifting overhead. `[pcc:unverified]`
- **P4 (Cold-DLP Dominance):** `cyclefree_pollard_rho` solves blind `[x_secret]G = Q` in strictly fewer charged `F_p` ops than both CP evaluator arms at all `p >= 16411` (`O(sqrt(p))` walk ops vs relation-collection + lifting overhead). `[pcc:unverified]`
- **P5 (A/A Replicate):** Re-running with frozen `SEEDS.json` reproduces identical ranks, relation counts, relation-key digests, DLP solutions, and `FpOps` counters. `[pcc:unverified]`
