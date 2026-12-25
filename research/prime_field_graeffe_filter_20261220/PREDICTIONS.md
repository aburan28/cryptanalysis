# Pre-Registered Predictions (`GRAEFFE-FILTER-20261220`)

Frozen before any measurement on branch `research/prime-graeffe-filter-20261220` `[pcc:unverified]`.

- **P1 (exact bijection and repeated-root discriminator):** Across all `18` cells (`K1, K3, D1` x `m in {3, 4}` x `t in {4, 5, 6}`), both realistic stream ratios (`1:20` and `1:200`), and both seed sets (`0, 1`), all four arms (`cz_unfiltered`, `graeffe_std_cz`, `graeffe_sym_cz`, `qring_cz`) agree with `0` verdict mismatches and `0` recovered-root-set mismatches on every squarefree candidate `[pcc:unverified]`. Furthermore, `graeffe_sym` and `graeffe_std` produce bit-identical verdicts on `100%` of inputs including `sat_repeated`, while on `sat_repeated` the three arms `cz_unfiltered`, `graeffe_std_cz`, and `graeffe_sym_cz` accept `100%` and `qring_cz` rejects `100%` `[pcc:unverified]`.
- **P2 (`graeffe_sym` pre-filter cut and Kummer win over `qring`):** `graeffe_sym_cz` reduces charged `F_p` multiplications per verified relation by `>= 20%` compared to `cz_unfiltered` in `18/18` cells at both `1:20` and `1:200` ratios, AND strictly beats `qring_cz` (`mul_graeffe_sym < mul_qring`) in `12/12` Kummer cells (`K1, K3` x `m in {3, 4}` x `t in {4, 5, 6}`) at both `1:20` and `1:200` ratios `[pcc:unverified]`.
- **P3 (falsifier check and A/A control):** No cell triggers the `< 5%` saving falsifier (`saving_pct >= 5%` in `18/18` cells at both ratios for `graeffe_sym_cz`), and the A/A relative gap between `seed_set = 0` and `seed_set = 1` is `<= 5%` in `18/18` cells `[pcc:unverified]`.

## Falsifier

If `graeffe_sym_cz` saves `< 5%` of charged `F_p` multiplications per accepted relation in any cell, or if any squarefree bijection mismatch occurs across arms, the falsifier fires `[pcc:unverified]`.
