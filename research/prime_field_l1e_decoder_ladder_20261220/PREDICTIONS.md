# Pre-Registered Predictions (`L1E-20261220`)

Frozen before any measurement on branch `research/prime-l1e-decoder-ladder-20261220` `[pcc:unverified]`.

- **P1 (benchmark gap >= 10x):** Every coordinate-accessible decoder (`direct_enum`, `pair_mitm`, and `split_horner` at `m = 3`) has amortized per-attempt cost `T_D >= 10 * T_bench` (`T_bench = r^((m - 2) / (2 m)) / m!`) at both `m = 3` and `m = 4` for every prime `p >= 16411` (`p in {16411, 65537, 131071}`) `[pcc:unverified]`.
- **P2 (per-attempt exponent floor `c >= (m - 1) / 2`):** Fitted log-log per-attempt cost exponent `c` in factor-base size `B` satisfies `c >= (m - 1) / 2` (`c >= 1.0` at `m = 3`, `c >= 1.5` at `m = 4`) for `direct_enum` (`c ~ m - 1`), `pair_mitm` (`c ~ 1.0` at `m = 3`, `c ~ 2.0` at `m = 4`), `split_horner` (`c ~ 3.0` at `m = 3`), and amortized `ntt_conv` over `B` targets (`O(r log r / B) = O(B^(m - 1) log B)`, so `c >= m - 1 >= (m - 1) / 2`) `[pcc:unverified]`.
- **P3 (all controls exact):** `0` bijection mismatches across all four decoders on all targets, `0` NTT cyclic-convolution mismatches across all `s in 0..r`, `0` Pollard rho witness failures, and A/A relative cost gap `<= 0.10` across all cells `[pcc:unverified]`.

## Falsifier

Any coordinate-accessible decoder achieving fitted per-attempt cost exponent `c < (m - 1) / 2` across 3 consecutive primes (with all controls passing) fires the falsifier and must be flagged immediately as an **OPEN BREAKTHROUGH LEAD** `[pcc:unverified]`.
