# Report: Guarded Cyclic-Index + Narrow-Base 1LP IC vs Equal-Memory Precomputed Rho

- **Study ID:** `cyclic_1lp_vs_precomputed_rho_20261221`
- **Rank:** Rank 3 from the IC Bottleneck Review (PR `#3040`)
- **Date:** `2026-12-26T20:53:00Z`
- **Protocol & Seeds:** [PROTOCOL.md](PROTOCOL.md), [SEEDS.json](SEEDS.json) (frozen in commit `fcf3e49f5c` prior to any measurements)
- **Implementation:** `suite/examples/cyclic_1lp_vs_precomputed_rho.rs` (standalone example; `suite/src/cryptanalysis/mod.rs` untouched)
- **Data Artifact:** [results-ladder.jsonl](results-ladder.jsonl) (`60` curve-arm records, `30 KiB`, bit-exact replay digest `b99952557cfde935e27a0b80d7bd6c45787707661f9c035eaf8e9bc9bed9176b`)
- **Evidence Class:** Toy-only (`b = 12..20`), empirical component & amortized multi-target comparison, `[pcc:unverified]`. Zero `PCC-*` claims registered. No extrapolation to cryptographic bit sizes (`b >= 128`).

## 1. Executive Summary

Across the frozen 5-rung growing natural-target ladder (`b = 12, 14, 16, 18, 20`; `3` curve families `generic`, `j1728`, `j0` per rung; `10` distinct coordinate-only targets per curve; `600/600` target instances completed with `0` censoring and `100%` `[l_Q]G == Q` check pass `[pcc:unverified]`):

1. **Component & end-to-end gain vs optimal-base pair-table IC (`B0`):** Combining PR `#3094`'s guarded cyclic-index orbit sweep with narrow-base (`alpha = 0.50`) 1LP exact merging and 1LP-table descent (`C1_cyc`) reduces FOP cost at every rung and every `K in {1, 10, 100, 1000}` `[pcc:unverified]`. At `b = 20`, the geometric mean FOP ratio `C1_cyc / B0` is `0.045` (`95% CI [0.027, 0.062]`, wall-time ratio `0.054`) at `K = 1` and `0.051` (`95% CI [0.030, 0.081]`, wall-time ratio `0.065`) at `K = 1000` `[pcc:unverified]`. This gain trades memory: `C1_cyc` stores `W = 5012` mean table entries at `b = 20` vs `165` for `B0` `[pcc:unverified]`.
2. **Cold (`K = 1`) dominated by `R_cold` for `b >= 16`:** Cold automorphism-aware Pollard rho (`R_cold`, `0` table memory) overtakes `C1_cyc` as `b` grows: `C1_cyc / R_cold` at `K = 1` rises monotonically from `0.575 [0.478, 0.769]` at `b = 12` to `1.236 [1.055, 1.430]` at `b = 16`, `1.711 [1.561, 1.871]` at `b = 18`, and `2.241 [1.978, 2.515]` at `b = 20` `[pcc:unverified]`. This matches the expected scaling gap between `O(N^{2/3})` offline relation work and `O(N^{1/2})` Pollard rho. Under multi-target amortization (`K in {10, 100, 1000}`), `C1_cyc` remains cheaper than `R_cold` across `b = 12..20` (`0.248` at `K = 10`, `0.047` at `K = 100`, `0.026` at `K = 1000` on `b = 20`) `[pcc:unverified]`.
3. **Equal-memory parity vs Bernstein–Lange precomputed-table rho (`R_precomp`, PR `#3092`):** Given exact entry-count parity `W = peak_table_entries(C1_cyc)`, `C1_cyc` requires `~104x` fewer offline FOPs at `b = 20` (`110,783` vs `11,484,499` FOPs) because batched-inversion orbit sweeps populate `W` entries far more cheaply than independent `2^{dp_bits}`-step random walks `[pcc:unverified]`. Consequently, `C1_cyc / R_precomp` stays below `1.0` across `K in {1, 10, 100, 1000}` at `b = 16, 18, 20` (at `b = 20`: `0.010 [0.006, 0.014]` for `K = 1` and `0.102 [0.061, 0.164]` for `K = 1000`) `[pcc:unverified]`. However, `R_precomp`'s pure online cost at `b = 20` (`~967` FOPs/target) is lower than `C1_cyc`'s pure online descent (`~1380` FOPs/target) `[pcc:unverified]`, producing an **inconclusive** cell at `b = 14, K = 1000` (`1.019 [0.733, 1.548]`) and indicating that `R_precomp` overtakes `C1_cyc` only at extreme multi-target workloads (`K >> 10,000`) where offline cost becomes negligible `[pcc:unverified]`.

## 2. Protocol Implementation Note

For `j1728` (`y^2 = x^3 + a x` over `F_p` with `p == 1 mod 4`), the point `(0, 0)` is always a rational 2-torsion point, so `#E(F_p)` is always even. Every `j1728` curve in the ladder therefore uses exact cofactor `h = 2` with prime subgroup order `N = #E(F_p) / 2` (`N == 1 mod 4`), and every lifted factor-base point on `j1728` is multiplied by `h = 2` (charged inside `CountedField`) so all columns lie strictly in the prime-order subgroup `<G>` `[pcc:unverified]`. `generic` and `j0` curves have `h = 1`.

## 3. Per-Rung Arm Summary (Mean across 3 Families x 10 Targets)

All FOP figures below are `[pcc:unverified]` (`FOP = 1.0*M + 0.8*S + 0.1*A + 10.0*I`). Censoring count was `0` in every cell (`30/30` targets completed per arm per rung).

| bits | arm | `W_avg` (entries) | `off_FOP` | `K=1` FOP | `K=10` FOP | `K=100` FOP | `K=1000` FOP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 12 | `B0` | 27 | 34,102 | 36,017 | 5,324 | 2,255 | 1,948 |
| 12 | `C1_cyc` | 171 | 8,419 | 8,773 | 1,195 | 437 | 362 |
| 12 | `R_cold` | 0 | 0 | 14,823 | 14,823 | 14,823 | 14,823 |
| 12 | `R_precomp` | 171 | 52,337 | 53,209 | 6,105 | 1,395 | 924 |
| 14 | `B0` | 41 | 89,511 | 92,770 | 12,211 | 4,155 | 3,349 |
| 14 | `C1_cyc` | 334 | 14,550 | 15,276 | 2,181 | 872 | 741 |
| 14 | `R_cold` | 0 | 0 | 19,228 | 19,228 | 19,228 | 19,228 |
| 14 | `R_precomp` | 334 | 143,311 | 143,834 | 14,854 | 1,956 | 667 |
| 16 | `B0` | 66 | 321,202 | 327,716 | 38,634 | 9,726 | 6,835 |
| 16 | `C1_cyc` | 916 | 30,402 | 31,005 | 3,643 | 906 | 633 |
| 16 | `R_cold` | 0 | 0 | 24,644 | 24,644 | 24,644 | 24,644 |
| 16 | `R_precomp` | 916 | 801,351 | 802,218 | 81,002 | 8,880 | 1,668 |
| 18 | `B0` | 104 | 864,358 | 878,444 | 100,522 | 22,730 | 14,950 |
| 18 | `C1_cyc` | 2,095 | 54,746 | 55,564 | 6,292 | 1,365 | 872 |
| 18 | `R_cold` | 0 | 0 | 32,923 | 32,923 | 32,923 | 32,923 |
| 18 | `R_precomp` | 2,095 | 3,716,803 | 3,717,594 | 372,471 | 37,959 | 4,508 |
| 20 | `B0` | 165 | 2,847,122 | 2,884,070 | 321,660 | 65,419 | 39,795 |
| 20 | `C1_cyc` | 5,012 | 110,783 | 112,164 | 12,459 | 2,488 | 1,491 |
| 20 | `R_cold` | 0 | 0 | 52,784 | 52,784 | 52,784 | 52,784 |
| 20 | `R_precomp` | 5,012 | 11,484,499 | 11,485,465 | 1,149,416 | 115,812 | 12,451 |

## 4. Cluster-Bootstrap 95% CIs (`FOP(C1_cyc, K) / FOP(baseline, K)`)

Values `< 1.0` favor `C1_cyc`; values `> 1.0` favor the baseline; intervals containing `1.0` are **inconclusive**. All ratios are `[pcc:unverified]` (`2000` hierarchical cluster-bootstrap resamples).

| bits | baseline | `K=1` ratio [95% CI] (`ns`) | `K=10` ratio [95% CI] (`ns`) | `K=100` ratio [95% CI] (`ns`) | `K=1000` ratio [95% CI] (`ns`) |
|---:|---|---|---|---|---|
| 12 | `B0` | 0.295 [0.166, 0.424] (0.379) | 0.277 [0.145, 0.433] (0.362) | 0.256 [0.106, 0.528] (0.344) | 0.253 [0.101, 0.562] (0.344) |
| 12 | `R_cold` | 0.575 [0.478, 0.769] (0.784) | 0.078 [0.062, 0.096] (0.107) | 0.026 [0.021, 0.034] (0.037) | 0.021 [0.016, 0.028] (0.030) |
| 12 | `R_precomp` | 0.172 [0.151, 0.211] (0.227) | 0.201 [0.173, 0.230] (0.268) | 0.331 [0.234, 0.476] (0.443) | 0.474 [0.285, 0.848] (0.627) |
| 14 | `B0` | 0.179 [0.118, 0.260] (0.224) | 0.197 [0.116, 0.291] (0.243) | 0.255 [0.119, 0.468] (0.309) | 0.303 [0.122, 0.643] (0.363) |
| 14 | `R_cold` | 0.789 [0.650, 0.901] (0.941) | 0.111 [0.100, 0.123] (0.131) | 0.040 [0.034, 0.050] (0.047) | 0.033 [0.026, 0.043] (0.037) |
| 14 | `R_precomp` | 0.108 [0.094, 0.140] (0.128) | 0.147 [0.117, 0.186] (0.172) | 0.405 [0.291, 0.558] (0.454) | 1.019 [0.733, 1.548] (1.093) — inconclusive |
| 16 | `B0` | 0.109 [0.071, 0.163] (0.166) | 0.106 [0.073, 0.156] (0.159) | 0.110 [0.077, 0.156] (0.152) | 0.130 [0.083, 0.197] (0.168) |
| 16 | `R_cold` | 1.236 [1.055, 1.430] (1.612) | 0.146 [0.130, 0.164] (0.186) | 0.035 [0.031, 0.040] (0.041) | 0.023 [0.019, 0.028] (0.026) |
| 16 | `R_precomp` | 0.043 [0.028, 0.073] (0.057) | 0.050 [0.033, 0.087] (0.065) | 0.109 [0.070, 0.200] (0.129) | 0.386 [0.259, 0.620] (0.416) |
| 18 | `B0` | 0.070 [0.048, 0.094] (0.101) | 0.069 [0.047, 0.091] (0.099) | 0.067 [0.044, 0.096] (0.095) | 0.070 [0.043, 0.107] (0.097) |
| 18 | `R_cold` | 1.711 [1.561, 1.871] (1.926) | 0.194 [0.178, 0.211] (0.218) | 0.040 [0.033, 0.050] (0.044) | 0.023 [0.017, 0.032] (0.025) |
| 18 | `R_precomp` | 0.018 [0.007, 0.032] (0.021) | 0.020 [0.008, 0.035] (0.024) | 0.041 [0.018, 0.069] (0.046) | 0.191 [0.101, 0.320] (0.210) |
| 20 | `B0` | 0.045 [0.027, 0.062] (0.054) | 0.045 [0.027, 0.060] (0.055) | 0.046 [0.029, 0.067] (0.057) | 0.051 [0.030, 0.081] (0.065) |
| 20 | `R_cold` | 2.241 [1.978, 2.515] (1.733) | 0.248 [0.221, 0.278] (0.192) | 0.047 [0.040, 0.054] (0.037) | 0.026 [0.021, 0.032] (0.020) |
| 20 | `R_precomp` | 0.010 [0.006, 0.014] (0.007) | 0.011 [0.007, 0.016] (0.007) | 0.020 [0.013, 0.030] (0.014) | 0.102 [0.061, 0.164] (0.073) |

## 5. Verification, Unit Tests, and Bit-Exact Replay

- **Unit tests (`cargo test --release --manifest-path suite/Cargo.toml --example cyclic_1lp_vs_precomputed_rho`):** `5/5` passed in `0.01s`, covering:
  - Guarded `cyclic_index` exact parity vs `%` across block boundaries (`m = 1..300`).
  - 1LP exact merging, unit-scaled duplicate canonicalization, self-cancellation rejection, and full-rank `F_N` pivot/point certificates.
  - `R_precomp` empty-table refusal, lying-table log rejection by `[l_Q]G == Q`, and honest DP hit accounting.
  - Exceptional branches: 2-torsion doubling (`2 * (0,0) = O`), repeated abscissae (`G + (-G) = O`), point-at-infinity identity, and explicit budget censoring.
  - Bit-exact determinism on `b = 12`.
- **Replay check (`replay --in research/cyclic_1lp_vs_precomputed_rho_20261221/results-ladder.jsonl`):** `REPLAY_OK BIT_EXACT=true RECORDS=60 DIGEST=b99952557cfde935e27a0b80d7bd6c45787707661f9c035eaf8e9bc9bed9176b` `[pcc:unverified]`.

## 6. Evidence Taxonomy & Limits

- **Scope:** Toy-only (`b = 12..20`). No security claim or asymptotic exponent claim on cryptographic prime-field curves is made.
- **Component & amortized gain:** `C1_cyc` achieves a clear, replicated constant-to-sub-rung reduction over `B0` (`~22x` at `b = 20`) and over equal-memory `R_precomp` for `K <= 1000` (`~9.8x` at `b = 20, K = 1000`), driven by batched-inversion 1LP table construction `[pcc:unverified]`.
- **Dominated mechanism (cold `K = 1`):** `C1_cyc` is dominated by cold automorphism-aware Pollard rho `R_cold` for `b >= 16` (`2.24x` slower at `b = 20`) because pair-table IC offline work grows faster than `sqrt(N)` `[pcc:unverified]`.
- **Inconclusive cell:** `b = 14, K = 1000` vs `R_precomp` (`1.019 [0.733, 1.548]`) spans `1.0` and is classified as inconclusive `[pcc:unverified]`.
