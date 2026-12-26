# Report: G33-009-CP-EVALUATOR-20261222

**Verdict: Pre-registered falsifier NOT triggered (`falsifier_triggered = false`).** `[pcc:unverified]`

Neither `cp_rank6_s4_evaluator` nor `cp_rank15_s5_evaluator` beats `direct_secant_mitm_join` in charged `F_p` operations at any prime or factor-base size, and neither beats `cyclefree_pollard_rho` on blind ECDLP solves at `p in {16411, 65537}`. All predictions `P1`–`P5` hold. Every empirical figure below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Exact Rank Verification (P1)

On all four cofactor-8 curves across `p in {1009, 4099, 16411, 65537}`, exact Gaussian elimination over `F_p` confirms: `[pcc:unverified]`

| Prime `p` | Curve `(a, b)` | `#E(F_p)` | `S_4` `2\|2` rank | `S_5` generic rank | `S_5` order-`2` rank | `S_5` order-`4` rank | `S_5` order-`8` rank | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| `1009` | `(1, 10)` | `960` | `6` | `15` | `15` | `6` | `13` | PASS `[pcc:unverified]` |
| `4099` | `(1, 4)` | `4088` | `6` | `15` | `15` | `6` | `13` | PASS `[pcc:unverified]` |
| `16411` | `(1, 1)` | `16600` | `6` | `15` | `15` | `6` | `13` | PASS `[pcc:unverified]` |
| `65537` | `(1, 2)` | `65440` | `6` | `15` | `15` | `6` | `13` | PASS `[pcc:unverified]` |

## 2. Exact Parity (P2)

- `S_4` rank-`6` CP vs `direct_secant_mitm_join`: `16/16` cells match identically (`100%` relation-key set equality). `[pcc:unverified]`
- `S_5` CP (generic rank `15`, order-`4` rank `6`, order-`8` rank `13`) vs `direct_secant_mitm_join`: `24/24` cells match identically (`100%` relation-key set equality). `[pcc:unverified]`

## 3. Charged `F_p` Op Comparison: `S_4` Rank-`6` CP vs Direct Secant/MITM (P3)

Primary cost metric: `charged_eq_muls = mul + sqr + 10 * inv`. Sensitivity at `inv_weight = 1` confirms the same ordering across every cell. `[pcc:unverified]`

| `p` | `\|V\|` | `m` | Zero hits | Relations | `cp_rank6_s4` (`w=10`) | `direct_mitm` (`w=10`) | Ratio CP / Direct | Parity |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `1009` | `8` | `28` | `36` | `64` | `19784` | `1456` | `13.59x` | PASS `[pcc:unverified]` |
| `1009` | `12` | `66` | `84` | `150` | `54025` | `3432` | `15.74x` | PASS `[pcc:unverified]` |
| `1009` | `16` | `120` | `178` | `298` | `129673` | `6240` | `20.78x` | PASS `[pcc:unverified]` |
| `1009` | `24` | `276` | `522` | `798` | `482419` | `14352` | `33.61x` | PASS `[pcc:unverified]` |
| `4099` | `8` | `28` | `28` | `56` | `13804` | `1456` | `9.48x` | PASS `[pcc:unverified]` |
| `4099` | `12` | `66` | `66` | `132` | `40062` | `3432` | `11.67x` | PASS `[pcc:unverified]` |
| `4099` | `16` | `120` | `143` | `263` | `101503` | `6240` | `16.27x` | PASS `[pcc:unverified]` |
| `4099` | `24` | `276` | `361` | `637` | `375497` | `14352` | `26.16x` | PASS `[pcc:unverified]` |
| `16411` | `8` | `28` | `28` | `56` | `14476` | `1456` | `9.94x` | PASS `[pcc:unverified]` |
| `16411` | `12` | `66` | `69` | `135` | `42921` | `3432` | `12.51x` | PASS `[pcc:unverified]` |
| `16411` | `16` | `120` | `127` | `247` | `98135` | `6240` | `15.73x` | PASS `[pcc:unverified]` |
| `16411` | `24` | `276` | `300` | `576` | `358236` | `14352` | `24.96x` | PASS `[pcc:unverified]` |
| `65537` | `8` | `28` | `28` | `56` | `21798` | `1456` | `14.97x` | PASS `[pcc:unverified]` |
| `65537` | `12` | `66` | `66` | `132` | `57987` | `3432` | `16.90x` | PASS `[pcc:unverified]` |
| `65537` | `16` | `120` | `120` | `240` | `124158` | `6240` | `19.90x` | PASS `[pcc:unverified]` |
| `65537` | `24` | `276` | `280` | `556` | `418050` | `14352` | `29.13x` | PASS `[pcc:unverified]` |

The asymptotic gap widens monotonically with `|V|`: `direct_secant_mitm_join` scales as `O(m)` (`1,456` to `14,352` eq-muls), while explicit CP evaluation scans `O(m^2)` inner products plus quadratic root extraction and point lifting (`~14k` to `~482k` eq-muls). `[pcc:unverified]`

## 4. `S_5` Torsion-Drop CP Checks (`|V| = 12`, Cofactor-8 Curves)

| `p` | Target class | Rank | Zero hits | Relations | `cp_s5` (`w=10`) | `direct_mitm` (`w=10`) | Ratio CP / Direct | Parity |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| `1009` | `generic` | `15` | `25` | `25` | `182780` | `6864` | `26.63x` | PASS `[pcc:unverified]` |
| `1009` | `ord4` | `6` | `41` | `41` | `156324` | `6864` | `22.77x` | PASS `[pcc:unverified]` |
| `1009` | `ord8` | `13` | `19` | `19` | `169946` | `6864` | `24.76x` | PASS `[pcc:unverified]` |
| `4099` | `generic` | `15` | `5` | `5` | `167666` | `6864` | `24.43x` | PASS `[pcc:unverified]` |
| `4099` | `ord4` | `6` | `8` | `8` | `131435` | `6864` | `19.15x` | PASS `[pcc:unverified]` |
| `4099` | `ord8` | `13` | `9` | `9` | `162016` | `6864` | `23.60x` | PASS `[pcc:unverified]` |
| `16411` | `generic` | `15` | `6` | `9` | `168472` | `6864` | `24.54x` | PASS `[pcc:unverified]` |
| `16411` | `ord4` | `6` | `0` | `0` | `125867` | `6864` | `18.34x` | PASS `[pcc:unverified]` |
| `16411` | `ord8` | `13` | `0` | `0` | `155763` | `6864` | `22.69x` | PASS `[pcc:unverified]` |
| `65537` | `generic` | `15` | `0` | `0` | `164092` | `6864` | `23.91x` | PASS `[pcc:unverified]` |
| `65537` | `ord4` | `6` | `0` | `0` | `125607` | `6864` | `18.30x` | PASS `[pcc:unverified]` |
| `65537` | `ord8` | `13` | `0` | `0` | `155640` | `6864` | `22.67x` | PASS `[pcc:unverified]` |

The exact torsion rank drop (`15 -> 13 -> 6`) yields a genuine `~23.5%` reduction inside the `S_5` CP arm at `p = 65537` (`164,092 -> 125,607` eq-muls), consistent with the Lean 4 theorem `cp_s5_ord4_strictly_cheaper`, but remains `18.30x`–`22.77x` more expensive than `direct_secant_mitm_join`. `[pcc:unverified]`

## 5. Blind ECDLP Solve: Cycle-Free Pollard Rho (P4)

| `p` | Group order `n` | Trials | Recovered | Mean steps | Mean `rho` (`w=10`) | Mean `rho` (`w=1`) | `S_4` `\|V\|=24` CP (`w=10`) | Ratio CP / Rho |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1009` | `1013` | `3` | `3/3` | `23.3` | `6051.7` | `2052.7` | `482419` | `79.72x` `[pcc:unverified]` |
| `4099` | `4049` | `3` | `3/3` | `298.0` | `11164.3` | `3670.3` | `375497` | `33.63x` `[pcc:unverified]` |
| `16411` | `16657` | `3` | `3/3` | `147.7` | `10450.0` | `3496.0` | `358236` | `34.28x` `[pcc:unverified]` |
| `65537` | `65537` | `3` | `3/3` | `384.0` | `14674.0` | `4840.0` | `418050` | `28.49x` `[pcc:unverified]` |

## 6. Formal Verification & Reproducibility

- **Lean 4 (`lean/CpTensorEval.lean`, `v4.34.1`, zero deps, `0 sorry`):** Proves `s4_bezout_eq_cp_rank6`, `symBasisDim3_deg2_eq_6`, `symBasisDim3_deg4_eq_15`, `cpTotalOps_eq`, `cpTotalOps_mono_rank`, `s5_torsion_rank_strict_order`, `cp_s5_ord4_strictly_cheaper`, and `cp_rank6_mul_lower_bound` using standard axioms only (`[propext, Quot.sound]`). `[pcc:unverified]`
- **Rust (`native/`, `#![forbid(unsafe_code)]`, zero deps):** `cargo test --release` passes `3/3`; `cargo clippy --all-targets -- -D warnings` exits `0`. `[pcc:unverified]`
- **A/A Replicate Control (P5):** Primary `data/results.json` and replicate `data/results_aa.json` are byte-identical (`sha256: 7e95c3769747d0a5e8312946d6798626217beadfac7ed3268000a176436bceaa`). `[pcc:unverified]`
- **Plot:** See `REPORT.svg` and `REPORT.pdf`.
