# REPORT: LP-2CORE-CYCLEBASIS-20261222

- **Experiment ID:** `LP-2CORE-CYCLEBASIS-20261222`
- **Lead:** `LEAD-ICE-relation-graph-rank-large-prime`
- **Branch:** `research/prime-lp-2core-cyclebasis-20261222`
- **Commit 1 (Freeze):** `c74fc5957216c4228d0c71573199a7ad7bf084ee`
- **Commit 2 (Implement):** `865c018e2d33447c46441e45598be506dd9c4079`
- **Benchrec Record:** `benchmarks/records/20261222T0621Z-prime-lp-2core-cyclebasis.json` (`commit_dirty: false`)
- **Pre-registered Falsifier Verdict:** **NOT triggered** (`beats_rho_at_p_ge_1048583 = false`, `ic_slope_lt_0_50 = false`) [pcc:unverified]

## Executive Summary

Combining streaming `2`-core peeling and homogeneous `col_G`-pivot extraction with exact single-large-prime (`1LP`) collision merging and double-large-prime (`2LP`) signed union-find cycle-basis enrichment cuts cold relation-collection trials dramatically versus `full_only_2core`, and achieves `100%` blind recovery across all `160/160` targets for both `lp1_2core` and `lp2_2core` [pcc:unverified].

1. **Trial reduction vs `full_only_2core` (`|L_1| = 4B`):**
   - On `m = 2`: `lp1_2core` reduces mean trials by `12.87x–75.48x` and `lp2_2core` by `14.69x–95.53x` [pcc:unverified]. Note honestly that `full_only_2core` at `m = 2` hit the `5,000,000`-trial cap on `5/80` targets (`19/20`, `18/20`, `19/20`, `19/20`), censoring its mean upward [pcc:unverified].
   - On `m = 3` (all arms `20/20` uncensored): `lp1_2core` reduces mean trials by `1.53x–2.03x` and `lp2_2core` by `1.64x–2.32x` [pcc:unverified].
2. **Engineering tradeoff (`1LP` vs `2LP`):** While `lp2_2core` always lowers raw trial counts relative to `lp1_2core` (`1.09x–1.27x` on `m = 2`, `1.01x–1.30x` on `m = 3`), **`lp1_2core` is strictly cheaper than `lp2_2core` in total charged operations on `8/8` primary cells and `8/8` sensitivity (`|L_1| = 8B`) cells** [pcc:unverified]. The extra `L_1` EC point subtraction and union-find cycle-basis maintenance overhead exceeds the modest trial savings over `1LP` [pcc:unverified].
3. **Comparison vs matched Pollard rho (Falsifier):** Neither `lp1_2core` nor `lp2_2core` beats `cyclefree_pollard_rho` at `p >= 1048583` (`1.59x–290.83x` more expensive in total charged ops), and no IC arm drops below the `0.50` scaling exponent threshold [pcc:unverified].

## Primary Results (`|L_1| = 4B`, `20` blind targets per cell)

| `m` | Curve | Arm | Verified | Mean Trials | Mean `F_p` Ops | Mean `F_r` Ops | Mean Table Ops | Mean Total Charged |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| `2` | `p262147` | `full_only_2core` | `19/20` [pcc:unverified] | `257460.4` [pcc:unverified] | `5149208.0` [pcc:unverified] | `514943.8` [pcc:unverified] | `257460.4` [pcc:unverified] | `5921612.2` [pcc:unverified] |
| `2` | `p262147` | `lp1_2core` | `20/20` [pcc:unverified] | `4090.8` [pcc:unverified] | `81817.0` [pcc:unverified] | `8211.1` [pcc:unverified] | `8187.1` [pcc:unverified] | `98215.1` [pcc:unverified] |
| `2` | `p262147` | `lp2_2core` | `20/20` [pcc:unverified] | `3747.2` [pcc:unverified] | `112408.1` [pcc:unverified] | `7772.2` [pcc:unverified] | `15031.3` [pcc:unverified] | `135211.7` [pcc:unverified] |
| `2` | `p262147` | `cyclefree_pollard_rho` | `20/20` [pcc:unverified] | `666.4` [pcc:unverified] | `6663.6` [pcc:unverified] | `1336.7` [pcc:unverified] | `84.3` [pcc:unverified] | `8084.6` [pcc:unverified] |
| `2` | `p524309` | `full_only_2core` | `18/20` [pcc:unverified] | `511102.1` [pcc:unverified] | `10222042.0` [pcc:unverified] | `1022232.7` [pcc:unverified] | `511102.1` [pcc:unverified] | `11755376.8` [pcc:unverified] |
| `2` | `p524309` | `lp1_2core` | `20/20` [pcc:unverified] | `6771.4` [pcc:unverified] | `135429.0` [pcc:unverified] | `13578.3` [pcc:unverified] | `13548.9` [pcc:unverified] | `162556.1` [pcc:unverified] |
| `2` | `p524309` | `lp2_2core` | `20/20` [pcc:unverified] | `5350.0` [pcc:unverified] | `160493.0` [pcc:unverified] | `10981.2` [pcc:unverified] | `21442.2` [pcc:unverified] | `192916.5` [pcc:unverified] |
| `2` | `p524309` | `cyclefree_pollard_rho` | `20/20` [pcc:unverified] | `974.7` [pcc:unverified] | `9747.0` [pcc:unverified] | `1953.4` [pcc:unverified] | `124.1` [pcc:unverified] | `11824.5` [pcc:unverified] |
| `2` | `p1048583` | `full_only_2core` | `19/20` [pcc:unverified] | `267737.6` [pcc:unverified] | `5354752.0` [pcc:unverified] | `535499.4` [pcc:unverified] | `267737.6` [pcc:unverified] | `6157989.0` [pcc:unverified] |
| `2` | `p1048583` | `lp1_2core` | `20/20` [pcc:unverified] | `8845.0` [pcc:unverified] | `176899.0` [pcc:unverified] | `17715.3` [pcc:unverified] | `17694.2` [pcc:unverified] | `212308.5` [pcc:unverified] |
| `2` | `p1048583` | `lp2_2core` | `20/20` [pcc:unverified] | `7093.9` [pcc:unverified] | `212812.5` [pcc:unverified] | `14410.2` [pcc:unverified] | `28409.9` [pcc:unverified] | `255632.6` [pcc:unverified] |
| `2` | `p1048583` | `cyclefree_pollard_rho` | `19/20` [pcc:unverified] | `11138.4` [pcc:unverified] | `111384.0` [pcc:unverified] | `22280.6` [pcc:unverified] | `71.7` [pcc:unverified] | `133736.3` [pcc:unverified] |
| `2` | `p4194319` | `full_only_2core` | `19/20` [pcc:unverified] | `299403.1` [pcc:unverified] | `5988062.0` [pcc:unverified] | `598833.6` [pcc:unverified] | `299403.1` [pcc:unverified] | `6886298.7` [pcc:unverified] |
| `2` | `p4194319` | `lp1_2core` | `20/20` [pcc:unverified] | `23267.2` [pcc:unverified] | `465344.0` [pcc:unverified] | `46558.5` [pcc:unverified] | `46539.8` [pcc:unverified] | `558442.3` [pcc:unverified] |
| `2` | `p4194319` | `lp2_2core` | `20/20` [pcc:unverified] | `20381.7` [pcc:unverified] | `611443.0` [pcc:unverified] | `40999.9` [pcc:unverified] | `81563.7` [pcc:unverified] | `734006.7` [pcc:unverified] |
| `2` | `p4194319` | `cyclefree_pollard_rho` | `20/20` [pcc:unverified] | `2995.7` [pcc:unverified] | `29957.0` [pcc:unverified] | `5995.4` [pcc:unverified] | `189.0` [pcc:unverified] | `36141.4` [pcc:unverified] |
| `3` | `p262147` | `full_only_2core` | `20/20` [pcc:unverified] | `39340.9` [pcc:unverified] | `1180227.1` [pcc:unverified] | `78984.2` [pcc:unverified] | `39340.7` [pcc:unverified] | `1298552.1` [pcc:unverified] |
| `3` | `p262147` | `lp1_2core` | `20/20` [pcc:unverified] | `23496.2` [pcc:unverified] | `704887.3` [pcc:unverified] | `48663.6` [pcc:unverified] | `47025.8` [pcc:unverified] | `800576.7` [pcc:unverified] |
| `3` | `p262147` | `lp2_2core` | `20/20` [pcc:unverified] | `19262.6` [pcc:unverified] | `963109.7` [pcc:unverified] | `44166.4` [pcc:unverified] | `77326.8` [pcc:unverified] | `1084602.9` [pcc:unverified] |
| `3` | `p262147` | `cyclefree_pollard_rho` | `20/20` [pcc:unverified] | `615.5` [pcc:unverified] | `6154.5` [pcc:unverified] | `1234.9` [pcc:unverified] | `75.4` [pcc:unverified] | `7464.8` [pcc:unverified] |
| `3` | `p524309` | `full_only_2core` | `20/20` [pcc:unverified] | `47627.7` [pcc:unverified] | `1428829.5` [pcc:unverified] | `95414.2` [pcc:unverified] | `47627.6` [pcc:unverified] | `1571871.3` [pcc:unverified] |
| `3` | `p524309` | `lp1_2core` | `20/20` [pcc:unverified] | `31085.5` [pcc:unverified] | `932563.9` [pcc:unverified] | `62404.4` [pcc:unverified] | `62201.2` [pcc:unverified] | `1057169.6` [pcc:unverified] |
| `3` | `p524309` | `lp2_2core` | `20/20` [pcc:unverified] | `28960.4` [pcc:unverified] | `1447999.9` [pcc:unverified] | `59907.7` [pcc:unverified] | `116096.9` [pcc:unverified] | `1624004.5` [pcc:unverified] |
| `3` | `p524309` | `cyclefree_pollard_rho` | `20/20` [pcc:unverified] | `881.2` [pcc:unverified] | `8812.5` [pcc:unverified] | `1766.5` [pcc:unverified] | `109.7` [pcc:unverified] | `10688.7` [pcc:unverified] |
| `3` | `p1048583` | `full_only_2core` | `20/20` [pcc:unverified] | `110544.4` [pcc:unverified] | `3316331.4` [pcc:unverified] | `221448.5` [pcc:unverified] | `110544.4` [pcc:unverified] | `3648324.2` [pcc:unverified] |
| `3` | `p1048583` | `lp1_2core` | `20/20` [pcc:unverified] | `54545.3` [pcc:unverified] | `1636359.3` [pcc:unverified] | `109408.2` [pcc:unverified] | `109123.2` [pcc:unverified] | `1854890.8` [pcc:unverified] |
| `3` | `p1048583` | `lp2_2core` | `20/20` [pcc:unverified] | `53845.6` [pcc:unverified] | `2692262.5` [pcc:unverified] | `110044.2` [pcc:unverified] | `215679.2` [pcc:unverified] | `3017985.9` [pcc:unverified] |
| `3` | `p1048583` | `cyclefree_pollard_rho` | `20/20` [pcc:unverified] | `1458.9` [pcc:unverified] | `14589.0` [pcc:unverified] | `2921.8` [pcc:unverified] | `92.3` [pcc:unverified] | `17603.2` [pcc:unverified] |
| `3` | `p4194319` | `full_only_2core` | `20/20` [pcc:unverified] | `387182.0` [pcc:unverified] | `11615459.8` [pcc:unverified] | `775034.8` [pcc:unverified] | `387182.0` [pcc:unverified] | `12777676.7` [pcc:unverified] |
| `3` | `p4194319` | `lp1_2core` | `20/20` [pcc:unverified] | `217800.5` [pcc:unverified] | `6534015.2` [pcc:unverified] | `436187.5` [pcc:unverified] | `435646.5` [pcc:unverified] | `7405849.2` [pcc:unverified] |
| `3` | `p4194319` | `lp2_2core` | `20/20` [pcc:unverified] | `166944.5` [pcc:unverified] | `8347211.0` [pcc:unverified] | `341472.0` [pcc:unverified] | `668136.7` [pcc:unverified] | `9356819.7` [pcc:unverified] |
| `3` | `p4194319` | `cyclefree_pollard_rho` | `20/20` [pcc:unverified] | `2667.4` [pcc:unverified] | `26674.0` [pcc:unverified] | `5338.8` [pcc:unverified] | `160.2` [pcc:unverified] | `32173.0` [pcc:unverified] |

## OLS Scaling Exponents vs `log_2(r)`

| `m` | Arm | OLS Slope | Intercept | `R^2` | Notes |
|---:|---|---:|---:|---:|---|
| `2` | `full_only_2core` | `-0.027229` [pcc:unverified] | `23.351200` [pcc:unverified] | `0.010297` [pcc:unverified] | Censored (`5/80` hit `5M` cap) [pcc:unverified] |
| `2` | `lp1_2core` | `0.614157` [pcc:unverified] | `5.540798` [pcc:unverified] | `0.991497` [pcc:unverified] | Uncensored (`80/80`) [pcc:unverified] |
| `2` | `lp2_2core` | `0.609815` [pcc:unverified] | `5.969186` [pcc:unverified] | `0.981717` [pcc:unverified] | Uncensored (`80/80`) [pcc:unverified] |
| `2` | `cyclefree_pollard_rho` | `0.624178` [pcc:unverified] | `2.342819` [pcc:unverified] | `0.342997` [pcc:unverified] | `1/80` hit `200k`-step cap at `p1048583` [pcc:unverified] |
| `3` | `full_only_2core` | `0.867117` [pcc:unverified] | `4.449212` [pcc:unverified] | `0.972612` [pcc:unverified] | Uncensored (`80/80`) [pcc:unverified] |
| `3` | `lp1_2core` | `0.825495` [pcc:unverified] | `4.513033` [pcc:unverified] | `0.975025` [pcc:unverified] | Uncensored (`80/80`) [pcc:unverified] |
| `3` | `lp2_2core` | `0.791611` [pcc:unverified] | `5.706493` [pcc:unverified] | `0.995732` [pcc:unverified] | Uncensored (`80/80`) [pcc:unverified] |
| `3` | `cyclefree_pollard_rho` | `0.532895` [pcc:unverified] | `3.307133` [pcc:unverified] | `0.989698` [pcc:unverified] | Uncensored (`80/80`) [pcc:unverified] |

## Controls, Lean 4 Formalization, and Otto Audit

- **A/A Replicate Control:** `0` mismatches (`234170329` vs `234170329` total charged ops across `20` targets on `p262147`, `m = 2`) [pcc:unverified].
- **Planted Positive Control:** `20/20` immediate recoveries on trial `0` [pcc:unverified].
- **Rust Verification:** Zero-dependency crate with `#![forbid(unsafe_code)]`; `5/5` unit tests pass (`cargo test --release`), `0` warnings (`cargo clippy --all-targets -- -D warnings`) [pcc:unverified].
- **Lean 4 Verification (`lean/LargePrimeCycle.lean`, `leanprover/lean4:v4.34.1`, zero Mathlib):** `lake build` exits `0`, `0` `sorry`, standard axioms only (`lp1_collision_cancellation`: zero axioms; `lp1_collision_cancel_int`, `cycle_space_rank_identity`, `partial_merge_cycle_bound`: `[propext, Quot.sound]`).
- **Otto Lab (`otto_lab/`):** `otto audit --reverify` exits `0` (`9` entries, chain intact, every decision re-derived). Hypothesis `27c06d36bf9d` is `[supported]`; Lean certificate objective `5d05d9b9b59a` claim `df9affa85d2e` is `[accepted]` [pcc:unverified].

## Sensitivity Sweep (`|L_1| = 8B`)

Doubling the large-prime pool from `4B` to `8B` preserved `100%` (`160/160`) recovery for both `lp1_2core` and `lp2_2core` and slightly reduced raw trials (`3218.7 -> 21473.5` for `lp1_2core m = 2`, `19066.7 -> 146948.2` for `lp1_2core m = 3`), while keeping `lp1_2core` strictly cheaper than `lp2_2core` on `8/8` cells (`515404.2` vs `644877.9` at `p4194319, m = 2`; `4996726.3` vs `6523743.1` at `p4194319, m = 3`) [pcc:unverified].
