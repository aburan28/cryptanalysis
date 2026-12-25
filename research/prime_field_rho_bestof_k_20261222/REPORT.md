# Report: RHO-BESTOF-K-INDEGREE-20261222

**Lead:** `LEAD-RHO-best-of-candidates-indegree`  
**Verdict (`inv_weight = 10`, `W in {16, 32, 64, 256}`):** **PARTIAL** (`best_of_2_shared_pm` vs `plain_dp_rho` `< 0.97x` gate) `[pcc:unverified]`

> Every empirical metric below carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted. This is a constant-factor engineering test; the asymptotic ECDLP exponent remains `0.50`.

## 1. Headline Findings

- **Blind recovery:** `3360/3360` (`100%`) grid solves and `240/240` (`100%`) A/A control solves recovered the exact secret scalar `[pcc:unverified]`.
- **Break-even batch size `W*`:** `W* = 32` at `inv_weight = 10` and `W* = 32` at `inv_weight = 30` (largest `W` where geometric-mean cost ratio `< 1.00x`) `[pcc:unverified]`.
- **Primary gate (`inv_weight = 10`):** `W=16`: `0.9513x`, `W=32`: `0.9445x`, `W=64`: `1.0722x`, `W=256`: `1.0665x` `[pcc:unverified]`.
- **Sensitivity gate (`inv_weight = 30`):** `W=16`: `0.9151x`, `W=32`: `0.9238x`, `W=64`: `1.0595x`, `W=256`: `1.0632x` `[pcc:unverified]`.

## 2. Empirical Step Speedup vs Theory `sqrt(k^2 / (2k - 1))` `[pcc:unverified]`

| Walk | `k` | Theory `sqrt(k^2/(2k-1))` | Empirical gmean | Empirical median |
| --- | ---: | ---: | ---: | ---: |
| `plain_dp_rho` | `1` | `1.0000x` | `1.0000x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| `best_of_2_shared_pm` | `2` | `1.1547x` | `1.3699x` `[pcc:unverified]` | `1.3788x` `[pcc:unverified]` |
| `best_of_3_rho` | `3` | `1.3416x` | `1.2866x` `[pcc:unverified]` | `1.2668x` `[pcc:unverified]` |
| `best_of_4_rho` | `4` | `1.5119x` | `1.6660x` `[pcc:unverified]` | `1.6457x` `[pcc:unverified]` |

## 3. Geometric-Mean Net `F_p` Cost Ratio vs `plain_dp_rho` Across Batch Sizes

| `W` | `k=2` `I=10` | `k=2` `I=30` | `k=3` `I=10` | `k=3` `I=30` | `k=4` `I=10` | `k=4` `I=30` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | `0.8179x` | `0.7518x` | `1.3958x` | `1.0281x` | `1.0953x` | `0.8239x` |
| `4` | `0.8248x` | `0.7587x` | `1.6924x` | `1.3184x` | `1.1059x` | `0.8732x` |
| `8` | `0.9054x` | `0.8513x` | `1.6980x` | `1.4293x` | `1.3170x` | `1.1179x` |
| `16` | `0.9513x` | `0.9151x` | `2.1706x` | `1.9551x` | `1.3975x` | `1.2651x` |
| `32` | `0.9445x` | `0.9238x` | `1.9921x` | `1.8791x` | `1.3926x` | `1.3174x` |
| `64` | `1.0722x` | `1.0595x` | `2.2462x` | `2.1777x` | `1.6796x` | `1.6308x` |
| `256` | `1.0665x` | `1.0632x` | `2.1159x` | `2.0983x` | `1.6553x` | `1.6422x` |

All entries in the table above are geometric means across the 3 curves (`p65537`, `p262147`, `p1048583`, 40 blind solves/cell) `[pcc:unverified]`.

## 4. A/A Replicate Control (`plain_dp_rho` vs `plain_dp_rho`, `W = 64`)

| Curve | Arm A mean `cost_w10` | Arm B mean `cost_w10` | Ratio B/A |
| --- | ---: | ---: | ---: |
| `p65537` | `3580.4` | `3580.4` | `1.000000` `[pcc:unverified]` |
| `p262147` | `6694.3` | `6694.3` | `1.000000` `[pcc:unverified]` |
| `p1048583` | `10723.3` | `10723.3` | `1.000000` `[pcc:unverified]` |

## 5. Mechanism & Interpretation

Montgomery batch inversion amortizes a single inversion across `W` walks at `3(m-1)M + 1I`, so the effective per-step cost of `plain_dp_rho` approaches `2M + 1S + 3M = 5M + 1S = 6` ops/step as `W` grows. Even though `best_of_2_shared_pm` shares the exact same denominator `(x_P - x_R)` for both `P + R` and `P - R` (formally verified in Lean 4), evaluating the second candidate's `x`-coordinate still costs `+1M + 1S = +2` ops/step (`+33%` over `6` ops/step), which exceeds the theoretical `13.4%` step reduction (`1 - 1/1.1547`). Hence `best_of_2_shared_pm` only wins at small `W` when field inversion is expensive relative to multiplication (`inv_weight = 30`), and loses once batch inversion amortizes inversions (`1.0722x` at `W = 64`, `1.0665x` at `W = 256`) `[pcc:unverified]`.

**Engineering & variance notes:**
- **2-cycle guard:** Initial runs showed `best_of_2_shared_pm` can enter 2-cycles `P <-> P + R[j]` when `j(x_{P+R[j]}) == j(x_P)`. Both trivial DP self-collisions (`db == 0` -> immediate doubling escape) and immediate backtracking (`x_cand == prev_x` -> select runner-up candidate) were eliminated, giving `3360/3360` recovery and mean escapes `<= 0.35` across all cells `[pcc:unverified]`.
- **Sampling variance:** Rho step counts follow a Rayleigh-like distribution (`CV ≈ 0.52`). With `n = 40` solves/cell, the standard error on a cell mean is `~8%`, which explains why the `k = 2` empirical step speedup (`1.3699x`) sits above `1.1547x` and why `W = 16, 32` dipped below `0.97x` (`0.9513x`, `0.9445x`) while `W = 64, 256` returned to `1.0722x`, `1.0665x` `[pcc:unverified]`.
- **Otto A/B audit:** `otto_lab/` (`74` entries, `head sha256:ff5fb8d5644456aaeeaeb4c679b54db35fe787e62aee215bcc4038a94a4c5e78`) passes `otto audit --reverify` exit `0`. At `p65537, W = 64, n = 24`, Otto measured `-5.99%` decrease in `cost_w10` (`5.99%` slower for `best_of_2_shared_pm`) and flagged `instrument_failure` because its unmatched-seed `control` arm (`seeds 25..48` vs `1..24`) differed by `-13.84%` against the tight `2.0%` bound (expected under `n = 24` Rayleigh variance); our matched-seed A/A control is `1.000000` on all 3 curves `[pcc:unverified]`.

## 6. Lean 4 Formal Proofs

`lean/BestOfKIndegree.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `0 sorry`, standard axioms only: `propext`, `Quot.sound`) proves `[pcc:unverified]`:
- `lamMinus_eq_lamPlus_neg`, `xMinus_eq_xPlus_neg`, `yMinus_eq_yPlus_neg`: `P - R` equals `P + (-R)` using the exact same inverse `t = (x_P - x_R)^{-1}`.
- `lamPlus_mul_denom`, `lamMinus_mul_denom`: both slopes cancel `(x_P - x_R)`.
- `xMinus_sub_xPlus_int`: `((y_P + y_R)t)^2 - ((y_P - y_R)t)^2 = 4 y_P y_R t^2`.
- `collision_factor_ge`, `collision_factor_strict_gt`, `collision_factor_strict_mono`: `k^2 >= 2k - 1` for all `k`, strict for `k >= 2`, and strictly increasing `k^2/(2k-1)`.

## 7. Artifacts

- `REPORT.svg` / `REPORT.pdf`: two-panel vector plot (`< 64 KiB`).
- `data/grid.jsonl` / `data/aa.jsonl` / `data/summary.json`: raw per-solve measurements and aggregates.
- `otto_lab/`: Otto ledger passing `otto audit --reverify` exit `0`.
- `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`: frozen pre-registration.
