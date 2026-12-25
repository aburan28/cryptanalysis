# Report: `GLV-BESTOF2-FUSED-1MUL-20261222`

**Verdict:** `REFUTED_WALL` — `glv6_bestof2_fused_1mul` **retains** the full canonical-orbit step reduction (`0.9149x`, 95% CI `[0.8723, 0.9588]`, clearing `< 0.94x` and upper CI `< 0.98`) and **cuts `ops30` by `13.5%` vs `glv6_bestof2_full`** (`0.8651x`, `[0.8257, 0.9057]`), with `6,400 / 6,400` (`100.0%`) exact `[x_hat]G == Q` recovery and max mean restarts `0.1750`, but misses the `< 0.97x` wall-clock gate vs 1-mul `glv6_only` (`1.0284x`, `[1.0112, 1.0462]`) `[pcc:unverified]`.

**Predecessors:** PR `#3358` (`GLV-BESTOF2-STACK-20261222`), PR `#3362` (`GLV-BESTOF2-LOWCOST-20261222`).
**Scope:** Constant-factor Pollard-rho engineering on toy prime-field `j = 0` curves (`20–26` bits, `p ≡ 1 mod 3`, prime order `n`). Asymptotic complexity remains `O(sqrt(n))` (`0.50` exponent). Zero `PCC-*` IDs are minted; all empirical figures carry `[pcc:unverified]`.

## 1. Pooled `{24, 26}`-Bit Ratios vs `glv6_only` (`n = 800` paired solves/arm)

All ratios below are computed from paired Stream A + independent Stream A' solves (`10,000` bootstrap resamples) `[pcc:unverified]`:

| Arm | Steps Ratio (95% CI) | `ops30` Ratio (95% CI) | Wall `ns/solve` Ratio (95% CI) | Walk-Only `ns` Ratio (95% CI) |
| --- | ---: | ---: | ---: | ---: |
| `glv6_bestof2_full` | `0.9028x` `[0.8619, 0.9458]` | `1.3943x` `[1.3308, 1.4612]` | `1.0091x` `[0.9932, 1.0250]` | `1.0518x` `[1.0018, 1.1033]` |
| `glv6_bestof2_fused_1mul` | **`0.9149x`** `[0.8723, 0.9588]` | `1.2061x` `[1.1495, 1.2660]` | `1.0284x` `[1.0112, 1.0462]` | `1.0932x` `[1.0396, 1.1516]` |
| `glv6_bestof2_fused_1mul_k3` | **`0.8111x`** `[0.7720, 0.8516]` | `1.6186x` `[1.5415, 1.6993]` | `1.0770x` `[1.0590, 1.0955]` | `1.2701x` `[1.2078, 1.3348]` |

Direct arithmetic comparison: `glv6_bestof2_fused_1mul / glv6_bestof2_full` `ops30` = **`0.8651x`** `[0.8257, 0.9057]` (`-13.5%` fewer `ops30` while preserving the canonical-orbit step win) `[pcc:unverified]`.

## 2. Per-Bit Means (Stream A + A' Averaged, `n = 400` solves/row)

| Bits | Arm | `steps/sqrt(n)` | `ops30` | `wall_ns` | `walk_ns` | Restarts |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | `glv6_only` | `0.8147` | `6456.7` | `254881.6` | `33076.1` | `0.0000` |
| 20 | `glv6_bestof2_full` | `0.7923` | `9691.3` | `255725.5` | `38283.4` | `0.0050` |
| 20 | `glv6_bestof2_fused_1mul` | `0.7841` | `8184.0` | `253369.0` | `36865.3` | `0.0100` |
| 20 | `glv6_bestof2_fused_1mul_k3` | `0.6961` | `11001.3` | `265029.5` | `44783.9` | `0.0100` |
| 22 | `glv6_only` | `0.7276` | `11489.4` | `326412.6` | `58786.8` | `0.0050` |
| 22 | `glv6_bestof2_full` | `0.6429` | `15671.1` | `343782.3` | `70180.5` | `0.0250` |
| 22 | `glv6_bestof2_fused_1mul` | `0.6551` | `13629.1` | `331891.0` | `63533.8` | `0.0175` |
| 22 | `glv6_bestof2_fused_1mul_k3` | `0.5872` | `18489.5` | `341981.1` | `75449.1` | `0.0175` |
| 24 | `glv6_only` | `0.6187` | `19510.5` | `422547.8` | `107144.8` | `0.0125` |
| 24 | `glv6_bestof2_full` | `0.5656` | `27529.5` | `430901.2` | `115262.8` | `0.0325` |
| 24 | `glv6_bestof2_fused_1mul` | `0.5835` | `24245.2` | `440133.6` | `122709.8` | `0.0225` |
| 24 | `glv6_bestof2_fused_1mul_k3` | `0.5203` | `32720.0` | `447353.2` | `135493.7` | `0.0175` |
| 26 | `glv6_only` | `0.5732` | `36085.9` | `572878.8` | `196946.3` | `0.1400` |
| 26 | `glv6_bestof2_full` | `0.5141` | `49985.9` | `573544.9` | `204588.0` | `0.0875` |
| 26 | `glv6_bestof2_fused_1mul` | `0.5157` | `42811.3` | `583564.4` | `209727.2` | `0.0950` |
| 26 | `glv6_bestof2_fused_1mul_k3` | **`0.4558`** | `57266.6` | `624721.9` | `250735.2` | `0.0350` |

All counts above are `[pcc:unverified]`.

## 3. Falsifier Evaluation & Mechanism

1. **Steps gate (`< 0.94x`, upper CI `< 0.98`):** PASS — `0.9149x` `[0.8723, 0.9588]` `[pcc:unverified]`.
2. **Wall-clock gate (`< 0.97x`, upper CI `< 1.00`):** FAIL — `1.0284x` `[1.0112, 1.0462]` `[pcc:unverified]`.
3. **Near-zero restarts (`< 1.0` per cell):** PASS — max mean restarts `0.1750` `[pcc:unverified]`.
4. **Exact recovery (`6,400 / 6,400`):** PASS — `100.0%` `[x_hat]G == Q` `[pcc:unverified]`.

**Why wall-clock stays above parity:** Canonical-orbit scoring with the 1-mul identity works exactly as proved in Lean 4 — it recovers the entire `~8.5%` step reduction that PR `#3362` lost when scoring raw `x_±`, while saving `2` muls/step vs `glv6_bestof2_full` (`-13.5%` `ops30`). However, against a 1-mul `glv6_only` baseline, `fused_1mul` still pays `+2` muls (`lam_-`, `canon_x(x_-)`) and `+1` sqr (`x_-`) per step (`7` vs `4` non-batch FPM), which exceeds what an `~8.5%` step reduction amortizes in single-core arithmetic. Similarly, `glv6_bestof2_fused_1mul_k3` pushes `26`-bit steps down to `0.4558 * sqrt(n)` (`0.8111x` vs `glv6_only`), but its `3`-candidate evaluation pushes `ops30` to `1.6186x` and wall-clock to `1.0770x` `[pcc:unverified]`.

## 4. Formal Verification (Lean 4)

- File: `lean/GlvBestOf2Fused1Mul.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies).
- `21` theorems proved, `0` `sorry`, standard axioms only (`propext`, `Quot.sound`) `[pcc:unverified]`.
- Covers: exact 1-mul GLV-6 identity `ω^2 * x = -(x + ω * x)`, canonical-orbit reuse exactness against the full 6-element orbit abscissa (`canon_1mul_eq_6orbit`), `k`-candidate mul-budget bound (`k_canon_1mul_saves_k`, `reuse_saves_one_mul`, `fused_1mul_budget_order`), crossover monotonicity, and modular witnesses for all four frozen curves (`20, 22, 24, 26` bits).
