# Report: `GLV-BESTOF2-STACK-20261222`

**Verdict:** **`INCONCLUSIVE_WALL`** `[pcc:unverified]` — `rho_glv6_bestof2` **stacks multiplicatively in steps** with `rho_glv6_only` (`0.9175x`, 95% CI `[0.8796, 0.9572]`, stacking interaction ratio `0.9667`) and **eliminates the DP-first cycle trap** (`0.0000` mean restarts at `20–22` bits, max `0.3750` at `16` bits), with `8,000 / 8,000` (`100.0%`) exact `[x_hat]G == Q` recoveries `[pcc:unverified]`. However, it **does not clear the `< 0.95` wall-clock gate** (`0.9942x`, 95% CI `[0.9733, 1.0149]`) or reduce charged `F_p` ops (`1.3345x` `ops10`, `1.2688x` `ops30`) at `20–22` bits because evaluating and GLV-canonicalizing two candidate x-coordinates adds `+4` `F_p` muls + `+1` sqr per step `[pcc:unverified]`.

All empirical numbers below carry `[pcc:unverified]`. Zero `PCC-*` IDs are minted. This is a constant-factor toy-scale study (`16..22`-bit prime-order `j = 0` curves); the asymptotic prime-field ECDLP exponent remains `0.50` `[pcc:unverified]`.

## 1. Pre-Registered Falsifier Check (Pooled `20–22` bits, `n = 800` paired solves/arm)

| Gate | Threshold | Measured `[pcc:unverified]` | Pass? |
| --- | --- | --- | --- |
| `steps(glv6_bestof2) / steps(glv6_only)` | `< 0.95`, upper 95% CI `< 0.98` | `0.9175` `[0.8796, 0.9572]` `[pcc:unverified]` | **PASS** |
| `wall_ns(glv6_bestof2) / wall_ns(glv6_only)` | `< 0.95`, upper 95% CI `< 0.98` | `0.9942` `[0.9733, 1.0149]` `[pcc:unverified]` | **FAIL** |
| Zero cycle stalls / mean restarts | `< 1.0` restarts/solve | max `0.3750` (16b), `0.0000` (20–22b) `[pcc:unverified]` | **PASS** |
| Exact `[x_hat]G == Q` recovery | `8,000 / 8,000` (`100.0%`) | `8,000 / 8,000` (`100.0%`) `[pcc:unverified]` | **PASS** |

## 2. Multiplicative Stacking Analysis (Pooled `20–22` bits)

| Ratio / Metric | Steps `[pcc:unverified]` | Wall-clock `ns` `[pcc:unverified]` |
| --- | --- | --- |
| `rho_glv6_only / rho_plain_no_aut` | `0.4837` `[pcc:unverified]` | `0.6842` `[pcc:unverified]` |
| `rho_bestof2_no_aut / rho_plain_no_aut` | `0.9491` `[pcc:unverified]` | `0.9635` `[pcc:unverified]` |
| `rho_glv6_bestof2 / rho_plain_no_aut` | `0.4438` `[pcc:unverified]` | `0.6802` `[pcc:unverified]` |
| `stack_ratio = (GB/P) / ((G/P)*(B/P))` | `0.9667` `[pcc:unverified]` | `1.0319` `[pcc:unverified]` |
| `rho_glv6_bestof2 / rho_glv6_only` (`ops10`) | `1.3345` `[1.2798, 1.3909]` `[pcc:unverified]` | — |
| `rho_glv6_bestof2 / rho_glv6_only` (`ops30`) | `1.2688` `[1.2166, 1.3235]` `[pcc:unverified]` | — |

The `stack_ratio` of `0.9667` in steps (`1.0319` in wall) confirms that GLV-6 orbit canonicalization and non-DP-first `best_of_2_shared_pm` lookahead interact **nearly multiplicatively** with no destructive interference `[pcc:unverified]`.

## 3. Mean Metrics Across All 4 Bit Sizes (Stream A + A' averaged, `n = 400`/row)

| Bits | Arm | Steps `[pcc:unverified]` | `steps/sqrt(n)` `[pcc:unverified]` | `FPM` `[pcc:unverified]` | `ops10` `[pcc:unverified]` | `ops30` `[pcc:unverified]` | Restarts `[pcc:unverified]` | Wall (ns) `[pcc:unverified]` |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | `rho_plain_no_aut` | 516.51 | 2.3326 | 3023.57 | 3351.25 | 4006.60 | 0.0050 | 245955 |
| 16 | `rho_neg_only` | 415.86 | 1.8780 | 2462.24 | 2785.44 | 3431.85 | 0.0050 | 215437 |
| 16 | `rho_glv6_only` | 291.49 | 1.3164 | 2353.23 | 2553.95 | 2955.40 | 0.0025 | 199251 |
| 16 | `rho_bestof2_no_aut` | 498.38 | 2.2507 | 3914.44 | 4230.66 | 4863.11 | 0.0150 | 231477 |
| 16 | `rho_glv6_bestof2` | 439.19 | 1.9834 | 5253.17 | 5532.27 | 6090.48 | 0.2700 | 217127 |
| 18 | `rho_plain_no_aut` | 844.18 | 1.8992 | 4927.63 | 5459.93 | 6524.53 | 0.0025 | 317522 |
| 18 | `rho_neg_only` | 686.53 | 1.5445 | 4051.53 | 4585.95 | 5654.80 | 0.0100 | 308865 |
| 18 | `rho_glv6_only` | 441.67 | 0.9937 | 3541.44 | 3844.49 | 4450.59 | 0.0000 | 264061 |
| 18 | `rho_bestof2_no_aut` | 789.81 | 1.7769 | 6191.20 | 6689.51 | 7686.10 | 0.0075 | 319673 |
| 18 | `rho_glv6_bestof2` | 411.10 | 0.9249 | 4931.49 | 5193.12 | 5716.37 | 0.0025 | 270056 |
| 20 | `rho_plain_no_aut` | 1504.43 | 1.6953 | 8765.11 | 9709.96 | 11599.66 | 0.0000 | 535609 |
| 20 | `rho_neg_only` | 1157.16 | 1.3040 | 6813.70 | 7709.88 | 9502.23 | 0.0000 | 485180 |
| 20 | `rho_glv6_only` | 724.45 | 0.8164 | 5778.63 | 6273.35 | 7262.80 | 0.0025 | 365516 |
| 20 | `rho_bestof2_no_aut` | 1401.70 | 1.5795 | 10971.34 | 11851.96 | 13613.21 | 0.0000 | 497579 |
| 20 | `rho_glv6_bestof2` | 665.78 | 0.7502 | 7957.22 | 8378.40 | 9220.75 | 0.0000 | 371015 |
| 22 | `rho_plain_no_aut` | 2595.76 | 1.4638 | 15109.09 | 16736.19 | 19990.39 | 0.0025 | 900162 |
| 22 | `rho_neg_only` | 2066.79 | 1.1655 | 12154.42 | 13748.89 | 16937.84 | 0.0000 | 765259 |
| 22 | `rho_glv6_only` | 1258.87 | 0.7099 | 10000.75 | 10853.43 | 12558.78 | 0.0000 | 616811 |
| 22 | `rho_bestof2_no_aut` | 2489.60 | 1.4040 | 19471.57 | 21032.39 | 24154.04 | 0.0000 | 885727 |
| 22 | `rho_glv6_bestof2` | 1153.88 | 0.6507 | 13751.87 | 14477.52 | 15928.82 | 0.0000 | 605608 |

## 4. Formal Verification & Scope Boundary

- **Lean 4 (`lean/GlvBestOf2Stack.lean`, `leanprover/lean4:v4.34.1`, zero-dep):** `lake build` succeeds with `0 sorry` and standard axioms only (`[propext, Quot.sound]` / none) `[pcc:unverified]`. Formalizes `omega_cube_eq_one_of_minpoly`, `omega_sq_eq_neg_succ`, cyclic group laws for `Mu6` (`mu6_mul_assoc`, `mu6_one_mul`, `mu6_mul_one`, `mu6_mul_inv`, `mu6_mul_comm`, `mu6_omega_cube`, `mu6_neg_involution`), exact `ω^2+ω+1≡0 (mod p)` and `λ^2+λ+1≡0 (mod n)` witnesses for all 4 frozen curves, `stack_speedup_sq_identity`, `speedup_sq_chain`, and `multiplicative_stack_strict` `[pcc:unverified]`.
- **Rust (`native/`, `#![forbid(unsafe_code)]`, zero-dep):** `cargo test --release` passes (`2/2` test suites); `cargo clippy --all-targets -- -D warnings` exits `0` with `0` warnings.
- **Why wall-clock breaks even at `20–22` bits:** On `j = 0` curves, `best_of_2_shared_pm` needs `2` candidate x-coordinates (`+1` mul, `+1` sqr) and GLV canonicalization of **both** (`+2` extra muls). On 22-bit curves with `W = 16` batch inversion (`1 inv / 16` steps), the `~8.3%` step savings does not pay for the extra `~4` `F_p` muls/sqrs per step. At larger field sizes where inversion dominates or when using `W <= 8` or fused canonicalization, the balance can shift; this study does not claim a wall-clock win over `rho_glv6_only` `[pcc:unverified]`.
