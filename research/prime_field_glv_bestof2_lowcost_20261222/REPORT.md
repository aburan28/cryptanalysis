# Report: `GLV-BESTOF2-LOWCOST-20261222`

**Verdict:** **`REFUTED_WALL`** `[pcc:unverified]` — Neither low-cost `best_of_2` variant cleared the pre-registered `< 0.96x` pooled wall-clock gate relative to `glv6_only` at `22–24` bits (`glv6_bestof2_cheap_x`: `1.0363x`, 95% CI `[1.0257, 1.0472]`; `glv6_bestof2_shared_batch`: `1.0290x`, 95% CI `[1.0185, 1.0399]`) `[pcc:unverified]`. All `4,800 / 4,800` (`100.0%`) solves passed exact `[x_hat]G == Q` verification with near-zero restarts (max `0.0350`/solve across all 24 cells) `[pcc:unverified]`.

**Key empirical finding:**
1. **`glv6_bestof2_full` replicated PR `#3358`'s step reduction:** pooled `22–24` bit steps ratio `0.9157x` `[0.8766, 0.9570]` (`8.43%` fewer steps than `glv6_only`; `0.5567` vs `0.6145` `steps/sqrt(n)` at `24` bits), while wall-clock was `1.0262x` `[1.0162, 1.0363]` and `ops30` was `1.2692x` `[1.2144, 1.3267]` `[pcc:unverified]`.
2. **Low-cost arithmetic sharply cut `ops30` overhead:** avoiding dual GLV-6 canonicalization lowered `ops30 / glv6_only` from `1.2692x` (`full`) to `1.1847x` (`cheap_x`) and **`1.0906x`** (`shared_batch`, using the exact `ω^2 x = -(x + ωx) mod p` 1-mul identity — a `14.1%` `ops30` drop vs `full`) `[pcc:unverified]`.
3. **Raw uncanonicalized `x` branch scoring lost the step reduction:** both `cheap_x` (`0.9998x` `[0.9562, 1.0455]`) and `shared_batch` (`1.0075x` `[0.9616, 1.0549]`) gave up the `~8.4%` step win of `full` when scoring `mix_x(x_±)` instead of canonical `mix_x(cx_±)` `[pcc:unverified]`.

All empirical numbers carry `[pcc:unverified]`. Zero `PCC-*` IDs are minted. This is a constant-factor toy-scale study (`20..24`-bit prime-order `j = 0` curves); the asymptotic prime-field ECDLP exponent remains `0.50` `[pcc:unverified]`.

## 1. Pre-Registered Falsifier Check (Pooled `22–24` bits, `n = 800` paired solves/arm)

| Arm vs `glv6_only` | Steps Ratio `[pcc:unverified]` | `ops30` Ratio `[pcc:unverified]` | Wall `ns` Ratio `[pcc:unverified]` | Gate (`< 0.96`, CI hi `< 0.99`) |
| --- | --- | --- | --- | --- |
| `glv6_bestof2_full` | `0.9157` `[0.8766, 0.9570]` | `1.2692` `[1.2144, 1.3267]` | `1.0262` `[1.0162, 1.0363]` | Control (`FAIL`) |
| `glv6_bestof2_cheap_x` | `0.9998` `[0.9562, 1.0455]` | `1.1847` `[1.1314, 1.2392]` | `1.0363` `[1.0257, 1.0472]` | **FAIL** |
| `glv6_bestof2_shared_batch` | `1.0075` `[0.9616, 1.0549]` | `1.0906` `[1.0414, 1.1422]` | `1.0290` `[1.0185, 1.0399]` | **FAIL** |
| Exact `[x_hat]G == Q` | `4,800 / 4,800` (`100.0%`) | — | max restarts `0.0350` `< 1.0` | **PASS** |

## 2. Mean Metrics Across `20, 22, 24` Bits (Stream A + A' averaged, `n = 400`/row)

| Bits | Arm | Steps `[pcc:unverified]` | `steps/sqrt(n)` `[pcc:unverified]` | `FPM` `[pcc:unverified]` | `ops10` `[pcc:unverified]` | `ops30` `[pcc:unverified]` | Restarts `[pcc:unverified]` | Wall (ns) `[pcc:unverified]` |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | `glv6_only` | 760.16 | 0.8566 | 6010.84 | 6529.68 | 7567.39 | 0.0075 | 266617 |
| 20 | `glv6_bestof2_full` | 678.63 | 0.7647 | 8069.60 | 8498.48 | 9356.23 | 0.0100 | 268915 |
| 20 | `glv6_bestof2_cheap_x` | 714.90 | 0.8056 | 7076.72 | 7528.34 | 8431.59 | 0.0000 | 264363 |
| 20 | `glv6_bestof2_shared_batch` | 737.58 | 0.8311 | 6541.83 | 7007.63 | 7939.23 | 0.0050 | 264153 |
| 22 | `glv6_only` | 1225.85 | 0.6913 | 9661.35 | 10493.72 | 12158.47 | 0.0075 | 334172 |
| 22 | `glv6_bestof2_full` | 1143.64 | 0.6449 | 13562.08 | 14281.48 | 15720.28 | 0.0225 | 347554 |
| 22 | `glv6_bestof2_cheap_x` | 1225.71 | 0.6912 | 12094.27 | 12865.07 | 14406.67 | 0.0175 | 345079 |
| 22 | `glv6_bestof2_shared_batch` | 1222.24 | 0.6893 | 10815.69 | 11584.42 | 13121.87 | 0.0025 | 340254 |
| 24 | `glv6_only` | 2180.11 | 0.6145 | 17140.89 | 18621.22 | 21581.87 | 0.0275 | 432411 |
| 24 | `glv6_bestof2_full` | 1975.07 | 0.5567 | 23384.06 | 24623.25 | 27101.65 | 0.0350 | 439103 |
| 24 | `glv6_bestof2_cheap_x` | 2179.54 | 0.6144 | 21464.24 | 22831.13 | 25564.93 | 0.0125 | 449336 |
| 24 | `glv6_bestof2_shared_batch` | 2209.15 | 0.6227 | 19518.07 | 20903.54 | 23674.49 | 0.0175 | 448541 |

## 3. Formal Verification & Next Direction

- **Lean 4 (`lean/GlvBestOf2Lowcost.lean`, `leanprover/lean4:v4.34.1`, zero-dep):** `lake build` succeeds with `0 sorry` and standard axioms only (`[propext, Quot.sound]` / none) `[pcc:unverified]`. Formalizes `omega_sq_mul_eq_neg_sum` (exact 1-mul identity `ω^2 x = -(x + ωx)`), `omega_cube_eq_one`, `canon_x_orbit_shift1`, `canon_x_orbit_shift2`, `canon_x_orbit_idempotent`, `canon_x_orbit_le_all`, `crossover_monotone_overhead`, `crossover_monotone_step_ratio`, `crossover_requires_low_overhead_at_92pct`, `cheap_x_strictly_beats_full_budget`, and exact `ω^2+ω+1 ≡ 0 (mod p)` / `λ^2+λ+1 ≡ 0 (mod n)` witnesses for all three frozen curves (20, 22, 24 bits) `[pcc:unverified]`.
- **Rust (`native/`, `#![forbid(unsafe_code)]`, zero-dep):** `cargo test --release` passes (`2/2` tests, including 1,000-sample equivalence of 1-mul vs 2-mul GLV-6 canonicalization per curve); `cargo clippy --all-targets -- -D warnings` exits `0` with `0` warnings.
- **Concrete follow-up:** Combine **canonical-orbit scoring** (`mix_x(cx)`, which kept the `0.9157x` step win) with the **1-mul identity** `ω^2 x = -(x + ωx) mod p` (cutting dual canonicalization from `4` muls to `2` muls without altering the canonical selector), and evaluate at larger primes / smaller batch widths where `F_p` inversion dominates `[pcc:unverified]`.
