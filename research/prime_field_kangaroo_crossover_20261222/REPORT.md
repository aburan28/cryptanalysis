# Kangaroo vs Cycle-Free Pollard's Rho Interval Crossover (`KANGAROO-INTERVAL-CROSSOVER-20261222`)

- **Study ID:** `KANGAROO-INTERVAL-CROSSOVER-20261222`
- **Branch:** `research/prime-kangaroo-crossover-20261222`
- **Standing:** Public synthetic ordinary prime-order curves (`j != 0, 1728`, `20, 22, 24` bits). Every empirical count, ratio, exponent, or finding carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.
- **Verdict:** **FALSIFIER TRIGGERED (`FALSIFIED`)** `[pcc:unverified]` — `kangaroo_tw` beats `cyclefree_pollard_rho` at full interval `alpha = 1.00` in pooled `22–24` bit `ops30` (`0.929941x`) and wall-clock `ns/solve` (`0.908596x`), driven by the 64-vs-17 scalar-multiplication setup gap between `W = 16` parallel DP rho and classic tame/wild kangaroo.

## 1. Headline Findings

1. **Exact verification & liveness:** **`7,200 / 7,200`** blind solves (`Stream A` + independent `Stream A'`, `200` solves/cell across `20, 22, 24` bits and `alpha in {0.50, 0.70, 0.85, 0.95, 1.00}`) satisfy **`[x_hat]G == Q`** with `0` failures and `0` hangs `[pcc:unverified]`.
2. **Walk-step crossover matches theory:** In pure walk steps (`steps / sqrt(n)`), `cyclefree_pollard_rho` strictly beats `kangaroo_tw` at `alpha = 1.00` in `6 / 6` stream-by-bit cells (`1.2609x – 1.3680x`, pooled `22–24` bit **`1.306262x`**) `[pcc:unverified]`. The pooled `22–24` bit step crossover is **`alpha*_steps = 0.9640`** `[pcc:unverified]`, consistent with the ideal asymptotic bound `1 - log_n(8/pi) ≈ 0.939–0.944` shifted upward by `W = 16` DP overhead (`rho` walks `1.52–1.58 * sqrt(n)` vs ideal `1.2533 * sqrt(n)`, while `kangaroo_tw` walks `1.93–2.12 * sqrt(n)` vs ideal `2.00 * sqrt(W_int)`) `[pcc:unverified]`.
3. **Why the frozen `ops30` / wall-clock falsifier fired:** `cyclefree_pollard_rho` (`W = 16` parallel DP walkers + `R = 16` r-adding walk) initializes `64` scalar multiplications (`58k–72k ops30`), representing **`54.7%–54.9%`** of total `ops30` at 20 bits, **`40.1%–40.9%`** at 22 bits, and **`25.9%–27.2%`** at 24 bits `[pcc:unverified]`. By contrast, `kangaroo_tw` initializes `17` scalar multiplications (`6.7k–8.8k ops30`), only **`3.1%–9.5%`** of total `ops30` `[pcc:unverified]`. Consequently, at `alpha = 1.00`, `kangaroo_tw` beats `cyclefree_pollard_rho` in pooled `22–24` bit `ops30` (**`0.929941x`**) and wall time (**`0.908596x`**), even though on `Stream A` at `24` bits `rho` has already flipped ahead (**`1.0313x` ops30**, **`1.0215x` wall**) `[pcc:unverified]`.
4. **Formal Lean 4 crossover proof:** `lean/KangarooCrossover.lean` (core Lean 4, `leanprover/lean4:v4.34.1`, zero external dependencies) proves **10 theorems** (`0 sorry`, standard axioms `propext, Quot.sound` only) establishing the exact equivalence `4 * W < (pi/2) * n <-> 8 * W < pi * n`, strict monotonicity in `W` and `n`, rational enclosure `0.3926 < 31415/80000 < 31416/80000 <= 0.3927`, and concrete `20, 22, 24`-bit interval bounds `[pcc:unverified]`.

## 2. Pooled `22–24` Bit Results vs `cyclefree_pollard_rho` Baseline

Baseline (`cyclefree_pollard_rho`, `alpha = 1.00`, pooled `22–24` bits, `800` solves): `mean_steps = 4,440.8387`, `mean_ops30 = 214,681.7825`, `mean_wall_ns = 585,679.24` `[pcc:unverified]`.

| `alpha` | `mean_steps` | `mean_ops30` | `mean_wall_ns` | `ratio_steps` | `ratio_ops30` | `ratio_wall` | `Stream A ops30` | `Stream A' ops30` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0.50` | `111.88` | `7,026.5` | `21,157.7` | `0.025193x` | `0.032730x` | `0.036125x` | `0.032941x` | `0.032508x` |
| `0.70` | `555.98` | `23,614.1` | `65,369.1` | `0.125197x` | `0.109996x` | `0.111612x` | `0.106754x` | `0.113399x` |
| `0.85` | `1,877.64` | `68,677.2` | `186,116.2` | `0.422811x` | `0.319902x` | `0.317778x` | `0.318435x` | `0.321443x` |
| `0.95` | `4,001.71` | `139,770.4` | `373,929.5` | `0.901115x` | `0.651059x` | `0.638454x` | `0.651876x` | `0.650200x` |
| `1.00` | `5,800.90` | `199,641.4` | `532,146.1` | `1.306262x` | `0.929941x` | `0.908596x` | `0.963980x` | `0.894202x` |

All table entries above carry `[pcc:unverified]`.

## 3. Setup Cost Amortization at `alpha = 1.00`

| Stream | Bits | Algorithm | `mean_steps` | `mean_ops30` | `setup_ops30` | Setup Share | `r_steps` | `r_ops30` | `r_wall` |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `A` | `20` | `cyclefree_pollard_rho` | `1,460.2` | `106,260.0` | `58,072.4` | `54.7%` | `1.0000x` | `1.0000x` | `1.0000x` |
| `A` | `20` | `kangaroo_tw` | `1,960.7` | `71,449.1` | `6,747.3` | `9.4%` | `1.3427x` | `0.6724x` | `0.6372x` |
| `A` | `22` | `cyclefree_pollard_rho` | `2,945.7` | `162,227.9` | `65,020.3` | `40.1%` | `1.0000x` | `1.0000x` | `1.0000x` |
| `A` | `22` | `kangaroo_tw` | `3,934.2` | `137,706.3` | `7,876.3` | `5.7%` | `1.3356x` | `0.8488x` | `0.8203x` |
| `A` | `24` | `cyclefree_pollard_rho` | `6,230.3` | `277,594.6` | `71,994.3` | `25.9%` | `1.0000x` | `1.0000x` | `1.0000x` |
| `A` | `24` | `kangaroo_tw` | `8,408.2` | `286,273.7` | `8,803.4` | `3.1%` | `1.3496x` | `1.0313x` | `1.0215x` |
| `A_prime` | `20` | `cyclefree_pollard_rho` | `1,454.8` | `106,430.7` | `58,413.2` | `54.9%` | `1.0000x` | `1.0000x` | `1.0000x` |
| `A_prime` | `20` | `kangaroo_tw` | `1,990.2` | `72,554.5` | `6,879.7` | `9.5%` | `1.3680x` | `0.6817x` | `0.6574x` |
| `A_prime` | `22` | `cyclefree_pollard_rho` | `2,821.7` | `157,508.2` | `64,384.0` | `40.9%` | `1.0000x` | `1.0000x` | `1.0000x` |
| `A_prime` | `22` | `kangaroo_tw` | `3,591.0` | `126,109.1` | `7,605.1` | `6.0%` | `1.2727x` | `0.8007x` | `0.7562x` |
| `A_prime` | `24` | `cyclefree_pollard_rho` | `5,765.7` | `261,396.5` | `71,129.1` | `27.2%` | `1.0000x` | `1.0000x` | `1.0000x` |
| `A_prime` | `24` | `kangaroo_tw` | `7,270.1` | `248,476.5` | `8,562.4` | `3.4%` | `1.2609x` | `0.9506x` | `0.9227x` |

All table entries above carry `[pcc:unverified]`.

## 4. Frozen Falsifier & Prediction Audit

| Item | Frozen Criterion | Observed | Status |
| --- | --- | --- | --- |
| **Falsifier** | `kangaroo` beats `rho` at `alpha = 1.00` OR fails at `alpha = 0.70` (pooled `22–24`b `ops30` & wall) | At `1.00`: `0.929941x` ops30, `0.908596x` wall (beats `rho`); at `0.70`: `0.109996x` ops30, `0.111612x` wall `[pcc:unverified]` | **TRIGGERED (`FALSIFIED`)** |
| **P1** (`alpha = 1.00`) | `kangaroo / rho > 1.25x` in steps, `ops30`, wall | Steps `1.306262x` (holds), `ops30` `0.929941x` (fails), wall `0.908596x` (fails) `[pcc:unverified]` | Mixed (setup gap) |
| **P2** (`alpha = 0.50, 0.70`) | `< 0.15x` at `0.50`, `< 0.50x` at `0.70` | `0.025–0.036x` at `0.50`, `0.110–0.125x` at `0.70` `[pcc:unverified]` | Consistent |
| **P3** (`alpha*` band) | `0.75 <= alpha* <= 0.95` | `alpha*_steps = 0.9640`, `ops30`/`wall` `> 1.00` pooled `22–24`b `[pcc:unverified]` | Shifted by DP/setup |
| **P4** (verification) | `100%` `[x_hat]G == Q`, `0` hangs | `7,200 / 7,200` (`100.0%`) `[pcc:unverified]` | Consistent |
| **P5** (A vs A' replication) | Same sign, `±20%` relative | Max relative diff `< 8%` across all alphas (`0.9640x` vs `0.8942x` at `1.00`) `[pcc:unverified]` | Consistent |

## 5. Reproduction & Artifacts

- **Frozen protocol:** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` (Commit 1: `e6f4b606b0fe042def51aa86b814a89e5fbd3a7a`).
- **Implementation:** `native/` (zero-dep Rust, `#![forbid(unsafe_code)]`, 3/3 release tests pass, 0 clippy warnings) and `lean/KangarooCrossover.lean` (zero-dep Lean 4 `v4.34.1`, 10 theorems, `0 sorry`, standard axioms only) (Commit 2: `b20f0536fd730e131c685cd225ed3d7a1e3d9e59`).
- **Measurements:** `results/measurements.json`, `benchmarks/records/20261222T2239Z-kangaroo-interval-crossover.json`.
- **Audit:** `ledger.jsonl` verified with `/home/adamburan/work/otto/bin/otto audit --reverify` `[pcc:unverified]`.
- **Follow-up:** To measure the pure asymptotic `ops30`/wall-clock crossover without setup dominance, repeat at `26–28` bits or compare against a single-walk Brent cycle-free rho (`2` initial scalar muls instead of `64`).
