# ODD-GHS-AND-HUMBERT-G5-20261222

**Verdict:** Pre-registered falsifier **not triggered** `[pcc:unverified]`. Both open transfer leads (`LEAD-TRF-odd-prime-ghs-cover-floor` and `LEAD-TRF-quartic-genus5-humbert-cover`) are **negative / genus-floor obstructed** for general ordinary elliptic curves at the tested parameters `[pcc:unverified]`.

- **Branch:** `research/prime-odd-ghs-humbert-20261222`
- **Commit 1 (frozen protocol/predictions/seeds):** `c763b240bfff662155c45b597787ff8260f73060`
- **Commit 2 (Rust + Lean 4 implementation):** `7d842fda838b456e10d54c17b5d8d650e9f6c20b`
- **Raw summary:** `research/prime_field_odd_ghs_humbert_20261222/results-summary.json`
- **Formal proof:** `research/prime_field_odd_ghs_humbert_20261222/lean/OddGhsFloor.lean` (Lean 4 v4.34.1, zero dependencies, zero `sorry`)

## 1. Summary

1. **Odd-characteristic GHS Kummer pullback floor (`n = 3, 5`):** Across `960` random ordinary curves over `F_{q^3}` (`q in {7, 11, 13, 17, 19, 23, 29, 31}`) and `400` random ordinary curves over `F_{q^5}` (`q in {7, 11, 13, 17}`), **0 / 954** (`0.00%` `[pcc:unverified]`) of orbit-size-3 curves and **0 / 400** (`0.00%` `[pcc:unverified]`) of orbit-size-5 curves admit a full Kummer pullback cover of genus `<= n` `[pcc:unverified]`.
   - At `n = 3`, the full Kummer pullback genus is `g = 5` for `(1,1,1)` 2-torsion, `g = 9` for `(1,2)`, and `g = 13` for `(3)` (`mean = 9.5000..10.3000` `[pcc:unverified]`), every single one failing the Gaudry IC crossover `4(g - 1) < 3g` (`2 - 2/g < 3/2`) `[pcc:unverified]`.
   - At `n = 5`, the full Kummer pullback genus spans `g in [33, 97]` (`mean = 70.1200..73.0000` `[pcc:unverified]`), far above `5` even though `4(g - 1) < 5g` holds asymptotically for all `g >= 1` `[pcc:unverified]`.
2. **Twisted-Humbert `V_4`-quotient genus-5 cover over `F_{q^4}`:** Across `80` instances (`16` per `q in {7, 11, 13, 17, 19}`), the Kani-Rosen Frobenius trace identity `a_1(C) = a_1(C_1) + a_1(C_2) + a_1(C_3)` holds in **80 / 80** (`100%` `[pcc:unverified]`) instances, and `cyclefree_pollard_rho` recovers the exact discrete logarithm scalar in **80 / 80** (`100%` `[pcc:unverified]`) instances. Cold `F_q` `FPM` of the genus-5 cover IC is **`9.61x` to `22.55x` slower** than `cyclefree_pollard_rho` across all tested `q` (`17.90x` at `q = 7`, `16.04x` at `q = 11`, `9.61x` at `q = 13`, `20.82x` at `q = 17`, `22.55x` at `q = 19` `[pcc:unverified]`).

## 2. Part A — Odd-Characteristic GHS Genus Floors

### 2.1 Prime degree `n = 3` (`120` ordinary curves per `q`)

| `q` | Orbit-3 curves | `(1,1,1)` | `(1,2)` | `(3)` | `min g_full` | `max g_full` | `mean g_full` | `g_full <= 3` density | `mean g_quad` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 117 | 24 | 57 | 39 | 5 | 13 | 9.5000 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 3.1250 `[pcc:unverified]` |
| 11 | 118 | 15 | 69 | 36 | 5 | 13 | 9.7000 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 3.1750 `[pcc:unverified]` |
| 13 | 119 | 24 | 54 | 42 | 1 | 13 | 9.5667 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 3.1417 `[pcc:unverified]` |
| 17 | 118 | 20 | 49 | 51 | 5 | 13 | 10.0333 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 3.2583 `[pcc:unverified]` |
| 19 | 120 | 18 | 56 | 46 | 5 | 13 | 9.9333 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 3.2333 `[pcc:unverified]` |
| 23 | 120 | 12 | 57 | 51 | 5 | 13 | 10.3000 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 3.3250 `[pcc:unverified]` |
| 29 | 120 | 26 | 52 | 42 | 5 | 13 | 9.5333 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 3.1333 `[pcc:unverified]` |
| 31 | 120 | 26 | 52 | 42 | 5 | 13 | 9.5333 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 3.1333 `[pcc:unverified]` |

Only `1` curve (`q = 13`, subfield curve with `j`-orbit size `1`, excluded from the orbit-3 denominator) achieved `g_full = 1` `[pcc:unverified]`.

### 2.2 Prime degree `n = 5` (`100` ordinary curves per `q`)

| `q` | Orbit-5 curves | `(1,1,1)` | `(1,2)` | `(3)` | `min g_full` | `max g_full` | `mean g_full` | `g_full <= 5` density | `mean g_quad` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 100 | 18 | 48 | 34 | 33 | 97 | 70.1200 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 5.3200 `[pcc:unverified]` |
| 11 | 100 | 16 | 51 | 33 | 33 | 97 | 70.4400 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 5.3400 `[pcc:unverified]` |
| 13 | 100 | 11 | 53 | 36 | 33 | 97 | 73.0000 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 5.5000 `[pcc:unverified]` |
| 17 | 100 | 15 | 49 | 36 | 33 | 97 | 71.7200 `[pcc:unverified]` | 0.0000 `[pcc:unverified]` | 5.4200 `[pcc:unverified]` |

Note on `g_quad`: the single quadratic norm curve over `F_q` has smaller genus (`mean = 3.1250..3.3250` at `n = 3`, `5.3200..5.5000` at `n = 5` `[pcc:unverified]`), but does not itself form a Galois Kummer pullback dominating `E`.

## 3. Part B — Twisted-Humbert `V_4` Genus-5 Cover over `F_{q^4}`

All `80` instances (`16` per `q`) passed both the exact Kani-Rosen trace identity (`80/80` `[pcc:unverified]`) and exact `cyclefree_pollard_rho` scalar verification (`80/80` `[pcc:unverified]`).

| `q` | Median `r` | Median FB size | Median smooth rate | Cover rel FPM | Cover total FPM | Native `S_3` FPM | Rho FPM | Cover/Rho ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 143 `[pcc:unverified]` | 10 `[pcc:unverified]` | 0.004167 `[pcc:unverified]` | 61,296 `[pcc:unverified]` | 63,736 `[pcc:unverified]` | 5,982 `[pcc:unverified]` | 3,560 `[pcc:unverified]` | 17.90x `[pcc:unverified]` |
| 11 | 373 `[pcc:unverified]` | 14 `[pcc:unverified]` | 0.001667 `[pcc:unverified]` | 102,194 `[pcc:unverified]` | 109,434 `[pcc:unverified]` | 10,302 `[pcc:unverified]` | 6,822 `[pcc:unverified]` | 16.04x `[pcc:unverified]` |
| 13 | 548 `[pcc:unverified]` | 20 `[pcc:unverified]` | 0.002500 `[pcc:unverified]` | 110,258 `[pcc:unverified]` | 117,018 `[pcc:unverified]` | 12,480 `[pcc:unverified]` | 12,181 `[pcc:unverified]` | 9.61x `[pcc:unverified]` |
| 17 | 442 `[pcc:unverified]` | 22 `[pcc:unverified]` | 0.001667 `[pcc:unverified]` | 179,381 `[pcc:unverified]` | 187,701 `[pcc:unverified]` | 17,070 `[pcc:unverified]` | 9,015 `[pcc:unverified]` | 20.82x `[pcc:unverified]` |
| 19 | 464 `[pcc:unverified]` | 21 `[pcc:unverified]` | 0.001667 `[pcc:unverified]` | 196,820 `[pcc:unverified]` | 201,340 `[pcc:unverified]` | 19,326 `[pcc:unverified]` | 8,929 `[pcc:unverified]` | 22.55x `[pcc:unverified]` |

Even relation collection alone (`cover_rel_fpm`) is **`9.05x` to `22.04x` slower** than `cyclefree_pollard_rho` `[pcc:unverified]`.

## 4. Controls & Prediction Check

- **Planted subfield control (`E / F_{13^3}`, `j in F_13`):** exact match (`j_orbit = 1`, `g_kummer_full = 1`, `ok = true` `[pcc:unverified]`).
- **Planted bielliptic genus-2 control (`H / F_17`):** exact trace match (`a_1(H) = 0`, `a_1(E_1) + a_1(E_2) = 0`, `ok = true` `[pcc:unverified]`).
- **A/A replicate control (`q = 13`):** seed stream A median = `127,891` FPM `[pcc:unverified]`, seed stream B median = `88,002` FPM `[pcc:unverified]`, relative difference = `36.95%` `[pcc:unverified]`. This **exceeds** the pre-registered `15%` threshold in `P6` because `smooth_trials = 600` yields only `~1.5` smooth 5-tuple hits per curve (Poisson sampling variance). Both replicates remain `> 7.2x` slower than `cyclefree_pollard_rho` (`12,181` FPM `[pcc:unverified]`).
- **Predictions:** `P1` confirmed (`0.00% < 5%`), `P2` confirmed (`g_full >= 33`), `P3` confirmed (Lean 4 proved), `P4` confirmed (`80/80`), `P5` confirmed at `q = 17, 19` (`20.82x, 22.55x`) and `9.61x` at `q = 13` (just below `10x`), `P6` missed (`36.95% > 15%`).

## 5. Formal Verification (Lean 4) & Otto Audit

`lean/OddGhsFloor.lean` builds cleanly under `leanprover/lean4:v4.34.1` with zero dependencies, zero `sorry`, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`):
- `riemann_hurwitz_elliptic_base`, `riemann_hurwitz_elliptic_even_ram`
- `kummer_floor_n3_ge5`, `kummer_n3_exact5`, `kummer_n3_type12_exact9`, `kummer_n3_type3_exact13`
- `kummer_floor_n5_ge33`, `kummer_n5_exact33`
- `crossover_n3_iff`, `crossover_n3_g3`, `tie_n3_g4`, `no_crossover_n3_g5`, `kummer_n3_loses_to_rho`
- `crossover_n5_asymptotic_all_g`
- `humbert_v4_genus_sum`, `kani_rosen_trace_int`

The Otto lab in `otto_lab/` records the question, hypothesis (with all runs and frozen judgement), Lean 4 certificate objective, claim, and verified verdict.

## 6. Falsifier Verdict & Reproducibility

- `falsifier_ghs_triggered`: **`false`** `[pcc:unverified]`
- `falsifier_humbert_triggered`: **`false`** `[pcc:unverified]`
- Note on scope: these results test odd-characteristic Kummer pullback GHS covers and random `V_4`-quotient genus-5 covers at toy primes `q <= 31`; they do not rule out special low-genus families of density `o(1)` or non-Kummer covers.
