# Prime-Field Pollard Rho Negation-Map Cycle-Escape Ablation (`RHO-NEG-ESCAPE-ABLATION-20261222`)

- **Study ID:** `RHO-NEG-ESCAPE-ABLATION-20261222`
- **Branch:** `research/prime-rho-neg-escape-ablation-20261222`
- **Standing:** Generic ordinary prime-order curves (`j != 0, 1728`, `20, 22, 24` bits, `W = 16` parallel DP walkers, blind `Stream A` + independent `Stream A'`, `n = 200` solves/stream/cell = `4,800` total solves). All empirical counts, ratios, exponents, and findings carry `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Verdict & Falsifier Outcome

**FALSIFIER TRIGGERED (FALSIFIED).** Under the frozen `PROTOCOL.md` rule:

1. **Step-count threshold (`< 0.78x` pooled `steps` vs `rho_plain_no_neg` at `22–24` bits):** Only `rho_neg_r32_doubling` clears the point threshold at `0.767882x` (95% CI `[0.733386, 0.803954]`) `[pcc:unverified]`. Both `r = 16` negation-map variants fail: `rho_neg_doubling_escape` measures `0.846935x` (95% CI `[0.802979, 0.894463]`) and `rho_neg_tag_perturb` measures `0.907300x` (95% CI `[0.856036, 0.962011]`) `[pcc:unverified]`.
2. **Wall-clock threshold (`< 0.96x` pooled `ns/solve` vs `rho_neg_doubling_escape` at `22–24` bits, upper 95% CI `< 0.99`):** Neither alternative escape variant beats `rho_neg_doubling_escape`: `rho_neg_tag_perturb` measures `1.020273x` (95% CI `[0.997814, 1.044618]`) and `rho_neg_r32_doubling` measures `1.259774x` (95% CI `[1.238905, 1.281582]`) `[pcc:unverified]`.
3. **Correctness & liveness:** **`4,800 / 4,800`** blind solves pass exact `[x]G == Q` verification and match the planted secret scalar with **`0` hangs** `[pcc:unverified]`.

## 2. Experimental Curves

Each curve is deterministically generated from `SEEDS.json`, verified prime-order (`n` prime, `n != p`, nonsingular, `j != 0, 1728`, `[n]G == O`), and counted exactly via Legendre symbols `[pcc:unverified]`.

| Bits | `p` | `a` | `b` | `n` | `j(E)` | `dp_bits` |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 817529 | 435220 | 11497 | 816769 | 576977 | 4 |
| 22 | 3053119 | 1305293 | 1248887 | 3053483 | 2631977 | 5 |
| 24 | 10810087 | 4633532 | 6007414 | 10809493 | 3601746 | 6 |

## 3. Pooled `22–24` Bit Headline Ratios (95% Bootstrap CIs, `2,000` resamples)

| Arm | `steps / plain` `[95% CI]` | `ns / plain` `[95% CI]` | `steps / doubling` `[95% CI]` | `ns / doubling` `[95% CI]` | Mean restarts (`22–24`b) |
|---|---|---|---|---|---:|
| `rho_plain_no_neg` | `1.0000 [1.0000, 1.0000]` `[pcc:unverified]` | `1.0000 [1.0000, 1.0000]` `[pcc:unverified]` | `1.1807 [1.1208, 1.2476]` `[pcc:unverified]` | `0.9145 [0.8975, 0.9309]` `[pcc:unverified]` | `0.0000` `[pcc:unverified]` |
| `rho_neg_doubling_escape` | `0.8469 [0.8030, 0.8945]` `[pcc:unverified]` | `1.0934 [1.0743, 1.1130]` `[pcc:unverified]` | `1.0000 [1.0000, 1.0000]` `[pcc:unverified]` | `1.0000 [1.0000, 1.0000]` `[pcc:unverified]` | `1.9450` `[pcc:unverified]` |
| `rho_neg_tag_perturb` | `0.9073 [0.8560, 0.9620]` `[pcc:unverified]` | `1.1156 [1.0932, 1.1403]` `[pcc:unverified]` | `1.0713 [1.0030, 1.1414]` `[pcc:unverified]` | `1.0203 [0.9978, 1.0446]` `[pcc:unverified]` | `0.3275` `[pcc:unverified]` |
| `rho_neg_r32_doubling` | `0.7679 [0.7334, 0.8040]` `[pcc:unverified]` | `1.3775 [1.3596, 1.3948]` `[pcc:unverified]` | `0.9067 [0.8626, 0.9536]` `[pcc:unverified]` | `1.2598 [1.2389, 1.2816]` `[pcc:unverified]` | `0.8975` `[pcc:unverified]` |

## 4. Per-Cell Measurements (`Stream A` and `Stream A'`, `n = 200` solves/cell)

| Bits | Stream | Arm | `steps/sqrt(n)` | Restarts | Escapes | `ops30` | `ns/solve` | `[x]G == Q` `[pcc:unverified]` |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 20 | A | `rho_plain_no_neg` | `1.5770` `[pcc:unverified]` | `0.0050` | `0.00` | `51674.3` | `181857` | `200/200` |
| 20 | A | `rho_neg_doubling_escape` | `1.2139` `[pcc:unverified]` | `1.8850` | `30.54` | `39776.5` | `192235` | `200/200` |
| 20 | A | `rho_neg_tag_perturb` | `1.1993` `[pcc:unverified]` | `0.1800` | `32.90` | `39297.6` | `186022` | `200/200` |
| 20 | A | `rho_neg_r32_doubling` | `1.1911` `[pcc:unverified]` | `0.9050` | `16.27` | `39029.1` | `259717` | `200/200` |
| 20 | A' | `rho_plain_no_neg` | `1.5102` `[pcc:unverified]` | `0.0000` | `0.00` | `49485.6` | `179706` | `200/200` |
| 20 | A' | `rho_neg_doubling_escape` | `1.2485` `[pcc:unverified]` | `1.9900` | `31.52` | `40912.5` | `192494` | `200/200` |
| 20 | A' | `rho_neg_tag_perturb` | `1.2547` `[pcc:unverified]` | `0.2500` | `34.82` | `41112.6` | `187181` | `200/200` |
| 20 | A' | `rho_neg_r32_doubling` | `1.1395` `[pcc:unverified]` | `0.9600` | `15.20` | `37339.6` | `257658` | `200/200` |
| 22 | A | `rho_plain_no_neg` | `1.5231` `[pcc:unverified]` | `0.0000` | `0.00` | `49909.3` | `240818` | `200/200` |
| 22 | A | `rho_neg_doubling_escape` | `1.2586` `[pcc:unverified]` | `2.0050` | `59.52` | `41240.8` | `260640` | `200/200` |
| 22 | A | `rho_neg_tag_perturb` | `1.3212` `[pcc:unverified]` | `0.3250` | `73.33` | `43292.8` | `259356` | `200/200` |
| 22 | A | `rho_neg_r32_doubling` | `1.1419` `[pcc:unverified]` | `1.0000` | `29.24` | `37416.3` | `336521` | `200/200` |
| 22 | A' | `rho_plain_no_neg` | `1.5227` `[pcc:unverified]` | `0.0000` | `0.00` | `49896.4` | `242566` | `200/200` |
| 22 | A' | `rho_neg_doubling_escape` | `1.2502` `[pcc:unverified]` | `1.8850` | `59.67` | `40966.1` | `261400` | `200/200` |
| 22 | A' | `rho_neg_tag_perturb` | `1.2851` `[pcc:unverified]` | `0.3150` | `70.00` | `42110.9` | `259830` | `200/200` |
| 22 | A' | `rho_neg_r32_doubling` | `1.1579` `[pcc:unverified]` | `0.7900` | `29.59` | `37940.9` | `340132` | `200/200` |
| 24 | A | `rho_plain_no_neg` | `1.6580` `[pcc:unverified]` | `0.0000` | `0.00` | `54328.5` | `311255` | `200/200` |
| 24 | A | `rho_neg_doubling_escape` | `1.3219` `[pcc:unverified]` | `1.9050` | `107.88` | `43314.8` | `334710` | `200/200` |
| 24 | A | `rho_neg_tag_perturb` | `1.5223` `[pcc:unverified]` | `0.2800` | `153.28` | `49881.7` | `356555` | `200/200` |
| 24 | A | `rho_neg_r32_doubling` | `1.2247` `[pcc:unverified]` | `0.9550` | `58.17` | `40130.6` | `416167` | `200/200` |
| 24 | A' | `rho_plain_no_neg` | `1.5125` `[pcc:unverified]` | `0.0000` | `0.00` | `49560.6` | `293294` | `200/200` |
| 24 | A' | `rho_neg_doubling_escape` | `1.4010` `[pcc:unverified]` | `1.9850` | `111.07` | `45906.7` | `332842` | `200/200` |
| 24 | A' | `rho_neg_tag_perturb` | `1.4378` `[pcc:unverified]` | `0.3900` | `145.68` | `47114.0` | `337968` | `200/200` |
| 24 | A' | `rho_neg_r32_doubling` | `1.2306` `[pcc:unverified]` | `0.8450` | `59.05` | `40325.3` | `405799` | `200/200` |

## 5. Mechanism Interpretation

- **Table size `r = 32` halves fruitless-cycle overhead:** Moving from `r = 16` (`rho_neg_doubling_escape`) to `r = 32` (`rho_neg_r32_doubling`) cuts mean restarts from `1.9450` to `0.8975` (`-53.9%`) and cuts pooled steps by `9.33%` (`0.9067x` `[0.8626, 0.9536]`) `[pcc:unverified]`. It is the only arm reaching `< 0.78x` pooled steps vs `rho_plain_no_neg` (`0.7679x`) `[pcc:unverified]`.
- **Setup-cost crossover in wall clock:** At `20–24` bits, constructing `32` random `a_j G + b_j Q` step-table entries via full scalar multiplication dominates solve latency relative to `W = 16` batch-inverted rounds, making `rho_neg_r32_doubling` `1.2598x` slower in wall-clock `ns/solve` than `rho_neg_doubling_escape` despite running fewer group steps `[pcc:unverified]`.
- **Tag perturbation trades restarts for extra step escapes:** `rho_neg_tag_perturb` eliminates `83.2%` of fruitless-cycle restarts (`0.3275` vs `1.9450`), yet pays extra `T_{j2}` transition steps during 2-cycle escapes, pushing pooled steps to `0.9073x` vs plain (`1.0713x` vs doubling) `[pcc:unverified]`.
- **Stream A vs A' consistency (P5):** All `(bits, arm)` cells agree within `10%` across independent streams; the largest gap is `9.2%` at `24`b `rho_plain_no_neg` (`1.6580` vs `1.5125`) `[pcc:unverified]`.

## 6. Lean 4 Formalization Summary

`lean/RhoNegEscape.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):

- `neg_involutive`, `neg_orbit_nodup`, `neg_orbit_closed` (negation orbit `{P, -P}` has size exactly 2 away from 2-torsion).
- `canonical_repr_eq` (canonical `y <= p/2` collision implies `y_1 = y_2` or `y_1 + y_2 = p`).
- `birthday_speedup_sq`, `inv_sqrt2_lt_078`, `inv_sqrt2_tight_bounds`, `orbit_collapse_strict` (exact integer form of `1/sqrt(2)` speedup and `0.70 < 1/sqrt(2) < 0.71 < 0.78`) `[pcc:unverified]`.
- `doubling_escape_breaks_two_cycle`, `bounded_restart_terminates` (stateless escape strictly leaves `{x, -x}` and bounded restart caps total steps at `K * (B + 1)`).
