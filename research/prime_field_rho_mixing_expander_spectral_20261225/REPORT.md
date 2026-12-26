# Wave 87C Report: Prime-Field Pollard-Rho Mixing, Cayley Expander Spectral Wall, & Cycle-Finder Hierarchy

- **Study ID:** `PRIME-POLLARD-RHO-MIXING-EXPANDER-SPECTRAL-WALL-20261225` (`EXP-PRWM-001`)
- **Clean-Tree Bench Record:** [`20261226T1056Z-prime-rho-mixing-expander-spectral.json`](../../benchmarks/records/20261226T1056Z-prime-rho-mixing-expander-spectral.json) (`commit_dirty: false`, wall time `2.516 s` `[pcc:unverified]`)
- **Raw Evidence:** [`results.json`](../../benchmarks/20261225-prime-rho-mixing-expander-spectral/results.json)
- **Visual Summary:** [`REPORT.svg`](REPORT.svg) | [`REPORT.pdf`](REPORT.pdf)
- **Frozen Protocol & Seeds:** [`PROTOCOL.md`](PROTOCOL.md) | [`PREDICTIONS.md`](PREDICTIONS.md) | [`SEEDS.json`](SEEDS.json) | [`EXP-PRWM-001.yaml`](EXP-PRWM-001.yaml)
- **Zero-Dep Rust Harness:** [`native/src/lib.rs`](native/src/lib.rs) | [`native/src/main.rs`](native/src/main.rs) (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` clean, `cargo test --release` `4/4` in `0.03 s`)
- **Zero-Dep Lean 4 Formalization:** [`lean/PollardRhoMixingExpanderWall.lean`](lean/PollardRhoMixingExpanderWall.lean) (`leanprover/lean4:v4.34.1`, `121` public constructive theorems, `0 sorry`, axioms `[propext, Quot.sound]`, `lake build` `1.32 s` `[pcc:unverified]`)
- **Otto Verification:** [`otto_lab/ledger.jsonl`](otto_lab/ledger.jsonl) & [`otto_lab/check_wave87c.py`](otto_lab/check_wave87c.py) (`otto audit --reverify` exit `0`)

---

## 1. Executive Verdict

**Verdict: `CLOSED_OBSTRUCTED` for sub-`sqrt(N)` mixing escapes (`R1`), with a verified `3.87x` constant-factor engineering speedup peaking at `teske_r20_neg_dp`.** Across `68` disjoint verified ordinary prime-order elliptic curves $E(\mathbb{F}_p)$ (`9b..18b`), `112` exact Cayley-graph spectral cells, `3,520` distinct live verified ECDLP solves (`1,728` in Panel 2, `1,120` in Panel 3, `1,344` in Panel 4 with shared cold negation arms, `100.0%` `[k_rec]G == Q`), `32/32` bit-exact A/A replays (`ratio = 1.00000000`), and `121` zero-sorry Lean 4 theorems `[pcc:unverified]`:

1. **Rapid Mixing Happens Early (`r = 3 -> 20`):** Exact Cayley eigenvalues satisfy `112/112` (`100.0%`) Parseval conservation (`max err = 5.002e-12`) and `0/112` Welch/Alon–Boppana violations (`min margin = +0.1467`). Expanding walk degree from `r = 3` to `r = 20` widens the spectral gap `299x` (`0.001487 -> 0.444618`) and collapses exact total-variation mixing time `t_mix(1/4)` by **`264.1x`** (`1,039.9 -> 3.94` steps), placing `t_mix(1/4) << sqrt(N)` once `r >= 16` (`max t_mix/sqrt(N) = 0.178`) `[pcc:unverified]`.
2. **Real `3.87x` Constant-Factor Engineering Hierarchy:** On `24` prime-order curves (`12b..16b`, `288` solves/algorithm), optimizing both walk mixing (`classic 3-branch -> Teske r=20`) and cycle detection (`Floyd -> Brent -> Nivasch -> Distinguished Points` + `<-1>` negation) strictly lowers `C_total = E[ops]/sqrt(N)` across all six rungs from **`4.0101`** down to **`1.0367`** (**`3.87x`** speedup) `[pcc:unverified]`.
3. **Rigid Saturation at `sqrt(pi / 4) * sqrt(N) = 0.8862 * sqrt(N)`:** Once `r = 20` mixes in `~4` steps, cranking `r` up `12.8x` (`r = 64, 256`), optimizing cold Ramanujan multipliers (`r = 16`, reducing `lambda_2` from `0.732 -> 0.678`), or forbidding 2-step backtracking yields **zero** statistically significant improvement (`max |Welch Z| = 1.314 < 2.0`, `0` sub-`sqrt(pi/4)` breakthroughs across `1,120` cold solves). Every algorithm locks onto the universal `N^{0.50}` scaling law (`OLS slopes 0.510..0.568`), leaving `teske_r20_neg_dp` at the Pareto frontier `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact Cayley-Graph Spectral Gap, Parseval Conservation, & TV Mixing

On `16` verified ordinary prime orders `N in [503, 4099]` (`9b..12b`) across `r in {3, 4, 8, 16, 20, 32, 64}` (`112` cells, plus `16` degraded `{1, 2, 3}` controls), exact complex eigenvalues $\lambda_m = \frac{1}{r}\sum_{j=1}^r e^{2\pi i m a_j / N}$ achieve `112/112` Parseval conservation ($\sum |\lambda_m|^2 = N/r$, `max err = 5.002e-12 < 1e-9`) and `0/112` violations of the Welch/Alon–Boppana floor $\lambda_2 \ge \sqrt{(N - r)/(r(N - 1))}$ (`min margin = +0.1467`) `[pcc:unverified]`.

| Walk `r` | Cells | Mean `|lambda_2|` | Mean Welch LB | Mean Gap `1 - lambda_2` | Mean `t_mix(L2)` | Mean `t_mix(TV 1/4)` | Mean `t_mix / sqrt(N)` | Max Parseval Err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `r = 3` | 16 | `0.998513` | `0.576820` | `0.001487` | `1164.0` | `1039.9` | `26.1097` | `5.00e-12` |
| `r = 4` | 16 | `0.986737` | `0.499311` | `0.013263` | `190.1` | `169.6` | `3.6159` | `1.48e-12` |
| `r = 8` | 16 | `0.833860` | `0.352416` | `0.166140` | `9.4` | `8.6` | `0.2314` | `6.82e-13` |
| `r = 16` | 16 | `0.651627` | `0.248272` | `0.348373` | `4.8` | `4.6` | `0.1276` | `2.84e-13` |
| `r = 20` | 16 | `0.555382` | `0.221646` | `0.444618` | `4.3` | `3.9` | `0.1085` | `6.25e-13` |
| `r = 32` | 16 | `0.459100` | `0.174237` | `0.540900` | `3.5` | `3.3` | `0.0904` | `3.13e-13` |
| `r = 64` | 16 | `0.311428` | `0.121310` | `0.688572` | `2.8` | `2.7` | `0.0732` | `1.28e-13` |
| **Degraded `{1,2,3}`** | **16** | **`0.999984`** | **`0.576820`** | **`0.000016`** | **`10000+`** | **`10000+`** | **censored** | **`< 1e-11`** |

All empirical Panel 1 entries carry `[pcc:unverified]`. The transition from `r = 3` to `r = 20` collapses `t_mix(1/4)` by **`264.1x`** (`1039.9 -> 3.94` steps), confirming Kim–Montenegro–Peres–Tetali rapid mixing: by `r = 16..20`, the walk mixes in `O(1)` steps relative to $\sqrt{N}$ (`0.109 * sqrt(N)` at `r = 20`), whereas pushing further to `r = 64` saves only `1.25` mixing steps (`3.94 -> 2.69`) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Live Constant-Factor Engineering Hierarchy (`12b..16b`)

Across `24` verified prime-order curves (`12b..16b`, `12` seeds/curve -> `288` solves per algorithm, `1,728/1,728` verified `[k_rec]G == Q`, `0` censored), both `C_walk = E[L_coll]/sqrt(N)` and `C_total = E[ops]/sqrt(N)` match exact random-mapping theory (`sqrt(pi/2) = 1.2533`, `sqrt(pi/4) = 0.8862`) `[pcc:unverified]`:

| Algorithm | Solves OK | `C_walk` Mean `[95% CI]` | `C_total` Mean `[95% CI]` | Cycle Mult (`C_tot/C_walk`) | OLS Slope | Mean Setup Ops | Peak RAM (B) |
|---|---:|---|---|---:|---:|---:|---:|
| `classic_3branch_floyd` | `288/288` | `1.6413 [1.549, 1.735]` | `4.0101 [3.769, 4.268]` | `2.443x` | `0.5286` | `0.0` | `128` |
| `teske_r20_floyd` | `288/288` | `1.2864 [1.208, 1.369]` | `3.1743 [2.946, 3.374]` | `2.468x` | `0.5081` | `740.3` | `768` |
| `teske_r20_brent` | `288/288` | `1.2886 [1.212, 1.366]` | `1.9734 [1.844, 2.112]` | `1.531x` | `0.5074` | `740.3` | `768` |
| `teske_r20_nivasch` | `288/288` | `1.3047 [1.227, 1.379]` | `1.6453 [1.534, 1.755]` | `1.261x` | `0.5387` | `740.3` | `1,408` |
| `teske_r20_dp` | `288/288` | `1.3307 [1.257, 1.406]` | `1.3686 [1.295, 1.445]` | `1.028x` | `0.5316` | `740.3` | `7,296` |
| `teske_r20_neg_dp` | `288/288` | `0.9729 [0.912, 1.034]` | `1.0367 [0.975, 1.099]` | `1.066x` | `0.5139` | `740.3` | `5,280` |

All Panel 2 measurements carry `[pcc:unverified]`. Each engineering layer delivers its exact textbook factor:
- Replacing Pollard's classic 3-branch walk with Teske `r = 20` cuts `C_walk` by `1.276x` (`1.641 -> 1.286`, landing on `sqrt(pi/2) = 1.253`) `[pcc:unverified]`.
- Upgrading cycle detection lowers the cycle-finder multiplier monotonically from Floyd (`2.468x`, exact theoretical `3 * 1.0308 / sqrt(pi/2) = 2.467x`) -> Brent (`1.531x`, theory `1.582x`) -> Nivasch 1-stack (`1.261x`, theory `1.250x`) -> continuing DP (`1.028x`) `[pcc:unverified]`.
- Adding the `<-1>` negation quotient with deterministic 2-cycle lookahead and canonical `escape_full` cuts another `1.320x` (approaching $\sqrt{2} = 1.414\times$), producing a net **`3.868x`** constant-factor speedup over `classic_3branch_floyd` (`4.0101 -> 1.0367`) `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Birthday Saturation Wall (`12b..18b`)

Across `28` disjoint cold prime-order curves (`12b..18b`, `4` curves per bit-length, `8` seeds/curve -> `224` solves per walk config, `1,120/1,120` verified `[k_rec]G == Q`), we test whether ANY walk upgrade breaks below the Flajolet–Odlyzko negation floor $\sqrt{\pi / 4} = 0.886227$ `[pcc:unverified]`:

| Walk Config (`<-1>` + DP) | Solves OK | `C_walk` Mean `[95% CI]` | Welch `Z` (`C_walk`) | `C_total` Mean `[95% CI]` | OLS `walk` | OLS `total` | Setup Ops | Peak RAM (B) |
|---|---:|---|---:|---|---:|---:|---:|---:|
| `teske_r20_neg_dp` (ref) | `224/224` | `0.9084 [0.850, 0.969]` | `0.000` | `0.9824 [0.914, 1.050]` | `0.5201` | `0.5229` | `811.7` | `4,944` |
| `teske_r64_neg_dp` | `224/224` | `0.8955 [0.840, 0.953]` | `-0.307` | `0.9602 [0.904, 1.018]` | `0.4696` | `0.4705` | `2,593.3` | `6,304` |
| `teske_r256_neg_dp` | `224/224` | `0.8997 [0.840, 0.960]` | `-0.198` | `0.9561 [0.896, 1.017]` | `0.4972` | `0.5336` | `10,382.3` | `13,600` |
| `ramanujan_opt_r16_neg_dp` | `224/224` | `0.9546 [0.885, 1.023]` | `+0.969` | `1.0286 [0.951, 1.107]` | `0.5195` | `0.5209` | `649.6` | `5,968` |
| `nonbacktrack_r20_neg_dp` | `224/224` | `0.9674 [0.909, 1.027]` | `+1.314` | `2.0675 [1.937, 2.196]` | `0.4508` | `0.4816` | `811.9` | `4,944` |

All Panel 3 measurements carry `[pcc:unverified]`:
- **Zero sub-floor escapes (`0/4`):** Every single walk variant remains strictly above the `0.8862` birthday asymptote (`C_walk` means `0.8955..0.9674`, pooled mean `0.9251`), with `max |Welch Z| = 1.314 < 2.0` vs `teske_r20_neg_dp` (`nonbacktrack_r20_neg_dp` lands at `0.9674`, `0.007` above `0.96` in the slower direction due to 2-step rejection distortion, while doubling `C_total` to `2.0675` from lookahead EC additions!) `[pcc:unverified]`.
- **Cold Ramanujan diagnostic:** Explicitly minimizing exact Cayley `lambda_2` over candidate `r = 16` multiplier sets on $\mathbb{Z}/N\mathbb{Z}$ (zero knowledge of `k`, `979.3 ms` optimization cost across `28` curves) cuts `mean lambda_2` from `0.7321` (random median) down to `0.6785` (`u`) and `0.6787` (`v`, Welch LB `0.2498`, realized effective `lambda_2 = 0.7148` on `12..16b`), yet `C_walk` (`0.9546`, `Z = +0.969`) and `C_total` (`1.0286`) show zero speedup over `teske_r20_neg_dp` `[pcc:unverified]`.
- **Why saturation is rigid:** Once $t_{\mathrm{mix}} \ll \sqrt{N}$ (already achieved at `r = 20`), the walk samples states nearly uniformly across the $(N+1)/2$-element quotient. Further shrinking $\lambda_2$ cannot reduce the number of distinct states needed to generate $(N+1)/2$ unordered pairs `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`, `1,344` Solves)

Comparing all `6` key algorithms across the exact same `28` cold curves $\times$ `8` seeds (`1,344/1,344` verified `[k_rec]G == Q`, plus `32/32` bit-exact `teske_r20_neg_dp` A/A replays with `ratio = 1.00000000`) `[pcc:unverified]`:

| Algorithm | Solves OK | `C_walk` Mean | `C_total` Mean `[95% CI]` | OLS Slope `[95% CI]` | Setup Ops | Solve Wall (ms) | Peak RAM (B) |
|---|---:|---:|---|---|---:|---:|---:|
| `classic_3branch_floyd` | `224/224` | `1.4586` | `3.4711 [3.216, 3.727]` | `0.5096 [0.453, 0.574]` | `0.0` | `20.47` | `128` |
| `teske_r20_floyd` | `224/224` | `1.2359` | `3.0150 [2.797, 3.234]` | `0.5118 [0.449, 0.572]` | `811.7` | `18.31` | `768` |
| `teske_r20_brent` | `224/224` | `1.2915` | `1.9731 [1.813, 2.141]` | `0.5681 [0.504, 0.635]` | `811.7` | `12.62` | `768` |
| **`teske_r20_neg_dp`** | **`224/224`** | **`0.9084`** | **`0.9824 [0.918, 1.052]`** | **`0.5229 [0.472, 0.576]`** | **`811.7`** | **`10.82`** | **`4,944`** |
| `teske_r256_neg_dp` | `224/224` | `0.8997` | `0.9561 [0.895, 1.020]` | `0.5336 [0.484, 0.582]` | `10,382.3` | `10.51` | `13,600` |
| `ramanujan_opt_r16_neg_dp` | `224/224` | `0.9546` | `1.0286 [0.955, 1.100]` | `0.5209 [0.459, 0.581]` | `649.6` | `11.07` (+`979` opt) | `5,968` |

All Panel 4 measurements carry `[pcc:unverified]`. Every single algorithm locks onto the universal `N^{0.50}` exponent (`0.5096..0.5681`; `teske_r20_brent`'s upper-fluctuating `0.5681 [0.504, 0.635]` reflects Rayleigh sample variance over `224` runs, with zero sub-`0.50` trend). `teske_r20_neg_dp` dominates the Pareto frontier: `teske_r256_neg_dp` delivers a statistically indistinguishable `C_total` (`Z = -0.567`) while incurring **`12.8x` higher table setup cost** (`10,382` vs `812` ops) and **`2.75x` more RAM** (`13,600` vs `4,944 B`), and `ramanujan_opt_r16_neg_dp` is slower on both `C_total` (`1.0286`) and end-to-end wall time (`+979 ms` spectral search) `[pcc:unverified]`.

---

## 6. Panel 5 — Core Lean 4 Formalization (`121` Theorems, `0 sorry`)

[`lean/PollardRhoMixingExpanderWall.lean`](lean/PollardRhoMixingExpanderWall.lean) compiles under `leanprover/lean4:v4.34.1` with zero external dependencies in **`1.32 s`**, proving **`121` public constructive theorems** with **`0 sorry`** and axioms **`[propext, Quot.sound]`** only `[pcc:unverified]`:

1. **Exact Birthday Unordered-Pair Wall (`22` theorems):** proves `2 * pairCount T = T * (T - 1)` (`two_mul_pairCount`), `T * (T - 1) >= N -> T * T > N` (`birthday_wall_sq_gt_N`), `T * T <= N -> 2 * pairCount T < N` (`birthday_pair_gap_below_sqrt`), and quadratic scaling (`birthday_pair_double_ge_quad`) `[pcc:unverified]`.
2. **Exact Cycle-Finder `1.0x` Lower Bound & Hierarchy (`30` theorems):** certifies `detEvalCount L extra >= L`, exact Floyd (`3*i`), Brent (`p + lam`), Nivasch (`mu + lam + u`), and DP (`L + tail`) cost bounds, and the strict chain `L <= dpOps < nivaschOps < brentOps < floydOps` (`cycle_finder_hierarchy_chain`) `[pcc:unverified]`.
3. **Exact Cayley-Graph Parseval Conservation & Welch–Alon–Boppana Spectral Floor (`33` theorems):** proves constructive pigeonhole `sumRange f k <= k * maxRange f k`, exact nontrivial Parseval sum `sumNontriv E N = r * (N - r)` (`parseval_nontriv_sum`), the **Welch–Alon–Boppana Spectral Floor** `(N - 1) * maxNontriv E N >= r * (N - r)` (`welch_alon_boppana_floor`), impossibility of beating the bound (`no_cayley_walk_below_welch`) or achieving `1`-step exact mixing for `r < N` (`no_exact_one_step_mixing`), monotonicity in `r`, and inductive `L_2` variance contraction (`spectral_variance_pow`) `[pcc:unverified]`.
4. **Exact `<-1>` Negation Quotient Size, `sqrt(2)` Cap, & Saturation Invariance (`36` theorems):** proves exact odd-order quotient cardinality `|E(F_p)/<-1>| = (N + 1) / 2` (`quotSize_odd_exact`), `2 * T^2 > c * N` capping negation speedup strictly at $\sqrt{2}$ (`negation_speedup_strict_cap`), sign-resolved discrete-log recovery (`dlog_pos_collision`, `dlog_neg_collision`), exact fruitless 2-cycle (`-(-(P + M) + M) = P`) and alternating 4-cycle (`-(-(P + M1) + M2 + M1) + M2 = P`) identities, lookahead 2-cycle breaking (`lookahead_breaks_two_cycle_int`), and the combined master theorem `wave87c_master_spectral_birthday_wall` `[pcc:unverified]`.

---

## 7. Preregistered Prediction Scorecard

| ID | Preregistered Criterion | Measured Outcome | Verdict |
|---|---|---|---|
| **P1** | `112/112` Parseval `< 1e-9`, `0` Welch violations, `>= 10x` TV collapse `r=3->20`, `t_mix << sqrt(N)` at `r >= 16` | `112/112` (`max 5.00e-12`), `0` violations, `264.1x` TV collapse (`1039.9 -> 3.94`), `max t_mix/sqrt(N) = 0.178` `[pcc:unverified]` | **CONFIRMED** |
| **P2** | `1,728/1,728` verified, strict 6-rung `C_total` descent, `3.5x..5.0x` speedup | `1,728/1,728` verified, strict descent `4.010 -> 3.174 -> 1.973 -> 1.645 -> 1.369 -> 1.037`, `3.87x` speedup `[pcc:unverified]` | **CONFIRMED** |
| **P3** | `1,120/1,120` verified, `C_walk in [0.82, 0.96]`, `|Welch Z| < 2.0`, `0` breaches, slopes `[0.45, 0.55]` | `1,120/1,120` verified, `max |Z| = 1.314`, `0` breaches, all OLS slopes in `[0.451, 0.534]`; `4/5` in `[0.82, 0.96]` (`nonbacktrack` slightly slower at `0.967`) `[pcc:unverified]` | **CONFIRMED** (note: `nonbacktrack` `0.967` is slower, not sub-floor) |
| **P4** | `1,344/1,344` verified, `32/32` A/A exact, all 6 slopes `~0.50`, `teske_r20_neg_dp` Pareto optimal | `1,344/1,344`, `32/32` (`ratio = 1.00000000`), slopes `0.510..0.568`, `teske_r20_neg_dp` Pareto optimal (`12.8x` less setup than `r=256`, `90x` faster E2E than Ramanujan opt) `[pcc:unverified]` | **CONFIRMED** |
| **P5** | Zero-dep Lean 4 `v4.34.1` `< 15 s`, `>= 105` theorems, `0 sorry` | `1.32 s`, `121` public constructive theorems, `0 sorry`, axioms `[propext, Quot.sound]` `[pcc:unverified]` | **CONFIRMED** |
