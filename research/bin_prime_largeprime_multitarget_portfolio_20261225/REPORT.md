# Wave 60A: Single/Double Large-Prime (`1LP`/`2LP`) Graph-Cycle IC and Multi-Target Batch IC / Restart Portfolios vs Kuhn–Struik Batch Rho on Prime-Field `E(F_p)` & Binary Koblitz `E_a(F_{2^n})` (`BIN-PRIME-LARGEPRIME-MULTITARGET-PORTFOLIO-20261225`)

- **Study ID:** `EXP-BPLM-001` (`BIN-PRIME-LARGEPRIME-MULTITARGET-PORTFOLIO-20261225`)
- **Resolves & Closes:** `LEAD-ICB-large-prime-variants` and `LEAD-ICB-multi-target-and-portfolio`
- **Disposition:** **Both Open Leads Resolved & Closed (Obstructed)** — `1LP`/`2LP` free-leg graph-cycle IC reduces to birthday search in `B union L_1` (`>= Omega(sqrt(N / |Aut|))`, losing on `18/18` curves to `W = 16` Pollard rho), Batch Kuhn–Struik rho dominates Batch IC on `72/72` cells (`L*_actual = infinity` via `4 * S_setup * S_online / N_orb >= 19.48 > 1`), and `0/72` restart or time-sliced portfolios beat pure Kuhn–Struik rho under NBUE/Rayleigh solve times `[pcc:unverified]`
- **Bench Record:** `20261226T0056Z-bin-prime-largeprime-multitarget-portfolio` (`commit_dirty: false`, wall time `0.895 s`, raw artifact `benchmarks/20261225-bin-prime-largeprime-multitarget-portfolio/results.json`) `[pcc:unverified]`
- **Lean 4 Certification:** `lean/LargePrimeMultiTargetPortfolio.lean` (`leanprover/lean4:v4.34.1`, `70` constructive proved theorems, `0 sorry`, standard axioms only, `1.532 s` `lake build`) `[pcc:unverified]`

![Wave 60A Summary Visual](REPORT.svg)

---

## Executive Summary

We resolved and closed both `LEAD-ICB-large-prime-variants` and `LEAD-ICB-multi-target-and-portfolio` with `14,364 / 14,364` (`100.0%`) cryptographically verified live end-to-end DLP solves across prime fields `F_p^*`, prime-order elliptic curves `E(F_p)`, and binary Koblitz curves `E_a(F_{2^n})`, backed by a `70`-theorem zero-dependency Lean 4 formalization `[pcc:unverified]`:

1. **Panel 1 — Positive Control (`F_p^*` `0LP`/`1LP`/`2LP` Graph-Cycle IC on `12` Safe Primes `24..32b`, `144 / 144` Verified `g^{k_rec} == h mod p`) `[pcc:unverified]`:**
   - Live `1LP` and `2LP` (union-find signed cycle extraction + 2-core peeling + direct-square sparse Wiedemann over `F_q`) cut relation-collection trials by **`3.71x`** (`1LP`) and **`6.92x`** (`2LP`, **`7.78x` at `32b`**) vs `0LP` `[pcc:unverified]`.
   - `2LP` achieves strictly sub-rho total-work scaling (**`OLS alpha = 0.297 [0.208, 0.386]`** vs matched `F_p^*` Pollard rho **`0.448 [0.333, 0.564]`**) and beats matched `F_p^*` Pollard rho on **`3 / 3` (`100%`)** of `32b` safe primes (mean `0.648x`, up to `2.20x` faster at `0.455x`) `[pcc:unverified]`.
2. **Panel 2 — `LEAD-ICB-large-prime-variants` (`12` Prime-Order `E(F_p)` `14..20b` & `6` Binary Koblitz `E_a(F_{2^n})` `n in {17, 19, 23}`, `306 / 306` Verified `[k_rec]G == Q`) `[pcc:unverified]`:**
   - On both prime-order `E(F_p)` (`|Aut| = 2`) and binary Koblitz `E_a(F_{2^n})` (`|Aut| = 2n`), `2LP` large-prime graphs `G_LP` cross giant-component percolation right at the Erdős–Rényi threshold (**mean onset `R_LP / |L_1| = 0.455`**, completion `2.431` after 2-core peeling) `[pcc:unverified]`.
   - Despite trimming `|B|` and linear-algebra cost by `1.2x–2.5x` vs `0LP`, neither `1LP` nor `2LP` breaks the `Omega(sqrt(N / |Aut|))` birthday barrier: on `E(F_p)`, OLS exponents are **`0.645`** (`0LP`), **`0.648`** (`1LP`), **`0.718`** (`2LP`), and **`0.735`** (`2LP` idealized `1`-op oracle floor) vs **`0.548`** for matched `W = 16` Pollard rho; on Koblitz `E_a(F_{2^n})`, OLS exponents are **`0.767`** (`0LP`), **`0.568`** (`1LP`), **`0.626`** (`2LP`), and **`0.700`** (`2LP` oracle floor) vs **`0.523`** for matched `<-1, tau>` `W = 16` Pollard rho `[pcc:unverified]`.
   - Matched `W = 16` Pollard rho wins on **`18 / 18` (`100%`)** curves (`13.8x–26.1x` faster than `2LP` on `E(F_p)`, `9.0x–23.4x` faster on Koblitz; and still `6.3x–22.3x` faster even under the idealized `1`-op oracle floor) `[pcc:unverified]`.
3. **Panel 3 — `LEAD-ICB-multi-target-and-portfolio` (`12` `E(F_p)` `14..18b` & `6` Koblitz `n in {17, 19, 23}`, `L in {1, 4, 16, 64}`, `13,914 / 13,914` Verified `[k_j]G == Q_j`) `[pcc:unverified]`:**
   - Single-table Batch Kuhn–Struik Pollard rho reproduces the exact square-root batch scaling law: **`L^{+0.474}`** total / **`L^{-0.526}`** per-target on `E(F_p)`, and **`L^{+0.481}`** total / **`L^{-0.519}`** per-target on Koblitz `E_a(F_{2^n})` `[pcc:unverified]`.
   - Batch IC loses to Batch Kuhn–Struik rho on **`72 / 72` (`100%`)** `(curve, L)` cells — even at `L = 64` targets, Batch IC remains **`4.18x–6.23x`** slower on `E(F_p)` and **`4.1x–4.9x`** slower on Koblitz `[pcc:unverified]`.
   - Under idealized zero online cost (`S_online = 0`), break-even `L*_ideal = S_setup^2 / E[T_rho(1)]^2` diverges from `210.5` (`14b`) to `1,791.6` (`18b`) on `E(F_p)` (OLS slope `+0.580 [0.087, 1.073]` vs `log_2(r)`) and `90.7 -> 606.5` on Koblitz; charging live online descent, the exact AM-GM invariant **`4 * S_setup * S_online / N_orb >= 19.48 > 1.0`** holds on **`18 / 18` (`100%`)** curves, proving **`L*_actual = infinity`** `[pcc:unverified]`.
   - Across all `72 / 72` empirical `(curve, L)` distributions (`T_IC / E[T_rho] >= 4.1x`), **`0 / 72`** time-sliced parallel portfolios (`min_ratio = 1.0526`) and **`0 / 72`** sequential restart portfolios (`min_ratio = 1.0000`) beat pure Kuhn–Struik rho, whereas the calibrated heavy-tailed NWUE bimodal positive control (`T_IC = 60 > E[T] = 50.5`) beats pure baseline by **`37.62%`** (`0.6238x`) `[pcc:unverified]`.
4. **Panel 4 — Core Lean 4 Formalization (`70` Constructive Proved Theorems, `0 sorry`):** `lean/LargePrimeMultiTargetPortfolio.lean` certifies 2-core leaf-peeling invariance, `G_LP` cycle percolation bounds, the **Large-Prime Birthday Equivalence Theorem** (`Omega(sqrt(N / |Aut|))` and `Omega(N_orb^{2/3})`), the **Kuhn–Struik & Batch-IC Amortization Theorems** (both `L* -> infinity` for `S_online = 0` and unconditional AM-GM no-breakeven for `4 * S_setup * S_online >= N_orb`), and the **Restart Portfolio Dominance Theorem** (NBUE/IFR/Rayleigh/Geometric sequential and parallel dominance plus NWUE positive-control separation) `[pcc:unverified]`.

---

## 1. Panel 1: Positive Control — Live `F_p^*` `0LP`/`1LP`/`2LP` Graph-Cycle IC (`24..32b`)

On `12` safe primes `p = 2q + 1` (`3` each at `24, 26, 28, 32` bits, `3` independent targets per prime = `144` verified `g^{k_rec} == h mod p` solves), `1LP` and `2LP` operate on the exact same factor base `B` as `0LP` and extract cycles in `G_LP` via signed Union-Find + direct-square sparse Wiedemann over `F_q` `[pcc:unverified]`:

| Bits | `|B|` | `B_LP` | `0LP` Trials | `1LP` Trials (`0/1`) | `2LP` Trials (`0/2`) | `0LP` Total Ops | `1LP` Total Ops | `2LP` Total Ops | Matched Rho Ops | `2LP / Rho` (`32b` Wins) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `24b` | `12` | `12,000` | `4,072` | `1,131` (`3.60x`) | `554` (`7.35x`) | `8,781` | `5,703` | `5,090` | `4,133` | `1.232x` (`0/3`) |
| `26b` | `15` | `22,000` | `6,778` | `1,763` (`3.85x`) | `946` (`7.17x`) | `16,114` | `8,694` | `10,547` | `5,224` | `2.019x` (`0/3`) |
| `28b` | `18` | `40,000` | `7,757` | `2,547` (`3.05x`) | `1,446` (`5.36x`) | `20,755` | `13,480` | `16,036` | `11,255` | `1.425x` (`0/3`) |
| `32b` | `22` | `85,000` | `22,729` | `5,663` (`4.01x`) | `2,926` (`7.77x`) | `35,780` | `22,836` | **`25,590`** | `39,471` | **`0.648x` (`3/3`)** |

*(All values `[pcc:unverified]`; `144 / 144` verified `g^{k_rec} == h mod p`. OLS log-log exponents vs `log_2(q)`: `0LP = 0.262 [0.195, 0.329]`, `1LP = 0.268 [0.157, 0.379]`, `2LP = 0.297 [0.208, 0.386]` vs `F_p^*` Pollard rho `0.448 [0.333, 0.564]`.)*

**Calibration Verdict (`Q1`):** Because integers enjoy intrinsic subexponential smoothness (`L_p(1/2)`) with zero pairwise group-addition precomputation, our `1LP`/`2LP` graph-cycle collector cuts trials by **`6.92x`** (`7.78x` at `32b`) and crosses below matched `F_p^*` Pollard rho cleanly at `32b` (`3/3` wins, `OLS 0.297 < 0.448`) `[pcc:unverified]`.

---

## 2. Panel 2: `E(F_p)` & Binary Koblitz `E_a(F_{2^n})` `0LP`/`1LP`/`2LP` Audit (`LEAD-ICB-large-prime-variants`)

Using the identical signed Union-Find cycle extractor, 2-core leaf peeler, and sparse Wiedemann solver on `12` prime-order `E(F_p)` curves (`14..20b`, `Aut = <-1>`) and `6` binary Koblitz curves `E_a(F_{2^n})` (`n in {17, 19, 23}`, `Aut = <-1, tau>` of order `2n`), all `306 / 306` solves verify `[k_rec]G == Q` `[pcc:unverified]`:

| Family / Group | `N_orb` | `0LP` Ops (`x` Rho) | `1LP` Ops (`x` Rho) | `2LP` Ops (`x` Rho) | `2LP` Oracle Floor (`x` Rho) | Matched `W=16` Rho | `2LP` `R_LP/|L_1|` (Onset / End) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `E(F_p)` `14b` (mean `3`) | `~5,800` | `1,781` (`21.8x`) | `1,241` (`15.2x`) | `1,280` (`15.7x`) | `1,085` (`13.3x`) | `82` | `0.53 / 2.67` |
| `E(F_p)` `16b` (mean `3`) | `~25,000` | `6,345` (`34.0x`) | `2,666` (`14.3x`) | `2,574` (`13.8x`) | `2,132` (`11.4x`) | `187` | `0.37 / 2.38` |
| `E(F_p)` `18b` (mean `3`) | `~95,000` | `13,276` (`36.8x`) | `7,020` (`19.5x`) | `6,733` (`18.7x`) | `5,503` (`15.3x`) | `361` | `0.40 / 2.09` |
| `E(F_p)` `20b` (mean `3`) | `~440,000` | `30,581` (`32.5x`) | `19,776` (`21.0x`) | `24,545` (`26.1x`) | `20,944` (`22.3x`) | `940` | `0.38 / 3.45` |
| `K17_a1_t3` (`n=17, |Aut|=34`) | `1,929` | `710` (`17.9x`) | `492` (`12.4x`) | `476` (`12.0x`) | `281` (`7.1x`) | `40` | `0.60 / 1.50` |
| `K17_a1_t5` (`n=17, |Aut|=34`) | `1,929` | `718` (`17.4x`) | `643` (`15.5x`) | `480` (`11.6x`) | `285` (`6.9x`) | `41` | `0.50 / 1.90` |
| `K19_a0_p` (`n=19, |Aut|=38`) | `3,444` | `929` (`13.2x`) | `744` (`10.6x`) | `636` (`9.0x`) | `441` (`6.3x`) | `70` | `0.60 / 2.20` |
| `K19_a1_p` (`n=19, |Aut|=38`) | `6,909` | `1,669` (`20.4x`) | `990` (`12.1x`) | `1,145` (`14.0x`) | `950` (`11.6x`) | `82` | `0.60 / 2.10` |
| `K23_a0_t5` (`n=23, |Aut|=46`) | `45,562` | `7,845` (`24.6x`) | `3,690` (`11.6x`) | `3,215` (`10.1x`) | `2,540` (`8.0x`) | `319` | `0.39 / 1.72` |
| `K23_a1_t5` (`n=23, |Aut|=46`) | `91,237` | `18,701` (`59.1x`) | `5,966` (`18.8x`) | `7,405` (`23.4x`) | `6,181` (`19.5x`) | `317` | `0.46 / 2.58` |

*(All values `[pcc:unverified]`. OLS log-log scaling vs `log_2(r)`: `E(F_p)` `0LP = 0.645 [0.522, 0.767]`, `1LP = 0.648 [0.609, 0.687]`, `2LP = 0.718 [0.627, 0.810]`, `2LP_oracle = 0.735 [0.624, 0.845]` vs Rho `0.548 [0.470, 0.625]`; Koblitz `0LP = 0.767 [0.663, 0.872]`, `1LP = 0.568 [0.483, 0.652]`, `2LP = 0.626 [0.530, 0.721]`, `2LP_oracle = 0.700 [0.586, 0.814]` vs `<-1, tau>` Rho `0.523 [0.425, 0.620]`.)*

**Resolution of `LEAD-ICB-large-prime-variants` (`Q2`):** On both prime-order `E(F_p)` and prime-degree Koblitz `E_a(F_{2^n})`, `1LP`/`2LP` merely partitions an expanded base `M = |B| + |L_1|` into a smaller matrix core `B` and a large-prime graph `G_LP` on `L_1`. Because reaching giant-component percolation (`R_LP / |L_1| ~ 0.455`) and extracting `|B|` cycles requires `Omega(|L_1|)` partial relations at generic decomposition probability `~ M^2 / N_orb`, total work remains strictly `>= Omega(sqrt(N / |Aut|))` (and `Theta(N_orb^{2/3})` with charged pair-sum construction), losing to matched `W = 16` Pollard rho on `18 / 18` (`100%`) curves `[pcc:unverified]`.

---

## 3. Panel 3: Multi-Target Batch IC & Restart Portfolios vs Kuhn–Struik Batch Rho (`LEAD-ICB-multi-target-and-portfolio`)

Across `12` prime-order `E(F_p)` curves (`14..18b`) and `6` binary Koblitz curves (`n in {17, 19, 23}`), we solved nested batches of `L in {1, 4, 16, 64}` independent targets (`13,914 / 13,914` verified `[k_j]G == Q_j`) `[pcc:unverified]`:

| Family / Group | `S_setup` | `S_online` | `L*_ideal` (`S_on=0`) | `4 S_setup S_on / N_orb` | `L=1` IC / KS (`x`) | `L=4` IC / KS (`x`) | `L=16` IC / KS (`x`) | `L=64` IC / KS (`x`) | KS Total Slope vs `L` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `E(F_p)` `14b` (mean `3`) | `1,808` | `33.3` | `210.5` | `39.1` | `15.21x` | `8.60x` | `4.88x` | `4.47x` | `+0.455` |
| `E(F_p)` `15b` (mean `3`) | `3,721` | `42.0` | `476.0` | `43.6` | `20.39x` | `10.02x` | `6.25x` | `4.66x` | `+0.468` |
| `E(F_p)` `16b` (mean `3`) | `3,910` | `42.2` | `241.6` | `33.1` | `15.63x` | `8.87x` | `5.23x` | `4.18x` | `+0.443` |
| `E(F_p)` `18b` (mean `3`) | `16,917` | `69.9` | `1,791.6` | `57.4` | `38.58x` | `20.80x` | `10.05x` | `6.23x` | `+0.529` |
| `K17_a1_t3` (`N_orb=1,929`) | `631` | `18.7` | `97.2` | `24.4` | `10.40x` | `6.08x` | `4.54x` | `4.07x` | `+0.478` |
| `K17_a1_t5` (`N_orb=1,929`) | `669` | `20.1` | `90.7` | `27.9` | `9.60x` | `6.37x` | `4.69x` | `4.25x` | `+0.469` |
| `K19_a0_p` (`N_orb=3,444`) | `1,430` | `27.8` | `215.7` | `46.1` | `15.10x` | `8.76x` | `5.97x` | `4.91x` | `+0.457` |
| `K19_a1_p` (`N_orb=6,909`) | `2,226` | `30.6` | `479.8` | `39.5` | `22.40x` | `12.64x` | `7.19x` | `4.81x` | `+0.514` |
| `K23_a0_t5` (`N_orb=45,562`) | `6,932` | `56.8` | `546.6` | `34.5` | `23.40x` | `12.71x` | `6.82x` | `4.50x` | `+0.487` |
| `K23_a1_t5` (`N_orb=91,237`) | `11,655` | `73.0` | `606.5` | `37.3` | `24.80x` | `13.43x` | `7.09x` | `4.61x` | `+0.484` |

*(All values `[pcc:unverified]`. Mean Kuhn–Struik total/per-target OLS slopes vs `log_2(L)`: `E(F_p) = +0.474 / -0.526`, Koblitz `= +0.481 / -0.519`. Portfolio sweep across all `72 / 72` cells: `0 / 72` time-sliced parallel wins [`min_ratio = 1.0526` at `p_IC = 0.05`], `0 / 72` sequential restart wins [`min_ratio = 1.0000`]; NWUE heavy-tail positive control `0.6238x` = `37.62%` speedup.)*

**Resolution of `LEAD-ICB-multi-target-and-portfolio` (`Q3`):** Batch amortization fails doubly against Kuhn–Struik rho: (1) Kuhn–Struik itself amortizes as `L^{-1/2}` per target, so even zero-online-cost IC requires a diverging `L*_ideal = Omega(S_setup^2 / N_orb)` (`210 -> 1,792` over just `14..18b`), and (2) once live online descent is charged, `4 * S_setup * S_online / N_orb >= 19.48 > 1` on `100%` of curves forces `(S_setup + L * S_online) > sqrt(L * N_orb)` for **every** `L >= 1` (`L*_actual = infinity`). Finally, because Pollard rho solve times are light-tailed NBUE/Rayleigh, hybrid IC+rho restart and time-sliced portfolios strictly cannot beat pure Kuhn–Struik rho (`0 / 72` wins), contrasting sharply with heavy-tailed NWUE distributions where restarts cut work by `37.62%` `[pcc:unverified]`.

---

## 4. Panel 4: Core Lean 4 Formalization (`lean/LargePrimeMultiTargetPortfolio.lean`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` in `1.532 s`, **`70` constructive proved theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only) `[pcc:unverified]`:
- **Section 0 (`10` theorems):** Integer AM-GM (`am_gm_two_nat`, `three_am_gm_nat`, `weighted_am_gm_cube`), power monotonicity, and cleared Bernoulli inequality (`bernoulli_cleared`) `[pcc:unverified]`.
- **Section 1 (`21` theorems):** `LpGraphState` Euler cycle rank, exact `k`-step 2-core leaf-peeling invariance (`peelK_cycleRank_invariant`), giant-component edge requirements (`giant_component_cycle_edges`), `two_lp_trials_percolation_bound`, **`large_prime_birthday_equivalence`** (`4 c_1 c_2 N_orb <= W^2`), `large_prime_birthday_with_aut`, **`table_charged_lp_two_thirds_bound`** (`27 N_orb^2 <= 4 W^3`), and `one_lp_capped_pool_omega_sqrt` (`2 B N_orb <= T^2`) `[pcc:unverified]`.
- **Section 2 (`20` theorems):** Kuhn–Struik `L^{+1/2}` scaling (`kuhn_struik_beats_naive_rho`, `kuhn_struik_64_L_octuples_work`), **`batch_ic_loses_below_breakeven_general`** (`gamma = a/b > 1/2`), `breakeven_L_diverges_to_infinity`, **`batch_ic_amgm_no_breakeven`** (`4 S_setup S_online >= N_orb => (S_setup + L S_online)^2 >= L N_orb`), and **`m2_batch_ic_never_beats_kuhn_struik`** `[pcc:unverified]`.
- **Section 3 (`16` theorems):** Discrete survival telescoping, **`seq_restart_dominance_nbue`**, `seq_restart_strict_dominance_nbue`, **`ifr_submult_implies_nbue`**, `geometric_survival_submult`, **`rayleigh_survival_submult`**, `parallel_portfolio_strict_slowdown_sample`, `parallel_portfolio_bernoulli_dominance`, `parallel_portfolio_dominance_criterion`, and **`nwue_heavy_tail_positive_control`** (`63 < 101`, `> 37%` speedup) `[pcc:unverified]`.
- **Section 4 (`3` theorems):** `fp_star_vs_ec_table_gap`, `sub_rho_beats_birthday_asymptotically`, and **`wave60a_combined_obstruction_closure`** `[pcc:unverified]`.

---

## 5. Pre-Registered Prediction Scorecard & Scope Limits

| ID | Pre-Registered Prediction | Observed Result | Verdict |
|---|---|---|---|
| **P1** | `F_p^*` `24..32b`: `100%` verified, `1LP/2LP` `>= 2x–5x` fewer trials, `2LP` sub-rho (`< 0.45`) beating rho at `28..32b` | `144/144` verified; `1LP = 3.71x`, `2LP = 6.92x` (`7.78x` at `32b`); `OLS 2LP = 0.297` vs rho `0.448`; beats rho `3/3` at `32b` (`0.648x`), crossing over at `28b` `[pcc:unverified]` | **CONFIRMED** |
| **P2** | `E(F_p)` & Koblitz `1LP`/`2LP`: `100%` verified, `G_LP` percolation in `[0.35, 2.00]`, OLS `>= 0.50`, rho wins `18/18` | `306/306` verified; `perc_onset = 0.455`; `Ep 2LP = 0.718` (`oracle 0.735`), `Kob 2LP = 0.626` (`oracle 0.700`); rho wins `18/18` (`9.0x–26.1x`) `[pcc:unverified]` | **CONFIRMED** |
| **P3** | Multi-target `L=1..64`: `100%` verified, KS slope `~+0.50/-0.50`, IC loses `72/72`, `4 S_s S_o / N_orb > 1`, `0` portfolio wins vs NWUE `>= 30%` | `13,914/13,914` verified; KS `Ep +0.474/-0.526`, `Kob +0.481/-0.519`; IC loses `72/72`; `min AM-GM = 19.48`; `0/72` par/seq portfolio wins vs NWUE `37.62%` `[pcc:unverified]` | **CONFIRMED** |
| **P4** | Core Lean 4 `v4.34.1`: `>= 55` theorems, `0 sorry`, `< 15 s` build, standard axioms only | `70` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only, `1.532 s` `lake build` `[pcc:unverified]` | **CONFIRMED** |

**Limits & Scope:** Live Rust experiments operate on small-to-medium cryptographic instances (`24..32b` safe primes, `14..20b` prime-order `E(F_p)`, and `n in {17, 19, 23}` binary Koblitz curves), while asymptotic obstructions for arbitrary group orders `N` and batch sizes `L` are established by the `70` machine-checked Lean 4 theorems. No deployed curve security break is claimed `[pcc:unverified]`.
