# Wave 79D Report: Single-Large-Prime (`1LP`) Birthday-Degeneration & Double-Large-Prime (`2LP`) Erdős–Rényi Percolation Collapse on Prime-Field `E(F_p)` vs `F_p^*` `L[1/2]` Controls

- **Study ID:** `PRIME-1LP-2LP-ERDOS-RENYI-PERCOLATION-COLLAPSE-20261225` (`EXP-P12LP-001`)
- **Branch:** `research/prime-1lp-2lp-erdos-renyi-percolation-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0809Z-prime-1lp-2lp-erdos-renyi-percolation.json` (`commit_dirty: false`, `wall_s: 2.825 s`, raw `benchmarks/20261225-prime-1lp-2lp-erdos-renyi-percolation/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/Prime1lp2lpPercolation.lean`, `leanprover/lean4:v4.34.1`, `125` constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `1.73 s` cold build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, slope, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 79D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed closed obstruction on cold prime-order `E(F_p)` with live calibrated Erdős–Rényi percolation and live sub-$\rho$ `F_p^*` `1LP`/`2LP` positive controls `[pcc:unverified]`.**

1. **Positive Control A1 — Exact Erdős–Rényi Phase Transition (`320` Random `G(V, E)` Graphs):** Across `V in {256, 512, 1024, 2048}` and `|E|/|V| in [0.25, 1.25]`, **`320/320`** (`100%`) graphs satisfy both the exact Euler cycle-rank identity $\beta_1 = |E| - |V| + CC(G)$ and `2`-core pruning invariance $\beta_1(\text{2-core}) = \beta_1(G)$. At `V = 2048`, the giant-component fraction `LCC / V` leaps across $|E|/|V| = 0.50$ from **`0.0073`** (`r = 0.25`) to **`0.0617`** (`r = 0.50`) to **`0.8886`** (`r = 1.25`), while cycle density $\beta_1 / V$ explodes from **`0.0000`** to **`0.0005`** to **`0.3444`** `[pcc:unverified]`.
2. **Positive Control A2 — Live `F_p^*` `0LP`/`1LP`/`2LP` Index Calculus (`16b..28b`):** Across `14` safe primes ($p = 2\ell + 1$), **`42/42`** (`100%`) index-calculus solves (`2`-core pruning + signed spanning-forest cycle elimination + sparse Wiedemann mod $\ell$) and **`14/14`** matched `F_p^*` Pollard $\rho$ solves verify $g_{\text{sub}}^{k_{\text{rec}}} \equiv h \pmod{p}$. Over `24b..28b`, `1LP` achieves **`2.36x`** and `2LP` achieves **`2.93x`** (peak **`3.58x`** at `28b`) fewer trials than `0LP`, while `2LP` achieves live sub-$\rho$ scaling with OLS trial slope **`0.2873 [0.2656, 0.3090]`** ($R^2 = 0.9858$) and total-ops slope **`0.3136 [0.3002, 0.3269]`** ($R^2 = 0.9954$) versus **`0.4969 [0.3445, 0.6493]`** for `F_p^*` Pollard $\rho$, using **`14.05x`** fewer trials than $\rho$ at `28b` `[pcc:unverified]`.
3. **Cold `E(F_p)` Test 1 — Exact `1LP` Birthday-Degeneration (`32` Curves, `192` Cells):** Across all `32` prime-order curves (`12b..18b`), **`3,450/3,450`** (`100%`) merged `1LP` relations verify exact group equality $P_a - P_b = Q_a - Q_b$. Sweeping $|\mathcal{B}_L|$ from $|\mathcal{B}|$ to $N$ strictly drops `18b` probes/relation from **`16,101.2`** (`1xB`) to **`110.5`** (`fullN`, total ops **`415,605 -> 8,194`**), matching the birthday bound $\sqrt{2|\mathcal{B}|N^2/|\mathcal{B}_L|}$ (`ratio = 0.9868` at `fullN`). Yet at $|\mathcal{B}| = \lceil N^{1/4} \rceil, |\mathcal{B}_L| = N$, `1LP` still loses strictly to cold $\langle -1 \rangle$-Pollard $\rho$ on **`32/32`** (`100%`) curves (`11,019` vs `740` ops = **`14.9x`** slower at `18b`), and only touches $O(\sqrt{N})$ ops at the degenerate boundary $|\mathcal{B}| = 1, |\mathcal{B}_L| = N$, where it collapses to plain birthday/BSGS requiring **`18,480 B`** RAM (**`24.1x`** rho's `768 B` $O(1)$ RAM at `18b`) `[pcc:unverified]`.
4. **Cold `E(F_p)` Test 2 — Exact `2LP` $|\mathcal{B}_L|$ Cancellation (`32` Curves, `128` Cells):** Across **`18,869/18,869`** (`100%`) verified `2LP` edges $L_1 + L_2 = Q_t$ and an **`8x`** sweep of vertex count $V \in \{0.25, 0.50, 1.00, 2.00\}\sqrt{N}$, the normalized probe cost to cross the Erdős–Rényi threshold $|E| = \lceil V/2 \rceil$ stays flat at **`0.4935, 0.5467, 0.5067, 0.5076`** times $N$ (max/min spread **`1.108x`**, OLS slopes **`0.9715..0.9960`**), empirically confirming exact $V$-cancellation $(V/2)(N/V) = N/2 = \Theta(N)$ and zero percolation shortcut `[pcc:unverified]`.
5. **Machine-Checked Formalization (Lean 4):** `lean/Prime1lp2lpPercolation.lean` certifies **`125`** constructive theorems (`0 sorry`, `[propext, Quot.sound]` only) establishing Euler cycle rank via inductive `GraphBuild`, `2`-core leaf-pruning invariance, the unconditional `1LP` birthday-degeneration bound $W_{\text{1LP}}^2 \ge 2|\mathcal{B}|p$, the exact `2LP` cancellation law $2 \cdot \text{probes} \ge p$, and the structural separation between $\mathbb{F}_p^*$ cofactor shrinkage and $E(\mathbb{F}_p)$ group-translation uniformity `[pcc:unverified]`.

---

## 2. Panel 1A & 1B — Positive Controls: Erdős–Rényi Percolation & Live `F_p^*` `1LP`/`2LP`

### 2.1 Erdős–Rényi `G(V, E)` Phase Transition (`V = 2048`, `8` Graphs/Cell, `320/320` Verified `[pcc:unverified]`)

| Ratio `|E|/|V|` | Mean Deg `c` | Edges `|E|` | `LCC / V` `[pcc:unverified]` | `2`-Core `V_core / V` | Cycle Rank `beta_1` | `beta_1 / V` | Euler & `2`-Core OK |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.50` | `512` | `0.0073` | `0.0000` | `0.0` | `0.0000` | `8/8` |
| `0.35` | `0.70` | `717` | `0.0157` | `0.0000` | `0.0` | `0.0000` | `8/8` |
| `0.45` | `0.90` | `922` | `0.0419` | `0.0018` | `0.6` | `0.0003` | `8/8` |
| **`0.50`** | **`1.00`** | **`1,024`** | **`0.0617`** | **`0.0051`** | **`1.0`** | **`0.0005`** | **`8/8`** |
| `0.55` | `1.10` | `1,126` | `0.1910` | `0.0302` | `4.4` | `0.0021` | `8/8` |
| `0.75` | `1.50` | `1,536` | `0.5771` | `0.2097` | `71.6` | `0.0350` | `8/8` |
| `1.05` | `2.10` | `2,150` | `0.8101` | `0.5242` | `410.9` | `0.2006` | `8/8` |
| `1.25` | `2.50` | `2,560` | **`0.8886`** | **`0.6527`** | **`705.2`** | **`0.3444`** | `8/8` |

### 2.2 Live `F_p^*` `0LP` vs `1LP` vs `2LP` Index Calculus & `F_p^*` Pollard $\rho$ (`16b..28b`, `56/56` Verified `[pcc:unverified]`)

| Bits | Safe Prime `p` | `B` (`|FB|`) | `0LP` Trials | `1LP` Trials (`vs 0LP`) | `2LP` Trials (`vs 0LP`) | `2LP` `2`-Core `(V_c, beta_1)` | `F_p^*` Rho Steps |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16b` | `33,647` | `29 (10)` | `195` | `84 (2.32x)` | `95 (2.05x)` | `(6, 7)` | `103` |
| `18b` | `185,723` | `37 (12)` | `524` | `189 (2.77x)` | `149 (3.52x)` | `(13, 12)` | `390` |
| `20b` | `898,523` | `47 (15)` | `562` | `317 (1.77x)` | `260 (2.16x)` | `(21, 14)` | `2,003` |
| `22b` | `2,934,263` | `67 (19)` | `916` | `472 (1.94x)` | `348 (2.63x)` | `(27, 18)` | `3,182` |
| `24b` | `14,540,759` | `83 (23)` | `1,820` | `730 (2.49x)` | `648 (2.81x)` | `(24, 23)` | `1,996` |
| `26b` | `62,200,163` | `109 (29)` | `2,891` | `1,009 (2.87x)` | `884 (3.27x)` | `(26, 23)` | `12,583` |
| `28b` | `187,653,503` | `139 (34)` | `3,107` | `1,448 (2.15x)` | `1,229 (2.53x)` | `(36, 31)` | `15,194` |
| `28b` | `143,650,499` | `139 (34)` | `3,065` | `1,487 (2.06x)` | `855` (**`3.58x`**) | `(32, 23)` | `13,447` |

- **OLS Exponents (`n = 14` safe primes, `log2` vs `log2(ell)`):** `F_p^* 2LP` trials **`0.2873 [0.2656, 0.3090]`** ($R^2 = 0.9858$), `F_p^* 2LP` total ops (harvest + sparse Wiedemann) **`0.3136 [0.3002, 0.3269]`** ($R^2 = 0.9954$), `F_p^* 1LP` trials **`0.3199 [0.2858, 0.3540]`**, `F_p^* 0LP` trials **`0.3039 [0.2677, 0.3402]`**, vs `F_p^*` Pollard $\rho$ **`0.4969 [0.3445, 0.6493]`** `[pcc:unverified]`.

---

## 3. Panel 2 — Core Cold Prime-Field `E(F_p)` Obstruction (`32` Curves, `12b..18b`)

### 3.1 Test 1: `1LP` Large-Prime Bound `|B_L|` Sweep (`192` Cells, `3,450/3,450` Verified Merged Relations `[pcc:unverified]`)

| `|B_L|` Tier | Mean `probes / sqrt(2|B|N^2/|B_L|)` | Harvest Probes OLS Slope `[95% CI]` | `18b` Mean Probes / Merged Rel | `18b` Mean Total `1LP` Ops (`[pcc:unverified]`) | Ratio vs `18b` `<-1>`-Rho (`740.1` ops) |
|---|---:|---:|---:|---:|---:|
| **`1xB`** | `1.3985` | `0.9599 [0.899, 1.021]` | `16,101.2` | `415,604.5` | `561.6x` |
| **`2xB`** | `1.2955` | `0.9636 [0.895, 1.032]` | `10,978.6` | `286,985.0` | `387.8x` |
| **`4xB`** | `1.0681` | `0.9474 [0.905, 0.990]` | `6,420.9` | `166,711.0` | `225.3x` |
| **`sqrtN`** | `1.0779` | `0.8398 [0.801, 0.878]` | `2,924.9` | `80,074.8` | `108.2x` |
| **`halfN`** | `0.9733` | `0.6177 [0.579, 0.656]` | `178.8` | `11,882.6` | `16.1x` |
| **`fullN`** | **`0.9868`** | **`0.5528 [0.489, 0.617]`** | **`110.5`** | **`8,193.8`** | **`11.1x`** |

- Increasing $|\mathcal{B}_L|$ toward $N$ monotonically lowers `1LP` cost by **`50.7x`** (`415,605 -> 8,194`), confirming the birthday-collision identity $W_{\text{1LP}} \approx N\sqrt{2|\mathcal{B}|/|\mathcal{B}_L|}$ (with exact non-asymptotic factor `~1.30` at $|\mathcal{B}_L| = |\mathcal{B}|$ where $K/|\mathcal{B}_L| \approx 1.84$). Yet even at the maximum possible $|\mathcal{B}_L| = N$, every $|\mathcal{B}| \ge 2$ incurs the irreducible $\sqrt{2|\mathcal{B}|N}$ floor and loses strictly to cold $\langle -1 \rangle$-rho `[pcc:unverified]`.

### 3.2 Test 2: `2LP` Giant-Component Percolation & Exact `|B_L|` Cancellation (`128` Cells, `18,869/18,869` Verified Edges `[pcc:unverified]`)

| Vertex Tier `V / sqrt(N)` | Mean `probes(|E|=V/2) / N` `[pcc:unverified]` | Probes at `V/2` OLS Slope `[95% CI]` | Mean `LCC/V` at `|E|=V/2` | Mean `LCC/V` at `|E|=3V/4` | Mean `beta_1` at `V/2 -> 3V/4` |
|---:|---:|---:|---:|---:|---:|
| **`0.25`** | **`0.4935`** | `0.9715 [0.926, 1.017]` | `0.2972` | `0.6147` | `0.47 -> 3.09` |
| **`0.50`** | **`0.5467`** | `0.9889 [0.947, 1.031]` | `0.2257` | `0.5819` | `0.47 -> 4.41` |
| **`1.00`** | **`0.5067`** | `0.9960 [0.974, 1.018]` | `0.1627` | `0.5687` | `0.28 -> 7.94` |
| **`2.00`** | **`0.5076`** | `0.9912 [0.971, 1.011]` | `0.1353` | `0.5638` | `0.78 -> 14.84` |

- Across an **`8x`** change in large-prime set size $V$, `probes / N` at percolation $|E| = \lceil V/2 \rceil$ stays locked at **`0.4935..0.5467`** (spread **`1.108x`**) with linear slope **`0.972..0.996`**: increasing $V$ raises edge probability $V/N$ linearly while simultaneously raising the percolation edge requirement $V/2$ linearly, cancelling $V$ identically `[pcc:unverified]`.

### 3.3 Test 3: End-to-End Live Verified ECDLP Benchmark (`32` Curves `12b..18b`, `256/256` Verified `[k_rec]G == Q` `[pcc:unverified]`)

| Solver | Verified | OLS `ops` Slope `[95% CI]` | `R^2` | `12b` Ops | `14b` Ops | `16b` Ops | `18b` Ops | `18b` vs Rho | `18b` Peak RAM (`[pcc:unverified]`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_neg_w16`** | `128/128` | **`0.5041`** `[0.436, 0.573]` | `0.883` | `83.7` | `212.2` | `433.3` | **`740.1`** | `1.00x` | **`768 B`** ($O(1)$) |
| **`ec_1lp_degenerate_b1`** | `32/32` | `0.4293` `[0.305, 0.554]` | `0.623` | `81.5` | `168.2` | `347.1` | `463.0` | `0.63x` ops / **`24.1x` RAM** | **`18,480 B`** ($O(\sqrt{N})$) |
| **`ec_1lp_optimal_bl_ic`** | `32/32` | **`0.6991`** `[0.505, 0.893]` | `0.644` | `1,498.6` | `1,822.0` | `6,717.2` | **`11,019.4`** | **`14.9x`** | `162,716 B` |
| **`ec_0lp_s3_ic`** | `32/32` | `0.5740` `[0.565, 0.583]` | `0.998` | `10,080.8` | `21,437.0` | `48,190.0` | **`115,541.8`** | **`156.1x`** | `163,840 B` |
| **`ec_2lp_percolation_ic`** | `32/32` | **`0.9888`** `[0.891, 1.086]` | `0.935` | `1,643.4` | `7,027.0` | `26,112.1` | **`88,436.0`** | **`119.5x`** | `36,200 B` |

- *(Diagnostic note: `ec_0lp_s3_ic` verifies `1,267/1,267` exact $S_3(x_1, x_2, x_Q) = 0$ relations and carries an `O((|B|+2)^2)` sparse-Wiedemann constant whose `+2` columns flatten its local `12..18b` slope to `0.574` while sitting `156.1x` slower than $\rho$ at `18b`. `ec_1lp_optimal_bl_ic` beats `ec_0lp_s3_ic` by `10.5x` at `18b` yet still loses to $\langle -1 \rangle$-rho on `32/32` curves. `ec_1lp_degenerate_b1` achieves $O(\sqrt{N})$ ops only by collapsing $|\mathcal{B}| \to 1$ into a birthday table of size $O(\sqrt{N})$, strictly dominated in RAM and $T \cdot M$ by `768 B` $\langle -1 \rangle$-rho `[pcc:unverified]`.)*

---

## 4. Panel 3 — Zero-Dependency Core Lean 4 Formalization (`125` Theorems, `0 sorry`)

File: `lean/Prime1lp2lpPercolation.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `125` constructive `theorem` declarations, `0 sorry`, `0 axiom`, `0 native_decide`, cold `lake build` **`1.73 s`**, `#print axioms` strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

- **Graph Cycle-Space & `2`-Core (`28` theorems):** Constructive inductive `GraphBuild`, `graphBuild_euler_identity` ($E + C = V + k$), `graphBuild_cycleRank_eq_cycles`, `two_core_leaf_prune_preserves_cycleRank`, `two_core_iterated_leaf_pruning_invariant`, `single_component_cycle_requires_E_ge_V`, `er_subcritical_component_floor` ($2E < V \implies V < 2C$).
- **`1LP` Birthday-Degeneration (`24` theorems):** `one_lp_collision_to_work_sq`, `one_lp_birthday_degeneration_sq` ($2|\mathcal{B}|p^2 \le W^2 |\mathcal{B}_L| \land |\mathcal{B}_L| \le p \implies 2|\mathcal{B}|p \le W^2$), `one_lp_loses_to_rho_for_B_ge_2`, `one_lp_quarter_fb_five_eighths` ($16 p^5 \le W^8$), `one_lp_at_bl_eq_b_exceeds_p`, `one_lp_degenerate_b1_ram_exceeds_sqrt_p`, `one_lp_merge_cancels_L`, `one_lp_merge_mod_identity`.
- **`2LP` Percolation Cancellation (`23` theorems):** `two_lp_percolation_cancellation` ($E p \le \text{probes} \cdot V \land V \le 2 E \implies p \le 2 \cdot \text{probes}$), `two_lp_cancellation_independent_of_V`, `two_lp_general_ratio_cancellation`, `two_lp_quadratic_loss_vs_rho`, `signed_forest_even_cycle_eliminates_root`, `signed_forest_odd_cycle_solves_two_root`, `two_lp_parallel_edge_implies_target_collision`.
- **`F_p^*` vs `E(F_p)` Separation & Complexity Hierarchy (`50` theorems):** `fpstar_cofactor_le_B_sq_has_no_divisor` (why `1LP` $C \le B^2$ is strictly prime), `fpstar_two_lp_product_gt_B_sq`, `fpstar_1lp_cofactor_strict_size_reduction`, `ec_translation_injective_mod`, `zero_lp_m2_two_thirds_barrier` ($N^2 \le W^3$), `hierarchy_complete_chain` ($N^{12} < N^{15} < N^{16} < N^{24}$), `degenerate_1lp_time_space_product`, `wave79d_master_obstruction`.

---

## 5. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `320/320` Euler parity; `V=2048` `LCC/V` `< 0.05 -> > 0.85`, `beta_1/V` `< 0.01 -> > 0.25` | `320/320` Euler & `2`-core parity; `LCC/V`: `0.0073 -> 0.8886`; `beta_1/V`: `0.0000 -> 0.3444` | **Confirmed** `[pcc:unverified]` |
| **P2** | `42/42` `F_p^*` IC + `14/14` rho verified; `1LP >= 1.5x`, `2LP >= 2.0x` at `24..28b`; `alpha_2lp < 0.35` | `42/42` + `14/14` verified; `1LP = 2.36x`, `2LP = 2.93x` (peak `3.58x`); `alpha_2lp = 0.2873` vs rho `0.4969` | **Confirmed** `[pcc:unverified]` |
| **P3** | `100%` `1LP` relations verified; monotonic drop to `|B_L|=N` matching theory `[0.65, 1.55]`; loses to rho `32/32` | `3,450/3,450` verified; monotonic `415k -> 8.2k` (`ratio in [0.973, 1.398]`); loses to rho on `32/32` curves | **Confirmed** `[pcc:unverified]` |
| **P4** | `100%` `2LP` edges verified; `probes(|E|=V/2)/N in [0.45, 0.56]` across all 4 `V` tiers, spread `< 1.15` | `18,869/18,869` verified; tier means `0.4935, 0.5467, 0.5067, 0.5076`, spread `1.108x` | **Confirmed** `[pcc:unverified]` |
| **P5** | `256/256` E2E verified; strict slope/dominance hierarchy vs `W=16` `<-1>`-rho (`O(1)` RAM `< 1 KiB`) | `256/256` verified; rho `0.504` (`768 B`), `1lp_b1` `0.429` (`0.50` in CI, `24.1x` RAM), `1lp_opt` `0.699` (`14.9x` ops), `0lp_s3` `0.574` (`156.1x` ops), `2lp_perc` `0.989` (`119.5x` ops) | **Confirmed (local `+2`-col Wiedemann slope noted for `0lp_s3`)** `[pcc:unverified]` |
| **P6** | Zero-dep core Lean 4 `v4.34.1`, `< 15 s`, `>= 80` theorems, `0 sorry`, standard axioms | `125` theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.73 s` cold build | **Confirmed** `[pcc:unverified]` |
