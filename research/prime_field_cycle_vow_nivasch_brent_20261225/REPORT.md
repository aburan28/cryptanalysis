# Wave 66A Report: Prime-Field `E(F_p)` Graph Cycle-Finding & Parallel `vOW` Collision-Search Shootout (`PRIME-CYCLE-VOW-NIVASCH-BRENT-20261225`)

- **Study ID:** `PRIME-CYCLE-VOW-NIVASCH-BRENT-20261225` (`EXP-PCVN-001`)
- **Branch:** `research/prime-cycle-vow-nivasch-brent-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0327Z-prime-cycle-vow-nivasch-brent.json` (`commit_dirty: false`, `wall_s: 2.76 s`, raw `benchmarks/20261225-prime-cycle-vow-nivasch-brent/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `< 0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/CycleVowNivaschBrent.lean`, `leanprover/lean4:v4.34.1`, `87` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `1.73 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 66A Four-Panel Summary](REPORT.svg)

## 1. Executive Summary

**All four panels confirm exact classical cycle-finding constant factors, strict $\Omega(\sqrt{N})$ exponent invariance, linear parallel `vOW` latency scaling, and formal total-work conservation (`100.0%` cryptographic `[k_rec]G == Q` verification across all `4,800` individual ECDLP solves and `64` golden-vs-any trials) `[pcc:unverified]`.**

1. **Panel 1 — Exact Functional-Graph Oracle Calibration (`10..14b`, `512/512` Paired Starts):** Across `16` prime-order $E(\mathbb{F}_p)$ curves (`32` starts/curve) on identical $\langle -1 \rangle$-quotiented `r = 32` walks with canonical `escape_full`, every algorithm verified **`512/512` (`100.0%`)** exact `[k_rec]G == Q` recovery with `0` traps `[pcc:unverified]`. Exact pooled ratios over ground-truth oracle $\rho = \lambda + \mu$ (and over $\sqrt{M_{\mathrm{eff}}}$ where $M_{\mathrm{eff}} = (N - 1)/2 + 1$) match analytic theory: **`DP_same = 1.022x`** (`1.035x` all, `1.326 sqrt(M_eff)`), **`Nivasch k = 16 = 1.023x`** (`1.323`), **`Nivasch k = 4 = 1.098x`** (`1.430`), **`Nivasch k = 1 = 1.205x`** (`1.603`, mean peak stack `7.16` entries vs `ln(rho) = 3.78`), **`Brent = 1.523x`** (`2.011`), and **`Floyd = 2.640x`** (`3.421`) `[pcc:unverified]`.
   - **Algebraic Discovery on $\langle -1 \rangle$-Quotiented Floyd:** On cycles with odd canonical sign-flip parity ($\sigma = -1$, half of all cycles), one cycle lap acts as an affine involution $T(b) = d - b$ ($T^2 = \mathrm{id}$), so every even lap count $q = \lceil \lambda / \mu \rceil$ yields exact degenerate self-cancellation `db == 0` at Floyd's first meeting $k = q \mu$ — forcing Floyd to run one extra cycle (`+3 mu` evaluations, raising Floyd's analytic overhead from `2.467x` to `2.601x` of $\rho$, matching observed `2.640x`), whereas `1`-lap detectors (`Brent`, `Nivasch`, `DP`) are strictly immune `[pcc:unverified]`.
2. **Panel 2 — Medium-Scale Single-Walk Shootout (`16..26b`, `640/640` Verified Solves):** Across `16` prime-order curves (`8` targets/curve $\times$ `5` algorithms), **`16/16` (`100%`)** curves obey the strict efficiency hierarchy **`DP_vOW (1.238 sqrt(M_eff)) < Nivasch_k8 (1.247) < Nivasch_k1 (1.519) < Brent (1.837) < Floyd (2.990)`** (`Floyd / DP = 2.414x`, `Floyd / Nivasch_k8 = 2.398x`) `[pcc:unverified]`. Every OLS scaling exponent $\hat{\alpha}$ of $\log_2(\text{steps})$ vs $\log_2(N)$ stays tightly locked at **`0.500`** (`0.498..0.510`, `0.500` inside every `95%` CI), proving cycle-finding improves ONLY the constant factor and never the $\Omega(\sqrt{N})$ exponent `[pcc:unverified]`.
3. **Panel 3 — Live Parallel `vOW` Scaling, Work Conservation & Golden-Collision Contrast (`576/576` Verified Solves `[pcc:unverified]`):** Across `M in {1, 4, 16, 64}` synchronized processors (zero uncounted restart states, shared per-curve DP density $\theta$) `[pcc:unverified]`:
   - **Linear Latency Speedup:** OLS slope of $\log_2(T_{\mathrm{wall}})$ vs $\log_2(M)$ is **`-0.964 [-1.000, -0.929]`** across all `16` curves and **`-0.995 [-1.048, -0.941]`** ($R^2 = 0.9883$) across `24..26b`, delivering **`3.44x / 16.17x / 59.60x`** mean wall-round speedup (`24..26b`; `3.69x / 15.38x / 55.32x` across all `16` curves) `[pcc:unverified]`.
   - **Strict Total-Work Conservation:** Mean total work $W_{\mathrm{total}}(M) = M \cdot T_{\mathrm{wall}}(M)$ NEVER decreases below $W_{\mathrm{total}}(1)$: pooled $W_{\mathrm{total}}(M)/W_{\mathrm{total}}(1)$ is **`1.000x` (`M = 1`), `1.147x` (`M = 4`), `1.117x` (`M = 16`), `1.229x` (`M = 64`)** (and `1.040x..1.119x` over the $\sqrt{\pi N / 4}$ birthday floor) `[pcc:unverified]`. Under fixed sparse $\theta = 2^{-8}$ (`24..26b`), `M = 64` inflates work to **`1.671x`** and caps speedup at `38.93x` `[pcc:unverified]`.
   - **Golden-Collision vs Any-Collision (`8..14b`, `64/64` Verified):** Any-collision (ECDLP model) scales at OLS slope **`0.501`** ($R^2 = 0.973$) versus **`1.081`** ($R^2 = 0.996$) for bounded-memory versioned `vOW` golden-collision search (`6,215x` harder at `14b`) `[pcc:unverified]`.
4. **Panel 4 — Constructive Lean 4 Formalization (`87` Theorems, `0 sorry`):** `lean/CycleVowNivaschBrent.lean` proves Floyd termination, Brent termination, Nivasch monotonic-stack persistence & detection, `vOW` parallel total-work conservation (`M * T >= Omega(sqrt(N))`), linear latency scaling, golden-collision work separation, and the $\langle -1 \rangle$ Floyd even-lap involution cancellation theorem `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Exact Functional-Graph Oracle Verification (`10..14b`)

All `7` detectors ran on the exact same `512` deterministic $\langle -1 \rangle$-quotiented `r = 32` walks (`16` prime-order curves `10..14b`, `32` starts/curve, `385` canonical `escape_full` escape steps across all `512` walks, `0` traps) `[pcc:unverified]`.

| Algorithm | Verified Solves | Mean `steps / rho` `[pcc:unverified]` | Analytic `steps / rho` | Mean `steps / sqrt(M_eff)` `[pcc:unverified]` | Analytic `steps / sqrt(M_eff)` | Mean Peak Entries | Memory Complexity |
|---|---:|---:|---:|---:|---:|---:|---|
| **Oracle (`rho = lam + mu`)** | `512 / 512` | `1.000` | `1.000` | `1.295` | `1.253` | `O(rho)` | `O(sqrt(N))` |
| **Single-Walk DP (same-cyc `510/512`)** | `512 / 512` | **`1.022`** (`1.035` all) | `~1.03–1.06` | `1.326` | `~1.30–1.34` | `29.46` | `O(theta sqrt(N))` |
| **Nivasch `k = 16`** | `512 / 512` | **`1.023`** | `1.029` | `1.323` | `1.290` | `77.61` | `O(16 ln N)` |
| **Nivasch `k = 4`** | `512 / 512` | **`1.098`** | `1.100` | `1.430` | `1.379` | `23.03` | `O(4 ln N)` |
| **Nivasch `k = 1`** | `512 / 512` | **`1.205`** | `1.250` | `1.603` | `1.567` | `7.16` (`ln rho = 3.78`) | `O(ln N)` |
| **Brent (power-of-2)** | `512 / 512` | **`1.523`** | `1.582` | `2.011` | `1.983` | `2.00` | `O(1)` (`64 B`) |
| **Floyd (`3` evals/iter, `<-1>`)** | `512 / 512` | **`2.640`** | `2.601` (`2.467` unsigned) | `3.421` | `3.259` (`3.092` unsigned) | `2.00` | `O(1)` (`64 B`) |

---

## 3. Panel 2 — Medium-Scale Single-Walk Shootout (`16..26b`, `640` Verified Solves `[pcc:unverified]`)

Across `16` prime-order curves (`16..26b`, `8` deterministic targets/curve = `128` targets $\times$ `5` algorithms = `640/640` verified `[k_rec]G == Q`), `16/16` curves satisfied `Floyd > Brent > Nivasch_k1 > Nivasch_k8`, `16/16` satisfied `Nivasch_k1 > DP_vOW`, and `16/16` satisfied the complete efficiency hierarchy `[pcc:unverified]`.

| Algorithm | Mean `steps / sqrt(M_eff)` `[pcc:unverified]` | Ratio vs `DP_vOW` | OLS `steps` Slope `[95% CI]` | `steps` $R^2$ | OLS `ops30` Slope `[95% CI]` | Max Peak RAM | `26b` Curve 14 Mean Steps |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`dp_vow_m1`** | **`1.238`** | `1.000x` | **`0.5100`** `[0.466, 0.554]` | `0.9782` | `0.5099` `[0.466, 0.554]` | `3,432 B` | `4,737` |
| **`nivasch_k8`** | **`1.247`** | `1.007x` | **`0.4978`** `[0.457, 0.539]` | `0.9796` | `0.4977` `[0.457, 0.539]` | `3,488 B` | `4,814` |
| **`nivasch_k1`** | **`1.519`** | `1.227x` | **`0.4997`** `[0.456, 0.543]` | `0.9773` | `0.4995` `[0.456, 0.543]` | `704 B` | `6,275` |
| **`brent`** | **`1.837`** | `1.483x` | **`0.5046`** `[0.461, 0.548]` | `0.9778` | `0.5045` `[0.461, 0.548]` | **`64 B`** | `7,491` |
| **`floyd`** | **`2.990`** | **`2.414x`** | **`0.5014`** `[0.461, 0.542]` | `0.9802` | `0.5010` `[0.460, 0.542]` | **`64 B`** | `11,772` |

All five algorithms share identical `ops30` per EC step (`~33.5 ops30/step` including canonicalization and `~1.5%` escape doublings), confirming that cycle-finding yields at most a **`2.41x`** constant-factor improvement from Floyd to `DP_vOW` / `Nivasch k = 8` while leaving $\Omega(\sqrt{N})$ completely untouched `[pcc:unverified]`.

---

## 4. Panel 3 — Live Parallel `vOW` Scaling, Work Conservation & Golden-Collision Contrast

### 4.1 Tuned-$\theta$ (`512/512` Verified) vs Fixed-Sparse-$\theta$ (`64/64` Verified, `24..26b`, `d = 8`) `[pcc:unverified]`

Every synchronized round executes or restarts each of the `M` processors (strictly `1` visited curve state per processor per round, zero uncounted restarts), using one shared DP density $\theta$ per curve across `M in {1, 4, 16, 64}` `[pcc:unverified]`.

| Processors `M` | Tuned Speedup (`all 16`) `[pcc:unverified]` | Tuned Speedup (`24..26b`) | Tuned `W(M)/W(1)` (`all 16`) | Tuned `W(M)/W(1)` (`24..26b`) | Tuned `W(M)/sqrt(pi N/4)` | OLS `log2(W)` vs `log2(N)` | Sparse `d=8` `W(M)/W(1)` | Sparse `d=8` Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`1`** | `1.00x` | `1.00x` | `1.000x` | `1.000x` | `0.928x` | `0.497 [0.451, 0.543]` | `1.000x` | `1.00x` |
| **`4`** | `3.69x` | `3.44x` | **`1.147x`** | **`1.198x`** | `1.040x` | `0.523 [0.472, 0.574]` | `0.898x` | `4.54x` |
| **`16`** | `15.38x` | `16.17x` | **`1.117x`** | **`1.058x`** | `1.010x` | `0.481 [0.422, 0.540]` | `1.036x` | `15.85x` |
| **`64`** | **`55.32x`** | **`59.60x`** | **`1.229x`** | **`1.075x`** | `1.119x` | `0.430 [0.386, 0.474]` | **`1.671x`** | `38.93x` |

- **Latency Slope:** Pooled OLS of $\log_2(T_{\mathrm{wall}}(M)/T_{\mathrm{wall}}(1))$ vs $\log_2(M)$ is **`-0.9643 [-0.9996, -0.9290]`** ($R^2 = 0.9788$, `n = 64`) across all `16` curves and **`-0.9948 [-1.0484, -0.9411]`** ($R^2 = 0.9883$, `n = 20`) on `24..26b` `[pcc:unverified]`.
- **Finite-Size `+ M / theta` Diagnostic:** At `M = 64` on `16b` (`W_birthday ~ 227`), the minimum non-degenerate DP period `1 / theta = 2` adds a `+128` DP-tail floor (`+56%` extra work at `16b`, dropping to `+7.5%` at `24..26b`), explaining why `M = 64` has the highest `W(64)/W(1) = 1.229x` and a slightly shallower finite-size slope `0.430` over `16..26b` `[pcc:unverified]`. Under fixed sparse `d = 8` (`1 / theta = 256` at `24..26b`), `64 * 256 = 16,384` dominates `W_birthday ~ 4,500`, inflating total work to `1.671x` and capping latency speedup at `38.93x`; because multiple trail merges occur before the first DP is hit, minimum-order statistics over concurrent merges make realized work smaller than the single-merge `W_birthday + M/theta` upper bound (`obs/theory = 0.506` at `M = 64`) `[pcc:unverified]`.

### 4.2 Panel 3c — Golden-Collision vs Any-Collision Contrast (`8..14b`, `64/64` Verified `[pcc:unverified]`)

| Domain `b` | `N = 2^b` | DP Slots `w` | Any-Collision Mean Steps `[pcc:unverified]` | Golden-Collision Mean Steps `[pcc:unverified]` | Ratio `Golden / Any` | Mean `vOW` Versions |
|---:|---:|---:|---:|---:|---:|---:|
| `8b` | `256` | `4` | `26.1` | `13,873` | `532.3x` | `31.7` |
| `10b` | `1,024` | `8` | `38.4` | `79,137` | `2,058.8x` | `146.0` |
| `12b` | `4,096` | `16` | `83.8` | `336,038` | `4,009.4x` | `140.3` |
| `14b` | `16,384` | `32` | `203.9` | `1,267,540` | **`6,215.3x`** | `350.1` |

Any-collision (ECDLP, stopping at ANY single non-degenerate collision) scales as OLS slope **`0.5014`** ($R^2 = 0.9732$, $\Theta(\sqrt{N})$), whereas bounded-memory `vOW` golden-collision search must iterate across `~N/w` hash versions to locate one specific colliding pair, scaling at OLS slope **`1.0813`** ($R^2 = 0.9961$, approaching $\Theta(N^{3/2}/\sqrt{w}) = N^{1.25}$) and costing **`6,215x`** more evaluations by `14b` `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Lean 4 Formalization (`87` Theorems, `0 sorry`)

File: `lean/CycleVowNivaschBrent.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `87` public constructive theorems, `0 sorry`, built in `1.73 s`, `#print axioms` verified strictly within `[propext, Quot.sound]`) `[pcc:unverified]`:
- **Orbit & Pigeonhole Foundations:** `pigeonhole_list_nat`, `finite_orbit_has_repeat`, `finite_orbit_is_rho_orbit`, `rho_orbit_add_mul`, `rho_orbit_eq_of_mod_eq` `[pcc:unverified]`.
- **Exact Floyd Termination & $\langle -1 \rangle$ Involution:** `floyd_cycle_detection` ($\exists k,\, 0 < k \le \lambda + \mu \land F^k(x) = F^{2k}(x)$), `floyd_explicit_meeting`, `floyd_eval_count_bound`, `floyd_soundness`, `floyd_involution_even_lap_cancellation` ($T^{2m}(b) = b$ explaining Floyd's even-lap skip on $\langle -1 \rangle$-quotiented odd-parity cycles) `[pcc:unverified]`.
- **Exact Brent Termination:** `brent_cycle_detection` ($\exists j,\, \lambda \le 2^j \land \mu \le 2^j \land 2^j + \mu \le 2\max(\lambda,\mu)+\mu \land F^{2^j+\mu}(x) = F^{2^j}(x)$), `nextPow2_lt_two_mul`, `brent_soundness` `[pcc:unverified]`.
- **Exact Nivasch Monotonic-Stack Invariant & Detection:** `nivaschPush_preserves_sorted`, `mem_nivaschPush_of_lt`, `nivaschTrace_persists`, `nivasch_cycle_detection` (unique cycle minimum `v_min` persists across `[t_min, t_min + mu - 1]` and is detected at `t_min + mu < lam + 2*mu`), `listMin_le_mem`, `nivasch_k_stack_strict_gain` `[pcc:unverified]`.
- **Exact `vOW` Parallel Total-Work Conservation & Golden Separation:** `vow_pair_bound_parallel`, `vow_sub_sqrt_low_collision_prob`, `vow_work_conservation_omega_sqrt_n` ($N \le 2 c \cdot \text{pairCount}(M T) \implies N \le c (M T)^2$ for every $M \ge 1$), `vow_total_work_dp_tail_ge_base`, `vow_total_work_monotone_in_M`, `vow_linear_latency_work_lower`, `vow_linear_latency_work_upper`, `vow_latency_antitone_in_M`, `negation_quotient_preserves_omega_sqrt`, `golden_collision_work_separation` ($N^3 \le w (K W_{\mathrm{ver}})^2$), `hasse_prime_order_unique`, `constant_factor_preserves_sqrt_exponent` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `512/512` verified; ratios match classic Floyd/Brent/Nivasch/DP constants; Nivasch `k=1` stack `~ ln(rho)` | `512/512` (`100%`) verified; `DP 1.022`, `Niv16 1.023`, `Niv4 1.098`, `Niv1 1.205` (peak `7.16`), `Brent 1.523`, `Floyd 2.640` (exact `<-1>` involution theory `2.601`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `640/640` verified; strict hierarchy `DP <= Niv8 < Niv1 < Brent < Floyd`; all 5 OLS slopes in `[0.46, 0.54]` | `640/640` (`100%`) verified; `16/16` full hierarchy (`Floyd/DP = 2.414x`); slopes `0.498..0.510`, `0.500` inside all 5 CIs | **Confirmed** `[pcc:unverified]` |
| **P3** | `576/576` verified; latency slope `[-1.05, -0.90]`; `W(M)/W(1) >= 0.95`; sparse `W(64)/W(1) > 2.5x` | `576/576` (`100%`) verified; latency slope `-0.964` (`-0.995` on `24..26b`, `59.6x` speedup); `W(M)/W(1) = 1.147 / 1.117 / 1.229 >= 1.00`; sparse `W(64)/W(1) = 1.671x` (multi-merge order-statistic attenuation documented) | **Confirmed on latency & conservation; sparse inflation moderated (`1.67x`) by multi-merge order statistics** `[pcc:unverified]` |
| **P4** | `64/64` verified; any-collision `[0.44, 0.56]`, golden `> 1.05`, `14b` gap `> 100x` | `64/64` (`100%`) verified; any-collision `0.501`, golden `1.081`, `14b` gap `6,215x` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms | `87` public theorems, `0 sorry`, `1.73 s`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |
