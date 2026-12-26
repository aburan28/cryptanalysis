# Wave 57D Report: Prime-Field `E(F_p)` Modular Parametrization (`X_0(N) -> E`), Manin Symbols, Lift Conductor Explosion & Planted Small-Conductor Mordell–Weil Barrier (`PRIME-MODULAR-SYMBOLS-CONDUCTOR-FLOOR-20261225`)

- **Study ID:** `PRIME-MODULAR-SYMBOLS-CONDUCTOR-FLOOR-20261225` (`EXP-PMSCF-001`)
- **Branch:** `research/prime-modular-symbols-conductor-floor-20261225`
- **Verdict:** **CLOSED_OBSTRUCTED** (`falsifier_triggered = false` `[pcc:unverified]`)
- **Benchrec Record:** [20261225T2359Z-prime-modular-symbols-conductor-floor-20261225.json](file:///home/adamburan/work/wt-prime-modular-symbols-conductor-floor-20261225/benchmarks/records/20261225T2359Z-prime-modular-symbols-conductor-floor-20261225.json) (`commit_dirty: false`, cold build + sweep wall time `5.738 s`, Rust sweep `1.945 s` `[pcc:unverified]`)
- **Raw Measurements:** [measurements.json](file:///home/adamburan/work/wt-prime-modular-symbols-conductor-floor-20261225/research/prime_field_modular_symbols_conductor_floor_20261225/results/measurements.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-modular-symbols-conductor-floor-20261225/research/prime_field_modular_symbols_conductor_floor_20261225/REPORT.svg) (`15.4 KiB`) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-modular-symbols-conductor-floor-20261225/research/prime_field_modular_symbols_conductor_floor_20261225/REPORT.pdf) (`9.7 KiB`)
- **Lean 4 Formalization:** [ModularSymbolsConductorFloor.lean](file:///home/adamburan/work/wt-prime-modular-symbols-conductor-floor-20261225/research/prime_field_modular_symbols_conductor_floor_20261225/lean/ModularSymbolsConductorFloor.lean) (`90` proved theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, zero external deps, standard axioms only, `lake build` `1.03 s` `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-modular-symbols-conductor-floor-20261225/research/prime_field_modular_symbols_conductor_floor_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-evaluator `accept`, score `1838`, head `sha256:0e7c291f9f9b9059b4df0c6db0be931cfd36d9947a282e7d05e4e7b91298bcf2` `[pcc:unverified]`)
- **PCC Hygiene:** Zero `PCC-*` claims minted; every empirical count, ratio, slope, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Characteristic-zero modular-curve structure — the modular parametrization $\varphi_E : X_0(N_{\mathrm{cond}}) \to E$, Manin symbols $M_2(\Gamma_0(N_{\mathrm{cond}}))$, Heilbronn–Merel Hecke operators $T_\ell$, and even a **free** tiny-conductor global lift with known Mordell–Weil generators — encounters a **double exponential-scale barrier** against sub-Pollard-$\rho$ ($o(\sqrt{N})$) discrete logarithms on prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`:

1. **Panel 1 — Live Manin Symbols & Exact Eichler–Shimura Positive Control (`9` levels, `10` curves, `0.011 s` `[pcc:unverified]`):**
   - Our zero-dependency exact-rational Manin-symbol engine reproduces exact projective-line size $|\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})| = \psi(N) = N \prod_{q \mid N}(1 + 1/q) > N$ on `9/9` (`100%`) levels $N \in \{11, 14, 15, 17, 19, 20, 21, 32, 37\}$, exact cuspidal dimension $\dim S_2^+(\Gamma_0(N)) = g(X_0(N)) \in \{1,1,1,1,1,1,1,1,2\}$ on `9/9` (`100%`) levels, and exact Hecke $T_\ell$ invariance on `9/9` levels `[pcc:unverified]`.
   - Across all `10` curves (`11a1`, `14a1`, `15a1`, `17a1`, `19a1`, `20a1`, `21a1`, `32a1`, `37a1`, `37b1`) and all `11` primes $\ell \in \{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31\}$ ($\ell \nmid N$), exact Heilbronn–Merel Hecke eigenvalues match Frobenius traces $a_\ell(E) = \ell + 1 - \#E(\mathbb{F}_\ell)$ on **`98/98` (`100.0%`)** of `(curve, ell)` pairs (including simultaneous rational diagonalization of the genus-`2` space $S_2^+(\Gamma_0(37))$ into `37a1` and `37b1`) `[pcc:unverified]`.
2. **Panel 2 — Exhaustive Global Lift Conductor & Naive-Height Floor (`H <= 108,000,000`, `30` primes `8..17b`, `480` target curves, `1.787 s` `[pcc:unverified]`):**
   - Exhausting all minimal non-singular short-Weierstrass curves $\tilde{E}: y^2 = x^3 + Ax + B$ in $H(A, B) = \max(4|A|^3, 27 B^2) \le 108{,}000{,}000$ (`|A| <= 300, |B| <= 2000`) enumerates `1,201,390` minimal curves yielding **`1,157,325` distinct rational $j$-invariants over $\mathbb{Q}$** `[pcc:unverified]`.
   - Reducing the sorted catalog mod `30` primes (`8..17b`, hitting `480/480` random prime-order target curves) confirms exact $H^{5/6}/p$ box-counting coverage: the OLS log-log slope of exact $50\%$-coverage height $H_{50}(p)$ vs $p$ is **`1.1980`** ($R^2 = 0.9995$, within `0.17%` of theoretical **`6/5 = 1.2000`** `[pcc:unverified]`).
   - Across `480` random prime-order target curves, minimum-height $H_{\min}$ scales as $p^{1.2102}$, minimum-height $|\Delta_{\min}|$ scales as $p^{1.1977}$, and even after minimizing the squarefree radical $\mathrm{rad}(|\Delta|)$ over **every** box hit, $\mathrm{rad}_{\min}$ scales as $p^{1.3746}$ and the Manin-symbol dimension $\psi(\mathrm{rad}_{\min}) = |\mathbb{P}^1(\mathbb{Z}/\mathrm{rad}_{\min}\mathbb{Z})|$ scales as $p^{1.3608}$ — outgrowing Pollard $\rho$'s $\sqrt{p}$ with slope **`+0.8608`** and reaching **`1,665.69x`** $\sqrt{p}$ by just `17` bits `[pcc:unverified]`.
3. **Panel 3 — Best-Case Oracle Control: Free Small-Conductor Rank-1 & Rank-2 `E(Q)` Curves (`37a1..389a1`, `14..22b`, `0.093 s` `[pcc:unverified]`):**
   - **Control 3A (`35` prime-order reductions `14..22b`):** `1,050/1,050` (`100.0%`) exact `BigInt` reduction homomorphism checks $([m]P_0) \bmod p = [m](P_0 \bmod p)$ pass with zero discrepancies `[pcc:unverified]`. Naive height $h_{\mathrm{naive}}(x([m]P_0))$ grows quadratically with OLS log-log slopes in **`[2.0051, 2.0343]`** (theory `2.0000` `[pcc:unverified]`). On rank-`2` `389a1` ($P_1 = (-1, 1)$), the exact $y$-denominator already reaches **`101` decimal digits by `m = 15`** and **`402` decimal digits by `m = 30`** `[pcc:unverified]`.
   - **Target 3B (`30` instances `14..20b`, `120` planted controls, `120` cold targets, `7,680` shift probes):** Both bounded-$d$ search and 2D Gauss/LLL rational reconstruction recover **`120/120` (`100.0%`)** planted small-height controls `[pcc:unverified]`. On cold scalar-blind targets $Q = [k]P_0$ across `7,680` shifts $Q + [i]P_0$, both methods observe **`0/7,680` cold hits** (expected `5.10` from the Mordell–Weil ball density $M_{\mathrm{ball}}(D_{\max})/N$, $z = -2.26$, `0` hits on $b \ge 16$ `[pcc:unverified]`). While $N$ grows `64x` from `14b` to `20b`, the mean liftable Mordell–Weil ball $M_{\mathrm{ball}}(D_{\max})$ crawls from `22.8` to only `27.6` points `[pcc:unverified]`. Matched cold `W = 16` cycle-free Pollard $\rho$ certifies **`120/120` (`100.0%`)** solves with `0` A/A drift (`mean S_rho = 2.120`, `20b S_rho = 1.976`), dominating free-lift search ($S_{\mathrm{lift}} = 40.06$ at `20b`, **`20.27x`** worse than Pollard $\rho$ and diverging as $\Omega(\sqrt{N}/(\log N)^{r/2})$ `[pcc:unverified]`).
4. **Panel 4 — Constructive Lean 4 (`v4.34.1`) Formalization (`1.03 s` build `[pcc:unverified]`):**
   - `90` kernel-checked theorems (`0 sorry`, zero external dependencies, standard axioms only) formalize `SL_2(Z)` Manin relations (`S^2 = -I`, `U^3 = I`, `J U J = U^2`), exact $|\mathbb{P}^1(\mathbb{Z}/p\mathbb{Z})| = p + 1$ and $\psi(p^k) > p^k$, the constructive pigeonhole $\Omega(p^{6/5})$ conductor floor and $\Omega(p^{7/10})$ super-$\rho$ gap, rank-`1`/rank-`2`/rank-`r` quadratic height-ball cardinality bounds forcing $B = \Omega(N^2)$, and homomorphism preservation plus the free-lift DLP barrier (including a concrete `256`-bit witness forcing $S \ge 2^{235} \gg 2^{128}$) `[pcc:unverified]`.

---

## 2. Panel 1: Exact Manin Symbols & Eichler–Shimura Hecke Eigenvalues

All `9` levels $N \in \{11, 14, 15, 17, 19, 20, 21, 32, 37\}$ satisfy exact Manin-symbol quotient dimension $\dim M_2^+(\Gamma_0(N)) = g(X_0(N)) + c^+(N) - 1$, exact cuspidal dimension $\dim S_2^+(\Gamma_0(N)) = g(X_0(N))$, exact Hecke invariance $T_\ell(S_2^+) \subseteq S_2^+$, and `100.0%` (`98/98`) exact Eichler–Shimura match between Heilbronn–Merel eigenvalues and exhaustive Frobenius traces $a_\ell(E) = \ell + 1 - \#E(\mathbb{F}_\ell)$ `[pcc:unverified]`:

| Level $N$ | $|\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})|$ (`psi(N)`) | $\dim M_2^+$ | $\dim S_2^+$ (`g`) | Cusps $c^+$ | $T_\ell$ Invariant | Curves | Hecke Match `[pcc:unverified]` |
|---:|---:|---:|---:|---:|:---:|---|---:|
| `11` | `12` (`12`) | `2` | `1` (`1`) | `2` | Yes | `11a1` | `10/10` |
| `14` | `24` (`24`) | `4` | `1` (`1`) | `4` | Yes | `14a1` | `9/9` |
| `15` | `24` (`24`) | `4` | `1` (`1`) | `4` | Yes | `15a1` | `9/9` |
| `17` | `18` (`18`) | `2` | `1` (`1`) | `2` | Yes | `17a1` | `10/10` |
| `19` | `20` (`20`) | `2` | `1` (`1`) | `2` | Yes | `19a1` | `10/10` |
| `20` | `36` (`36`) | `6` | `1` (`1`) | `6` | Yes | `20a1` | `9/9` |
| `21` | `32` (`32`) | `4` | `1` (`1`) | `4` | Yes | `21a1` | `9/9` |
| `32` | `48` (`48`) | `6` | `1` (`1`) | `6` | Yes | `32a1` | `10/10` |
| `37` | `38` (`38`) | `3` | `2` (`2`) | `2` | Yes | `37a1`, `37b1` | `22/22` |
| **Total** | **`9/9` exact $\psi(N) > N$** | — | **`9/9` exact** | — | **`9/9`** | **`10` curves** | **`98/98` (`100.0%`)** |

Because constructing the Manin-symbol presentation $M_2(\Gamma_0(N))$ requires $|\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})| = \psi(N) \ge N + 1$ generators, any algorithm operating on $M_2(\Gamma_0(N_{\mathrm{cond}}))$ or $X_0(N_{\mathrm{cond}})$ pays at least $\Omega(N_{\mathrm{cond}})$ space and time `[pcc:unverified]`.

---

## 3. Panel 2: Global Lift Naive-Height & Conductor Explosion (`8..17b`)

Exhausting every minimal non-singular short-Weierstrass curve in $H(A, B) = \max(4|A|^3, 27 B^2) \le 108{,}000{,}000$ produces `1,201,390` minimal curves and **`1,157,325` distinct rational $j$-invariants** `[pcc:unverified]`. Across `30` primes (`3` per bit-length `8..17b`) and `480/480` hit random prime-order target curves (`16` per prime), the measured bit-rung averages are `[pcc:unverified]`:

| Bits | Mean $p$ | Mean $H_{50}(p)$ | Mean $H_{\min}(E_0)$ | Mean $|\Delta_{\min}(E_0)|$ | Mean $\mathrm{rad}_{\min}$ (all hits) | Mean $\psi(\mathrm{rad}_{\min})$ | $\psi(\mathrm{rad}_{\min}) / \sqrt{p}$ `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8b` | `219.7` | `2,482.7` | `3,643.5` | `60,957` | `42.3` | `90.4` | `6.15x` |
| `9b` | `425.7` | `4,882.7` | `7,450.3` | `149,356` | `94.9` | `201.5` | `9.74x` |
| `10b` | `890.3` | `12,717.0` | `27,475.4` | `404,675` | `129.6` | `300.9` | `10.05x` |
| `11b` | `1,834.3` | `30,430.7` | `47,781.1` | `733,771` | `393.4` | `882.5` | `20.40x` |
| `12b` | `3,097.0` | `59,299.7` | `117,548.3` | `1,928,666` | `872.3` | `1,916.2` | `34.55x` |
| `13b` | `5,921.7` | `123,025.3` | `187,675.8` | `2,968,102` | `2,232.0` | `4,822.5` | `61.81x` |
| `14b` | `13,406.3` | `319,747.7` | `618,602.7` | `9,179,468` | `7,773.0` | `17,046.0` | `148.25x` |
| `15b` | `22,119.7` | `590,992.7` | `1,030,319.4` | `19,131,362` | `22,160.2` | `44,969.6` | `297.00x` |
| `16b` | `50,047.0` | `1,599,489.3` | `3,115,791.5` | `44,219,957` | `29,170.5` | `58,549.5` | `259.31x` |
| `17b` | `116,117.0` | `4,340,001.0` | `6,780,705.6` | `114,671,129` | `274,176.0` | `571,017.9` | **`1,665.69x`** |

**OLS Log-Log Exponents Across All `30` Primes (`8..17b`) `[pcc:unverified]`:**
- $\log H_{50}(p)$ vs $\log p$: slope **`1.1980`** ($R^2 = 0.9995$, theory `6/5 = 1.2000`).
- $\log H_{\min}(E_0)$ vs $\log p$: slope **`1.2102`** (theory `1.2000`).
- $\log |\Delta_{\min}(E_0)|$ vs $\log p$: slope **`1.1977`** (theory `1.2000`).
- $\log \mathrm{rad}_{\min}$ (minimized over every hit in $H \le 108\text{M}$) vs $\log p$: slope **`1.3746`**; $\log \psi(\mathrm{rad}_{\min})$ slope **`1.3608`**; $\log(\psi(\mathrm{rad}_{\min})/\sqrt{p})$ slope **`+0.8608`**.
- **Mechanism:** Because at most $O(H^{5/6})$ distinct rational $j$-invariants exist below naive height $H$, pigeonhole coverage forces generic prime-field curves to require lift height $H = \Omega(p^{6/5})$ and Manin-symbol dimension $\Omega(p^{6/5}) \gg O(p^{1/2})$, diverging above Pollard $\rho$ by $\Omega(p^{7/10})$ `[pcc:unverified]`.

---

## 4. Panel 3: Free Small-Conductor Rank-1 & Rank-2 Oracle Control (`14..22b`)

Even if an oracle bypasses Panel 2 completely and hands the adversary a tiny-conductor lift $E/\mathbb{Q}$ ($N_{\mathrm{cond}} \le 389$) together with its exact Mordell–Weil generators, Panel 3 proves that quadratic canonical height blowup destroys cold-target lifting `[pcc:unverified]`:

### 4.1 Control 3A: Exact Homomorphism & Quadratic Height Blowup (`35` prime-order reductions, `14..22b`)

| Curve | $N_{\mathrm{cond}}$ | Rank | $\hat{h}_{\mathrm{Silv}}(P_0)$ est | $\log h_{\mathrm{naive}}$ vs $\log m$ slope | $m=15$ $x$-den digits | $m=15$ $y$-den digits | $m=30$ $x$-den digits | $m=30$ $y$-den digits | Homomorphism `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `37a1` | `37` | `1` | `0.025459` | `2.0343` | `5` | `8` | `20` | `30` | `210/210` |
| `43a1` | `43` | `1` | `0.031304` | `2.0171` | `7` | `10` | `25` | `37` | `210/210` |
| `53a1` | `53` | `1` | `0.046438` | `2.0174` | `9` | `14` | `37` | `55` | `210/210` |
| `61a1` | `61` | `1` | `0.039441` | `2.0148` | `8` | `12` | `31` | `47` | `210/210` |
| `389a1` | `389` | `2` | `0.343217` | `2.0051` | `67` | **`101`** | `268` | **`402`** | `210/210` |
| **Total** | — | — | — | **`[2.0051, 2.0343]`** | — | **Max `101`d** | — | **Max `402`d** | **`1,050/1,050` (`100%`)** |

(Note: Silverman's $\frac{1}{2}$-normalized canonical height $\hat{h}_{\mathrm{Silv}}(P) = \frac{1}{2}\lim h_{\mathrm{naive}}(x([m]P))/m^2$ equals half the LMFDB/Cremona height; doubling our estimates recovers LMFDB values `0.0509`, `0.0626`, `0.0929`, `0.0789`, `0.6864` `[pcc:unverified]`. On `389a1`, even `[3]P_1` already exceeds the `14..17b` rational-reconstruction uniqueness denominator limit $d_{\max} = \lfloor p^{1/4} \rfloor$ `[pcc:unverified]`.)

### 4.2 Target 3B: Cold-Target Lifting vs Matched `W = 16` Pollard $\rho$ (`30` instances, `14..20b`)

- **Planted Small-Height Controls:** `120/120` (`100.0%`) recovered by bounded-$d$ search AND `120/120` (`100.0%`) recovered by exact 2D Gauss/LLL rational reconstruction (`96/96` rank-`1` `[2..5]P_0` + `24/24` rank-`2` `389a1` small lattice points `[2]P_1, P_1+P_2, P_1-P_2, [2]P_2` `[pcc:unverified]`).
- **Cold Scalar-Blind Targets (`120` targets $\times$ `64` shifts = `7,680` shift probes) vs Matched `W = 16` Pollard $\rho$ (`120/120` certified, `0` A/A drift `[pcc:unverified]`):**

| Bits | Instances | Cold Shifts | Cold Hits | Expected Hits | Mean $M_{\mathrm{ball}}(D_{\max})$ | Mean $S_\rho$ (`W=16`) | Expected $S_{\mathrm{lift}}$ | $S_{\mathrm{lift}} / S_\rho$ `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `14b` | `5` | `1,280` | `0` | `2.628` | `22.8` | `2.557` | `5.54` | `2.17x` |
| `15b` | `5` | `1,280` | `0` | `1.277` | `23.2` | `2.409` | `8.11` | `3.36x` |
| `16b` | `5` | `1,280` | `0` | `0.647` | `23.6` | `1.688` | `11.65` | `6.90x` |
| `17b` | `5` | `1,280` | `0` | `0.344` | `24.0` | `2.191` | `15.52` | `7.09x` |
| `18b` | `5` | `1,280` | `0` | `0.158` | `25.6` | `1.900` | `22.33` | `11.76x` |
| `20b` | `5` | `1,280` | `0` | `0.042` | `27.6` | `1.976` | `40.06` | **`20.27x`** |
| **Total** | **`30`** | **`7,680`** | **`0`** | **`5.096`** (`z=-2.26`) | — | **`2.120`** | — | **Diverges $\Omega(\sqrt{N}/(\log N)^{r/2})$** |

---

## 5. Panel 4: Constructive Lean 4 Formalization (`90` Theorems, `0 sorry`)

File [ModularSymbolsConductorFloor.lean](file:///home/adamburan/work/wt-prime-modular-symbols-conductor-floor-20261225/research/prime_field_modular_symbols_conductor_floor_20261225/lean/ModularSymbolsConductorFloor.lean) compiles under `leanprover/lean4:v4.34.1` in `1.03 s` with zero external dependencies, `0 sorry`, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`; `hom_smulInt` uses zero axioms `[pcc:unverified]`):

- **Section 1 (`SL_2(Z)` Manin Generators & Action):** `det_mul`, `S_sq_eq_negId`, `U_cube_eq_id`, `T_cube_eq_negId`, `Iconj_conj_S`, `J_conj_U` (proving $J = I S$ conjugates $U \mapsto U^2$, so $I$ preserves 3-term relations modulo 2-term relations), and `actRow_assoc`.
- **Section 2 ($\mathbb{P}^1(\mathbb{Z}/p\mathbb{Z})$ & Dedekind $\psi(N)$):** Constructive bijection `P1Prime p <-> Fin (p + 1)` (`p1_prime_card_eq`, `p1_prime_nodup`), `psiPrimePow_gt_pow` ($p^k < \psi(p^k)$), and exact `panel1_psi_values` for all `9` levels `11..37`.
- **Section 3 (Box Counting, Pigeonhole & $\Omega(p^{6/5})$ Floor):** `naiveHeight_sixth_power_bound` ($314928 (ab)^6 \le H^5$), constructive `pigeonhole_fin_nodup` and `image_nodup_card_le_domain`, `conductor_height_floor_six_fifths` ($p^6 \le (2C)^6 H^5$), and `super_rho_seven_tenths_gap` ($p^7 R^{10} \le K_0^2 K_1^5 H^{10}$).
- **Section 4 (Quadratic Canonical Height Balls):** `quadHeight_natAbs_le_sqrt`, `rank1_height_ball_card_bound` ($\le 2\lfloor\sqrt{B/h_0}\rfloor + 1$), `rank2_height_ball_card_bound` ($\le (2k+1)^2$), `symIntBoxR_length` ($(2k+1)^r$), and `rank1_coverage_forces_quadratic_height` ($(N-1)^2 h_0 \le 4B$, proving logarithmic height $B = \Omega(N^2)$).
- **Section 5 (Homomorphism & Free-Lift DLP Barrier):** `hom_smulNat`, `hom_smulInt`, `hom_preserves_shift`, `free_lift_strictly_loses_to_rho` ($4M^2 < N \land N \le 2SM \implies N < S^2$), `free_lift_256bit_barrier` ($S \ge 2^{235}$ even for $M = 2^{20}$), and `combined_modular_symbols_conductor_barrier`.

---

## 6. Prediction Audit & Conclusion

All four pre-registered predictions (`P1`–`P4` in [PREDICTIONS.md](file:///home/adamburan/work/wt-prime-modular-symbols-conductor-floor-20261225/research/prime_field_modular_symbols_conductor_floor_20261225/PREDICTIONS.md)) are **confirmed** and `FALSIFIER-PMSCF` is **NOT triggered** (`falsifier_triggered = false` `[pcc:unverified]`):

1. **P1 (Confirmed):** `9/9` genera, `9/9` exact $\psi(N)$, `98/98` (`100.0%`) exact Eichler–Shimura Hecke eigenvalues `[pcc:unverified]`.
2. **P2 (Confirmed):** `1,157,325` distinct rational $j$-invariants (`> 500,000`), $H_{50}(p)$ OLS slope `1.1980` (inside `[1.12, 1.28]`), $\psi(\mathrm{rad}_{\min}) / \sqrt{p}$ diverging to `1,665.69x` at `17b` `[pcc:unverified]`.
3. **P3 (Confirmed):** `1,050/1,050` (`100.0%`) homomorphism checks, quadratic height slopes `[2.0051, 2.0343]`, `389a1` reaching `101` digits at `m = 15` (`402` at `m = 30`), `120/120` planted recoveries, `0/7,680` cold hits (`z = -2.26`), and `120/120` verified `W = 16` Pollard $\rho$ solves (`0` drift, `20.27x` faster than free-lift search at `20b`) `[pcc:unverified]`.
4. **P4 (Confirmed):** `90` Lean 4 theorems (`>= 55`), `0 sorry`, standard axioms only, `1.03 s` build (`< 15 s`) `[pcc:unverified]`.

**Conclusion:** Neither global modular parametrization $X_0(N_{\mathrm{cond}}) \to E$ (blocked by the $\Omega(p^{6/5})$ lift height/conductor floor, $\Omega(p^{7/10})$ worse than Pollard $\rho$) nor a free small-conductor lift with known Mordell–Weil generators (blocked by quadratic canonical height blowup restricting rational lifts to $O((\log p)^{r/2})$ points, leaving shift search $\Omega(\sqrt{N}/(\log N)^{r/2})$ worse than Pollard $\rho$) yields any sub-$\sqrt{N}$ advantage on prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`.
