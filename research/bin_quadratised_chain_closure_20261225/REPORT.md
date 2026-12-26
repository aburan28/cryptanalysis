# BIN-QUADRATISED-CHAIN-CLOSURE-20261225: Four-Arm Closure Degree & Boolean F4 Audit of Binary Point-Decomposition Chain Quadratisations

**Atlas Lead Resolved:** `LEAD-ICE-quadratised-chain-representation` (`open_blocked`, `best_measured: null`) → **CLOSED_OBSTRUCTED** `[pcc:unverified]`.
**Executive Verdict:** Across `8,928,204` exhaustive `S_3` root triples (`n in {7, 9, 11}`), `128` planted Boolean systems (`n in {13, 15, 17, 19}`, `m in {3, 4}`, `l in {4, 5}`), `192` zero-dependency Rust MutantXL-F4 closure solves, `280` independent `msolve 0.11.0` native Boolean F4 solves (`11` cells, `70` identical-draw instances), and `50` kernel-checked zero-dependency core Lean 4 theorems (`0 sorry`), the frozen falsifier `FALSIFIER-QUADRATISED-CHAIN-REDUCTION` did **not** trigger (`falsifier_triggered = false`, clean-tree wall runtime `20.302 s < 40 s`) `[pcc:unverified]`. Specifically: (1) geometric line-norm quadratisation (`arm3_geometric_mu_e2`) achieves **0/36** strict MutantXL closure-degree wins (`36/36` ties at `D_close = 3`) and **0/51** strict `msolve` F4-degree wins against its matched generic confound control (`arm2_generic_quad_w`), while inflating term counts by `+29.1%` to `+53.7%` and inflating `msolve` peak F4 matrix cells by `1.40x` to `3.87x` (`11/11` cells) and matrix density by `1.6x` to `7.1x` `[pcc:unverified]`; (2) explicit implied trace equations (`arm4_chained_s3_plus_trace`) achieve **0/36** Rust MutantXL closure-degree wins (`36/36` ties at `D_close = 4`) and **1/51** `msolve` F4-degree wins (`< 75%` in every cell) vs `arm1_chained_s3_cubic`, confirming redundancy `[pcc:unverified]`; and (3) in sparse Boolean F4 (`msolve`), classical cubic `arm1_chained_s3_cubic` strictly dominates both degree-2 quadratisations in `11/11` cells (`arm2/arm1 = 2.31x..41.90x`, `arm3/arm1 = 6.02x..162.1x` peak F4 cells) `[pcc:unverified]`.

## 1. Mathematical Mechanism & Lean 4 Proof (`50` Theorems, `0 sorry`)

On an ordinary binary elliptic curve $E_{a,b} / \mathbb{F}_{2^n} : y^2 + xy = x^3 + ax^2 + b$ ($b \ne 0$, odd $n$), the line $y = \lambda x + \nu$ through three collinear points $P_a + P_b + (-U) = \mathcal{O}$ gives Vieta relations $e_1 = x_a + x_b + x_U = \lambda^2 + \lambda + a$, $e_2 = x_a x_b + (x_a + x_b) x_U = \mu$ ($\mu = \nu$), and $e_3 = x_a x_b x_U = \mu^2 + b$. Eliminating $\mu$ yields the cubic binary summation polynomial $S_3(x_a, x_b, x_U) = e_2^2 + e_3 + b = 0$, while Artin-Schreier implies $\operatorname{Tr}_n(x_a + x_b + x_U + a) = 0$.

Zero-dependency core Lean 4 (`lean/BinQuadratisedChainClosure.lean`, `leanprover/lean4:v4.34.1`, `50` theorems, `0 sorry`, standard axioms only — `0` axioms for elimination and involution theorems, `[propext]` for trace telescoping) formally proves `[pcc:unverified]`:
- **Exact S_3 Elimination (`elim_mu_iff_s3`, `arm3_elim_iff_s3`, `arm2_elim_iff_s3`):** Both `arm2_generic_quad_w` ($w + x_a x_b = 0$, $w^2 + (x_a x_U)^2 + (x_b x_U)^2 + w x_U + b = 0$) and `arm3_geometric_mu_e2` ($\mu + x_a x_b + (x_a + x_b)x_U = 0$, $\mu^2 + \mu x_U + (x_a + x_b)x_U^2 + b = 0$) eliminate identically to $S_3(b, x_a, x_b, x_U) = 0$ with unique auxiliary values (`arm2_w_unique`, `arm3_mu_unique`) `[pcc:unverified]`.
- **Exact Polynomial Involution Isomorphism (`triangular_map_involution`, `triangular_map_eq1_exact`, `triangular_map_eq2_exact`, `arm2_iff_arm3_via_phi`):** The explicit triangular substitution $\phi(v, x_a, x_b, x_U) = v + (x_a + x_b) x_U$ satisfies $\phi(\phi(v)) = v$ and maps the polynomial generators of `arm3` **identically** onto `arm2` (`arm3Eq1(phi(w)) = arm2Eq1(w)` and `arm3Eq2(b, phi(w)) = arm2Eq2(b, w)`) and vice versa (`arm3_to_arm2_eq1_exact`, `arm3_to_arm2_eq2_exact`), proving `arm3` is an isomorphic relabelling of the exact same Boolean ideal as `arm2` with added quadratic cross-terms $(x_a + x_b) x_U$ `[pcc:unverified]`.
- **Artin-Schreier Trace Implication & Chain Cancellation (`trace_artin_schreier_telescope`, `trace_artin_schreier_zero`, `collinear_trace_eq_zero`, `twist_consistency_trace_sum`, `chain_m3_trace_telescope`, `chain_m4_trace_telescope`):** Proves $\operatorname{Tr}_n(\lambda^2 + \lambda) = \lambda^{2^n} + \lambda = 0$ over $\mathbb{F}_{2^n}$, establishing $\operatorname{Tr}_n(x_a + x_b + x_U + a) = 0$ on every $E$-rational collinear triple and exact cancellation of internal wires $w_1, w_2$ along $m = 3, 4$ chains `[pcc:unverified]`.

## 2. Panel 1 & Panel 2: Exhaustive Twist-Exclusion Census & Exact Size Census

Panel 1 exhaustively enumerated all unordered pairs $0 < x_1 < x_2 < 2^n$ across `12` ordinary binary curves (`n in {7, 9, 11}`, Koblitz `(0, 1), (1, 1)` and random `(0, b_r), (1, b_r)`), classifying `8,928,204` root triples with **0 mixed curve/twist triples**, **0 twist-trace mismatches**, **`46,019 / 46,019` (`100%`)** sampled on-$E$ curve-sum lifts, and **`12,000 / 12,000` (`100%`)** random line-norm and involution checks `[pcc:unverified]`.

| Field `n` | Curves | Exhaustive `S_3` Triples | All-on-`E` (`Tr=0`) | All-on-Twist (`Tr=1`) | Mixed | Trace Mismatch | Lift Check (`1/97`) | Line-Norm Check |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `7` | `4` | `31,788` | `15,894` | `15,894` | `0` | `0` | `163 / 163` | `4,000 / 4,000` |
| `9` | `4` | `519,564` | `259,782` | `259,782` | `0` | `0` | `2,677 / 2,677` | `4,000 / 4,000` |
| `11` | `4` | `8,376,852` | `4,188,426` | `4,188,426` | `0` | `0` | `43,179 / 43,179` | `4,000 / 4,000` |
| **Total** | **`12`** | **`8,928,204`** | **`4,464,102`** | **`4,464,102`** | **`0`** | **`0`** | **`46,019 / 46,019`** | **`12,000 / 12,000`** |

Panel 2 built all `32` cells of `n in {13, 15, 17, 19} x m in {3, 4} x l in {4, 5} x a in {0, 1}` across all `4` arms (`128` planted Boolean systems) `[pcc:unverified]`: `32 / 32` cells confirm `arm3_geometric_mu_e2` has the **exact same `nvars`, `neqs`, `max_degree = 2`, and `distinct_monomials`** as `arm2_generic_quad_w`, while inflating total term count by **`1.291x` to `1.537x`** (`+29.1%` to `+53.7%`), with `128 / 128` planted assignments satisfied and `100.0%` single-bit-flip detection `[pcc:unverified]`. Representative `a = 0` cells `[pcc:unverified]`:

| Cell `(n, m, l, a=0)` | `N_cubic` / `N_quad` | `Mono(arm1)` | `Mono(arm2=arm3)` | `Terms(arm1)` | `Terms(arm2)` | `Terms(arm3)` | `arm3 / arm2` Terms |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(13, 3, 4)` | `25 / 38` | `398` | `372` | `2,692` | `1,757` | `2,353` | `1.339x` |
| `(13, 4, 5)` | `46 / 72` | `1,708` | `902` | `10,622` | `4,208` | `5,576` | `1.325x` |
| `(15, 3, 5)` | `30 / 45` | `646` | `511` | `5,139` | `2,557` | `3,571` | `1.397x` |
| `(17, 4, 4)` | `50 / 84` | `2,095` | `1,279` | `14,080` | `4,519` | `6,117` | `1.354x` |
| `(19, 3, 5)` | `34 / 53` | `810` | `715` | `7,196` | `4,050` | `5,516` | `1.362x` |
| `(19, 4, 5)` | `58 / 96` | `3,166` | `1,646` | `28,151` | `8,902` | `11,905` | `1.337x` |

## 3. Panel 3: Zero-Dep Rust Boolean MutantXL-F4 Closure Degree (`192` Runs)

Across all `6` Panel 3 cells (`36` exhaustively verified UNSAT draws + `12` planted SAT draws = `48` draws $\times$ `4` arms = `192` Rust MutantXL-F4 closure solves), **0** draws were censored, **0** planted SAT draws refuted (`48/48` planted residuals identically zero), and **192/192 (`100%`)** matched `msolve 0.11.0` UNSAT/SAT outcomes `[pcc:unverified]`.

| Cell (`6` UNSAT + `2` SAT) | `D_close` `(a1, a2, a3, a4)` | `a3 < a2` Wins | `a4 < a1` Wins | Mean `ops_xor` `arm1` | Mean `ops_xor` `arm2` | Mean `ops_xor` `arm3` | `arm3 / arm2` `ops_xor` | `arm4 / arm1` `ops_xor` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `n13-m3-l3-a0` | `(4, 3, 3, 4)` | `0 / 6` | `0 / 6` | `1.67e9` | `2.42e8` | `7.30e8` | `3.012x` | `2.043x` |
| `n13-m3-l3-a1` | `(4, 3, 3, 4)` | `0 / 6` | `0 / 6` | `1.78e9` | `1.95e8` | `6.80e8` | `3.489x` | `1.789x` |
| `n15-m3-l3-a0` | `(4, 3, 3, 4)` | `0 / 6` | `0 / 6` | `4.46e9` | `3.46e8` | `1.38e9` | `4.006x` | `1.379x` |
| `n17-m3-l3-a0` | `(4, 3, 3, 4)` | `0 / 6` | `0 / 6` | `7.75e9` | `5.71e8` | `2.52e9` | `4.414x` | `2.104x` |
| `n19-m3-l3-a0` | `(4, 3, 3, 4)` | `0 / 6` | `0 / 6` | `1.80e10` | `1.04e9` | `1.16e10` | `11.145x` | `2.131x` |
| `n11-m4-l2-a0` | `(4, 3, 3, 4)` | `0 / 6` | `0 / 6` | `3.64e9` | `1.60e10` | `1.33e10` | `0.828x` | `1.097x` |

In matched-variable Pair A (`arm3` vs `arm2`), closure degree `D_close` is **36/36 tied at 3** (`0` wins, `0` losses) while `arm3` costs **`3.01x..11.15x` more bit-XOR ops** across all five `m = 3` cells (monotonically worsening with `n` from `3.01x` at `n = 13` to `11.15x` at `n = 19`) `[pcc:unverified]`. In matched-variable Pair B (`arm4` vs `arm1`), `D_close` is **36/36 tied at 4** (`0` wins, `0` losses) while `arm4` costs `1.10x..2.13x` more dense MutantXL bit-XOR ops `[pcc:unverified]`. Notably, while naive dense Macaulay at `m = 3, l = 3` pays for degree-4 columns in `arm1` vs degree-3 in `arm2`, already at `m = 4` (`n11-m4-l2-a0`) generic quadratisation `arm2` blows up to **`4.40x`** more dense `ops_xor` than `arm1`, and in real sparse Boolean F4 (Panel 4) cubic `arm1` strictly dominates both quadratisations everywhere `[pcc:unverified]`.

## 4. Panel 4: Independent `msolve 0.11.0` Native Boolean F4 Cross-Check & Scaling (`280` Runs)

Across all `11` cells (`6` Tier A cross-check cells + `5` Tier B `l = 4` / `m = 4` scaling cells; `51` UNSAT + `19` planted SAT = `70` draws $\times$ `4` arms = `280` `msolve 0.11.0 -g 2 -v 2 -t 4` runs in native `boolean` ring mode), **`0`** planted SAT draws refuted and **`19 / 19` (`100%`, `76 / 76` solves)** achieved exact 4-arm outer factor-base witness set equality (`3..18` verified outer tuples per draw, `100%` lifting to $\sum s_i P_i = \pm R$ on $E_{a,b}$) `[pcc:unverified]`.

| Cell (`U+S`) | Tier | Mean `max_f4_deg` `(a1, a2, a3, a4)` | `arm1` Peak Cells | `arm2` Peak Cells | `arm3` Peak Cells | `arm3 / arm2` Cells | `arm2 / arm1` Cells | `arm3 / arm2` Density | `arm4 / arm1` Cells |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `n13-m3-l3-a0` (`6+2`) | A | `(4.0, 3.0, 3.0, 4.0)` | `4.39e6` | `1.65e7` | `3.00e7` | `1.813x` | `3.767x` | `2.09% / 0.38%` | `2.204x` |
| `n13-m3-l3-a1` (`6+2`) | A | `(4.0, 3.0, 3.0, 4.0)` | `3.36e6` | `1.64e7` | `2.91e7` | `1.773x` | `4.890x` | `2.12% / 0.38%` | `2.485x` |
| `n15-m3-l3-a0` (`6+2`) | A | `(4.0, 3.0, 3.0, 4.0)` | `5.45e6` | `3.01e7` | `6.11e7` | `2.032x` | `5.517x` | `1.79% / 0.31%` | `1.435x` |
| `n17-m3-l3-a0` (`6+2`) | A | `(4.0, 3.0, 3.0, 4.0)` | `4.56e6` | `5.48e7` | `1.15e8` | `2.092x` | `12.029x` | `1.71% / 0.24%` | `2.750x` |
| `n19-m3-l3-a0` (`6+2`) | A | `(4.0, 3.0, 3.0, 4.0)` | `6.89e6` | `9.57e7` | `1.99e8` | `2.077x` | `13.885x` | `1.58% / 0.22%` | `2.349x` |
| `n11-m4-l2-a0` (`6+2`) | A | `(4.0, 3.0, 3.0, 4.0)` | `4.90e7` | `1.13e8` | `2.95e8` | `2.609x` | `2.308x` | `0.58% / 0.36%` | `0.174x` |
| `n11-m3-l4-a0` (`4+2`) | B | `(4.0, 4.0, 4.0, 4.0)` | `7.40e7` | `1.29e9` | `1.80e9` | `1.396x` | `17.452x` | `0.87% / 0.29%` | `0.671x` |
| `n13-m3-l4-a0` (`4+2`) | B | `(4.0, 3.75, 3.75, 4.0)` | `1.05e8` | `2.08e9` | `3.24e9` | `1.554x` | `19.900x` | `0.88% / 0.37%` | `0.771x` |
| `n13-m3-l4-a1` (`3+1`) | B | `(4.0, 4.0, 4.0, 4.0)` | `1.46e8` | `2.80e9` | `4.30e9` | `1.539x` | `19.125x` | `0.81% / 0.21%` | `0.678x` |
| `n15-m3-l4-a0` (`2+1`) | B | `(4.0, 3.5, 3.5, 4.0)` | `1.63e8` | `2.54e9` | `4.69e9` | `1.850x` | `15.549x` | `1.01% / 0.35%` | `0.980x` |
| `n13-m4-l2-a0` (`2+1`) | B | `(3.5, 3.0, 3.0, 2.0)` | `4.54e6` | `1.90e8` | `7.36e8` | `3.868x` | `41.901x` | `0.38% / 0.21%` | `0.193x` |

Key findings from Panel 4 `[pcc:unverified]`:
- **Pair A (`arm3_geometric_mu_e2` vs `arm2_generic_quad_w`):** `0 / 51` F4-degree wins (`51 / 51` exact draw-by-draw ties, even on the mixed-degree `l = 4` cells `3.75` and `3.50`!), and `arm3` is **strictly worse in `11 / 11` cells** (`1.40x..3.87x` larger peak F4 matrix cells AND `1.6x..7.1x` denser matrices).
- **Pair B (`arm4_chained_s3_plus_trace` vs `arm1_chained_s3_cubic`):** `1 / 51` F4-degree wins (`0 / 43` across all `m = 3` cells; `1 / 2` on tiny `l = 2` `n13-m4-l2-a0`, well below the `>= 75%` threshold), with `1.43x..2.75x` worse peak cells at `l = 3` and only trivial linear-variable-count trimming (`0.67x..0.98x` peak cells, `0.90x..1.08x` total cells) at `l = 4` — zero closure-degree reduction.
- **Cross-Pair (Quadratisation Penalty):** Adding $n(m - 2)$ auxiliary variables blows up `msolve` peak F4 cells by **`2.31x..41.90x`** for generic `arm2` and **`6.02x..162.1x`** for geometric `arm3` across **11 / 11 cells**; moreover, at `l = 4` (`n11-m3-l4-a0`, `n13-m3-l4-a1`) quadratisation loses even its 1-degree drop (`max_f4_deg = 4.0` in all 4 arms!) while still paying `17.5x..29.4x` matrix blowup.

## 5. Audit, Provenance & Scope Limits

- **Reproducibility & Verification:** Clean-tree `tools/benchrec.py` run (`commit_dirty = false`, `20.302 s`), `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release` (`6/6` passed), `lake build` (`50` Lean 4 theorems, `0 sorry`), and `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`, score `472`) `[pcc:unverified]`.
- **Scope Limits:** Solver measurements cover binary fields $n \in \{11, 13, 15, 17, 19\}$, chain arities $m \in \{3, 4\}$, and factor-base dimensions $l \in \{2, 3, 4\}$ (with exact algebraic sizing up to $l = 5, m = 4, n = 19$); no ECC2K-130 runtime claim is made. Every empirical number in this report carries `[pcc:unverified]` and zero `PCC-*` claims are minted.
- **Atlas Closure:** `LEAD-ICE-quadratised-chain-representation` is definitively closed as **CLOSED_OBSTRUCTED**: geometric line-norm quadratisation $\mu = e_2$ is an exact polynomial involution relabelling of generic $w = x_a x_b$ with worse sparsity (`1.40x..3.87x` larger F4 matrices, `3.01x..11.15x` more `m = 3` MutantXL bit-XOR ops), implied trace equations yield no closure-degree advantage, and cubic chained $S_3$ strictly dominates both degree-2 quadratisations in sparse Boolean F4 `[pcc:unverified]`.
